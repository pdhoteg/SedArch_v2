"""
grid_parser.py  –  Files the 3D viewer opens, read into a GridModel.

  .grid, .gridb   a SedArch result (or one map, shown as one surface),
                  read with the reader of the tools (core.gridfile)
  .toml           a SedArch run file: the initial state of the run
                  (bathymetry, base fractions, start time and sea level);
                  with continue_from, the last state of the result it
                  continues
  .hdf5           HDF5 model results or grids: see hdf5_model.py
  others          surfaces of other programs (X Y Z, IRAP, Surfer, ESRI,
                  ZMAP+): see surface_import.py

Any other keyword file is read with a keyword map (see keyword_map.py),
which says which keyword holds the surfaces, the time, the fractions, ...
When the usual names do not find the surfaces, parse() raises NeedKeywords
with the keywords of the file, so that the user can say which is which.

The viewer keeps grids as images, (ny, nx) with row 0 the south row; the
reader gives them as (nx, ny).
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

try:
    import tomllib  # Python 3.11+
except ModuleNotFoundError:  # pragma: no cover
    try:
        import tomli as tomllib  # type: ignore
    except ModuleNotFoundError:
        tomllib = None

from ..core.gridfile import is_binary, records, result_from_records
from ..core.result import ToolError
from .data_model import TimeStep, GridModel
from . import surface_import
from . import hdf5_model
from .surface_import import SurfaceError
from . import keyword_map
from .keyword_map import KeywordMap, Scan, KeyInfo


class GridParseError(Exception):
    pass


class NeedKeywords(GridParseError):
    """The keywords of the file's surfaces are not known: scan lists the
    keywords of the file, guess the roles found from the usual names."""

    def __init__(self, msg: str, scan: Scan, guess: KeywordMap):
        super().__init__(msg)
        self.scan = scan
        self.guess = guess


GEOMETRY = {"CELLSIDE": "cell_side", "XORIGIN": "grid_orig_x",
            "YORIGIN": "grid_orig_y", "ROTATION": "grid_rotation"}


def _records(path, as_written=False) -> list:
    try:
        return list(records(str(path), as_written))
    except ToolError as e:
        raise GridParseError(str(e)) from e


def _image(val):
    """A grid of the reader (nx, ny) as an image (ny, nx); None if the
    value is not a grid"""
    if isinstance(val, np.ndarray) and val.ndim == 2:
        return np.ascontiguousarray(val.T)
    return None


def _number(val):
    """The first number of a value, None for text"""
    if isinstance(val, str) or val is None or np.size(val) == 0:
        return None
    return float(np.ravel(val)[0])


def _first_grid(items, path) -> tuple[np.ndarray, dict]:
    """(image, geometry) of the first grid of the records of a map"""
    header = {}
    for key, val in items:
        if key in GEOMETRY and _number(val) is not None:
            header[key] = _number(val)
        elif _image(val) is not None:
            return _image(val), header
    raise GridParseError(f"No grid found in '{path}'")


def read_map(path) -> tuple[np.ndarray, dict]:
    """One map (.grid or .gridb): (image, geometry values)."""
    return _first_grid(_records(path), path)


def scan_binary(path) -> Scan:
    """Keywords of a .gridb file, as written."""
    keys: dict = {}
    for k, v in _records(path, as_written=True):
        info = keys.setdefault(k, KeyInfo(k))
        info.count += 1
        if info.kind:
            continue
        if isinstance(v, str):
            info.kind, info.example = ("text" if v else "empty"), v[:40]
        elif isinstance(v, float):
            info.kind, info.example = "number", f"{v:g}"
        elif v.ndim == 1:
            info.kind, info.example = "numbers", f"{v.size} numbers"
        elif v.ndim == 2:
            info.kind, (info.cols, info.rows) = "grid", v.shape
            info.example = f"{info.rows} x {info.cols} grid"
        else:
            info.kind, info.example = "numbers", "x".join(map(str, v.shape))
    return Scan(Path(path), keys, True)


def _set_grid_size(m: GridModel, img: np.ndarray) -> None:
    ny, nx = img.shape        # node counts
    m.nx = nx - 1             # cell counts = nodes - 1
    m.ny = ny - 1


def _apply_header(m: GridModel, header: dict) -> None:
    for key, attr in GEOMETRY.items():
        v = header.get(key)
        if v is not None:
            try:
                setattr(m, attr, float(v))
            except (TypeError, ValueError):
                pass


# ── building the model ───────────────────────────────────────────────────────

def _from_result(m: GridModel, items, path) -> None:
    """A SedArch result: one time step per TIME"""
    try:
        r = result_from_records(items, path)
    except ToolError as e:
        raise GridParseError(str(e)) from e
    if r.title:
        m.title = r.title
    m.sed_diameters = [float(d) for d in r.diameters]
    g = r.grid
    m.cell_side, m.grid_orig_x, m.grid_orig_y, m.grid_rotation = (
        g.cellside, g.xorigin, g.yorigin, g.rotation)
    m.nx, m.ny = g.nx - 1, g.ny - 1
    seds, others = r.sed_names, r.step_maps()
    m.result = r
    topography = r.topography()

    def given(name, k):
        """the map of step k, None where the step does not write it"""
        a = r.maps[name][k]
        return None if np.isnan(a).all() else np.ascontiguousarray(a.T)

    for k in range(r.nsteps):
        fr = [given(n, k) for n in seds]
        top = np.ascontiguousarray(topography[k].T)
        fr = [] if all(f is None for f in fr) else \
            [np.zeros_like(top) if f is None else f for f in fr]
        props = {n: a for n in others if (a := given(n, k)) is not None}
        m.time_steps.append(TimeStep(float(r.time[k]), float(r.sealevel[k]),
                                     top, fr, props))


def _from_map(m: GridModel, items, path) -> None:
    """A map file: its grid shown as one surface"""
    m.title = path.name
    img, header = _first_grid(items, path)
    _apply_header(m, header)
    _set_grid_size(m, img)
    m.time_steps.append(TimeStep(0.0, 0.0, img, []))


def _from_keywords(m: GridModel, items, km: KeywordMap, timed: bool) -> None:
    """A keyword file read with a keyword map. timed False: the file has
    no time keyword, each surface starts a time step (times 0, 1, 2, ...)."""
    step = None             # [time, sea level, surface, {k: fraction}, props]
    sealevel = 0.0
    shape = None
    nsurf = 0

    def close():
        if step is None or step[2] is None:
            return
        fr = step[3]
        seds = [fr.get(k, np.zeros(shape)) for k in
                range(1, max(fr) + 1)] if fr else []
        m.time_steps.append(TimeStep(step[0], step[1], step[2], seds,
                                     step[4]))

    for key, val in items:
        img = _image(val)
        if km.title and key == km.title:
            m.title = val if isinstance(val, str) else f"{_number(val):g}"
        elif km.diameters and key == km.diameters:
            if not isinstance(val, str):
                m.sed_diameters = [float(v) for v in np.ravel(val)]
        elif km.header_key(key):
            _apply_header(m, {km.header_key(key): _number(val)})
        elif timed and key == km.time:
            close()
            step = [_number(val) or 0.0, sealevel, None, {}, {}]
        elif km.sealevel and key == km.sealevel:
            if _number(val) is not None:
                sealevel = _number(val)
                if step is not None:
                    step[1] = sealevel
        elif km.is_surface(key):
            if img is None or (shape and img.shape != shape):
                continue
            if not timed:
                close()
                step = [float(nsurf), sealevel, None, {}, {}]
            nsurf += 1
            if shape is None:
                shape = img.shape
                _set_grid_size(m, img)
            if step is not None:
                step[2] = img
        elif km.sed_index(key):
            if step is not None and img is not None and img.shape == shape:
                step[3][km.sed_index(key)] = img
        elif km.props and step is not None and img is not None \
                and img.shape == shape:
            step[4][key] = img      # other maps of the step: colour by
    close()
    if m.nx == 0:
        m.nx, m.ny = 1, 1


# ── main parser ───────────────────────────────────────────────────────────────

class GridParser:
    """Read a file the viewer opens and return a GridModel."""

    def __init__(self, filepath: str | Path):
        self.filepath = Path(filepath)
        self.model = GridModel()

    def parse(self, kmap: KeywordMap | None = None) -> GridModel:
        """kmap: the keywords to read a keyword file with (None: SedArch's
        for .grid/.gridb, the usual names for other keyword files)."""
        path = self.filepath
        if not path.exists():
            raise GridParseError(f"File not found: {path}")
        self.model.filename = str(path)
        ext = path.suffix.lower()
        if ext == ".toml":
            _TomlRun(path, self.model).build()
            return self.model
        if hdf5_model.is_hdf5_file(path):
            try:
                return hdf5_model.load_hdf5(path)
            except SurfaceError as e:
                raise GridParseError(str(e)) from e
        sedarch = ext in (".grid", ".gridb")
        if kmap is None and sedarch:
            return self._sedarch()
        binary = is_binary(path)
        keyword_text = not binary and keyword_map.is_keyword_text(path)
        if kmap is None and not keyword_text and not binary:
            return self._surface()
        if not binary and not keyword_text:
            raise GridParseError(
                f"'{path.name}' is not a file SedArchPostPro reads: no "
                "KEYWORD = value lines and not a known surface format")
        scan = scan_binary(path) if binary else \
            keyword_map.scan_keywords(path)
        kmap = kmap or keyword_map.SEDARCH
        if not keyword_map.map_finds_surface(kmap, scan):
            raise NeedKeywords(
                f"'{path.name}': no surface keyword known "
                f"({kmap.surface or 'none given'}); say which keyword "
                "holds the surfaces", scan, keyword_map.guess_map(scan))
        _from_keywords(self.model, _records(path, as_written=True), kmap,
                       bool(kmap.time) and kmap.time in scan.keys)
        if not self.model.time_steps:
            raise GridParseError(f"No surface found in '{path}'")
        if not sedarch:
            self.model.source_info = (
                f"keywords: surface {kmap.surface}"
                + (f", time {kmap.time}" if kmap.time else ", no time")
                + (f", fractions {kmap.sed}<k>" if kmap.sed else ""))
        return self.model

    def _sedarch(self) -> GridModel:
        """A .grid/.gridb file: a result, or a map"""
        try:
            items = _records(self.filepath)
        except GridParseError:
            if surface_import.is_surface_file(self.filepath):
                return self._surface()
            raise
        if any(k == "TIME" for k, _ in items):
            _from_result(self.model, items, self.filepath)
        else:
            _from_map(self.model, items, self.filepath)
        return self.model

    def _surface(self) -> GridModel:
        if not surface_import.is_surface_file(self.filepath):
            raise GridParseError(
                f"'{self.filepath.name}' is not a file SedArchPostPro reads:"
                " no KEYWORD = value lines and not a known surface format")
        try:
            return surface_import.load_surface(self.filepath)
        except SurfaceError as e:
            raise GridParseError(str(e)) from e

    @classmethod
    def load(cls, filepath: str | Path) -> GridModel:
        """Parse and return the model."""
        return cls(filepath).parse()


# ── SedArch run file (.toml) ─────────────────────────────────────────────────

class _TomlRun:
    """Initial state of a SedArch run file.

    Paths in a run file are relative to the folder SedArch is run from
    (usually the SedArch folder, with the run files in input/); they are
    looked for from the current folder, the run file's folder and the
    folders above it."""

    def __init__(self, path: Path, model: GridModel):
        self.path = path
        self.m = model

    def fail(self, msg: str):
        raise GridParseError(f"{self.path.name}: {msg}")

    def resolve(self, name: str) -> Path:
        p = Path(name)
        if p.is_absolute():
            if p.exists():
                return p
            self.fail(f"file not found: '{name}'")
        bases = [Path.cwd()]
        d = self.path.resolve().parent
        for _ in range(4):
            bases.append(d)
            d = d.parent
        for b in bases:
            if (b / p).exists():
                return b / p
        self.fail(f"file not found: '{name}'")

    def load_toml(self, path: Path) -> dict:
        if tomllib is None:
            self.fail("reading .toml needs Python 3.11 or the tomli package")
        try:
            with open(path, "rb") as f:
                return tomllib.load(f)
        except (OSError, tomllib.TOMLDecodeError) as e:
            raise GridParseError(f"{path.name}: {e}") from e

    def merge_includes(self, tab: dict, top: bool = True) -> dict:
        """include = "file" or [files] in any table: keys already present
        win. { include = "file.toml" } as a sea-level curve is kept."""
        for k, v in list(tab.items()):
            if isinstance(v, dict) and not (k == "sealevel_curve"):
                tab[k] = self.merge_includes(v, False)
        inc = tab.pop("include", None) if (top or len(tab) > 1) else None
        if inc is not None:
            for name in ([inc] if isinstance(inc, str) else inc):
                other = self.merge_includes(
                    self.load_toml(self.resolve(name)), top)
                _merge(tab, other)
        return tab

    def curve(self, val) -> np.ndarray:
        """Rows [[a, b], ...] or { include = "file.toml" }."""
        if isinstance(val, dict) and "include" in val:
            doc = self.load_toml(self.resolve(val["include"]))
            arrays = [v for v in doc.values() if isinstance(v, list)]
            if len(arrays) != 1:
                self.fail(f"'{val['include']}' must hold one array")
            val = arrays[0]
        a = np.asarray(val, dtype=np.float64)
        if a.ndim == 1:
            a = a.reshape(1, -1)
        return a

    def grid_value(self, val, shape, what: str) -> np.ndarray:
        """A map: a number, a .grid/.gridb file or { values = [...] }."""
        if isinstance(val, (int, float)) and not isinstance(val, bool):
            return np.full(shape, float(val))
        if isinstance(val, str):
            arr, _ = read_map(self.resolve(val))
        elif isinstance(val, dict) and "values" in val:
            arr = np.asarray(val["values"], dtype=np.float64)
        else:
            self.fail(f"{what}: give a number, a .grid file or "
                      f"{{ values = [...] }}")
        if arr.shape != shape:
            self.fail(f"{what}: {arr.shape[1]} x {arr.shape[0]} values, "
                      f"the bathymetry is {shape[1]} x {shape[0]}")
        return arr

    def build(self) -> None:
        m = self.m
        doc = self.merge_includes(self.load_toml(self.path))
        grid = doc.get("grid", {})
        bathy = doc.get("bathymetry", {})
        seds = doc.get("sediments", {})
        tim = doc.get("time", {})

        if "continue_from" in doc:
            # The run starts from the last state of the result
            res = GridParser.load(self.resolve(doc["continue_from"]))
            for attr in ("sed_diameters", "cell_side", "grid_orig_x",
                         "grid_orig_y", "grid_rotation", "nx", "ny"):
                setattr(m, attr, getattr(res, attr))
            last = res.time_steps[-1]
            m.title = doc.get("title", res.title)
            m.time_steps.append(TimeStep(last.time, last.sea_level,
                                         last.top, list(last.seds)))
            return

        m.title = doc.get("title", self.path.stem)
        header: dict = {}
        sources = [k for k in ("file", "values", "plane") if k in bathy]
        if len(sources) != 1:
            self.fail("[bathymetry] needs one of file, values or plane")
        if "file" in bathy:
            name = bathy["file"]
            if not name.lower().endswith((".grid", ".gridb")):
                top, header = self.imported_bathymetry(name, bathy, grid)
            else:
                top, header = read_map(self.resolve(name))
        elif "values" in bathy:
            top = np.asarray(bathy["values"], dtype=np.float64)
        else:
            pl = bathy["plane"]
            nx, ny = int(grid.get("nx", 0)), int(grid.get("ny", 0))
            if nx < 1 or ny < 1:
                self.fail("a plane bathymetry needs [grid] nx and ny")
            cs = float(grid.get("cellside", 100))
            ix = np.arange(nx) * cs
            iy = np.arange(ny) * cs
            top = (float(pl.get("z0", 0)) +
                   float(pl.get("slope_x", 0)) * ix[None, :] +
                   float(pl.get("slope_y", 0)) * iy[:, None])
        if top.ndim != 2:
            self.fail("the bathymetry must be rows of values")

        m.cell_side = 100.0
        _apply_header(m, header)
        _apply_header(m, {"CELLSIDE": grid.get("cellside"),
                          "XORIGIN": grid.get("xorigin"),
                          "YORIGIN": grid.get("yorigin"),
                          "ROTATION": grid.get("rotation")})
        _set_grid_size(m, top)

        m.sed_diameters = [float(d) for d in seds.get("diameters", [])]
        fracs = seds.get("base_fractions", [])
        sed_grids = [self.grid_value(f, top.shape, f"base_fractions[{i + 1}]")
                     for i, f in enumerate(fracs)]

        start = float(tim.get("start", 0.0))
        m.time_steps.append(TimeStep(start, self.sea_level(tim), top,
                                     sed_grids))

    def imported_bathymetry(self, name, bathy: dict, grid: dict):
        """X Y Z, .evg or IRAP file resampled on the run's grid, as
        SedArch does it (origin, nx and ny fitted to the data when not
        given)."""
        try:
            top, xo, yo = surface_import.import_on_grid(
                self.resolve(name), float(bathy.get("z_factor", 1.0)),
                float(grid.get("cellside", 100)),
                grid.get("xorigin"), grid.get("yorigin"),
                int(grid.get("nx", 0)), int(grid.get("ny", 0)),
                float(grid.get("rotation", 0.0)))
        except SurfaceError as e:
            self.fail(str(e))
        return top, {"XORIGIN": xo, "YORIGIN": yo}

    def sea_level(self, tim: dict) -> float:
        """[time] sealevel, else the first sea level of the curve (as
        SedArch does)."""
        if "sealevel" in tim:
            return float(tim["sealevel"])
        if "sealevel_curve" in tim:
            c = self.curve(tim["sealevel_curve"])
            if c.size >= 2:
                return float(c[0, 1])
        return 0.0


def _merge(tab: dict, other: dict) -> None:
    """Add the keys of other that tab does not have (recursively)."""
    for k, v in other.items():
        if k not in tab:
            tab[k] = v
        elif isinstance(tab[k], dict) and isinstance(v, dict):
            _merge(tab[k], v)
