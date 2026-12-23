"""Map files for the paleobathymetry tool, in the formats interpretation and
mapping programs write, resampled on the model grid.

A map entry in the setup is a number (a constant), or
``{ file = "...", format = "...", z_factor = -1 }``; ``format`` is found
from the file when it is left out, and ``z_factor`` multiplies the values
(-1 turns elevations into depths and back).

Formats with their own geometry (all but ``text`` and ``npy``) are placed in
world coordinates and resampled on the model grid: bilinear for grids,
linear in a Delaunay triangulation for points (nearest value outside the
data). A grid that already matches the model grid is copied exactly. Null
nodes take the nearest defined value.

The model grid is ``cellside``, ``x_origin``, ``y_origin``, ``nx``, ``ny``.
Any of the last four left out of ``[project]`` comes from the first map read:
its origin and extent for a map with geometry, its size for a plain one.
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

import numpy as np

FORMATS = {
    "text": "Plain text grid (rows south to north)",
    "sedarch_grid": "SedArch_v1 .grid",
    "npy": "NumPy .npy (nx, ny)",
    "esri": "ESRI ASCII grid (.asc)",
    "surfer": "Surfer ASCII grid (.grd, DSAA)",
    "zmap": "ZMAP+ ASCII grid",
    "irap": "IRAP classic ASCII grid",
    "xyz": "X Y Z points (scattered)",
}

_NUM = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")
_SPLIT = re.compile(r"[\s,;]+")


@dataclass
class Geometry:
    """The model grid; None for what is still to come from the first map."""
    cellside: float
    x0: Optional[float] = None
    y0: Optional[float] = None
    nx: Optional[int] = None
    ny: Optional[int] = None

    @property
    def shape(self):
        return None if self.nx is None or self.ny is None else (self.nx, self.ny)

    def nodes(self):
        x = self.x0 + np.arange(self.nx) * self.cellside
        y = self.y0 + np.arange(self.ny) * self.cellside
        return x, y

    def fit(self, xmin, xmax, ymin, ymax):
        """Fill what is missing so the grid covers [xmin, xmax] x [ymin, ymax]."""
        if self.x0 is None:
            self.x0 = float(xmin)
        if self.y0 is None:
            self.y0 = float(ymin)
        if self.nx is None:
            self.nx = max(1, int(math.floor((xmax - self.x0) / self.cellside + 1e-6)) + 1)
        if self.ny is None:
            self.ny = max(1, int(math.floor((ymax - self.y0) / self.cellside + 1e-6)) + 1)


@dataclass
class Raster:
    """A regular grid in world coordinates: z (nx, ny), node (0, 0) at x0, y0."""
    z: np.ndarray
    x0: float
    y0: float
    dx: float
    dy: float


@dataclass
class Points:
    x: np.ndarray
    y: np.ndarray
    z: np.ndarray


# ---------------------------------------------------------------------------
# Format detection
# ---------------------------------------------------------------------------

def _head(path: Path, n=4096) -> str:
    with open(path, "rb") as fh:
        return fh.read(n).decode("latin-1", "replace")


def detect_format(path) -> str:
    path = Path(path)
    ext = path.suffix.lower()
    if ext == ".npy":
        return "npy"
    head = _head(path)
    lines = [ln.strip() for ln in head.splitlines() if ln.strip()]
    first = lines[0] if lines else ""
    word = first.split()[0].lower() if first.split() else ""
    if word == "dsaa":
        return "surfer"
    if word.startswith("dsbb") or word.startswith("dsrb"):
        raise ValueError("binary Surfer grids are not read; save as Surfer ASCII (DSAA)")
    if word == "ncols" or word == "nrows":
        return "esri"
    if word == "-996":
        return "irap"
    body = [ln for ln in lines if not ln.startswith("!")]
    if body and body[0].startswith("@"):
        return "zmap"
    if ext == ".grid" or re.match(r"^[A-Za-z_]\w*\s*=", first):
        return "sedarch_grid"
    if ext in (".xyz", ".csv", ".pts", ".evg"):
        return "xyz"
    if ext == ".zmap":
        return "zmap"
    return "text"


# ---------------------------------------------------------------------------
# Readers
# ---------------------------------------------------------------------------

def _numbers(text):
    return np.array([float(t) for t in _NUM.findall(text)], dtype=float)


def _read_text(path):
    rows = []
    for line in open(path, encoding="latin-1"):
        line = line.split("#", 1)[0].split("!", 1)[0].strip()
        if line:
            rows.append([float(v) for v in _SPLIT.split(line) if v])
    if not rows:
        raise ValueError("no numbers in the file")
    if len({len(r) for r in rows}) != 1:
        raise ValueError("rows of different length")
    return np.array(rows).T   # (nx, ny), first row is south


def _read_sedarch_grid(path):
    head, rows, seen = {}, [], False
    for line in open(path, encoding="latin-1"):
        line = line.split("!", 1)[0].split("#", 1)[0].strip()
        if not line:
            continue
        if "=" in line:
            key, _, rest = line.partition("=")
            key = key.strip().upper()
            if key in ("NX", "NY", "CELLSIDE", "XORIGIN", "YORIGIN", "ROTATION") and not seen:
                head[key] = float(rest)
                continue
            if seen:
                raise ValueError("a .grid file holds one grid (found a second keyword)")
            seen, line = True, rest.strip()
            if not line:
                continue
        rows.append([float(v) for v in line.split()])
    if not rows or len({len(r) for r in rows}) != 1:
        raise ValueError("no grid, or rows of different length")
    z = np.array(rows).T
    if "CELLSIDE" not in head:
        return z   # no geometry: on the model grid
    cs = head["CELLSIDE"]
    r = Raster(z, head.get("XORIGIN", 0.0), head.get("YORIGIN", 0.0), cs, cs)
    rot = head.get("ROTATION", 0.0)
    return r if rot == 0 else _rotated(r, rot)


def _read_esri(path):
    head, data = {}, []
    with open(path, encoding="latin-1") as fh:
        for line in fh:
            t = line.split()
            if not t:
                continue
            if t[0][0].isalpha():
                head[t[0].lower()] = float(t[1])
            else:
                data.append(line)
    nx, ny = int(head["ncols"]), int(head["nrows"])
    dx = head.get("cellsize", head.get("dx"))
    dy = head.get("cellsize", head.get("dy"))
    v = _numbers(" ".join(data))
    if v.size != nx * ny:
        raise ValueError(f"expected {nx * ny} values, found {v.size}")
    z = v.reshape(ny, nx)[::-1].T.copy()   # first row is north
    if "nodata_value" in head:
        z[z == head["nodata_value"]] = np.nan
    if "xllcenter" in head:
        x0, y0 = head["xllcenter"], head["yllcenter"]
    else:
        x0, y0 = head["xllcorner"] + dx / 2, head["yllcorner"] + dy / 2
    return Raster(z, x0, y0, dx, dy)


def _read_surfer(path):
    v = _numbers(open(path, encoding="latin-1").read().split(None, 1)[1])
    nx, ny = int(v[0]), int(v[1])
    xlo, xhi, ylo, yhi = v[2:6]
    z = v[8:]
    if z.size != nx * ny:
        raise ValueError(f"expected {nx * ny} values, found {z.size}")
    z = z.reshape(ny, nx).T.copy()   # first row is south
    z[np.abs(z) >= 1e38] = np.nan
    return Raster(z, xlo, ylo, (xhi - xlo) / max(nx - 1, 1), (yhi - ylo) / max(ny - 1, 1))


def _read_zmap(path):
    lines = [ln for ln in open(path, encoding="latin-1") if not ln.lstrip().startswith("!")]
    at = [i for i, ln in enumerate(lines) if ln.lstrip().startswith("@")]
    if len(at) < 2:
        raise ValueError("ZMAP+ header not found (two '@' lines)")
    head = ",".join(lines[at[0] + 1:at[1]])
    tok = [t.strip() for t in head.split(",")]
    null = float(tok[1]) if tok[1] else (float(tok[2]) if tok[2] else 1e30)
    num = [float(t) for t in tok[5:] if t]
    ny, nx = int(num[0]), int(num[1])
    xmin, xmax, ymin, ymax = num[2:6]
    v = _numbers("".join(lines[at[1] + 1:]))
    if v.size != nx * ny:
        raise ValueError(f"expected {nx * ny} values, found {v.size}")
    z = v.reshape(nx, ny)[:, ::-1].copy()   # by columns, each north to south
    z[np.isclose(z, null, rtol=1e-6)] = np.nan
    return Raster(z, xmin, ymin, (xmax - xmin) / max(nx - 1, 1), (ymax - ymin) / max(ny - 1, 1))


def _read_irap(path):
    v = _numbers(open(path, encoding="latin-1").read())
    ny, dx, dy = int(v[1]), v[2], v[3]
    xmin, ymin = v[4], v[6]
    nx, rot = int(v[8]), v[9]
    z = v[19:]
    if z.size != nx * ny:
        raise ValueError(f"expected {nx * ny} values, found {z.size}")
    z = z.reshape(ny, nx).T.copy()   # first row is south
    z[z >= 9999900] = np.nan
    r = Raster(z, xmin, ymin, dx, dy)
    return r if rot == 0 else _rotated(r, rot)


def _read_xyz(path):
    x, y, z = [], [], []
    for line in open(path, encoding="latin-1"):
        s = line.strip()
        if not s or s[0] in "#!":
            continue
        t = [u for u in _SPLIT.split(s) if u]
        try:
            a, b, c = float(t[0]), float(t[1]), float(t[2])
        except (ValueError, IndexError):
            continue   # a header line
        if math.isfinite(c) and abs(c) < 9999900:
            x.append(a), y.append(b), z.append(c)
    if len(x) < 3:
        raise ValueError("fewer than three X Y Z points")
    return Points(np.array(x), np.array(y), np.array(z))


def _rotated(r: Raster, deg) -> Points:
    """A rotated grid (clockwise degrees) as points in world coordinates."""
    nx, ny = r.z.shape
    i, j = np.meshgrid(np.arange(nx), np.arange(ny), indexing="ij")
    a = math.radians(deg)
    x = r.x0 + (i * r.dx) * math.cos(a) + (j * r.dy) * math.sin(a)
    y = r.y0 - (i * r.dx) * math.sin(a) + (j * r.dy) * math.cos(a)
    ok = np.isfinite(r.z)
    return Points(x[ok], y[ok], r.z[ok])


READERS = {"text": _read_text, "sedarch_grid": _read_sedarch_grid,
           "npy": lambda p: np.load(p).astype(float), "esri": _read_esri,
           "surfer": _read_surfer, "zmap": _read_zmap, "irap": _read_irap,
           "xyz": _read_xyz}


def read_raw(path, fmt=None):
    """The file as it is: an array (no geometry), a Raster or Points."""
    path = Path(path)
    if not path.exists():
        raise ValueError(f"file not found: {path}")
    fmt = fmt or detect_format(path)
    if fmt not in READERS:
        raise ValueError(f"unknown map format '{fmt}' (one of {', '.join(FORMATS)})")
    return READERS[fmt](path)


# ---------------------------------------------------------------------------
# On the model grid
# ---------------------------------------------------------------------------

def _fill_nearest(z):
    bad = ~np.isfinite(z)
    if not bad.any():
        return z
    if bad.all():
        raise ValueError("the map has no defined values")
    try:
        from scipy.ndimage import distance_transform_edt
        idx = distance_transform_edt(bad, return_distances=False, return_indices=True)
        return z[tuple(idx)]
    except ImportError:
        z = z.copy()
        z[bad] = np.nanmean(z)
        return z


def _resample(r: Raster, geo: Geometry):
    z = _fill_nearest(r.z)
    x, y = geo.nodes()
    nx, ny = z.shape
    if (nx, ny) == geo.shape and np.isclose(r.dx, geo.cellside) and \
            np.isclose(r.dy, geo.cellside) and np.isclose(r.x0, geo.x0) and np.isclose(r.y0, geo.y0):
        return z.copy()
    fi = np.clip((x - r.x0) / r.dx, 0, nx - 1)
    fj = np.clip((y - r.y0) / r.dy, 0, ny - 1)
    i0 = np.minimum(np.floor(fi).astype(int), max(nx - 2, 0))
    j0 = np.minimum(np.floor(fj).astype(int), max(ny - 2, 0))
    i1, j1 = np.minimum(i0 + 1, nx - 1), np.minimum(j0 + 1, ny - 1)
    ti, tj = (fi - i0)[:, None], (fj - j0)[None, :]
    a, b = z[np.ix_(i0, j0)], z[np.ix_(i1, j0)]
    c, d = z[np.ix_(i0, j1)], z[np.ix_(i1, j1)]
    return (1 - ti) * (1 - tj) * a + ti * (1 - tj) * b + (1 - ti) * tj * c + ti * tj * d


def _regrid_points(p: Points, geo: Geometry):
    x, y = geo.nodes()
    X, Y = np.meshgrid(x, y, indexing="ij")
    try:
        from scipy.interpolate import LinearNDInterpolator, NearestNDInterpolator
        xy = np.column_stack([p.x, p.y])
        z = LinearNDInterpolator(xy, p.z)(X, Y)
        out = ~np.isfinite(z)
        if out.any():
            z[out] = NearestNDInterpolator(xy, p.z)(X[out], Y[out])
        return z
    except ImportError:   # inverse-distance fallback without SciPy
        z = np.empty(X.size)
        q = np.column_stack([X.ravel(), Y.ravel()])
        for s in range(0, len(q), 2000):
            d2 = (q[s:s + 2000, 0:1] - p.x) ** 2 + (q[s:s + 2000, 1:2] - p.y) ** 2
            w = 1.0 / np.maximum(d2, 1e-12)
            z[s:s + 2000] = (w * p.z).sum(1) / w.sum(1)
        return z.reshape(X.shape)


def read_map(path, geo: Geometry, fmt=None, z_factor=1.0):
    """A map file on the model grid, (nx, ny). Fills what ``geo`` lacks."""
    raw = read_raw(path, fmt)
    if isinstance(raw, np.ndarray):
        if raw.ndim != 2:
            raise ValueError(f"expected a 2D grid, found shape {raw.shape}")
        if geo.shape is None:
            geo.nx, geo.ny = raw.shape
            geo.x0 = 0.0 if geo.x0 is None else geo.x0
            geo.y0 = 0.0 if geo.y0 is None else geo.y0
        if raw.shape != geo.shape:
            raise ValueError(f"grid is {raw.shape[0]} x {raw.shape[1]}, the model grid "
                             f"{geo.nx} x {geo.ny}; use a format with coordinates to resample")
        z = _fill_nearest(raw.astype(float))
    elif isinstance(raw, Raster):
        nx, ny = raw.z.shape
        geo.fit(raw.x0, raw.x0 + (nx - 1) * raw.dx, raw.y0, raw.y0 + (ny - 1) * raw.dy)
        z = _resample(raw, geo)
    else:
        geo.fit(raw.x.min(), raw.x.max(), raw.y.min(), raw.y.max())
        z = _regrid_points(raw, geo)
    return np.ascontiguousarray(z * float(z_factor))


def describe(path, fmt=None):
    """What a file holds, for the app's preview: format, size, extent, range."""
    fmt = fmt or detect_format(path)
    raw = read_raw(path, fmt)
    info = {"format": fmt, "label": FORMATS[fmt]}
    if isinstance(raw, np.ndarray):
        info.update(kind="grid", nx=raw.shape[0], ny=raw.shape[1], z=raw)
    elif isinstance(raw, Raster):
        nx, ny = raw.z.shape
        info.update(kind="grid", nx=nx, ny=ny, z=raw.z, x=[raw.x0, raw.x0 + (nx - 1) * raw.dx],
                    y=[raw.y0, raw.y0 + (ny - 1) * raw.dy], dx=raw.dx, dy=raw.dy)
    else:
        info.update(kind="points", count=int(raw.x.size), x=[raw.x.min(), raw.x.max()],
                    y=[raw.y.min(), raw.y.max()], points=raw)
    return info
