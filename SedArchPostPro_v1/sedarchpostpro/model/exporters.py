"""
exporters.py  –  Export a loaded model from SedArchPostPro.

  GPM HDF5     export_gpm()       property × time reference layout of GPM
                                  results (as in PlatformReworked.hdf5),
                                  readable by SedArchPostPro and GPM-reading programs
  ParaView     export_paraview()  .pvd time series of VTK structured grids
                                  (.vts, one per written step, + sea-level
                                  planes), one .vts of the final state or a
                                  NetCDF (.nc) of all steps, written by
                                  the export package as the modelexport tool does
  QGIS         export_geotiff()   one GeoTIFF per property, one band per time
                                  step (band names "T = ... ka"); georeferenced
                                  with the grid origin, cell side and rotation,
                                  optional EPSG code
  CSV          export_csv()       one .csv per property: a row per node
                                  (IX, IY, X, Y) and a column per time step

Grids are nodes: (ny+1, nx+1), south row first. World coordinates of node
(ix, iy):  x = x0 + (ix c - iy s) cs,  y = y0 + (ix s + iy c) cs  with
c = cos(-rotation), s = sin(-rotation) (rotation in degrees clockwise).
Times of SedArchPostPro models are in ka.
"""

from __future__ import annotations

import datetime
import json
import math
import os
import re
import struct
import uuid
from pathlib import Path
from typing import Callable

import numpy as np

from .data_model import GridModel

F32 = np.float32


class ExportError(Exception):
    pass


# ── geometry ──────────────────────────────────────────────────────────────────

def _cs_rot(m: GridModel):
    r = math.radians(-m.grid_rotation)
    return math.cos(r), math.sin(r), float(m.cell_side)


def node_world(m: GridModel):
    """World x, y of the nodes, (ny+1, nx+1) each."""
    ny, nx = m.time_steps[0].top.shape
    c, s, cs = _cs_rot(m)
    ix, iy = np.meshgrid(np.arange(nx, dtype=np.float64),
                         np.arange(ny, dtype=np.float64))
    return (m.grid_orig_x + (ix * c - iy * s) * cs,
            m.grid_orig_y + (ix * s + iy * c) * cs)


def _corner_xy(m: GridModel, ix: float, iy: float):
    c, s, cs = _cs_rot(m)
    return (m.grid_orig_x + (ix * c - iy * s) * cs,
            m.grid_orig_y + (ix * s + iy * c) * cs)


# ── surfaces ──────────────────────────────────────────────────────────────────

def _surface_values(m: GridModel, t: int) -> np.ndarray:
    """Surface of step t as values (an imported surface: its values as read,
    whatever the display)."""
    if m.surface_values is not None and m.nsteps == 1:
        return np.asarray(m.surface_values, dtype=np.float64)
    return np.asarray(m.time_steps[t].top, dtype=np.float64)


def eroded(m: GridModel, last: int) -> list:
    """Surfaces 0..last, each eroded by the later surfaces up to last (of a
    SedArch result: where they lie at the end of step last)"""
    if m.surface_values is not None and m.nsteps == 1:
        return [_surface_values(m, 0)]
    return [np.asarray(z, np.float64) for z in m.horizons(last)]


# ── properties for the map exports (QGIS, CSV) ───────────────────────────────

def safe_name(name: str) -> str:
    s = re.sub(r"[^A-Za-z0-9_.-]+", "_", name).strip("_")
    return s or "value"


def export_properties(m: GridModel) -> list[tuple[str, str, Callable]]:
    """(name, description, values(t) -> grid or None) of each property."""
    out = []
    if m.surface_values is not None and m.nsteps == 1:
        name = m.z_prop or "VALUE"
        out.append((safe_name(name).upper(), name,
                    lambda t: _surface_values(m, 0)))
    else:
        out.append(("SURFACE", "Surface at the end of the step (not eroded)",
                    lambda t: _surface_values(m, t)))
    if m.nsteps > 1:
        final = eroded(m, m.nsteps - 1)
        out.append(("HORIZON", "Surface eroded by all later surfaces",
                    lambda t: final[t]))
        out.append(("THICKNESS", "Final thickness of the layer of the step",
                    lambda t: (final[t] - final[t - 1]) if t
                    else np.zeros_like(final[0])))
    for k in range(m.nsed):
        d = (f" ({m.sed_diameters[k]:g} mm)" if k < len(m.sed_diameters)
             else "")
        out.append((f"SED{k + 1}", f"Fraction of sediment {k + 1}{d}",
                    lambda t, k=k: (m.time_steps[t].seds[k]
                                    if k < len(m.time_steps[t].seds)
                                    else None)))
    seen = []
    for ts in m.time_steps:
        for p in ts.props:
            if p not in seen and p != m.z_prop:
                seen.append(p)
    for p in seen:
        out.append((safe_name(p), p,
                    lambda t, p=p: prop_map(m, t, p)))
    return out


def _steps(m: GridModel, steps) -> list[int]:
    return list(range(m.nsteps)) if steps is None else list(steps)


# ── GPM HDF5 ──────────────────────────────────────────────────────────────────

ZNULL = F32(-1e12)
_DISPLAY = {"EROSION": "Erosion", "SEALEVEL": "Sea level",
            "DEPODEPTH": "Depth of deposition",
            "WAVE_TRAVEL_TIME": "Wave travel time",
            "WAVE_ENERGY_DISSIP": "Wave energy dissipation",
            "WATER_BOTTOM_VELOCITY": "Water bottom velocity"}
for _a in ("X", "Y", "Mag"):
    _DISPLAY.update({f"TOP_SLOPE_{_a.upper()}": f"Top slope {_a}",
                     f"WAVE_DIR_{_a.upper()}": f"Wave direction {_a}",
                     f"WAVE_VEL_EFF_{_a.upper()}":
                         f"Wave effective velocity {_a}",
                     f"WAVE_LONGSHORE_DIR_{_a.upper()}":
                         f"Wave longshore direction {_a}",
                     f"WAVE_LONGSHORE_VEL_{_a.upper()}":
                         f"Wave longshore velocity {_a}"})
_TEMPLATE = {"TOP": "elevation depth", "EROSION": "distance",
             "SEALEVEL": "elevation depth", "DEPODEPTH": "elevation depth",
             "WAVE_TRAVEL_TIME": "second", "WAVE_ENERGY_DISSIP": "fraction",
             "WATER_BOTTOM_VELOCITY": "velocity"}
for _a in ("X", "Y", "MAG"):
    _TEMPLATE.update({f"TOP_SLOPE_{_a}": "fraction",
                      f"WAVE_DIR_{_a}": "fraction",
                      f"WAVE_VEL_EFF_{_a}": "wave intensity",
                      f"WAVE_LONGSHORE_DIR_{_a}": "fraction",
                      f"WAVE_LONGSHORE_VEL_{_a}": "velocity"})


def _template(name: str) -> str:
    n = name.upper()
    if n in _TEMPLATE:
        return _TEMPLATE[n]
    if "VEL" in n:
        return "velocity"
    if "TIME" in n:
        return "second"
    if "THICK" in n or "EROS" in n:
        return "distance"
    if "DEPTH" in n or "ELEV" in n or "TOP" in n or "BATHY" in n:
        return "elevation depth"
    return "fraction"


def _display(name: str) -> str:
    if name in _DISPLAY:
        return _DISPLAY[name]
    return name.replace("_", " ").capitalize()


def _sed_guid(m: GridModel, k: int) -> str:
    key = f"SedArchPostPro/{m.title}/SED{k + 1}"
    return "://SedimentDataSource/" + str(uuid.uuid5(uuid.NAMESPACE_URL, key))


def _slope(z: np.ndarray, cs: float, axis: int) -> np.ndarray:
    """-dz/dx (axis 1) or -dz/dy (axis 0), centred, one-sided at the edges."""
    return (-np.gradient(z.astype(np.float64), cs, axis=axis)).astype(F32)


def prop_map(m: GridModel, t: int, p: str):
    """Map p of step t, NaN where the file had no value (None if absent)."""
    g = m.time_steps[t].props.get(p)
    mask = m.prop_nulls.get((t, p))
    if g is None or mask is None or mask.shape != g.shape:
        return g
    g = np.array(g, dtype=np.float64)
    g[mask] = np.nan
    return g


def _export_date() -> str:
    """Now, or SOURCE_DATE_EPOCH (UTC) for reproducible files."""
    e = os.environ.get("SOURCE_DATE_EPOCH", "").strip()
    if e.isdigit():
        d = datetime.datetime.fromtimestamp(int(e), datetime.timezone.utc)
    else:
        d = datetime.datetime.now()
    return d.strftime("%Y-%m-%dT%H:%M:%S")


def export_gpm(m: GridModel, path, progress: Callable | None = None) -> None:
    try:
        import h5py
    except ImportError:
        raise ExportError("GPM HDF5 export needs the h5py package") from None
    h5t, h5s, h5a = h5py.h5t, h5py.h5s, h5py.h5a
    n = m.nsteps
    if n == 0:
        raise ExportError("The model has no time steps")
    tops = [_surface_values(m, t).astype(F32) for t in range(n)]
    nrows, ncols = tops[0].shape
    nsed = m.nsed
    cs = float(m.cell_side)
    sl = [float(ts.sea_level) for ts in m.time_steps]

    def str_attr(obj, name: str, s: str):
        b = s.encode("ascii", "replace")
        tid = h5t.C_S1.copy()
        tid.set_size(len(b) + 1)
        tid.set_strpad(h5t.STR_NULLTERM)
        aid = h5a.create(obj.id, name.encode(), tid, h5s.create(h5s.SCALAR))
        aid.write(np.array(b, dtype=f"S{len(b) + 1}"), mtype=tid)

    # Properties in the order of GPM results
    names = ["TOP"]
    for k in range(nsed):
        names += [f"SED{k + 1}", f"ERODABILITY{k + 1}"]
    names += ["EROSION", "SEALEVEL", "DEPODEPTH"]
    extra = []
    # The props of the step that has most of them, in their order, first
    for ts in sorted(m.time_steps, key=lambda ts: -len(ts.props)):
        for p in ts.props:
            if (p not in names and p not in extra and p != m.z_prop
                    and not re.match(r"^(SED|ERODABILITY)\d+$", p)):
                extra.append(p)
    slopes = ["TOP_SLOPE_X", "TOP_SLOPE_Y", "TOP_SLOPE_MAG"]
    names += extra + [p for p in slopes if p not in extra]
    extra = [p for p in extra if p not in slopes]
    np_ = len(names)

    f = h5py.File(path, "w")
    try:
        f.attrs.create("BASE_ERODABILITY", F32(0.1))
        str_attr(f, "COORD_SYS_REFERENCE", "")
        f.attrs.create("NODORDER", np.int32(0))
        f.attrs.create("NUMCOLS", np.int32(ncols))
        f.attrs.create("NUMROWS", np.int32(nrows))
        str_attr(f, "VERSION", "2.0.0.0")
        f.attrs.create("ZNULL", ZNULL)

        refs = {p: np.empty((n, n), dtype=h5py.ref_dtype) for p in names}
        const = {p: np.full((n, n), np.nan, dtype=F32) for p in names}
        stats = {p: np.full((n, 2), ZNULL, dtype=F32) for p in names}
        grid_refs = []
        counter = [0]

        def grid(label: str, a) -> object:
            name = f"GREF_{counter[0]}_{label}"
            counter[0] += 1
            a = np.asarray(a, dtype=F32)
            if not np.isfinite(a).all():
                a = np.where(np.isfinite(a), a, ZNULL).astype(F32)
            ds = f.create_dataset(name, data=a)
            grid_refs.append(ds.ref)
            return ds.ref

        def stat(p, t, arrays):
            v = [np.asarray(a, dtype=F32).ravel() for a in arrays]
            v = np.concatenate(v) if v else np.empty(0, F32)
            v = v[np.isfinite(v)]
            if v.size:
                stats[p][t] = (v.min(), v.max())

        # Base layer (column 0) of the fractions: constants when uniform
        base_frac = []
        for k in range(nsed):
            s0 = (m.time_steps[0].seds[k] if k < len(m.time_steps[0].seds)
                  else None)
            if s0 is None:
                base_frac.append(0.0)
            elif np.allclose(s0, s0.flat[0]):
                base_frac.append(float(s0.flat[0]))
            else:
                base_frac.append(grid(f"sed{k + 1}_0.0", s0))
        z_prev = None                       # surfaces at the previous time
        top_ref_prev = []
        slopes = {}
        for t in range(n):
            if progress:
                progress(t, n)
            # TOP: surfaces 0..t eroded by the surfaces up to t
            z = [np.asarray(a, F32) for a in eroded(m, t)]
            row = []
            for j in range(t + 1):
                if t == 0:
                    r = grid("TOP_base0", z[0])
                elif j < t and np.array_equal(z[j], z_prev[j]):
                    r = top_ref_prev[j]     # not eroded: same grid
                else:
                    r = grid(f"top_{t}.{j}", z[j])
                refs["TOP"][t, j] = r
                row.append(r)
            stat("TOP", t, z)
            z_prev, top_ref_prev = z, row
            ts = m.time_steps[t]
            # Fractions and erodabilities
            for k in range(nsed):
                sp, ep = f"SED{k + 1}", f"ERODABILITY{k + 1}"
                b = base_frac[k]
                if isinstance(b, float):
                    const[sp][t, 0] = b
                else:
                    refs[sp][t, 0] = b
                const[ep][t, 0] = 0.1
                if t >= 1:
                    s = ts.seds[k] if k < len(ts.seds) else None
                    if s is None:
                        s = np.zeros((nrows, ncols))
                    rs = grid(f"sed{k + 1}_{t}.{t}", s)
                    re_ = grid(f"erodability{k + 1}_{t}.{t}",
                               np.ones((nrows, ncols), F32))
                    for r in range(t, n):
                        refs[sp][r, t] = rs
                        refs[ep][r, t] = re_
                lay = [m.time_steps[j].seds[k] for j in range(1, t + 1)
                       if k < len(m.time_steps[j].seds)]
                base = [np.array([b])] if isinstance(b, float) else \
                       [m.time_steps[0].seds[k]]
                stat(sp, t, base + lay)
                stat(ep, t, [np.array([0.1])]
                     + ([np.array([1.0])] if t >= 1 else []))
            # Sea level
            const["SEALEVEL"][t, 0] = sl[t]
            stat("SEALEVEL", t, [np.array([sl[t]])])
            # Maps of the step
            if t >= 1:
                e = prop_map(m, t, "EROSION")
                if e is None:
                    e = np.minimum(tops[t] - tops[t - 1], 0.0)
                elif np.any(e > 0):
                    # SedArch writes the eroded thickness (positive); the
                    # GPM layout holds erosion as a negative number
                    e = np.where(e > 0, -e, e)
                refs["EROSION"][t, 0] = grid(f"erosion_{t}", e)
                stat("EROSION", t, [e])
                d = prop_map(m, t, "DEPODEPTH")
                if d is None:
                    d = tops[t] - F32(sl[t])
                refs["DEPODEPTH"][t, 0] = grid(f"depodepth_{t}", d)
                stat("DEPODEPTH", t, [d])
            for p in extra if t >= 1 else ():
                g = prop_map(m, t, p)
                if g is not None and g.shape == (nrows, ncols):
                    refs[p][t, 0] = grid(f"{p.lower()}_{t}", g)
                    stat(p, t, [g])
            if t == 0:
                for p in ("TOP_SLOPE_X", "TOP_SLOPE_Y"):
                    const[p][0, 0] = 0.0
                    stats[p][0] = (0.0, 0.0)
            else:
                sx = prop_map(m, t, "TOP_SLOPE_X")
                sy = prop_map(m, t, "TOP_SLOPE_Y")
                sx = _slope(tops[t], cs, 1) if sx is None else sx
                sy = _slope(tops[t], cs, 0) if sy is None else sy
                sm = prop_map(m, t, "TOP_SLOPE_MAG")
                sm = (np.sqrt(np.asarray(sx, np.float64) ** 2
                              + np.asarray(sy, np.float64) ** 2)
                      if sm is None else sm)
                for p, g in (("TOP_SLOPE_X", sx), ("TOP_SLOPE_Y", sy),
                             ("TOP_SLOPE_MAG", sm)):
                    refs[p][t, 0] = grid(f"{p.lower()}_{t}", g)
                    stat(p, t, [g])

        prop_refs, stat_refs = [], []
        for i, p in enumerate(names):
            cds = f.create_dataset(f"REF_{i}_{p}_CONST", data=const[p])
            rds = f.create_dataset(f"REF_{i}_{p}", data=refs[p],
                                   dtype=h5py.ref_dtype)
            rds.attrs.create("CONSTANTS_REF", cds.ref, dtype=h5py.ref_dtype)
            str_attr(rds, "NAME", p)
            prop_refs.append(rds.ref)
            sds = f.create_dataset(f"STATREF_{i}_{p}", data=stats[p])
            str_attr(sds, "NAME", p)
            stat_refs.append(sds.ref)

        vstr = h5py.string_dtype("ascii")
        disp = []
        for p in names:
            mm = re.match(r"^(SED|ERODABILITY)(\d+)$", p)
            if mm:
                k = int(mm.group(2)) - 1
                sname = (f"SED{k + 1} {m.sed_diameters[k]:g} mm"
                         if k < len(m.sed_diameters) else f"SED{k + 1}")
                disp.append(sname if mm.group(1) == "SED"
                            else "Erodability " + sname)
            else:
                disp.append(_display(p))
        guids = [_sed_guid(m, k) for k in range(nsed)]
        sed_disp = [disp[names.index(f"SED{k + 1}")] for k in range(nsed)]
        history = json.dumps({"Process": "SedArchPostPro export",
                              "Source": Path(m.filename).name,
                              "Date": _export_date()})
        f.create_dataset("AGESET", data=np.array(
            [ts.time * 1000.0 for ts in m.time_steps], dtype=np.float64))
        base_guids = [g for g, b in zip(guids, base_frac)
                      if not isinstance(b, float) or b > 0]
        if base_guids:
            f.create_dataset("BASE_LAYER_MAP", data=np.array(
                base_guids, dtype=object), dtype=vstr)
        f.create_dataset("GRID_REFERENCES", data=np.array(
            grid_refs, dtype=h5py.ref_dtype))
        f.create_dataset("HISTORY", data=np.array([history], dtype=object),
                         dtype=vstr)
        f.create_dataset("ISNODAL", data=np.zeros(np_, dtype=np.int32))
        f.create_dataset("PROPERTIES_REFERENCES", data=np.array(
            prop_refs, dtype=h5py.ref_dtype))
        f.create_dataset("PROP_DISPLAY_NAME", data=np.array(
            [names, disp], dtype=object), dtype=vstr)
        f.create_dataset("PROP_TEMPLATE_ID", data=np.array(
            [names, [_template(p) for p in names]], dtype=object), dtype=vstr)
        if nsed:
            f.create_dataset("SED_DIAMETER", data=np.array(
                [(m.sed_diameters[k] if k < len(m.sed_diameters) else 0.0)
                 / 1000.0 for k in range(nsed)], dtype=F32))
            f.create_dataset("SED_PROP_MAP", data=np.array(
                [guids, sed_disp, [f"SED{k + 1}" for k in range(nsed)]],
                dtype=object), dtype=vstr)
        f.create_dataset("STATISTICS_REFERENCES", data=np.array(
            stat_refs, dtype=h5py.ref_dtype))
        f.create_dataset("TIMESET", data=np.array(
            [ts.time * 1000.0 for ts in m.time_steps], dtype=np.float64))
        cx, cy = zip(*[_corner_xy(m, a, b) for a, b in
                       ((0, 0), (ncols - 1, 0), (ncols - 1, nrows - 1),
                        (0, nrows - 1))])
        f.create_dataset("XCORNERS", data=np.array(cx, dtype=F32))
        f.create_dataset("YCORNERS", data=np.array(cy, dtype=F32))
    finally:
        f.close()


# ── ParaView and NetCDF (through the export package) ──────────────────────────────

def to_result(m: GridModel):
    """The model as a core Result: surfaces and maps indexed [k, x, y]."""
    from ..core.result import Grid, Result
    ny, nx = m.time_steps[0].top.shape
    n = len(m.time_steps)
    names = [f"SED{k + 1}" for k in range(m.nsed)]
    for ts in m.time_steps:
        for p in ts.props:
            if p not in names and p != m.z_prop:
                names.append(p)
    maps = {p: np.full((n, nx, ny), np.nan) for p in names}
    surface = np.empty((n, nx, ny))
    for t, ts in enumerate(m.time_steps):
        surface[t] = np.asarray(_surface_values(m, t), float).T \
            if m.result is None else m.result.surface[t]
        for k, g in enumerate(ts.seds):
            maps[f"SED{k + 1}"][t] = np.asarray(g, float).T
        for p in names[m.nsed:]:
            g = prop_map(m, t, p)
            if g is not None and np.shape(g) == (ny, nx):
                maps[p][t] = np.asarray(g, float).T
    return Result(
        grid=Grid(nx, ny, float(m.cell_side), float(m.grid_orig_x),
                  float(m.grid_orig_y), float(m.grid_rotation)),
        time=np.array([ts.time for ts in m.time_steps], float),
        sealevel=np.array([ts.sea_level if m.has_sea else 0.0
                           for ts in m.time_steps], float),
        surface=surface, maps=maps, title=m.title,
        diameters=np.asarray(m.sed_diameters, float),
        volumes={} if m.result is None else dict(m.result.volumes))


def export_paraview(m: GridModel, path, every: int = 1) -> list[Path]:
    """.pvd: time series (every n-th step and the last); .vts: final state;
    .nc: NetCDF of all steps. Returns the files written."""
    from ..core.result import ToolError
    from ..export import export_result
    path = Path(path)
    if path.suffix.lower() not in (".pvd", ".vts", ".nc"):
        path = path.with_suffix(".pvd")
    try:
        export_result(to_result(m), str(path), max(1, int(every)))
    except ToolError as e:
        raise ExportError(str(e)) from None
    if path.suffix.lower() != ".pvd":
        return [path]
    files = re.findall(r'file="([^"]+)"', path.read_text())
    return [path] + [path.parent / f for f in files]


# ── QGIS (GeoTIFF) ────────────────────────────────────────────────────────────

def _geotiff(path, bands: list, matrix: list, names: list,
             epsg: int | None, nodata: float = -9999.0) -> None:
    """Float32 GeoTIFF, one band per array (rows north first), bands stored
    as separate planes. matrix: ModelTransformation (16 numbers, raster
    (column, row) of pixel centres -> world x, y)."""
    h, w = bands[0].shape
    nb = len(bands)
    data = [np.where(np.isfinite(b), b, nodata).astype("<f4").tobytes()
            for b in bands]
    meta = "<GDALMetadata>" + "".join(
        f'<Item name="DESCRIPTION" sample="{i}" role="description">'
        f'{nm}</Item>' for i, nm in enumerate(names)) + "</GDALMetadata>"
    keys = [(1024, 0, 1, 1),          # GTModelType: projected
            (1025, 0, 1, 2)]          # GTRasterType: PixelIsPoint
    if epsg:
        keys.append((3072, 0, 1, int(epsg)))
    else:
        keys.append((3076, 0, 1, 9001))   # linear units: metre
    geokeys = [1, 1, 0, len(keys)] + [v for k in keys for v in k]
    tags = []                          # (tag, type, values)

    def add(tag, typ, vals):
        tags.append((tag, typ, vals))

    SHORT, LONG, ASCII, DOUBLE = 3, 4, 2, 12
    add(256, LONG, [w])
    add(257, LONG, [h])
    add(258, SHORT, [32] * nb)
    add(259, SHORT, [1])
    add(262, SHORT, [1])
    add(273, LONG, [0] * nb)           # strip offsets, filled in below
    add(277, SHORT, [nb])
    add(278, LONG, [h])
    add(279, LONG, [len(d) for d in data])
    add(284, SHORT, [2])
    if nb > 1:
        add(338, SHORT, [0] * (nb - 1))
    add(339, SHORT, [3] * nb)
    add(34264, DOUBLE, matrix)
    add(34735, SHORT, geokeys)
    add(42112, ASCII, meta)
    add(42113, ASCII, f"{nodata:g}")
    tags.sort()
    size = {SHORT: 2, LONG: 4, ASCII: 1, DOUBLE: 8}
    fmt = {SHORT: "H", LONG: "I", DOUBLE: "d"}

    def payload(typ, vals):
        if typ == ASCII:
            return vals.encode("ascii", "replace") + b"\0"
        return struct.pack("<" + fmt[typ] * len(vals), *vals)

    ifd_off = 8
    ifd_len = 2 + 12 * len(tags) + 4
    extra_off = ifd_off + ifd_len
    # lay out the out-of-line values, then the image data
    extras, pos = [], extra_off
    for tag, typ, vals in tags:
        p = payload(typ, vals)
        if len(p) > 4:
            pos += pos % 2
            extras.append((tag, pos, p))
            pos += len(p)
    pos += (-pos) % 8
    offsets, dpos = [], pos
    for d in data:
        offsets.append(dpos)
        dpos += len(d)
    tags = [(t, ty, offsets if t == 273 else v) for t, ty, v in tags]
    extras, pos = [], extra_off
    for tag, typ, vals in tags:
        p = payload(typ, vals)
        if len(p) > 4:
            pos += pos % 2
            extras.append((tag, pos, p))
            pos += len(p)
    where = {t: (o, p) for t, o, p in extras}
    out = bytearray(b"II*\0" + struct.pack("<I", ifd_off))
    out += struct.pack("<H", len(tags))
    for tag, typ, vals in tags:
        cnt = len(vals) + 1 if typ == ASCII else len(vals)
        if tag in where:
            out += struct.pack("<HHII", tag, typ, cnt, where[tag][0])
        else:
            p = payload(typ, vals)
            out += struct.pack("<HHI", tag, typ, cnt) + p.ljust(4, b"\0")
    out += struct.pack("<I", 0)
    for tag, o, p in extras:
        out += b"\0" * (o - len(out))
        out += p
    out += b"\0" * (offsets[0] - len(out))
    for d in data:
        out += d
    Path(path).write_bytes(bytes(out))


def _raster_matrix(m: GridModel) -> list:
    """ModelTransformation: raster (column I, row J; row 0 = north) of the
    node grid -> world x, y."""
    nrows = m.time_steps[0].top.shape[0]
    c, s, cs = _cs_rot(m)
    x0 = m.grid_orig_x - (nrows - 1) * s * cs
    y0 = m.grid_orig_y + (nrows - 1) * c * cs
    return [c * cs, s * cs, 0.0, x0,
            s * cs, -c * cs, 0.0, y0,
            0.0, 0.0, 0.0, 0.0,
            0.0, 0.0, 0.0, 1.0]


def _time_label(m: GridModel, t: int) -> str:
    ts = m.time_steps[t]
    return f"T = {ts.time:g} ka" if m.nsteps > 1 else "value"


def export_geotiff(m: GridModel, base, props: list[str], steps=None,
                   epsg: int | None = None) -> list[Path]:
    """One GeoTIFF per property (base_<PROP>.tif), one band per step."""
    base = Path(base)
    if base.suffix.lower() in (".tif", ".tiff"):
        base = base.with_suffix("")
    table = {n: fn for n, _, fn in export_properties(m)}
    props = list(dict.fromkeys(props))
    mat = _raster_matrix(m)
    steps = _steps(m, steps)
    out = []
    for p in props:
        fn = table[p]
        bands, names = [], []
        for t in steps:
            g = fn(t)
            if g is None:
                continue
            bands.append(np.asarray(g, dtype=np.float64)[::-1])  # north first
            names.append(_time_label(m, t))
        if not bands:
            continue
        path = base.with_name(f"{base.name}_{p}.tif")
        _geotiff(path, bands, mat, names, epsg)
        out.append(path)
    if not out:
        raise ExportError("None of the chosen properties has values")
    return out


# ── CSV ───────────────────────────────────────────────────────────────────────

def export_csv(m: GridModel, base, props: list[str], steps=None) -> list[Path]:
    """One CSV per property (base_<PROP>.csv): IX, IY, X, Y and one column
    per time step; empty where there is no value."""
    base = Path(base)
    if base.suffix.lower() == ".csv":
        base = base.with_suffix("")
    table = {n: fn for n, _, fn in export_properties(m)}
    props = list(dict.fromkeys(props))
    X, Y = node_world(m)
    ny, nx = X.shape
    iy, ix = np.mgrid[0:ny, 0:nx]
    steps = _steps(m, steps)
    out = []
    for p in props:
        fn = table[p]
        cols, heads = [], []
        for t in steps:
            g = fn(t)
            if g is None:
                continue
            cols.append(np.asarray(g, dtype=np.float64).ravel())
            heads.append(f"T={m.time_steps[t].time:g}ka" if m.nsteps > 1
                         else p)
        if not cols:
            continue
        path = base.with_name(f"{base.name}_{p}.csv")
        with open(path, "w", newline="") as fh:
            fh.write("IX,IY,X,Y," + ",".join(heads) + "\n")
            vals = np.stack(cols, axis=1)
            for i in range(nx * ny):
                row = vals[i]
                fh.write(f"{ix.flat[i]},{iy.flat[i]},{X.flat[i]:.3f},"
                         f"{Y.flat[i]:.3f},"
                         + ",".join("" if not np.isfinite(v) else f"{v:.7g}"
                                    for v in row) + "\n")
        out.append(path)
    if not out:
        raise ExportError("None of the chosen properties has values")
    return out
