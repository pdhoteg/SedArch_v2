"""
hdf5_model.py  –  HDF5 files (.hdf5, .h5) for SedArchPostPro. Needs h5py.

Two kinds are read:

1. Stratigraphic model results with a property × time reference layout
   (as written by GPM-type process models):
     AGESET / TIMESET          ages of the time steps (years)
     PROPERTIES_REFERENCES     one dataset per property (TOP, SED1..SEDn,
                               SEALEVEL, ...); REF_<i>_<PROP> is an
                               (ntime, ntime) matrix of references to grids,
                               element [i, j] = surface or layer j as it is
                               at time i; REF_<i>_<PROP>_CONST holds the
                               value where the whole grid is one number
     XCORNERS, YCORNERS        the 4 corners of the grid
     NUMROWS, NUMCOLS, ZNULL   grid size and null value (file attributes)
     SED_DIAMETER              grain sizes (m)
   SedArchPostPro shows the deposit as it is at the last time: time step j has the
   surface TOP[last, j] and the sediment fractions SED<k>[last, j] of the
   layer below it, the sea level is SEALEVEL[j, 0]. Times are shown in ka.
   The other properties (EROSION, DEPODEPTH, WAVE_..., ERODABILITY...)
   can colour the surfaces: maps of a time step (only column 0 of the
   matrix used) are taken from [j, 0]; layer properties from [last, j],
   else [j, j].

2. Any other HDF5 file: the first 2-D numeric dataset is shown as one
   surface (cell side from a CELLSIDE / cellsize attribute, else 1).
"""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np

from .data_model import GridModel, TimeStep
from .surface_import import SurfaceError, fill_nulls, init_values

HDF5_EXTENSIONS = (".hdf5", ".h5", ".he5")
FILE_FILTER = "HDF5 (*.hdf5 *.h5 *.he5)"


def is_hdf5_file(path) -> bool:
    return Path(path).suffix.lower() in HDF5_EXTENSIONS


def _h5py():
    try:
        import h5py
    except ImportError:
        raise SurfaceError("Reading HDF5 needs the h5py package: "
                           "python -m pip install h5py") from None
    return h5py


def _text(v) -> str:
    if isinstance(v, (bytes, np.bytes_)):
        return v.decode("utf-8", "replace")
    return str(v)


def load_hdf5(path) -> GridModel:
    h5py = _h5py()
    path = Path(path)
    try:
        f = h5py.File(path, "r")
    except OSError as e:
        raise SurfaceError(f"'{path.name}' is not a readable HDF5 file: {e}") from e
    with f:
        if "PROPERTIES_REFERENCES" in f and ("AGESET" in f or "TIMESET" in f):
            return _StratModel(f, path).build()
        return _first_grid(f, path, h5py)


# ── stratigraphic model ───────────────────────────────────────────────────────

class _StratModel:
    def __init__(self, f, path: Path):
        self.f = f
        self.path = path
        self.znull = float(f.attrs.get("ZNULL", -1e12))
        self.ny = int(f.attrs.get("NUMROWS", 0))
        self.nx = int(f.attrs.get("NUMCOLS", 0))
        self.props = {}      # name -> (references dataset, constants array)
        for ref in f["PROPERTIES_REFERENCES"][()]:
            d = f[ref]
            name = _text(d.attrs.get("NAME", d.name.split("_", 2)[-1]))
            const = f[d.name + "_CONST"][()] if d.name + "_CONST" in f else None
            self.props[name.upper()] = (d, const)

    def grid(self, prop, i, j):
        """Grid of property prop at matrix element [i, j]; None if absent."""
        if prop not in self.props:
            return None
        refs, const = self.props[prop]
        if i >= refs.shape[0] or j >= refs.shape[1]:
            return None
        r = refs[i, j]
        if r:
            a = np.asarray(self.f[r][()], dtype=np.float64)
            a[~np.isfinite(a) | (a <= self.znull * 0.999)] = np.nan
            if a.shape != (self.ny, self.nx) and a.ndim == 2:
                self.ny, self.nx = a.shape
            return a
        if const is not None and np.isfinite(const[i, j]):
            return np.full((self.ny, self.nx), float(const[i, j]))
        return None

    def is_step_map(self, prop) -> bool:
        """Only column 0 of the matrix is used: one map per time step."""
        refs, const = self.props[prop]
        r = refs[()]
        if r.ndim != 2 or r.shape[1] < 2:
            return True
        if any(bool(x) for x in r[:, 1:].ravel()):
            return False
        return const is None or not np.isfinite(const[:, 1:]).any()

    def build(self) -> GridModel:
        f = self.f
        ages = np.asarray(f["AGESET" if "AGESET" in f else "TIMESET"][()],
                          dtype=np.float64)
        n = len(ages)
        last = n - 1
        if "TOP" not in self.props:
            raise SurfaceError(f"'{self.path.name}': no TOP property")
        nsed = 0
        while f"SED{nsed + 1}" in self.props:
            nsed += 1

        m = GridModel()
        m.filename = str(self.path)
        m.title = self.path.stem
        if "SED_DIAMETER" in f:
            m.sed_diameters = [float(f"{float(d) * 1000.0:.6g}")
                               for d in f["SED_DIAMETER"][()]]
        notes = [f"HDF5 model, {n} time steps, {nsed} sediments; "
                 "layers as preserved at the last time"]
        nfill = 0
        step_map = {p: self.is_step_map(p) for p in self.props}
        null_masks = {}
        for j in range(n):
            top = self.grid("TOP", last, j)
            if top is None:
                continue
            nfill += fill_nulls(top)
            seds = []
            for k in range(1, nsed + 1):
                s = self.grid(f"SED{k}", last, j)
                if s is None or not np.isfinite(s).any():
                    s = np.zeros_like(top)
                else:
                    fill_nulls(s)
                seds.append(s)
            sl = self.grid("SEALEVEL", j, 0)
            if sl is None:
                sl = self.grid("SEALEVEL", j, j)
            sea = float(np.nanmean(sl)) if sl is not None and np.isfinite(sl).any() else 0.0
            props = {}
            for name in self.props:
                if name in ("TOP", "SEALEVEL") or (
                        name.startswith("SED") and name[3:].isdigit()):
                    continue
                # Maps of step j; layer properties as preserved
                for (a, b) in (((j, 0),) if step_map[name]
                               else ((last, j), (j, j))):
                    g = self.grid(name, a, b)
                    if g is not None and np.isfinite(g).any():
                        if not np.isfinite(g).all():
                            null_masks[(j, name)] = ~np.isfinite(g)
                            fill_nulls(g)
                        props[name] = g
                        break
            m.time_steps.append(TimeStep(round(ages[j] / 1000.0, 6), sea, top,
                                         seds, props))
        if not m.time_steps:
            raise SurfaceError(f"'{self.path.name}': no TOP surfaces")
        m.prop_nulls = null_masks
        if nfill:
            notes.append(f"{nfill} null nodes filled from the nearest node")

        ny, nx = m.time_steps[0].top.shape
        m.ny, m.nx = ny - 1, nx - 1
        if "XCORNERS" in f and "YCORNERS" in f:
            xc = np.asarray(f["XCORNERS"][()], dtype=np.float64)
            yc = np.asarray(f["YCORNERS"][()], dtype=np.float64)
            ex, ey = xc[1] - xc[0], yc[1] - yc[0]
            m.cell_side = math.hypot(ex, ey) / max(nx - 1, 1)
            m.grid_orig_x, m.grid_orig_y = float(xc[0]), float(yc[0])
            m.grid_rotation = 0.0 - math.degrees(math.atan2(ey, ex))  # clockwise
        m.source_info = "; ".join(notes)
        return m


# ── any other HDF5 file ───────────────────────────────────────────────────────

def _first_grid(f, path: Path, h5py) -> GridModel:
    found = []

    def visit(name, obj):
        if (isinstance(obj, h5py.Dataset) and obj.ndim == 2
                and obj.dtype.kind in "fiu" and min(obj.shape) >= 2):
            found.append(obj)
            return True          # stop at the first one
        return None

    f.visititems(visit)
    if not found:
        raise SurfaceError(f"'{path.name}': no 2-D grid in the HDF5 file")
    d = found[0]
    z = np.asarray(d[()], dtype=np.float64)
    attrs = {k.lower(): v for k, v in {**dict(f.attrs), **dict(d.attrs)}.items()}
    for key in ("_fillvalue", "missing_value", "nodata", "znull"):
        if key in attrs:
            z[z == float(np.ravel(attrs[key])[0])] = np.nan
    z[~np.isfinite(z)] = np.nan
    if not np.isfinite(z).any():
        raise SurfaceError(f"'{path.name}': the grid {d.name} has no values")
    nfill = fill_nulls(z)

    m = GridModel()
    m.filename = str(path)
    m.title = f"{path.name} {d.name}"
    for key in ("cellside", "cellsize", "cell_side", "dx"):
        if key in attrs:
            m.cell_side = float(np.ravel(attrs[key])[0])
            break
    else:
        m.cell_side = 1.0
    m.ny, m.nx = z.shape[0] - 1, z.shape[1] - 1
    info = [f"HDF5 dataset {d.name}"]
    if nfill:
        info.append(f"{nfill} null nodes filled from the nearest node")
    m.source_info = "; ".join(info)
    m.time_steps.append(TimeStep(0.0, 0.0, z, []))
    init_values(m, d.name.split("/")[-1])
    return m
