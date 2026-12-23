"""
surface_import.py  –  Surfaces from other programs, shown by SedArchPostPro.

Files read (the format is found from the content, the extension only
helps for the binary ones):

  X Y Z text      .xyz .txt .dat .csv .pts and EarthVision .evg: the first
                  three numbers of each line (blanks, tabs, commas or
                  semicolons between them); lines starting with # or ! and
                  lines not starting with a number are skipped
  IRAP classic    ASCII grid (first number -996), .irap .gri .txt
  IRAP binary     RMS binary grid (Fortran records, big-endian), .gri .irapbin
  Surfer          .grd: DSAA (ASCII), DSBB (Surfer 6 binary), DSRB (Surfer 7)
  ESRI ASCII      .asc: ncols / nrows / xllcorner ... header
  ZMAP+           .zmap .zmp .dat: @ header block, values by column

A grid file is shown node for node (cells that are not square are resampled
to square cells). X Y Z points on a regular lattice are placed on it the
same way; scattered points are resampled on a square grid by linear
interpolation on their Delaunay triangulation (as SedArch imports a
bathymetry), nodes outside the data taking the value of the nearest point.
Null nodes are filled from the nearest defined node and the grid is cut to
the extent of the defined nodes. Grids larger than MAX_NODES nodes a side
are thinned for display.

z is multiplied by zfactor (-1 for depths positive downwards).
"""

from __future__ import annotations

import math
import re
import struct
from pathlib import Path

import numpy as np

from .data_model import GridModel, TimeStep
from .triangulation import Triangulation

MAX_NODES = 800              # display limit, nodes along a side
MAX_SCATTER_NODES = 400      # resampled scattered points, nodes along a side

IRAP_NULL = 9999900.0
SURFER_NULL = 1.70141e38

# Extensions SedArchPostPro hands to this module (lower case)
SURFACE_EXTENSIONS = (".xyz", ".evg", ".csv", ".txt", ".dat", ".pts",
                      ".irap", ".gri", ".irapbin", ".grd", ".asc",
                      ".zmap", ".zmp")

FILE_FILTER = ("Surfaces (*.xyz *.evg *.csv *.txt *.dat *.pts *.irap *.gri "
               "*.irapbin *.grd *.asc *.zmap *.zmp)")


class SurfaceError(Exception):
    pass


def is_surface_file(path) -> bool:
    return Path(path).suffix.lower() in SURFACE_EXTENSIONS


# ── what a file holds ─────────────────────────────────────────────────────────

class Lattice:
    """Nodes of a regular grid: z[iy, ix] (south row first, NaN = null).
    Node (ix, iy) is at
      x = x0 + ix dx cos(r) + iy dy sin(r)
      y = y0 - ix dx sin(r) + iy dy cos(r)
    with r = rotation in degrees clockwise (as in SedArch)."""

    def __init__(self, z, x0, y0, dx, dy, rotation=0.0):
        self.z = np.asarray(z, dtype=np.float64)
        self.x0, self.y0 = float(x0), float(y0)
        self.dx, self.dy = float(dx), float(dy)
        self.rotation = float(rotation)

    def node_xy(self, ix, iy):
        r = math.radians(-self.rotation)
        c, s = math.cos(r), math.sin(r)
        gx, gy = ix * self.dx, iy * self.dy
        return self.x0 + gx * c - gy * s, self.y0 + gx * s + gy * c

    def points(self):
        """(x, y, z) of the defined nodes, row by row."""
        iy, ix = np.nonzero(np.isfinite(self.z))
        x, y = self.node_xy(ix.astype(np.float64), iy.astype(np.float64))
        return x, y, self.z[iy, ix]


class Surface:
    """A file read: a Lattice or scattered points (x, y, z arrays)."""

    def __init__(self, path, fmt, lattice=None, points=None, notes=None):
        self.path = Path(path)
        self.fmt = fmt
        self.lattice: Lattice | None = lattice
        self.points = points
        self.notes: list[str] = list(notes or [])

    @property
    def scattered(self) -> bool:
        return self.lattice is None

    @property
    def count(self) -> int:
        if self.lattice is not None:
            return int(np.isfinite(self.lattice.z).sum())
        return len(self.points[0])

    def z_range(self):
        z = self.lattice.z if self.lattice is not None else self.points[2]
        z = z[np.isfinite(z)]
        return (float(z.min()), float(z.max())) if z.size else (0.0, 0.0)

    def suggested_cellside(self) -> float:
        """Cell side for resampling scattered points: about the mean point
        spacing, a round number, at most MAX_SCATTER_NODES nodes a side."""
        if self.lattice is not None:
            return min(self.lattice.dx, self.lattice.dy)
        x, y, _ = self.points
        w = float(x.max() - x.min())
        h = float(y.max() - y.min())
        n = max(len(x), 1)
        ext = max(w, h)
        if ext <= 0:
            return 1.0
        spacing = math.sqrt(w * h / n) if w > 0 and h > 0 else ext / n
        cs = _round_down(max(spacing, ext / (MAX_SCATTER_NODES - 1)))
        while ext / cs + 1 > MAX_SCATTER_NODES:
            cs = _round_up(cs * 1.01)
        return cs


def _round_down(v: float) -> float:
    """Largest 1, 2, 2.5 or 5 times a power of ten <= v."""
    e = 10.0 ** math.floor(math.log10(v))
    for m in (5, 2.5, 2, 1):
        if m * e <= v * (1 + 1e-9):
            return m * e
    return e


def _round_up(v: float) -> float:
    e = 10.0 ** math.floor(math.log10(v))
    for m in (1, 2, 2.5, 5, 10):
        if m * e >= v * (1 - 1e-9):
            return m * e
    return 10 * e


# ── reading ───────────────────────────────────────────────────────────────────

_WS = re.compile(r"[\s]+")


def read_surface(path, zfactor: float = 1.0) -> Surface:
    """Read a surface file; z multiplied by zfactor."""
    path = Path(path)
    try:
        data = path.read_bytes()
    except OSError as e:
        raise SurfaceError(f"Cannot read '{path}': {e}") from e
    if not data.strip():
        raise SurfaceError(f"'{path.name}' is empty")

    if data[:4] in (b"DSBB", b"DSRB"):
        surf = _read_surfer_binary(path, data)
    elif _is_irap_binary(data):
        surf = _read_irap_binary(path, data)
    else:
        text = data.decode("latin-1")
        head = text.lstrip()
        first = head.split(None, 1)[0] if head else ""
        if first == "-996":
            surf = _read_irap_ascii(path, text)
        elif first == "DSAA":
            surf = _read_surfer_ascii(path, text)
        elif first.lower() in _ESRI_KEYS:
            surf = _read_esri(path, text)
        elif _is_zmap(text):
            surf = _read_zmap(path, text)
        else:
            surf = _read_xyz(path, text)

    zfactor = float(zfactor)
    if zfactor != 1.0:
        if surf.lattice is not None:
            surf.lattice.z = surf.lattice.z * zfactor
        else:
            x, y, z = surf.points
            surf.points = (x, y, z * zfactor)
    if surf.count == 0:
        raise SurfaceError(f"No defined values in '{path.name}'")
    return surf


def _numbers(tokens, n, what, path):
    try:
        vals = [float(t) for t in tokens[:n]]
    except ValueError as e:
        raise SurfaceError(f"'{path.name}': bad number in the {what}") from e
    if len(vals) < n:
        raise SurfaceError(f"'{path.name}': incomplete {what}")
    return vals


def _values(tokens, n, path, what="grid"):
    """n numbers from tokens (as float64)."""
    if len(tokens) < n:
        raise SurfaceError(f"'{path.name}': the {what} has {len(tokens)} of "
                           f"{n} values")
    try:
        return np.array(tokens[:n], dtype=np.float64)
    except ValueError as e:
        raise SurfaceError(f"'{path.name}': bad number in the {what}") from e


def _irap_lattice(path, head, z, fmt, notes=None) -> Surface:
    ny, nx = int(head[1]), int(head[8])
    xinc, yinc, xmin, ymin = head[2], head[3], head[4], head[6]
    rot, xrot, yrot = head[9], head[10], head[11]
    z = z.reshape(ny, nx)
    z[~np.isfinite(z) | (np.abs(z) >= IRAP_NULL)] = np.nan
    # IRAP rotation: degrees anticlockwise about (xrot, yrot)
    r = math.radians(rot)
    c, s = math.cos(r), math.sin(r)
    dx, dy = xmin - xrot, ymin - yrot
    x0 = xrot + dx * c - dy * s
    y0 = yrot + dx * s + dy * c
    return Surface(path, fmt, Lattice(z, x0, y0, xinc, yinc, -rot), notes=notes)


def _read_irap_ascii(path, text) -> Surface:
    tok = text.split()
    head = _numbers(tok, 19, "IRAP header", path)
    ny, nx = int(head[1]), int(head[8])
    if nx < 1 or ny < 1:
        raise SurfaceError(f"'{path.name}': IRAP grid size {nx} x {ny}")
    z = _values(tok[19:], nx * ny, path, "IRAP grid")
    return _irap_lattice(path, head, z, "IRAP classic ASCII grid")


def _is_irap_binary(data: bytes) -> bool:
    return (len(data) >= 100 and data[:4] == b"\x00\x00\x00\x20"
            and struct.unpack(">i", data[4:8])[0] == -996)


def _read_irap_binary(path, data) -> Surface:
    """RMS binary: Fortran records (4-byte length before and after)."""
    pos = 0
    recs = []

    def record():
        nonlocal pos
        if pos + 4 > len(data):
            raise SurfaceError(f"'{path.name}': damaged IRAP binary file")
        (n,) = struct.unpack_from(">i", data, pos)
        if n < 0 or pos + 8 + n > len(data):
            raise SurfaceError(f"'{path.name}': damaged IRAP binary file")
        r = data[pos + 4:pos + 4 + n]
        pos += 8 + n
        return r

    r1, r2, _ = record(), record(), record()
    ival, ny = struct.unpack(">ii", r1[:8])
    xinc, yinc, xmin, xmax, ymin, ymax = struct.unpack(">6f", r1[8:32])
    nx = struct.unpack(">i", r2[:4])[0]
    rot, xrot, yrot = struct.unpack(">3f", r2[4:16])
    if nx < 1 or ny < 1:
        raise SurfaceError(f"'{path.name}': IRAP grid size {nx} x {ny}")
    while pos < len(data):
        recs.append(record())
    z = np.frombuffer(b"".join(recs), dtype=">f4").astype(np.float64)
    if z.size < nx * ny:
        raise SurfaceError(f"'{path.name}': the IRAP grid has {z.size} of "
                           f"{nx * ny} values")
    head = [ival, ny, xinc, yinc, xmin, xmax, ymin, ymax, nx, rot, xrot, yrot]
    return _irap_lattice(path, head, z[:nx * ny].copy(), "IRAP binary grid")


def _surfer_lattice(path, fmt, nx, ny, xlo, xhi, ylo, yhi, z,
                    rotation=0.0, blank=SURFER_NULL) -> Surface:
    z = z.reshape(ny, nx)
    z[~np.isfinite(z) | (np.abs(z) >= abs(blank) * 0.999999)] = np.nan
    dx = (xhi - xlo) / (nx - 1) if nx > 1 else 1.0
    dy = (yhi - ylo) / (ny - 1) if ny > 1 else dx
    return Surface(path, fmt, Lattice(z, xlo, ylo, dx, dy, rotation))


def _read_surfer_ascii(path, text) -> Surface:
    tok = text.split()
    nx, ny, xlo, xhi, ylo, yhi = _numbers(tok[1:], 6, "Surfer header", path)
    nx, ny = int(nx), int(ny)
    z = _values(tok[9:], nx * ny, path, "Surfer grid")
    return _surfer_lattice(path, "Surfer ASCII grid (DSAA)", nx, ny,
                           xlo, xhi, ylo, yhi, z)


def _read_surfer_binary(path, data) -> Surface:
    try:
        if data[:4] == b"DSBB":
            nx, ny = struct.unpack_from("<hh", data, 4)
            xlo, xhi, ylo, yhi, _, _ = struct.unpack_from("<6d", data, 8)
            z = np.frombuffer(data, "<f4", nx * ny, 56).astype(np.float64)
            return _surfer_lattice(path, "Surfer 6 binary grid (DSBB)",
                                   nx, ny, xlo, xhi, ylo, yhi, z)
        # Surfer 7: sections of tag (4 bytes), size (int32)
        pos = 8 + struct.unpack_from("<i", data, 4)[0]
        grid = None
        while pos + 8 <= len(data):
            tag = data[pos:pos + 4]
            (size,) = struct.unpack_from("<i", data, pos + 4)
            body = pos + 8
            if tag == b"GRID":
                grid = struct.unpack_from("<ii8d", data, body)
            elif tag == b"DATA" and grid is not None:
                ny, nx, xll, yll, xs, ys, _, _, rot, blank = grid
                z = np.frombuffer(data, "<f8", nx * ny, body).copy()
                return _surfer_lattice(
                    path, "Surfer 7 binary grid (DSRB)", nx, ny,
                    xll, xll + xs * (nx - 1), yll, yll + ys * (ny - 1),
                    z, -rot, blank)
            pos = body + size
    except (struct.error, ValueError) as e:
        raise SurfaceError(f"'{path.name}': damaged Surfer grid") from e
    raise SurfaceError(f"'{path.name}': no grid in the Surfer file")


_ESRI_KEYS = ("ncols", "nrows", "xllcorner", "xllcenter", "yllcorner",
              "yllcenter", "cellsize", "dx", "dy", "nodata_value")


def _read_esri(path, text) -> Surface:
    tok = text.split()
    head = {}
    i = 0
    while i + 1 < len(tok) and tok[i].lower() in _ESRI_KEYS:
        try:
            head[tok[i].lower()] = float(tok[i + 1])
        except ValueError as e:
            raise SurfaceError(f"'{path.name}': bad ESRI header") from e
        i += 2
    try:
        nx, ny = int(head["ncols"]), int(head["nrows"])
        dx = head.get("cellsize", head.get("dx"))
        dy = head.get("cellsize", head.get("dy"))
        if dx is None or dy is None:
            raise KeyError("cellsize")
    except KeyError as e:
        raise SurfaceError(f"'{path.name}': ESRI header without {e}") from e
    # Node = cell centre
    x0 = head["xllcenter"] if "xllcenter" in head else head.get("xllcorner", 0) + dx / 2
    y0 = head["yllcenter"] if "yllcenter" in head else head.get("yllcorner", 0) + dy / 2
    z = _values(tok[i:], nx * ny, path, "ESRI grid").reshape(ny, nx)[::-1].copy()
    if "nodata_value" in head:
        z[z == head["nodata_value"]] = np.nan
    return Surface(path, "ESRI ASCII grid", Lattice(z, x0, y0, dx, dy))


def _is_zmap(text) -> bool:
    for line in text.splitlines():
        s = line.strip()
        if not s or s.startswith("!"):
            continue
        return s.startswith("@")
    return False


def _read_zmap(path, text) -> Surface:
    lines = [ln for ln in text.splitlines()
             if ln.strip() and not ln.lstrip().startswith("!")]
    try:
        end = next(i for i in range(1, len(lines))
                   if lines[i].strip().startswith("@"))
    except StopIteration:
        raise SurfaceError(f"'{path.name}': ZMAP header without closing @")
    head = [f.strip() for f in ",".join(
        ln.strip() for ln in lines[1:end]).split(",")]
    # field width, null value, null text, decimals, start column,
    # rows, columns, xmin, xmax, ymin, ymax, 0, 0, 0
    if len(head) < 11:
        raise SurfaceError(f"'{path.name}': incomplete ZMAP header")
    try:
        null = float(head[1]) if head[1] else float(head[2])
        ny, nx = int(float(head[5])), int(float(head[6]))
        xmin, xmax, ymin, ymax = (float(v) for v in head[7:11])
    except ValueError as e:
        raise SurfaceError(f"'{path.name}': bad ZMAP header") from e
    tok = " ".join(lines[end + 1:]).split()
    # By column, west to east; each column north to south
    z = _values(tok, nx * ny, path, "ZMAP grid").reshape(nx, ny).T[::-1].copy()
    z[np.isclose(z, null, rtol=1e-6, atol=1e-6)] = np.nan
    dx = (xmax - xmin) / (nx - 1) if nx > 1 else 1.0
    dy = (ymax - ymin) / (ny - 1) if ny > 1 else dx
    return Surface(path, "ZMAP+ grid", Lattice(z, xmin, ymin, dx, dy))


def _read_xyz(path, text) -> Surface:
    xs, ys, zs = [], [], []
    nskip = nnull = 0
    for line in text.splitlines():
        st = line.lstrip()
        if not st or st[0] in "#!":
            continue
        toks = _WS.split(re.sub(r"[,;]", " ", st).strip())
        try:
            x, y, z = float(toks[0]), float(toks[1]), float(toks[2])
        except (ValueError, IndexError):
            nskip += 1
            continue
        if (not math.isfinite(z) or abs(z) >= IRAP_NULL
                or not math.isfinite(x) or not math.isfinite(y)):
            nnull += 1
            continue
        xs.append(x)
        ys.append(y)
        zs.append(z)
    if not xs:
        raise SurfaceError(f"No X Y Z points found in '{path.name}'")
    notes = []
    if nskip:
        notes.append(f"{nskip} text lines skipped")
    if nnull:
        notes.append(f"{nnull} null points skipped")
    fmt = ("EarthVision scattered data" if path.suffix.lower() == ".evg"
           else "X Y Z points")
    x, y, z = (np.array(v, dtype=np.float64) for v in (xs, ys, zs))
    lat = _as_lattice(x, y, z)
    if lat is not None:
        return Surface(path, fmt + " (regular lattice)", lattice=lat,
                       notes=notes)
    return Surface(path, fmt, points=(x, y, z), notes=notes)


def _axis_lattice(v):
    """(origin, spacing, index) when v lies on a regular axis, else None."""
    ext = float(v.max() - v.min())
    if ext <= 0:
        return None
    tol = ext * 1e-6
    u = np.unique(np.round((v - v.min()) / tol)) * tol
    if u.size < 2 or u.size > 100000:
        return None
    d = np.diff(u)
    step = float(np.median(d))
    if step <= 0 or np.any(np.abs(d / step - np.round(d / step)) > 1e-3):
        return None
    idx = np.round((v - v.min()) / step).astype(np.int64)
    step = ext / float(idx.max())            # exact, from the end points
    idx = np.round((v - v.min()) / step).astype(np.int64)
    if np.abs(v - v.min() - idx * step).max() > 1e-3 * step:
        return None
    return float(v.min()), step, idx


def _as_lattice(x, y, z):
    """Points that fill most of an axis-aligned regular lattice."""
    ax, ay = _axis_lattice(x), _axis_lattice(y)
    if ax is None or ay is None:
        return None
    x0, dx, ix = ax
    y0, dy, iy = ay
    nx, ny = int(ix.max()) + 1, int(iy.max()) + 1
    if nx * ny > 4 * MAX_NODES * MAX_NODES:
        return None
    grid = np.full((ny, nx), np.nan)
    grid[iy[::-1], ix[::-1]] = z[::-1]          # the first point wins
    if np.isfinite(grid).sum() < 0.5 * nx * ny:
        return None
    return Lattice(grid, x0, y0, dx, dy)


# ── on a square grid ──────────────────────────────────────────────────────────

def _fill_nearest_1d(z, axis):
    """Each NaN takes the nearest defined value along axis: (values,
    distance), distance inf where the line has no value."""
    a = np.moveaxis(z, axis, -1)
    n = a.shape[-1]
    ok = np.isfinite(a)
    ar = np.broadcast_to(np.arange(n), a.shape)
    left = np.maximum.accumulate(np.where(ok, ar, -1), axis=-1)
    right = np.minimum.accumulate(np.where(ok, ar, n)[..., ::-1],
                                  axis=-1)[..., ::-1]
    dl = np.where(left >= 0, ar - left, np.inf)
    dr = np.where(right < n, right - ar, np.inf)
    pick = np.where(dl <= dr, left, right).clip(0, n - 1)
    vals = np.take_along_axis(a, pick, axis=-1)
    dist = np.minimum(dl, dr)
    return np.moveaxis(vals, -1, axis), np.moveaxis(dist, -1, axis)


def fill_nulls(z) -> int:
    """Fill NaN nodes from the nearest defined node along the row or
    column (repeated until all are set); the number filled."""
    nan = ~np.isfinite(z)
    count = int(nan.sum())
    while not np.all(np.isfinite(z)):
        vr, dr = _fill_nearest_1d(z, 1)
        vc, dc = _fill_nearest_1d(z, 0)
        miss = ~np.isfinite(z)
        use_r = miss & (dr <= dc) & np.isfinite(dr)
        use_c = miss & (dc < dr) & np.isfinite(dc)
        if not (use_r.any() or use_c.any()):
            break
        z[use_r] = vr[use_r]
        z[use_c] = vc[use_c]
    return count


def _crop(lat: Lattice) -> Lattice:
    ok = np.isfinite(lat.z)
    rows = np.nonzero(ok.any(axis=1))[0]
    cols = np.nonzero(ok.any(axis=0))[0]
    r0, r1, c0, c1 = rows[0], rows[-1] + 1, cols[0], cols[-1] + 1
    if (r0, r1, c0, c1) == (0, lat.z.shape[0], 0, lat.z.shape[1]):
        return lat
    x0, y0 = lat.node_xy(float(c0), float(r0))
    return Lattice(lat.z[r0:r1, c0:c1].copy(), x0, y0, lat.dx, lat.dy,
                   lat.rotation)


def _square(lat: Lattice) -> Lattice:
    """Bilinear resampling to square cells of the smaller increment."""
    if abs(lat.dx - lat.dy) <= 1e-6 * max(lat.dx, lat.dy):
        return lat
    cs = min(lat.dx, lat.dy)
    ny, nx = lat.z.shape
    w, h = (nx - 1) * lat.dx, (ny - 1) * lat.dy
    gx = np.arange(int(math.floor(w / cs + 1e-6)) + 1) * cs / lat.dx
    gy = np.arange(int(math.floor(h / cs + 1e-6)) + 1) * cs / lat.dy
    x0 = np.clip(np.floor(gx).astype(int), 0, max(nx - 2, 0))
    y0 = np.clip(np.floor(gy).astype(int), 0, max(ny - 2, 0))
    x1, y1 = np.minimum(x0 + 1, nx - 1), np.minimum(y0 + 1, ny - 1)
    fx, fy = (gx - x0)[None, :], (gy - y0)[:, None]
    z = lat.z
    out = ((1 - fy) * ((1 - fx) * z[np.ix_(y0, x0)] + fx * z[np.ix_(y0, x1)])
           + fy * ((1 - fx) * z[np.ix_(y1, x0)] + fx * z[np.ix_(y1, x1)]))
    return Lattice(out, lat.x0, lat.y0, cs, cs, lat.rotation)


def _regrid_points(x, y, z, cs, x0, y0, nx, ny, rotation=0.0):
    """SedArch's resampling: linear on the Delaunay triangulation, the
    nearest point outside it. Returns (ny, nx) and the nodes outside."""
    tri = Triangulation()
    tri.build(list(map(float, x)), list(map(float, y)), list(map(float, z)))
    r = math.radians(-rotation)
    c, s = math.cos(r), math.sin(r)
    grid = np.zeros((ny, nx))
    nfill = 0
    for iy in range(ny):
        for ix in range(nx):
            wx = x0 + (ix * c - iy * s) * cs
            wy = y0 + (ix * s + iy * c) * cs
            v = tri.interpolate(wx, wy)
            if v is None:
                v = tri.nearest(wx, wy)
                nfill += 1
            grid[iy, ix] = v
    return grid, nfill


def surface_to_model(surf: Surface, cellside: float | None = None) -> GridModel:
    """A GridModel with the surface as its one time step.

    cellside: cell side for scattered points (None: suggested_cellside)."""
    notes = list(surf.notes)
    if surf.lattice is not None:
        lat = _square(_crop(surf.lattice))
        ny, nx = lat.z.shape
        stride = max(1, math.ceil(max(nx, ny) / MAX_NODES))
        if stride > 1:
            lat = Lattice(lat.z[::stride, ::stride].copy(), lat.x0, lat.y0,
                          lat.dx * stride, lat.dy * stride, lat.rotation)
            notes.append(f"1 node in {stride} shown along each side "
                         f"({nx} x {ny} in the file)")
        nfill = fill_nulls(lat.z)
        if nfill:
            notes.append(f"{nfill} null node{'s' * (nfill != 1)} filled "
                         "from the nearest node")
        top, cs = lat.z, lat.dx
        x0, y0, rot = lat.x0, lat.y0, lat.rotation
    else:
        x, y, z = surf.points
        cs = float(cellside) if cellside else surf.suggested_cellside()
        if cs <= 0:
            raise SurfaceError("The cell side must be positive")
        x0, y0, rot = float(x.min()), float(y.min()), 0.0
        nx = int(math.floor((x.max() - x0) / cs + 1e-6)) + 1
        ny = int(math.floor((y.max() - y0) / cs + 1e-6)) + 1
        if max(nx, ny) > MAX_NODES:
            raise SurfaceError(
                f"A cell side of {cs:g} makes a grid of {nx} x {ny} nodes; "
                f"use a larger one (at most {MAX_NODES} nodes a side)")
        top, nfill = _regrid_points(x, y, z, cs, x0, y0, nx, ny)
        notes.append(f"{len(x)} points resampled on {cs:g} m cells")
        if nfill:
            notes.append(f"{nfill} nodes outside the points take the "
                         "nearest point")
    if top.shape[0] < 2 or top.shape[1] < 2:
        raise SurfaceError(f"'{surf.path.name}': the surface needs at least "
                           "2 x 2 nodes")

    m = GridModel()
    m.filename = str(surf.path)
    m.title = surf.path.name
    m.cell_side = float(cs)
    m.grid_orig_x, m.grid_orig_y, m.grid_rotation = x0, y0, rot
    m.ny, m.nx = top.shape[0] - 1, top.shape[1] - 1
    m.source_info = "; ".join([surf.fmt] + notes)
    m.time_steps.append(TimeStep(0.0, 0.0, top, []))
    init_values(m, "Elevation (m)")
    return m


DISPLAYS = (("elevation", "Elevation (values up)"),
            ("depth", "Depth (values down)"),
            ("flat", "Flat map"))


def init_values(m: GridModel, name: str, display: str = "elevation") -> None:
    """Keep the surface values as read under name (what the surface is
    coloured by, whatever the display) and show them as display."""
    ts = m.time_steps[0]
    if m.surface_values is not None:       # set again: start from the values
        ts.top = m.surface_values.copy()
        ts.props.pop(m.z_prop, None)
    m.surface_values = ts.top.copy()
    ts.props[name] = m.surface_values
    m.z_name = name
    m.z_prop = name
    m.default_color = "z"
    m.has_sea = False
    m.color_ranges.clear()
    set_display(m, display)


def set_display(m: GridModel, display: str) -> None:
    """Show the values up (elevation), down (depth, the axes count positive
    down) or as a flat map."""
    if m.surface_values is None:
        return
    v = m.surface_values
    m.z_display = display
    m.time_steps[0].top = (-v if display == "depth" else
                           np.zeros_like(v) if display == "flat" else v.copy())


def as_property(m: GridModel, name: str, relief: bool = False) -> None:
    """The surface value is a property, not an elevation: keep it under
    its name and show the surface flat, or as relief."""
    init_values(m, name, "elevation" if relief else "flat")


def load_surface(path, zfactor: float = 1.0,
                 cellside: float | None = None) -> GridModel:
    return surface_to_model(read_surface(path, zfactor), cellside)


# ── a run file's imported bathymetry (as SedArch does it) ─────────────────────

def import_on_grid(path, zfactor, cellside, xorigin=None, yorigin=None,
                   nx=0, ny=0, rotation=0.0):
    """SedArch's BATHYMETRY_FILE import: the points (IRAP nodes or X Y Z)
    resampled on the run's grid; xorigin / yorigin / nx / ny not given are
    fitted to the data. Returns (top (ny, nx), xorigin, yorigin)."""
    surf = read_surface(path, zfactor)
    if surf.lattice is not None:
        x, y, z = surf.lattice.points()
    else:
        x, y, z = surf.points
    cs = float(cellside)
    if cs <= 0:
        raise SurfaceError("CELLSIDE must be positive")
    r = math.radians(-rotation)
    c, s = math.cos(r), math.sin(r)
    ox = float(xorigin) if xorigin is not None else 0.0
    oy = float(yorigin) if yorigin is not None else 0.0
    gx = ((x - ox) * c + (y - oy) * s) / cs
    gy = (-(x - ox) * s + (y - oy) * c) / cs
    gxmin, gymin = float(gx.min()), float(gy.min())
    gxmax, gymax = float(gx.max()), float(gy.max())
    if xorigin is None and yorigin is None:
        ox, oy = (ox + (gxmin * c - gymin * s) * cs,
                  oy + (gxmin * s + gymin * c) * cs)
        gxmax -= gxmin
        gymax -= gymin
    nx = int(nx) if nx and nx > 0 else int(math.floor(gxmax + 1e-6)) + 1
    ny = int(ny) if ny and ny > 0 else int(math.floor(gymax + 1e-6)) + 1
    if nx < 1 or ny < 1:
        raise SurfaceError(f"'{Path(path).name}': the data lie before the "
                           "grid origin; set nx and ny")
    top, _ = _regrid_points(x, y, z, cs, ox, oy, nx, ny, rotation)
    return top, ox, oy
