# SedArch - stratigraphic forward modelling
# Copyright (C) 2026 Prashant Dhote (pdhoteg@gmail.com)
#
# This program is free software: you can redistribute it and/or modify it
# under the terms of the GNU General Public License as published by the Free
# Software Foundation, either version 3 of the License, or (at your option)
# any later version. This program is distributed in the hope that it will be
# useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General
# Public License for more details. You should have received a copy of the
# GNU General Public License along with this program (the LICENSE file);
# if not, see <https://www.gnu.org/licenses/>.
"""Export of SedArch results for ParaView, reservoir and mapping programs.

A result (.grid or .gridb) is exported, chosen by the output name:
  .pvd     ParaView time series: one VTK structured grid (.vts) per time
           step in the folder <name>_vts/, with the layers deposited until
           then (surfaces as eroded at that time) and a sea-level plane
  .vts     VTK structured grid of the final state (all layers)
  .nc      NetCDF (classic 64-bit offset format, CF conventions) with all
           time steps: the surface and the maps of each step, the final
           (eroded) horizons and layer thicknesses
  .grdecl  Eclipse corner-point grid of the final state: one cell per grid
           node and layer, the fractions, porosity, facies and net bodies
  .zmap    ZMAP+ grid of the top horizon, and of every horizon in the
           folder <name>_zmap/ (grids that are not rotated)
  .cps     CPS-3 grids, the same, in <name>_cps/
  .csv     table of the layers: one row per node and layer
  .xyz     the horizons as points: x y z horizon

In the VTK grids, the points are the grid nodes of the surfaces, from the
bathymetry (k = 0) up; cell k lies between surfaces k and k + 1 and holds
the layer deposited in step k + 1. Cell values are the means of the four
node values of the layer (SED1.., POR, ... as in the result), plus
THICKNESS, DEPOSITION_TIME, LAYER and, with sediment fractions,
DOMINANT_SED (1 = SED1, ...) and MEAN_DIAMETER (mm). Point data holds the
ELEVATION. Before the first step (time step 0) the grid is the bathymetry
with the base fractions.

Layers and horizons of the reservoir formats are those of the end of the
run: horizon k is the surface written at the end of step k (k = 0: the
bathymetry), eroded by the later surfaces and lowered by compaction; layer
L lies between horizons L - 1 and L and holds the deposit of step L.
Surfaces are written without the tectonics, so every horizon is raised by
the TECTONICS of the step shown (the final step for the reservoir and
mapping formats, step t in the ParaView series): the horizons lie at their
positions at that time, the frame of SEALEVEL. The NetCDF `surface`
variable keeps the surfaces as written. Depths in the corner-point grid
are below elevation 0, positive down.

Coordinates are world coordinates (XORIGIN, YORIGIN, ROTATION clockwise in
degrees, CELLSIDE). Values in the files are little-endian (VTK) or
big-endian (NetCDF, as the format requires). All values are computed in
32-bit floats, as the result holds them.
"""

from __future__ import annotations

import math
import os
import struct
from dataclasses import dataclass, field

import numpy as np

from ..errors import InputError
from .records import read_records
from .result_file import EndCheck
from .surface_names import SURFACE_KEYWORD, canonical_keyword

F32 = np.float32
_NAN = F32('nan')
_PI = 3.14159265358979323846
EXPORT_EXTENSIONS = ('.pvd', '.vts', '.nc', '.grdecl', '.zmap', '.cps', '.csv',
                     '.xyz')
EXPORT_NAMES = '.pvd, .vts, .nc, .grdecl, .zmap, .cps, .csv or .xyz'


class ExportError(Exception):
    pass


@dataclass
class ResultSteps:
    """Time steps of a result"""
    title: str = ''
    diameters: list = field(default_factory=list)  # SED_DIAMETERS
    cellside: float = 100.0
    xorigin: float = 0.0
    yorigin: float = 0.0
    rotation: float = 0.0
    nx: int = 0  # nodes west-east
    ny: int = 0  # nodes south-north
    time: list = field(default_factory=list)  # per step
    sealevel: list = field(default_factory=list)  # per step
    surface: list = field(default_factory=list)  # per step, as written
    # Per step: lowering of the surface by later compaction (HORIZON_SHIFT;
    # empty: none); with lateral motion, the surface written less the
    # horizon now at the node
    shift: list = field(default_factory=list)
    dx: list = field(default_factory=list)  # lateral motion (HORIZON_DX)
    dy: list = field(default_factory=list)  # (HORIZON_DY)
    # [[facies]]: per step (from 1), rank of the net body of its deposit at
    # the end of the run (NET_BODY; empty: none)
    net_body: list = field(default_factory=list)
    names: list = field(default_factory=list)  # maps, in first-seen order
    maps: list = field(default_factory=list)  # per step: name -> grid


@dataclass
class ExportOptions:
    """Settings of the reservoir export that the result does not hold"""
    porosity: list = field(default_factory=list)  # surface porosity per
    # sediment (empty: no PORO)
    decay: list = field(default_factory=list)  # decay length per sediment
    # (m; empty: constant)


def _ext(path) -> str:
    return os.path.splitext(path)[1].lower()


def is_export_path(path) -> bool:
    return _ext(path) in EXPORT_EXTENSIONS


def _f(x) -> float:
    """A float32 value as a double"""
    return float(F32(x))


def _fmt9(v) -> str:
    return '%.9g' % v


def _fmt7(v) -> str:
    return '%.7g' % v


def _xml_escape(s) -> str:
    return (s.replace('&', '&amp;').replace('<', '&lt;').replace('>', '&gt;')
            .replace('"', '&quot;'))


def _slices(vol):
    return [vol[:, :, k].astype(F32) for k in range(vol.shape[2])]


# Reading

_VOLUMES = {'HORIZON_SHIFT': 'shift', 'HORIZON_DX': 'dx', 'HORIZON_DY': 'dy',
            'NET_BODY': 'net_body'}


def _add_record(res: ResultSteps, key, record):
    """Add one record of a result file to res"""
    if key == 'TITLE':
        res.title = record.text()
    elif key == 'SED_DIAMETERS':
        if record.has_numbers:
            res.diameters = [_f(x) for x in record.vector()]
    elif key in ('CELLSIDE', 'XORIGIN', 'YORIGIN', 'ROTATION'):
        setattr(res, key.lower(), _f(record.number()))
    elif key == 'TIME':
        res.time.append(_f(record.number()))
        res.sealevel.append(0.0)
        res.surface.append(None)
        res.maps.append({})
    elif not res.time or not record.has_numbers:
        pass  # before the first step, or text
    elif key in _VOLUMES:
        setattr(res, _VOLUMES[key], _slices(record.stack()))
    elif key == 'SEALEVEL':
        res.sealevel[-1] = _f(record.number())
    elif key == SURFACE_KEYWORD:
        res.surface[-1] = record.map()
        if res.nx == 0:
            res.nx, res.ny = res.surface[-1].shape
    elif record.kind != 'stack' or record.value.shape[2] == 1:
        # Other stacks are not exported; that of a run of one step is a map
        res.maps[-1][key] = record.map()
        if key not in res.names:
            res.names.append(key)


def read_result_steps(path) -> ResultSteps:
    """The steps of a result file (.grid or .gridb). Raises ExportError."""
    if not os.path.exists(path):
        raise ExportError(f"result file '{path}' not found")
    res = ResultSteps()
    end = EndCheck(path)
    try:
        for record in read_records(path, F32):
            key = canonical_keyword(record.keyword)
            if record.kind != 'empty':
                end.add(key)
            _add_record(res, key, record)
    except InputError as e:
        raise ExportError(str(e)) from e
    if not res.time:
        raise ExportError(f"'{path}' is not a SedArch result (no TIME)")
    for t, s in enumerate(res.surface):
        if s is None:
            raise ExportError(f"'{path}': no surface at TIME = "
                              f'{_fmt9(res.time[t])}')
        if s.shape != (res.nx, res.ny):
            raise ExportError(f"'{path}': the surface at TIME = "
                              f'{_fmt9(res.time[t])} has another size than '
                              'the bathymetry')
    try:
        end.check()
    except InputError as e:
        raise ExportError(str(e)) from e
    # Keep the maps with the size of the surfaces
    names = []
    for name in res.names:
        if all(m[name].shape == (res.nx, res.ny) for m in res.maps
               if name in m):
            names.append(name)
        elif all(m[name].shape == (res.nx, res.ny) for m in res.maps[:-1]
                 if name in m) and any(name in m for m in res.maps[:-1]):
            raise ExportError(f"'{path}' is cut off: {name} of the last step "
                              'has another size than the surface')
        else:
            for m in res.maps:
                m.pop(name, None)
    res.names = names
    return res


# Geometry and layers

def world_xy(r: ResultSteps, gx, gy):
    """World coordinates of grid position (gx, gy), in cells from the
    origin (numbers or arrays)"""
    rot = -r.rotation * _PI / 180.0  # clockwise rotation
    c = math.cos(rot)
    s = math.sin(rot)
    return ((gx * c - gy * s) * r.cellside + r.xorigin,
            (gx * s + gy * c) * r.cellside + r.yorigin)


def _node_xy(r: ResultSteps):
    """World coordinates of the nodes, (nx, ny) arrays"""
    ix, iy = np.meshgrid(np.arange(r.nx, dtype=np.float64),
                         np.arange(r.ny, dtype=np.float64), indexing='ij')
    return world_xy(r, ix, iy)


def result_horizons(r: ResultSteps, last):
    """Surfaces 0..last as eroded by the surfaces up to step last, and
    lowered by compaction: at the end of the run by HORIZON_SHIFT; at the
    end of an earlier step by the part of it that came before (the lowering
    of surface k less that of surface last, the part after). With lateral
    motion the shift is that of the horizon moved to each node (either
    sign; earlier steps approximately).

    The surfaces are written without the tectonics (FILE_FORMATS section
    5); each column moves as a whole, so erosion is found in that frame and
    every horizon is then raised by the TECTONICS of step last (cumulative,
    m, + up) at its node: the horizons lie where they are at the end of
    step last. With lateral motion TECTONICS stays with the grid (the
    plate under the moving ground) and is added at the node. A result
    without TECTONICS adds nothing."""
    shifted = len(r.shift) > last
    lateral = len(r.dx) > last
    # The part of the lowering after an earlier step is estimated (the
    # lowering of surface last stands for that of surface k after it), so
    # with compaction alone it is kept >= 0: compaction never raises a
    # horizon. Folding (fold_layers) raises and lowers horizons, and so
    # does lateral motion: no clip. The result does not say whether
    # fold_layers was on; compaction alone never writes a negative
    # HORIZON_SHIFT, so a negative value means folding. At the end of the
    # run (the last surface, shift 0) the clip changes nothing under
    # compaction, so none is applied there.
    final = last == len(r.time) - 1
    clip = shifted and not lateral and not final and \
        not any(bool((g < 0).any()) for g in r.shift)

    def at(k):
        if not shifted:
            return r.surface[k]
        d = (r.shift[k] - r.shift[last]).astype(F32)
        if clip:
            d = np.clip(d, F32(0), F32(1e30)).astype(F32)
        return (r.surface[k] - d).astype(F32)

    z = [None] * (last + 1)
    z[last] = at(last)
    for k in range(last - 1, -1, -1):
        z[k] = np.minimum(at(k), z[k + 1])
    tect = r.maps[last].get('TECTONICS') if last < len(r.maps) else None
    if tect is not None:
        z = [(zk + tect).astype(F32) for zk in z]
    return z


def _moved_layer(r: ResultSteps, g, L, last):
    """A map of layer L as it lies at the end of step last: with lateral
    motion, each node holds the value written at the node the layer came
    from (its motion less that of the layer of step last)"""
    nx, ny = g.shape
    mx = r.dx[L].astype(np.float64) - r.dx[last].astype(np.float64)
    my = r.dy[L].astype(np.float64) - r.dy[last].astype(np.float64)
    ix, iy = np.meshgrid(np.arange(nx), np.arange(ny), indexing='ij')
    sx = ix - np.floor(mx / r.cellside + 0.5).astype(np.int64)
    sy = iy - np.floor(my / r.cellside + 0.5).astype(np.int64)
    sx = np.clip(sx, 0, nx - 1)
    sy = np.clip(sy, 0, ny - 1)
    return g[sx, sy]


def result_layer_map(r: ResultSteps, name, L, last):
    """Map name of layer L as it lies at the end of step last (moved with
    the columns); None when the step has no such map"""
    g = r.maps[L].get(name)
    if g is None:
        return None
    if len(r.dx) > last and len(r.dy) > last and L > 0:
        return _moved_layer(r, g, L, last)
    return g


def _cell_means(g):
    """Means of the finite corner values of the cells (cx, cy), cx =
    max(nx - 1, 1), as float32"""
    nx, ny = g.shape
    cx, cy = max(nx - 1, 1), max(ny - 1, 1)
    ix = np.arange(cx)
    iy = np.arange(cy)
    ix1 = np.minimum(ix + 1, nx - 1)
    iy1 = np.minimum(iy + 1, ny - 1)
    total = np.zeros((cx, cy))
    n = np.zeros((cx, cy), np.int64)
    for a, b in ((ix, iy), (ix1, iy), (ix, iy1), (ix1, iy1)):
        v = g[np.ix_(a, b)].astype(np.float64)
        ok = np.isfinite(v)
        total += np.where(ok, v, 0.0)  # in the corner order of the sum
        n += ok
    with np.errstate(invalid='ignore', divide='ignore'):
        out = (total / n).astype(F32)
    out[n == 0] = _NAN
    return out


def _num_seds(r: ResultSteps) -> int:
    n = 0
    while f'SED{n + 1}' in r.names:
        n += 1
    return n


def _write_file(path, data: bytes):
    parent = os.path.dirname(path)
    if parent:
        os.makedirs(parent, exist_ok=True)
    try:
        with open(path, 'wb') as f:
            f.write(data)
    except OSError:
        raise ExportError(f"cannot write '{path}'")


# VTK structured grid (.vts)

@dataclass
class _VtsGrid:
    nx: int = 0  # points in each direction
    ny: int = 0
    nz: int = 0
    points: np.ndarray = None  # (n, 3) float64, i fastest
    point_data: list = field(default_factory=list)  # (name, type, bytes)
    cell_data: list = field(default_factory=list)
    field_data: list = field(default_factory=list)  # (name, value)


def _float_array(name, v):
    return name, 'Float32', 1, np.asarray(v, '<f4').tobytes()


def _int_array(name, v):
    return name, 'Int32', 1, np.asarray(v, '<i4').tobytes()


def _write_vts(path, g: _VtsGrid):
    pts = ('Points', 'Float64', 3, np.asarray(g.points, '<f8').tobytes())
    extent = f'0 {g.nx - 1} 0 {g.ny - 1} 0 {g.nz - 1}'
    h = []
    data = []
    offset = [0]

    def tag(a):
        name, typ, ncomp, b = a
        line = f'        <DataArray type="{typ}" Name="{_xml_escape(name)}"'
        if ncomp > 1:
            line += f' NumberOfComponents="{ncomp}"'
        h.append(line + f' format="appended" offset="{offset[0]}"/>\n')
        data.append(struct.pack('<Q', len(b)))
        data.append(b)
        offset[0] += 8 + len(b)

    h.append('<?xml version="1.0"?>\n'
             '<VTKFile type="StructuredGrid" version="1.0" '
             'byte_order="LittleEndian" header_type="UInt64">\n'
             f'  <StructuredGrid WholeExtent="{extent}">\n')
    if g.field_data:
        h.append('    <FieldData>\n')
        for name, v in g.field_data:
            h.append(f'      <DataArray type="Float64" '
                     f'Name="{_xml_escape(name)}" NumberOfTuples="1" '
                     f'format="ascii">{_fmt7(v)}</DataArray>\n')
        h.append('    </FieldData>\n')
    h.append(f'    <Piece Extent="{extent}">\n')
    h.append('      <PointData' + (
        f' Scalars="{_xml_escape(g.point_data[0][0])}"' if g.point_data
        else '') + '>\n')
    for a in g.point_data:
        tag(a)
    h.append('      </PointData>\n')
    h.append('      <CellData>\n')
    for a in g.cell_data:
        tag(a)
    h.append('      </CellData>\n')
    h.append('      <Points>\n')
    tag(pts)
    h.append('      </Points>\n')
    h.append('    </Piece>\n  </StructuredGrid>\n'
             '  <AppendedData encoding="raw">\n_')
    _write_file(path, ''.join(h).encode('latin-1') + b''.join(data) +
                b'\n  </AppendedData>\n</VTKFile>\n')


def _state_grid(r: ResultSteps, xy, last) -> _VtsGrid:
    """3D grid of the state at the end of step last (0: the bathymetry)"""
    g = _VtsGrid()
    z = result_horizons(r, last)
    g.nx, g.ny, g.nz = r.nx, r.ny, last + 1
    nxy = r.nx * r.ny
    x = xy[0].T.ravel()
    y = xy[1].T.ravel()
    pts = np.empty((g.nz * nxy, 3))
    elev = np.empty(g.nz * nxy, F32)
    for k in range(g.nz):
        zk = z[k].T.ravel()
        pts[k * nxy:(k + 1) * nxy, 0] = x
        pts[k * nxy:(k + 1) * nxy, 1] = y
        pts[k * nxy:(k + 1) * nxy, 2] = zk
        elev[k * nxy:(k + 1) * nxy] = zk
    g.points = pts
    g.point_data.append(_float_array('ELEVATION', elev))

    # Cells: layer L = k + 1 between surfaces k and k + 1 (step 0: one
    # layer of flat cells holding the base values)
    cx, cy = max(r.nx - 1, 1), max(r.ny - 1, 1)
    ncz = max(g.nz - 1, 1)
    layer_of = [0 if last == 0 else k + 1 for k in range(ncz)]
    ix = np.arange(cx)
    iy = np.arange(cy)
    ix1 = np.minimum(ix + 1, r.nx - 1)
    iy1 = np.minimum(iy + 1, r.ny - 1)
    thick, dtime, layer = [], [], []
    for L in layer_of:
        if L == 0:
            th = np.zeros((cx, cy), F32)
        else:
            a, b = z[L], z[L - 1]
            s = a[np.ix_(ix, iy)] - b[np.ix_(ix, iy)]
            s = s + a[np.ix_(ix1, iy)]
            s = s - b[np.ix_(ix1, iy)]
            s = s + a[np.ix_(ix, iy1)]
            s = s - b[np.ix_(ix, iy1)]
            s = s + a[np.ix_(ix1, iy1)]
            s = s - b[np.ix_(ix1, iy1)]
            th = (s / F32(4)).astype(F32)
        thick.append(th.T.ravel())
        dtime.append(np.full(cx * cy, r.time[L], F32))
        layer.append(np.full(cx * cy, L, np.int32))

    # With lateral motion, layer L at a node holds what was written at the
    # node it came from
    lateral = len(r.dx) > last and len(r.dy) > last
    cellv = {}
    for name in r.names:
        parts = []
        for L in layer_of:
            m = r.maps[L].get(name)
            if m is None:
                parts.append(np.full(cx * cy, _NAN, F32))
                continue
            if lateral and L > 0:
                m = _moved_layer(r, m, L, last)
            parts.append(_cell_means(m).T.ravel())
        cellv[name] = np.concatenate(parts)
    for name in r.names:
        g.cell_data.append(_float_array(name, cellv[name]))
    g.cell_data.append(_float_array('THICKNESS', np.concatenate(thick)))
    g.cell_data.append(_float_array('DEPOSITION_TIME',
                                    np.concatenate(dtime)))
    g.cell_data.append(_int_array('LAYER', np.concatenate(layer)))

    # Dominant sediment and mean diameter
    nsed = _num_seds(r)
    if nsed > 0:
        ncell = cx * cy * ncz
        has_diam = len(r.diameters) >= nsed
        best = np.zeros(ncell)
        total = np.zeros(ncell)
        sumd = np.zeros(ncell)
        dom = np.zeros(ncell, np.int32)
        for is_ in range(nsed):
            f32 = cellv[f'SED{is_ + 1}']
            f = f32.astype(np.float64)
            ok = np.isfinite(f)
            more = ok & (f > best)
            best = np.where(more, f, best)
            dom = np.where(more, is_ + 1, dom)
            total = total + np.where(ok, f, 0.0)
            if has_diam:  # the product in float32, as the result holds it
                fd = (f32 * F32(r.diameters[is_])).astype(np.float64)
                sumd = sumd + np.where(ok, fd, 0.0)
        g.cell_data.append(_int_array('DOMINANT_SED', dom))
        if has_diam:
            with np.errstate(invalid='ignore', divide='ignore'):
                diam = np.where(total > 0, sumd / total, np.nan).astype(F32)
            g.cell_data.append(_float_array('MEAN_DIAMETER', diam))

    g.field_data.append(('TIME', r.time[last]))
    g.field_data.append(('SEALEVEL', r.sealevel[last]))
    return g


def _sea_grid(r: ResultSteps, xy, last) -> _VtsGrid:
    """Sea-level plane over the grid at the end of step last"""
    g = _VtsGrid(2, 2, 1)
    pts = []
    for j in (0, r.ny - 1):
        for i in (0, r.nx - 1):
            pts.append((xy[0][i, j], xy[1][i, j], r.sealevel[last]))
    g.points = np.array(pts)
    g.field_data.append(('TIME', r.time[last]))
    g.field_data.append(('SEALEVEL', r.sealevel[last]))
    return g


def export_vts(r: ResultSteps, path):
    _write_vts(path, _state_grid(r, _node_xy(r), len(r.time) - 1))


def export_pvd(r: ResultSteps, path, every):
    xy = _node_xy(r)
    stem = os.path.splitext(os.path.basename(path))[0]
    dirname = stem + '_vts'
    folder = os.path.join(os.path.dirname(path), dirname)
    nt = len(r.time)
    width = max(4, len(str(nt - 1)))
    every = max(every, 1)
    h = ['<?xml version="1.0"?>\n'
         '<VTKFile type="Collection" version="1.0" '
         'byte_order="LittleEndian">\n  <Collection>\n']
    for t in range(nt):
        if t % every != 0 and t != nt - 1:
            continue
        num = str(t).rjust(width, '0')
        fmodel = f'{stem}_{num}.vts'
        fsea = f'{stem}_sea_{num}.vts'
        _write_vts(os.path.join(folder, fmodel), _state_grid(r, xy, t))
        _write_vts(os.path.join(folder, fsea), _sea_grid(r, xy, t))
        h.append(f'    <DataSet timestep="{_fmt7(r.time[t])}" part="0" '
                 f'file="{_xml_escape(dirname + "/" + fmodel)}" '
                 'name="model"/>\n')
        h.append(f'    <DataSet timestep="{_fmt7(r.time[t])}" part="1" '
                 f'file="{_xml_escape(dirname + "/" + fsea)}" '
                 'name="sealevel"/>\n')
    h.append('  </Collection>\n</VTKFile>\n')
    _write_file(path, ''.join(h).encode('latin-1'))


# NetCDF classic, 64-bit offset (CDF-2)

NC_CHAR, NC_FLOAT, NC_DOUBLE = 2, 5, 6


def _nc_u32(v):
    return struct.pack('>I', v)


def _nc_pad(b: bytes) -> bytes:
    return b + b'\0' * (-len(b) % 4)


def _nc_name(s) -> bytes:
    e = s.encode('latin-1')
    return _nc_pad(_nc_u32(len(e)) + e)


def _nc_attrs(attrs) -> bytes:
    if not attrs:
        return _nc_u32(0) + _nc_u32(0)
    out = [_nc_u32(0x0C), _nc_u32(len(attrs))]
    for name, typ, val in attrs:
        b = _nc_name(name) + _nc_u32(typ)
        if typ == NC_CHAR:
            e = val.encode('latin-1')
            b += _nc_u32(len(e)) + e
        else:
            b += _nc_u32(len(val)) + np.asarray(
                val, '>f4' if typ == NC_FLOAT else '>f8').tobytes()
        out.append(_nc_pad(b))
    return b''.join(out)


def _write_netcdf(path, dims, gattrs, nvars):
    for v in nvars:
        if len(v[4]) >= 0xFFFFFFFC:
            raise ExportError(f"NetCDF variable '{v[0]}' is too large (4 GB)")
    nvars = [(n, d, a, t, _nc_pad(data)) for n, d, a, t, data in nvars]

    def header(begins):
        b = [b'CDF\x02', _nc_u32(0), _nc_u32(0x0A), _nc_u32(len(dims))]
        for name, size in dims:
            b.append(_nc_name(name) + _nc_u32(size))
        b.append(_nc_attrs(gattrs))
        b.append(_nc_u32(0x0B) + _nc_u32(len(nvars)))
        for i, (name, vd, attrs, typ, data) in enumerate(nvars):
            b.append(_nc_name(name) + _nc_u32(len(vd)) +
                     b''.join(_nc_u32(d) for d in vd) + _nc_attrs(attrs) +
                     _nc_u32(typ) + _nc_u32(len(data)) +
                     struct.pack('>Q', begins[i]))
        return b''.join(b)

    pos = len(header([0] * len(nvars)))
    begins = []
    for v in nvars:
        begins.append(pos)
        pos += len(v[4])
    _write_file(path, header(begins) + b''.join(v[4] for v in nvars))


def export_netcdf(r: ResultSteps, path):
    nt = len(r.time)
    xy = _node_xy(r)
    z = result_horizons(r, nt - 1)
    DX, DY, DT = 0, 1, 2
    dims = [('x', r.nx), ('y', r.ny), ('time', nt)]

    def text(n, t):
        return n, NC_CHAR, t

    g = [text('Conventions', 'CF-1.8'), text('title', r.title),
         text('source', 'SedArch'),
         text('comment', 'x, y: distances along the grid axes from the grid '
              'origin; x_world, y_world: world coordinates. surface: surface '
              'at the end of each time step (step 0: bathymetry), as '
              'written, without TECTONICS (its elevation at that time is '
              'surface + TECTONICS of the step); horizon: the same surface '
              'eroded by the later ones, at its position at the end of the '
              'run (with the final TECTONICS); thickness: final thickness '
              'of the layer deposited in the step. Other variables are the '
              'maps of the result file.'),
         ('cellside', NC_DOUBLE, [r.cellside]),
         ('xorigin', NC_DOUBLE, [r.xorigin]),
         ('yorigin', NC_DOUBLE, [r.yorigin]),
         ('rotation', NC_DOUBLE, [r.rotation])]
    if r.diameters:
        g.append(('sed_diameters', NC_FLOAT, list(r.diameters)))
    nvars = []

    def vec_var(name, dim, v, attrs):
        nvars.append((name, [dim], attrs, NC_DOUBLE,
                      np.asarray(v, '>f8').tobytes()))

    vec_var('x', DX, [i * r.cellside for i in range(r.nx)],
            [text('long_name', 'distance along the grid rows from the grid '
                  'origin'), text('units', 'm'), text('axis', 'X')])
    vec_var('y', DY, [i * r.cellside for i in range(r.ny)],
            [text('long_name', 'distance along the grid columns from the '
                  'grid origin'), text('units', 'm'), text('axis', 'Y')])
    vec_var('time', DT, r.time, [text('long_name', 'time'),
                                 text('units', 'ka'), text('axis', 'T')])
    for name, a, long in (('x_world', xy[0], 'x world coordinate (easting)'),
                          ('y_world', xy[1],
                           'y world coordinate (northing)')):
        nvars.append((name, [DY, DX], [text('long_name', long),
                                       text('units', 'm')], NC_DOUBLE,
                      np.asarray(a.T, '>f8').tobytes()))
    nvars.append(('sealevel', [DT], [text('long_name', 'sea level'),
                                     text('units', 'm')], NC_FLOAT,
                  np.asarray(r.sealevel, '>f4').tobytes()))

    def map_var(name, attrs, grids):
        attrs = attrs + [text('coordinates', 'x_world y_world'),
                         ('_FillValue', NC_FLOAT, [math.nan])]
        nvars.append((name, [DT, DY, DX], attrs, NC_FLOAT,
                      b''.join(np.asarray(gr.T, '>f4').tobytes()
                               for gr in grids)))

    map_var('surface', [text('long_name', 'surface at the end of the time '
                             'step (step 0: bathymetry), without TECTONICS'),
                        text('units', 'm')], r.surface)
    map_var('horizon', [text('long_name', 'surface of the time step eroded '
                             'by the later surfaces, at the end of the run '
                             '(with TECTONICS)'), text('units', 'm')], z)
    map_var('thickness', [text('long_name', 'final thickness of the layer '
                               'deposited in the time step'),
                          text('units', 'm')],
            [np.zeros((r.nx, r.ny), F32)] +
            [(z[t] - z[t - 1]).astype(F32) for t in range(1, nt)])
    for name in r.names:
        empty = np.full((r.nx, r.ny), _NAN, F32)
        map_var(name, [text('long_name', name + ' of the result file')],
                [m.get(name, empty) for m in r.maps])
    _write_netcdf(path, dims, g, nvars)


# Reservoir and mapping formats

_MIN_ACTIVE = 0.01  # thinnest active cell (m)
_NULL = 1.0e30  # null value of ZMAP+ and CPS-3


def _keyword(out, name, v):
    """One keyword of a GRDECL file: values written six to a line, runs of
    equal values as n*value"""
    out.append(name + '\n')
    on_line = 0
    i = 0
    n = len(v)
    while i < n:
        j = i + 1
        while j < n and v[j] == v[i]:
            j += 1
        out.append(f' {j - i}*{v[i]}' if j - i > 1 else f' {v[i]}')
        on_line += 1
        if on_line == 6:
            out.append('\n')
            on_line = 0
        i = j
    if on_line > 0:
        out.append('\n')
    out.append('/\n\n')


def _layer_porosity(opt, f, d1, d2):
    """Mean porosity of a layer from depth d1 to d2 below the final surface:
    the fraction-weighted mean of phi0 exp(-z / c) over the layer"""
    total = phi = 0.0
    for i, fi in enumerate(f):
        if not fi > 0:
            continue
        p0 = opt.porosity[i]
        p = p0
        if opt.decay:
            c = opt.decay[i]
            a, b = max(d1, 0.0), max(d2, 0.0)
            if b - a > 1e-6:
                p = p0 * c / (b - a) * (math.exp(-a / c) - math.exp(-b / c))
            else:
                p = p0 * math.exp(-a / c)
        phi += fi * p
        total += fi
    return phi / total if total > 0 else 0.0


class _Layers:
    """Values of the layers at the nodes: the final horizons and every map
    of every layer, as the layers lie at the end of the run"""

    def __init__(self, r: ResultSteps, opt: ExportOptions):
        self.nx, self.ny = r.nx, r.ny
        last = len(r.time) - 1
        self.nz = nz = last
        self.z = result_horizons(r, last)
        self.nsed = nsed = _num_seds(r)
        self.sed = [[None] + [result_layer_map(r, f'SED{is_ + 1}', L, last)
                              for L in range(1, nz + 1)]
                    for is_ in range(nsed)]
        self.porosity = nsed > 0 and len(opt.porosity) == nsed and (
            not opt.decay or len(opt.decay) == nsed)
        if not self.porosity:
            return
        self.poro = [None] * (nz + 1)
        top = self.z[nz].astype(np.float64)
        for L in range(1, nz + 1):
            p = np.zeros((self.nx, self.ny), F32)
            seds = [None if g is None else g.astype(np.float64).tolist()
                    for g in (self.sed[is_][L] for is_ in range(nsed))]
            zl = self.z[L].astype(np.float64)
            zb = self.z[L - 1].astype(np.float64)
            d1 = (top - zl).tolist()
            d2 = (top - zb).tolist()
            for ix in range(self.nx):
                for iy in range(self.ny):
                    f = [0.0 if s is None else s[ix][iy] for s in seds]
                    p[ix, iy] = _layer_porosity(opt, f, d1[ix][iy],
                                                d2[ix][iy])
            self.poro[L] = p

    def thickness(self, L):
        """(nx, ny) float64 thicknesses of layer L"""
        return self.z[L].astype(np.float64) - self.z[L - 1].astype(np.float64)


def _fmt_array(fmt, a):
    """Strings of the values of a (in order)"""
    return [fmt % x for x in np.asarray(a, np.float64).ravel().tolist()]


def export_grdecl(r: ResultSteps, path, opt: ExportOptions):
    last = len(r.time) - 1
    if last < 1:
        raise ExportError(f"'{path}': the result has no step (no layer to "
                          'export)')
    ly = _Layers(r, opt)
    nx, ny, nz = r.nx, r.ny, ly.nz

    # Corner depths of every horizon: the mean of the horizon at the (up to
    # four) nodes around the corner, below elevation 0
    cx, cy = nx + 1, ny + 1
    corner = []
    for k in range(nz + 1):
        h = ly.z[k].astype(np.float64)
        c = np.zeros((cx, cy))
        for i in range(cx):
            xs = range(max(i - 1, 0), min(i, nx - 1) + 1)
            for j in range(cy):
                total = 0.0
                n = 0
                for iy in range(max(j - 1, 0), min(j, ny - 1) + 1):
                    for ix in xs:
                        total += h[ix, iy]
                        n += 1
                c[i, j] = -total / n
        corner.append(c)

    out = [f'-- {r.title}\n',
           f'-- SedArch corner-point grid of the final state: {nx} x {ny} '
           'cells (one per grid node, I west-east along the grid rows, J\n'
           f'-- south-north), {nz} layers (one per step; K = 1 the last '
           'step, at the top);\n'
           f'-- cell side {"%g" % r.cellside} m; depths in m below elevation '
           '0 (positive down)\n']
    nsed = ly.nsed
    for is_ in range(nsed):
        d = f' ({"%g" % r.diameters[is_]} mm)' if is_ < len(r.diameters) \
            else ''
        out.append(f'-- SED{is_ + 1}: fraction of grain class {is_ + 1}{d} '
                   'in the deposit of the step\n')
    prov = [n for n in r.names if n.startswith('PROV_')]
    for p, n in enumerate(prov):
        out.append(f'-- PROV{p + 1}: {n}\n')
    out.append('\nMAPUNITS\n METRES /\n\nGRIDUNIT\n METRES /\n\n')
    out.append(f'SPECGRID\n {nx} {ny} {nz} 1 F /\n\n')

    # Pillars: vertical lines at the cell corners from the top horizon to
    # the base
    v = []
    for j in range(cy):
        for i in range(cx):
            x, y = world_xy(r, i - 0.5, j - 0.5)
            top = corner[nz][i, j]
            base = corner[0][i, j]
            if base - top < 1.0:
                base = top + 1.0
            sx, sy = '%.3f' % x, '%.3f' % y
            v += [sx, sy, '%.3f' % top, sx, sy, '%.3f' % base]
    _keyword(out, 'COORD', v)

    # Corner depths: per layer from the top, the top face then the base
    # face; per face row by row, each row the near then the far corners,
    # two per cell
    v = []
    ii = np.repeat(np.arange(nx), 2) + np.tile([0, 1], nx)
    for K in range(1, nz + 1):
        L = nz - K + 1
        for face in (0, 1):
            h = corner[L if face == 0 else L - 1]
            for J in range(ny):
                for side in (0, 1):
                    v += _fmt_array('%.3f', h[ii, J + side])
    _keyword(out, 'ZCORN', v)

    # Cell values: K from the top, then J, then I
    active = [None] + [ly.thickness(L) >= _MIN_ACTIVE
                       for L in range(1, nz + 1)]

    def cells(value):
        """value(L) -> (nx, ny) strings, or a string for all"""
        res = []
        for K in range(1, nz + 1):
            L = nz - K + 1
            s = value(L)
            act = active[L].T.ravel().tolist()
            if isinstance(s, str):
                res += [s if a else '0' for a in act]
            else:
                res += [x if a else '0' for x, a in zip(s, act)]
        return res

    def finite(fmt, g):
        """Strings of g (in K-layer order: iy, then ix); '0' where it is not
        finite"""
        a = np.asarray(g, np.float64).T.ravel()
        return [fmt % x if math.isfinite(x) else '0' for x in a.tolist()]

    _keyword(out, 'ACTNUM', cells(lambda L: '1'))
    if ly.porosity:
        _keyword(out, 'PORO', cells(lambda L: finite('%.4f', ly.poro[L])))

    def map_cells(name, fmt):
        mp = [None] + [result_layer_map(r, name, L, last)
                       for L in range(1, nz + 1)]
        return cells(lambda L: '0' if mp[L] is None else finite(fmt, mp[L]))

    for is_ in range(nsed):
        _keyword(out, f'SED{is_ + 1}', map_cells(f'SED{is_ + 1}', '%.4f'))
    if nsed > 0:
        has_diam = len(r.diameters) >= nsed
        dom, diam = [], []
        for K in range(1, nz + 1):
            L = nz - K + 1
            act = active[L]
            best = np.zeros((nx, ny))
            total = np.zeros((nx, ny))
            sumd = np.zeros((nx, ny))
            d = np.zeros((nx, ny), np.int64)
            for is_ in range(nsed):
                g = ly.sed[is_][L]
                x = np.zeros((nx, ny)) if g is None else \
                    g.astype(np.float64)
                ok = np.isfinite(x)
                more = ok & (x > best)
                best = np.where(more, x, best)
                d = np.where(more, is_ + 1, d)
                total = total + np.where(ok, x, 0.0)
                if has_diam:
                    sumd = sumd + np.where(ok, x * r.diameters[is_], 0.0)
            with np.errstate(invalid='ignore', divide='ignore'):
                md = sumd / total
            for a, dd, t, m in zip(act.T.ravel().tolist(),
                                   d.T.ravel().tolist(),
                                   total.T.ravel().tolist(),
                                   md.T.ravel().tolist()):
                if not a:
                    dom.append('0')
                    diam.append('0')
                    continue
                dom.append(str(dd))
                diam.append('%.4f' % m if t > 0 else '0')
        _keyword(out, 'DOMSED', dom)
        if has_diam:
            _keyword(out, 'MEANDIAM', diam)
    _keyword(out, 'DEPTIME', cells(lambda L: '%.7g' % r.time[L]))
    _keyword(out, 'LAYER', cells(lambda L: str(L)))
    if 'FACIES' in r.names:
        _keyword(out, 'FACIES', map_cells('FACIES', '%.0f'))
    if len(r.net_body) == nz:
        # Written at the end of the run: already where the layers lie
        nb = [None] + list(r.net_body)
        _keyword(out, 'NTG', cells(
            lambda L: ['1' if x > 0 else '0'
                       for x in nb[L].T.ravel().tolist()]))
        _keyword(out, 'NETBODY', cells(lambda L: finite('%.0f', nb[L])))
    for p, n in enumerate(prov):
        _keyword(out, f'PROV{p + 1}', map_cells(n, '%.4f'))
    _write_file(path, ''.join(out).encode('latin-1'))


def _horizon_name(stem, k, nk, ext):
    """File name of horizon k in a folder of grids: <stem>_0003.<ext>"""
    width = max(4, len(str(nk - 1)))
    return f'{stem}_{str(k).rjust(width, "0")}{ext}'


def _value_lines(vals, fmt):
    """Values written five to a line"""
    out = []
    for i in range(0, len(vals), 5):
        out.append(''.join(fmt % x for x in vals[i:i + 5]) + '\n')
    return out


def _null(a):
    a = np.asarray(a, np.float64)
    return np.where(np.isfinite(a), a, _NULL).tolist()


def _write_zmap(r: ResultSteps, g, name, what, path):
    xmax = r.xorigin + (r.nx - 1) * r.cellside
    ymax = r.yorigin + (r.ny - 1) * r.cellside
    out = [f'! {r.title}\n! {what}\n', f'@{name} HEADER, GRID, 5\n',
           '15, 1.0E+30, , 4, 1\n',
           f'{r.ny}, {r.nx}, {"%.4f" % r.xorigin}, {"%.4f" % xmax}, '
           f'{"%.4f" % r.yorigin}, {"%.4f" % ymax}\n', '0.0, 0.0, 0.0\n@\n']
    # Column by column from the west, each from the north down
    vals = _null(g)
    for ix in range(r.nx):
        out += _value_lines(vals[ix][::-1], '%15.4f')
    _write_file(path, ''.join(out).encode('latin-1'))


def _write_cps(r: ResultSteps, g, name, path):
    xmax = r.xorigin + (r.nx - 1) * r.cellside
    ymax = r.yorigin + (r.ny - 1) * r.cellside
    a = np.asarray(g, np.float64)
    fin = a[np.isfinite(a)]
    zmin, zmax = (float(fin.min()), float(fin.max())) if fin.size else \
        (0.0, 0.0)
    out = ['FSASCI 0 1 COMPUTED 0 1.0E+30\nFSATTR 0 0\n',
           f'FSLIMI {"%.4f" % r.xorigin} {"%.4f" % xmax} '
           f'{"%.4f" % r.yorigin} {"%.4f" % ymax} {"%.4f" % zmin} '
           f'{"%.4f" % zmax}\n',
           f'FSNROW {r.ny} {r.nx}\n',
           f'FSXINC {"%.4f" % r.cellside} {"%.4f" % r.cellside}\n',
           f'->{name}\n']
    # Row by row from the north, each from the west
    vals = np.asarray(_null(g)).T.tolist()
    for iy in range(r.ny - 1, -1, -1):
        out += _value_lines(vals[iy], ' %.4f')
    _write_file(path, ''.join(out).encode('latin-1'))


def export_horizon_grids(r: ResultSteps, path):
    if r.rotation != 0:
        raise ExportError(f"'{path}': ZMAP+ and CPS-3 grids cannot be rotated "
                          f'(the grid has ROTATION {"%g" % r.rotation}); '
                          'export .xyz or .csv instead')
    ext = _ext(path)
    zmap = ext == '.zmap'
    last = len(r.time) - 1
    z = result_horizons(r, last)
    stem = os.path.splitext(os.path.basename(path))[0]
    folder = os.path.join(os.path.dirname(path),
                          stem + ('_zmap' if zmap else '_cps'))

    def one(k, file):
        name = f'HORIZON_{k}'
        what = (f'horizon {k}' + (' (bathymetry)' if k == 0 else
                                  f' (top of the deposit of step {k})') +
                f', time {"%.7g" % r.time[k]} ka, elevation (m) at the end '
                'of the run')
        if zmap:
            _write_zmap(r, z[k], name, what, file)
        else:
            _write_cps(r, z[k], name, file)

    one(last, path)
    for k in range(last + 1):
        one(k, os.path.join(folder, _horizon_name(stem, k, last + 1, ext)))


def export_csv(r: ResultSteps, path, opt: ExportOptions):
    last = len(r.time) - 1
    if last < 1:
        raise ExportError(f"'{path}': the result has no step (no layer to "
                          'export)')
    ly = _Layers(r, opt)
    head = 'ix,iy,x,y,layer,time_ka,top,base,thickness'
    if ly.porosity:
        head += ',porosity'
    for n in r.names:
        head += ',' + n
    body = len(r.net_body) == ly.nz
    if body:
        head += ',NET_BODY'
    out = [head + '\n']
    xy = _node_xy(r)
    # Node columns, row by row (iy, then ix)
    ixs = [str(i) for i in range(r.nx)] * r.ny
    iys = [str(j) for j in range(r.ny) for _ in range(r.nx)]
    xs = _fmt_array('%.3f', xy[0].T)
    ys = _fmt_array('%.3f', xy[1].T)
    for L in range(1, ly.nz + 1):
        top = ly.z[L].astype(np.float64).T.ravel()
        base = ly.z[L - 1].astype(np.float64).T.ravel()
        cols = [ixs, iys, xs, ys, [str(L)] * len(xs),
                ['%.7g' % r.time[L]] * len(xs), _fmt_array('%.4f', top),
                _fmt_array('%.4f', base), _fmt_array('%.4f', top - base)]
        if ly.porosity:
            cols.append(_fmt_array('%.4f', ly.poro[L].T))
        for n in r.names:
            m = result_layer_map(r, n, L, last)
            if m is None:
                cols.append([''] * len(xs))
            else:
                cols.append(['%.7g' % x if math.isfinite(x) else ''
                             for x in m.astype(np.float64).T.ravel()
                             .tolist()])
        if body:
            cols.append(_fmt_array('%.0f', r.net_body[L - 1].T))
        out += [','.join(row) + '\n' for row in zip(*cols)]
    _write_file(path, ''.join(out).encode('latin-1'))


def export_xyz(r: ResultSteps, path):
    last = len(r.time) - 1
    z = result_horizons(r, last)
    xy = _node_xy(r)
    xs = _fmt_array('%.3f', xy[0].T)
    ys = _fmt_array('%.3f', xy[1].T)
    out = []
    for k in range(last + 1):
        zs = _fmt_array('%.4f', z[k].T)
        ks = str(k)
        out += [f'{a} {b} {c} {ks}\n' for a, b, c in zip(xs, ys, zs)]
    _write_file(path, ''.join(out).encode('latin-1'))


def export_result(r: ResultSteps, path, every, opt=None):
    """Export a result to path (chosen by its extension). every: with .pvd,
    write every n-th time step (the last one is always written). Raises
    ExportError."""
    opt = opt or ExportOptions()
    e = _ext(path)
    if e == '.pvd':
        export_pvd(r, path, every)
    elif e == '.vts':
        export_vts(r, path)
    elif e == '.nc':
        export_netcdf(r, path)
    elif e == '.grdecl':
        export_grdecl(r, path, opt)
    elif e in ('.zmap', '.cps'):
        export_horizon_grids(r, path)
    elif e == '.csv':
        export_csv(r, path, opt)
    elif e == '.xyz':
        export_xyz(r, path)
    else:
        raise ExportError(f"export file '{path}' must end in {EXPORT_NAMES}")
