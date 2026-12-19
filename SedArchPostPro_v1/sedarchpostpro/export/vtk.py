"""ParaView files: VTK structured grids (.vts) and time series (.pvd).

The points of a grid are the nodes of the surfaces as eroded at the time
shown, from the bathymetry up; cell k lies between surfaces k and k + 1
and holds the layer deposited in step k + 1. Cell values are means of the
corner values of the layer, with THICKNESS, DEPOSITION_TIME, LAYER and,
with sediment fractions, DOMINANT_SED (1 = SED1, ...) and MEAN_DIAMETER.
Point data is the ELEVATION. At step 0 the grid is the bathymetry with
the base fractions.
"""
from __future__ import annotations

import os
import struct
import warnings
from xml.sax.saxutils import quoteattr

import numpy as np

from ..core.result import Result
from .common import cell_means, node_xy, save


# cell arrays of the export itself; maps of the same name are left out
OWN = ('THICKNESS', 'DEPOSITION_TIME', 'LAYER', 'DOMINANT_SED',
       'MEAN_DIAMETER')


def _cells(a):
    """Values (cx, cy) in VTK order, x fastest"""
    return np.asarray(a).T.ravel()


class _Vts:
    """A structured grid with its arrays, written in the appended raw
    format"""

    def __init__(self, shape, points):
        self.shape = shape                  # nodes nx, ny, nz
        self.points = points                # (nz, ny, nx, 3)
        self.point, self.cell, self.field = [], [], []

    def add(self, where, name, values, kind='Float32'):
        dtype = '<f4' if kind == 'Float32' else '<i4'
        where.append((name, kind, np.asarray(values, dtype).tobytes()))

    def write(self, path):
        nx, ny, nz = self.shape
        extent = f'0 {nx - 1} 0 {ny - 1} 0 {nz - 1}'
        head, blob = [], bytearray()

        def array(name, kind, data, comps=1):
            ncomp = f' NumberOfComponents="{comps}"' if comps > 1 else ''
            head.append(f'        <DataArray type="{kind}" Name='
                        f'{quoteattr(name)}{ncomp} format="appended" '
                        f'offset="{len(blob)}"/>\n')
            blob.extend(struct.pack('<Q', len(data)) + data)

        head.append('<?xml version="1.0"?>\n<VTKFile type="StructuredGrid" '
                    'version="1.0" byte_order="LittleEndian" '
                    'header_type="UInt64">\n'
                    f'  <StructuredGrid WholeExtent="{extent}">\n')
        if self.field:
            head.append('    <FieldData>\n')
            for name, v in self.field:
                head.append(f'      <DataArray type="Float64" Name='
                            f'{quoteattr(name)} NumberOfTuples="1" '
                            f'format="ascii">{v:.7g}</DataArray>\n')
            head.append('    </FieldData>\n')
        head.append(f'    <Piece Extent="{extent}">\n      <PointData' +
                    (f' Scalars={quoteattr(self.point[0][0])}'
                     if self.point else '') + '>\n')
        for a in self.point:
            array(*a)
        head.append('      </PointData>\n      <CellData>\n')
        for a in self.cell:
            array(*a)
        head.append('      </CellData>\n      <Points>\n')
        array('Points', 'Float64',
              np.asarray(self.points, '<f8').tobytes(), 3)
        head.append('      </Points>\n    </Piece>\n  </StructuredGrid>\n'
                    '  <AppendedData encoding="raw">\n_')
        save(path, ''.join(head).encode('utf-8') + bytes(blob) +
             b'\n  </AppendedData>\n</VTKFile>\n')


def state_grid(r: Result, last: int) -> _Vts:
    """The model at the end of step last (0: the bathymetry)"""
    g = r.grid
    z = Result.eroded(r.surface[:last + 1])
    x, y = node_xy(r)
    nz = last + 1
    pts = np.empty((nz, g.ny, g.nx, 3))
    pts[..., 0], pts[..., 1] = x, y
    pts[..., 2] = np.transpose(z, (0, 2, 1))
    v = _Vts((g.nx, g.ny, nz), pts.ravel())
    v.add(v.point, 'ELEVATION', np.transpose(z, (0, 2, 1)).ravel())

    layers = [0] if last == 0 else list(range(1, last + 1))
    ncell = max(g.nx - 1, 1) * max(g.ny - 1, 1)
    means = {name: np.concatenate([_cells(cell_means(r.maps[name][k]))
                                   for k in layers]) for name in r.maps}
    for name, a in means.items():
        if name not in OWN:
            v.add(v.cell, name, a)
    thick = [np.zeros(ncell) if k == 0 else
             _cells(cell_means(z[k] - z[k - 1])) for k in layers]
    v.add(v.cell, 'THICKNESS', np.concatenate(thick))
    v.add(v.cell, 'DEPOSITION_TIME', np.repeat(r.time[layers], ncell))
    v.add(v.cell, 'LAYER', np.repeat(layers, ncell), 'Int32')

    seds = r.sed_names
    if seds:
        f = np.stack([means[n] for n in seds])           # (nsed, cells)
        known = np.isfinite(f).any(axis=0)
        f0 = np.nan_to_num(f)
        r6 = np.round(f0, 6)                 # equal shares: the first type
        dom = np.where(known & (r6.max(axis=0) > 0), r6.argmax(axis=0) + 1, 0)
        v.add(v.cell, 'DOMINANT_SED', dom, 'Int32')
        if r.diameters.size >= len(seds):
            tot = f0.sum(axis=0)
            with np.errstate(invalid='ignore', divide='ignore'):
                d = (f0 * r.diameters[:len(seds), None]).sum(axis=0) / tot
            v.add(v.cell, 'MEAN_DIAMETER', np.where(tot > 0, d, np.nan))
    v.field = [('TIME', r.time[last]), ('SEALEVEL', r.sealevel[last])]
    return v


def sea_grid(r: Result, last: int) -> _Vts:
    """The sea-level plane over the grid corners"""
    g = r.grid
    x, y = g.to_world([0, g.nx - 1, 0, g.nx - 1], [0, 0, g.ny - 1, g.ny - 1])
    pts = np.column_stack([x, y, np.full(4, r.sealevel[last])])
    v = _Vts((2, 2, 1), pts.ravel())
    v.field = [('TIME', r.time[last]), ('SEALEVEL', r.sealevel[last])]
    return v


def write_vts_result(r: Result, path):
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        state_grid(r, r.nsteps - 1).write(path)


def write_pvd(r: Result, path, every=1):
    """A time series: every n-th step and the last, each a model grid and
    a sea-level plane in the folder <name>_vts/"""
    stem = os.path.splitext(os.path.basename(str(path)))[0]
    sub = stem + '_vts'
    folder = os.path.join(os.path.dirname(str(path)), sub)
    n = r.nsteps
    width = max(4, len(str(n - 1)))
    steps = sorted(set(range(0, n, max(int(every), 1))) | {n - 1})
    rows = []
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        for k in steps:
            num = str(k).zfill(width)
            for part, (name, grid) in enumerate(
                    ((f'{stem}_{num}.vts', state_grid(r, k)),
                     (f'{stem}_sea_{num}.vts', sea_grid(r, k)))):
                grid.write(os.path.join(folder, name))
                rows.append(f'    <DataSet timestep="{r.time[k]:.7g}" '
                            f'part="{part}" file={quoteattr(sub + "/" + name)}'
                            f' name="{("model", "sealevel")[part]}"/>\n')
    save(path, ('<?xml version="1.0"?>\n<VTKFile type="Collection" '
                'version="1.0" byte_order="LittleEndian">\n  <Collection>\n'
                + ''.join(rows) + '  </Collection>\n</VTKFile>\n')
         .encode('utf-8'))
