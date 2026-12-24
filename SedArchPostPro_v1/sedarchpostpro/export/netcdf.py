"""NetCDF (classic format with 64-bit offsets, CF conventions) of a result:
every time step's surface and maps, the eroded horizons and the final
thickness of each layer."""
from __future__ import annotations

import struct

import numpy as np

from ..core.result import Result, ToolError
from .common import node_xy, save

CHAR, FLOAT, DOUBLE = 2, 5, 6
DIM, ATTR, VAR = 0x0A, 0x0C, 0x0B


def _padded(b: bytes) -> bytes:
    return b + b'\0' * (-len(b) % 4)


def _name(s: str) -> bytes:
    e = s.encode('utf-8')
    return struct.pack('>I', len(e)) + _padded(e)


def _attrs(attrs) -> bytes:
    if not attrs:
        return struct.pack('>II', 0, 0)
    out = struct.pack('>II', ATTR, len(attrs))
    for name, val in attrs:
        if isinstance(val, str):
            e = val.encode('utf-8')
            out += _name(name) + struct.pack('>II', CHAR, len(e)) + _padded(e)
        else:
            single = getattr(val, 'dtype', None) == np.float32
            vals = np.atleast_1d(np.asarray(val, '>f4' if single else '>f8'))
            out += _name(name) + struct.pack(
                '>II', FLOAT if single else DOUBLE, len(vals)) + \
                _padded(vals.tobytes())
    return out


class NetCDF:
    def __init__(self, dims, attrs):
        self.dims = dims            # [(name, size)]
        self.attrs = attrs          # [(name, str | numbers)]
        self.vars = []              # (name, dim ids, attrs, type, data)

    def add(self, name, dims, attrs, data, kind=FLOAT):
        data = np.asarray(data, '>f4' if kind == FLOAT else '>f8').tobytes()
        if len(data) >= 0xFFFFFFFC:
            raise ToolError(f"NetCDF variable '{name}' is too large (4 GB)")
        self.vars.append((name, dims, attrs, kind, _padded(data)))

    def _header(self, begins) -> bytes:
        out = b'CDF\x02' + struct.pack('>I', 0)
        out += struct.pack('>II', DIM, len(self.dims))
        out += b''.join(_name(n) + struct.pack('>I', s) for n, s in self.dims)
        out += _attrs(self.attrs)
        out += struct.pack('>II', VAR, len(self.vars))
        for (name, dims, attrs, kind, data), begin in zip(self.vars, begins):
            out += _name(name) + struct.pack('>I', len(dims))
            out += b''.join(struct.pack('>I', d) for d in dims)
            out += _attrs(attrs) + struct.pack('>IIQ', kind, len(data), begin)
        return out

    def write(self, path):
        begin = len(self._header([0] * len(self.vars)))
        begins = []
        for v in self.vars:
            begins.append(begin)
            begin += len(v[4])
        save(path, self._header(begins) + b''.join(v[4] for v in self.vars))


def write_netcdf_result(r: Result, path):
    g = r.grid
    x, y = node_xy(r)
    horizon = r.horizons()
    gattrs = [('Conventions', 'CF-1.8'), ('title', r.title),
              ('source', 'SedArch'),
              ('comment', 'x, y: distances along the grid axes from the grid '
               'origin; x_world, y_world: world coordinates. surface: surface '
               'at the end of each time step (step 0: bathymetry), with the '
               'TECTONICS of the step; horizon: that surface where it lies at '
               'the end of the run (eroded by the later ones, compacted, '
               'moved); thickness: final thickness of the layer deposited in '
               'the step. Other variables are the maps of the result file.'),
              ('cellside', g.cellside), ('xorigin', g.xorigin),
              ('yorigin', g.yorigin), ('rotation', g.rotation)]
    if r.diameters.size:
        gattrs.append(('sed_diameters', r.diameters))
    X, Y, T = 0, 1, 2
    nc = NetCDF([('x', g.nx), ('y', g.ny), ('time', r.nsteps)], gattrs)
    nc.add('x', [X], [('long_name', 'distance along the grid rows from the '
                       'grid origin'), ('units', 'm'), ('axis', 'X')],
           np.arange(g.nx) * g.cellside, DOUBLE)
    nc.add('y', [Y], [('long_name', 'distance along the grid columns from '
                       'the grid origin'), ('units', 'm'), ('axis', 'Y')],
           np.arange(g.ny) * g.cellside, DOUBLE)
    nc.add('time', [T], [('long_name', 'time'), ('units', 'ka'),
                         ('axis', 'T')], r.time, DOUBLE)
    nc.add('x_world', [Y, X], [('long_name', 'x world coordinate (easting)'),
                               ('units', 'm')], x, DOUBLE)
    nc.add('y_world', [Y, X], [('long_name', 'y world coordinate '
                                '(northing)'), ('units', 'm')], y, DOUBLE)
    nc.add('sealevel', [T], [('long_name', 'sea level'), ('units', 'm')],
           r.sealevel)

    def maps(name, attrs, stack):
        nc.add(name, [T, Y, X], attrs + [('coordinates', 'x_world y_world'),
                                         ('_FillValue', np.float32([np.nan]))],
               np.transpose(stack, (0, 2, 1)))

    maps('surface', [('long_name', 'surface at the end of the time step '
                      '(step 0: bathymetry)'), ('units', 'm')], r.topography())
    maps('horizon', [('long_name', 'surface of the time step at the end of '
                      'the run, eroded by the later ones'), ('units', 'm')],
         horizon)
    maps('thickness', [('long_name', 'final thickness of the layer deposited '
                        'in the time step'), ('units', 'm')],
         np.concatenate((np.zeros_like(horizon[:1]),
                         np.diff(horizon, axis=0))))
    for name, stack in r.maps.items():
        maps(name, [('long_name', name + ' of the result file')], stack)
    nc.write(path)
