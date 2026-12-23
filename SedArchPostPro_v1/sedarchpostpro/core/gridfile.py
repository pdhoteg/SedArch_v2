"""Reading and writing results and maps (.grid text, .gridb binary).

Both forms hold the same records, each a keyword and a value: a number, a
vector, a grid, a stack of grids or text. A result is a header (TITLE,
SED_DIAMETERS, CELLSIDE, XORIGIN, YORIGIN, ROTATION, ...), then one block
per time step starting with TIME (SEALEVEL, the surface BATHYMETRY or
SURFACE_<time>, then the maps of the step), then optional stacks of grids
(HORIZON_SHIFT, ...). A map file holds one grid.

Text layout: "KEYWORD = value" records; "!" starts a comment. A value is
text in quotes, or numbers: one line is a number or a vector, several
lines are the rows of a grid (south row first, x along the row), a blank
line starts the next layer of a stack and two blank lines the next part
of a group.

Binary layout (little-endian): "SEDGRIDB", uint32 version 1, then records
of uint8 kind, uint16 keyword length and the keyword, followed by
  0 nothing   1 float32   2 uint32 n, n float32
  3 uint32 nx, ny, nx*ny float32 (x fastest)
  4 uint8 column flag, uint32 nx, ny, nz, nx*ny*nz float32 (x fastest)
  5 uint32 count, count times (uint32 nx, ny, nz, values)
  7 uint32 length, text   8 uint8 flag, uint32 count, count texts
  9 uint32 lines, each uint32 n and n float32 (the rows of a text grid,
    south row first; rows without a keyword continue the grid above as
    the next layer)
  10 uint32 length, a "KEYWORD = value" line kept as text
"""
from __future__ import annotations

import os
import re
import struct

import numpy as np

from .result import Grid, Result, ToolError
from .surfaces import (canonical_keyword, layer_surface_name,
                       SURFACE_KEYWORD, SURFACE_STDV_KEYWORD)

MAGIC = b'SEDGRIDB'
GEOMETRY = ('CELLSIDE', 'XORIGIN', 'YORIGIN', 'ROTATION')


def is_binary(path) -> bool:
    return str(path).lower().endswith('.gridb')


# ------------------------------------------------------------- records

def _as_written(key):
    return key


def _text_line(line, name):
    """(keyword, value) of a "KEYWORD = value" line, or None"""
    if '=' not in line:
        return None
    key, val = (t.strip() for t in line.split('=', 1))
    if val.startswith('"'):
        return name(key), val.strip('"')
    try:
        nums = [float(w) for w in val.split()]
    except ValueError:
        return name(key), val
    if not nums:
        return None
    return name(key), (nums[0] if len(nums) == 1 else np.array(nums))


def _records_binary(path, name):
    with open(path, 'rb') as f:
        data = f.read()
    if data[:8] != MAGIC:
        raise ToolError(f"'{path}' is not a .gridb file")
    pos = 12
    rows_key, rows = None, []   # a grid given as rows, maybe several layers

    def u32(n=1):
        nonlocal pos
        v = struct.unpack_from(f'<{n}I', data, pos)
        pos += 4 * n
        return v

    def floats(n):
        nonlocal pos
        a = np.frombuffer(data, '<f4', n, pos).astype(np.float64)
        pos += 4 * n
        return a

    def text():
        nonlocal pos
        (n,) = u32()
        s = data[pos:pos + n].decode('latin-1')
        pos += n
        return s

    def rows_value():
        if len(rows) == 1:
            return _shaped(rows[0])
        return np.concatenate(rows, axis=2)

    while pos < len(data):
        kind, klen = struct.unpack_from('<BH', data, pos)
        pos += 3
        key = name(data[pos:pos + klen].decode('latin-1'))
        pos += klen
        if kind == 0:
            continue
        if kind == 9:
            (nlines,) = u32()
            lines = []
            for _ in range(nlines):
                (n,) = u32()
                lines.append(floats(n))
            if len({len(x) for x in lines}) != 1:
                raise ToolError(f"'{path}': rows of unequal length in {key}")
            layer = np.array(lines).T[:, :, None]
            if not key and rows and rows[0].shape == layer.shape:
                rows.append(layer)
                continue
            if rows:
                yield rows_key, rows_value()
            rows_key, rows = key, [layer]
            continue
        if rows:
            yield rows_key, rows_value()
            rows_key, rows = None, []
        if kind == 1:
            yield key, float(floats(1)[0])
        elif kind == 2:
            (n,) = u32()
            yield key, floats(n)
        elif kind == 3:
            nx, ny = u32(2)
            yield key, floats(nx * ny).reshape((nx, ny), order='F')
        elif kind == 4:
            pos += 1
            nx, ny, nz = u32(3)
            yield key, _shaped(floats(nx * ny * nz).reshape((nx, ny, nz),
                                                            order='F'))
        elif kind == 5:
            (count,) = u32()
            parts = []
            for _ in range(count):
                nx, ny, nz = u32(3)
                parts.append(floats(nx * ny * nz).reshape((nx, ny, nz),
                                                          order='F'))
            yield key, _stacked(parts)
        elif kind == 7:
            yield key, text()
        elif kind == 8:
            pos += 1
            (count,) = u32()
            yield key, ' '.join(text() for _ in range(count))
        elif kind == 10:
            kv = _text_line(text(), name)
            if kv:
                yield kv
        elif kind == 6:
            (n,) = u32()
            floats(2 * n)
        else:
            raise ToolError(f"'{path}': unknown record kind {kind}")
    if rows:
        yield rows_key, rows_value()


def _shaped(a):
    """A value with its unit axes dropped: number, vector, grid or stack"""
    nx, ny, nz = a.shape
    if nz > 1:
        return a
    if ny > 1:
        return a[:, :, 0]
    if nx > 1:
        return a[:, 0, 0]
    return float(a[0, 0, 0])


def _stacked(parts):
    if len(parts) == 1:
        return _shaped(parts[0])
    if all(p.shape == parts[0].shape and p.shape[2] == 1 for p in parts):
        return np.concatenate(parts, axis=2)
    return np.concatenate([p.reshape(-1) for p in parts])


def _has_equal(line):
    eq = line.find('=')
    qt = line.find('"')
    return eq >= 0 and (qt < 0 or eq < qt)


def _number_block(lines, where):
    """Numbers of a value: rows, layers (one blank line) and parts (two)"""
    parts, layers, rows, blanks = [], [], [], 0

    def close_layer():
        nonlocal rows
        if rows:
            if len({len(r) for r in rows}) != 1:
                raise ToolError(f'{where}: rows of unequal length')
            layers.append(np.array(rows).T)
            rows = []

    def close_part():
        close_layer()
        if layers:
            if len({a.shape for a in layers}) != 1:
                raise ToolError(f'{where}: layers of unequal size')
            parts.append(np.stack(layers, axis=2))
            layers.clear()

    for line in lines:
        words = line.split()
        if not words:
            blanks += 1
            continue
        if blanks == 1:
            close_layer()
        elif blanks >= 2:
            close_part()
        blanks = 0
        try:
            rows.append([float(w) for w in words])
        except ValueError:
            raise ToolError(f'{where}: not a number in "{line.strip()}"')
    close_part()
    return _stacked(parts) if parts else ''


def _records_text(path, name):
    try:
        with open(path, encoding='latin-1') as f:
            lines = [ln.split('!', 1)[0].rstrip() for ln in f]
    except OSError as e:
        raise ToolError(f"cannot read '{path}': {e.strerror}")
    starts = [i for i, ln in enumerate(lines) if _has_equal(ln)]
    for n, i in enumerate(starts):
        key, first = lines[i].split('=', 1)
        key = name(key.strip())
        body = [first] + lines[i + 1:starts[n + 1] if n + 1 < len(starts)
                               else len(lines)]
        while body and not body[-1].strip():
            body.pop()
        text = ' '.join(b.strip() for b in body).strip()
        if text.startswith('"'):
            yield key, ' '.join(re.findall(r'"([^"]*)"', text))
        elif not text:
            yield key, ''
        else:
            if not first.strip():
                body = body[1:]
            try:
                value = _number_block(body, f'{path}: {key}')
            except ToolError:
                if sum(1 for b in body if b.strip()) > 1:
                    raise
                value = text               # one line of unquoted text
            yield key, value


def records(path, as_written=False):
    """(keyword, value) of every record; surface names are given as
    SURFACE (SURFACE_STDV for their standard deviations), unless
    as_written"""
    if not os.path.isfile(path):
        raise ToolError(f"file not found: '{path}'")
    name = _as_written if as_written else canonical_keyword
    return (_records_binary if is_binary(path) else _records_text)(path, name)


# ------------------------------------------------------------- reading

def read_result(path) -> Result:
    return result_from_records(records(path), path)


def result_from_records(items, path) -> Result:
    """The result held by (keyword, value) records of a file"""
    header, steps, volumes = {}, [], {}
    for key, val in items:
        if key == 'TIME':
            steps.append({"TIME": float(np.ravel(val)[0])})
            continue
        if isinstance(val, np.ndarray) and val.ndim == 3:
            volumes[key] = np.moveaxis(val, 2, 0)
            continue
        (steps[-1] if steps else header)[key] = val
    if not steps:
        raise ToolError(f"'{path}' is not a SedArch result (no TIME)")

    def number(d, key, default):
        v = d.get(key)
        return float(np.ravel(v)[0]) if v is not None and \
            not isinstance(v, str) else default

    first = steps[0].get(SURFACE_KEYWORD)
    if not isinstance(first, np.ndarray) or first.ndim != 2:
        raise ToolError(f"'{path}': no surface (BATHYMETRY) in the first "
                        'step')
    nx, ny = first.shape
    grid = Grid(nx, ny, number(header, 'CELLSIDE', 100.0),
                number(header, 'XORIGIN', 0.0), number(header, 'YORIGIN', 0.0),
                number(header, 'ROTATION', 0.0))
    n = len(steps)
    surface = np.empty((n, nx, ny))
    maps, step_values = {}, {}
    for k, st in enumerate(steps):
        s = st.get(SURFACE_KEYWORD)
        if not isinstance(s, np.ndarray) or s.shape != (nx, ny):
            raise ToolError(f"'{path}': the surface of step {k} (TIME = "
                            f"{st['TIME']:g}) is missing or has another size")
        surface[k] = s
        for key, val in st.items():
            if key in ('TIME', 'SEALEVEL', SURFACE_KEYWORD):
                continue
            if isinstance(val, np.ndarray) and val.shape == (nx, ny):
                maps.setdefault(key, np.full((n, nx, ny), np.nan))[k] = val
            elif isinstance(val, float):
                step_values.setdefault(key, np.full(n, np.nan))[k] = val
    title = header.pop('TITLE', '')
    diam = header.pop('SED_DIAMETERS', None)
    for g in GEOMETRY:
        header.pop(g, None)
    return Result(
        grid=grid,
        time=np.array([st['TIME'] for st in steps]),
        sealevel=np.array([number(st, 'SEALEVEL', 0.0) for st in steps]),
        surface=surface, maps=maps, title=title if isinstance(title, str)
        else '', diameters=np.atleast_1d(np.asarray(
            diam if diam is not None else [], float)),
        header=header, step_values=step_values, volumes=volumes)


def read_map(path, nx=None, ny=None) -> np.ndarray:
    """The first grid of a map file (nx, ny); ToolError if it has not the
    size asked for"""
    for key, val in records(path):
        if isinstance(val, np.ndarray) and val.ndim == 2:
            if nx is not None and val.shape != (nx, ny):
                raise ToolError(f"'{path}' is {val.shape[0]} x "
                                f"{val.shape[1]} nodes, the model {nx} x {ny}")
            return val
    raise ToolError(f"'{path}' holds no grid")


# ------------------------------------------------------------- writing

def _g(v, digits=7):
    return '%.*g' % (digits, float(v))


def _rows(g):
    """A grid (nx, ny) as text rows, south row first, right-aligned"""
    cells = [[_g(v) for v in row] for row in np.asarray(g).T]
    width = max(len(c) for row in cells for c in row) + 1
    return ''.join(''.join(c.rjust(width) for c in row) + '\n'
                   for row in cells)


class _Text:
    def __init__(self):
        self.parts = []

    def string(self, key, s):
        self.parts.append(f'{key} = "{s}"\n')

    def number(self, key, v):
        self.parts.append(f'{key} = {_g(v, 10)}\n')

    def vector(self, key, v):
        self.parts.append(f'{key} = ' + ' '.join(_g(x) for x in v) + '\n')

    def grid(self, key, g):
        self.parts.append(f'{key} =\n' + _rows(g))

    def stack(self, key, v):
        self.parts.append(f'{key} =\n' + '\n'.join(
            _rows(v[:, :, k]) for k in range(v.shape[2])))

    def save(self, path):
        with open(path, 'w', encoding='latin-1', newline='\n') as f:
            f.write(''.join(self.parts))


class _Binary:
    def __init__(self):
        self.parts = [MAGIC, struct.pack('<I', 1)]

    def _start(self, kind, key):
        k = key.encode('latin-1')
        self.parts.append(struct.pack('<BH', kind, len(k)) + k)

    def _f32(self, a):
        self.parts.append(np.asarray(a, '<f4').ravel(order='F').tobytes())

    def string(self, key, s):
        self._start(7, key)
        b = s.encode('latin-1')
        self.parts.append(struct.pack('<I', len(b)) + b)

    def number(self, key, v):
        self._start(1, key)
        self._f32([v])

    def vector(self, key, v):
        v = np.atleast_1d(v)
        self._start(2, key)
        self.parts.append(struct.pack('<I', v.size))
        self._f32(v)

    def grid(self, key, g):
        self._start(3, key)
        self.parts.append(struct.pack('<2I', *g.shape))
        self._f32(g)

    def stack(self, key, v):
        self._start(4, key)
        self.parts.append(b'\0' + struct.pack('<3I', *v.shape))
        self._f32(v)

    def save(self, path):
        with open(path, 'wb') as f:
            f.write(b''.join(self.parts))


def _writer(path):
    return _Binary() if is_binary(path) else _Text()


def _put(w, key, val):
    if isinstance(val, str):
        w.string(key, val)
    elif np.ndim(val) == 0:
        w.number(key, float(val))
    elif np.ndim(val) == 1:
        w.vector(key, val)
    elif np.ndim(val) == 2:
        w.grid(key, val)
    else:
        w.stack(key, val)


def write_result(r: Result, path) -> None:
    w = _writer(path)
    if r.title:
        w.string('TITLE', r.title)
    if r.diameters.size:
        w.vector('SED_DIAMETERS', r.diameters)
    g = r.grid
    for key, v in zip(GEOMETRY, (g.cellside, g.xorigin, g.yorigin,
                                 g.rotation)):
        w.number(key, v)
    for key, v in r.header.items():
        _put(w, key, v)
    for k in range(r.nsteps):
        w.number('TIME', r.time[k])
        w.number('SEALEVEL', r.sealevel[k])
        for key, v in r.step_values.items():
            if np.isfinite(v[k]):
                w.number(key, v[k])
        name = layer_surface_name(k, r.time[k])
        w.grid(name, r.surface[k])
        for key, v in r.maps.items():
            if not np.all(np.isnan(v[k])):
                if key == SURFACE_STDV_KEYWORD:
                    w.grid(name + '_STDV', v[k])
                else:
                    w.grid(key, v[k])
    for key, v in r.volumes.items():
        w.stack(key, np.moveaxis(v, 0, 2))
    try:
        w.save(path)
    except OSError as e:
        raise ToolError(f"cannot write '{path}': {e.strerror}")


def write_records(path, items) -> None:
    """A file of the records (keyword, value) given"""
    w = _writer(path)
    for key, val in items:
        _put(w, key, val)
    try:
        w.save(path)
    except OSError as e:
        raise ToolError(f"cannot write '{path}': {e.strerror}")
