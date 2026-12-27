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
"""Import of a surface (e.g. the bathymetry) from scattered points or a grid
file, resampled on the model grid.

- IRAP classic ASCII grid (first number -996): the defined nodes; null value
  9999900
- otherwise X Y Z text (also EarthVision .evg): the first three numbers of
  each line (separated by blanks, tabs, commas or semicolons); lines starting
  with # or ! and lines not starting with a number are skipped; points with
  |z| >= 9999900 (null) are skipped
A map in the .grid or .gridb format under another name is refused: its rows
would be read as points.
z is multiplied by zfactor (-1 for depths positive downwards).

read_polylines reads named lines (e.g. fault traces from an interpretation)
in world coordinates.
"""

from __future__ import annotations

import math
import re
import sys

import numpy as np

from ..core.triangulation import Triangulation
from .gridb import MAGIC
from .numbers import format_g, parse_prefix
from ..numerics import REAL

_NULL = 9999900.0
_PI = 3.14159265358979323846
_WS = re.compile('[ \t\n\r\v\f]+')
_KEYWORD = re.compile(r'[ \t]*[A-Za-z]\w*[ \t]*=[ \t\r]*(#.*)?$')


def _split(s):
    return [t for t in _WS.split(s) if t]


def _is_null(z):
    return not math.isfinite(z) or abs(z) >= _NULL


def _number(tok):
    v, n = parse_prefix(tok)
    if n == 0 or n != len(tok):
        return None
    return v


class GridGeometry:
    """Node (ix, iy) is at
      x = xorigin + (ix cos(r) + iy sin(r)) * cellside
      y = yorigin + (-ix sin(r) + iy cos(r)) * cellside
    with r = rotation in degrees clockwise"""

    def __init__(self):
        self.xorigin = 0.0
        self.yorigin = 0.0
        self.cellside = 100.0
        self.rotation = 0.0
        self.nx = 0
        self.ny = 0

    def node_xy(self, ix, iy):
        r = -self.rotation * _PI / 180.0
        c, s = math.cos(r), math.sin(r)
        return (self.xorigin + (ix * c - iy * s) * self.cellside,
                self.yorigin + (ix * s + iy * c) * self.cellside)

    def grid_xy(self, x, y):
        r = -self.rotation * _PI / 180.0
        c, s = math.cos(r), math.sin(r)
        dx = x - self.xorigin
        dy = y - self.yorigin
        return ((dx * c + dy * s) / self.cellside,
                (-dx * s + dy * c) / self.cellside)


def _read_irap(tokens, zfactor, x, y, z, ostr):
    it = iter(tokens)
    head = []
    for _ in range(19):
        v = _number(next(it, ''))
        if v is None:
            print('ERROR: Incomplete IRAP header', file=ostr)
            return False
        head.append(v)
    ny, nx = int(head[1]), int(head[8])
    xinc, yinc, xmin, ymin = head[2], head[3], head[4], head[6]
    rot = head[9] * _PI / 180.0
    xrot, yrot = head[10], head[11]
    if nx < 1 or ny < 1:
        print(f'ERROR: IRAP grid size {nx} x {ny}', file=ostr)
        return False
    c, s = math.cos(rot), math.sin(rot)
    print(f'IRAP grid: {nx} x {ny} nodes, increments {format_g(xinc)} '
          f'{format_g(yinc)}, rotation {format_g(head[9])}', file=ostr)
    nnull = 0
    for iy in range(ny):
        for ix in range(nx):
            v = _number(next(it, ''))
            if v is None:
                print(f'ERROR: IRAP grid has fewer than {nx * ny} values',
                      file=ostr)
                return False
            if _is_null(v):
                nnull += 1
                continue
            dx = xmin + ix * xinc - xrot
            dy = ymin + iy * yinc - yrot
            x.append(xrot + dx * c - dy * s)
            y.append(yrot + dx * s + dy * c)
            z.append(v * zfactor)
    print(f'  null nodes skipped: {nnull}', file=ostr)
    return True


def _is_grid_text(text):
    """Whether a text is a map in the .grid format: the line above its first
    row of numbers is a keyword with nothing after the = ("BATHYMETRY =")"""
    last = ''
    for line in text.split('\n'):
        st = line.strip()
        if not st or st[0] in '#!':
            continue
        tokens = _split(re.sub('[,;]', ' ', line))
        if tokens and _number(tokens[0]) is not None:
            return _KEYWORD.match(last) is not None
        last = line
    return False


def _read_xyz(text, zfactor, x, y, z, ostr):
    nskip = nnull = 0
    for line in text.split('\n'):
        st = line.lstrip(' \t\r')
        if not st or st[0] in '#!':
            continue
        for ch in ',;\t\r':
            line = line.replace(ch, ' ')
        toks = _split(line)
        v = []
        for k in range(3):
            n = _number(toks[k]) if k < len(toks) else None
            if n is None:
                break
            v.append(n)
        if len(v) < 3:
            nskip += 1
            continue
        if _is_null(v[2]) or not math.isfinite(v[0]) or \
                not math.isfinite(v[1]):
            nnull += 1
            continue
        x.append(v[0])
        y.append(v[1])
        z.append(v[2] * zfactor)
    if nskip > 0:
        print(f'  text lines skipped: {nskip}', file=ostr)
    if nnull > 0:
        print(f'  null points skipped: {nnull}', file=ostr)
    return True


def read_surface_points(path, zfactor, ostr=sys.stdout):
    """(x, y, z) lists, or None on error"""
    try:
        with open(path, 'r', encoding='latin-1', newline='') as f:
            text = f.read()
    except OSError:
        print(f"ERROR: Unable to open surface file '{path}'", file=ostr)
        return None
    print(f"Importing surface file '{path}'", file=ostr)
    if text.startswith(MAGIC.decode('latin-1')) or _is_grid_text(text):
        print(f"ERROR: '{path}' is a map in the .grid format, but its name "
              'does not end in .grid (or .gridb if binary): rename the file',
              file=ostr)
        return None
    x, y, z = [], [], []
    tokens = _split(text)
    zfactor = float(zfactor)
    if tokens and tokens[0] == '-996':
        ok = _read_irap(tokens, zfactor, x, y, z, ostr)
    else:
        ok = _read_xyz(text, zfactor, x, y, z, ostr)
    if not ok:
        return None
    if not x:
        print(f"ERROR: No points found in '{path}'", file=ostr)
        return None
    print(f'  points read: {len(x)}, z from {format_g(min(z))} to '
          f'{format_g(max(z))}', file=ostr)
    return x, y, z


def fit_geometry(x, y, fitorigin, geom: GridGeometry, ostr=sys.stdout):
    if geom.cellside <= 0.0:
        print('ERROR: CELLSIDE must be positive', file=ostr)
        return False
    if not x:
        return False
    gxmin = gxmax = gymin = gymax = 0.0
    for i in range(len(x)):
        gx, gy = geom.grid_xy(x[i], y[i])
        if i == 0:
            gxmin = gxmax = gx
            gymin = gymax = gy
        gxmin = min(gxmin, gx)
        gxmax = max(gxmax, gx)
        gymin = min(gymin, gy)
        gymax = max(gymax, gy)
    if fitorigin:
        geom.xorigin, geom.yorigin = geom.node_xy(gxmin, gymin)
        gxmax -= gxmin
        gymax -= gymin
    eps = 1e-6
    if geom.nx <= 0:
        if gxmax < -eps:
            print('ERROR: Surface data lie before XORIGIN; set NX', file=ostr)
            return False
        geom.nx = int(math.floor(gxmax + eps)) + 1
    if geom.ny <= 0:
        if gymax < -eps:
            print('ERROR: Surface data lie before YORIGIN; set NY', file=ostr)
            return False
        geom.ny = int(math.floor(gymax + eps)) + 1
    return True


def regrid_surface(x, y, z, geom: GridGeometry, ostr=sys.stdout):
    """Grid (nx, ny) float32, or None on error"""
    if geom.nx < 1 or geom.ny < 1:
        print(f'ERROR: Grid size {geom.nx} x {geom.ny}', file=ostr)
        return None
    tri = Triangulation()
    nused = tri.build(x, y, z)
    if nused < len(x):
        print(f'  points at the same position skipped: {len(x) - nused}',
              file=ostr)
    grid = np.zeros((geom.nx, geom.ny), REAL)
    nfill = 0
    for iy in range(geom.ny):
        for ix in range(geom.nx):
            wx, wy = geom.node_xy(float(ix), float(iy))
            val = tri.interpolate(wx, wy)
            if val is None:
                val = tri.nearest(wx, wy)
                nfill += 1
            grid[ix, iy] = REAL(val)
    print(f'  grid: {geom.nx} x {geom.ny} nodes, cell side '
          f'{format_g(geom.cellside)}, origin {geom.xorigin:.2f} '
          f'{geom.yorigin:.2f}, rotation {format_g(geom.rotation)}', file=ostr)
    print(f'  z on grid from {format_g(grid.min())} to {format_g(grid.max())}',
          file=ostr)
    if nfill > 0:
        print(f'WARNING: {nfill} of {geom.nx * geom.ny} grid nodes lie '
              'outside the surface data; they take the value of the nearest '
              'point', file=ostr)
    return grid


def import_surface(path, zfactor, fitorigin, geom: GridGeometry,
                   ostr=sys.stdout):
    """Read a file and resample it on the grid; Grid or None"""
    pts = read_surface_points(path, zfactor, ostr)
    if pts is None:
        return None
    x, y, z = pts
    if not fit_geometry(x, y, fitorigin, geom, ostr):
        return None
    return regrid_surface(x, y, z, geom, ostr)


# Lines (fault traces) from an interpretation file

class Polyline:
    """A named line (e.g. a fault trace) in world coordinates"""

    def __init__(self, name=''):
        self.name = name
        self.x: list[float] = []
        self.y: list[float] = []


def _split_fields(line):
    """Fields of a row: split at commas, semicolons or tabs (empty fields
    kept) if it has any, else at blanks"""
    out = []
    delim = any(c in line for c in ',;\t')
    cur = []
    any_ = False

    def push():
        out.append(''.join(cur).strip(' \r'))
        cur.clear()

    for c in line:
        sep = c in ',;\t' if delim else c in ' \r'
        if sep:
            if delim or any_:
                push()
                any_ = False
        else:
            cur.append(c)
            any_ = True
    if any_ or (delim and cur):
        push()
    return out


_STRTOD = re.compile(r'[ \t\n\v\f\r]*[+-]?((\d+\.?\d*|\.\d+)([eE][+-]?\d+)?'
                     r'|inf(inity)?|nan)', re.IGNORECASE)


def _to_double(s):
    """The number of all of s (as strtod reads it), or None"""
    m = _STRTOD.match(s)
    if m is None or m.end() != len(s):
        return None
    return float(s)


def _unquote(s):
    if len(s) >= 2 and s[0] == '"' and s[-1] == '"':
        s = s[1:-1]
    return s


_X_NAMES = ('x', 'easting', 'east', 'x_utm', 'xcoord', 'x_coord')
_Y_NAMES = ('y', 'northing', 'north', 'y_utm', 'ycoord', 'y_coord')
_LINE_NAMES = ('name', 'fault', 'fault_name', 'id', 'line', 'polyline',
               'segment', 'stick')


def read_polylines(path):
    """Lines (e.g. fault traces) of a text file:
    - CSV or text with a header line naming the columns: x (or easting,
      east, x_utm), y (or northing, north, y_utm) and optionally the line
      (name, fault, fault_name, id, line, polyline, segment, stick); the
      rows of one line follow each other
    - otherwise X Y [Z] rows (blanks, tabs, commas or semicolons), lines
      separated by a blank line, a line starting with > (GMT; the text after
      it names the line) or a row 999 999 (Petrel and IRAP lines)
    Lines starting with # or ! are skipped. Unnamed lines are named by their
    number from 1. Returns the list of Polyline; raises ValueError with the
    reason of a failure."""
    try:
        with open(path, 'r', encoding='latin-1', newline='') as f:
            text = f.read()
    except OSError:
        raise ValueError(f"cannot open '{path}'")
    rows = text.split('\n')
    if rows and rows[-1] == '':
        rows.pop()
    lines: list[Polyline] = []
    ix = iy = iname = -1  # header columns
    header = False
    first = True
    open_ = False

    def start(n):
        nonlocal open_
        if open_ and lines and not lines[-1].x:
            if n:
                lines[-1].name = n
        else:
            lines.append(Polyline(n))
        open_ = True

    for nline, line in enumerate(rows, 1):
        b = len(line) - len(line.lstrip(' \t\r'))
        if b == len(line):  # blank: ends a line
            open_ = False
            continue
        c0 = line[b]
        if c0 in '#!':
            continue
        if c0 == '>':  # GMT segment header
            n = line[b + 1:]
            n = '' if not n.rstrip(' \t\r') else \
                n.lstrip(' \t').rstrip(' \t\r')
            open_ = False
            start(n)
            continue
        f = _split_fields(line[b:])
        if first:
            first = False
            if f and _to_double(f[0]) is None:  # header line
                header = True
                for k, h in enumerate(f):
                    h = _unquote(h.lower())
                    if ix < 0 and h in _X_NAMES:
                        ix = k
                    elif iy < 0 and h in _Y_NAMES:
                        iy = k
                    elif iname < 0 and h in _LINE_NAMES:
                        iname = k
                if ix < 0 or iy < 0:
                    raise ValueError(f'{path}: the header names no x and y '
                                     'columns (x or easting, y or northing)')
                continue
        if header:
            x = y = None
            if len(f) > max(ix, iy):
                x, y = _to_double(f[ix]), _to_double(f[iy])
            if x is None or y is None:
                raise ValueError(f'{path}: line {nline}: no x and y')
            n = ''
            if 0 <= iname < len(f):
                n = _unquote(f[iname])
            if not open_ or (iname >= 0 and n != lines[-1].name):
                open_ = False
                start(n)
        else:
            x = y = None
            if len(f) >= 2:
                x, y = _to_double(f[0]), _to_double(f[1])
            if x is None or y is None:
                raise ValueError(f'{path}: line {nline}: expected X Y [Z] '
                                 'numbers')
            if x == 999.0 and y == 999.0:  # Petrel and IRAP line separator
                open_ = False
                continue
            if not open_:
                start('')
        p = lines[-1]
        if p.x and p.x[-1] == x and p.y[-1] == y:
            continue  # repeated point
        p.x.append(x)
        p.y.append(y)
    kept = [p for p in lines if p.x]  # drop empty lines; number unnamed
    for i, p in enumerate(kept):
        if not p.name:
            p.name = str(i + 1)
    if not kept:
        raise ValueError(f'{path}: no lines found')
    return kept
