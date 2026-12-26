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
"""Facies classification ([[facies]]), net-to-gross and the connectivity of
the net (sand) bodies.

Each [[facies]] table is a class with rules; the deposit of a step (the
layers added in the step) is given, at every node at the end of the step,
the first class (in file order) whose rules it meets:
  water_depth  [min, max]: sea level less the surface (m; negative above
               sea level)
  sediments, fraction  [min, max]: part of the deposit made of the grain
               classes listed (1 = SED1, ...)
  thickness    [min, max]: thickness of the deposit of the step (m)
  environments names of ENV_CLASS classes ([paleoEnvironment.classes])
               the node may have at the end of the step
A rule not given always holds. A deposit that meets no class, and an empty
one, has class 0. The class stays with the layer for the rest of the run
(moving with the columns), even if the layer is later partly eroded. Layers
of a run continued from keep the class in their FACIES map (read as a class
of this run file), else they are class 0.

Classes with net = true are the net (reservoir) facies. After the last step
the net layers are joined into bodies: two net layers touch when they follow
each other in a column (empty layers between them do not separate them) or
when they are in neighbouring columns (west-east, south-north) and overlap
in elevation. Written:
  FACIES              with every step: the class of the deposit of the step
                      (0: none)
  NET_TO_GROSS        net thickness / deposit thickness (0: no deposit)
  NET_THICKNESS       net thickness (m)
  CONNECTED_FRACTION  part of the net thickness in the largest body
  NET_BODY            per step: rank of the body of the deposit of the step
                      (1 = the largest; 0: not net)
and in the log the volume of each class, the net-to-gross, the number of
bodies (and of those with 1 % of the net or more) and the part of the net
in the largest.
"""

from __future__ import annotations

import numpy as np

from .._jit import njit
from ..core.strata import layer_thickness
from ..errors import InputError
from ..io.records import Record
from ..io.numbers import format_g
from ..numerics import REAL
from ..paleoEnvironment.classes import NAMES as ENV_CLASS_NAMES

# The thicknesses of the parts of a deposit add up to its thickness only to
# this part of it
ROUNDING = 16.0 * float(np.finfo(REAL).eps)


def facies_on(classes) -> bool:
    return len(classes) > 0


class Facies:
    """Facies of the layers of every column"""

    def __init__(self):
        self.classes = []
        self.nx = self.ny = 0
        self.ncopy = 1  # copies of each grain class ([provenance])
        self.codes = None  # (columns, layers), as in Strata

    def setup(self, classes, strata, before=None):
        """Check the classes against the grain classes and start with the
        layers of strata: class 0, or with before (the FACIES map of each
        layer of the run continued from, or None) that class where it is one
        of the classes. Raises InputError."""
        self.classes = list(classes)
        nclass = strata.nclass
        if len(self.classes) > 250:
            raise InputError('[[facies]]: at most 250 classes')
        seen = set()
        for f in self.classes:
            if f.name in seen:
                raise InputError(f"[[facies]] name '{f.name}' is given twice")
            seen.add(f.name)
            for k in f.sediments:
                if k < 1 or k > nclass:
                    raise InputError(f"[[facies]] '{f.name}': sediment {k} is "
                                     f'not one of the {nclass} sediments')
        self.nx, self.ny = strata.nx, strata.ny
        self.ncopy = strata.ncopy
        self.codes = np.zeros((strata.ncol, strata.count), np.uint8)
        for k, m in enumerate(before or []):
            if m is None or k >= strata.count:
                continue
            c = np.asarray(m, np.float64).ravel(order='F')
            self.codes[:, k] = np.where(
                (c >= 0) & (c <= len(self.classes)), c, 0).astype(np.uint8)

    def describe(self, say):
        """Settings, for the log"""
        say(f'Facies: {len(self.classes)} class(es), the first that holds')
        for c, f in enumerate(self.classes):
            line = f'  {c + 1} {f.name}'
            if f.has_depth:
                line += f', water depth {format_g(f.depth_min)} to ' \
                    f'{format_g(f.depth_max)} m'
            if f.has_fraction:
                line += ', SED' + '+'.join(str(k) for k in f.sediments) + \
                    f' fraction {format_g(f.fraction_min)} to ' \
                    f'{format_g(f.fraction_max)}'
            if f.has_thickness:
                line += f', thickness {format_g(f.thickness_min)} to ' \
                    f'{format_g(f.thickness_max)} m'
            if f.environments:
                line += ', environment ' + '/'.join(
                    ENV_CLASS_NAMES[k] for k in f.environments)
            if not f.has_depth and not f.has_fraction and \
                    not f.has_thickness and not f.environments:
                line += ', always'
            say(line + (', net' if f.net else ''))

    def names(self):
        """Names of the classes (class i + 1 is names()[i])"""
        return [f.name for f in self.classes]

    def class_of(self, sed, h, d, env=-1) -> int:
        """Class of a deposit sed (thickness h) at water depth d in
        environment class env (-1: none)"""
        if not h > 0:
            return 0
        g = self.ncopy
        for c, f in enumerate(self.classes):
            if f.environments and env not in f.environments:
                continue
            if f.has_depth and (d < f.depth_min or d > f.depth_max):
                continue
            if f.has_thickness and (h < f.thickness_min or
                                    h > f.thickness_max):
                continue
            if f.has_fraction:
                s = 0.0
                for k in f.sediments:
                    for t in range(g):
                        s += float(sed[(k - 1) * g + t])
                frac = s / float(h)
                if frac < float(f.fraction_min) - ROUNDING or \
                        frac > float(f.fraction_max) + ROUNDING:
                    continue
            return c + 1
        return 0

    def after_step(self, strata, top, sealevel, env=None):
        """After a step: class the layers added since the last call (water
        depth sealevel - top; env: the ENV_CLASS map or None); they are one
        deposit with one class. Returns the class of the deposit of the step
        at every node."""
        nx, ny = self.nx, self.ny
        n0 = self.codes.shape[1]
        out = np.zeros((nx, ny), REAL)
        dep = strata.deposit(n0)
        h = dep.sum(axis=2)
        depth = REAL(sealevel) - top
        for iy in range(ny):
            for ix in range(nx):
                if h[ix, iy] > 0:
                    out[ix, iy] = self.class_of(
                        dep[ix, iy], h[ix, iy], depth[ix, iy],
                        -1 if env is None else int(env[ix, iy]))
        new = out.ravel(order='F').astype(np.uint8)
        self.codes = np.hstack([self.codes] +
                               [new[:, None]] * (strata.count - n0))
        return out

    def gather(self, src):
        """Every node takes the layers of node src[iy * nx + ix]"""
        self.codes = self.codes[src]

    def finish(self, strata, top, layers, cellside, out, say):
        """After the last step: the net-to-gross and body maps (to out) and
        the report (with say). layers: number of layers at the start and
        at the end of each step (as for [cementation])"""
        nx, ny = self.nx, self.ny
        nclass = len(self.classes)
        netclass = np.zeros(nclass + 1, np.bool_)
        for c, f in enumerate(self.classes):
            netclass[c + 1] = f.net
        counts = list(layers) if len(layers) else [0]
        # a continued run: the earlier steps, a layer each, come first
        counts = np.asarray(list(range(int(counts[0]))) + counts, np.int64)
        ntg, net, conn, body, classvol, bodyvol = _finish(
            strata.store, strata.count, self.codes, netclass,
            np.asarray(top, REAL), counts, nx, ny)
        out.write(Record('NET_TO_GROSS', ntg))
        out.write(Record('NET_THICKNESS', net))
        out.write(Record('CONNECTED_FRACTION', conn))
        out.write(Record('NET_BODY', body))

        # Report
        area = float(cellside) * float(cellside)
        allv = 0.0
        netvol = 0.0
        for c in range(nclass + 1):
            allv += classvol[c]
            if netclass[c]:
                netvol += classvol[c]
        say('\nFacies of the deposit (km3, part):')
        for c in range(nclass + 1):
            if c == 0 and classvol[0] <= 0:
                continue
            name = '(none)' if c == 0 else self.classes[c - 1].name
            part = classvol[c] / allv if allv > 0 else 0.0
            say(f'  {name:<24} {classvol[c] * area * 1e-9:.4f}  {part:.3f}' +
                ('  net' if netclass[c] else ''))
        if not netclass.any():
            say('No net facies (net = true): no net bodies')
            return
        largest = bodyvol[0] if len(bodyvol) else 0.0
        big = sum(1 for v in bodyvol if v >= 0.01 * netvol)
        say(f'Net: {netvol * area * 1e-9:.4f} km3, net-to-gross '
            f'{netvol / allv if allv > 0 else 0.0:.3f}; {len(bodyvol)} '
            f'bodies ({big} with 1 % of the net or more), the largest '
            f'{largest * area * 1e-9:.4f} km3 '
            f'({largest / netvol if netvol > 0 else 0.0:.3f} of the net)')


@njit
def _find(parent, i):
    while parent[i] != i:
        parent[i] = parent[parent[i]]
        i = parent[i]
    return i


@njit
def _unite(parent, a, b):
    a = _find(parent, a)
    b = _find(parent, b)
    if a < b:
        parent[b] = a
    elif b < a:
        parent[a] = b


@njit
def _join(parent, first, isnet, ztop, zbase, i, j):
    p = first[i]
    q = first[j]
    while p < first[i + 1] and q < first[j + 1]:
        if not isnet[p]:
            p += 1
            continue
        if not isnet[q]:
            q += 1
            continue
        if min(ztop[p], ztop[q]) > max(zbase[p], zbase[q]):
            _unite(parent, p, q)
        if ztop[p] < ztop[q]:
            p += 1
        else:
            q += 1


@njit
def _finish(store, n, codes, netclass, top, counts, nx, ny):
    nn = nx * ny
    nsteps = counts.size - 1
    nclass1 = netclass.shape[0]
    first = np.zeros(nn + 1, np.int64)
    for i in range(nn):
        first[i + 1] = first[i] + n
    ncell = first[nn]
    zbase = np.zeros(ncell, np.float64)
    ztop = np.zeros(ncell, np.float64)
    thick = np.zeros(ncell, np.float64)
    isnet = np.zeros(ncell, np.bool_)
    gross = np.zeros((nx, ny), REAL)
    net = np.zeros((nx, ny), REAL)
    classvol = np.zeros(nclass1, np.float64)
    for iy in range(ny):
        for ix in range(nx):
            i = iy * nx + ix
            z = np.float64(top[ix, iy])
            g = 0.0
            s = 0.0
            for layer in range(n - 1, -1, -1):
                c = first[i] + layer
                h = layer_thickness(store[i], layer)
                ztop[c] = z
                z -= h
                zbase[c] = z
                thick[c] = h
                k = codes[i, layer]
                isnet[c] = h > 0 and netclass[k]
                classvol[k] += h
                g += h
                if isnet[c]:
                    s += h
            gross[ix, iy] = REAL(g)
            net[ix, iy] = REAL(s)

    # Join the net layers: up the columns, then across neighbouring columns
    parent = np.arange(ncell)
    for i in range(nn):
        prev = 0
        have = False
        for c in range(first[i], first[i + 1]):
            if not thick[c] > 0:
                continue
            if have and isnet[c] and isnet[prev]:
                _unite(parent, prev, c)
            prev = c
            have = True
    for iy in range(ny):
        for ix in range(nx):
            i = iy * nx + ix
            if ix + 1 < nx:
                _join(parent, first, isnet, ztop, zbase, i, i + 1)
            if iy + 1 < ny:
                _join(parent, first, isnet, ztop, zbase, i, i + nx)

    # Bodies by volume (ties: in the order they are first met)
    vol = np.zeros(ncell, np.float64)
    met = np.zeros(ncell, np.bool_)
    roots = np.zeros(ncell, np.int64)
    nroots = 0
    for c in range(ncell):
        if not isnet[c]:
            continue
        r = _find(parent, c)
        if not met[r]:
            met[r] = True
            roots[nroots] = r
            nroots += 1
        vol[r] += thick[c]
    roots = roots[:nroots]
    order = np.argsort(-vol[roots], kind='mergesort')
    roots = roots[order]
    rank = np.zeros(ncell, np.int64)
    for k in range(nroots):
        rank[roots[k]] = k + 1
    bodyvol = vol[roots]

    ntg = np.zeros((nx, ny), REAL)
    conn = np.zeros((nx, ny), REAL)
    for iy in range(ny):
        for ix in range(nx):
            i = iy * nx + ix
            inlargest = 0.0
            for c in range(first[i], first[i + 1]):
                if isnet[c] and rank[_find(parent, c)] == 1:
                    inlargest += thick[c]
            if gross[ix, iy] > 0:
                ntg[ix, iy] = net[ix, iy] / gross[ix, iy]
            if net[ix, iy] > 0:
                conn[ix, iy] = REAL(inlargest / np.float64(net[ix, iy]))

    # Body of the deposit of each step: the largest one in its layers
    body = np.zeros((nx, ny, max(nsteps, 0)), REAL)
    for iy in range(ny):
        for ix in range(nx):
            i = iy * nx + ix
            for k in range(1, nsteps + 1):
                best = 0
                for layer in range(counts[k - 1], min(counts[k], n)):
                    c = first[i] + layer
                    if not isnet[c]:
                        continue
                    r = rank[_find(parent, c)]
                    if best == 0 or r < best:
                        best = r
                body[ix, iy, k - 1] = REAL(best)
    return ntg, net, conn, body, classvol, bodyvol
