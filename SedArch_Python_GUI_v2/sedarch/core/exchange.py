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
"""Exchange of sediment between the bed and a flow.

Capacity. In fractional transport each class moves at its own capacity,
reduced to the part F_i of the bed it covers (Hirano 1971, eq. 7; Parker
1991, eq. 13b): q_i = F_i M_i q_ref, with M_i the mobility of class i
relative to a reference grain. A load L_i therefore fills
R = sum(L_i / M_i) of the capacity C, both as thickness (m) of the reference
grain. With R < C the flow can take up sediment, with R > C it drops some.

Erosion. The bed surface is a mixing layer of constant thickness La (Hirano
1971, eq. 11, for one cell). With E the capacity filled:
    uptake        dL_i/dE = F_i M_i
    mixing layer  La dF_i/dE = -F_i M_i + f_i sum(F_j M_j)
f_i are the fractions of the sediment below, which keeps the layer at its
thickness. It is solved in steps of E of at most STEP La / max(M). The
mixing layer is then laid back in the top layer of the column: it is
reworked sediment of this step. A cell where nothing is eroded is not mixed;
that includes a load equal to the capacity apart from rounding (BALANCE).

Only loose sediment is mixed; the basement is solid rock and never enters the
mixing layer. Cover thinner than La is mixed whole. With S_i the thickness of
class i in it and nothing from below, it is solved exactly along a path s:
    left in the cover  S_i(s) = S_i(0) exp(-M_i s)
    capacity filled    E(s) = sum(S_i(0) (1 - exp(-M_i s)) / M_i) + S_0 s
The sum is over the grains that can move; S_0 is the thickness of those that
cannot (mobility 0). They cover their share of the bed, so cover that holds
any of them is never used up, and it protects the rock. When other cover is
gone, the flow wears the rock away as it lies. Cover of any thickness
protects it fully until it is gone; partly exposed rock is not described.

Deposition. The load falls along the path s as L_i(s) = L_i(0) exp(-s / M_i)
until sum(L_i / M_i) = C. The deposit takes class i in proportion to
L_i / M_i, the composition of a bed in balance with the load (Parker 1991,
eq. 9a; Fedele and Paola 2007, eq. 3).

Grains with mobility 0 do not move: none is taken up, the part of the bed
they cover fills its share of the capacity, and any of them in the load
settles at once. The rest of the load then decides whether the flow erodes.

A removal that takes all of a layer but for a rounding error takes all of it
(DUST, strata.py), so that no layer of rounding errors is left.

Mobility is given by the caller, for each cell and call; nothing here
computes it. The functions named ..._column work on one column (see
strata.py for lay, n and rock) and need a mobility for every sediment
(copy_mobility) and a work array (work_space). Whole maps: erode, settle and
exchange. All compute in double precision.

References
Hirano (1971) Proc. Japan Soc. Civil Eng. 195, 55-65.
Parker (1991) J. Hydraul. Eng. 117(2), 131-149.
Fedele and Paola (2007) J. Geophys. Res. 112, F02038.
"""

from __future__ import annotations

import math

import numpy as np

from .._jit import njit
from ..errors import InputError
from ..numerics import REAL, SINGLE
from .strata import DUST, layer_thickness, take_column

STEP = 0.1  # Largest step of E, in La / max(M)
# A load that fills the capacity to within this part of it is in balance: a
# rounding error must not mix the bed
BALANCE = 1e-5 if SINGLE else 1e-10
DUST_STEP = 4.0 * float(np.finfo(np.float64).eps)
MAX_ITERATIONS = 200  # of the path length (a few are enough)


def work_space(nsed):
    """Work array of the ..._column functions; one will do for all cells"""
    return np.zeros((4, nsed))


def copy_mobility(mobility, nsed, ncopy=1):
    """Mobility of each of the nsed sediments, double precision, from one
    value per sediment or, with ncopy copies of each class, one per class.
    Values beyond the sediments are left out (a run file may give more
    diameters than there are sediments)."""
    m = np.asarray(mobility, np.float64)
    if m.shape[-1] >= nsed:
        return m[..., :nsed].copy()
    nclass = nsed // ncopy
    if m.shape[-1] >= nclass:
        return np.repeat(m[..., :nclass], ncopy, axis=-1)
    raise InputError(f'{m.shape[-1]} mobilities (one per diameter) for '
                     f'{nclass} sediments')


# ---------------------------------------------------------------------------
# One column

@njit
def capacity_filled(load, mob):
    """R = sum(L_i / M_i) (m); infinite with a grain that cannot move"""
    r = 0.0
    for i in range(load.shape[0]):
        x = np.float64(load[i])
        if x > 0:
            if not mob[i] > 0:
                return math.inf
            r += x / mob[i]
    return r


@njit
def erode_column(lay, n, rock, load, mob, room, depth, most, step, work):
    """Selective erosion: the flow takes up sediment until it has filled room
    (m of the reference grain, C - R; finite) of its capacity, or most (m)
    is eroded. depth: the mixing layer (m, above 0); step: STEP. Bare rock is
    taken as it lies. load gets the uptake added. Returns the thickness
    eroded."""
    nsed = lay.shape[1]
    fastest = 0.0
    for i in range(nsed):
        if mob[i] > fastest:
            fastest = mob[i]
    if not (room > 0 and most > 0 and depth > 0 and fastest > 0 and n > 0):
        return 0.0
    surf = work[0]  # Thickness of each sediment in the mixing layer
    below = work[1]  # Fractions of the sediment under it
    gain = work[2]
    step_gain = work[3]
    for i in range(nsed):
        surf[i] = 0.0
        gain[i] = 0.0

    # The column is changed only at the end; until then layer j is the one
    # under the mixing layer, thick its thickness and rest what is left of it
    j = n
    thick = 0.0
    rest = 0.0
    steps = np.ceil(room * fastest / (step * depth))
    de = room / steps
    eroded = 0.0
    need = np.float64(depth)
    k = 0.0
    while True:
        # Fill the mixing layer from below
        while need > 0:
            while rest <= 0 and j >= 0:
                j -= 1
                if j >= 0:
                    thick = layer_thickness(lay, j)
                    rest = thick
                    if thick > 0:
                        for i in range(nsed):
                            below[i] = np.float64(lay[j, i]) / thick
            if j < 0:
                break
            t = need if need < rest else rest
            for i in range(nsed):
                surf[i] += below[i] * t
            rest -= t
            need -= t
        if k >= steps or eroded >= most:
            break
        if need > 0:  # All the cover is in the mixing layer
            eroded += _erode_cover(
                surf, rock, mob, gain, (steps - k) * de, most - eroded,
                DUST * room, DUST * most, below, step_gain)
            break
        k += 1.0
        total = 0.0
        for i in range(nsed):
            total += surf[i]
        out = 0.0
        part = de / total
        for i in range(nsed):
            step_gain[i] = surf[i] * mob[i] * part
            out += step_gain[i]
        if not out > 0:  # Only grains that cannot move are left
            break
        part = 1.0
        if eroded + out >= most:
            part = (most - eroded) / out
            out = most - eroded
            eroded = np.float64(most)
        else:
            eroded += out
        for i in range(nsed):
            x = step_gain[i] * part
            surf[i] -= x
            gain[i] += x
        need = out
    if not eroded > 0:
        return 0.0

    # Every step adds a rounding error of double precision
    few = DUST + k * DUST_STEP
    if j >= 0 and rest <= few * (thick + depth + eroded):
        for i in range(nsed):  # A rounding error is left of layer j
            surf[i] += np.float64(lay[j, i]) * (rest / thick)
        j -= 1
        rest = thick  # The layer under it is whole
    for m in range(j + 1, n):
        for i in range(nsed):
            lay[m, i] = REAL(0.0)
    if j >= 0 and rest < thick:
        f = rest / thick
        for i in range(nsed):
            lay[j, i] = REAL(np.float64(lay[j, i]) * f)
    for i in range(nsed):
        lay[n - 1, i] = REAL(np.float64(lay[n - 1, i]) + surf[i])
        load[i] = REAL(np.float64(load[i]) + gain[i])
    return eroded


@njit
def _path(amount, mob, drop, keep):
    """Path s along which sum(a_i exp(-s / M_i)) falls by drop to keep (both
    above 0), the sum over the a_i = amount above 0. Newton steps on the
    logarithm of the sum, kept inside a bracket"""
    n = amount.shape[0]
    total = 0.0
    slow = math.inf
    fast = 0.0
    for i in range(n):
        if amount[i] > 0:
            total += amount[i]
            slow = min(slow, mob[i])
            fast = max(fast, mob[i])
    if drop < 0.5 * total:  # The smaller of the two is the more exact
        goal = -math.log1p(-drop / total)
    else:
        goal = math.log(total / keep)
    lo = goal * slow
    hi = goal * fast
    s = lo
    for _ in range(MAX_ITERATIONS):
        gone = 0.0
        left = 0.0
        rate = 0.0
        for i in range(n):
            if amount[i] > 0:
                x = s / mob[i]
                if x < 0.5:
                    g = -amount[i] * math.expm1(-x)
                    e = amount[i] - g
                else:
                    e = amount[i] * math.exp(-x)
                    g = amount[i] - e
                gone += g
                left += e
                rate += e / mob[i]
        if left > 0:
            if gone < 0.5 * total:
                miss = goal + math.log1p(-gone / total)
            else:
                miss = goal - math.log(total / left)
            if miss > 0:
                lo = s
            else:
                hi = s
            new = s + miss * left / rate
        else:
            hi = s
            new = hi
        newton = new >= lo and new <= hi
        if not newton:
            new = 0.5 * (lo + hi)
        # A Newton step this small leaves an error of the order of its square
        done = abs(new - s) <= (1e-10 if newton else 1e-15) * new
        s = new
        if done:
            break
    return s


@njit
def _path_held(amount, mob, held, room):
    """Path s along which sum(a_i (1 - exp(-M_i s)) / M_i) + held s reaches
    room, the sum over the a_i = amount above 0; held and room above 0. The
    sum is concave: Newton steps from below never go past s"""
    total = held
    for i in range(amount.shape[0]):
        total += amount[i]
    s = room / total
    for _ in range(MAX_ITERATIONS):
        filled = held * s
        rate = held
        for i in range(amount.shape[0]):
            if amount[i] > 0:
                x = mob[i] * s
                filled -= amount[i] * math.expm1(-x) / mob[i]
                rate += amount[i] * math.exp(-x)
        new = s + (room - filled) / rate
        if not new > s:
            break
        done = new - s <= 1e-10 * new
        s = new
        if done:
            break
    return s


@njit
def _erode_cover(surf, rock, mob, gain, room, most, dust_room, dust_most,
                 work, amount):
    """Erosion of cover thinner than the mixing layer, then of the rock under
    it, until room (m of the reference grain) of the capacity is filled or
    most (m) is eroded. surf: thickness of each sediment in the cover,
    lowered; gain gets the uptake added. Cover that would be left by a
    rounding error (dust_room of room, dust_most of most) is taken too.
    Returns the thickness eroded."""
    nsed = surf.shape[0]
    full = 0.0  # Capacity the grains that can move fill
    moving = 0.0
    held = 0.0  # Thickness of those that cannot
    for i in range(nsed):
        if surf[i] > 0:
            if mob[i] > 0:
                full += surf[i] / mob[i]
                moving += surf[i]
            else:
                held += surf[i]
    by_room = held > 0 or full - room > dust_room + DUST * full
    by_most = moving - most > dust_most
    if by_room or by_most:
        # _path has exp(-s / M): give it 1 / M
        slow = np.empty(nsed)
        for i in range(nsed):
            amount[i] = 0.0
            work[i] = 0.0
            slow[i] = 1.0
            if surf[i] > 0 and mob[i] > 0:
                amount[i] = surf[i]
                work[i] = surf[i] / mob[i]
                slow[i] = 1.0 / mob[i]
        s = math.inf
        if held > 0:
            s = _path_held(amount, mob, held, room)
        elif by_room:
            s = _path(work, slow, room, full - room)
        if by_most:
            s = min(s, _path(amount, slow, most, moving - most))
        eroded = 0.0
        for i in range(nsed):
            if amount[i] > 0:
                x = 0.0 - surf[i] * math.expm1(-s * mob[i])
                surf[i] -= x
                gain[i] += x
                eroded += x
        return min(eroded, most) if by_most else eroded
    for i in range(nsed):
        gain[i] += surf[i]
        surf[i] = 0.0
    fill = 0.0  # Capacity filled by 1 m of rock
    for i in range(nsed):
        if rock[i] > 0:
            fill += rock[i] / mob[i] if mob[i] > 0 else math.inf
    x = max(min(most - moving, (room - full) / fill), 0.0)
    for i in range(nsed):
        gain[i] += rock[i] * x
    return moving + x


@njit
def cut_column(lay, n, rock, load, mob, room, most):
    """Bulk erosion by a flow: the bed is taken as it lies, up to most (m) or
    until it has filled room (m of the reference grain, C - R) of the
    capacity. load gets the uptake added. Returns the thickness eroded."""
    left = np.float64(most)
    free = np.float64(room)
    eroded = 0.0
    j = n
    while left > 0 and free > 0:
        j -= 1
        thick = layer_thickness(lay, j) if j >= 0 else math.inf
        if thick <= 0:
            continue
        fill = 0.0  # Capacity filled by 1 m of this layer
        for i in range(lay.shape[1]):
            x = np.float64(lay[j, i]) / thick if j >= 0 else rock[i]
            if x > 0:
                fill += x / mob[i] if mob[i] > 0 else math.inf
        part = min(thick, left, free / fill)
        if thick - part <= DUST * (part + eroded):
            part = thick  # All but a rounding error
        eroded += take_column(lay, n, rock, part, load, True)
        if part < thick:
            break
        left -= part
        free -= part * fill
    return eroded


@njit
def settle_column(lay, n, load, mob, capacity, most, work):
    """Selective deposition: the flow drops sediment into the top layer until
    the load fits the capacity (m of the reference grain), or most (m) is
    laid down. load is lowered. Returns the thickness laid down."""
    nsed = lay.shape[1]
    if not most > 0 or n < 1:
        return 0.0
    # Grains that cannot move settle first
    stuck = 0.0
    moving = 0.0
    filled = 0.0
    amount = work[0]
    share = work[1]  # Capacity each sediment fills
    drop = work[2]
    for i in range(nsed):
        x = np.float64(load[i])
        amount[i] = 0.0
        share[i] = 0.0
        drop[i] = 0.0
        if not x > 0:
            continue
        if mob[i] > 0:
            amount[i] = x
            share[i] = x / mob[i]
            moving += x
            filled += share[i]
        else:
            drop[i] = x
            stuck += x
    laid = stuck
    if stuck > most * (1 + DUST):
        for i in range(nsed):
            drop[i] *= most / stuck
        laid = np.float64(most)
    elif filled > capacity and most > stuck:
        room = most - stuck
        if capacity > DUST * filled:
            s = _path(share, mob, filled - capacity, np.float64(capacity))
        else:
            s = math.inf
        if moving - room > DUST * most:
            down = 0.0
            for i in range(nsed):
                if amount[i] > 0:
                    down -= amount[i] * math.expm1(-s / mob[i])
            if down > room:
                s = _path(amount, mob, room, moving - room)
        for i in range(nsed):
            if amount[i] > 0:
                x = s / mob[i]
                if x < 0.5:
                    drop[i] = -amount[i] * math.expm1(-x)
                else:
                    drop[i] = amount[i] - amount[i] * math.exp(-x)
                laid += drop[i]
    if not laid > 0:
        return 0.0
    for i in range(nsed):
        if drop[i] > 0:
            load[i] = REAL(np.float64(load[i]) - drop[i])
            lay[n - 1, i] = REAL(np.float64(lay[n - 1, i]) + drop[i])
    return laid


@njit
def exchange_column(lay, n, rock, load, mob, capacity, depth, most_up,
                    most_down, step, work):
    """One cell of a flow of the given capacity (m of the reference grain):
    it takes up sediment (at most most_up m), or drops some (at most
    most_down m), or neither; grains that cannot move settle before it
    erodes. Returns the change of the surface (m)."""
    filled = capacity_filled(load, mob)
    change = 0.0
    if filled > capacity:
        change = settle_column(lay, n, load, mob, capacity, most_down, work)
        if filled < math.inf:
            return change
        filled = capacity_filled(load, mob)
    if capacity - filled > BALANCE * capacity:
        change -= erode_column(lay, n, rock, load, mob, capacity - filled,
                               depth, most_up, step, work)
    return change


# ---------------------------------------------------------------------------
# All columns

@njit
def _exchange_map(store, n, basement, load, mobility, capacity, depth,
                  most_up, most_down, step, up, down, change):
    nx, ny = change.shape
    nsed = store.shape[2]
    copies = nsed // mobility.shape[2]
    mob = np.zeros(nsed)
    work = np.zeros((4, nsed))
    for iy in range(ny):
        for ix in range(nx):
            c = iy * nx + ix
            for i in range(nsed):
                mob[i] = mobility[ix, iy, i // copies]
            if up and down:
                change[ix, iy] = exchange_column(
                    store[c], n, basement[c], load[ix, iy], mob,
                    capacity[ix, iy], depth[ix, iy], most_up[ix, iy],
                    most_down[ix, iy], step, work)
                continue
            filled = capacity_filled(load[ix, iy], mob)
            if up and capacity[ix, iy] - filled > BALANCE * capacity[ix, iy]:
                change[ix, iy] = 0.0 - erode_column(
                    store[c], n, basement[c], load[ix, iy], mob,
                    capacity[ix, iy] - filled, depth[ix, iy],
                    most_up[ix, iy], step, work)
            elif down and filled > capacity[ix, iy]:
                change[ix, iy] = settle_column(
                    store[c], n, load[ix, iy], mob, capacity[ix, iy],
                    most_down[ix, iy], work)


def _run(strata, load, mobility, capacity, depth, most_up, most_down, step,
         up, down):
    strata._needs_layer()
    m = np.asarray(mobility, np.float64)
    if m.shape[-1] not in (strata.nclass, strata.nsed):
        raise ValueError(f'{m.shape[-1]} mobilities for {strata.nclass} '
                         'classes')
    mob = np.empty((strata.nx, strata.ny, m.shape[-1]))
    mob[...] = m
    if not (mob >= 0).all() or not np.isfinite(mob).all():
        raise ValueError('mobilities must be finite and 0 or more')
    depth = strata.full(depth)
    if up and not (depth > 0).all():
        raise ValueError('the mixing depth must be above 0')
    capacity = strata.full(capacity)
    if np.isnan(capacity).any() or (up and (capacity == math.inf).any()):
        raise ValueError('the capacity must be finite')
    if not 0 < step <= 1:
        raise ValueError('the step must be above 0 and at most 1')
    change = np.zeros((strata.nx, strata.ny))
    _exchange_map(strata.store, strata.count, strata.basement,
                  strata.load_map(load), mob, capacity, depth,
                  strata.full(math.inf if most_up is None else most_up),
                  strata.full(math.inf if most_down is None else most_down),
                  float(step), up, down, change)
    return change


def erode(strata, load, mobility, capacity, mixing_depth, most=None,
          step=STEP):
    """Selective erosion in every cell where the load fills less than the
    capacity. load, (nx, ny, sediments) or (columns, sediments), and the
    strata are changed. mobility: one value per class, or maps (nx, ny,
    classes); capacity (m of the reference grain), mixing_depth (m) and most
    (greatest thickness eroded, m; None: no limit): a number or a map.
    Returns the thickness eroded, (nx, ny)."""
    return 0.0 - _run(strata, load, mobility, capacity, mixing_depth, most,
                      None, step, True, False)


def settle(strata, load, mobility, capacity, most=None):
    """Selective deposition in every cell where the load fills more than the
    capacity; arguments as for erode. Returns the thickness laid down."""
    return _run(strata, load, mobility, capacity, 1.0, None, most, STEP,
                False, True)


def exchange(strata, load, mobility, capacity, mixing_depth, most_eroded=None,
             most_laid=None, step=STEP):
    """Erosion or deposition in every cell, as the load asks for; arguments
    as for erode. Returns the change of the surface (m; above 0:
    deposition), (nx, ny)."""
    return _run(strata, load, mobility, capacity, mixing_depth, most_eroded,
                most_laid, step, True, True)
