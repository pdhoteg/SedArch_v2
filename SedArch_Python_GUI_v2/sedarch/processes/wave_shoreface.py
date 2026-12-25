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
"""Movement of sediment by waves ([[wave]] sed_factor).

Waves stir sediment up from the bed and carry it towards the shore, because
the water moves faster under the crest than under the trough; gravity pulls
it back down the slope (Bowen 1980; Bailard 1981). In the form of Ortiz and
Ashton (2016) the near-bed speed is u0 cos(wt), a steady part u1 in the
direction s of the waves (Longuet-Higgins 1953) and a second harmonic u2:

    u1 = (1 - Q) 3 u0^2 / (4 c)
    u2 = min(3 u0^2 / (4 c sinh(k d)^2), u0 / 4)                        (7)

with c the celerity, k the wave number, d the depth and Q the share of
breaking waves (processes/wave_fronts.py). The factor (1 - Q), which stops
the drift under broken waves, and the cap u0 / 4, as the theory fails in
very shallow water, are ASSUMED. The volume of size i, pores included, that
crosses a unit width in a unit of time is

    q_i = K_i (S_i s - grad z),  S_i = (w_i / u0^2) (5 u1 + 3 u2)       (8)
    K_i = [16 e C / (15 pi)] u0^5 / [w_i^2 R g (1 - p)]                 (9)

z is the bed, w_i the settling speed (Soulsby 1997, eq. 102), R the
submerged specific density, e the transport efficiency ([wave_fronts]
transport_efficiency) and C = 0.01 the drag coefficient, both 0.01 in Ortiz
and Ashton, and p = 0.4 the porosity of a well-sorted sand (Beard and Weyl
1973: 0.28 to 0.42 from very poorly to extremely well sorted). S_i is the
slope of the bed at which the two parts balance. The slope term holds only
while u0 |grad z| / w is well below 1, which fails for mud; w_i is therefore
never below that of a grain of FINEST = 0.0625 mm, the boundary of sand and
silt (Wentworth 1922). K_i is 0 where the waves are too weak
to move the grains (threshold of Soulsby and Whitehouse 1997). The rates of
all wave groups and their sources are added, each times the share of the time
the group acts (factor) and times sed_factor.

The Shields number is that of the skin friction: f_w of Swart (1974) with
the roughness 2.5 d of a flat bed of grains of the size d (Soulsby 1997,
section 3.3; ripples are not known). Near the threshold a part
of a cell only is deep enough to rest: K_i counts the share of the cell
where the Shields number, linear from the middle of the cell to its sides, is
above the threshold (ASSUMED: without it the whole cell would start and stop
at once when its bed changes a little, and the step would not settle).

How a step is solved. As for slope dispersion (processes/slope_diffusion.py)
the flux takes the surface at the end of the step, and the share F_i of each
size comes from the mass balance of the mixing layer, so that every size
keeps its mass and none can become negative. Between two cells the volume of
size i that moves, as a thickness, is F_i f_i,

    f_i = dt/dx^2 [K_i (h*_c - h*_n) + dx K_i S_i s]                   (10)

K_i and K_i S_i s are the means of the two cells and F_i is that of the cell
the size comes from. The second part can carry sediment up the slope, one
size up while another goes down, so the cells have no single order: the mass
balances of all cells are gone through in two opposite orders until nothing
changes. The surface that follows from them, h_new(h*), must be h* itself.
Newton's method finds it, with h* and the shares F_i as the unknowns; its
linear equations are solved by BiCGStab (van der Vorst 1992) with an
incomplete block factorisation. Most of the differences come from a few cells
where the flux turns round or the sediment runs out, so:
- a Newton step changes only the cells that are off and those within MARGIN
  cells of them (as Sheth and Younis 2017 do for flow in porous rock);
- after it, and where only a few cells are left, the cells are set one by one
  with their neighbours as they are. This is the nonlinear elimination of
  Lanzkron et al. (1996) and Cai and Li (2011);
- a step that does not bring h_new and h* closer is shortened. The measure is
  the root of the sum of the squared differences.
It starts from the bed, from the h* of the last step or from that h* moved on
as the bed moved in the last step, whichever is best.

The step is settled when h_new and h* differ by less than SETTLED in every
cell and no cell under water ends more than SEA_SETTLED above the sea, or, if
it was higher before, higher than it was. On the way the mass balances are
solved roughly; at the end they are solved to EXACT and the surface that gives
is judged again, and it is the one the step ends with. The mass balance itself
is exact at any difference: what is left only means that the flux belongs to a
slightly different slope.

Two rules at the shore (ASSUMED):
- the sea level limit: waves do not build the bed above the sea. In a cell
  under water that is full, h* stands for a pressure: what h* is above the
  sea holds back all that comes in, size by size as a higher bed would, and
  nothing else. It is solved with the rest, so that the cell ends at sea
  level within SEA_SETTLED. Eq. 8 has nothing that stops the onshore drift
  at the water line, and over land the waves give no rates; a full cell
  therefore takes in nothing more, as a berm at sea level would;
- the shore face: between a cell under water and one on land sediment moves
  only towards the sea, and only where the slope is steeper than S_i. Only
  the part of S_i s towards the land counts here: where the waves run along
  the shore or off it the slope alone moves sediment down to the sea.
A cell is under water where the sea over it is at least FILM = 1e-6 m deep,
as for the waves (processes/wave_fronts.py); shallower water has no waves.
Rock without a cover is worn as it lies, with the K_i of the loose grains
of its own composition (ASSUMED: rock that is not cemented is taken to be
as loose as sediment). This is the rule of [sediments] loose_basement =
true; the rock law of "average" waves (wave_power.py) is not used here, so
these waves wear rock as before the wear rate whatever loose_basement says.

Grid edges ([wave_fronts] west_edge, east_edge, south_edge, north_edge),
where the bed lies under the sea; one of RULES:
- "closed": nothing crosses;
- "pinned": the transport across the edge equals that across the inner face
  of the edge cell (no gradient of the transport normal to the edge), so the
  edge cell neither gains nor loses by the flux along that normal. What
  leaves it inward is supplied over the edge with its own composition; what
  comes to it from inside leaves over the edge with the composition of the
  cell it came from. This is the pinned beach at the ends of shoreline models
  (Hanson and Kraus 1989; Frey et al. 2012; NOT CHECKED against their text).
  The drift along a coast passes such an edge. On an edge offshore, where the
  waves still reach the bed, it lets out too much, as the bed at the edge
  does not sink with that inside; the log warns where the key asks for it and
  K there is above SHALLOW of the largest K of the map;
- "offshore": outside the edge the sea floor goes on in a strip of cells that
  takes part in the movement and keeps its bed (processes/wave_strip.py);
- "side": the same for an edge that the coast crosses: a strip
  that goes on level from the edge cells, land included, and grows when the
  changes inside the grid come near its outer end, which is pinned;
- "ghost": outside lies a cell that is the same as the edge cell (no
  gradient of the bed normal to the edge, the outflow condition of finite
  volume methods, LeVeque 2002, section 7.2.1). Only the drift K_i S_i s
  crosses, out with the composition of the edge cell or in with that same
  composition, and the edge cell changes like any other. Where the drift
  comes in, a cell that rises takes in more, so it fills;
- "open" (the default): offshore, but side where the coast crosses the
  edge, one end of it on land and the other under water, whichever way the
  waves go (wave_fronts.entry_edges; ASSUMED). Against longer and wider
  grids the mean change of the bed is within 10 % where the sea floor goes on
  outside as the strip has it (validation/wave_shoreface_benchmarks.py, tests
  26 to 29). A pinned edge beside a rough bed can draw in sediment without
  limit by the slope next to it.
The volumes across each edge are counted, so the mass balance closes with
them.

The waves are computed again when the bed has changed by more than
[wave_fronts] max_change anywhere since they were last computed. A step in
which the bed changes by more than that just after the waves were computed is
done again with max_change / change of its length, but at most half of it
(ASSUMED: halving alone would come to the same length after more tries), and
one that does not settle with half the length, however short it gets;
after a good step the length grows by at most 1.5 times, and not at all for
some steps after one that was repeated or if it was hard to solve. Each step
done again, and each time the mass balances stop unsettled at SWEEPS sweeps,
is written to the run log with the step and time, with the totals at the
end. Only how often the waves are computed has a lower limit:
MIN_STEP of the time asked for (ASSUMED). Until that much time has passed they
are kept even if the bed changes by more than max_change, and the log warns
of it.

References
Bailard (1981) J. Geophys. Res. 86(C11), 10938-10954.
Bowen (1980) in The Coastline of Canada, Geol. Surv. Can. Pap. 80-10, 1-11.
Cai and Li (2011) SIAM J. Sci. Comput. 33(2), 746-762.
Frey, Connell, Hanson, Larson, Thomas, Munger and Zundel (2012) GenCade
  version 1 model theory and user's guide, ERDC/CHL TR-12-25.
Hanson and Kraus (1989) GENESIS: generalized model for simulating shoreline
  change, Report 1, Technical Reference, Tech. Rep. CERC-89-19.
Lanzkron, Rose and Wilkes (1996) SIAM J. Sci. Comput. 17(2), 538-559.
Longuet-Higgins (1953) Phil. Trans. R. Soc. A 245, 535-581.
Ortiz and Ashton (2016) J. Geophys. Res. Earth Surf. 121, 442-464.
Sheth and Younis (2017) SPE J. 22(5), 1542-1569.
Swart (1974) Offshore sediment transport and equilibrium beach profiles,
  Delft Hydraulics Lab. Publ. 131.
Soulsby (1997) Dynamics of marine sands, Thomas Telford.
Soulsby and Whitehouse (1997) Proc. Pacific Coasts and Ports, 149-154.
van der Vorst (1992) SIAM J. Sci. Stat. Comput. 13, 631-644.
"""

from __future__ import annotations

import math

import numpy as np

from .._jit import njit
from .slope_diffusion import (ROUNDING, _balance, _end_mixing, _mixing_layer,
                              _start_mixing, _thickness_for)
from .wave_drift import (G, NU, RHO, RHO_S, SECONDS_PER_KA, critical_shields)
from .wave_fronts import FILM, _swart
from .wave_strip import FIRST, LEVEL, LONGEST, SIDE, STILL, Outside

DRAG = 0.01  # C of eq. 9 (Ortiz and Ashton 2016)
EFFICIENCY = 0.01  # e of eq. 9 (Ortiz and Ashton 2016)
POROSITY = 0.4  # well-sorted sand (Beard and Weyl 1973)
# Finer grains settle as fast as this one in eqs. 8 and 9 (mm): sand and mud
# part here
FINEST = 0.0625  # sand and silt (Wentworth 1922)
MAX_CHANGE = 1.0  # m of bed between two computations of the waves
GROWTH = 1.5  # Most that a step grows after a good one
# Shortest time between two computations of the waves, as a part of the time
# asked for
MIN_STEP = 1e-4  # ASSUMED
# Largest difference (m) between h* and the surface that follows from it
SETTLED = 0.02  # ASSUMED
# The same for how far a cell under water can end above the sea
SEA_SETTLED = 0.02  # ASSUMED
SHORTEST = 0.01  # Part of a Newton step that is not shortened further
NEWTON_STEPS = 25  # Before a step is done again with half the length
HELD = 1e-3  # Storage of a cell at the sea level limit in the Newton system
MARGIN = 6  # Cells around those that are off that a Newton step also changes
EASY = 4  # Newton steps of a step after which the next one can be longer
HOLD = 4  # Steps without growth after one that was done again
TRIES = 8  # Newton steps before a step can be given up
FEW = 60  # Cells that are still off, and passes over them, one by one
LOCAL_PASSES = 10
SWEEPS = 4000  # Through the mass balances of all cells, at most
SHALLOW = 0.01  # ASSUMED: a pinned edge is shallow where K is above this
# share of the largest K of the map (that of the surf zone)
RULES = ('closed', 'pinned', 'ghost', 'offshore', 'side', 'open')
# How far the mass balances are solved: while h* is looked for (part of the
# smallest tolerance), and for the surface a step ends with (m)
ROUGH = 0.2
EXACT = 1e-11
_FX = np.array([1, -1, 0, 0], np.int64)
_FY = np.array([0, 0, 1, -1], np.int64)


# ---------------------------------------------------------------------------
# Rates

def settling_speed(diameter):
    """Settling speed (m/s) of grains of the diameter (m), Soulsby (1997)"""
    s = RHO_S / RHO
    dstar = diameter * ((s - 1.0) * G / NU ** 2) ** (1.0 / 3.0)
    return NU / diameter * (math.sqrt(10.36 ** 2 + 1.049 * dstar ** 3) -
                            10.36)


@njit
def _moving_share(ix, iy, over, depth):
    """Share of a cell in which the waves are above the threshold of motion.
    over: Shields number less its threshold, taken as linear between the
    middle of the cell and its four sides. Without this the whole cell would
    start and stop at once when its bed changes a little"""
    nx, ny = over.shape
    here = over[ix, iy]
    total = 0.0
    for d in range(4):
        jx, jy = ix + _FX[d], iy + _FY[d]
        side = here
        if 0 <= jx < nx and 0 <= jy < ny and depth[jx, jy] >= FILM:
            side = 0.5 * (here + over[jx, jy])
        if here >= 0 and side >= 0:
            total += 1.0
        elif here >= 0:
            total += here / (here - side)
        elif side > 0:
            total += side / (side - here)
    return 0.25 * total


@njit
def _add_rates(ubot, celerity, wavenumber, depth, broken, sx, sy, omega,
               scale, speed, diameter, threshold, k, vx, vy):
    """Add eqs. 7 to 9 of one source: k (m2/ka) and vx, vy = K_i S_i s, one
    map per size. scale: all of eq. 9 (in m2/ka) but u0^5 / w^2"""
    nx, ny = ubot.shape
    spec = (RHO_S / RHO - 1.0) * G
    over = np.zeros((nx, ny))
    for i in range(speed.shape[0]):
        d = diameter[i]
        w = speed[i]
        for ix in range(nx):
            for iy in range(ny):
                u = ubot[ix, iy]
                over[ix, iy] = -threshold[i]
                if u > 0 and depth[ix, iy] >= FILM:
                    # Skin friction, roughness 2.5 d (Soulsby 1997)
                    over[ix, iy] += 0.5 * _swart(u / omega, 2.5 * d) * \
                        u * u / (spec * d)
        for ix in range(nx):
            for iy in range(ny):
                u = ubot[ix, iy]
                if not u > 0 or not depth[ix, iy] >= FILM:
                    continue
                part = _moving_share(ix, iy, over, depth)
                if not part > 0:
                    continue
                c = celerity[ix, iy]
                sh = math.sinh(min(wavenumber[ix, iy] * depth[ix, iy],
                                   300.0))
                u1 = (1.0 - broken[ix, iy]) * 0.75 * u * u / c
                u2 = min(0.75 * u * u / (c * sh * sh), 0.25 * u)
                square = u * u
                ki = part * scale * (u * (square * square)) / (w * w)
                s = w / (u * u) * (5.0 * u1 + 3.0 * u2)
                k[i, ix, iy] += ki
                vx[i, ix, iy] += ki * s * sx[ix, iy]
                vy[i, ix, iy] += ki * s * sy[ix, iy]


def transport_rates(sources, diameters_mm, efficiency=EFFICIENCY):
    """(K, Vx, Vy) of eqs. 8 and 9 summed over the sources (wave_fronts.
    wave_sources), each an array (grain classes, nx, ny): K_i (m2/ka) and
    K_i S_i s (m2/ka). Without any source that moves sediment: None"""
    sources = [s for s in sources if s.factor * s.sed_factor > 0]
    if not sources:
        return None
    d = np.asarray(diameters_mm, np.float64) * 1e-3
    speed = np.array([settling_speed(max(x, FINEST * 1e-3)) for x in d])
    threshold = np.array([critical_shields(x) for x in d])
    shape = (len(d),) + sources[0].waves['height'].shape
    k, vx, vy = np.zeros(shape), np.zeros(shape), np.zeros(shape)
    for s in sources:
        scale = 16.0 * float(efficiency) * DRAG / (15.0 * math.pi) / \
            ((RHO_S / RHO - 1.0) * G * (1.0 - POROSITY)) * SECONDS_PER_KA * \
            s.factor * s.sed_factor
        w = s.waves
        _add_rates(w['ubot'], w['celerity'], w['wavenumber'], w['depth'],
                   w['broken'], w['sx'], w['sy'], 2.0 * math.pi / s.period,
                   scale, speed, d, threshold, k, vx, vy)
    return k, vx, vy


# ---------------------------------------------------------------------------
# One step. Faces: fx[i, ix, iy] is f_i of eq. 10 from (ix, iy) to
# (ix + 1, iy), fy to (ix, iy + 1); ax, bx (ay, by): its derivatives to the
# surface of the first cell and, with the sign changed, of the second

@njit
def _one_face(a, b, wa, wb, ka, kb, va, vb, sa, sb, lam, dx, sea):
    """(f_i, its two derivatives) from a cell with h* = a to one with h* = b;
    w: is the cell under water; v: K_i S_i s along the face; s: the same for
    the shore face rule. h* above the sea in a cell under water holds back
    what comes in and nothing else (the sea level limit)"""
    if wa and wb:
        k = 0.5 * (ka + kb) * lam
        if not k > 0:
            return 0.0, 0.0, 0.0
        f = k * (min(a, sea) - min(b, sea)) + 0.5 * (va + vb) * lam * dx
        if f > 0:
            back = k * max(b - sea, 0.0)
            if f - back < -1e-9 * f:
                return 0.0, 0.0, 0.0
            return max(f - back, 0.0), (k if a <= sea else 0.0), k
        back = k * max(a - sea, 0.0)
        if f + back > -1e-9 * f:
            return 0.0, 0.0, 0.0
        return min(f + back, 0.0), k, (k if b <= sea else 0.0)
    if wa:  # b is land: nothing but a steep slope moves sediment
        k = 0.5 * ka * lam
        f = k * (b - a) - 0.5 * max(sa, 0.0) * lam * dx
        return (-f, k, k) if f > 0 else (0.0, 0.0, 0.0)
    if wb:
        k = 0.5 * kb * lam
        f = k * (a - b) - 0.5 * max(-sb, 0.0) * lam * dx
        return (f, k, k) if f > 0 else (0.0, 0.0, 0.0)
    return 0.0, 0.0, 0.0


@njit
def _faces(h, wet, k, vx, vy, sx, sy, lam, dx, sea, fx, fy, ax, bx, ay, by):
    ncl, nx, ny = k.shape
    for i in range(ncl):
        for ix in range(nx):
            for iy in range(ny):
                if ix + 1 < nx:
                    jx = ix + 1
                    fx[i, ix, iy], ax[i, ix, iy], bx[i, ix, iy] = _one_face(
                        h[ix, iy], h[jx, iy], wet[ix, iy], wet[jx, iy],
                        k[i, ix, iy], k[i, jx, iy], vx[i, ix, iy],
                        vx[i, jx, iy], sx[i, ix, iy], sx[i, jx, iy], lam, dx,
                        sea)
                if iy + 1 < ny:
                    jy = iy + 1
                    fy[i, ix, iy], ay[i, ix, iy], by[i, ix, iy] = _one_face(
                        h[ix, iy], h[ix, jy], wet[ix, iy], wet[ix, jy],
                        k[i, ix, iy], k[i, ix, jy], vy[i, ix, iy],
                        vy[i, ix, jy], sy[i, ix, iy], sy[i, ix, jy], lam, dx,
                        sea)


@njit
def _edge_flux(a, k, v, lam, dx, sea, sign):
    """(flux out over a ghost edge, its derivative to h* = a) of one size
    from a cell on the edge, with a cell outside that is the same as it (no
    slope across the edge: only the K_i S_i s part, v, crosses). sign: 1 for
    an edge on the side of increasing x or y, -1 for the other"""
    f, p, q = _one_face(a, a, True, True, k, k, v, v, v, v, lam, dx, sea)
    return sign * f, sign * (p - q)


@njit
def _edge_faces(at, ghost, k, vx, vy, lam, dx, sea, fe, ae):
    """fe[e, i, ix, iy]: flux of size i out over the ghost edge e (bits of
    ghost, as _gates) of the cell (ix, iy), negative if in; ae: its
    derivative to h* there"""
    ncl, nx, ny = k.shape
    fe[:] = 0.0
    ae[:] = 0.0
    for ix in range(nx):
        for iy in range(ny):
            b = ghost[ix, iy]
            if b == 0:
                continue
            for e in range(4):
                if not b >> e & 1:
                    continue
                sign = 1.0 if e % 2 else -1.0
                for i in range(ncl):
                    v = vx[i, ix, iy] if e < 2 else vy[i, ix, iy]
                    fe[e, i, ix, iy], ae[e, i, ix, iy] = _edge_flux(
                        at[ix, iy], k[i, ix, iy], v, lam, dx, sea, sign)


@njit
def _hold_back(h, start, wet, k, vx, vy, sx, sy, dx, sea):
    """Keep h* where it has an effect. Under water: not above the least value
    above the sea at which nothing comes in. On land, which only loses
    sediment: not above its height at the start, nor below its lowest
    neighbour under water"""
    ncl, nx, ny = k.shape
    old = h.copy()
    for ix in range(nx):
        for iy in range(ny):
            if not wet[ix, iy]:
                low = start[ix, iy]
                for d in range(4):
                    jx, jy = ix + _FX[d], iy + _FY[d]
                    if 0 <= jx < nx and 0 <= jy < ny and wet[jx, jy]:
                        low = min(low, old[jx, jy])
                h[ix, iy] = min(max(h[ix, iy], low), start[ix, iy])
                continue
            if not h[ix, iy] > sea:
                continue
            most = 0.0
            for d in range(4):
                jx, jy = ix + _FX[d], iy + _FY[d]
                if jx < 0 or jx >= nx or jy < 0 or jy >= ny:
                    continue
                # Speed towards the cell
                sign = float(-_FX[d] if d < 2 else -_FY[d])
                for i in range(ncl):
                    if wet[jx, jy]:
                        t = k[i, ix, iy] + k[i, jx, jy]
                        v = vx[i, ix, iy] + vx[i, jx, jy] if d < 2 else \
                            vy[i, ix, iy] + vy[i, jx, jy]
                        if t > 0:
                            most = max(most, min(old[jx, jy], sea) - sea +
                                       sign * v / t * dx)
                    elif k[i, ix, iy] > 0:
                        v = sx[i, ix, iy] if d < 2 else sy[i, ix, iy]
                        most = max(most, old[jx, jy] - sea -
                                   max(-sign * v, 0.0) / k[i, ix, iy] * dx)
            h[ix, iy] = min(h[ix, iy], sea + most)


@njit
def _balances(order, h, fx, fy, store, n, basement, depth, ncopy, mix, share,
              sent, hnew, stale, last, goal, each, gate, fe):
    """The mass balance (slope_diffusion.py, eq. 5) of the cells that are out
    of date (stale, a map) for given faces, first in the given order, then in
    the opposite one, and so on until no cell changes by more than goal (m);
    after the first time only the cells whose inflow has changed. sent: share
    of each size in what leaves a cell, rock included; share: the part of it
    from the sediment; hnew: the surface that follows; each: judge the copies
    of a size (its sources) one by one, not their sum; gate: _gates (pinned
    edges: what passes through a cell there comes and goes with the same
    shares, so that it cancels out of the balance of that cell); fe:
    _edge_faces (ghost edges). Returns (sweeps, largest change)."""
    ncl, nx, ny = fx.shape
    nsed = mix.shape[1]
    g = np.zeros(nsed)
    by = np.zeros(nsed)  # Passes through a pinned edge and this cell
    amount = np.zeros(nsed)
    room = np.zeros(nsed)
    inflow = np.zeros(nsed)
    new = np.zeros(nsed)
    ncell = order.shape[0]
    small = 0.05 * goal
    flat = stale.ravel()  # Not a copy
    change = 0.0
    for sweep in range(last):
        change = 0.0
        for q in range(ncell):
            o = order[q] if sweep % 2 == 0 else order[ncell - 1 - q]
            if not flat[o]:
                continue
            flat[o] = False
            ix, iy = o // ny, o % ny
            c = iy * nx + ix
            for s in range(nsed):
                g[s] = 0.0
                by[s] = 0.0
                inflow[s] = 0.0
            for d in range(4):
                jx, jy = ix + _FX[d], iy + _FY[d]
                if jx < 0 or jx >= nx or jy < 0 or jy >= ny:
                    continue
                e = jy * nx + jx
                through = gate[ix, iy] >> d & 1
                for i in range(ncl):
                    if d < 2:
                        f = fx[i, min(ix, jx), iy] * _FX[d]
                    else:
                        f = fy[i, ix, min(iy, jy)] * _FY[d]
                    if f > 0:
                        for t in range(i * ncopy, (i + 1) * ncopy):
                            if through:
                                by[t] += f
                            else:
                                g[t] += f
                    elif f < 0 and not through:
                        for t in range(i * ncopy, (i + 1) * ncopy):
                            inflow[t] -= f * sent[e, t]
            for e in range(4):  # Over ghost edges, as the cell itself
                for i in range(ncl):
                    f = fe[e, i, ix, iy]
                    for t in range(i * ncopy, (i + 1) * ncopy):
                        if f > 0:
                            g[t] += f
                        elif f < 0:
                            inflow[t] -= f * sent[c, t]
            came = 0.0
            for s in range(nsed):
                came += inflow[s]
                amount[s] = mix[c, s] + inflow[s]
            most = 0.0
            _, _, _, rock, _ = _balance(store[c], n, basement[c], depth,
                                        amount, g, room, new, math.inf)
            gone = whole = 0.0
            for s in range(nsed):
                total = new[s]
                if g[s] > 0:
                    total += rock * basement[c, s] / g[s]
                    gone += total * g[s]
                elif not by[s] > 0:
                    total = 0.0
                whole += total - sent[c, s]
                if each:
                    most = max(most, abs(total - sent[c, s]) *
                               (g[s] + by[s]))
                if s % ncopy == ncopy - 1:
                    most = max(most, abs(whole) * (g[s] + by[s]))
                    whole = 0.0
                sent[c, s] = total
                share[c, s] = new[s]
            hnew[ix, iy] = h[ix, iy] + came - gone
            change = max(change, most)
            if most > small:  # The cells it sends sediment to are out of date
                for d in range(4):
                    jx, jy = ix + _FX[d], iy + _FY[d]
                    if 0 <= jx < nx and 0 <= jy < ny and not stale[jx, jy]:
                        for i in range(ncl):
                            if d < 2:
                                f = fx[i, min(ix, jx), iy] * _FX[d]
                            else:
                                f = fy[i, ix, min(iy, jy)] * _FY[d]
                            if f > 0:
                                stale[jx, jy] = True
        if change <= goal:
            return sweep + 1, change
    return last, change


@njit
def _linear(h, fx, fy, sent, ncopy, gate, fe, r):
    """r: change of the surface by the faces with the shares sent, as if
    there were sediment enough everywhere"""
    ncl, nx, ny = fx.shape
    r[:] = 0.0
    for ix in range(nx):
        for iy in range(ny):
            for d in (0, 2):
                jx, jy = ix + _FX[d], iy + _FY[d]
                if jx >= nx or jy >= ny:
                    continue
                for i in range(ncl):
                    f = fx[i, ix, iy] if d == 0 else fy[i, ix, iy]
                    if f == 0:
                        continue
                    c = iy * nx + ix if f > 0 else jy * nx + jx
                    here = not gate[ix, iy] >> d & 1
                    there = not gate[jx, jy] >> (d + 1) & 1
                    for s in range(i * ncopy, (i + 1) * ncopy):
                        if here:
                            r[ix, iy] -= f * sent[c, s]
                        if there:
                            r[jx, jy] += f * sent[c, s]
            c = iy * nx + ix
            for e in range(4):
                for i in range(ncl):
                    f = fe[e, i, ix, iy]
                    if f != 0:
                        for s in range(i * ncopy, (i + 1) * ncopy):
                            r[ix, iy] -= f * sent[c, s]


@njit
def _one_cell(a, ix, iy, at, wet, k, vx, vy, sx, sy, lam, dx, sea, h, store,
              n, basement, depth, ncopy, mix, sent, g, amount, room, inflow,
              new, send, top, gate, ghost):
    """(h* minus the surface that follows from it, its derivative with the
    shares as they are) of the cell (ix, iy) for h* = a and the neighbours as
    they are; send: share of each size in what leaves it; top: how high a cell
    under water can end; gate: _gates of pinned edges, ghost: of ghost
    edges"""
    ncl, nx, ny = k.shape
    nsed = mix.shape[1]
    c = iy * nx + ix
    for s in range(nsed):
        g[s] = 0.0
        inflow[s] = 0.0
    slope = 0.0
    for d in range(4):
        jx, jy = ix + _FX[d], iy + _FY[d]
        if jx < 0 or jx >= nx or jy < 0 or jy >= ny:
            continue
        e = jy * nx + jx
        through = gate[ix, iy] >> d & 1
        for i in range(ncl):
            v, w = (vx, sx) if d < 2 else (vy, sy)
            if d == 0 or d == 2:
                f, b, _ = _one_face(
                    a, at[jx, jy], wet[ix, iy], wet[jx, jy], k[i, ix, iy],
                    k[i, jx, jy], v[i, ix, iy], v[i, jx, jy], w[i, ix, iy],
                    w[i, jx, jy], lam, dx, sea)
            else:
                f, _, b = _one_face(
                    at[jx, jy], a, wet[jx, jy], wet[ix, iy], k[i, jx, jy],
                    k[i, ix, iy], v[i, jx, jy], v[i, ix, iy], w[i, jx, jy],
                    w[i, ix, iy], lam, dx, sea)
                f = -f
            if through:  # As much leaves as comes: _balances
                continue
            if f > 0:
                for t in range(i * ncopy, (i + 1) * ncopy):
                    g[t] += f
                    slope += b * send[t]
            elif f < 0:
                for t in range(i * ncopy, (i + 1) * ncopy):
                    inflow[t] -= f * sent[e, t]
                    slope += b * sent[e, t]
    for e in range(4):  # Over ghost edges, as the cell itself
        if not ghost[ix, iy] >> e & 1:
            continue
        sign = 1.0 if e % 2 else -1.0
        for i in range(ncl):
            v = vx[i, ix, iy] if e < 2 else vy[i, ix, iy]
            f, b = _edge_flux(a, k[i, ix, iy], v, lam, dx, sea, sign)
            for t in range(i * ncopy, (i + 1) * ncopy):
                if f > 0:
                    g[t] += f
                elif f < 0:
                    inflow[t] -= f * send[t]
                slope += b * send[t]
    came = 0.0
    for s in range(nsed):
        came += inflow[s]
        amount[s] = mix[c, s] + inflow[s]
    _, _, _, rock, _ = _balance(store[c], n, basement[c], depth, amount, g,
                                room, new, math.inf)
    gone = 0.0
    for s in range(nsed):
        send[s] = new[s]
        if g[s] > 0:
            send[s] += rock * basement[c, s] / g[s]
            gone += send[s] * g[s]
        elif gate[ix, iy] == 0:
            send[s] = 0.0
    follows = h[ix, iy] + came - gone
    if wet[ix, iy]:
        if a <= sea:
            slope += 1.0
        if a >= sea:  # Held: _Bed._gap
            if follows <= sea or follows > max(h[ix, iy], top):
                a = sea
            else:
                a = max(sea, min(follows, h[ix, iy]))
    else:
        slope += 1.0
    return a - follows, slope


@njit
def _settle_cells(cells, at, wet, k, vx, vy, sx, sy, lam, dx, sea, h, store,
                  n, basement, depth, ncopy, mix, sent, goal, top, gate,
                  ghost):
    """Set h* and the shares of each of the cells, one after the other, so
    that its surface follows from its h*, with the neighbours as they are"""
    nx, ny = h.shape
    nsed = mix.shape[1]
    g, amount = np.zeros(nsed), np.zeros(nsed)
    room, inflow = np.zeros(nsed), np.zeros(nsed)
    new, send = np.zeros(nsed), np.zeros(nsed)
    for o in cells:
        ix, iy = o // ny, o % ny
        c = iy * nx + ix
        a = at[ix, iy]
        send[:] = sent[c]
        low, high = -np.inf, np.inf  # h* lies between
        rlow, rhigh = 0.0, 0.0
        for it in range(40):
            r, slope = _one_cell(
                a, ix, iy, at, wet, k, vx, vy, sx, sy, lam, dx, sea, h, store,
                n, basement, depth, ncopy, mix, sent, g, amount, room, inflow,
                new, send, top, gate, ghost)
            if abs(r) <= goal:
                break
            if r > 0:
                high, rhigh = a, r
            else:
                low, rlow = a, r
            if slope > 1e-4 * abs(r):
                b = a - r / slope
            elif r > 0 and wet[ix, iy] and a > sea:
                b = sea  # What holds nothing back is not needed
            else:
                b = a - r * 2.0 ** it
            if high - low < 1e-12 * max(abs(a), 1.0):
                break
            if not low < b < high:
                b = 0.5 * (low + high)
            elif high - low < np.inf and it % 3 == 2:
                b = 0.5 * (low + high)
            elif high - low < np.inf and it % 3 == 1:
                b = (low * rhigh - high * rlow) / (rhigh - rlow)
            a = b
        at[ix, iy] = a
        sent[c] = send


@njit
def _response(lay, n, rock, depth, amount, g, back, room, share, r, w):
    """How the shares that leave a cell react: with da the change of its
    amounts and dg that of its faces, dF_i = y_i - w_i sum(y),
    y_i = (da_i - F_i dg_i) / r_i. sum(w) = 1, as the shares keep adding up to
    1, or 0 where they do not. back: what _balance returned for the cell"""
    nsed = amount.shape[0]
    j, part, deposit, _, bare = back
    s = 0.0
    for i in range(nsed):
        s += amount[i] / (depth + g[i])
    if deposit > 0:
        for i in range(nsed):
            r[i] = depth + g[i] + deposit
            w[i] = share[i] / r[i]
    elif bare:  # Rock as it lies
        for i in range(nsed):
            r[i] = g[i]
            w[i] = rock[i] / g[i] if g[i] > 0 else 0.0
            if rock[i] > 0 and not g[i] > 0:
                for q in range(nsed):  # It is protected
                    r[q] = g[q]
                    w[q] = 0.0
                return
    elif j < 0 and 1.0 - s > 1e-15:  # A thin cover
        thin = _thickness_for(amount, g)
        for i in range(nsed):
            r[i] = g[i] + thin
            w[i] = share[i] / r[i] if r[i] > 0 else 0.0
    else:  # Sediment is taken up from layer j
        for i in range(nsed):
            r[i] = depth + g[i]
            w[i] = 0.0
        m = min(j, n - 1)
        while m >= 0:
            t = 0.0
            for i in range(nsed):
                w[i] = np.float64(lay[m, i]) / r[i]
                t += w[i]
            if t > 0:
                break
            m -= 1
        if m < 0:
            for i in range(nsed):
                w[i] = share[i] / r[i]
    t = 0.0
    for i in range(nsed):
        t += w[i]
    for i in range(nsed):
        w[i] = w[i] / t if t > 0 else 0.0


@njit
def _system(order, at, wet, sea, fx, fy, ax, bx, ay, by, store, n, basement,
            depth, ncopy, mix, sent, gate, fe, ae, blocks):
    """The Newton system of the cells of order: for each a block of its own
    (blocks[q, 4]) and one for each neighbour (0 to 3, as _FX, _FY). The
    unknowns of a cell are the change of h* and of the share F_i of every size
    that leaves it; the first row is the balance of the surface, the others
    say how the shares react (_response). A face across which only what
    passes through a pinned edge moves (gate) is left out; fe, ae: the
    ghost edges (_edge_faces)"""
    ncl, nx, ny = ax.shape
    nsed = mix.shape[1]
    g, amount = np.zeros(nsed), np.zeros(nsed)
    room, share = np.zeros(nsed), np.zeros(nsed)
    r, w = np.zeros(nsed), np.zeros(nsed)
    rc, wc, fc = np.zeros(ncl), np.zeros(ncl), np.zeros(ncl)
    face, da, db = np.zeros((4, ncl)), np.zeros((4, ncl)), np.zeros((4, ncl))
    blocks[:] = 0.0
    for q in range(order.shape[0]):
        ix, iy = order[q] // ny, order[q] % ny
        c = iy * nx + ix
        own = blocks[q, 4]
        held = wet[ix, iy] and at[ix, iy] > sea
        # A held cell gets a little storage, so that its row is never 0
        own[0, 0] = HELD if held else 1.0
        for s in range(nsed):
            g[s] = 0.0
            amount[s] = mix[c, s]
        for d in range(4):
            jx, jy = ix + _FX[d], iy + _FY[d]
            inside = 0 <= jx < nx and 0 <= jy < ny and \
                not gate[ix, iy] >> d & 1
            e = jy * nx + jx
            for i in range(ncl):
                face[d, i] = da[d, i] = db[d, i] = 0.0
                if not inside:
                    continue
                # Outflow and its derivatives to h* here (da) and there (-db)
                if d == 0:
                    face[d, i] = fx[i, ix, iy]
                    da[d, i], db[d, i] = ax[i, ix, iy], bx[i, ix, iy]
                elif d == 1:
                    face[d, i] = -fx[i, jx, iy]
                    da[d, i], db[d, i] = bx[i, jx, iy], ax[i, jx, iy]
                elif d == 2:
                    face[d, i] = fy[i, ix, iy]
                    da[d, i], db[d, i] = ay[i, ix, iy], by[i, ix, iy]
                else:
                    face[d, i] = -fy[i, ix, jy]
                    da[d, i], db[d, i] = by[i, ix, jy], ay[i, ix, jy]
                for s in range(i * ncopy, (i + 1) * ncopy):
                    if face[d, i] > 0:
                        g[s] += face[d, i]
                    else:
                        amount[s] -= face[d, i] * sent[e, s]
        for e in range(4):
            for i in range(ncl):
                f = fe[e, i, ix, iy]
                for s in range(i * ncopy, (i + 1) * ncopy):
                    if f > 0:
                        g[s] += f
                    elif f < 0:
                        amount[s] -= f * sent[c, s]
        back = _balance(store[c], n, basement[c], depth, amount, g, room,
                        share, math.inf)
        _response(store[c], n, basement[c], depth, amount, g, back, room,
                  share, r, w)
        total = 0.0
        for i in range(ncl):  # The copies of a class react as one
            rc[i] = r[i * ncopy]
            fc[i] = 0.0
            wc[i] = 0.0
            for s in range(i * ncopy, (i + 1) * ncopy):
                fc[i] += sent[c, s]
                wc[i] += w[s]
            total += wc[i]
            own[1 + i, 1 + i] = 1.0
        for d in range(4):
            jx, jy = ix + _FX[d], iy + _FY[d]
            if jx < 0 or jx >= nx or jy < 0 or jy >= ny or \
                    gate[ix, iy] >> d & 1:
                continue
            e = jy * nx + jx
            other = blocks[q, d]
            for i in range(ncl):
                f = face[d, i]
                part = 0.0
                if f > 0:
                    part = fc[i]
                    own[0, 1 + i] += f
                else:
                    for s in range(i * ncopy, (i + 1) * ncopy):
                        part += sent[e, s]
                    if f == 0:
                        part = max(part, fc[i])
                    other[0, 1 + i] += f
                own[0, 0] += part * da[d, i]
                other[0, 0] -= part * db[d, i]
                if not rc[i] > 0:
                    continue
                # y_i = change of (inflow - F_i outflow) / r_i; F_i of this
                # cell for what leaves, of the neighbour for what comes
                yown = -part * da[d, i] / rc[i]
                yother = part * db[d, i] / rc[i]
                yshare = -f / rc[i] if f < 0 else 0.0
                for m in range(ncl):
                    p = (1.0 if m == i else 0.0) - wc[m]
                    own[1 + m, 0] -= p * yown
                    other[1 + m, 0] -= p * yother
                    other[1 + m, 1 + i] -= p * yshare
        for e in range(4):  # Ghost edges: in and out as the cell itself
            for i in range(ncl):
                f, de = fe[e, i, ix, iy], ae[e, i, ix, iy]
                if f == 0 and de == 0:
                    continue
                own[0, 1 + i] += f
                own[0, 0] += fc[i] * de
                if not rc[i] > 0:
                    continue
                yown = -fc[i] * de / rc[i]
                yshare = -f / rc[i] if f < 0 else 0.0
                for m in range(ncl):
                    p = (1.0 if m == i else 0.0) - wc[m]
                    own[1 + m, 0] -= p * yown
                    own[1 + m, 1 + i] -= p * yshare
        if held and own[0, 0] < 2.0 * HELD:
            # Nothing comes in that a pressure could hold back: without this
            # the change of h* would be without limit and spoil the others
            own[0, 0] = 1.0


@njit
def _invert(a, work):
    """a becomes its inverse (Gauss and Jordan, largest pivot of the column)"""
    m = a.shape[0]
    work[:] = 0.0
    for i in range(m):
        work[i, i] = 1.0
    for i in range(m):
        p = i
        for q in range(i + 1, m):
            if abs(a[q, i]) > abs(a[p, i]):
                p = q
        if a[p, i] == 0.0:
            return False
        if p != i:
            for q in range(m):
                a[i, q], a[p, q] = a[p, q], a[i, q]
                work[i, q], work[p, q] = work[p, q], work[i, q]
        t = 1.0 / a[i, i]
        for q in range(m):
            a[i, q] *= t
            work[i, q] *= t
        for p in range(m):
            t = a[p, i]
            if p == i or t == 0.0:
                continue
            for q in range(m):
                a[p, q] -= t * a[i, q]
                work[p, q] -= t * work[i, q]
    a[:] = work
    return True


@njit
def _times(blocks, beside, x, y):
    """y = matrix times x. beside: places of the neighbours in order, -1 for
    none"""
    nc, m = x.shape
    for q in range(nc):
        for i in range(m):
            t = 0.0
            for p in range(m):
                t += blocks[q, 4, i, p] * x[q, p]
            y[q, i] = t
        for d in range(4):
            e = beside[q, d]
            if e < 0:
                continue
            for i in range(m):
                t = 0.0
                for p in range(m):
                    t += blocks[q, d, i, p] * x[e, p]
                y[q, i] += t


@njit
def _nearly(blocks, beside, inv, r, z, t):
    """z: solution with the incomplete factors of the matrix"""
    nc, m = r.shape
    for step in range(2):
        for o in range(nc):
            q = o if step == 0 else nc - 1 - o
            for i in range(m):
                t[i] = r[q, i] if step == 0 else 0.0
            for d in range(4):
                e = beside[q, d]
                if e < 0 or (e > q) != (step == 1):
                    continue
                for i in range(m):
                    for p in range(m):
                        t[i] -= blocks[q, d, i, p] * z[e, p]
            for i in range(m):
                v = 0.0
                for p in range(m):
                    v += inv[q, i, p] * t[p]
                z[q, i] = v if step == 0 else z[q, i] + v


@njit
def _dot(a, b):
    """Sum of a * b, added one after the other: the same bits with and
    without numba"""
    total = 0.0
    for i in range(a.shape[0]):
        for j in range(a.shape[1]):
            total += a[i, j] * b[i, j]
    return total


@njit
def _newton_step(order, shape, r, blocks, goal, x):
    """Solve the system of _system by stabilised bi-conjugate gradients (van
    der Vorst 1992) with an incomplete block factorisation (only the blocks of
    the cells change) for the differences r of the surface, until none is
    larger than goal (m). x[q]: the changes of cell order[q]. Returns the
    largest difference left"""
    nx, ny = shape
    nc, m = x.shape
    place = np.full(nx * ny, -1, np.int64)
    for q in range(nc):
        place[order[q]] = q
    beside = np.full((nc, 4), -1, np.int64)
    inv = blocks[:, 4].copy()
    work, t1 = np.zeros((m, m)), np.zeros((m, m))
    x[:] = 0.0
    res = np.zeros((nc, m))
    most = 0.0
    for q in range(nc):
        ix, iy = order[q] // ny, order[q] % ny
        res[q, 0] = r[ix, iy]
        most += r[ix, iy] * r[ix, iy]
        for d in range(4):
            jx, jy = ix + _FX[d], iy + _FY[d]
            if 0 <= jx < nx and 0 <= jy < ny:
                beside[q, d] = place[jx * ny + jy]
        for d in range(4):
            e = beside[q, d]
            if e < 0 or e > q:
                continue
            back = d + 1 if d % 2 == 0 else d - 1
            for i in range(m):
                for p in range(m):
                    v = 0.0
                    for s in range(m):
                        v += inv[e, i, s] * blocks[e, back, s, p]
                    t1[i, p] = v
            for i in range(m):
                for p in range(m):
                    v = 0.0
                    for s in range(m):
                        v += blocks[q, d, i, s] * t1[s, p]
                    inv[q, i, p] -= v
        if not _invert(inv[q], work):
            inv[q] = 0.0
            for i in range(m):
                inv[q, i, i] = 1.0
    most = math.sqrt(most)
    first = res.copy()
    p, v = np.zeros((nc, m)), np.zeros((nc, m))
    y, z, t = np.zeros((nc, m)), np.zeros((nc, m)), np.zeros((nc, m))
    part = np.zeros(m)
    rho = a = w = 1.0
    best, start = np.zeros((nc, m)), most
    least = most
    for it in range(200):
        if not most > goal:
            break
        new = _dot(first, res)
        if abs(new) < 1e-30 * most * most or w == 0.0:  # Start afresh
            first = res.copy()
            p[:] = 0.0
            v[:] = 0.0
            rho = a = w = 1.0
            new = _dot(first, res)
        beta = new / rho * (a / w)
        rho = new
        p = res + beta * (p - w * v)
        _nearly(blocks, beside, inv, p, y, part)
        _times(blocks, beside, y, v)
        below = _dot(first, v)
        if below == 0.0:
            break
        a = rho / below
        res = res - a * v
        _nearly(blocks, beside, inv, res, z, part)
        _times(blocks, beside, z, t)
        tt = _dot(t, t)
        w = _dot(t, res) / tt if tt > 0 else 0.0
        x += a * y + w * z
        res = res - w * t
        most = math.sqrt(_dot(res, res))
        if most < least:
            least = most
            best[:] = x
        elif not most < 1e6 * start:  # It runs away
            break
    x[:] = best
    return least


@njit
def _follow(order, shape, x, part, ncopy, sent):
    """First guess of the shares at the new h*"""
    nx, ny = shape
    for q in range(order.shape[0]):
        c = (order[q] % ny) * nx + order[q] // ny
        for i in range(x.shape[1] - 1):
            t = 0.0
            for s in range(i * ncopy, (i + 1) * ncopy):
                t += sent[c, s]
            if t > 0:
                f = min(max(t + part * x[q, 1 + i], 0.0), 1.0)
                for s in range(i * ncopy, (i + 1) * ncopy):
                    sent[c, s] = sent[c, s] / t * f  # t may be 1e-320


@njit
def _start_cells(order, shape, store, n, depth, mix, mixed):
    """Take the mixing layers of the cells from their layers"""
    nx, ny = shape
    for o in order:
        c = (o % ny) * nx + o // ny
        if not mixed[c]:
            _mixing_layer(store[c], n, depth, mix[c], True)
            mixed[c] = True


@njit
def _commit(order, h, fx, fy, store, n, basement, depth, ncopy, mix, share,
            sent, hnew, gate, fe, box, out):
    """Change the mixing layers and the layers by what the cells send each
    other (sent). out[e, s]: the thickness of each size that leaves the cells
    of box (first and last + 1 on x, then on y: the grid without its strips)
    over their edge e (west, east, south, north) is added to: over a pinned
    edge (_gates), a ghost edge (fe, _edge_faces) or to a strip. Returns the
    thickness moved between cells, summed"""
    ncl, nx, ny = fx.shape
    nsed = mix.shape[1]
    g = np.zeros(nsed)
    amount = np.zeros(nsed)
    room = np.zeros(nsed)
    inflow = np.zeros(nsed)
    new = np.zeros(nsed)
    moved = 0.0
    for o in order:
        ix, iy = o // ny, o % ny
        c = iy * nx + ix
        own = 1.0 if box[0] <= ix < box[1] and box[2] <= iy < box[3] else 0.0
        for s in range(nsed):
            g[s] = 0.0
            inflow[s] = 0.0
        for d in range(4):
            jx, jy = ix + _FX[d], iy + _FY[d]
            if jx < 0 or jx >= nx or jy < 0 or jy >= ny:
                continue
            e = jy * nx + jx
            through = gate[ix, iy] >> d & 1
            beyond = own > 0 and not (box[0] <= jx < box[1] and
                                      box[2] <= jy < box[3])
            for i in range(ncl):
                if d < 2:
                    f = fx[i, min(ix, jx), iy] * _FX[d]
                else:
                    f = fy[i, ix, min(iy, jy)] * _FY[d]
                if f > 0:
                    for t in range(i * ncopy, (i + 1) * ncopy):
                        if through:  # Not in the balance: _balances
                            moved += f * sent[c, t]
                            out[d, t] -= f * sent[c, t] * own
                        else:
                            g[t] += f
                        if beyond:  # d is towards the edge d ^ 1
                            out[d ^ 1, t] += f * sent[c, t]
                elif f < 0:
                    for t in range(i * ncopy, (i + 1) * ncopy):
                        if beyond:
                            out[d ^ 1, t] += f * sent[e, t]
                        if through:
                            out[d, t] -= f * sent[e, t] * own
                        else:
                            inflow[t] -= f * sent[e, t]
        for e in range(4):
            for i in range(ncl):
                f = fe[e, i, ix, iy]
                for t in range(i * ncopy, (i + 1) * ncopy):
                    if f > 0:
                        g[t] += f
                    elif f < 0:
                        inflow[t] -= f * sent[c, t]
                    out[e, t] += f * sent[c, t] * own
        came = 0.0
        gone = 0.0
        for s in range(nsed):
            came += inflow[s]
            gone += sent[c, s] * g[s]
            amount[s] = mix[c, s] + inflow[s]
        if not came > 0 and not gone > 0:
            hnew[ix, iy] = h[ix, iy]
            continue
        lay = store[c]
        j, part, deposit, _, bare = _balance(lay, n, basement[c], depth,
                                             amount, g, room, new,
                                             math.inf)
        moved += gone
        hnew[ix, iy] = h[ix, iy] + came - gone
        for s in range(nsed):
            if bare:  # Exactly nothing is left
                mix[c, s] = 0.0
                for m in range(n):
                    lay[m, s] = 0.0
                continue
            x = mix[c, s] + inflow[s] - share[c, s] * g[s]
            for m in range(j + 1, n):
                x += np.float64(lay[m, s])
                lay[m, s] = 0.0
            if part > 0:
                old = np.float64(lay[j, s])
                lay[j, s] = old - old * part
                x += old - np.float64(lay[j, s])
            if deposit > 0:
                old = np.float64(lay[n - 1, s])
                lay[n - 1, s] = old + new[s] * deposit
                x -= np.float64(lay[n - 1, s]) - old
            mix[c, s] = x if x > ROUNDING * amount[s] else 0.0
    return moved


def _size(r):
    """The one number by which the differences r are compared"""
    return math.sqrt(float((r * r).sum()))


def _around(on, cells=1):
    """The cells of the map on and those beside them, cells times"""
    for _ in range(cells):
        more = on.copy()
        more[1:] |= on[:-1]
        more[:-1] |= on[1:]
        more[:, 1:] |= on[:, :-1]
        more[:, :-1] |= on[:, 1:]
        on = more
    return on


def edge_rules(edges, sources):
    """The rule of each edge, west, east, south, north: 'closed', 'pinned',
    'ghost', 'offshore' or 'side'. edges: one of RULES each (True: 'open',
    False: 'closed'); 'open' is 'offshore' where the edge lies under water and
    the coast does not cross it (wave_fronts.entry_edges, in
    source.waves['offshore']), else 'side'"""
    out = []
    for e, rule in enumerate(edges):
        rule = 'open' if rule is True else 'closed' if rule is False else \
            str(rule)
        if rule not in RULES:
            raise ValueError(f'unknown rule of a grid edge: {rule!r}')
        if rule == 'open':
            rule = 'offshore' if any(s.waves['offshore'][e]
                                     for s in sources) else 'side'
        out.append(rule)
    return tuple(out)


def _gates(wet, edges):
    """For each cell the faces (bits 1 << d, d as _FX and _FY) across which,
    for this cell, only what passes through an open edge moves: that to the
    inside from a cell under water on an open edge (west, east, south,
    north)"""
    gate = np.zeros(wet.shape, np.int64)
    for d, (row, edge) in enumerate(zip(((0, None), (-1, None), (None, 0),
                                         (None, -1)), edges)):
        if edge:
            at = (row[0], slice(None)) if d < 2 else (slice(None), row[1])
            gate[at] |= 1 << d
    return np.where(wet, gate, 0)


def _shallow(k, gate, found):
    """Add to found the share of the largest K of the map that K reaches on
    each pinned edge (bits of gate), where it is above SHALLOW"""
    total = k.sum(axis=0)
    most = float(total.max())
    if not most > 0:
        return
    rows = ((total[0], gate[0]), (total[-1], gate[-1]),
            (total[:, 0], gate[:, 0]), (total[:, -1], gate[:, -1]))
    for e, (cells, bits) in enumerate(rows):
        on = (bits >> e & 1).astype(bool)
        if on.any():
            share = float(cells[on].max()) / most
            if share > SHALLOW:
                found[e] = max(found.get(e, 0.0), share)


def _sea_settled():
    """How far above the sea a cell under water can end (m)"""
    return min(SETTLED, SEA_SETTLED)


class _Bed:
    """The bed and its layers while the waves move it"""

    def __init__(self, top, strata, cellside, sea, mixing_depth, box=None):
        self.h = np.array(top, np.float64)
        self.strata, self.sea, self.dx = strata, float(sea), float(cellside)
        # Highest that a cell under water can end (cell by cell they are set
        # to half of it, so that a later step has some room)
        self.high = self.sea + _sea_settled()
        self.depth = float(mixing_depth)
        self.hard = False
        self.rate = None  # Change of the bed in the last step (m/ka)
        self.at = self.h  # h* of the last step
        self.first = 2  # Start that was best last time
        shape, nsed, ncol = self.h.shape, strata.nsed, strata.ncol
        self.ncl = nsed // strata.ncopy
        self.mix = np.zeros((ncol, nsed))
        self.share = np.zeros((ncol, nsed))
        self.mixed = np.zeros(ncol, np.bool_)
        self.fx, self.fy = np.zeros((2, self.ncl) + shape)
        self.gate = np.zeros(shape, np.int64)  # _gates of pinned edges
        self.ghost = np.zeros(shape, np.int64)  # and of ghost edges
        self.fe, self.ae = np.zeros((2, 4, self.ncl) + shape)  # _edge_faces
        self.out = np.zeros((4, nsed))  # Thickness out over each edge
        self.box = np.array(box or (0, shape[0], 0, shape[1]), np.int64)
        self.sweeps = 0  # Times the mass balances stopped at SWEEPS unsettled
        self.why = ''  # Why the last step did not settle
        self.by_h = np.zeros((4, self.ncl) + shape)
        _start_mixing(strata.store, strata.count, self.depth, self.mix,
                      self.share)
        # First guess of what the cells send: their mixing layer, and rock
        # where it is thinner
        rock = np.maximum(1.0 - self.share.sum(1), 0.0)[:, None]
        self.sent = self.share + rock * strata.basement

    def _faces(self, at, wet, rates, shore, dt):
        _faces(at, wet, *rates, *shore, dt / self.dx ** 2, self.dx, self.sea,
               self.fx, self.fy, *self.by_h)
        _edge_faces(at, self.ghost, *rates, dt / self.dx ** 2, self.dx,
                    self.sea, self.fe, self.ae)
        on = (self.fe != 0).any(axis=(0, 1))
        x = (self.fx != 0).any(0)
        y = (self.fy != 0).any(0)
        on |= x | y
        on[1:] |= x[:-1]
        on[:, 1:] |= y[:, :-1]
        self.on = on
        order = np.flatnonzero(on)
        return order[np.argsort(at.ravel()[order], kind='stable')]

    def _newton(self, at, r, order, wet):
        """Changes of h* and of the shares that a whole Newton step asks for
        in the cells of order; the others stay as they are"""
        st = self.strata
        m = 1 + self.ncl
        blocks = np.empty((len(order), 5, m, m))
        _system(order, at, wet, self.sea, self.fx, self.fy, *self.by_h,
                st.store, st.count, st.basement, self.depth, st.ncopy,
                self.mix, self.sent, self.gate, self.fe, self.ae, blocks)
        x = np.empty((len(order), m))
        _newton_step(order, at.shape, r, blocks,
                     0.01 * _size(r), x)
        return x

    def _move(self, at, x, order, part, wet, rates, shore, dt):
        """h* after a part of a Newton step"""
        st = self.strata
        _follow(order, at.shape, x, part, st.ncopy, self.sent)
        step = np.zeros(at.size)
        most = np.ptp(self.h) + 1.0  # No step is longer (m)
        step[order] = np.clip(part * x[:, 0], -most, most)
        step = at + step.reshape(at.shape)
        # A held cell that is let go starts from sea level
        at = np.where(wet & (at > self.sea), np.maximum(step, self.sea), step)
        _hold_back(at, self.h, wet, *rates, *shore, self.dx, self.sea)
        return at

    def _settle(self, cells, at, wet, rates, shore, dt, goal):
        """Set the cells one by one, in the given order and back"""
        st = self.strata
        for part in (cells, cells[::-1]):
            _settle_cells(part, at, wet, *rates, *shore, dt / self.dx ** 2,
                          self.dx, self.sea, self.h, st.store, st.count,
                          st.basement, self.depth, st.ncopy, self.mix,
                          self.sent, goal, 0.5 * (self.sea + self.high),
                          self.gate, self.ghost)

    def _last_few(self, state, wet, rates, shore, dt, goal):
        """Where only a few cells are still off, a Newton step of the whole
        map helps less than these cells and their neighbours set one by one.
        state, also returned: (h*, order, new surface, difference)"""
        begin, sent = state, self.sent.copy()
        at = state[0].copy()
        for _ in range(LOCAL_PASSES):
            off = self._off(state[2], state[3], wet)
            if not 0 < off.sum() <= FEW:
                break
            on = _around(off)
            order = state[1]
            self._settle(order[on.ravel()[order]], at, wet, rates, shore, dt,
                         0.1 * _sea_settled())
            state = (at,) + self._differ(at, wet, rates, shore, dt, goal,
                                         (on, state[2]))
        if _size(state[3]) > _size(begin[3]):
            self.sent[:] = sent
            self.order = self._faces(begin[0], wet, rates, shore, dt)
            return begin
        return state

    def _differ(self, at, wet, rates, shore, dt, goal, before=None):
        """The surface that follows from h* and its difference from h*: (order
        of the cells with faces, new surface, difference). before: (the cells
        whose h* or shares may have changed, the surface before that), so that
        the balances of the others need not be solved again"""
        st = self.strata
        order = self._faces(at, wet, rates, shore, dt)
        idle = np.ones(at.size, np.bool_)
        idle[order] = False
        idle = idle.reshape(at.shape) & (np.abs(
            np.where(wet, np.minimum(at, self.sea), at) - self.h) > SETTLED)
        if idle.any():  # Cells that nothing enters or leaves any more
            at[idle] = self.h[idle]
            if before is not None:
                before = before[0] | idle, before[1]
            order = self._faces(at, wet, rates, shore, dt)
        self.order = order
        new, stale = self.h.copy(), self.on.copy()
        if before is not None:
            new[self.on] = before[1][self.on]
            stale &= _around(before[0])
        if len(order):
            _start_cells(order, at.shape, st.store, st.count, self.depth,
                         self.mix, self.mixed)
            self._balances(order, new, stale, goal)
        return order, new, self._gap(at, new, wet)

    def _gap(self, at, new, wet):
        """How far the new surface is from h*. For a held cell: from the sea;
        if it lay a little above the sea before, only what it rises counts, as
        what is there already cannot be held back; but if it ends too high,
        all that is above the sea, so that more is held back"""
        level = np.where(wet, np.minimum(at, self.sea), at)
        most = np.maximum(self.h, self.high)
        there = wet & (at >= self.sea) & (new > self.sea) & (new <= most)
        return new - np.where(there, np.maximum(
            self.sea, np.minimum(new, self.h)), level)

    def _off(self, new, r, wet):
        """Cells that are not settled yet"""
        most = np.maximum(self.h, self.high)
        return (np.abs(r) > SETTLED) | (wet & (new > most) & (r > 0))

    def start_step(self, wet, rates, shore):
        """Change of the bed (m/ka) as it starts, largest of all cells"""
        self._faces(self.h, wet, rates, shore, 1.0)
        r = np.empty(self.h.shape)
        _linear(self.h, self.fx, self.fy, self.sent, self.strata.ncopy,
                self.gate, self.fe, r)
        return float(np.abs(r).max())

    def try_step(self, dt, wet, rates, shore, hopeless):
        """Solve a step of dt (ka) by Newton steps, each of them shortened
        until it lowers the differences. Returns (settled, the new surface);
        the layers are not changed yet. A step that is still off by more than
        hopeless (m) after some Newton steps is given up"""
        begin = self.sent.copy()
        goal = ROUGH * _sea_settled()
        self.dt = dt
        # Where to start: as if the bed went on as it did in the last step,
        # from the h* of that step or from the bed, whichever is best. What
        # was best last time is taken if it is good
        starts = [self.h]
        if self.rate is not None:
            starts += [self.at, self.at + self.rate * dt]
        best = None
        for which in sorted(range(len(starts)), key=lambda i: i != self.first):
            a = starts[which].copy()
            if which:
                _hold_back(a, self.h, wet, *rates, *shore, self.dx, self.sea)
            self.sent[:] = begin
            state = (a,) + self._differ(a, wet, rates, shore, dt, goal)
            t = _size(state[3])
            if best is None or t < best[0]:
                best = t, state, self.sent.copy()
                self.first = which
            if np.count_nonzero(np.abs(state[3]) > SETTLED) <= FEW:
                break
        _, state, sent = best
        self.sent[:] = sent
        self.order = self._faces(state[0], wet, rates, shore, dt)
        tried = 0
        self.why = f'not settled after {NEWTON_STEPS} Newton steps'
        for it in range(NEWTON_STEPS):
            self.newtons = it
            state = self._last_few(state, wet, rates, shore, dt, goal)
            at, order, new, r = state
            worst, total = float(np.abs(r).max()), _size(r)
            off = self._off(new, r, wet)
            if not off.any():  # Also with the balances solved to the end?
                new = self.h.copy()
                change = self._balances(order, new, self.on.copy(), EXACT)[1]
                r = self._gap(at, new, wet)
                off = self._off(new, r, wet)
                if not change <= EXACT:
                    self.why = 'the mass balances did not settle to ' \
                        f'{EXACT:g} m in {SWEEPS} sweeps'
                    break
                if not off.any():
                    self.solved, self.new = at, new
                    return True, new
                total, goal = _size(r), 0.1 * goal
            if tried >= 2 * NEWTON_STEPS:
                self.why = f'not settled after {tried} tries of Newton steps'
                break
            if it >= TRIES and worst > hopeless:
                self.why = f'off by {worst:.3g} m after {it} Newton steps'
                break
            near = _around(off | (np.abs(r) > 0.25 * SETTLED), MARGIN)
            some = order[near.ravel()[order]]
            x = self._newton(at, r, some, wet)
            sent, part, best = self.sent.copy(), 1.0, None
            while part >= SHORTEST:
                self.sent[:] = sent
                plain = self._move(at, x, some, part, wet, rates, shore, dt)
                first, a = self.sent.copy(), plain.copy()
                self._settle(some, a, wet, rates, shore, dt,
                             0.5 * _sea_settled())
                state = (a,) + self._differ(a, wet, rates, shore, dt, goal,
                                            (near | (a != at), new))
                t = _size(state[3])
                if t > (1.0 - 0.3 * part) * total:
                    # Better without setting the cells?
                    alone = t, state, self.sent.copy()
                    self.sent[:] = first
                    state = (plain,) + self._differ(
                        plain, wet, rates, shore, dt, goal,
                        (near | (plain != at), new))
                    t = _size(state[3])
                    if t > alone[0]:
                        t, state, self.sent[:] = alone
                tried += 1
                if best is None or t < best[0]:
                    best = t, state, self.sent.copy()
                if t <= (1.0 - 0.3 * part) * total:
                    break
                part *= 0.5
            if not best[0] < total:
                self.why = f'Newton step {it + 1} did not lower the ' \
                    f'differences ({total:.3g} m)'
                break
            _, state, sent = best
            self.sent[:] = sent
            self.order = self._faces(state[0], wet, rates, shore, dt)
        self.sent[:] = begin
        return False, new

    def _balances(self, order, new, stale, goal):
        st = self.strata
        out = _balances(order, self.h, self.fx, self.fy, st.store, st.count,
                        st.basement, self.depth, st.ncopy, self.mix,
                        self.share, self.sent, new, stale, SWEEPS, goal,
                        goal <= EXACT, self.gate, self.fe)
        if out[0] >= SWEEPS and out[1] > goal:
            self.sweeps += 1
        return out

    def take_step(self):
        """Change the bed and the layers by the step solved last"""
        st = self.strata
        new = self.new
        if len(self.order):
            moved = _commit(self.order, self.h, self.fx, self.fy, st.store,
                            st.count, st.basement, self.depth, st.ncopy,
                            self.mix, self.share, self.sent, new, self.gate,
                            self.fe, self.box, self.out)
        else:
            moved = 0.0
        self.rate = (new - self.h) / self.dt
        self.at = self.solved
        self.h = new
        return moved

    def finish(self, top):
        """Mixing layers back in the layers, the surface back in top"""
        _end_mixing(self.strata.store, self.strata.count, self.mix,
                    self.mixed)
        touched = self.strata.as_map(self.mixed)
        top[touched] = self.h[touched]


def move_by_waves(top, strata, cellside, span, sea, waves, diameters_mm,
                  mixing_depth, efficiency=EFFICIENCY, max_change=MAX_CHANGE,
                  onshore=True, first_step=None, min_step=MIN_STEP,
                  edges=('open',) * 4, outside=None):
    """Move the sediment with the waves for span (ka); top and the strata are
    changed. waves(surface): the sources (wave_fronts.wave_sources) over a
    surface; diameters_mm: one per grain class; mixing_depth (m); onshore:
    with the onshore part of eq. 8; first_step (ka): length to begin with;
    min_step: the shortest time between two updates, as a part of span;
    edges: west, east, south, north, the rule of each edge where the bed is
    under water, one of RULES (edge_rules). Returns a dict: 'updates' of
    the waves, 'steps', 'again' (steps done again with half the length),
    'short' (times the bed changed by more than max_change within the
    shortest step), 'moved' (m, summed over the
    cells), 'edges' (m3 of each sediment that left the grid over each edge,
    negative if it came in; an array (4, sediments)), 'events' (a list of
    (time in ka from the start of the call, kind, text) for each step done
    again, kind 'again', and each time the mass balances stopped at SWEEPS
    unsettled, kind 'sweeps') and 'step' (ka), the length to begin the next
    call with, 'rules' (edge_rules), 'shallow' (for each edge pinned by its
    key, the largest share of the largest K of the map that K reached on it,
    if above SHALLOW), 'outside' (the strips outside offshore edges,
    wave_strip.Outside, or None; to be given to the next call) and 'cut' (the
    edges whose strip is as long as it may be though it is still too short,
    see processes/wave_strip.py)."""
    span = float(span)
    if outside is not None and outside.shape != top.shape:
        outside = None
    if not span > 0:
        return _move(top, strata, cellside, span, sea, waves, diameters_mm,
                     mixing_depth, efficiency, max_change, onshore,
                     first_step, float(min_step) * span, None, None,
                     outside)
    if not np.isfinite(top).all():
        raise ValueError('the surface has values that are not numbers')
    if all(x in ('closed', 'pinned', 'ghost', False) for x in edges):
        return _move(top, strata, cellside, span, sea, waves, diameters_mm,
                     mixing_depth, efficiency, max_change, onshore,
                     first_step, float(min_step) * span,
                     edge_rules(edges, ()), None, None)
    sources = waves(np.array(top, np.float64))
    rates = transport_rates(sources, diameters_mm, efficiency)
    rules = edge_rules(edges, sources)
    if outside is not None:  # A strip that began offshore stays that
        rules = tuple('offshore' if far and rule == 'side' and
                      str(edges[e]) in ('open', 'True') else rule
                      for e, (far, rule) in enumerate(zip(outside.far, rules)))
    todo = [e for e in range(4) if rules[e] in ('offshore', 'side')]
    if rates is not None:  # No strip at a side where nothing moves
        rows = rates[0][:, 0], rates[0][:, -1], rates[0][:, :, 0], \
            rates[0][:, :, -1]
        todo = [e for e in todo if rules[e] == 'offshore' or
                rows[e].any() or outside is not None and outside.wide[e]]
    inner = tuple('pinned' if x in ('offshore', 'side') else x for x in rules)
    if not todo or rates is None or not rates[0].any():
        out = _move(top, strata, cellside, span, sea, waves, diameters_mm,
                    mixing_depth, efficiency, max_change, onshore,
                    first_step, float(min_step) * span, inner, None, outside)
        out['rules'] = rules
        out['shallow'] = {e: v for e, v in out['shallow'].items()
                          if rules[e] == 'pinned'}
        return out
    outside = outside or Outside(top.shape)
    h, joined = outside.begin(top, strata)
    far = [e for e in todo if rules[e] == 'offshore']
    for e in todo:
        if not outside.wide[e]:
            outside.far[e] = e in far
            h, joined = outside.widen(h, joined, sea, e, FIRST if e in far
                                      else SIDE)

    def longest(e):
        """Most cells of a strip: a level one never comes to deep water"""
        n = top.shape[e // 2]
        return max(n * (LONGEST if outside.slope[e] else LEVEL), FIRST)

    def reached(k, bed):
        """Edges whose strip is too short. One that slopes: where the waves
        move sediment (k: K, summed) in its outer half. A level one: where a
        row of cells along the edge in its outer half differs from the last
        one, the sea floor as it is without the grid, by more than STILL on
        the mean"""
        found = []
        w, e_, b, t = outside.box()
        for e in todo:
            n = (outside.wide[e] + 1) // 2
            part = slice(n) if e % 2 == 0 else slice(-n, None)
            at = (part, slice(b, t)) if e < 2 else (slice(w, e_), part)
            z = bed[at].astype(np.float64)
            z = z if e < 2 else z.T
            off = np.abs(z - z[0 if e % 2 == 0 else -1]).mean(axis=1).max()
            if k[at].any() if outside.slope[e] else off > STILL:
                found.append(e)
        return found

    def short(k, bed):
        """Edges whose strip has to be longer, and can be"""
        return [e for e in reached(k, bed) if outside.wide[e] < longest(e)]

    shortest = float(min_step) * span
    now, out = 0.0, None
    while True:
        # Longer where the waves move sediment in the outer half; the
        # movement stops where that happens on the way
        part = _move(h, joined, cellside, span - now, sea, waves,
                     diameters_mm, mixing_depth, efficiency, max_change,
                     onshore, first_step, shortest, inner, outside.box(),
                     outside, short)
        if out is None:
            out = part
        else:
            for name in ('updates', 'steps', 'again', 'short', 'moved',
                         'edges'):
                out[name] = out[name] + part[name]
            out['events'] += [(now + t, kind, text)
                              for t, kind, text in part['events']]
            for e, share in part['shallow'].items():
                out['shallow'][e] = max(share, out['shallow'].get(e, 0.0))
        if part['done'] > 0 or not part['wider']:
            out['step'] = first_step = part['step']
        if part['wider'] is None:
            break
        now += part['done']
        for e in part['wider']:
            h, joined = outside.widen(h, joined, sea, e, min(
                outside.wide[e], longest(e) - outside.wide[e]))
    cut = [] if part['k'] is None else reached(part['k'], h)
    outside.end(h, joined, top, strata)
    out['rules'] = rules
    out['cut'] = cut
    out['shallow'] = {e: v for e, v in out['shallow'].items()
                      if rules[e] == 'pinned'}
    return out


def _move(top, strata, cellside, span, sea, waves, diameters_mm,
          mixing_depth, efficiency, max_change, onshore, first_step, shortest,
          rules, box, outside, short=None):
    """move_by_waves with the rules 'closed', 'pinned' and 'ghost' only, on
    the grid with its strips; box: the part of it that is the grid. shortest:
    as min_step, but in ka. short: a function of K (summed over the sizes)
    and the bed that tells which strips are too short; where it finds any the
    movement stops ('wider', else None) at the time 'done'"""
    out = dict(updates=0, steps=0, again=0, short=0, moved=0.0,
               edges=np.zeros((4, strata.nsed)), events=[], step=first_step,
               rules=rules, shallow={}, outside=outside, cut=[], wider=None,
               done=0.0, k=None)
    if not span > 0:
        return out
    strata._needs_layer()
    bed = _Bed(top, strata, cellside, sea, mixing_depth, box)
    dt = min(max(first_step or span, shortest), span)
    now = 0.0
    seen = None  # Surface the waves were computed over, and when
    when = 0.0
    hold = 0  # Steps that must not grow yet
    while now < span:
        if seen is None:
            seen, when = bed.h, now
            sources = waves(seen)
            rates = transport_rates(sources, diameters_mm, efficiency)
            out['updates'] += 1
            if rates is None or not rates[0].any():
                break
            # Under water as for the waves: at least FILM deep
            wet = bed.sea - seen >= FILM
            bed.gate = _gates(wet, [x == 'pinned' for x in rules])
            bed.ghost = _gates(wet, [x == 'ghost' for x in rules])
            _shallow(rates[0], bed.gate, out['shallow'])
            out['k'] = rates[0].sum(axis=0)
            out['wider'] = short(out['k'], seen) or None if short else None
            if out['wider']:
                break
            shore = rates[1:]
            if first_step is None:  # Where the bed would change by 8 times
                # what is allowed if it went on as it starts
                rate = bed.start_step(wet, rates, shore)
                first_step = span if rate * span <= 8.0 * max_change else \
                    8.0 * max_change / rate
                dt = min(max(first_step, shortest), span)
            if not onshore:
                rates = (rates[0], np.zeros_like(shore[0]),
                         np.zeros_like(shore[1]))
        last = dt >= (span - now) * (1.0 - 1e-9)
        step = span - now if last else dt
        # May the bed change by more than max_change until the end of it?
        free = now + step - when <= shortest * (1.0 + 1e-9)
        sweeps = bed.sweeps
        settled, new = bed.try_step(step, wet, rates, shore,
                                    math.inf if free else max_change)
        if bed.sweeps > sweeps:
            out['events'].append((now, 'sweeps', 'the mass balances stopped '
                                  f'unsettled at {SWEEPS} sweeps '
                                  f'{bed.sweeps - sweeps} time(s)'))
        if not settled:
            if step < 1e-6 * shortest:
                raise RuntimeError('the movement of sediment by waves has no '
                                   'solution')
            out['again'] += 1
            out['events'].append((now, 'again', f'a step of {step:.3g} ka '
                                  f'done again with half the length: '
                                  f'{bed.why}'))
            dt = 0.5 * step
            hold = HOLD
            continue
        change = float(np.abs(new - seen).max())
        within = change <= max_change
        if not within and not free:
            if now > when:
                rest = shortest - (now - when)
                if rest > 1e-9 * shortest:
                    dt = rest  # To the earliest time for new waves
                else:
                    seen = None  # New waves first
            else:
                out['again'] += 1
                out['events'].append((now, 'again', f'a step of {step:.3g} '
                                      'ka done again shorter: the bed '
                                      f'changed by {change:.3g} m, more than '
                                      f'max_change'))
                dt = max(min(0.5, max_change / change) * step, shortest)
            continue
        out['moved'] += bed.take_step()
        out['steps'] += 1
        now = span if last else now + step
        if not within and now - when >= shortest * (1.0 - 1e-9):
            out['short'] += 1
            seen = None
        if not last or step >= dt:
            hold, grow = hold - 1, hold <= 0 and bed.newtons <= EASY
            dt = min(GROWTH * step if grow else step, span)
    out['step'], out['done'] = dt, now
    out['edges'] = bed.out * bed.dx ** 2
    bed.finish(top)
    return out
