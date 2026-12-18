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
"""Cross-platform transport of the carbonate platform: currents and
gravity flows (Masiero et al. 2020, the 2025 CarboCAT; gravity flows after
Lobyte3D, Burgess et al. 2019).

Each step a share of what each factory makes (transport_fraction) may be
entrained where the shear stress on the sea floor beats the critical
stress of its grains, drho g D sin(repose_angle) (Warrlich et al. 2002,
eq. 20; Masiero et al. eq. 1.4.3). The stress is the sum of

- a current: flow_stress tanh(e^(-w / flow_stress_depth)) at water depth
  w (the 2025 CarboCAT; its damping 0.001/m is flow_stress_depth 1000 m),
  none deeper than current_depth_limit or on land, along current_azimuth
  (drawn each step with current_azimuth_spread);
- the slope: drho g D |grad z| (Masiero et al. eq. 1.4.2), down the
  slope.

Grains finer than suspension_grain_size go in suspension along the
current, cell by cell, until the current dies; there a share
(suspension_settle) is laid each cell, up to sea level, and the rest goes
on along the current (all of it once the load is under
flow_stop_thickness). Coarser grains go as bedload along the total stress
(on land ahead it turns to a side, as the 2025 CarboCAT does) until the
total stress falls under the critical one, the path turns back on itself
or meets land: the load is then laid up to sea level and the rest shared
among the eight neighbours by their water depth. Where the slope stress
beats that of the current the load becomes a gravity flow: at its
source, once entrained, and on its way before the test against the
critical stress (Masiero et al.: bedload "reaches the steep
gravity-dominated platform slope"; the 2025 CarboCAT tests the critical
stress first).

Gravity flows (Burgess et al. 2019): the flow, of thickness H (the load;
with gravity_flow_thickness, flows at most that thick, each carrying
H Cv / (1 - gravity_deposit_porosity) of sediment as laid, share the
load),
goes down the steepest path (rook and bishop distances) of its energy
height z + h_r, with run-up height h_r = U^2 / 2 g' of the last move,
g' = g Cv (rho_s - rho_w) / rho_w under water (g on land). On a steady
slope S its speed is U = 5 (H / D)^(1/6) (g H S)^(1/2) (their eq. 7) for
a concentration above gravity_concentration_limit, else
U = (8 g Cv H S / (f (1 + a)))^(1/2) (eq. 6, f = 0.04, a = 0.43), both
U^2 = K S. Over a move of length l to a floor z_k the energy height falls
by the friction of that law, (U^2 / K) l:
z + h_r = z_k + U^2 / 2 g' + (U^2 / K) l, which gives the new U. It moves
while U > gravity_stop_speed; then it spreads as a lobe: each front cell lays the share gravity_deposit_share +
gravity_deposit_growth t (t the front step, eq. 9) and passes the rest to
the lower neighbours that have neither flow nor deposit, in proportion
to G^gravity_dispersion (G the gradient, eq. 8); a cell with no lower
such neighbour fills up to the lowest of them and passes the rest there,
or, with none, lays all; a front cell under flow_stop_thickness lays all.

Our choices: the slope stress uses the gradient in m/m, as their eq.
1.4.2 (the 2025 CarboCAT takes it per cell); it points down the slope; g' as
above (the flow less the water it displaces); the energy height over a
move: Burgess et al. take S from z + H + h_r to the bare floor of the next
cell and leave out the run-up there, so that a thick flow gains speed on
a flat floor (for 4 H / (f (1 + a) R l) > 1, R = (rho_s - rho_w) / rho_w)
and never stops; H is the same at both ends of a move and drops out; the
floor seen by a flow is that with the step's whole production and the deposits of earlier flows; paths
leave the grid across edges that are not "wrap" (the sediment is lost and
reported), lobes too; a path is at most the number of nodes long.
"""

from __future__ import annotations

import math

import numpy as np

from .._jit import njit

G = 9.81
RHO_S = 2710.0    # kg/m3: calcite
RHO_W = 1025.0    # kg/m3: sea water
FRICTION = 0.04   # Darcy-Weisbach (Burgess et al. 2019, eq. 6)
ALPHA = 0.43      # their empirical coefficient

_DI = (0, 1, 1, 1, 0, -1, -1, -1)      # the 8 neighbours (i, j steps),
_DJ = (1, 1, 0, -1, -1, -1, 0, 1)      #   diagonals at odd k
# sector k of an angle a = atan2(y, x): step (cos, sin) rounded
_SX = (1, 1, 0, -1, -1, -1, 0, 1)
_SY = (0, 1, 1, 1, 0, -1, -1, -1)


NU = 1.05e-6      # m2/s: kinematic viscosity of sea water (20 C)


def settling_speed(d):
    """Settling speed (m/s) of natural grains of diameter d (m) in sea
    water (Ferguson and Church 2004, eq. 4, C1 = 18, C2 = 1)"""
    R = (RHO_S - RHO_W) / RHO_W
    return R * G * d * d / (18.0 * NU + math.sqrt(0.75 * R * G * d ** 3))


def field_stresses(vx, vy, z, sea, cs, wrap_x, wrap_y, cd):
    """As stresses, with the current a field of depth-averaged velocity
    (vx, vy) (m/s): stress rho_w cd |v|^2 along v (quadratic drag), none
    on land; also the unit vectors of the current"""
    _, mag, ux, uy = stresses(z, sea, cs, wrap_x, wrap_y, 0.0, 1.0, 1.0)
    sp = np.hypot(vx, vy)
    wet = (sea - z) > 0
    cur = np.where(wet, RHO_W * cd * sp * sp, 0.0)
    with np.errstate(invalid='ignore', divide='ignore'):
        cx = np.where(wet & (sp > 0), vx / sp, 0.0)
        cy = np.where(wet & (sp > 0), vy / sp, 0.0)
    return cur, mag, ux, uy, cx, cy


def stresses(z, sea, cs, wrap_x, wrap_y, flow_stress, depth, limit):
    """Current stress (Pa) and the unit vector down the slope and the
    slope (m/m) at each node, from the floor z (m)"""
    gx = _diff(z, 0, wrap_x) / cs
    gy = _diff(z, 1, wrap_y) / cs
    mag = np.hypot(gx, gy)
    with np.errstate(invalid='ignore', divide='ignore'):
        ux = np.where(mag > 0, -gx / mag, 0.0)
        uy = np.where(mag > 0, -gy / mag, 0.0)
    w = sea - z
    cur = np.where((w > 0) & (w < limit),
                   flow_stress * np.tanh(np.exp(-np.maximum(w, 0.0) / depth)),
                   0.0)
    return cur, mag, ux, uy


def _diff(z, axis, wrap):
    """Central differences (one-sided at closed edges) along an axis, m
    per cell"""
    if z.shape[axis] < 2:
        return np.zeros_like(z)
    if wrap:
        return 0.5 * (np.roll(z, -1, axis) - np.roll(z, 1, axis))
    return np.gradient(z, axis=axis)


@njit
def _inside(a, b, nx, ny, wrap_x, wrap_y):
    """(a, b) on the grid, wrapped; (-1, -1) off it"""
    if a < 0 or a >= nx:
        if not wrap_x:
            return -1, -1
        a %= nx
    if b < 0 or b >= ny:
        if not wrap_y:
            return -1, -1
        b %= ny
    return a, b


@njit
def _sector(vx, vy):
    a = math.atan2(vy, vx)
    k = int(round(a / (math.pi / 4.0))) % 8
    return k


@njit
def _lay_spread(z, sea, i, j, f, h, wrap_x, wrap_y, out):
    """Lays h at (i, j) up to sea level and shares the rest among the
    eight neighbours by their water depth (the 2025 CarboCAT); with no
    water around, the rest stays at (i, j)"""
    nx, ny = z.shape
    put = min(h, max(sea - z[i, j], 0.0))
    out[i, j, f] += put
    z[i, j] += put
    h -= put
    if h <= 0.0:
        return
    tot = 0.0
    wts = np.zeros(8)
    ab = np.zeros((8, 2), np.int64)
    for k in range(8):
        a, b = _inside(i + _DI[k], j + _DJ[k], nx, ny, wrap_x, wrap_y)
        ab[k, 0] = a
        ab[k, 1] = b
        if a >= 0:
            wts[k] = max(sea - z[a, b], 0.0)
            tot += wts[k]
    if tot <= 0.0:
        out[i, j, f] += h
        z[i, j] += h
        return
    for k in range(8):
        if wts[k] > 0.0:
            a = ab[k, 0]
            b = ab[k, 1]
            put = h * wts[k] / tot
            out[a, b, f] += put
            z[a, b] += put


@njit
def _bed_next(z, sea, i, j, vx, vy, wrap_x, wrap_y):
    """Next node of a bedload path along (vx, vy): the node ahead, or, on
    land, one to its side then the other (by the parity of i, as the
    2025 CarboCAT); returns (a, b, state): 0 go, 1 land (trapped), 2 off
    the grid"""
    nx, ny = z.shape
    k = _sector(vx, vy)
    first = 1 if i % 2 == 0 else -1
    tries = (k, (k + first) % 8, (k - first) % 8)
    a, b = -1, -1
    for t in range(3):
        kk = tries[t]
        a, b = _inside(i + _SX[kk], j + _SY[kk], nx, ny, wrap_x, wrap_y)
        if a < 0:
            return -1, -1, 2
        if sea - z[a, b] > 0.0:
            return a, b, 0
    return a, b, 1


@njit
def currents(moved, z, sea, cur, slope, ux, uy, cx, cy, grain, crit,
             suspended, entrain_min, settle, stop, wrap_x, wrap_y, seed,
             out, stuck, grav, lost, sscale, ws, cd, cs):
    """Entrainment and current transport of the loads moved (nx, ny, nf)
    over the floor z (changed); the current goes along (cx, cy) (unit
    vectors, nx, ny); what is laid goes to out, what is not entrained to
    stuck, what turns into gravity flows to grav, what leaves the grid to
    lost (nf). sscale scales the slope stress of each factory; ws > 0
    (m/s) settles its grains at that speed with the drag coefficient cd
    (suspension where the shear velocity beats ws); cs the cell
    side (m)"""
    np.random.seed(seed)
    nx, ny, nf = moved.shape
    n = nx * ny
    order = np.random.permutation(n)
    seen = np.zeros((nx, ny), np.int64)
    event = 0
    for q in range(n):
        i = order[q] % nx
        j = order[q] // nx
        for f in range(nf):
            h = moved[i, j, f]
            if h <= 0.0:
                continue
            ts = 1685.0 * G * grain[f] * slope[i, j] * sscale[f]
            tc = cur[i, j]
            vx = tc * cx[i, j] + ts * ux[i, j]
            vy = tc * cy[i, j] + ts * uy[i, j]
            tt = math.hypot(vx, vy)
            if h < entrain_min or sea - z[i, j] <= 0.0 or tt < crit[f]:
                stuck[i, j, f] += h
                continue
            if ws[f] > 0.0:
                susp = math.sqrt(tc / RHO_W) > ws[f]
            else:
                susp = suspended[f]
            if susp:
                if tc <= 0.0:
                    # entrained by the slope alone: a gravity flow
                    if ts > 0.0:
                        grav[i, j, f] += h
                    else:
                        stuck[i, j, f] += h
                    continue
                _suspension(z, sea, cur, cx, cy, i, j, f, h, settle, stop,
                            wrap_x, wrap_y, out, lost, ws[f], crit[f], cd,
                            cs)
                continue
            if ts > tc:
                grav[i, j, f] += h
                continue
            a, b, st = _bed_next(z, sea, i, j, vx, vy, wrap_x, wrap_y)
            if st == 1:
                stuck[i, j, f] += h
                continue
            event += 1
            seen[i, j] = event
            x, y = i, j
            steps = 0
            while True:
                if st == 2:
                    lost[f] += h
                    break
                if seen[a, b] == event or steps > n:
                    _lay_spread(z, sea, x, y, f, h, wrap_x, wrap_y, out)
                    break
                x, y = a, b
                seen[x, y] = event
                steps += 1
                ts = 1685.0 * G * grain[f] * slope[x, y] * sscale[f]
                tc = cur[x, y]
                vx = tc * cx[x, y] + ts * ux[x, y]
                vy = tc * cy[x, y] + ts * uy[x, y]
                if ts > tc:
                    grav[x, y, f] += h
                    break
                if math.hypot(vx, vy) < crit[f]:
                    _lay_spread(z, sea, x, y, f, h, wrap_x, wrap_y, out)
                    break
                a, b, st = _bed_next(z, sea, x, y, vx, vy, wrap_x, wrap_y)
                if st == 1:
                    _lay_spread(z, sea, x, y, f, h, wrap_x, wrap_y, out)
                    break


@njit
def _suspension(z, sea, cur, cx, cy, i, j, f, h, settle, stop, wrap_x,
                wrap_y, out, lost, ws, crit, cd, cs):
    """A suspended load from (i, j) along the current: over moving water
    or land it goes on; in still water it lays settle of itself (all
    under stop) up to sea level and goes on with the rest. With ws > 0
    (m/s) each cell of water lays 1 - exp(-ws (1 - u / u_c) L / (W u))
    of it (u the current speed from its stress and cd, u_c that of the
    critical stress crit, L the cell crossed, W the water depth; all where
    u = 0, all under stop); the path follows the current of each cell
    (where there is none, the last one)"""
    nx, ny = z.shape
    k = _sector(cx[i, j], cy[i, j])
    x, y = i, j
    for _ in range(nx * ny + 1):
        w = sea - z[x, y]
        if ws > 0.0:
            if cx[x, y] != 0.0 or cy[x, y] != 0.0:
                k = _sector(cx[x, y], cy[x, y])
            if not (x == i and y == j) and w > 0.0:
                u = math.sqrt(cur[x, y] / (RHO_W * cd))
                if h < stop or u <= 0.0:
                    share = 1.0
                else:
                    fdep = 1.0 - math.sqrt(cur[x, y] / crit)
                    L = cs * (1.4142135623730951 if k % 2 == 1 else 1.0)
                    share = (1.0 - math.exp(-ws * fdep * L / (w * u))
                             if fdep > 0.0 else 0.0)
                put = min(share * h, w)
                out[x, y, f] += put
                z[x, y] += put
                h -= put
                if h <= 1e-12:
                    return
        elif not (x == i and y == j) and cur[x, y] <= 0.0 and w > 0.0:
            put = h if h < stop else settle * h
            put = min(put, w)
            out[x, y, f] += put
            z[x, y] += put
            h -= put
            if h <= 1e-12:
                return
        a, b = _inside(x + _SX[k], y + _SY[k], nx, ny, wrap_x, wrap_y)
        if a < 0:
            lost[f] += h
            return
        x, y = a, b
    # a closed loop round a wrapped grid: what is left is laid here
    out[x, y, f] += h
    z[x, y] += h


@njit
def _flow_factor(h, grain, conc, conc_limit):
    """K of the steady speed U^2 = K S (m2/s2; Burgess et al. 2019, eqs 6
    and 7)"""
    if conc > conc_limit:
        return 25.0 * (h / grain) ** (1.0 / 3.0) * G * h
    return 8.0 * G * conc * h / (FRICTION * (1.0 + ALPHA))


@njit
def _move_speed(head, length, factor, g_here):
    """Speed after a move: the energy height head (run-up of the last move
    plus the drop of the floor) goes into the new run-up U^2 / 2 g_here and
    the friction U^2 / factor over the length"""
    if head <= 0.0:
        return 0.0
    return math.sqrt(head / (length / factor + 0.5 / g_here))


@njit
def _zpad(z, a, b, nx, ny):
    """Floor at (a, b), off the grid that of the nearest node"""
    return z[min(max(a, 0), nx - 1), min(max(b, 0), ny - 1)]


@njit
def _flows(h, flow_load):
    """Number of flows that carry a load h (m), each at most flow_load"""
    if flow_load <= 0.0:
        return 1
    return max(int(math.ceil(h / flow_load - 1e-9)), 1)


@njit
def gravity(grav, z, sea, dx, grain, conc, conc_limit, stop_speed, share,
            growth, dispersion, stop, wrap_x, wrap_y, seed, out, lost,
            flow_h=0.0, flow_load=0.0):
    """Gravity flows (after Lobyte3D) of the loads grav (nx, ny, nf), one
    by one in random order, over the floor z (changed). With flow_load
    above 0 a load goes as equal flows of at most flow_load (m laid on a
    cell) each, flow_h (m) thick at flow_load"""
    np.random.seed(seed)
    nx, ny, nf = grav.shape
    n = nx * ny
    gw = G * conc * (RHO_S - RHO_W) / RHO_W
    m = 0
    for i in range(nx):
        for j in range(ny):
            for f in range(nf):
                if grav[i, j, f] > 0.0:
                    m += _flows(grav[i, j, f], flow_load)
    cells = np.empty((m, 3), np.int64)
    m = 0
    for i in range(nx):
        for j in range(ny):
            for f in range(nf):
                if grav[i, j, f] > 0.0:
                    for _ in range(_flows(grav[i, j, f], flow_load)):
                        cells[m, 0] = i
                        cells[m, 1] = j
                        cells[m, 2] = f
                        m += 1
    order = np.random.permutation(m)
    # lobe work arrays, kept between flows (only touched cells reset)
    flow = np.zeros((nx, ny))
    laid = np.zeros((nx, ny))
    buf = np.empty((5, n), np.int64)
    zs = np.empty(8)
    gs = np.empty(8)
    for q in range(m):
        i = cells[order[q], 0]
        j = cells[order[q], 1]
        f = cells[order[q], 2]
        h = grav[i, j, f] / _flows(grav[i, j, f], flow_load)
        thick = flow_h * h / flow_load if flow_load > 0.0 else h
        x, y = i, j
        factor = _flow_factor(thick, grain[f], conc, conc_limit)
        run_up = 0.0
        gone = False
        for _ in range(n):
            top = z[x, y] + run_up
            for k in range(8):
                a, b = _inside(x + _DI[k], y + _DJ[k], nx, ny, wrap_x, wrap_y)
                zs[k] = z[a, b] if a >= 0 else _zpad(z, x + _DI[k],
                                                     y + _DJ[k], nx, ny)
            # the steepest gradient, rook and bishop distances (their
            # eqs 1 and 2); ties drawn at random
            for k in range(8):
                gs[k] = (top - zs[k]) / (dx * (math.sqrt(2.0) if k % 2 == 1
                                               else 1.0))
            s = gs.max()
            if s <= 0.0:
                break
            ks = np.zeros(8, np.int64)
            nb = 0
            for k in range(8):
                if gs[k] == s:
                    ks[nb] = k
                    nb += 1
            k = ks[np.random.randint(nb)]
            g_here = gw if zs[k] < sea else G
            u = _move_speed(top - zs[k], dx * (math.sqrt(2.0) if k % 2 == 1
                                               else 1.0), factor, g_here)
            if u <= stop_speed:
                break
            a, b = _inside(x + _DI[k], y + _DJ[k], nx, ny, wrap_x, wrap_y)
            if a < 0:
                lost[f] += h
                gone = True
                break
            run_up = u * u / (2.0 * g_here)
            x, y = a, b
        if not gone:
            _lobe(z, x, y, f, h, dx, share, growth, dispersion, stop,
                  wrap_x, wrap_y, out, lost, flow, laid, buf)


@njit
def _lobe(z, i, j, f, h, dx, share, growth, dispersion, stop, wrap_x,
          wrap_y, out, lost, flow, laid, buf):
    """The dispersive front of a gravity flow from (i, j) (Burgess et al.
    2019, eqs 8 and 9); flow and laid come in zero and leave zero, buf
    holds the fronts and the cells touched"""
    nx, ny = z.shape
    flow[i, j] = h
    n = nx * ny
    fx = buf[0]
    fy = buf[1]
    gx = buf[2]
    gy = buf[3]
    touched = buf[4]
    touched[0] = i * ny + j
    nt = 1
    fx[0] = i
    fy[0] = j
    nfront = 1
    t = 0
    while nfront > 0 and t < 4 * (nx + ny) + 10:
        r = min(max(share + growth * t, 0.01), 1.0)
        nn = 0
        for c in range(nfront):
            x = fx[c]
            y = fy[c]
            v = flow[x, y]
            if v <= 0.0:
                continue
            flow[x, y] = 0.0
            if v < stop:
                laid[x, y] += v
                z[x, y] += v
                out[x, y, f] += v
                continue
            put = r * v
            laid[x, y] += put
            z[x, y] += put
            out[x, y, f] += put
            v -= put
            # neighbours with neither flow nor deposit; off the grid: lost
            wts = np.zeros(8)
            tot = 0.0
            low = 1e300
            klow = -1
            for k in range(8):
                a, b = _inside(x + _DI[k], y + _DJ[k], nx, ny, wrap_x,
                               wrap_y)
                if a >= 0:
                    if flow[a, b] > 0.0 or laid[a, b] > 0.0:
                        continue
                    zz = z[a, b]
                else:
                    zz = _zpad(z, x + _DI[k], y + _DJ[k], nx, ny)
                if zz < low:
                    low = zz
                    klow = k
                drop = z[x, y] - zz
                if drop > 0.0:
                    d = dx * (math.sqrt(2.0) if k % 2 == 1 else 1.0)
                    wts[k] = (drop / d) ** dispersion
                    tot += wts[k]
            if tot <= 0.0:
                if klow < 0:
                    laid[x, y] += v
                    z[x, y] += v
                    out[x, y, f] += v
                    continue
                fill = min(v, max(low - z[x, y], 0.0))
                laid[x, y] += fill
                z[x, y] += fill
                out[x, y, f] += fill
                v -= fill
                if v <= 0.0:
                    continue
                wts[klow] = 1.0
                tot = 1.0
            for k in range(8):
                if wts[k] <= 0.0:
                    continue
                part = v * wts[k] / tot
                a, b = _inside(x + _DI[k], y + _DJ[k], nx, ny, wrap_x,
                               wrap_y)
                if a < 0:
                    lost[f] += part
                    continue
                if flow[a, b] <= 0.0 and nn < n:
                    gx[nn] = a
                    gy[nn] = b
                    nn += 1
                    if nt < n:
                        touched[nt] = a * ny + b
                        nt += 1
                flow[a, b] += part
        fx[:nn] = gx[:nn]
        fy[:nn] = gy[:nn]
        nfront = nn
        t += 1
    # a front still moving after the cap lays where it is; reset the
    # work arrays
    for c in range(nt):
        x = touched[c] // ny
        y = touched[c] % ny
        if flow[x, y] > 0.0:
            z[x, y] += flow[x, y]
            out[x, y, f] += flow[x, y]
        flow[x, y] = 0.0
        laid[x, y] = 0.0
