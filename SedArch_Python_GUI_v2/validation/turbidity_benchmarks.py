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
"""Benchmarks of the turbidity currents (processes/turbidity.py; stage 5b,
the tests of section 5 of its specification). PFP is Parker, Fukushima and
Pantin (1986), J. Fluid Mech. 171, 145-181.

  python3 validation/turbidity_benchmarks.py [--only N,N]

 1. No sediment exchange, constant slope, from the equilibrium state:
    dh/dx = e_w and U, K constant (PFP, their section 7).
 2. The distance step halved and doubled: the results converge.
 3. PFP table 1 (ignition states) and the development of the currents from
    the points of their figures 5 and 11: which accelerate and which die.
    Their bed entrainment (eq. 22) is used here, not the model's.
 4. Three against four equations from the ignition state of the
    three-equation model: its energy condition (eq. 16) fails downstream,
    the turbulent energy of the four-equation model stays positive.
 5. The entrainment relation against points of fig. 12 of Garcia and Parker
    (1993), read by eye from the figure.
 6. Mass balance of each sediment on the map: 1e-9 of the volume moved.
 7. Sorting: the coarse sizes are laid first; the mud comes to rest where
    the slope ends.
 8. A current in a valley follows it; on an open slope it spreads.
 9. Same run twice, restart, with and without numba: the same bytes.
10. Example 13 against Navy Fan (reported, not a pass or fail).
11. Erosion of mud: nothing below the threshold stress, linear above it,
    a mixed bed by the shares; mass balance with tau_c and M halved and
    doubled. Settling of mud: all of it stays below the stress of loose mud,
    none where the current takes it up faster, sand is not affected.
12. Thickness and water depth: the inflow is made to fit at the same
    discharges and Richardson number, or refused (file, line and key); along
    a path the current is never thicker than the water; halving the steps.
13. A strong source over shallow water: never thicker than the water, no
    current wider than the grid, mass balance, halving the parts of events
    (one event; six events without division, and with it as a note).
    No bed above the sea: a cell beside a diagonal step that stands above
    the current gets nothing, and none is laid higher than its top.
14. Pits: a current does not run up more than h (1 + 1/Ri) / 2; in a deeper
    hollow it ends and fills it; no closed hollow is worn deeper than that.
15. One step with a widened inflow, with and without numba: the same bytes;
    the error of a source that cannot fit, from the command line.
16. A subcritical current on a constant slope: Ri S = friction and
    entrainment; a level pond stays level.
17. A closed basin: nothing is lost, the water that is in the cloud, no
    deposit on the sides above it; over a sill the fine goes on first.
18. Spill over banks: the shares above the bank, no spill without a channel or
    with banks higher than the current, mass balance with all parts.
"""

from __future__ import annotations

import argparse
import hashlib
import math
import os
import subprocess
import sys
import tempfile
import time

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from sedarch._jit import HAVE_NUMBA  # noqa: E402
from sedarch.core.strata import Strata  # noqa: E402
from sedarch.errors import InputError  # noqa: E402
from sedarch.processes import lakes as L  # noqa: E402
from sedarch.processes import turbidity as T  # noqa: E402

failures = 0


def check(ok, text):
    global failures
    failures += not ok
    print(f'  {"ok  " if ok else "FAIL"}   {text}')


def note(text):
    print(f'  note   {text}')


# 1 -----------------------------------------------------------------------

def rates(q, u, k, p, b, held, dbdx, slope, g, share, cd,
          entrain=T.bed_entrainment):
    """dQ, dU, dK and dP of a state"""
    table, share = T._table(g, share)
    dp = np.empty(len(p))
    law = T.rates if entrain is T.bed_entrainment else \
        T._plain(entrain)['rates']
    return law(q, u, k, np.array(p, float), b, held, dbdx, slope, table,
               share, cd, False, dp) + (dp,)


def equilibrium(slope, cd):
    """Ri of a conservative current in equilibrium: Ri S = e_w (1 + Ri/2)
    + c_D"""
    lo, hi = 1e-4, 1.0
    for _ in range(100):
        ri = 0.5 * (lo + hi)
        if ri * slope < T.water_entrainment(ri) * (1 + 0.5 * ri) + cd:
            lo = ri
        else:
            hi = ri
    return ri


def no_exchange():
    cd, slope, u, h = 0.004, 0.05, 1.0, 2.0
    ri = equilibrium(slope, cd)
    p = ri * u ** 3 / (T.R_SUB * T.G)  # sediment flux per width
    grains = T.Grains([1e-12], [1.0])
    s = T.State(u * h, u, cd * u * u / T.ALPHA, [p])
    s2, x = T.develop(s, 2000.0, slope, 1.0, grains, [0.0], cd)
    ew = T.water_entrainment(ri)
    rate = (s2.h - h) / x
    check(abs(rate / ew - 1) < 1e-4,
          f'Ri {ri:.3f}: dh/dx {rate:.6f} against e_w {ew:.6f}')
    check(abs(s2.u / u - 1) < 1e-4 and abs(s2.k / s.k - 1) < 1e-4,
          f'U {s2.u:.6f} (1), K {s2.k:.6f} ({s.k:.6f}) after {x:.0f} m')


# 2 -----------------------------------------------------------------------

def _develop_ignition(most):
    g = T.Grains.of([0.1])
    s = T.State(2.0 * 1.0, 1.0, 0.004 / T.ALPHA, [0.005 * 2.0])
    return T.develop(s, 500.0, 0.05, 1.0, g, [1.0], 0.004, most_step=most)[0]


def step_size():
    share = T.STEP_SHARE
    got = []
    for most, f in ((8.0, 2.0), (4.0, 1.0), (2.0, 0.5), (1.0, 0.25),
                    (0.25, 0.0625)):
        T.STEP_SHARE = share * f
        s = _develop_ignition(most)
        got.append(np.array([s.h, s.u, s.k, s.p[0]]))
    T.STEP_SHARE = share
    ref = got[-1]
    err = [np.abs(v / ref - 1).max() for v in got[:-1]]
    note('largest relative error against steps 8 times shorter, for steps '
         '8, 4, 2, 1 m: ' + ' '.join(f'{e:.1e}' for e in err))
    check(err[1] < 1e-3 and err[3] < err[0] + 1e-12,
          'the default step is within 0.1 % and halving reduces the error')


# 3, 4 --------------------------------------------------------------------

def sphere_fall_speed(d):
    """Settling speed of a sphere, Schiller and Naumann (1933) drag"""
    w = 0.01
    for _ in range(200):
        re = w * d / T.NU
        c = 24 / re * (1 + 0.15 * re ** 0.687)
        w = 0.5 * w + 0.5 * math.sqrt(4 * T.G * T.R_SUB * d / (3 * c))
    return w


def pfp_entrainment(ustar, w, rp):
    """PFP eqs. 22 and 23 (Akiyama and Fukushima 1985)"""
    z = math.sqrt(rp) * ustar / w
    if z > 13.2:
        return 0.3
    return 3e-12 * z ** 10 * (1 - 5 / z) if z > 5 else 0.0


# PFP say the settling speed is that of the drag curve for spheres and do not
# print it. For 0.1 mm it is taken as 1.063 times that of Schiller and
# Naumann, which gives the second row of their table 1; the other rows are
# then predictions
W_PFP = {0.1: 1.063}


def pfp_grains(d_mm):
    d = 1e-3 * d_mm
    return T.Grains([sphere_fall_speed(d) * W_PFP.get(d_mm, 1.0)],
                    [T.particle_reynolds(d)])


def _residual(u, k, g, cd, slope, h, three):
    """The right sides of dU/dx and dK/dx at psi = psi_e"""
    ustar = math.sqrt(cd) * u if three else math.sqrt(T.ALPHA * k)
    c = pfp_entrainment(ustar, g.w[0], g.rp[0]) / T.near_bed_ratio(ustar,
                                                                   g.w[0])
    ri = T.R_SUB * T.G * c * h / (u * u)
    ew = T.water_entrainment(ri)
    du = ri * slope - ew * (1 + 0.5 * ri) - ustar ** 2 / (u * u)
    if three:
        return [du], c, ri
    d = rates(u * h, u, k, [c * u * h], 1.0, 0.0, 0.0, slope, g, [1.0], cd,
              pfp_entrainment)
    return [du, d[2] * h / u ** 2], c, ri


def ignition(g, cd, slope, h, u, k=None):
    """The ignition state near a first guess, by Newton's method"""
    three = k is None
    x = np.log([u] if three else [u, k])

    def f(v):
        e = np.exp(v)
        return np.array(_residual(e[0], None if three else e[1], g, cd,
                                  slope, h, three)[0])
    for _ in range(80):
        r = f(x)
        jac = np.zeros((x.size, x.size))
        for j in range(x.size):
            y = x.copy()
            y[j] += 1e-6
            jac[:, j] = (f(y) - r) / 1e-6
        x += np.clip(np.linalg.solve(jac, -r), -0.05, 0.05)
    e = np.exp(x)
    _, c, ri = _residual(e[0], None if three else e[1], g, cd, slope, h,
                         three)
    return e, c, ri


# PFP table 1, four-equation model: D (mm), c_D*, S, h0, U, C, K
TABLE1 = [(0.1, .004, .025, 2.0, 1.162, 1.14e-2, 2.13e-2),
          (0.1, .004, .05, 0.5, .967, 2.34e-2, 2.40e-2),
          (0.1, .004, .05, 2.0, .874, 4.74e-3, 1.83e-2),
          (0.1, .004, .05, 8.0, .798, 9.80e-4, 1.41e-2),
          (0.1, .004, .1, 2.0, .736, 2.42e-3, 1.64e-2),
          (0.1, .002, .05, 2.0, 1.193, 8.40e-3, 2.02e-2),
          (0.1, .01, .05, 2.0, .613, 2.59e-3, 1.66e-2),
          (0.2, .004, .05, 2.0, 1.834, 1.01e-2, 6.21e-2),
          (0.04, .01, .05, 0.16, .185, 3.26e-3, 2.19e-3)]
# Starting points (U/U_I, psi/psi_I), read from their figures, and whether
# the current ignites (figures 7 and 13)
FIG5 = [('a', 1.3, 0.2, True), ('b', 0.9, 1.7, True),
        ('c', 0.7, 1.2, False), ('d', 1.0, 0.2, False)]
FIG11 = [('a', 1.3, 0.25, True), ('b', 0.8, 1.45, True),
         ('c', 0.7, 1.0, False), ('d', 1.0, 0.25, False)]


def three_rates(y, slope, g, cd):
    """The three-equation model (PFP eqs. 17a-c, u*^2 = c_D U^2) for h, U,
    psi per unit width; also its energy balance (eq. 16), positive where the
    turbulence has the energy"""
    h, u, p = y
    c = p / (u * h)
    ri = T.R_SUB * T.G * c * h / u ** 2
    ustar = math.sqrt(cd) * u
    ew = T.water_entrainment(ri)
    r0 = T.near_bed_ratio(ustar, g.w[0])
    e = pfp_entrainment(ustar, g.w[0], g.rp[0])
    flux = g.w[0] * (e - r0 * c)
    x = 0.5 * T.R_SUB * T.G * h * flux / u ** 3
    n = ri * slope - ew * (1 + 0.5 * ri) - cd - x
    dh = (-ri * slope + ew * (2 - 0.5 * ri) + cd + x) / (1 - ri)
    energy = ustar ** 2 * u + 0.5 * u ** 3 * ew - T.R_SUB * T.G * h * (
        g.w[0] * c + 0.5 * ew * u * c + 0.5 * flux)
    return np.array([dh, u / h * n / (1 - ri), flux]), energy, ri


def three_develop(y, slope, g, cd, length, ds=0.25):
    """(x, y, first x where eq. 16 fails, end by Ri near 1)"""
    x, broke = 0.0, None
    while x < length:
        k1, energy, ri = three_rates(y, slope, g, cd)
        if energy <= 0 and broke is None:
            broke = x
        if ri > 0.95 or y[2] <= 1e-7:
            break
        k2 = three_rates(y + 0.5 * ds * k1, slope, g, cd)[0]
        k3 = three_rates(y + 0.5 * ds * k2, slope, g, cd)[0]
        k4 = three_rates(y + ds * k3, slope, g, cd)[0]
        y = y + ds / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        x += ds
    return x, y, broke


def paper_runs():
    g = pfp_grains(0.1)
    note(f'0.1 mm: w = {g.w[0] * 1000:.2f} mm/s')
    bad = 0
    for d, cd, s, h, u, c, k in TABLE1:
        gr = pfp_grains(d)
        e, got_c, _ = ignition(gr, cd, s, h, u, k)
        err = (e[0] / u - 1, got_c / c - 1, e[1] / k - 1)
        note(f'table 1: {d} mm, c_D* {cd}, S {s}, h0 {h}: U {e[0]:.3f} '
             f'({u}), C {got_c:.2e} ({c:.2e}), K {e[1]:.2e} ({k:.2e})')
        if d == 0.1:
            bad += not (abs(err[0]) < 0.1 and abs(err[1]) < 0.25 and
                        abs(err[2]) < 0.15)
    check(not bad, 'table 1, the 0.1 mm rows: U within 10 %, K within 15 %, '
          'C within 25 %')
    e3, c3, ri3 = ignition(g, 0.004, 0.05, 2.0, 0.652)
    check(abs(e3[0] / 0.652 - 1) < 0.1 and abs(c3 / 2.9e-3 - 1) < 0.25,
          f'table 1, three equations: U {e3[0]:.3f} (0.652), C {c3:.2e} '
          f'(2.90e-03), Ri {ri3:.3f} (0.221)')

    e4, c4, _ = ignition(g, 0.004, 0.05, 2.0, 0.874, 1.83e-2)
    ui, ki = e4
    psii = c4 * ui * 2.0
    for name, fu, fp, ignites in FIG11:
        u = fu * ui
        s = T.State(2.0 * u, u, ki * (u / ui) ** 2, [fp * psii])
        s2, x = T.develop(s, 1000.0, 0.05, 1.0, g, [1.0], 0.004,
                          entrain=pfp_entrainment)
        grew = s2.p[0] > 1.2 * psii and s2.u > ui
        check(grew == ignites and s2.k > 0,
              f'four equations, point ({name}) of fig. 11: at x = {x:.0f} m '
              f'U/U_I {s2.u / ui:.2f}, psi/psi_I {s2.p[0] / psii:.2f}: '
              f'{"accelerates" if grew else "dies down"} (PFP: '
              f'{"accelerates" if ignites else "subsides"})')
    u3, p3 = e3[0], c3 * e3[0] * 2.0
    for name, fu, fp, ignites in FIG5:
        y = np.array([2.0, fu * u3, fp * p3])
        x, y2, _ = three_develop(y, 0.05, g, 0.004, 200.0)
        grew = y2[2] > 1.2 * p3 and y2[1] >= u3 * 0.999
        check(grew == ignites,
              f'three equations, point ({name}) of fig. 5: at x = {x:.0f} m '
              f'U/U_I {y2[1] / u3:.2f}, psi/psi_I {y2[2] / p3:.2f} (PFP: '
              f'{"accelerates" if ignites else "subsides"})')
    # figure 12: from ignition, at x = 1000 m about h/h0 3.5 to 4,
    # psi/psi_I 2.1, U/U_I 1.2
    s = T.State(2.0 * ui, ui, ki, [psii])
    s2, x = T.develop(s, 1000.0, 0.05, 1.0, g, [1.0], 0.004,
                      entrain=pfp_entrainment)
    note(f'from ignition (fig. 12) at 1000 m: h/h0 {s2.h / 2:.2f}, U/U_I '
         f'{s2.u / ui:.2f}, psi/psi_I {s2.p[0] / psii:.2f} (read from the '
         'figure: about 4, 1.2, 2.1)')


def three_or_four():
    g = pfp_grains(0.1)
    e3, c3, _ = ignition(g, 0.004, 0.05, 2.0, 0.652)
    y = np.array([2.0, e3[0], c3 * e3[0] * 2.0])
    x, y2, broke = three_develop(y * np.array([1, 1.001, 1.001]), 0.05, g,
                                 0.004, 1000.0)
    check(broke is not None and broke < 400,
          f'three equations from ignition: eq. 16 fails at x/h0 = '
          f'{(broke or x) / 2:.0f} (PFP fig. 6: about 70), psi/psi_I '
          f'{y2[2] / y[2]:.2f} at x = {x:.0f} m')
    s = T.State(y[1] * 2.0, y[1], 0.004 * y[1] ** 2 / T.ALPHA, [y[2]])
    low = s.k
    for _ in range(100):
        s, gone = T.develop(s, 10.0, 0.05, 1.0, g, [1.0], 0.004,
                            entrain=pfp_entrainment)
        low = min(low, s.k)
    check(low > 0 and s.u > 0,
          f'four equations from the same state over 1000 m: least K '
          f'{low:.2e} m2/s2, U {s.u:.2f} m/s')


# 5 -----------------------------------------------------------------------

# (Z, E) of the density currents in fig. 12 (100 um triangles, 180 um dots),
# read from a rendering of the page
def _axis(px, py):
    return (10 ** ((px - 217) / 297.5), 10 ** (-(py - 84) / 295.5))


DATA = [_axis(*p) for p in (
    (529, 787), (515, 842), (530, 862), (544, 884), (501, 962), (505, 971),
    (440, 786), (421, 825), (436, 832), (415, 885), (436, 936), (404, 945),
    (429, 896))]
TRIANGLES = 6  # the first six points are coal A (100 um)


def entrainment():
    # u*/w for Z, with a particle of Rp = 1 so that Z = u*/w
    raw = np.array([math.log10(T.bed_entrainment(z, 1.0, 1.0) / e)
                    for z, e in DATA])
    # Both coals have Rp below 3.5 (1.24 and 2.98), where the authors say
    # the data agree only partly; their factors on Z (their fig. 13) are
    # 0.86 for coal A and 1.23 for coal B
    moved = np.array([math.log10(T.bed_entrainment(
        z * (0.86 if i < TRIANGLES else 1.23), 1.0, 1.0) / e)
        for i, (z, e) in enumerate(DATA)])
    note(f'{len(DATA)} points as plotted in fig. 12: median of '
         f'|log10(E_model / E_read)| {np.median(np.abs(raw)):.2f}, largest '
         f'{np.abs(raw).max():.2f}')
    check(np.abs(raw).max() < 1.3, 'each within the scatter of the whole '
          'figure (1.3 decades at one Z)')
    check(np.median(np.abs(moved)) < 0.5,
          f'with the factors of fig. 13: median {np.median(np.abs(moved)):.2f}'
          f', largest {np.abs(moved).max():.2f}')
    check(abs(T.bed_entrainment(1e3, 1.0, 1.0) - 0.3) < 1e-6 and
          abs(T.bed_entrainment(5.0, 1.0, 1.0) /
              (1.3e-7 * 3125 / (1 + 1.3e-7 * 3125 / 0.3)) - 1) < 1e-12,
          'eq. 26 itself: 0.3 at large Z, A Z^5 at small Z')


# 6 to 8: on the map ------------------------------------------------------

def _run(h0, nx, ny, dx, diam, base, src, events=3, sea=0.0, layers=1):
    st = T.Settings(nx, ny, dx, diam)
    strata = Strata(nx, ny, base)
    strata.open_layer()
    h = h0.copy()
    sr = T.SourceRun()
    work = T.Work(nx, ny, len(diam))
    T.run_source(h, strata, src, sr, st, events, sea, work, lambda *a: None)
    return h, strata, sr, st


def _source(cell, water, sed, **kw):
    a = dict(duration=21600.0, cd=0.004, spread=5.0, width=200.0,
             thickness=10.0, name='test')
    a.update(kw)
    return T.Source(cell, water, np.array(sed, float), **a)


def _slope_surface(nx, ny, dx, slope, valley=0.0, half=3):
    x = np.arange(nx) * dx
    h = -100.0 - slope * x
    h = np.tile(h, (ny, 1))
    if valley:
        away = np.abs(np.arange(ny) - ny // 2)
        h = h + np.where(away > half, valley, 0.0)[:, None]
    return h.ravel()


def mass_balance():
    nx, ny, dx = 80, 41, 100.0
    base = [0.0, 0.4, 0.6]
    for name, slope, sed in (('steep, eroding', 0.04, [0.0, 6.0, 3.0]),
                             ('gentle, depositing', 0.005, [1.0, 20.0, 9.0])):
        h0 = _slope_surface(nx, ny, dx, slope)
        h, strata, sr, st = _run(h0, nx, ny, dx, [2, 0.25, 0.02], base,
                                 _source(20 * nx + 2, 3000.0, sed), events=20)
        area = dx * dx
        layers = strata.store[:, :strata.count].sum(axis=(0, 1)) * area
        thick = strata.store[:, :strata.count].sum(axis=(1, 2))
        worn = float((thick - (h - h0)).sum()) * area  # basement taken
        rest = layers - (sr.supplied - sr.lost) - worn * np.array(base)
        moved = sr.supplied.sum() + sr.eroded + sr.deposited
        check(np.abs(rest).max() < 1e-9 * moved,
              f'{name}: largest error {np.abs(rest).max() / moved:.1e} of '
              f'{moved:.3g} m3 moved (supplied {sr.supplied.sum():.3g}, '
              f'eroded {sr.eroded:.3g}, lost {sr.lost.sum():.3g}, basement '
              f'{worn:.3g} m3)')


def sorting():
    ny, dx = 41, 100.0
    # a slope to the edge of the grid; a slope that ends on a floor at 5 km
    for name, nx, floor in (('slope', 200, 0), ('slope and floor', 400, 50)):
        h0 = _slope_surface(nx, ny, dx, 0.01)
        if floor:
            z = h0.reshape(ny, nx)
            z[:, floor:] = z[:, [floor]] - 1e-4 * dx * np.arange(nx - floor)
        # entrainment switched off, so that only what the source gives is laid
        keep = T.develop.__defaults__
        T.develop.__defaults__ = (lambda *a: 0.0,) + keep[1:]
        try:
            h, strata, sr, st = _run(h0, nx, ny, dx, [2, 0.25, 0.02],
                                     [1.0, 0, 0],
                                     _source(20 * nx + 2, 3000.0,
                                             [3.0, 6.0, 6.0], mud_rate=0.0),
                                     events=1)
        finally:
            T.develop.__defaults__ = keep
        lay = strata.store[:, 0].reshape(ny, nx, 3).sum(axis=0)  # across
        x = np.arange(nx) * dx
        mean = []  # inf: nothing of it is laid, all leaves the grid
        for i in range(3):
            v = np.maximum(lay[:, i], 0.0)
            mean.append(float((v * x).sum() / v.sum()) if v.sum() > 0
                        else math.inf)
        out = sr.lost / sr.supplied
        note(f'{name}: mean distance of the deposit of 2, 0.25 and 0.02 mm: ' +
             ' '.join(f'{m / 1000:.2f} km' for m in mean) +
             ', part that leaves the grid ' +
             ' '.join(f'{v:.2f}' for v in out))
        check(mean[0] < mean[1] < mean[2] and
              (mean[2] < math.inf or abs(out[2] - 1) < 1e-9),
              'the coarser size is laid first')
        if floor:
            check(out[2] < 0.5, 'most of the mud comes to rest on the floor')


def confinement():
    nx, ny, dx = 100, 61, 100.0
    out = {}
    for name, valley in (('valley 60 m deep, 7 cells wide', 60.0),
                         ('open slope', 0.0)):
        h0 = _slope_surface(nx, ny, dx, 0.015, valley)
        h, strata, sr, st = _run(h0, nx, ny, dx, [0.25, 0.02], [1.0, 0],
                                 _source(30 * nx + 2, 3000.0, [3.0, 6.0]),
                                 events=1)
        dep = strata.store[:, 0].sum(axis=1).reshape(ny, nx)
        col = dep[:, 40:60].sum(axis=1)
        wide = np.flatnonzero(col > 1e-3 * col.max())
        out[name] = (wide.min(), wide.max())
        note(f'{name}: deposit 4 to 6 km downslope in rows {wide.min()} to '
             f'{wide.max()} (source row 30)')
    a = out['valley 60 m deep, 7 cells wide']
    b = out['open slope']
    check(a[0] >= 27 and a[1] <= 33, 'it follows the valley')
    check(b[1] - b[0] > a[1] - a[0] + 4, 'it spreads on the open slope')


# 9 -----------------------------------------------------------------------

RUN = '''title = "turbidity test"
output = "{out}"
[grid]
cellside = 100
nx = 60
ny = 31
[bathymetry]
plane = {{ z0 = -100, slope_x = -0.02, slope_y = 0.0 }}
[sediments]
diameters = [2, 0.25, 0.02]
base_fractions = [0, 0.4, 0.6]
[time]
start = 0
step_duration = 2
step_count = 4
sealevel = 0
[[channel]]
factor = 1
event_period = 0.5
event_duration = 21600
source_thickness = 10
sources = [[300, 1500, 3000, 0, 6, 3]]
[checkpoint]
every = 2
keep = "all"
'''


def _sha(path):
    with open(path, 'rb') as f:
        return hashlib.sha256(f.read()).hexdigest()


def _cli(args, numba=True):
    code = ('import sys\n' +
            ("sys.modules['numba'] = None\n" if not numba else '') +
            f'sys.path.insert(0, {ROOT!r})\nfrom sedarch.cli import main\n'
            f'sys.exit(main({args!r}))\n')
    r = subprocess.run([sys.executable, '-c', code], cwd=ROOT,
                       capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


def repeat():
    with tempfile.TemporaryDirectory(prefix='turb_') as d:
        got = {}
        for name, numba in (('a', True), ('b', True), ('c', False)):
            out = os.path.join(d, f'{name}.gridb')
            run = os.path.join(d, f'{name}.toml')
            with open(run, 'w') as f:
                f.write(RUN.format(out=out))
            code, log = _cli([run], numba)
            if code:
                check(False, log[-800:])
                return
            got[name] = out
        check(_sha(got['a']) == _sha(got['b']), 'the same run twice: the '
              'same bytes')
        check(_sha(got['a']) == _sha(got['c']), 'with and without numba: the '
              'same bytes' if HAVE_NUMBA else 'numba is not installed')
        whole = _sha(got['a'])
        code, log = _cli(['--restart', os.path.join(d, 'a_2.ckpt'),
                          os.path.join(d, 'a.toml')])
        check(code == 0 and _sha(got['a']) == whole,
              'restart after step 2 of 4: the same bytes' +
              ('' if code == 0 else ': ' + log[-500:]))


# 10 ----------------------------------------------------------------------

def navy_fan():
    from sedarch.io.result_file import read_result
    sys.path.insert(0, os.path.join(ROOT, 'examples'))
    try:
        import make_examples as M
    finally:
        sys.path.pop(0)
    areas = M.navy_areas(M.navy_floor()[1])
    for bed, measured in M.NAVY_BEDS.items():
        with tempfile.TemporaryDirectory(prefix='turb_') as d:
            out = os.path.join(d, '13.gridb')
            code, log = _cli(['--set', f'output="{out}"', 'examples/'
                              f'13_basin_floor_lobes/variants/turbidite_{bed}'
                              '.toml'])
            if code:
                check(False, log[-800:])
                return
            res = read_result(out)
            dz = np.asarray(res.layers[-1].surface, float) - \
                np.asarray(res.layers[0].surface, float)
        got = [dz[areas == k].sum() * 250.0 ** 2 / 1e6 for k in range(6)]
        note(f'Turbidite {bed}, 1e6 m3, run (nature: Bowen et al. 1984): ' +
             ', '.join(f'{name} {got[k + 1]:.1f} ({sum(v):.1f})'
                       for k, (name, v) in enumerate(
                           zip(M.NAVY_AREAS, zip(*measured)))) +
             f', off the fan {got[0]:.1f}')


def mud_law():
    stress, rate = 0.7, 7e-5
    at = lambda tau: math.sqrt(tau / T.RHO)  # u* of a bed stress
    below = [T.mud_erosion(at(f * stress), stress, rate)
             for f in (0.0, 0.5, 0.999999)]
    check(below == [0.0] * 3, 'nothing below the threshold stress')
    got = [T.mud_erosion(at(f * stress), stress, rate) for f in (2, 3, 5)]
    unit = rate / T.RHO_S  # m/s of grains at twice the threshold
    check(all(abs(v / (k * unit) - 1) < 1e-12
              for v, k in zip(got, (1, 2, 4))),
          f'linear above it: {got[0]:.4e} m/s at 2 tau_c = M / rho_s')
    check(abs(T.mud_erosion(at(1.4), stress, 2 * rate) / (2 * unit) - 1)
          < 1e-12, 'proportional to M')
    # a mud size takes this law, a sand size that of Garcia and Parker
    g = T.Grains.of([0.25, 0.02])
    none = T.Grains(g.w, g.rp, [False, False])
    k = 4.0 * stress / T.RHO / T.ALPHA  # tau_b = 4 tau_c
    args = (1.0, 1.0, k, [1e-3, 1e-3], 1.0, 0.0, 0.0, 0.01)
    share = [0.4, 0.6]
    a = rates(*args, g, share, 0.004)[3]
    b = rates(*args, g, [0.4, 0.0], 0.004)[3]
    c = rates(*args, none, share, 0.004)[3]
    check(a[0] == c[0] and abs((a[1] - b[1]) / (0.6 * 3 * unit) - 1) < 1e-9,
          'mixed bed: the mud takes its share of the bed, the sand is as '
          'before')
    # settling: D = -k w r0 C, k = 1 - M_l (tau - tau_l) / (rho_s S)
    p = [1e-3, 1e-3]
    miss = []
    for tau, many in ((0.0, 1.0), (0.05, 1.0), (T.LOOSE_STRESS, 1.0),
                      (0.11, 1.0), (0.11, 30.0), (2.0, 1.0)):
        us = at(tau)
        q = [x * many for x in p]
        d = rates(1.0, 1.0, tau / T.RHO / T.ALPHA, q, 1.0, 0.0, 0.0, 0.01, g,
                  [0.0, 0.0], 0.004)[3]
        fall = [w * T.near_bed_ratio(us, w) * c for w, c in zip(g.w, q)]
        again = T.LOOSE_RATE * max(tau - T.LOOSE_STRESS, 0.0) / T.RHO_S
        k = max(0.0, 1.0 - again / fall[1])
        miss.append(max(abs(d[0] / fall[0] + 1), abs(d[1] / fall[1] + k)))
        if tau <= T.LOOSE_STRESS:
            check(k == 1.0 and miss[-1] < 1e-12,
                  f'at {tau:g} Pa all settling mud stays')
    check(max(miss) < 1e-12 and k == 0.0, 'above it the share that stays '
          'falls with the stress to none, more mud leaves more; the sand '
          'settles as before')
    # mass balance and the effect of tau_c and M on the map
    nx, ny, dx = 80, 41, 100.0
    base = [0.0, 0.4, 0.6]
    h0 = _slope_surface(nx, ny, dx, 0.04)
    worst, out = 0.0, {}
    for name, ts, ms in (('base', 1, 1), ('tau_c / 2', 0.5, 1),
                         ('tau_c x 2', 2, 1), ('M / 2', 1, 0.5),
                         ('M x 2', 1, 2)):
        src = _source(20 * nx + 2, 3000.0, [0.0, 6.0, 3.0],
                      mud_stress=stress * ts, mud_rate=rate * ms)
        h, strata, sr, st = _run(h0, nx, ny, dx, [2, 0.25, 0.02], base, src,
                                 events=20)
        area = dx * dx
        layers = strata.store[:, :strata.count].sum(axis=(0, 1)) * area
        thick = strata.store[:, :strata.count].sum(axis=(1, 2))
        worn = float((thick - (h - h0)).sum()) * area
        rest = layers - (sr.supplied - sr.lost) - worn * np.array(base)
        moved = sr.supplied.sum() + sr.eroded + sr.deposited
        worst = max(worst, np.abs(rest).max() / moved)
        out[name] = (sr.eroded, sr.supplied.sum())
    note('eroded over supplied on a slope of 0.04: ' + ', '.join(
        f'{n} {e / s:.3g}' for n, (e, s) in out.items()))
    check(worst < 1e-9, f'mass balance in all five: largest error {worst:.1e}')


# 12 to 15: water depth ----------------------------------------------------

def thickness():
    src = _source(0, 1.0e4, [0.0, 300.0, 200.0], width=100.0, thickness=None)
    asked = T.source_state(src, 1.0e9, 1.0e4)[0]
    start = T.source_state(src, asked.h / 3.0, 1.0e4)[0]
    check(abs(start.h / (asked.h / 3.0) - 1) < 1e-12 and
          abs(start.q / asked.q - 1) < 1e-12 and start.p == asked.p and
          abs(start.ri / asked.ri - 1) < 1e-9 and
          abs(start.b / (100.0 * 3.0 ** 1.5) - 1) < 1e-9,
          f'inflow {asked.h:.3g} m thick in {asked.h / 3:.3g} m of water: '
          f'{start.h:.3g} m thick, {start.b:.4g} m wide, same discharges, Ri '
          f'{start.ri:.3f}')
    check(T.source_state(src, asked.h * 1.001, 1.0e4)[0].b == 100.0,
          'an inflow that fits is left as it is')
    check(T.source_state(src, asked.h / 100.0, 1.0e4)[0] is None,
          'refused where it would be wider than the grid')
    nx, ny, dx = 40, 21, 100.0
    h0 = _slope_surface(nx, ny, dx, 0.01)  # -100 m and deeper
    big = _source(10 * nx + 2, 1.0e7, [0.25, 0.25, 0.25], width=100.0,
                  thickness=None, where='run.toml:12')
    try:
        _run(h0, nx, ny, dx, [2, 0.25, 0.02], [0, 0.4, 0.6], big)
        text = ''
    except InputError as e:
        text = str(e)
    check(text.startswith('run.toml:12: [channel] sources'),
          'a first current that cannot fit stops the run: ' + text[:150])
    # along a reach on which the water gets shallower
    g = T.Grains.of([0.25, 0.02])
    s = T.inflow(2000.0, [20.0, 30.0], 200.0, 8.0, 0.004)
    over = []
    got = []
    for most in (8.0, 4.0, 2.0, 1.0):
        v = s
        for k in range(20):  # 2000 m up a slope of 0.003, from 12 m
            v, x = T.develop(v, 100.0, -0.003, v.b, g, [0.5, 0.5], 0.004,
                             most_step=most, water=12.0 - 0.3 * k,
                             widest=1.0e5)
            over.append(v.h - (12.0 - 0.3 * (k + 1)))
        got.append(np.array([v.h, v.u, v.b, v.p[0], v.p[1]]))
    check(max(over) <= 1e-9, f'up the slope never thicker than the water '
          f'(end {got[-1][0]:.3f} m in 6 m, {got[-1][2]:.0f} m wide)')
    err = [np.abs(v / got[-1] - 1).max() for v in got[:-1]]
    note('largest relative difference from 1 m steps, for steps of 8, 4, '
         '2 m: ' + ' '.join(f'{e:.1e}' for e in err))
    check(max(err) < 3e-2, 'halving the step changes it by less than 3 % (the '
          'spread is from where the jump at Ri near 1 is left)')
    # a full column, slowing down (much friction, little sediment)
    full = T.State(10.0 * 1.0 * 200.0, 1.0, 0.2, [0.05, 0.05], 200.0)
    v, x = T.develop(full, 100.0, -0.001, 200.0, g, [0.0, 0.0], 0.004,
                     water=10.0, widest=1.0e5)
    check(v.q == full.q, 'where it fills the water it takes up no water')
    v, x = T.develop(full, 100.0, -0.1, 200.0, g, [0.0, 0.0], 0.004,
                     water=10.0, widest=1.0e5)
    check(x < 100.0, f'it ends at ground at the sea surface ({x:.0f} m of '
          '100)')


def _watched(h0, nx, ny, dx, diam, base, src, events, sea=0.0):
    """_run, noting after each reach how much the current is thicker than
    the water and the greatest run-up of any current"""
    keep = T.develop
    seen = {'over': -math.inf, 'run_up': 0.0, 'wide': 0.0, 'h': 0.0}

    def develop(state, length, slope, *a, **kw):
        s, x = keep(state, length, slope, *a, **kw)
        seen['over'] = max(seen['over'], s.h - (kw['water'] + slope * x))
        seen['run_up'] = max(seen['run_up'], T.run_up(state), T.run_up(s))
        seen['wide'] = max(seen['wide'], s.b)
        seen['h'] = max(seen['h'], state.h, s.h)
        return s, x
    T.develop = develop
    try:
        out = _run(h0, nx, ny, dx, diam, base, src, events, sea)
    finally:
        T.develop = keep
    return out + (seen,)


def _balance(h0, h, strata, sr, base, dx):
    area = dx * dx
    layers = strata.store[:, :strata.count].sum(axis=(0, 1)) * area
    thick = strata.store[:, :strata.count].sum(axis=(1, 2))
    worn = float((thick - (h - h0)).sum()) * area
    rest = layers - (sr.supplied - sr.lost) - worn * np.array(base)
    return np.abs(rest).max() / (sr.supplied.sum() + sr.eroded + sr.deposited)


def hollow_depth(h, nx, ny):
    """Depth of the deepest closed hollow of a surface (m)"""
    return float((L.priority_flood(h, nx, ny, -1.0e30) - h).max())


def shallow():
    nx, ny, dx = 80, 41, 100.0
    base = [0.0, 0.4, 0.6]
    h0 = _slope_surface(nx, ny, dx, 0.002) + 86.4  # 14 m of water at it
    src = _source(20 * nx + 2, 1.0e4, [0.0, 300.0, 226.0], width=100.0,
                  thickness=None, duration=6000.0)
    asked = T.source_state(src, 1.0e9, 8000.0)[0]
    h, strata, sr, st, seen = _watched(h0, nx, ny, dx, [2, 0.25, 0.02], base,
                                       src, 6)
    err = _balance(h0, h, strata, sr, base, dx)
    note(f'inflow as asked {asked.h:.1f} m thick in 14 m of water; '
         f'{sr.events:g} events in {sr.parts} parts, {sr.paths} paths, eroded '
         f'{sr.eroded:.3g} m3, lowest cut {(h0 - h).max():.1f} m, hollow '
         f'{hollow_depth(h, nx, ny):.1f} m')
    check(seen['over'] <= 1e-9, 'never thicker than the water over it '
          f'(greatest excess {seen["over"]:.1e} m, thickest {seen["h"]:.1f} '
          'm)')
    check(seen['wide'] <= nx * dx + 1e-6, f'widest current '
          f'{seen["wide"]:.0f} m on a grid of {nx * dx:.0f} m')
    check(err < 1e-9, 'mass balance of each sediment: largest error '
          f'{err:.1e}')
    check(seen['over'] > -1e-6, 'the current did fill the water column '
          'somewhere')
    # from (2, 2) to (3, 3) beside ground at (3, 2) above the current
    flat = np.zeros(36)
    for high in ((15,), (20,), (15, 20)):
        z = flat.copy()
        z[list(high)] = 9.0
        cells, weights, _ = T.footprint(z, 6, 6, 14, 21, dx, 100.0, 5.0)
        check(not set(high) & set(cells.tolist()) and
              abs(weights.sum() - 1) < 1e-12,
              f'{len(high)} of the 2 cells beside a diagonal step above the '
              'current: not under it')
    # a bed changed by 1e-6 m, under 13.6, 8 and 4 m of water at the coast
    six = h
    for up, seed in ((86.4, 1), (92.0, 11), (96.0, 0)):
        h1 = h0 - 86.4 + up + 1e-6 * \
            np.random.default_rng(seed).standard_normal(h0.size)
        h, strata, sr, st = _run(h1, nx, ny, dx, [2, 0.25, 0.02], base, src,
                                 6)
        err = _balance(h1, h, strata, sr, base, dx)
        check(h.max() <= 1e-9, f'{100 - up:.1f} m of water at the coast: the '
              f'highest bed is {h.max():+.2f} m from the sea surface')
        check(err < 1e-9, f'and the mass balance {err:.1e}')
    move = []
    keep = T.BED_SHARE
    try:
        for share in (keep, keep / 2, keep / 4):
            T.BED_SHARE = share
            h = _run(h0, nx, ny, dx, [2, 0.25, 0.02], base, src, 1)[0]
            move.append(np.abs(h - h0).sum())
    finally:
        T.BED_SHARE = keep
    check(abs(move[0] / move[2] - 1) < 0.05 and
          abs(move[1] / move[2] - 1) < 0.05,
          f'one event in finer parts: the volume of the bed change differs by '
          f'{100 * (move[0] / move[2] - 1):+.1f} and '
          f'{100 * (move[1] / move[2] - 1):+.1f} % from that of parts 4 times '
          'smaller (less than 5 %)')
    # six events: their size without division; with it the way a current
    # divides turns on small differences, as a change of the bed of 1e-6 m
    # shows
    whole = T.BRANCH_SHARE
    move = []
    try:
        T.BRANCH_SHARE = 1.0
        for share in (keep, keep / 2):
            T.BED_SHARE = share
            h = _run(h0, nx, ny, dx, [2, 0.25, 0.02], base, src, 6)[0]
            move.append(np.abs(h - h0).sum())
        T.BRANCH_SHARE = whole
        half = _run(h0, nx, ny, dx, [2, 0.25, 0.02], base, src, 6)[0]
    finally:
        T.BED_SHARE, T.BRANCH_SHARE = keep, whole
    check(abs(move[1] / move[0] - 1) < 0.05,
          'six events in parts half as large, no division: the volume of the '
          f'bed change differs by {100 * (move[1] / move[0] - 1):+.1f} % '
          '(less than 5 %)')
    size = np.abs(six - h0).sum()
    other = []
    for seed in (1, 2):
        h1 = h0 + 1e-6 * np.random.default_rng(seed).standard_normal(h0.size)
        h = _run(h1, nx, ny, dx, [2, 0.25, 0.02], base, src, 6)[0]
        other.append(100 * (np.abs(h - h1).sum() / size - 1))
    note('with division (no limit): parts half as large '
         f'{100 * (np.abs(half - h0).sum() / size - 1):+.1f} %, a starting '
         f'bed changed by 1e-6 m {other[0]:+.1f} and {other[1]:+.1f} %')


def pits():
    nx, ny, dx = 80, 41, 100.0
    base = [0.0, 0.4, 0.6]
    ok = T.State(10.0 * 2.0 * 100.0, 2.0, 0.04, [20.0], 100.0)
    want = ok.u ** 2 / (2 * T.R_SUB * T.G * ok.p[0] / ok.q) + ok.h / 2
    check(abs(T.run_up(ok) / want - 1) < 1e-12,
          f'run-up U^2 / 2g\' + h / 2 = {want:.2f} m')
    # a ridge across a fixed path: the current ends before it
    ridge = _slope_surface(nx, ny, dx, 0.01).reshape(ny, nx).copy() - 300.0
    ridge[:, 30] += 250.0
    ridge = ridge.ravel()
    st = T.Settings(nx, ny, dx, [2, 0.25, 0.02])
    strata = Strata(nx, ny, base)
    strata.open_layer()
    src = _source(20 * nx + 2, 3000.0, [0.0, 60.0, 30.0])
    sr = T.SourceRun(path=[20 * nx + i for i in range(2, nx)], edge=True)
    start = T.source_state(src, float(-ridge[src.cell]), nx * dx)[0]
    out = T._integrate(ridge.copy(), strata, src, sr, st, 0.0, 1.0,
                       T.Work(nx, ny, 3), False, start)
    check(out['reach'] == 2700.0, f'a ridge 250 m high at 2800 m: the current '
          f'ran {out["reach"]:.0f} m along the path and ended before it')
    # the source cell 100 m below its surroundings, the path kept as taken
    # before: the current cannot leave, so it takes nothing from the bed
    hole = _slope_surface(nx, ny, dx, 0.04).copy() - 300.0
    hole[src.cell] -= 100.0
    out = T._integrate(hole.copy(), strata, src, sr, st, 0.0, 1.0,
                       T.Work(nx, ny, 3), False, start)
    check(out['reach'] == 0.0 and out['eroded'] == 0.0 and
          out['deposited'] == 0.0, 'a source in a hollow 100 m deep on a '
          'path taken before it was there: the current goes nowhere')
    # a hollow 200 m deep across the way of a current 10 m thick
    plain = _slope_surface(nx, ny, dx, 0.01) - 300.0
    h0 = plain.reshape(ny, nx).copy()
    h0[14:27, 20:30] -= 200.0
    h0 = h0.ravel()
    src = _source(20 * nx + 2, 3000.0, [0.0, 60.0, 30.0])
    h, strata, sr, st, seen = _watched(h0, nx, ny, dx, [2, 0.25, 0.02], base,
                                       src, 10)
    first = T.steepest_path(h0, nx, ny, src.cell, 10.0,
                            T.Work(nx, ny, 3))[0]
    sand = strata.store[:, 0, 1].reshape(ny, nx)  # 0.25 mm
    total = (h - h0).reshape(ny, nx)
    check(first[-1] % nx in range(20, 30), 'a hollow 200 m deep across the '
          'way: the path ends in it')
    note(f'of all that was laid, '
         f'{100 * total[14:27, 20:30].sum() / total[total > 0].sum():.0f} % '
         f'is in the hollow (sand: '
         f'{100 * sand[14:27, 20:30].sum() / sand.sum():.0f} %); mud settles '
         'in the standing water up to its lip and beyond (processes/lakes.py)')
    a, b = hollow_depth(h0, nx, ny), hollow_depth(h, nx, ny)
    check(b < a and _balance(h0, h, strata, sr, base, dx) < 1e-9,
          f'it fills: {a:.1f} m deep before, {b:.1f} m after')
    # strong eroding currents on a steep loose slope, many events
    h0 = _slope_surface(nx, ny, dx, 0.04) - 200.0
    src = _source(20 * nx + 2, 1.0e4, [0.0, 300.0, 226.0], thickness=None,
                  width=200.0, duration=6000.0)
    worst, bound = 0.0, 0.0
    h = h0.copy()
    st = T.Settings(nx, ny, dx, [2, 0.25, 0.02])
    strata = Strata(nx, ny, base)
    strata.open_layer()
    sr, work = T.SourceRun(), T.Work(nx, ny, 3)
    for _ in range(20):
        T.run_source(h, strata, src, sr, st, 2, 0.0, work, lambda *a: None)
        worst = max(worst, hollow_depth(h, nx, ny))
    h2, s2, sr2, st2, seen = _watched(h0, nx, ny, dx, [2, 0.25, 0.02], base,
                                      src, 40)
    start = T.source_state(src, float(-h0[src.cell]), nx * dx)[0]
    bound = seen['run_up'] + T.BED_SHARE * seen['h']
    note(f'40 events: lowest cut {(h0 - h).max():.1f} m, eroded '
         f'{sr.eroded:.3g} m3 against {sr.supplied.sum():.3g} supplied; '
         f'inflow {start.h:.1f} m thick, run-up {T.run_up(start):.1f} m')
    check(worst <= bound and worst < -h0[src.cell],
          f'deepest closed hollow {worst:.1f} m (bound: greatest run-up and '
          f'one part, {bound:.0f} m; water at the source '
          f'{-h0[src.cell]:.0f} m)')


def shallow_bytes():
    with tempfile.TemporaryDirectory(prefix='turb_') as d:
        text = RUN.replace('z0 = -100', 'z0 = -2').replace(
            'step_count = 4', 'step_count = 1')
        got = {}
        for name, numba in (('a', True), ('c', False)):
            out = os.path.join(d, f'{name}.gridb')
            run = os.path.join(d, f'{name}.toml')
            with open(run, 'w') as f:
                f.write(text.format(out=out))
            code, log = _cli([run], numba)
            if code or 'widened from' not in log:
                check(False, log[-800:])
                return
            got[name] = out
        check(_sha(got['a']) == _sha(got['c']), 'one step, inflow widened, '
              'with and without numba: the same bytes')
        run = os.path.join(d, 'big.toml')
        with open(run, 'w') as f:
            f.write(text.format(out=os.path.join(d, 'big.gridb')).replace(
                '3000, 0, 6, 3]', '1e7, 0, 6, 3]').replace(
                'source_thickness = 10\n', ''))
        code, log = _cli([run])
        line = [x for x in log.splitlines() if x.startswith('ERROR')]
        check(code != 0 and line and 'big.toml:' in line[0] and
              '[channel] sources' in line[0], 'command line: ' +
              (line[0][-200:] if line else log[-300:]))


def _plan(h0, nx, ny, dx, diam, src, base, sea=0.0):
    """The currents of one event on a bed, without changing it"""
    st = T.Settings(nx, ny, dx, diam)
    strata = Strata(nx, ny, base)
    strata.open_layer()
    work = T.Work(nx, ny, len(diam))
    start = T.source_state(src, sea - float(h0[src.cell]), nx * dx)[0]
    path, edge = T.steepest_path(h0, nx, ny, src.cell, start.h, work)
    sr = T.SourceRun(path=path, edge=edge)
    out = T._integrate(h0.copy(), strata, src, sr, st, sea, 1.0, work, False,
                       start)
    return out, st


def slow_slope():
    """A subcritical current on a constant slope: friction and entrainment
    balance the weight, Ri S = u*^2 / U^2 + e_w (1 + Ri / 2)"""
    nx, ny, dx = 200, 9, 200.0
    slope = 0.002
    h0 = _slope_surface(nx, ny, dx, slope, 500.0, 2) - 1000.0
    # water at rest: the top stays level, whatever the bed and the width do
    worst = 0.0
    for fall in (-8.0, 3.0, 15.0):
        got = T.subcritical_step((1.0, 0.01, 500.0, 0.0), (1.0, 0.01, 500.0,
                                 0.0), 40.0, dx, fall)
        worst = max(worst, abs(got - (40.0 - fall)))
    check(worst < 1e-3, f'a level pond stays level within {worst:.1e} m')
    clear = [((1e3, 0.0, 500.0, 40.0),) * 2 + (0.004, 1.0, c)
             for c in (5, 6, 7)]
    check(T.subcritical_profile(clear, np.zeros(9) - 100.0, dx, 9, 0.0, 40.0)
          == [1.0] * 3, 'a current that has laid down all it held has no '
          'weight: no thickness is asked of it')
    # a mud so fine that it does not settle, no erosion
    src = _source(4 * nx + 1, 2.0e4, [20.0], width=1000.0, thickness=40.0,
                  mud_rate=0.0, spread=0.0)
    out, st = _plan(h0, nx, ny, dx, [0.0002], src, [1.0])
    cur = out['plan'][0]
    mid = len(cur.path) // 2
    ri = cur.rich[mid]
    ew = T.water_entrainment(ri)
    want = src.cd + ew * (1.0 + 0.5 * ri)
    check(ri > 1.5 and abs(ri * slope / want - 1) < 0.02,
          f'slope {slope}: Ri {ri:.3f}, weight {ri * slope:.5f} against '
          f'friction and entrainment {want:.5f}')
    s = cur.last
    grown = s.q / src.water
    check(1.0 < grown < 2.5, f'over {(nx - 2) * dx / 1000:.0f} km it takes up '
          f'water to {grown:.2f} times the inflow')


def closed_basin():
    nx, ny, dx = 60, 41, 200.0
    x = np.arange(nx) * dx
    y = (np.arange(ny) - ny // 2) * dx
    # a slope of 0.02 into a flat basin 3 km by 7 km with steep sides
    h = np.maximum(-1000.0 - 0.02 * np.minimum(x, 6000.0)[None, :],
                   -1120.0) * np.ones((ny, 1))
    h[:, x > 9000.0] = -400.0
    h[np.abs(y) > 3500.0] = -400.0
    h0 = h.ravel()
    area = 0.0
    q, seconds = 1.0e4, 2.0e4
    diam = [0.2, 0.03, 0.004]
    src = _source((ny // 2) * nx + 2, q, [2.0, 6.0, 12.0], width=400.0,
                  thickness=20.0, duration=seconds)
    out, st = _plan(h0, nx, ny, dx, diam, src, [0, 0.0, 1.0])
    ends = [x for x in out['plan'] if isinstance(x, T.Current) and
            x.ending == 'pond']
    pond = ends[-1].pond
    check(out['lost'].sum() == 0 and pond is not None,
          'nothing leaves a closed basin')
    cells = np.sort(h0)
    fine = pond.level[2]
    volume = float(np.maximum(fine - h0, 0.0).sum()) * dx * dx
    w = st.grains.w
    # the area grows as it fills: water in less what settles out of the cloud
    worst = [w[2] * float((h0 < fine).sum()) * dx * dx * seconds, 0.0]
    came = pond.q * pond.filling
    check(came - worst[0] - 1.0 <= volume <= came * (1 + 1e-9),
          f'the cloud of clay holds {volume / came:.4f} of the water that '
          'came in, the rest has left through its top')
    # so long that the settling of the silt takes up the whole inflow
    wide = float((h0 <= h0.min() + 1e-9).sum()) * dx * dx
    check(w[0] * wide > pond.q and pond.level[0] <= h0.min() + 1e-9,
          f'sand: w A {w[0] * wide:.3g} m3/s is more than the {pond.q:.3g} '
          'that come in: its cloud does not rise')
    h, strata, sr, st = _run(h0, nx, ny, dx, diam, [0, 0, 1.0], src, events=5)
    err = _balance(h0, h, strata, sr, [0, 0, 1.0], dx)
    up = np.flatnonzero((h - h0 > 1e-6) & (h0 > fine + T.critical_thickness(
        pond.q, 20.0, 400.0) + 50.0) & (h0 > -900.0))
    check(err < 1e-9 and sr.lost.sum() == 0, 'five events: mass balance of '
          f'each sediment {err:.1e}, lost {sr.lost.sum():.3g} m3')
    check(up.size == 0, 'no deposit on the sides above the cloud')
    # a sill 10 m above the floor: what the basin does not hold goes over it
    h = h0.reshape(ny, nx).copy()
    h[ny // 2 - 2:ny // 2 + 3, x > 9000.0] = -1110.0 - \
        0.02 * (x[x > 9000.0] - 9000.0)
    h1 = h.ravel()
    h, strata, sr, st = _run(h1, nx, ny, dx, diam, [0, 0, 1.0],
                             _source(src.cell, q, [2.0, 6.0, 12.0],
                                     width=400.0, thickness=20.0,
                                     duration=2.0e5), events=3)
    err = _balance(h1, h, strata, sr, [0, 0, 1.0], dx)
    share = sr.lost / sr.supplied
    check(err < 1e-9 and share[0] < share[1] < share[2],
          f'over a sill 10 m high: {share[0]:.3f} of the sand, {share[1]:.3f} '
          f'of the silt and {share[2]:.3f} of the clay go on; mass balance '
          f'{err:.1e}')


def over_banks():
    # shares above a height, Rouse
    check(abs(T.share_above(6.0, 10.0, 0.0, 0.05) - 0.4) < 1e-12,
          'grains that do not settle leave with their share of the water')
    a = [T.share_above(6.0, 10.0, w, 0.05) for w in (1e-4, 1e-3, 1e-2, 1e-1)]
    check(a[0] > a[1] > a[2] > a[3] and a[3] < 1e-2, 'the coarser, the less '
          'of it above the bank: ' + ' '.join(f'{x:.3f}' for x in a))
    p = 0.02 / (0.41 * 0.05)  # against a fine sum of the profile
    y = (np.arange(400000) + 0.5) / 400000
    c = np.where(y < 0.05, 1.0, ((1 - y) / y * 0.05 / 0.95) ** p)
    want = c[y > 0.6].sum() / c.sum()
    check(abs(T.share_above(6.0, 10.0, 0.02, 0.05) / want - 1) < 1e-3,
          'the integral of the profile')
    # a channel with a bend of 90 degrees
    nx, ny, dx = 80, 80, 100.0
    x = np.arange(nx)[None, :] * dx
    y = np.arange(ny)[:, None] * dx
    diam, base = [0.1, 0.005], [0.0, 1.0]

    def floor(deep, bend):
        h = -500.0 - 0.01 * (x + y)
        way = np.abs(y - 4000.0) < 250.0
        if bend:
            way = (way & (x <= 4200.0)) | \
                ((np.abs(x - 4000.0) < 250.0) & (y >= 3800.0))
        return (h - np.where(way, deep, 0.0)).ravel()

    def go(deep, bend, share=T.BRANCH_SHARE):
        keep, T.BRANCH_SHARE = T.BRANCH_SHARE, share
        try:
            src = _source(40 * nx + 2, 6000.0, [3.0, 9.0], width=500.0,
                          thickness=12.0)
            h0 = floor(deep, bend)
            return _plan(h0, nx, ny, dx, diam, src, base)[0], h0, src
        finally:
            T.BRANCH_SHARE = keep
    left = {}
    for name, deep, bend in (('banks higher than the current', 60.0, True),
                             ('no channel', 0.0, False),
                             ('straight, banks 8 m', 8.0, False),
                             ('bend, banks 8 m', 8.0, True)):
        out, h0, src = go(deep, bend)
        cur = out['plan'][0]
        left[name] = sum(float(c.child.start.p[1]) for v in cur.cuts.values()
                         for c in v) / src.sediment[1]
        if deep in (60.0, 0.0):
            whole = go(deep, bend, 1.0)[0]
            check(not cur.cuts and whole['reach'] == out['reach'] and
                  whole['plan'][0].last.p == cur.last.p,
                  f'{name}: it does not divide, the same current as without '
                  'the rule')
    a, b = left['straight, banks 8 m'], left['bend, banks 8 m']
    note(f'clay that leaves the channel over 5 to 8 km: {a:.2f} on the '
         f'straight course, {b:.2f} with the bend')
    check(b > 0, 'over banks lower than the current it divides')
    h0 = floor(8.0, True)
    h, strata, sr, st = _run(h0, nx, ny, dx, diam, base,
                             _source(40 * nx + 2, 6000.0, [3.0, 9.0],
                                     width=500.0, thickness=12.0), events=6)
    err = _balance(h0, h, strata, sr, base, dx)
    check(err < 1e-9, f'mass balance with all its parts: {err:.1e}')


TESTS = [('No sediment exchange: dh/dx = e_w', no_exchange),
         ('Distance step', step_size),
         ('PFP table 1 and figures 5 and 11', paper_runs),
         ('Three against four equations', three_or_four),
         ('Entrainment (Garcia and Parker 1993, fig. 12)', entrainment),
         ('Mass balance on the map', mass_balance),
         ('Sorting', sorting),
         ('Confined and unconfined', confinement),
         ('Same run, restart, numba', repeat),
         ('Example 13 against Navy Fan', navy_fan),
         ('Erosion of mud (Partheniades)', mud_law),
         ('Thickness and water depth', thickness),
         ('Strong source over shallow water', shallow),
         ('Pits and run-up', pits),
         ('Shallow source: numba, command line', shallow_bytes),
         ('Subcritical current on a constant slope', slow_slope),
         ('Closed basin', closed_basin),
         ('Spill over banks', over_banks)]


def main():
    p = argparse.ArgumentParser(description='Benchmarks of the turbidity '
                                'currents')
    p.add_argument('--only', default='')
    a = p.parse_args()
    print(f'{"with" if HAVE_NUMBA else "without"} numba')
    only = [int(x) for x in a.only.split(',') if x]
    for k, (name, fn) in enumerate(TESTS, 1):
        if not only or k in only:
            print(f'{k}. {name}')
            t0 = time.time()
            fn()
            print(f'     ({time.time() - t0:.1f} s)')
    print(f'\n{failures} failure(s)' if failures else '\nAll passed')
    return 1 if failures else 0


if __name__ == '__main__':
    sys.exit(main())
