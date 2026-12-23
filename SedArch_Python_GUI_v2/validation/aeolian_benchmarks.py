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
"""Benchmarks of the aeolian transport of paleoEnvironment.

  python3 validation/aeolian_benchmarks.py

1. Fluid threshold of Shao and Lu (2000): its minimum lies at
   D = sqrt(gamma / (rho_p g)), about 80 to 140 microns for the cohesion
   range of Kok et al. (2012) (1.65e-4 to 5e-4 N/m; the review puts the
   minimum near 75-100 microns), and the impact threshold of 150-250
   micron sand is about 0.2 m/s (Kok et al. 2012, Table 2.3; Bagnold).
2. The coefficient of the Duran et al. (2011) flux, C = L g / (dv u*it)
   from L = 0.1 m, dv = 1 m/s and u*it = 0.2 m/s, is about 5 (Kok et al.
   2012, eq. 2.34).
3. A sand plain with the wind along x: every cell carries the saturated
   flux Q T, only the upwind column loses sand (Q T per width), the sand
   is laid in the first wet column, nothing is lost.
4. The same plain with a wind at 30 degrees: the flux splits over the two
   downwind faces, the interior neither gains nor loses, and the sand is
   conserved.
5. Selective transport: of a coarse grain the wind cannot lift and a fine
   one it can, only the fine one moves (a lag stays behind).
6. Dust from a line source falls off downwind as exp(-x/L); the grid form
   is (1 - k)^n with k = 1 - exp(-dx/L), so it is exact at the cells, also
   for a wind at 45 degrees (dx along the wind; to 1e-6 there, as the
   diagonal line source has ends).
7. Tsoar and Pye (1987): a 20 micron grain in a 15 m/s wind with eps =
   1 m2/s goes L = U 2 eps / w^2, about 30 km (their Fig. 3).
8. The drift potential of the Peruvian barchan field (1034 vector units,
   Kok et al. 2012, Fig. 3.4) is a 15 m/s wind (at 10 m) blowing about 7
   % of the time.
9. The slab model of Werner (1995) on a periodic grid (three slabs per
   cell on average, slab aspect 1/3, jump 5, 0.6 / 0.4, shadow 15
   degrees, repose 30 degrees, i.e. steps of at most 2 slabs): the sand is
   conserved, no step between sand cells is above the repose step, and
   the random cover gathers into dunes (the relief at least doubles and
   the highest dune is over four times the mean cover).
10. Fetch effect on a beach (Bauer and Davidson-Arnott 2003, eq. 2a):
   with critical_fetch Fc the flux out of a dry cell at a fetch F from
   the water edge is sin(pi/2 F/Fc) of the saturated flux, F measured
   along the wind (100 / cos 45 m per column for a wind at 45 degrees to
   a straight shore, on every row, the grid edges included).
"""

from __future__ import annotations

import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                '..'))

from sedarch.paleoEnvironment import aeolian as ae  # noqa: E402

RHO_A, RHO_P, GAMMA = 1.2, 2650.0, 2.9e-4


def threshold():
    out = []
    for gam in (1.65e-4, 2.9e-4, 5e-4):
        d = np.geomspace(5e-6, 2e-3, 20001)
        u = [ae.fluid_threshold(x, RHO_P, RHO_A, gam) for x in d]
        dn = d[int(np.argmin(u))]
        da = math.sqrt(gam / (RHO_P * 9.81))
        out.append((gam, dn, da))
    uit = [0.8 * ae.fluid_threshold(x, RHO_P, RHO_A, GAMMA)
           for x in (150e-6, 250e-6)]
    return out, uit


def plain(nx, ny, angle, sand=(1.0,), diam=(2.5e-4,), wet_from=None,
          speed=15.0, share=1e-5, wet_to=None, fetch=0.0):
    """A flat loose plain, 10 m of sediment of the given classes, wind
    blowing toward angle degrees from +x; returns (eroded, laid, gone,
    out, Q per class, conv)"""
    nsed = len(sand)
    n = nx * ny
    sed = np.zeros((n, 2, nsed))  # the second layer is laid in the run
    sed[:, 0, :] = np.array(sand) * 10.0
    rock = np.tile(np.array(sand, float) / sum(sand), (n, 1))
    dry = np.ones(n, np.bool_)
    if wet_from is not None:
        for c in range(n):
            if c % nx >= wet_from:
                dry[c] = False
    if wet_to is not None:
        for c in range(n):
            if c % nx < wet_to:
                dry[c] = False
    above = np.full(n, 1e30)
    a = math.radians(angle)
    ex, ey = math.cos(a), math.sin(a)
    sx = 1 if ex > 1e-12 else (-1 if ex < -1e-12 else 0)
    sy = 1 if ey > 1e-12 else (-1 if ey < -1e-12 else 0)
    ax = abs(ex) if sx else 0.0
    ay = abs(ey) if sy else 0.0
    wx, wy = ax / (ax + ay), ay / (ax + ay)
    order = ae._order(nx, ny, sx, sy)
    cs = 100.0
    T = share * 1.0 * ae.SECONDS_PER_KA
    conv = cs * (ax + ay) * T / (1600.0 * cs * cs)
    diam = np.array(diam)
    uft = np.array([ae.fluid_threshold(d, RHO_P, RHO_A, GAMMA)
                    for d in diam])
    uit = 0.8 * uft
    fo = np.zeros(n)
    ero = np.zeros(n)
    lay = np.zeros(n)
    room = np.where(dry, 0.0, 1e30)
    ff = (ae._fetch_factor(dry, order, nx, ny, sx, sy, cs, ax, ay, wx, wy,
                           fetch) if fetch > 0 else np.ones(n))
    gone = ae._route_sand(sed, 2, rock, nx, ny, order, sx, sy, wx, wy, dry,
                          room,
                          above, 1e30, False, np.ones(nsed, np.bool_), diam,
                          uft, uit, 0, 5.0, RHO_A, speed, 10.0, 1.0, conv,
                          ff, fo, ero, lay)
    return (ero.reshape(ny, nx), lay.reshape(ny, nx), gone,
            fo.reshape(ny, nx), sed, conv, uft)


def axis_plain():
    nx, ny = 30, 8
    ero, lay, gone, fo, sed, conv, uft = plain(nx, ny, 0.0, wet_from=25)
    ust = ae.friction_velocity(15.0, 10.0, 2.5e-4 / 30)
    q = ae.saturated_flux(0, 5.0, RHO_A, ust, uft[0], 0.8 * uft[0])
    cap = q * conv
    interior = fo[:, 1:25]
    e_in = np.abs(ero[:, 1:25]).max()
    return (cap, float(np.abs(interior - cap).max() / cap),
            float(ero[:, 0].mean() / cap), e_in,
            float(lay[:, 25].sum() / ero.sum()), gone,
            float(lay[:, 26:].sum()))


def beach_fetch():
    """Water in the first 3 columns, wind along x, Fc = 250 m on 100 m
    cells: the flux out of the dry cells is sin(pi/2 F/Fc) Q T at F = 100
    and 200 m, Q T beyond; at 45 degrees F grows by 100 / cos 45 m per
    column (the distance along the wind), on every row"""
    nx, ny = 12, 6
    ero, lay, gone, fo, sed, conv, uft = plain(nx, ny, 0.0, wet_to=3,
                                               fetch=250.0)
    cap = fo[:, 8].mean()
    got = fo[2, 3:6] / cap
    want = np.array([math.sin(math.pi / 2 * 0.4), math.sin(math.pi / 2 * 0.8),
                     1.0])
    e1 = float(np.abs(got - want).max())
    nx = 14
    c45 = math.cos(math.radians(45))
    ff = ae._fetch_factor(np.array([(c % nx) >= 3 for c in range(nx * nx)]),
                          ae._order(nx, nx, 1, 1), nx, nx, 1, 1, 100.0, c45,
                          c45, 0.5, 0.5, 250.0).reshape(nx, nx)[:, 3:8]
    w45 = np.array([math.sin(math.pi / 2 * min(100 * (k + 1) / c45 / 250,
                                               1.0)) for k in range(5)])
    return got, e1, float(np.abs(ff - w45).max())


def oblique_plain():
    nx, ny = 40, 40
    ero, lay, gone, fo, sed, conv, uft = plain(nx, ny, 30.0)
    inner = (np.abs(ero[5:-5, 5:-5]).max(), np.abs(lay[5:-5, 5:-5]).max())
    bal = ero.sum() - lay.sum() - gone
    return inner, bal / ero.sum()


def selective():
    ero, lay, gone, fo, sed, conv, uft = plain(
        20, 4, 0.0, sand=(0.5, 0.5), diam=(2e-3, 2.5e-4), speed=12.0)
    left = sed[:, 0, :].sum(axis=0)
    return uft, left


def dust_line(angle):
    nx, ny = 80, 80
    n = nx * ny
    sed = np.zeros((n, 1, 1))
    a = math.radians(angle)
    ex, ey = math.cos(a), math.sin(a)
    sx = 1 if ex > 1e-12 else 0
    sy = 1 if ey > 1e-12 else 0
    ax = abs(ex) if sx else 0.0
    ay = abs(ey) if sy else 0.0
    wx, wy = ax / (ax + ay), ay / (ax + ay)
    order = ae._order(nx, ny, sx, sy)
    cs, L = 100.0, 1500.0
    ds = cs / (ax + ay)
    keep = np.array([-math.expm1(-ds / L)])
    emit = np.zeros((n, 1))
    if angle == 0:
        for j in range(ny):
            emit[j * nx, 0] = 1.0       # the west column
    else:
        for i in range(nx):            # an anti-diagonal line source
            j = nx // 2 - 1 - i
            if 0 <= j < ny:
                emit[j * nx + i, 0] = 1.0
    laid = np.zeros(n)
    ae._route_dust(sed, 1, nx, ny, order, sx, sy, wx, wy, emit, keep,
                   np.ones(n, np.bool_),
                   laid)
    z = laid.reshape(ny, nx)
    if angle == 0:
        prof = z[ny // 2, 1:30]
        steps = np.arange(1, 30)
    else:   # along the main diagonal, i = j
        prof = np.array([z[k, k] for k in range(nx // 4, nx // 2 + 10)])
        steps = np.array([2 * k - (nx // 2 - 1) for k in
                          range(nx // 4, nx // 2 + 10)])
    # thickness at hop n: (1 - k)^(n - 1) k (one unit per cell of source)
    grid = (1 - keep[0]) ** (steps - 1) * keep[0]
    expo = np.exp(-(steps - 1) * ds / L) * keep[0]
    use = steps >= 1
    e1 = float(np.abs(prof[use] / grid[use] - 1).max())
    e2 = float(np.abs(prof[use] / expo[use] - 1).max())
    return e1, e2


def slabs():
    nx = ny = 100
    n = nx * ny
    cs = 1.0
    h = cs / 3.0
    lim = ae.repose_step(30.0, cs, h)
    rng = np.random.default_rng(3)
    res = np.zeros((n, 1))
    z = np.zeros(n)
    for c in rng.integers(0, n, 3 * n):     # slabs dropped one by one
        res[c, 0] += h
        z[c] += h
        ae._settle_down(res, z, nx, ny, c, h, lim, True)
    dry = np.ones(n, np.bool_)
    ae._seed(7)
    s0 = res.sum()
    r0 = float(z.std())
    for _ in range(10):
        ae._slabs(res, z, dry, nx, ny, 1, 0, 5, 0.6, 0.4, h,
                  math.tan(math.radians(15.0)), lim, cs, True, False,
                  200 * n, np.ones(n))
    zz = z.reshape(ny, nx)
    sandy = res[:, 0].reshape(ny, nx) > 1e-9
    steep = 0.0
    for dz, m in ((np.diff(zz, axis=1), sandy[:, 1:] & sandy[:, :-1]),
                  (np.diff(zz, axis=0), sandy[1:] & sandy[:-1])):
        if m.any():
            steep = max(steep, float(np.abs(dz[m]).max()))
    return (abs(res.sum() - s0) / s0, steep, lim, r0, float(z.std()),
            float(z.max() / z.mean()))


def main():
    bad = False

    def say(text, ok):
        nonlocal bad
        bad |= not ok
        print(f'{text}  {"ok" if ok else "FAIL"}')

    mins, uit = threshold()
    for gam, dn, da in mins:
        say(f'1. threshold minimum at gamma {gam:g} N/m: {dn * 1e6:.1f} '
            f'microns (sqrt(gamma/(rho g)) = {da * 1e6:.1f})',
            abs(dn / da - 1) < 1e-3)
    say(f'   impact threshold of 150 and 250 micron sand: {uit[0]:.3f}, '
        f'{uit[1]:.3f} m/s (about 0.2)', all(0.15 < u < 0.25 for u in uit))
    c = 0.1 * 9.81 / (1.0 * 0.2)
    say(f'2. Duran coefficient L g / (dv u*it) = {c:.2f} (about 5)',
        abs(c - 5) < 0.2)
    cap, err, edge, e_in, shore, gone, beyond = axis_plain()
    say(f'3. wind along x: interior flux within {100 * err:.1g} % of Q T, '
        f'upwind column loses {edge:.6f} x Q T, interior change '
        f'{e_in:.1g} m, {100 * shore:.4f} % laid on the shore, lost '
        f'{gone:g}, beyond the shore {beyond:g}',
        err < 1e-9 and abs(edge - 1) < 1e-9 and e_in < 1e-9 and
        abs(shore - 1) < 1e-9 and gone == 0 and beyond == 0)
    (ei, li), bal = oblique_plain()
    say(f'4. wind at 30 degrees: interior erosion {ei:.1g} m and deposition '
        f'{li:.1g} m, balance {bal:.1g}', ei < 1e-9 and li < 1e-9 and
        abs(bal) < 1e-12)
    uft, left = selective()
    u12 = ae.friction_velocity(12.0, 10.0, (1e-3 + 2.5e-4) / 2 / 30)
    say(f'5. u* {u12:.3f} m/s, thresholds {uft[0]:.3f} (2 mm) and '
        f'{uft[1]:.3f} (0.25 mm): coarse left {left[0]:.4f} of '
        f'{0.5 * 10 * 80:.0f} m, fine {left[1]:.2f} m',
        abs(left[0] - 400) < 1e-9 and left[1] < 400)
    for ang in (0, 45):
        e1, e2 = dust_line(ang)
        say(f'6. dust at {ang} degrees: within {e1:.1g} of (1 - k)^n, '
            f'{e2:.1g} of exp(-x/L)', e1 < 1e-6 and e2 < 1e-6)
    w = ae.stokes_velocity(20e-6, RHO_P, RHO_A, 1.8e-5)
    L = ae.dust_travel(15.0, 1.0, w)
    say(f'7. 20 micron dust: w {w * 100:.2f} cm/s, travel {L * 1e-3:.1f} km '
        '(about 30)', 25e3 < L < 35e3)
    u = 15.0 / ae.KNOT
    share = 1034.0 / (u * u * (u - 12))
    say(f'8. drift potential 1034 from 15 m/s for {100 * share:.2f} % of '
        f'the time: {ae.drift_potential(15.0, share):.1f}',
        abs(ae.drift_potential(15.0, share) - 1034) < 1e-9)
    dm, steep, lim, r0, r1, peak = slabs()
    say(f'9. slabs: sand kept to {dm:.1g}, steepest step {steep:.3f} m '
        f'(allowed {lim:.3f}), relief {r0:.3f} -> {r1:.3f} m, highest '
        f'{peak:.1f} x the mean cover', dm < 1e-9 and steep <= lim and
        r1 > 2 * r0 and peak > 4)
    got, e1, e45 = beach_fetch()
    say(f'10. beach fetch (Fc 250 m, 100 m cells): flux at F = 100, 200, '
        f'300 m is {", ".join(f"{g:.4f}" for g in got)} x Q T (sin(pi/2 '
        f'F/Fc)), off by {e1:.1g}; at 45 degrees off by {e45:.1g} on every '
        'row', e1 < 1e-9 and e45 < 1e-9)
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
