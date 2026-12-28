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
"""Benchmarks of the wave fronts of [wave_fronts]
(sedarch/processes/wave_fronts.py) and the onshore drift
(sedarch/processes/wave_drift.py).

1. Dispersion relation: k satisfies omega^2 = g k tanh(k d), with the
   deep- and shallow-water limits.
2. Refraction on a plane beach (contours straight and parallel): the
   direction of travel follows Snell's law, sin(theta) / c constant, and
   the energy flux across the contours, F cos(theta), is kept.
3. Shoaling and refraction: without friction or breaking the height
   follows H / H0 = sqrt(cg0 cos(theta0) / (cg cos(theta))).
4. Bottom friction over a flat floor with a fixed friction factor:
   H(x) = H0 / (1 + a H0 x), a = 8 / (3 pi) f_w (omega / (2 sinh k d))^3
   / (g cg) (from dF/dx = -2 / (3 pi) rho f_w u_b^3).
5. The sharp limit (breaking = "limit") on a plane beach: the height
   never exceeds that of Miche (1944), and at normal incidence all the
   energy that comes in is lost before or at the shore.
6. Huygens fronts through a gap in a wall: behind the gap the fronts are
   circles about it (arrival time = time at the gap + distance / c), and
   the energy spreads into the shadow of the wall as from a line source,
   H = H_gap sqrt(w / (pi r)) (the first-order scheme leaves less on the
   axis itself, reported).
7. Grain threshold: the Shields threshold of Soulsby and Whitehouse
   (1997), and sand that moves under a wave that leaves gravel at rest.
8. Onshore drift: the volume is kept (what leaves the nodes is what
   arrives or crosses the grid edges), and gravel leaves only the nodes
   where the waves can lift it (near the shore).
9. A mirror-image sea floor gives a mirror-image wave field: arrival time,
   direction and height, behind a wall with a gap, a single wall and a
   shoal, on a flat floor and a ramp; and the same floor and waves turned by
   90, 180 and 270 degrees give the turned field. In all of them the energy
   that comes in is lost or leaves.
10. Behind a wall with one end or a gap on a flat floor the waves arrive
   never earlier than along the shortest path past the wall / c, and later
   by an error that falls with the cell size.
11. A random change of the bed of 1 mm (standard deviation) inside the grid
   changes the height by at most 0.1 m, in all cases of 9. The edge the waves
   come in over is left as it is: a change there is one of the sea floor
   outside, which goes on along the normal of the edge without end.

Breaking of irregular waves, the default, and the sediment the waves move:
wave_shoreface_benchmarks.py. Tests 5, 6 and 8 set the sharp limit.

Run from the SedArch_Python_GUI_v2 folder:
    python3 validation/wave_front_benchmarks.py
"""

import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(
    __file__))))

from sedarch.processes import wave_drift as wd  # noqa: E402
from sedarch.processes import wave_fronts as wf  # noqa: E402

FAIL = []
G = 9.81


def check(name, ok, text):
    print(f'{"ok  " if ok else "FAIL"} {name}: {text}')
    if not ok:
        FAIL.append(name)


def beach(nx=200, ny=120, cs=50.0, d0=20.0):
    x = np.arange(nx) * cs
    d = d0 - x * d0 / (nx * cs * 0.9)  # the shore near ix = 180
    return np.repeat((-d)[:, None], ny, axis=1), cs


def bench_dispersion():
    om = 2 * math.pi / 8.0
    worst = 0.0
    for d in (0.1, 1.0, 5.0, 20.0, 100.0, 1000.0):
        k = wf.wavenumber(d, om)
        worst = max(worst, abs(G * k * math.tanh(k * d) - om * om) / om ** 2)
    kdeep = wf.wavenumber(1000.0, om)
    kshal = wf.wavenumber(0.01, om)
    ok = worst < 1e-9 and abs(kdeep - om * om / G) < 1e-12 and \
        abs(kshal - om / math.sqrt(G * 0.01)) / kshal < 1e-3
    check('1 dispersion', ok, f'relative residual {worst:.1e}; deep k = '
          f'{kdeep:.5f} (omega^2/g {om * om / G:.5f}), shallow k = '
          f'{kshal:.4f} (omega/sqrt(g d) {om / math.sqrt(G * 0.01):.4f})')


def bench_refraction():
    top, cs = beach()
    r = wf.wave_front_source(top, cs, 0.0, 240.0, 1.0, 8.0, friction=1e-12,
                             miche=0)
    k, c, cg = wf.celerities(-top, 8.0)
    a = math.radians(240)
    th0 = math.atan2(-math.cos(a), -math.sin(a))
    iy = 90  # away from the south edge, where the strip is assumed
    worst_a = 0.0
    worst_f = 0.0
    fl0 = None
    for ix in range(0, 176):
        th = math.atan2(r['sy'][ix, iy], r['sx'][ix, iy])
        snell = math.asin(c[ix, iy] / c[0, iy] * math.sin(th0))
        worst_a = max(worst_a, abs(math.degrees(th - snell)))
        f = 1025 * G * r['height'][ix, iy] ** 2 * cg[ix, iy] / 8 * \
            r['sx'][ix, iy]
        fl0 = f if fl0 is None else fl0
        worst_f = max(worst_f, abs(f / fl0 - 1))
    check('2 refraction', worst_a < 0.5 and worst_f < 0.03,
          f'direction within {worst_a:.2f} deg of Snell from 20 to '
          f'{-top[175, iy]:.1f} m depth; F cos(theta) kept within '
          f'{100 * worst_f:.1f} %')
    return r, top, c, cg, th0


def bench_shoaling(r, top, c, cg, th0):
    om = 2 * math.pi / 8.0
    cg0 = G / (2 * om)
    iy = 90
    worst = 0.0
    for ix in range(0, 176):
        th = math.asin(c[ix, iy] / c[0, iy] * math.sin(th0))
        h = math.sqrt(cg0 * math.cos(th0) / (cg[ix, iy] * math.cos(th)))
        worst = max(worst, abs(r['height'][ix, iy] / h - 1))
    check('3 shoaling', worst < 0.03, f'H / H0 within {100 * worst:.1f} % '
          'of sqrt(cg0 cos(theta0) / (cg cos(theta))) down to '
          f'{-top[175, iy]:.1f} m depth')


def bench_friction():
    nx, ny, cs, d, fw, h0, per = 300, 6, 100.0, 10.0, 0.05, 2.0, 8.0
    top = np.full((nx, ny), -d)
    r = wf.wave_front_source(top, cs, 0.0, 270.0, h0, per,
                             friction=fw, miche=0)
    om = 2 * math.pi / per
    k = wf.wavenumber(d, om)
    _, _, cg = wf.celerities(np.array([[d]]), per)
    cg = cg[0, 0]
    # the given height is the deep-water one: shoaled at the edge
    hin = h0 * math.sqrt(G / (2 * om) / cg)
    a = 8 / (3 * math.pi) * fw * (om / (2 * math.sinh(k * d))) ** 3 / \
        (G * cg)
    worst = 0.0
    for ix in range(nx):
        x = (ix + 0.5) * cs
        h = hin / (1 + a * hin * x)
        worst = max(worst, abs(r['height'][ix, 3] / h - 1))
    check('4 friction', worst < 0.01, f'H(x) within {100 * worst:.2f} % of '
          f'H0 / (1 + a H0 x) over 30 km (f_w {fw}, depth {d:g} m, H '
          f'{hin:.2f} to {r["height"][-1, 3]:.2f} m)')


def bench_breaking():
    top, cs = beach(nx=200, ny=10)
    r = wf.wave_front_source(top, cs, 0.0, 270.0, 1.5, 8.0, miche=0.142)
    k, c, cg = wf.celerities(-top, 8.0)
    wet = -top > 0
    hmax = np.where(wet, 0.142 * 2 * math.pi / np.where(k > 0, k, 1) *
                    np.tanh(k * -top), 0)
    over = float(np.max(r['height'] - hmax))
    om = 2 * math.pi / 8.0
    f0 = 1025 * G * 1.5 ** 2 / 8 * G / (2 * om)
    came = f0 * top.shape[1] * cs
    lost = float(r['dissipation'].sum()) * cs * cs
    broke = int(np.sum((r['height'] > hmax - 1e-9) & wet & (hmax > 0)))
    check('5 breaking', over <= 1e-9 and abs(lost / came - 1) < 0.005,
          f'H at most the Miche limit (largest excess {over:.1e} m; at the '
          f'limit in {broke} wet nodes); energy lost {lost / came:.4f} of '
          'what came in')


def bench_gap():
    nx, ny, cs, d = 140, 121, 50.0, 30.0
    top = np.full((nx, ny), -d)
    top[40, :] = 5.0  # a wall at x = 40 cells
    gap = 60
    top[40, gap] = -d  # a gap one cell wide
    r = wf.wave_front_source(top, cs, 0.0, 270.0, 0.5, 6.0, miche=0.142)
    t = r['time']
    c = r['celerity'][0, 0]
    worst = 0.0
    for ix in range(55, 135, 10):
        for iy in range(5, 116, 10):
            dist = math.hypot(ix - 40, iy - gap) * cs
            if dist < 600:
                continue
            worst = max(worst, abs((t[ix, iy] - t[40, gap]) / (dist / c) - 1))
    # cylindrical spreading of the flux through the gap: H = H_gap
    # sqrt(w / (pi r)) (the gap is narrower than a wavelength)
    hg = r['height'][40, gap]
    werr = 0.0
    hs = []
    for ang in (20, 30, 40, 50, 60):
        for sgn in (-1, 1):
            a = math.radians(ang)
            ix = int(round(40 + 40 * math.cos(a)))
            iy = int(round(gap + sgn * 40 * math.sin(a)))
            rr = math.hypot(ix - 40, iy - gap)
            h = hg * math.sqrt(1 / (math.pi * rr))
            hs.append(r['height'][ix, iy])
            werr = max(werr, abs(r['height'][ix, iy] / h - 1))
    axis = r['height'][80, gap] / (hg * math.sqrt(1 / (math.pi * 40)))
    check('6 gap', worst < 0.03 and werr < 0.2,
          f'arrival behind the gap within {100 * worst:.1f} % of circles '
          f'about it; 40 cells behind it, 20 to 60 deg off the axis, H '
          f'{min(hs):.3f} to {max(hs):.3f} m, within {100 * werr:.0f} % of '
          f'cylindrical spreading (on the axis itself {axis:.2f} of it)')


def bench_threshold():
    t = [wd.critical_shields(dmm * 1e-3) for dmm in (0.1, 0.25, 1.0, 10.0)]
    mob = wd.mobile_classes(np.array([[0.3]]), 8.0, [0.25, 10.0])
    ok = 0.03 < min(t) and max(t) < 0.1 and mob[0, 0, 0] and \
        not mob[1, 0, 0]
    check('7 threshold', ok, 'Shields threshold ' +
          ', '.join(f'{v:.3f}' for v in t) + ' for 0.1, 0.25, 1, 10 mm; '
          'under u_b = 0.3 m/s (8 s) sand of 0.25 mm moves, gravel of '
          '10 mm does not')


def _drift_run(fracs):
    from sedarch.core.strata import Strata
    from sedarch.numerics import REAL
    nx, ny, cs = 120, 40, 50.0
    x = np.arange(nx) * cs
    d = 12 - x * 12 / (nx * cs * 0.85)
    top = np.repeat((-d)[:, None], ny, axis=1).astype(REAL)
    strata = Strata(nx, ny, fracs)
    strata.open_layer()
    r = wf.wave_front_source(top, cs, 0.0, 250.0, 1.5, 8.0,
                             roughness=0.0006, miche=0.142)
    fields = {'dissipation': r['dissipation'], 'sx': r['sx'],
              'sy': r['sy'], 'ubot': r['ubot'],
              'cratio': r['celerity'] / r['celerity'][0, 0]}
    t0 = top.astype(float)
    lost = wd.drift_sediment(top, strata, cs, 0.0, 0.01, 0.0, fields, 1e-4,
                             8.0, [0.25, 10.0], [1.0, 0.1], 0.1)
    dv = float((top.astype(float) - t0).sum()) * cs * cs
    moved = float(np.abs(top.astype(float) - t0).sum()) * cs * cs / 2
    mob = wd.mobile_classes(fields['ubot'], 8.0, [0.25, 10.0])[1]
    stray = int(np.sum((top.astype(float) < t0 - 1e-6) & ~mob))
    return dv, moved, lost, stray, int(mob.sum())


def bench_drift():
    dv, moved, lost, _, _ = _drift_run([0.5, 0.5])
    dvg, gmoved, glost, stray, nmob = _drift_run([0.0, 1.0])
    check('8 drift', abs(dv + lost) <= 1e-6 * max(moved, 1.0) and
          abs(dvg + glost) <= 1e-6 * max(gmoved, 1.0) and moved > gmoved
          and stray == 0,
          f'sand and gravel: {moved:.0f} m3 moved in 10 years (efficiency '
          f'1e-4), {lost:.0f} m3 out over the edges, volume kept to '
          f'{abs(dv + lost):.1e} m3; gravel alone: {gmoved:.0f} m3, eroded '
          f'only where the waves lift 10 mm ({nmob} nodes, {stray} '
          'others)')


def symmetric_floors(nx=161, ny=81, cs=50.0):
    """Sea floors (m) with y = 0 as line of symmetry, waves from the west"""
    x = np.arange(nx)[:, None] * cs * np.ones((1, ny))
    y = (np.arange(ny) - ny // 2)[None, :] * cs * np.ones((nx, 1))
    ramp = -20 + 20 * x / 8000
    e = np.random.default_rng(1).normal(0, 1e-3, (nx, ny))
    e = e + e[:, ::-1]
    out = {}
    for name, bed in (('flat', np.full((nx, ny), -10.0)), ('ramp', ramp)):
        at = np.abs(x - 2500) < 1
        gap = at & (np.abs(y) > 60) & (np.abs(y) <= 1500)
        out[name + ', gap'] = np.where(gap, 3.0, bed)
        out[name + ', wall'] = np.where(at & (np.abs(y) <= 1000), 3.0, bed)
        out[name + ', gap, bumps'] = np.where(gap, 3.0, bed + e)
    out['ramp, shoal'] = ramp + 6.5 * np.exp(-((x - 3000) ** 2 + y ** 2) /
                                             800.0 ** 2)
    return out, cs


def _waves(top, cs, azimuth):
    return wf.wave_front_source(top, cs, 0.0, azimuth, 2.0, 8.0,
                                roughness=0.000625)


def _unbalanced(r, cs):
    lost = float(r['dissipation'].sum()) * cs * cs
    return abs((lost + r['left']) / r['came'] - 1)


def bench_symmetry():
    floors, cs = symmetric_floors()
    worst = [0.0] * 4
    turned = [0.0] * 3
    for top in floors.values():
        for azimuth in (270.0, 250.0):
            r = _waves(top, cs, azimuth)
            wet = np.isfinite(r['time'])
            worst[3] = max(worst[3], _unbalanced(r, cs))
            if azimuth == 270.0:
                m = {n: r[n][:, ::-1] for n in ('time', 'sx', 'sy', 'height')}
                worst[0] = max(worst[0], np.abs(
                    r['time'][wet] - m['time'][wet]).max())
                worst[1] = max(worst[1], np.abs(r['sx'] - m['sx']).max(),
                               np.abs(r['sy'] + m['sy']).max())
                worst[2] = max(worst[2],
                               np.abs(r['height'] - m['height']).max())
            z, t, sx, sy, h = top, r['time'], r['sx'], r['sy'], r['height']
            for n in (1, 2, 3):  # turned to the left by 90 degrees each time
                z, t, h, sx, sy = (a[:, ::-1].T for a in (z, t, h, -sy, sx))
                q = _waves(z, cs, azimuth - 90.0 * n)
                wet = np.isfinite(t)
                turned[0] = max(turned[0], np.abs(
                    q['time'][wet] - t[wet]).max())
                turned[1] = max(turned[1], np.abs(q['sx'] - sx).max(),
                                np.abs(q['sy'] - sy).max())
                turned[2] = max(turned[2], np.abs(q['height'] - h).max())
                worst[3] = max(worst[3], _unbalanced(q, cs))
    check('9 symmetry', max(worst) < 1e-9 and max(turned) < 1e-6,
          f'{len(floors)} floors: mirror image to {worst[0]:.1e} s, '
          f'{worst[1]:.1e} in direction, {worst[2]:.1e} m; turned by 90, 180 '
          f'and 270 deg to {turned[0]:.1e} s, {turned[1]:.1e}, '
          f'{turned[2]:.1e} m; energy in = lost + left to {worst[3]:.1e}')


def bench_shortest_path():
    text = []
    ok = True
    for kind in ('gap', 'one end'):
        error = []
        early = 0.0
        for cs in (100.0, 50.0, 25.0):
            nx = ny = int(4000 / cs) + 1
            x = np.arange(nx)[:, None] * cs * np.ones((1, ny))
            y = (np.arange(ny) - ny // 2)[None, :] * cs * np.ones((nx, 1))
            wall = (np.abs(x - 1000) < 1) & (y < -199)
            if kind == 'gap':
                wall |= (np.abs(x - 1000) < 1) & (y > 199)
            r = wf.wave_front_source(np.where(wall, 3.0, -10.0), cs, 0.0,
                                     270.0, 1.0, 8.0, miche=0)
            c = r['celerity'][0, 0]
            # Straight on, or straight to the last wet node beside the wall
            # and from there past its end
            open_ = y[0][~wall[int(1000 / cs)]]
            off = np.maximum(open_.min() - y, 0.0)
            if kind == 'gap':
                off = np.maximum(off, y - open_.max())
            path = np.where(x > 1000, 1000 + np.hypot(x - 1000, off), x)
            e = ((r['time'] * c) - path)[~wall]
            early = min(early, float(e.min()))
            error.append(float(np.abs(e).mean()))
        order = math.log2(error[0] / error[-1]) / 2
        ok &= early > -1e-6 and order > 0.9
        text.append(f'{kind}: earliest {early:.1e} m, mean error '
                    f'{error[0]:.1f}, {error[1]:.1f}, {error[2]:.1f} m for '
                    f'cells of 100, 50, 25 m (order {order:.2f})')
    check('10 shortest path', ok, '; '.join(text))


def bench_small_change():
    floors, cs = symmetric_floors()
    e = np.random.default_rng(2).normal(0, 1e-3, floors['ramp, gap'].shape)
    e[:4] = 0.0  # the edge the waves come in over
    rows = []
    for name, top in floors.items():
        h = _waves(top, cs, 270.0)['height']
        d = np.abs(_waves(np.where(top < 0, top + e, top), cs,
                          270.0)['height'] - h)
        rows.append((float(d.max()), float(d[top < 0].mean()), name))
    check('11 small change', max(rows)[0] < 0.1,
          '1 mm on the bed changes the height by at most ' +
          ', '.join(f'{m:.3f} m ({n}; mean {a:.4f})' for m, a, n in rows))


def main():
    bench_dispersion()
    r, top, c, cg, th0 = bench_refraction()
    bench_shoaling(r, top, c, cg, th0)
    bench_friction()
    bench_breaking()
    bench_gap()
    bench_threshold()
    bench_drift()
    bench_symmetry()
    bench_shortest_path()
    bench_small_change()
    print('all ok' if not FAIL else 'FAILED: ' + ', '.join(FAIL))
    return 0 if not FAIL else 1


if __name__ == '__main__':
    sys.exit(main())
