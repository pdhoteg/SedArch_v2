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
"""Benchmarks of [carbonatePlatform] (sedarch/carbonatePlatform): light
production (Bosscher and Schlager 1992) and the occupancy automaton of
Burgess (2013), with the default numbers of Hidding et al. (2026, GMD 19,
6207-6229; insolation 400 W/m2; euphotic factory 0.5 m/ka, k 0.8 1/m,
I_k 60 W/m2; oligophotic 0.4, 0.1, 60; aphotic 0.1, 0.005, 60).

1. The production curve: P(w) = g tanh(I e^(-k w) / I_k), 0 on land.
2. A column under a still sea: the time to grow from 50 m to 1 m of water
   is the integral of dw / P(w) (exact by quadrature; oligophotic
   factory); the integrated floor matches it.
3. A column under a rising sea: where the production equals the rise,
   P(w*) = rise, the column is in unstable balance: started shallower it
   keeps up with the sea, deeper it drowns; a rise above the largest
   rate drowns it from any depth.
4. The pelagic integral against quadrature.
5. Time-step independence: 1 step of 10 ka and 100 steps of 0.1 ka lay
   the same thickness.
6. The automaton (50 x 50, wrapped edges, 3 factories, 2000 moves from a
   random start, as Fig. 2 of Hidding et al. 2026): it neither dies out
   nor fills up, keeps all three factories, its memory fades over tens of
   moves until two states are as different as unrelated ones (no stable
   pattern), and the round robin shares the nodes about equally.
7. The rules by hand: an isolated node dies, a held node with 4 like
   neighbours stays, an empty node with 6 like neighbours is taken, and
   with two factories qualifying it goes to the one first in priority.

Options after Burgess (2013) and the CarboCAT codes:
8. Production by like neighbours: 0 below the minimum, rising linearly
   to 1 at the optimum, falling to 0 above the maximum (Burgess 2013).
9. Per-factory squares: nodes two cells away count for a factory of
   reach 2 but not for one of reach 1.
10. Depth limit by light: the depth where tanh(I e^(-k w) / I_k) falls to
    1e-6 (as CarboCAT); a held block deeper than its limit dies, one just
    above it lives.
11. Dry nodes: "dormant" keeps the factory while dry (it neither moves
    nor counts) and it grows again when flooded; "empty" empties them.
12. Neighbours weighed by depth difference: weight 1 - d / L, 1 above
    0.9, 0 beyond L.
13. The bell profile: max_rate at the peak depth, half of it one width
    away, the same in the integrator as in the formula.
14. Occupancy by wave energy: each wet node goes to the factory whose
    optimum is nearest its wave energy, and none where that factory may
    not live.

Run from the SedArch_Python_GUI_v1 folder:
    python3 validation/carbonate_platform_benchmarks.py

Active layer (Hidding et al. 2026, Sect. 2.4-3):
15. Without transport the loose layer settles to r t / ln 2 (their
    eq. 9) and the floor is lowered by as much.
16. The transport neither loses nor makes sediment (wrapped and closed
    edges) and keeps it 0 or more.
17. The floor diffuses with D = d C = d r t / ln 2: a low mound under the
    loose layer spreads with variance 2 D t; checked against d r t / ln 2
    (within 3 %) and shown against their Table 2 (d = 5 m/yr).
18. The drift speed A e^(-k w) tanh(k w) (their eq. 14) peaks at
    k w = 0.7218 with 0.300 A and is 0 on land; "up_slope" moves loose
    sediment up a ramp, an azimuth moves it that way at v t.
19. Edges per axis (mirrored x, wrapped y as CarboKitten's coast): the
    automaton counts across the wrapped edge only, the loose layer
    crosses it only.
20. No drift onto dry land: the drift needs water on both sides of a
    face.
21. Facies statistics by hand: completeness, progradation/aggradation,
    transitions with and without hiatuses, unit thicknesses.
22. Kolmogorov-Smirnov against an exponential (Press et al. 1992).
23. The Markov and runs order metrics with their shuffle test (Burgess
    2016, Table 1).
24. Spatial entropy of a map: uniform, checkerboard, random, by hand.
25-27. Onshore transport: straight by hand, storm deposition, refraction
    to the shallows, the entrainment threshold.
28. Peritidal classes of the statistics (Xi and Burgess 2022).

From the platform to seismic ([carbonatePlatform.seismic]; the
verification tests of Li and AlKawai 2026, Table A1, where they apply):
29. What each step leaves after later erosion, by hand.
30. Compaction keeps the solid of every layer, and one layer gives the
    same compacted thickness as the same sediment in 50 layers.
31. Exposure time within the meteoric zone, by hand.
32. Inclusion model: the spheroid P and Q tend to the sphere values
    (their sphere limit, 5.4e-9), the effective medium starts on the
    dilute slope and stays under the Hashin-Shtrikman upper bound;
    Gassmann gives the mineral with no pores and the Reuss average with
    no frame.
33. Wedge tuning (level 1, 30 Hz): a 4500 m/s wedge in a 2500 m/s host
    has its largest top amplitude at the thickness the Ricker itself
    gives (their test: 30 m, lambda / 4 = 37.5 m).
34. Point-spread imaging: a flat reflector keeps its level-1 amplitude,
    one dipping 20 degrees nearly so, one dipping 60 degrees (beyond the
    45 degree limit) almost vanishes (theirs: 0.01 of flat); traces
    every 5 m, as 25 m traces alias dips over about 50 degrees at 30 Hz.
"""

import math
import os
import sys

import numpy as np
from scipy.integrate import quad

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(
    __file__))))

from sedarch.carbonatePlatform import automaton as ca  # noqa: E402
from sedarch.carbonatePlatform import production as pp  # noqa: E402
from sedarch.carbonatePlatform.process import CarbonatePlatform  # noqa
from sedarch.carbonatePlatform.settings import (Factory,  # noqa: E402
                                                PlatformSettings)

FAIL = []
I0 = 400.0
EUPH = (0.5, 0.8, 60.0)    # m/ka, 1/m, W/m2
OLIG = (0.4, 0.1, 60.0)
APHO = (0.1, 0.005, 60.0)


def check(name, ok, text):
    print(f'{"ok  " if ok else "FAIL"} {name}: {text}')
    if not ok:
        FAIL.append(name)


def column(depth, sea0, sea1, dur, facs, pelagic=None, steps=1):
    """Thickness laid in a column of start depth over dur ka"""
    nf = len(facs)
    g = np.array([f[0] for f in facs])
    k = np.array([f[1] for f in facs])
    s = np.array([f[2] for f in facs])
    pel = np.zeros(nf, np.bool_) if pelagic is None else np.array(pelagic)
    tabs = [pp.pelagic_table(k[i], s[i], I0) if pel[i]
            else (0.0, np.zeros(pp.TABLE)) for i in range(nf)]
    dz = np.array([a for a, _ in tabs])
    table = np.array([b for _, b in tabs])
    top = np.array([-depth])
    grows = np.ones((1, nf))
    shape = np.zeros((nf, 4))
    total = 0.0
    for j in range(steps):
        a = sea0 + (sea1 - sea0) * j / steps
        b = sea0 + (sea1 - sea0) * (j + 1) / steps
        out = np.zeros((1, nf))
        pp.grow(top, a, b, dur / steps, grows, g, k, s, I0, pel, dz, table,
                shape, out)
        top[0] += out.sum()
        total += out.sum()
    return total, top[0]


def bench_curve():
    w = np.array([-1.0, 0.0, 1.0, 5.0, 10.0, 20.0, 50.0])
    p = pp.benthic_rate(w, *EUPH, I0)
    ref = [0, 0] + [0.5 * math.tanh(I0 * math.exp(-0.8 * x) / 60.0)
                    for x in w[2:]]
    check('1 production curve', np.allclose(p, ref, rtol=0, atol=1e-15),
          'P(' + ', '.join(f'{x:g}' for x in w) + ' m) = ' +
          ', '.join(f'{x:.4f}' for x in p) + ' m/ka')


def bench_still():
    rate = lambda w: 0.4 * math.tanh(I0 * math.exp(-0.1 * w) / 60.0)
    t_exact = quad(lambda w: 1.0 / rate(w), 1.0, 50.0, limit=200)[0]
    # grow for exactly that time: the column should end 1 m deep
    laid, top = column(50.0, 0.0, 0.0, t_exact, [OLIG])
    check('2 still sea', abs(-top - 1.0) < 1e-3,
          f'50 -> 1 m of water in {t_exact:.2f} ka (quadrature); the '
          f'integrated column ends {-top:.5f} m deep')


def bench_rising():
    """dw/dt = rise - P(w): w* (P(w*) = rise) is unstable. A column that
    starts shallower catches up and keeps up at sea level; one that starts
    deeper drowns (Schlager 1981; Bosscher and Schlager 1992)."""
    g, k, s = EUPH
    for rise in (0.2, 0.45):
        w_star = -math.log(math.atanh(rise / g) * s / I0) / k
        res = []
        for w0 in (w_star - 0.5, w_star + 0.5):
            laid, top = column(w0, 0.0, rise * 200.0, 200.0, [EUPH],
                               steps=200)
            res.append(rise * 200.0 - top)
        check(f'3 rising sea {rise} m/ka', res[0] < 0.05 and res[1] > 20,
              f'w* = {w_star:.3f} m; from {w_star - 0.5:.2f} m it keeps up '
              f'({res[0]:.3f} m of water after 200 ka), from '
              f'{w_star + 0.5:.2f} m it drowns ({res[1]:.1f} m)')
    laid, top = column(0.5, 0.0, 0.6 * 200.0, 200.0, [EUPH], steps=200)
    w = 0.6 * 200.0 - top
    check('3 rising sea 0.6 m/ka (above 0.5)', w > 15.0,
          f'faster than the largest rate: drowns from 0.5 m ({w:.1f} m of '
          'water after 200 ka)')


def bench_pelagic():
    for k in (0.8, 0.1, 0.005):
        for w in (5.0, 30.0, 200.0):
            dz, tab = pp.pelagic_table(k, 60.0, I0)
            ref = quad(lambda z: math.tanh(I0 * math.exp(-k * z) / 60.0),
                       0.0, w, limit=400)[0]
            x = w / dz
            n = len(tab)
            if x >= n - 1:
                v = tab[-1]
            else:
                i = int(x)
                v = (1 - (x - i)) * tab[i] + (x - i) * tab[i + 1]
            if abs(v - ref) > 1e-4 * max(ref, 1):
                check('4 pelagic integral', False,
                      f'k {k} w {w}: {v} against {ref}')
                return
    check('4 pelagic integral', True, 'within 1e-4 of quadrature for k = '
          '0.8, 0.1, 0.005 1/m and w = 5, 30, 200 m')


def bench_steps():
    facs = [EUPH, OLIG, APHO]
    a, _ = column(30.0, 0.0, 3.0, 10.0, facs, steps=1)
    b, _ = column(30.0, 0.0, 3.0, 10.0, facs, steps=100)
    check('5 time steps', abs(a - b) < 1e-4,
          f'1 step {a:.6f} m, 100 steps {b:.6f} m (three factories, sea '
          '+3 m over 10 ka)')


def bench_automaton():
    st = ca.start((50, 50), 3, 7)
    pri = np.arange(1, 4, dtype=np.int16)
    out = np.empty_like(st)
    hist = []
    shares = np.zeros(4)
    for i in range(1, 2001):
        ca.move(st, pri, 4, 10, 6, 10, ca.WRAP, out)
        st, out = out, st
        pri = np.roll(pri, -1)
        if 1000 <= i < 1100:
            hist.append(st.copy())
        if i > 1000:
            shares += np.bincount(st.ravel(), minlength=4)
    lag = {d: np.mean([(hist[j] != hist[j + d]).mean() for j in range(40)])
           for d in (1, 10, 50)}
    held = (st > 0).mean()
    alive = [int(a) for a in sorted(set(np.unique(st)) - {0})]
    p = shares / shares.sum()
    rand = 1 - (p ** 2).sum()   # two unrelated states differ this often
    sh = p[1:] / p[1:].sum()
    check('6 automaton', 0.2 < held < 0.9 and alive == [1, 2, 3] and
          lag[1] < lag[10] < lag[50] and abs(lag[50] - rand) < 0.03 and
          sh.min() > 0.3,
          f'after 2000 moves {held:.2f} held, factories {alive}; nodes '
          f'changed after 1, 10, 50 moves {lag[1]:.2f}, {lag[10]:.2f}, '
          f'{lag[50]:.2f} (unrelated states {rand:.2f}: no lasting '
          'pattern); shares ' + ', '.join(f'{x:.2f}' for x in sh))


def bench_rules():
    pri = np.array([1, 2], np.int16)
    out = np.empty((9, 9), np.int16)
    st = np.zeros((9, 9), np.int16)
    st[4, 4] = 1
    ca.move(st, pri, 4, 10, 6, 10, ca.CLOSED, out)
    lone = out[4, 4]
    st = np.zeros((9, 9), np.int16)
    st[4, 4] = 1
    st[3, 3] = st[3, 5] = st[5, 3] = st[5, 5] = 1   # 4 like neighbours
    ca.move(st, pri, 4, 10, 6, 10, ca.CLOSED, out)
    kept = out[4, 4]
    st = np.zeros((9, 9), np.int16)
    for (x, y) in ((2, 2), (2, 3), (2, 4), (2, 5), (2, 6), (3, 2)):
        st[x, y] = 1          # 6 of factory 1 around (4, 4)
    for (x, y) in ((6, 2), (6, 3), (6, 4), (6, 5), (6, 6), (5, 6)):
        st[x, y] = 2          # 6 of factory 2
    ca.move(st, pri, 4, 10, 6, 10, ca.CLOSED, out)
    first = out[4, 4]
    ca.move(st, np.array([2, 1], np.int16), 4, 10, 6, 10, ca.CLOSED, out)
    second = out[4, 4]
    check('7 rules', lone == 0 and kept == 1 and first == 1 and
          second == 2,
          f'lone node -> {lone}, 4 like neighbours -> {kept}, tie -> '
          f'{first} (priority 1, 2) and {second} (priority 2, 1)')


def _full(state, nf, reach=2, survive=(4, 10), colonise=(6, 10),
          allowed=None, active=None, depth=None, limit=0.0,
          priority=None):
    reach = np.array([2] + ([reach] * nf if np.isscalar(reach)
                            else list(reach)), np.int64)
    sv = np.array([(0, 0)] + [survive] * nf, np.float64)
    co = np.array([(0, 0)] + [colonise] * nf, np.float64)
    if allowed is None:
        allowed = np.ones(state.shape + (nf + 1,), np.bool_)
    if active is None:
        active = np.ones(state.shape, np.bool_)
    if depth is None:
        depth = np.zeros(state.shape)
    if priority is None:
        priority = np.arange(1, nf + 1, dtype=np.int16)
    out = np.empty_like(state)
    own = np.zeros(state.shape)
    ca.move_full(state, priority, reach, sv, co, allowed, active, depth,
                 float(limit), ca.CLOSED, out, own)
    return out, own


def bench_neighbour_production():
    n = np.arange(0, 13)
    f = ca.neighbour_factor(n, (4, 7, 10))
    ref = [0, 0, 0, 0, 0.25, 0.5, 0.75, 1, 0.75, 0.5, 0.25, 0, 0]
    check('8 neighbour production', np.allclose(f, ref, atol=1e-12),
          'factor for 0..12 like neighbours (4, 7, 10): ' +
          ' '.join(f'{v:g}' for v in f))


def bench_reach():
    st = np.zeros((9, 9), np.int16)
    st[4, 4] = 1
    for x, y in ((2, 4), (6, 4), (4, 2), (4, 6)):
        st[x, y] = 1          # four like nodes two cells away
    far, _ = _full(st, 1, reach=2)
    near, _ = _full(st, 1, reach=1)
    check('9 per-factory squares', far[4, 4] == 1 and near[4, 4] == 0,
          f'node with 4 like nodes 2 cells away: reach 2 -> {far[4, 4]}, '
          f'reach 1 -> {near[4, 4]}')


def bench_depth_limit():
    s = PlatformSettings(on=True)
    f = Factory(name='o', sediment=1, max_rate=OLIG[0], extinction=OLIG[1],
                saturation=OLIG[2], max_depth='light')
    lim = CarbonatePlatform._max_depth(f, s)
    fac = math.tanh(I0 * math.exp(-OLIG[1] * lim) / OLIG[2])
    st = np.ones((9, 9), np.int16)
    res = []
    for d in (lim - 1.0, lim + 1.0):
        allowed = np.ones((9, 9, 2), np.bool_)
        allowed[:, :, 1] = np.full((9, 9), d) < lim
        out, _ = _full(st, 1, survive=(4, 24), allowed=allowed)
        res.append(int(out[4, 4]))
    check('10 depth limit', abs(fac - 1e-6) < 1e-9 and res == [1, 0],
          f'oligophotic limit {lim:.2f} m (factor {fac:.2e}); full block '
          f'1 m above -> {res[0]}, 1 m below -> {res[1]}')


def bench_exposure():
    st = np.ones((9, 9), np.int16)
    active = np.ones((9, 9), np.bool_)
    active[4, 4] = False
    out, _ = _full(st, 1, survive=(4, 24), active=active)
    kept = int(out[4, 4])
    # a dry node does not count: a node with 6 wet neighbours of 8
    st2 = np.zeros((9, 9), np.int16)
    st2[3:6, 3:6] = 1
    st2[4, 4] = 0
    act2 = np.ones((9, 9), np.bool_)
    act2[3, 3] = act2[5, 5] = False
    _, own = _full(st2, 1, survive=(0, 24), colonise=(0, 24), active=act2)
    # in the process: dormant keeps, empty empties
    import types
    s = PlatformSettings(on=True)
    s.factories = [Factory(name='a', sediment=1, max_rate=EUPH[0],
                           extinction=EUPH[1], saturation=EUPH[2])]
    for fa in s.factories:
        fa.survive, fa.colonise = (4, 24), (6, 24)
    res = {}
    for mode in ('dormant', 'empty'):
        s.on_exposure = mode
        cfg = types.SimpleNamespace(platform=s)
        p = CarbonatePlatform.__new__(CarbonatePlatform)
        p.cfg = cfg
        CarbonatePlatform.__init__(p, cfg, log=open(os.devnull, 'w'))
        p.state = np.ones((9, 9), np.int16)
        top = np.full((9, 9), -5.0)
        top[4, 4] = 1.0            # dry
        st_ = types.SimpleNamespace(top=top, wave_energy=np.zeros(0))
        p._move(st_, 0.0)
        res[mode] = int(p.state[4, 4])
    check('11 dry nodes', kept == 1 and own[4, 4] == 6 and
          res == {'dormant': 1, 'empty': 0},
          f'dry held node kept {kept}; 8 like neighbours, 2 dry: count '
          f'{own[4, 4]:g}; dormant -> {res["dormant"]}, '
          f'empty -> {res["empty"]}')


def bench_depth_weight():
    st = np.zeros((5, 5), np.int16)
    st[2, 3] = 1
    depth = np.zeros((5, 5))
    out = []
    for d in (0.5, 3.0, 5.0, 12.0):
        depth[2, 3] = d
        st[2, 2] = 1
        _, own = _full(st, 1, survive=(0, 24), depth=depth, limit=10.0)
        out.append(own[2, 2])
    ref = [1.0, 0.7, 0.5, 0.0]
    check('12 depth weighting', np.allclose(out, ref, atol=1e-12),
          'one neighbour 0.5, 3, 5, 12 m deeper, limit 10 m: counts ' +
          ', '.join(f'{v:g}' for v in out))


def bench_bell():
    g, w0, wd, sh = 0.3, 8.0, 4.0, 2.0
    f = Factory(name='b', sediment=1, max_rate=g, profile='bell',
                peak_depth=w0, width=wd, sharpness=sh)
    shape = pp.shape_array([f])
    a = np.array([g])
    z = np.zeros(1)
    tab = np.zeros((1, pp.TABLE))
    vals = [pp._rate(w, 0, a, z, np.ones(1), I0, np.zeros(1, np.bool_),
                     z, tab, shape) for w in (w0, w0 + wd, w0 - wd, 30.0)]
    ref = pp.bell_rate(np.array([w0, w0 + wd, w0 - wd, 30.0]), g, w0, wd,
                       sh)
    check('13 bell profile', abs(vals[0] - g) < 1e-12 and
          abs(vals[1] - g / 2) < 1e-12 and np.allclose(vals, ref,
                                                       atol=1e-14),
          f'peak {vals[0]:g}, one width deeper {vals[1]:g} and shallower '
          f'{vals[2]:g} m/ka, 30 m {vals[3]:.2e}')


def bench_wave_occupancy():
    import types
    s = PlatformSettings(on=True, occupancy='wave_energy')
    s.factories = [Factory(name=n, sediment=1, max_rate=0.5,
                           extinction=0.8, saturation=60.0,
                           wave_energy_optimum=o, max_depth=md)
                   for n, o, md in (('calm', 0.0, None), ('mid', 5.0, None),
                                    ('rough', 10.0, 3.0))]
    for fa in s.factories:
        fa.survive, fa.colonise = s.survive, s.colonise
    cfg = types.SimpleNamespace(platform=s)
    p = CarbonatePlatform.__new__(CarbonatePlatform)
    CarbonatePlatform.__init__(p, cfg, log=open(os.devnull, 'w'))
    p.state = np.zeros((5, 1), np.int16)
    top = np.array([[-2.0], [-2.0], [-2.0], [-5.0], [1.0]])
    erg = np.array([[1.0], [4.0], [9.0], [9.0], [9.0]])
    p._move(types.SimpleNamespace(top=top, wave_energy=erg), 0.0)
    got = p.state[:, 0].tolist()
    check('14 wave-energy occupancy', got == [1, 2, 3, 0, 0],
          f'energies 1, 4, 9 at 2 m; 9 at 5 m (below rough limit 3 m); '
          f'dry -> {got}')


# ---- active layer (Hidding et al. 2026, Sect. 2.4-3) ----

def _layer_run(eta, loose, d, a, k, dx, sea, rd, tl, dur, steps, wrap):
    """Steps of dur ka: break rd (m/ka) off the floor everywhere (supply
    without end), move, settle; returns eta, loose"""
    from sedarch.carbonatePlatform import transport as tr
    lam = math.log(2.0) / tl
    src = np.full(loose.shape, rd)
    work = np.empty_like(loose)
    settled = np.zeros_like(loose)
    for _ in range(steps):
        cmax = loose.max(axis=(1, 2)) + rd / lam
        nan = np.full(d.size, np.nan)
        m = tr.substeps(eta, sea, cmax, d, a, k, nan, nan, dx, dur,
                        (wrap, wrap))
        h = dur / m
        for _ in range(m):
            tr.advect(loose, eta, sea, d, a, k, nan, nan, dx, h, (wrap, wrap),
                      work)
            loose, work = work, loose
            eta -= rd * h * loose.shape[0]
            tr.settle(loose, src, lam, h, eta, settled)
    return eta, loose


def bench_equilibrium():
    """15. The loose layer settles to r t / ln 2 (eq. 9)"""
    rd, tl = 0.05, 2.5            # m/ka (50 m/Myr), ka
    eta = np.zeros((4, 1))
    loose = np.zeros((1, 4, 1))
    eta, loose = _layer_run(eta, loose, np.zeros(1), np.zeros(1),
                            np.ones(1), 100.0, 0.0, rd, tl, 1.0, 60, False)
    want = rd * tl / math.log(2.0)
    got = float(loose.mean())
    check('15 equilibrium loose layer', abs(got / want - 1) < 1e-6 and
          abs(float(eta.mean()) + got) < 1e-12,
          f'r {rd} m/ka, half-life {tl} ka: {got:.6f} m, r t/ln2 '
          f'{want:.6f} m; floor lowered by the same')


def bench_mass():
    """16. Nothing is lost or made by the transport"""
    from sedarch.carbonatePlatform import transport as tr
    rng = np.random.default_rng(3)
    for wrap in (True, False):
        eta = -5 - 3 * rng.random((30, 20))
        loose = rng.random((2, 30, 20))
        d = np.array([300.0, 50.0])
        a = np.array([20.0, 0.0])
        k = np.array([0.1, 0.1])
        ex = np.array([np.nan, 0.6])
        ey = np.array([np.nan, -0.8])
        a[1] = 15.0
        before = loose.sum(axis=(1, 2))
        out = np.empty_like(loose)
        m = tr.substeps(eta, 0.0, loose.max(axis=(1, 2)), d, a, k, ex, ey,
                        100.0, 1.0, (wrap, wrap))
        for _ in range(m):
            tr.advect(loose, eta, 0.0, d, a, k, ex, ey, 100.0, 1.0 / m,
                      (wrap, wrap), out)
            loose, out = out, loose
        err = float(np.max(np.abs(loose.sum(axis=(1, 2)) / before - 1)))
        check(f'16 mass kept ({"wrap" if wrap else "closed"} edges)',
              err < 1e-12 and loose.min() >= 0,
              f'{m} sub-steps, relative change {err:.1e}, least '
              f'{loose.min():.3f} m')


def bench_diffusivity():
    """17. The floor diffuses with D = d C (Hidding et al. 2026, Sect. 3):
    a low mound spreads with variance growing 2 D t; D against r t / ln 2
    times d and against their Table 2 (d = 5 m/yr)"""
    table = {(5, 1.0): 36565, (10, 1.0): 72237, (5, 2.5): 84136}
    dx, nx = 10.0, 400
    x = (np.arange(nx) - nx / 2) * dx
    d = np.array([5000.0])     # m/ka per unit slope (5 m/yr)
    for (rmyr, tl), tab in table.items():
        rd = rmyr / 1000.0     # m/ka
        c = rd * tl / math.log(2.0)
        bump = 0.05 * np.exp(-x ** 2 / (2 * 60.0 ** 2))
        eta = (-50.0 + bump)[:, None]
        loose = np.full((1, nx, 1), c)
        var0 = float((x ** 2 * bump).sum() / bump.sum())
        T = 200.0
        eta, loose = _layer_run(eta, loose, d, np.zeros(1), np.ones(1), dx,
                                0.0, rd, tl, 1.0, int(T), False)
        an = eta[:, 0] - np.median(eta[:, 0])
        var1 = float((x ** 2 * an).sum() / an.sum())
        D = (var1 - var0) / (2 * T) * 1000.0   # m2/Myr
        want = 5000.0 * c * 1000.0
        check(f'17 diffusivity r {rmyr} m/Myr, t {tl} ka',
              abs(D / want - 1) < 0.03,
              f'D {D:,.0f} m2/Myr; d r t/ln2 {want:,.0f}; their Table 2 '
              f'{tab:,} (ratio {D / tab:.3f})')


def bench_drift():
    """18. Shoreward speed A e^(-k w) tanh(k w) (Hidding et al. 2026,
    eq. 14): largest at k w = 0.7218 (sech^2 = tanh), 0.300 A there, 0
    on land; with no slope transport a mound of loose sediment on a
    ramp moves up the ramp"""
    from sedarch.carbonatePlatform import transport as tr
    k, A = 0.7218 / 20.0, 10.0 / 0.30
    w = np.linspace(0.01, 100, 100000)
    v = np.array([tr._onshore(x, A, k) for x in w])
    wm = w[np.argmax(v)]
    eta = (np.arange(60) * -0.5 - 1.0)[:, None]     # deepens to + x
    loose = np.zeros((1, 60, 1))
    loose[0, 40, 0] = 1.0
    out = np.empty_like(loose)
    nan = np.full(1, np.nan)
    for _ in range(200):
        tr.advect(loose, eta, 0.0, np.zeros(1), np.array([A * 1000]),
                  np.array([k]), nan, nan, 100.0, 0.001, (False, False),
                  out)
        loose, out = out, loose
    cm = float((np.arange(60) * loose[0, :, 0]).sum() / loose.sum())
    # a fixed direction, 270 deg (towards -x) on flat 10 m deep floor
    flat = np.full((60, 1), -10.0)
    lo2 = np.zeros((1, 60, 1))
    lo2[0, 30, 0] = 1.0
    ex, ey = tr.directions([Factory(drift_direction=270.0)])
    for _ in range(100):
        tr.advect(lo2, flat, 0.0, np.zeros(1), np.array([A * 1000]),
                  np.array([k]), ex, ey, 100.0, 0.001, (False, False),
                  out)
        lo2, out = out, lo2
    cw = float((np.arange(60) * lo2[0, :, 0]).sum() / lo2.sum())
    want = 30 - 100 * 0.001 * tr._onshore(10.0, A * 1000, k) / 100.0
    check('18 onshore speed', abs(wm - 20.0) < 0.01 and
          abs(v.max() / A - 0.300) < 0.001 and
          tr._onshore(-1.0, A, k) == 0.0 and cm < 40 and
          abs(cw - want) < 1e-6,
          f'peak at {wm:.2f} m ({v.max():.3f} m/yr, set 10 at 20 m as '
          f'their Fig. 14); up the slope: mound centre 40 -> {cm:.1f}; '
          f'to 270 deg on a flat floor: 30 -> {cw:.3f} (v t / dx '
          f'{want:.3f})')


def bench_edges_per_axis():
    """19. Edges per axis (CarboKitten's coast: mirrored in x, periodic in
    y): the automaton counts across the wrapped y edge and mirrors the x
    edge; loose sediment crosses the y edge only"""
    from sedarch.carbonatePlatform import transport as tr
    # a held node at (0, 0) with a block of 4 like nodes across the y
    # edge (rows ny-1, ny-2): it survives only if y wraps
    st = np.zeros((8, 8), np.int16)
    st[0, 0] = 1
    st[0:2, 6:8] = 1
    nf = 1
    reach = np.full(nf + 1, 2, np.int64)
    sv = np.tile(np.array([4.0, 10.0]), (nf + 1, 1))
    co = np.tile(np.array([99.0, 99.0]), (nf + 1, 1))
    allowed = np.ones((8, 8, nf + 1), np.bool_)
    active = np.ones((8, 8), np.bool_)
    out = np.empty_like(st)
    own = np.zeros((8, 8))
    res = []
    for mx, my in ((ca.MIRROR, ca.WRAP), (ca.MIRROR, ca.CLOSED)):
        ca.move_full(st, np.array([1], np.int16), reach, sv, co, allowed,
                     active, np.zeros((8, 8)), 0.0, mx, out, own, my)
        res.append((int(out[0, 0]), float(own[0, 0])))
    # loose sediment at the corner of a flat floor 10 m deep, drifting
    # towards -x and -y (azimuth 225)
    eta = np.full((6, 5), -10.0)
    c = np.zeros((1, 6, 5))
    c[0, 0, 0] = 1.0
    w = np.empty_like(c)
    ex, ey = tr.directions([Factory(drift_direction=225.0)])
    for _ in range(50):
        tr.advect(c, eta, 0.0, np.zeros(1), np.array([2000.0]),
                  np.array([0.1]), ex, ey, 100.0, 0.01, (False, True), w)
        c, w = w, c
    across_y = float(c[0, :, -1].sum())
    across_x = float(c[0, -1, :].sum())
    check('19 edges per axis', res[0] == (1, 6.0) and res[1][0] == 0 and
          abs(c.sum() - 1) < 1e-12 and across_y > 0 and across_x == 0,
          f'held corner node, y wrapped: {res[0][0]} ({res[0][1]:g} like '
          f'neighbours), y closed: {res[1][0]}; loose sediment across the '
          f'wrapped y edge {across_y:.3f} m, across the x edge {across_x:g}')


def bench_dry_land():
    """20. The drift needs water on both sides of a face: loose sediment
    on a wet node drifting towards a dry one stays in the water"""
    from sedarch.carbonatePlatform import transport as tr
    eta = np.full((5, 1), -5.0)
    eta[0, 0] = 1.0                      # dry land to the west
    c = np.zeros((1, 5, 1))
    c[0, 1:, 0] = 0.1
    w = np.empty_like(c)
    ex, ey = tr.directions([Factory(drift_direction=270.0)])
    for _ in range(400):
        tr.advect(c, eta, 0.0, np.zeros(1), np.array([2000.0]),
                  np.array([0.1]), ex, ey, 100.0, 0.01, (False, False), w)
        c, w = w, c
    check('20 no drift onto dry land', c[0, 0, 0] == 0.0 and
          abs(c.sum() - 0.4) < 1e-12 and c[0, 1, 0] > 0.39,
          f'dry node {c[0, 0, 0]:g} m, wet node next to it '
          f'{c[0, 1, 0]:.4f} m (all 0.4 m piled at the shore)')


def bench_statistics_by_hand():
    """21. The facies statistics on a record worked by hand: two nodes
    over six steps (0: no deposit)"""
    from sedarch.carbonatePlatform import statistics as st
    fac = np.array([[1, 2], [1, 0], [0, 2], [2, 2], [2, 1], [1, 0]])
    th = np.array([[1.0, 2], [2, 0], [0, 1], [3, 1], [1, 1], [4, 0]])
    comp = st.completeness(fac)              # 9 of 12
    prog, agg = st.progradation_aggradation(fac)
    # node 0: 1 1 2 2 1 -> same 2, different 2; node 1: 2 2 2 1 ->
    # same 2, different 1; changes with the hiatus: node 0 1-0 0-2 2-1,
    # node 1 2-0 0-2 2-1 1-0
    c = st.transitions(fac, 3)
    d = st.transitions_deposited(fac, 3)
    u = st.units(fac[:, 0], th[:, 0])        # 1+2, 3+1, 4
    u1 = st.units(fac[:, 1], th[:, 1])       # 2+1+1 (hiatus inside), 1
    ok = (comp == 0.75 and (prog, agg) == (3, 4) and
          c.tolist() == [[0, 0, 2], [2, 0, 0], [1, 2, 0]] and
          d.tolist() == [[0, 0, 0], [0, 0, 1], [0, 2, 0]] and
          u.tolist() == [3.0, 4.0, 4.0] and u1.tolist() == [4.0, 1.0])
    check('21 statistics by hand', ok,
          f'completeness {comp}, progradation {prog} / aggradation {agg}, '
          f'units {u.tolist()} and {u1.tolist()}, transitions with '
          f'hiatus {c.tolist()}, without {d.tolist()}')


def bench_ks():
    """22. The Kolmogorov-Smirnov test against an exponential: Q_KS at
    the 5 % critical value 1.358 is 0.050 (Press et al. 1992); a sample
    drawn from an exponential is not rejected, a uniform one is"""
    from sedarch.carbonatePlatform import statistics as st
    q = st.q_ks(1.358)
    g = np.random.default_rng(7)
    e = st.ks_exponential(g.exponential(2.0, 400))
    u = st.ks_exponential(g.uniform(1.0, 3.0, 400))
    check('22 Kolmogorov-Smirnov', abs(q - 0.050) < 0.001 and
          e[3] >= 0.10 and u[3] < 0.001,
          f'Q_KS(1.358) {q:.4f}; exponential sample of 400: mean '
          f'{e[1]:.3f}, D {e[2]:.3f}, p {e[3]:.3f}; uniform sample: D '
          f'{u[2]:.3f}, p {u[3]:.2e}')


def bench_order():
    """23. The order metrics of Burgess (2016): perfect asymmetric cycles
    of five facies thickening upward (50 units) give m = 1 and r = 2.18
    (his Table 1) and no shuffle reaches them; perfect symmetric cycles
    give m = 0.5; a random succession shows no evidence of order"""
    from sedarch.carbonatePlatform import statistics as st
    asym = np.array([1, 2, 3, 4, 5] * 10)
    th = np.tile(np.linspace(0.1, 1.0, 5), 10)
    n, m, pm, r, pr = st.order_test(asym, th, 5, 2000, 1)
    sym = st.markov_order(np.array([1, 2, 3, 4, 5, 4, 3, 2] * 6 + [1]), 5)
    g = np.random.default_rng(3)
    f = [1]
    while len(f) < 50:
        v = int(g.integers(1, 6))
        if v != f[-1]:
            f.append(v)
    q = st.order_test(np.array(f), g.uniform(0.1, 1.0, 50), 5, 2000, 1)
    check('23 order metrics', abs(m - 1) < 1e-12 and abs(r - 2.18) < 1e-12
          and pm == 0 and pr == 0 and abs(sym - 0.5) < 1e-12 and
          q[2] > 0.05 and q[4] > 0.10,
          f'asymmetric cycles: m {m:.3f}, pm {pm:.4f}, r {r:.3f}, pr '
          f'{pr:.4f} (Burgess: m 1, r 2.18); symmetric cycles m {sym:.3f} '
          f'(0.5); random: m {q[1]:.3f}, pm {q[2]:.3f}, r {q[3]:.3f}, pr '
          f'{q[4]:.3f}')


def bench_entropy():
    """24. Spatial entropy (Drummond and Dugan 1999): 0 for a uniform map,
    1 for a checkerboard, about 1 - sum p^2 = 0.75 for a random map of
    four equal states (Burgess 2013: about 0.7 at the random start)"""
    from sedarch.carbonatePlatform import statistics as st
    u = st.spatial_entropy(np.ones((20, 30), int), (True, True))
    i, j = np.indices((20, 30))
    c = st.spatial_entropy((i + j) % 2, (True, True))
    r = st.spatial_entropy(np.random.default_rng(5).integers(0, 4, (200, 200)),
                           (True, True))
    o = st.spatial_entropy(np.array([[1, 2], [1, 1], [3, 1]]))
    # open edges: pairs down x 1-1, 1-3, 2-1, 1-1 -> 2 of 4; across y
    # 1-2, 1-1, 3-1 -> 2 of 3: 4 of 7
    check('24 spatial entropy', u == 0 and c == 1 and abs(r - 0.75) < 0.01
          and abs(o - 4 / 7) < 1e-12,
          f'uniform {u}, checkerboard {c}, random four states {r:.4f} '
          f'(0.75), by hand {o:.4f} (4/7)')


def bench_onshore():
    """25-27. Onshore transport (Burgess et al. 2001; Xi and Burgess
    2022): a load crosses water deeper than its depth, fills a shallow
    node up to sea level and goes on; what finds no room stays at its
    source;
    the refracted path bends to the shallow side; entrainment needs the
    slope and flow stresses to pass drho g D sin(repose) (Warrlich et al.
    2002, eq. 20)"""
    from sedarch.carbonatePlatform import transport as tr
    # one column, sea at 0: depths 5, 3, 0.3, 0.4, 2 (rows 0-4 landward)
    z = np.array([[-5.0, -3.0, -0.3, -0.4, -2.0]])
    moved = np.zeros((1, 5, 1))
    moved[0, 0, 0] = 1.0
    out = np.zeros((1, 5, 1))
    zz = z.copy()
    tr.onshore(moved, zz, 0.0, np.zeros((1, 5)), np.full((1, 5), 0.5),
               False, 0.2, False, False, out)
    # row 2 fills 0.3, row 3 fills 0.4, row 4 (2 m deep, over 0.5) is
    # crossed: the 0.3 left finds no room and stays at its source
    exp = [0.3, 0, 0.3, 0.4, 0]
    ok = np.allclose(out[0, :, 0], exp) and abs(out.sum() - 1) < 1e-12 \
        and np.allclose(zz - z, out[:, :, 0])
    check('25 onshore transport, straight', ok,
          f'laid {np.round(out[0, :, 0], 3).tolist()} ({exp}), total '
          f'{out.sum():.3f} of 1')
    # storm: a depth of -0.2 crosses the 0.3/0.4 m shallows and lays on
    # land up to 0.2 m above sea level; rows 3-4 stand above that, so
    # the 0.9 left stays at its source
    z2 = np.array([[-5.0, -0.3, 0.1, 0.5, 0.5]])
    out = np.zeros((1, 5, 1))
    zz = z2.copy()
    tr.onshore(moved, zz, 0.0, np.zeros((1, 5)), np.full((1, 5), -0.2),
               False, 0.2, False, False, out)
    exp2 = [0.9, 0, 0.1, 0, 0]
    ok2 = np.allclose(out[0, :, 0], exp2)
    storm = np.round(out[0, :, 0], 3).tolist()
    # refraction: water deepening to +x (more speed on that side) bends
    # the path to -x, towards the shallows
    nx, ny = 7, 6
    w = np.tile(np.linspace(1.0, 7.0, nx)[:, None], (1, ny))
    zr = -w
    zr[:, -1] = -0.3  # a shallow landward row where the path ends
    v = tr.wave_speed(w, 50.0)
    mv = np.zeros((nx, ny, 1))
    mv[3, 0, 0] = 0.1
    out = np.zeros((nx, ny, 1))
    tr.onshore(mv, zr.copy(), 0.0, v, np.full((nx, ny), 0.5), True,
               1 / 0.2, False, False, out)
    ix = int(np.argmax(out[:, :, 0].sum(axis=1)))
    vflat = tr.wave_speed(np.full((nx, ny), 4.0), 50.0)
    out2 = np.zeros((nx, ny, 1))
    zf = -np.full((nx, ny), 4.0)
    zf[:, -1] = -0.3
    tr.onshore(mv, zf, 0.0, vflat,
               np.full((nx, ny), 0.5), True, 1 / 0.2, False, False, out2)
    ix2 = int(np.argmax(out2[:, :, 0].sum(axis=1)))
    c = float(tr.wave_speed(np.array(1e6), 50.0))
    check('26 onshore transport, storm and refraction',
          ok2 and ix < 3 and ix2 == 3 and
          abs(c - np.sqrt(9.81 * 50 / (2 * np.pi))) < 1e-9,
          f'storm laid {storm} ({exp2}); path from x 3 ends at x {ix} on the '
          f'deepening ramp (< 3), x {ix2} on the flat (3); deep-water speed '
          f'{c:.3f} m/s')
    # entrainment threshold: 0.5 mm grains, repose 30 deg
    from sedarch.carbonatePlatform.settings import DRHO
    dg = DRHO * 9.81 * 0.0005
    te = dg * np.sin(np.radians(30))
    below = dg * 0.4 + 0.0 < te
    above = dg * 0.6 > te
    flow = dg * 0.1 + 5.0 * np.exp(-2 / 10) > te
    check('27 entrainment threshold', below and above and flow,
          f'tau_e {te:.3f} Pa: slope 0.4 stays ({dg * 0.4:.3f}), 0.6 goes '
          f'({dg * 0.6:.3f}), slope 0.1 + 5 Pa flow at 2 m goes '
          f'({dg * 0.1 + 5 * np.exp(-0.2):.3f})')


def bench_tidal_classes():
    """28. Peritidal classes of the statistics (Xi and Burgess 2022): with
    tidal_range 1 m, a deposit left under 0.4 m of water is intertidal,
    one above sea level supratidal, one under 3 m keeps its factory"""
    from sedarch.carbonatePlatform.process import CarbonatePlatform
    from types import SimpleNamespace as N
    p = CarbonatePlatform.__new__(CarbonatePlatform)
    p.cfg = N(platform=N(tidal_range=1.0, statistics_threshold=0.001,
                         factories=[0, 0, 0]))
    amt = np.array([[0.0, 1.0, 0.0]] * 4)
    net = np.array([1.0, 1.0, 1.0, 0.0])
    w = np.array([3.0, 0.4, -0.2, 0.4])
    got = p._facies(amt, net, w).tolist()
    p.cfg.platform.tidal_range = 0.0
    off = p._facies(amt, net, w).tolist()
    check('28 peritidal classes', got == [2, 4, 5, 0] and off == [2, 2, 2, 0],
          f'tidal_range 1: {got} ([2, 4, 5, 0]); off: {off} ([2, 2, 2, 0])')


def bench_preserved():
    """29. Steps laying 2, -1, 3, -5, 1 m leave 0, 0, 0, 0, 1 m (all but
    the last eroded, the last on a base 1 m under the start); 1, 1, -0.5,
    2 leave 1, 0.5, 0, 2"""
    from sedarch.carbonatePlatform.seismic import preserved
    a = preserved(np.array([[2.0], [-1], [3], [-5], [1]])).ravel().tolist()
    b = preserved(np.array([[1.0], [1], [-0.5], [2]])).ravel().tolist()
    check('29 preserved layers', a == [0, 0, 0, 0, 1] and
          b == [1, 0.5, 0, 2], f'{a}, {b}')


def bench_compaction():
    """30. Solid kept, and one layer of 300 m of grainstone under 2000 m
    compacts as 50 layers of 6 m"""
    from sedarch.carbonatePlatform.seismic import compact
    phi0 = [0.40, 0.45, 0.55, 0.65, 0.70, 0.65]
    c = [a * 1e-3 for a in (0.10, 0.25, 0.40, 0.50, 0.55, 0.60)]
    rng = np.random.default_rng(3)
    h = rng.uniform(0, 20, (40, 5))
    tex = rng.uniform(0, 1, (40, 6, 5))
    hc, phi, mid, solid = compact(h, tex, phi0, c, np.full(5, 2000.0))
    err = float(np.abs((1 - phi) * hc - solid).max())
    one = np.zeros((1, 6, 1))
    one[0, 1, 0] = 1
    many = np.zeros((50, 6, 1))
    many[:, 1, 0] = 1
    h1 = compact(np.array([[300.0]]), one, phi0, c, [2000.0])[0].sum()
    h50 = compact(np.full((50, 1), 6.0), many, phi0, c, [2000.0])[0].sum()
    check('30 compaction', err < 1e-9 and abs(h1 - h50) < 1e-6,
          f'solid error {err:.1e} m; 300 m of grainstone under 2000 m: '
          f'{h1:.4f} m in one layer, {h50:.4f} m in 50')


def bench_meteoric():
    """31. Layers of 5 m; the surface is above sea level for 2 ka in steps
    3 and 6; a layer counts from its own step while less than 12 m lie on
    it (that step and the two after): layers 1-3 see the exposure of step
    3, layers 4-6 that of step 6, 2 ka each"""
    from sedarch.carbonatePlatform.seismic import exposure_time
    h = np.full((6, 1), 5.0)
    ex = np.zeros((6, 1))
    ex[2] = ex[5] = 2.0
    got = exposure_time(h, ex, 12.0).ravel().tolist()
    want = [2.0] * 6
    check('31 exposure time', got == want, f'{got} ({want})')


def bench_inclusions():
    """32. Sphere limit, dilute slope, Hashin-Shtrikman bound, Gassmann"""
    from sedarch.carbonatePlatform import seismic as sm
    km, gm = 76.8, 32.0
    p, q = sm.spheroid_pq(km, gm, 0.9999)
    ps, qs = sm.sphere_pq(km, gm)
    lim = max(abs(p - ps) / ps, abs(q - qs) / qs)
    phi = 1e-4
    k, g = sm.dry_frame(np.array([km]), np.array([gm]), [np.array([phi])],
                       [0.15])
    p15, q15 = sm.spheroid_pq(km, gm, 0.15)
    dilute = max(abs((km - k[0]) / (km * phi) - p15) / p15,
                 abs((gm - g[0]) / (gm * phi) - q15) / q15)
    over = 0.0
    for phi in (0.05, 0.1, 0.2, 0.3):
        k, g = sm.dry_frame(np.array([km]), np.array([gm]),
                           [np.array([phi])], [0.8])
        khs = km + phi / (-1.0 / km + (1 - phi) / (km + 4 / 3 * gm))
        over = max(over, float(k[0] - khs))
    kf, phi = 2.8, 0.2
    g1 = float(sm.gassmann(km, km, kf, phi))
    g0 = float(sm.gassmann(0.0, km, kf, phi))
    reuss = 1 / (phi / kf + (1 - phi) / km)
    check('32 inclusion model', lim < 1e-7 and dilute < 1e-3 and
          over <= 0 and abs(g1 - km) < 1e-9 and abs(g0 - reuss) < 1e-9,
          f'sphere limit {lim:.1e}; dilute slope off by {dilute:.1e}; '
          f'above the HS bound by {max(over, 0):.1e} GPa; Gassmann '
          f'{g1:.4f} ({km}) and {g0:.4f} ({reuss:.4f}) GPa')


def _wedge_model(thick, q):
    from sedarch.carbonatePlatform import seismic as sm
    n = len(thick)
    top = np.full((1, n), 500.0)
    base = top + np.asarray(thick)[None, :]
    host = 2500.0
    rho = 0.31 * 4500.0 ** 0.25
    return sm.EarthModel(np.arange(n) * 25.0, top, base,
                         np.full((1, n), 4500.0), np.full((1, n), 2500.0),
                         np.full((1, n), rho), q), host


def bench_wedge():
    """33. Wedge tuning at 30 Hz"""
    from sedarch.carbonatePlatform import seismic as sm
    from sedarch.carbonatePlatform.settings import SeismicSettings
    q = SeismicSettings()
    host = 2500.0
    q.values.update(water_depth=0.0, clastic_velocity=host,
                    clastic_gradient=0.0, clastic_max_velocity=host,
                    basement=(host, (host - 1360) / 1.16,
                              0.31 * host ** 0.25))
    thick = np.arange(1.0, 81.0)
    em, _ = _wedge_model(thick, q)
    t, d = sm.level1(em, 30.0, 0.0005, 0.0001)
    top = em.time_of(np.full((1, len(thick)), 500.0))[0]
    amp = np.array([np.abs(d[(t > a - 0.003) & (t < a + 0.003), j]).max()
                    for j, a in enumerate(top)])
    got = float(thick[np.argmax(amp)])
    # the Ricker's own tuning: largest |w(t) - w(t - tau)|
    tt = np.arange(-0.1, 0.1, 1e-5)
    w = lambda x: (1 - 2 * (math.pi * 30 * x) ** 2) * np.exp(
        -(math.pi * 30 * x) ** 2)
    taus = np.arange(0.0005, 0.04, 1e-5)
    a = [np.abs(w(tt) - w(tt - u)).max() for u in taus]
    want = 4500.0 * taus[int(np.argmax(a))] / 2
    check('33 wedge tuning', abs(got - want) <= 1.0,
          f'largest top amplitude at {got:.0f} m; the Ricker gives '
          f'{want:.1f} m (lambda / 4 = 37.5 m; Li and AlKawai: 30 m)')


def bench_psf():
    """34. Point-spread image of a flat and of dipping reflectors, traces
    every 5 m (at 25 m a 30 Hz image aliases dips over about 50 degrees,
    as Li and AlKawai note)"""
    from types import SimpleNamespace as N
    from sedarch.carbonatePlatform import seismic as sm
    nx, nz, dx = 400, 1200, 5.0
    x = np.arange(nx) * dx
    z = np.arange(nz) + 0.5

    def image(dip):
        line = 600 + math.tan(math.radians(dip)) * (x - x[nx // 2])
        imp = np.where(z[:, None] > line[None, :], 1.5, 1.0)
        em = N(impedance=imp, vp=np.full((nz, nx), 3000.0), dz=1.0, x=x)
        img = sm.level2_depth(em, 30.0, 45.0, 400.0)
        return float(np.abs(img[:, nx // 2 - 10:nx // 2 + 10]).max())
    flat = image(0.0)
    r = 0.5 / 2.5
    a20, a60 = image(20.0) / flat, image(60.0) / flat
    check('34 point-spread imaging', abs(flat - r) < 0.01 * r and
          a20 > 0.9 and a60 < 0.03,
          f'flat {flat:.4f} (reflection coefficient {r}), dip 20 deg '
          f'{a20:.3f} of flat, dip 60 deg {a60:.3f} (Li and AlKawai: '
          '0.01)')


def bench_steepest():
    """35-37. Steepest-slope transport (CarboCATLite): a flow down a
    steep slope goes to its foot; on a gentle reach it lays half at a
    time where it is until under the stop; where it ends it fills to sea
    level and spills into the neighbours; nothing is lost on a random
    floor, a flow that cannot start stays"""
    from sedarch.carbonatePlatform import transport as tr

    def run(moved, z, sea, grad, cont, keep=0.5, stop=0.01, dx=10.0,
            wx=False, wy=False, seed=1, drop=0.0):
        out = np.zeros(moved.shape)
        stuck = np.zeros(moved.shape)
        zz = z.copy()
        tr.steepest(moved, zz, sea, np.array([grad]), np.array([drop]),
                    np.array([cont]),
                    keep, stop, dx, wx, wy, seed, out, stuck)
        return out, stuck, zz
    moved = np.zeros((4, 1, 1))
    moved[0, 0, 0] = 0.2
    z = np.array([[0.0], [-10.0], [-20.0], [-30.0]]) - 1.0
    out, stuck, _ = run(moved, z, 0.0, 0.3, 0.0)
    foot = np.allclose(out[:, 0, 0], [0, 0, 0, 0.2])
    z = np.array([[0.0], [-5.0], [-5.5], [-6.0]]) - 1.0
    out2, _, _ = run(moved, z, 0.0, 0.3, 0.0)
    gentle = np.allclose(out2[:, 0, 0], [0, 0.2, 0, 0])
    _, held, _ = run(moved, z, 0.0, 0.3, 0.0, drop=5.0)
    gentle = gentle and held[0, 0, 0] == 0.2   # a drop of 5 m: no start
    z = np.array([[0.0], [-10.0], [-10.0], [-10.0]]) - 1.0
    out3, _, _ = run(moved, z, 0.0, 0.3, 0.9)
    # an equal neighbour does not draw it on: half is laid at node 1
    # first, which then stands higher than node 2 (CarboCATLite)
    level = abs(out3[1, 0, 0] - 0.1) < 1e-12 and abs(out3.sum() - 0.2) \
        < 1e-12
    check('35 steepest flow, steep and gentle', foot and gentle and level,
          f'steep: {np.round(out[:, 0, 0], 3).tolist()} (all 0.2 at the '
          f'foot); gentle reach: {np.round(out2[:, 0, 0], 3).tolist()} '
          '(0.1, 0.05, ... 0.00625 laid at node 1); start_drop 5 m: '
          f'stays; onto a level floor, carry-on chance 0.9: '
          f'{np.round(out3[:, 0, 0], 3).tolist()} (an equal neighbour '
          'does not draw it on: 0.1 laid at node 1 first)')
    moved = np.zeros((3, 1, 1))
    moved[0, 0, 0] = 0.6
    z = np.array([[-0.1], [-0.5], [-0.3]])
    out, _, zz = run(moved, z, 0.0, 0.3, 0.0, dx=1.0)
    cap = np.allclose(out[:, 0, 0], [0, 0.5, 0.1]) and zz.max() <= 1e-12
    check('36 steepest flow, sea-level cap', cap,
          f'laid {np.round(out[:, 0, 0], 3).tolist()} ([0, 0.5, 0.1]: '
          'node 1 to sea level, 0.1 spilt into node 2)')
    rng = np.random.default_rng(5)
    z = -5.0 + 3.0 * rng.normal(size=(30, 20))
    moved = rng.random((30, 20, 1)) * 0.3
    out, stuck, _ = run(moved, z, 0.0, 0.05, 0.7, wx=True, wy=True)
    err = abs(out.sum() + stuck.sum() - moved.sum())
    flat = np.zeros((3, 3))
    m1 = np.zeros((3, 3, 1))
    m1[1, 1, 0] = 0.4
    o1, s1, _ = run(m1, flat - 1.0, 0.0, 0.3, 0.7)
    check('37 steepest flow, mass and no start', err < 1e-12 and
          o1.sum() == 0 and s1[1, 1, 0] == 0.4,
          f'random floor: lost {err:.1e}, started from '
          f'{int((stuck == 0).sum() - (moved == 0).sum())} of {moved.size} '
          f'nodes; flat floor: 0.4 stays')


def bench_cross():
    """38-41. Cross-platform transport (Masiero et al. 2020, the 2025
    CarboCAT; gravity flows after Lobyte3D, Burgess et al. 2019): the
    current stress law, a suspended trail in still water, bedload carried
    off the platform top into still water, gravity flow speeds by hand,
    a flow that runs down a slope and spreads as a lobe, and mass kept
    on a random floor"""
    from sedarch.carbonatePlatform import crossplatform as cp
    z = np.array([[1.0], [-2.0], [-9.0], [-20.0]])
    cur, mag, ux, uy = cp.stresses(z, 0.0, 100.0, False, False, 20.0,
                                   1000.0, 10.0)
    want = [0.0, 20 * np.tanh(np.exp(-0.002)), 20 * np.tanh(np.exp(-0.009)),
            0.0]
    law = np.allclose(cur[:, 0], want) and np.all(ux[:, 0] > 0.99)
    check('38 cross-platform current stress', law,
          f'{np.round(cur[:, 0], 3).tolist()} Pa on land, at 2, 9 and 20 m '
          '(20 tanh(e^(-0.001 w)) above 10 m, 0 below and on land); the '
          'slope vector points down the slope')

    def run(moved, z, cur, slope, ux, uy, cx, cy, grain, susp, seed=1,
            wx=False, wy=False):
        nf = moved.shape[2]
        out = np.zeros(moved.shape)
        stuck = np.zeros(moved.shape)
        grav = np.zeros(moved.shape)
        lost = np.zeros(nf)
        crit = 1685.0 * 9.81 * grain * np.sin(np.radians(20.0))
        cx = np.full(z.shape, float(cx))
        cy = np.full(z.shape, float(cy))
        cp.currents(moved, z, 0.0, cur, slope, ux, uy, cx, cy, grain, crit,
                    susp, 0.01, 0.3, 0.1, wx, wy, seed, out, stuck, grav,
                    lost, np.ones(nf), np.zeros(nf), 0.0025, 100.0)
        return out, stuck, grav, lost
    # suspension: a row, current on the first two nodes, still water on
    nx = 12
    z = np.full((nx, 1), -5.0)
    cur = np.zeros((nx, 1))
    cur[:2] = 15.0
    zero = np.zeros((nx, 1))
    moved = np.zeros((nx, 1, 1))
    moved[0, 0, 0] = 1.0
    out, stuck, grav, lost = run(moved, z.copy(), cur, zero, zero, zero,
                                 1.0, 0.0, np.array([5e-5]),
                                 np.array([True]))
    trail = out[:, 0, 0]
    geo = [0, 0] + [0.3 * 0.7 ** k for k in range(6)]
    ok = np.allclose(trail[:8], geo) and abs(trail.sum() + lost.sum()
                                             - 1.0) < 1e-12
    check('39 cross-platform suspension trail', ok,
          f'laid {np.round(trail, 3).tolist()} (0.3 of the load in each '
          f'still cell, 0.7^k; all once under 0.1 m), off the grid '
          f'{lost[0]:.3f}')
    # bedload: platform top 2 m deep with current, then 30 m deep still
    z = np.full((nx, 1), -30.0)
    z[:5] = -2.0
    cur = np.where(z > -10.0, 15.0, 0.0)
    moved = np.zeros((nx, 1, 1))
    moved[0, 0, 0] = 0.5
    out, stuck, grav, lost = run(moved, z.copy(), cur, zero, zero, zero,
                                 1.0, 0.0, np.array([5e-4]),
                                 np.array([False]))
    first = int(np.nonzero(out[:, 0, 0])[0][0])
    check('40 cross-platform bedload', first == 5 and
          abs(out.sum() - 0.5) < 1e-12,
          f'0.5 m of 0.5 mm grains from node 0 laid at node {first}, the '
          'first in still water off the platform top (critical stress '
          f'{1685 * 9.81 * 5e-4 * np.sin(np.radians(20)):.2f} Pa against '
          '15 Pa)')
    # gravity flows: speeds by hand, then a run down a ramp and a lobe
    u6 = np.sqrt(cp._flow_factor(2.0, 2.5e-4, 0.07, 0.1) * 0.1)
    u7 = np.sqrt(cp._flow_factor(2.0, 2.5e-4, 0.2, 0.1) * 0.1)
    by6 = np.sqrt(8 * 9.81 * 0.07 * 2.0 * 0.1 / (0.04 * 1.43))
    by7 = 5 * (2.0 / 2.5e-4) ** (1 / 6) * np.sqrt(9.81 * 2.0 * 0.1)
    # the energy height over many moves: the steady speed on a long slope,
    # and a 5 m flow at 10 m/s that slows on a flat floor
    gw = 9.81 * 0.07 * (2710 - 1025) / 1025
    k2 = cp._flow_factor(2.0, 2.5e-4, 0.07, 0.1)
    us = 0.0
    for _ in range(200):
        us = cp._move_speed(us * us / (2 * gw) + 10.0, 100.0, k2, gw)
    k5 = cp._flow_factor(5.0, 2.5e-4, 0.07, 0.1)
    uf = [10.0]
    while uf[-1] > 3.0 and len(uf) < 1000:
        uf.append(cp._move_speed(uf[-1] ** 2 / (2 * gw), 100.0, k5, gw))
    nf = int(np.ceil(np.log((10 / 3) ** 2) / np.log(1 + 200 * gw / k5)))
    nx, ny = 41, 21
    x = np.arange(nx) * 100.0
    zz = np.where(x < 1500, -20.0 - 0.15 * x, -245.0 - 0.001 * (x - 1500))
    z = np.tile(zz[:, None], (1, ny))
    g = np.zeros((nx, ny, 1))
    g[0, 10, 0] = 5.0
    out = np.zeros(g.shape)
    lost = np.zeros(1)
    cp.gravity(g, z, 0.0, 100.0, np.array([2.5e-4]), 0.07, 0.1, 3.0, 0.3,
               0.0, 10.0, 0.1, False, False, 1, out, lost)
    d = out[:, :, 0]
    xs = (d.sum(1) * x).sum() / d.sum()
    yc = (d.sum(0) * np.arange(ny)).sum() / d.sum()
    ok = (abs(u6 - by6) < 1e-12 and abs(u7 - by7) < 1e-12
          and abs(us - by6) < 1e-9 and len(uf) - 1 == nf
          and abs(d.sum() + lost.sum() - 5.0) < 1e-9 and xs > 1500
          and d[:15].sum() == 0 and abs(yc - 10) < 0.25)
    check('41 gravity flow speeds and lobe', ok,
          f'eq. 6 {u6:.3f} m/s, eq. 7 {u7:.3f} m/s (by hand {by6:.3f}, '
          f'{by7:.3f}); after 200 moves on that slope {us:.3f} m/s; 5 m '
          f'at 10 m/s on a flat floor is under 3 m/s after {len(uf) - 1} '
          f'moves (by hand {nf}); 5 m down a 0.15 ramp: nothing laid on it, the lobe '
          f'centred at {xs:.0f} m beyond its foot at 1500 m, '
          f'{int((d > 0).sum())} cells, across the flow centred at '
          f'{yc:.2f} (source 10), '
          f'lost {abs(d.sum() - 5.0):.1e}')
    rng = np.random.default_rng(3)
    z = -8.0 + 6.0 * rng.normal(size=(30, 25))
    cur, mag, ux, uy = cp.stresses(z, 0.0, 100.0, True, False, 20.0,
                                   1000.0, 10.0)
    moved = rng.random((30, 25, 2)) * 0.3
    grain = np.array([5e-4, 5e-5])
    out, stuck, grav, lost = run(moved, z.copy(), cur, mag, ux, uy, 0.6,
                                 0.8, grain, np.array([False, True]),
                                 wx=True)
    o2 = np.zeros(moved.shape)
    l2 = np.zeros(2)
    cp.gravity(grav, z.copy(), 0.0, 100.0, grain, 0.07, 0.1, 3.0, 0.3, 0.0,
               10.0, 0.1, True, False, 2, o2, l2)
    err = abs(out.sum() + stuck.sum() + grav.sum() + lost.sum()
              - moved.sum())
    err2 = abs(o2.sum() + l2.sum() - grav.sum())
    check('42 cross-platform mass', err < 1e-9 and err2 < 1e-9,
          f'random floor: currents {err:.1e}, gravity flows {err2:.1e} '
          f'(laid {out.sum():.2f}, stuck {stuck.sum():.2f}, gravity '
          f'{grav.sum():.2f}, off the grid {lost.sum():.2f} m)')


def bench_trajectory():
    """43. Platform-top trajectory (the 2025 CarboCAT): the cutoff depth
    of a light curve by hand, connected areas with 8 neighbours, and the
    backstepping time and distance of a platform top of 60 x 40 cells
    that loses a column from its east side every second step for 80
    steps (its centroid steps west half a cell at a time); a centroid that
    jitters within half a cell of the start in 12 directions for 30 steps,
    then moves 0.2 cell north a step for 100 steps: BsD 20 cells (the
    jitter has no resolved direction); a path of 60 steps of 0.3 cell
    toward 80 degrees that bends to 140 degrees for 20 more: BsD its net
    move by hand; a largest pinnacle that wanders 3 cells from the start
    over a fan of 140 degrees: no backstep, BsD 1 cell"""
    from sedarch.carbonatePlatform import trajectory as tj
    import math
    rate = lambda w: 0.25 * math.tanh(2000 * math.exp(-0.06 * w) / 70)
    d = tj.cutoff_depth(rate, 0.1)
    by_hand = math.log(2000 / (70 * math.atanh(0.4))) / 0.06
    m = np.zeros((6, 5), bool)
    m[0, 0] = m[1, 1] = m[2, 2] = True    # a diagonal: one area
    m[4, 4] = True
    c, a, x, y = tj.largest_area(m)
    diag = c == 2 and a == 3 and x == 1 and y == 1
    nx, ny, steps = 80, 50, 80
    area, cx, cy = [], [], []
    for k in range(steps):
        w = 60 - k // 2
        mk = np.zeros((nx, ny), bool)
        mk[0:w, 5:45] = True
        c, a, x, y = tj.largest_area(mk)
        area.append(a * 0.01)              # 100 m cells: 0.01 km2
        cx.append(x)
        cy.append(y)
    bst, ti, bsd, di, bsm = tj.backstepping(np.array(area), np.array(cx),
                                            np.array(cy), 0.001, nx, ny,
                                            0.01)
    want_t = 40 * 0.01 / 0.001              # 0.4 km2 a step of 1 ka
    want_d = (60 - (60 - 79 // 2)) / 2      # 19.5 cells
    ok = (abs(d - by_hand) < 1e-6 and diag and abs(bst - want_t) < 1e-6
          and ti >= 20 and ti % 2 == 0 and abs(bsd - want_d) < 1e-9
          and di == steps - 1
          and abs(bsm - (want_d / nx) * (bst / (nx * ny * 0.01))) < 1e-12)
    ang = np.radians(np.arange(30) * 30.0)
    jx = np.concatenate([[50.0], 50 + 0.5 * np.cos(ang), np.full(100, 50.0)])
    jy = np.concatenate([[50.0], 50 + 0.5 * np.sin(ang),
                         50 + 0.2 * np.arange(1, 101)])
    ja = np.full(len(jx), 10.0)
    jd = tj.backstepping(ja, jx, jy, 0.01, 100, 100, 0.01)[2]
    ok = ok and abs(jd - 20.0) < 1e-9
    az = np.radians(np.r_[np.full(60, 80.0), np.full(20, 140.0)])
    px = 50 + np.r_[0.0, np.cumsum(0.3 * np.cos(az))]
    py = 50 + np.r_[0.0, np.cumsum(0.3 * np.sin(az))]
    net = math.hypot(px[-1] - 50, py[-1] - 50)
    bd = tj.backstepping(np.full(len(px), 10.0), px, py, 0.01, 100, 100,
                         0.01)[2]
    ok = ok and abs(bd - net) < 1e-9
    fan = np.radians(np.linspace(-100.0, 39.0, 140))
    fx = np.r_[50.0, 50 + 3 * np.cos(fan)]
    fy = np.r_[50.0, 50 + 3 * np.sin(fan)]
    fd = tj.backstepping(np.full(len(fx), 10.0), fx, fy, 0.01, 100, 100,
                         0.01)[2]
    ok = ok and fd == 1.0
    check('43 platform-top trajectory', ok,
          f'cutoff {d:.3f} m (by hand {by_hand:.3f}); a diagonal is one '
          f'area; BsT {bst:g} km2/My at step {ti} (400: 0.4 km2 lost in a '
          f'step of 1 ka, after step 20), BsD {bsd:g} cells at step {di} '
          f'(19.5: the centroid of the last step, west of the first), '
          f'BsM {bsm:.4g}; after jitter in 12 directions BsD {jd:g} '
          f'cells (20); a bent path BsD {bd:.3f} cells (net move '
          f'{net:.3f}); a wandering pinnacle BsD {fd:g} cell (1)')


def bench_colonise_by():
    """44. colonise_by: an empty column between a column of factory 1 and
    one of factory 2 goes to factory 1 by priority (it comes first) and to
    factory 2 by production (it makes more there)"""
    from sedarch.carbonatePlatform import automaton as ca
    st = np.zeros((7, 7), np.int16)
    st[:, :3] = 1
    st[:, 4:] = 2
    reach = np.full(3, 2, np.int64)
    surv = np.tile([4.0, 10.0], (3, 1))
    col = np.tile([3.0, 24.0], (3, 1))
    allowed = np.ones((7, 7, 3), np.bool_)
    act = np.ones((7, 7), np.bool_)
    dep = np.zeros((7, 7))
    own = np.zeros((7, 7))
    o1 = np.empty_like(st)
    o2 = np.empty_like(st)
    ca.move_full(st, np.array([1, 2]), reach, surv, col, allowed, act, dep,
                 0.0, 0, o1, own, 0)
    rate = np.zeros((7, 7, 3))
    rate[:, :, 1] = 1.0
    rate[:, :, 2] = 2.0
    ca.move_full(st, np.array([1, 2]), reach, surv, col, allowed, act, dep,
                 0.0, 0, o2, own, 0, rate)
    ok = (o1[:, 3] == 1).all() and (o2[:, 3] == 2).all()
    check('44 colonise_by', ok, f'by priority {o1[3, 3]} (1), by '
          f'production {o2[3, 3]} (2)')


def bench_covered_nodes():
    """45. covered_nodes: a held node with 5 like neighbours survives (4 to
    10) but, once transport laid on it, needs the colonise range (6 to 10)
    and empties; with 7 like neighbours it keeps its factory either way"""
    from sedarch.carbonatePlatform import automaton as ca
    st = np.zeros((9, 9), np.int16)
    st[4, 4] = 1
    for a, b in ((2, 2), (2, 3), (2, 4), (2, 5)):
        st[a, b] = 1                       # with (6, 4): 5 round (4, 4)
    st[6, 4] = 1
    for a, b in ((7, 2), (7, 3), (7, 4), (7, 5), (7, 6), (8, 4), (8, 3)):
        st[a, b] = 1                       # with (4, 4): 8 round (6, 4)
    reach = np.full(2, 2, np.int64)
    surv = np.tile([4.0, 10.0], (2, 1))
    col = np.tile([6.0, 10.0], (2, 1))
    allowed = np.ones((9, 9, 2), np.bool_)
    act = np.ones((9, 9), np.bool_)
    dep = np.zeros((9, 9))
    own = np.zeros((9, 9))
    o1 = np.empty_like(st)
    o2 = np.empty_like(st)
    cov = np.zeros((9, 9), np.bool_)
    cov[4, 4] = cov[6, 4] = True
    ca.move_full(st, np.array([1]), reach, surv, col, allowed, act, dep,
                 0.0, 2, o1, own, 2)
    ca.move_full(st, np.array([1]), reach, surv, col, allowed, act, dep,
                 0.0, 2, o2, own, 2, None, cov)
    n5 = (st[2:7, 2:7] == 1).sum() - 1
    n8 = (st[4:9, 2:7] == 1).sum() - 1
    ok = (n5 == 5 and n8 == 8 and o1[4, 4] == 1 and o2[4, 4] == 0
          and o1[6, 4] == 1 and o2[6, 4] == 1)
    check('45 covered_nodes', ok, f'(4,4): {n5} neighbours, survive '
          f'{o1[4, 4]}, covered {o2[4, 4]} (1, 0); (6,4): {n8} neighbours, '
          f'{o1[6, 4]}, {o2[6, 4]} (1, 1)')



def bench_abandon():
    """46: abandon_below empties the held nodes under water whose
    community would make less than it (m/ka) at their depth; a node capped
    by its room (at sea level) and a dry node stay, as do the nodes of a
    factory without the threshold"""
    import types
    s = PlatformSettings(on=True)
    s.factories = [Factory(name='a', sediment=1, max_rate=EUPH[0],
                           extinction=EUPH[1], saturation=EUPH[2],
                           abandon_below=0.1),
                   Factory(name='b', sediment=2, max_rate=EUPH[0],
                           extinction=EUPH[1], saturation=EUPH[2])]
    for fa in s.factories:
        fa.survive, fa.colonise = (4, 10), (6, 10)
    cfg = types.SimpleNamespace(platform=s)
    p = CarbonatePlatform.__new__(CarbonatePlatform)
    p.cfg = cfg
    CarbonatePlatform.__init__(p, cfg, log=open(os.devnull, 'w'))
    # (nx, ny) = (4, 1): a at 30 m, a at 0.01 m (capped), a dry, b at 30 m
    p.state = np.array([[1], [1], [1], [2]], np.int16)
    depth = np.array([30.0, 0.01, -1.0, 30.0])
    occ = p.state.ravel(order='F')
    grows = np.stack([(occ == 1) * 1.0, (occ == 2) * 1.0], axis=1)
    ins = 400.0
    r30 = pp.benthic_rate(30.0, *EUPH, ins)
    p._abandon(grows, depth, ins)
    want = np.array([[0], [1], [1], [2]], np.int16)
    check('46 abandon_below', np.array_equal(p.state, want) and
          p.abandoned == 1,
          f'a at 30 m would make {r30:.3g} m/ka (< 0.1) and empties; a at '
          f'sea level, a dry and b at 30 m (no threshold) stay: '
          f'{p.state.ravel().tolist()}')


def _mini_run(platform, factories, z, sea, steps=40, dt=1.0, nsed=3,
              extra=''):
    """Runs a small model; returns {name: km3} of the log's carbonate
    totals"""
    import re
    import subprocess
    import tempfile
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    with tempfile.TemporaryDirectory() as d:
        nx, ny = z.shape
        with open(os.path.join(d, 'z.grid'), 'w') as g:
            g.write(f'NX = {nx}\nNY = {ny}\nCELLSIDE = 100\n'
                    'BATHYMETRY =\n')
            for iy in range(ny):
                g.write(' '.join(f'{v:.4f}' for v in z[:, iy]) + '\n')
        with open(os.path.join(d, 'sea.toml'), 'w') as g:
            g.write('curve = [\n' + ''.join(f'  [{a:g}, {b:g}],\n'
                                            for a, b in sea) + ']\n')
        fac = ''.join('[[carbonatePlatform.factory]]\n' + x + '\n'
                      for x in factories)
        toml = (f'title = "mini"\noutput = "{d}/r.gridb"\n[grid]\n'
                f'cellside = 100\n[bathymetry]\nfile = "{d}/z.grid"\n'
                '[sediments]\ndiameters = '
                f'{[0.5, 0.25, 0.1, 0.004, 0.002][:nsed]}\n'
                f'base_fractions = {[0] * nsed}\n[time]\nstart = 0\n'
                f'step_duration = {dt:g}\nstep_count = {steps}\n'
                f'sealevel = 0\nsealevel_curve = {{ include = "{d}/sea.toml" }}\n'
                '[carbonatePlatform]\ninsolation = 400\n'
                'edges = ["mirror", "wrap"]\nrandom_seed = 1\n'
                + platform + '\n' + fac + extra)
        with open(os.path.join(d, 'run.toml'), 'w') as g:
            g.write(toml)
        out = subprocess.run([sys.executable, '-m', 'sedarch',
                              os.path.join(d, 'run.toml')], cwd=root,
                             capture_output=True, text=True)
    log = out.stdout + out.stderr
    v = {'log': log}
    for m in re.finditer(r'carbonate platform, (\w+): ([0-9.eE+-]+) km3',
                         log):
        v[m.group(1)] = float(m.group(2))
    m = re.search(r'taken back ([0-9.eE+-]+) km3, settled ([0-9.eE+-]+) '
                  r'km3, loose at the end ([0-9.eE+-]+) km3', log)
    if m:
        v['taken'], v['settled'], v['loose'] = map(float, m.groups())
    m = re.search(r'active layer: settled (.*) km3\n', log)
    if m:
        for part in m.group(1).split(', '):
            k, x = part.split(' ')
            v['settled_' + k] = float(x)
    return v


def _ramp():
    # a ramp from 1 m above to 9 m below sea level, along x
    return np.repeat(np.linspace(1.0, -9.0, 12)[:, None], 4, axis=1)


def bench_reworked():
    """47: reworked_above_sea: with the sea falling 1 m after 20 ka, the
    deposit stranded under 0.5 m above the sea still breaks down; the
    budget (made + taken back = settled + loose) closes either way"""
    fac = ['name = "a"\nsediment = 1\nmax_rate = 0.5\nextinction = 0.8\n'
           'saturation = 60\nslope_transport = 5000']
    sea = [[0, 0], [20, 0], [21, -1], [40, -1]]
    base = ('settling_half_life = 0.1\nbreakdown_rate = 0.05\n')
    r0 = _mini_run(base, fac, _ramp(), sea)
    r1 = _mini_run(base + 'reworked_above_sea = 0.5\n', fac, _ramp(), sea)
    close = all(abs(r['a'] + r['taken'] - r['settled'] - r['loose'])
                < 2e-5 * r['settled'] for r in (r0, r1))
    check('47 reworked_above_sea', close and r1['taken'] > r0['taken'],
          f'taken back {r0["taken"]:.4g} km3 without, {r1["taken"]:.4g} '
          f'with 0.5 m reworked above the sea; budget closes in both')


def bench_breaks_down_to():
    """48: breaks_down_to: a factory that makes nothing settles only what
    the other breaks down into it (all of it with share 1, less with 0.5:
    its own settled sediment also breaks down and stays its own); without
    it, nothing"""
    a = ('name = "a"\nsediment = 1\nmax_rate = 0.5\nextinction = 0.8\n'
         'saturation = 60\nslope_transport = 5000\n')
    b = ('name = "b"\nsediment = 2\nmax_rate = 0\nextinction = 0.8\n'
         'saturation = 60\ncellular = false\nslope_transport = 5000')
    base = 'settling_half_life = 0.1\nbreakdown_rate = 0.05\n'
    sea = [[0, 0], [40, 0]]
    r = {q: _mini_run(base, [a + f'breaks_down_to = "b"\n'
                                 f'breaks_down_share = {q}', b],
                      _ramp(), sea) for q in (1.0, 0.5)}
    r0 = _mini_run(base, [a + 'breaks_down_to = "a"', b], _ramp(), sea)
    ok = (r0.get('settled_b', 0.0) == 0.0 and
          0 < r[1.0]['settled_b'] <= r[1.0]['taken'] and
          0 < r[0.5]['settled_b'] < r[1.0]['settled_b'] and
          all(abs(x['a'] + x['taken'] - x['settled'] - x['loose'])
              < 2e-5 * x['settled'] for x in r.values()))
    check('48 breaks_down_to', ok,
          f'b settles {r[1.0]["settled_b"]:.4g} of {r[1.0]["taken"]:.4g} '
          f'km3 broken down (share 1), {r[0.5]["settled_b"]:.4g} of '
          f'{r[0.5]["taken"]:.4g} (0.5), none without; budget closes')


def bench_clastic():
    """49: clastic_tolerance: a uniform clastic rain at half the
    tolerance halves the production, at the tolerance stops it (after the
    first step, which has no rate yet), whatever the time step"""
    fac = ['name = "a"\nsediment = 1\nmax_rate = 0.2\nextinction = 0.05\n'
           'saturation = 60\ncellular = false\nclastic_tolerance = 0.2']
    z = np.full((6, 4), -5.0)
    sea = [[0, 0], [10, 0]]
    rain = ('[pelagic]\nrate = {r:g}\ncomposition = [0, 0, 0, 1]\n'
            'min_depth = 0\nfull_depth = 0.5\n')
    r = {}
    for dt in (1.0, 0.5):
        for x in (0.0, 0.1, 0.2):
            r[dt, x] = _mini_run('', fac, z, sea, steps=int(10 / dt), dt=dt,
                                 nsed=4, extra=rain.format(r=x))['a']
    half = [r[dt, 0.1] / r[dt, 0.0] for dt in (1.0, 0.5)]
    stop = [r[dt, 0.2] / r[dt, 0.0] for dt in (1.0, 0.5)]
    # the first step makes in full: 1 step of 10 (dt 1), 1 of 20 (dt 0.5)
    want_h = [(1 + 9 * 0.5) / 10, (1 + 19 * 0.5) / 20]
    want_s = [1 / 10, 1 / 20]
    ok = all(abs(a - b) < 0.02 for a, b in zip(half + stop, want_h + want_s))
    check('49 clastic_tolerance', ok,
          f'made with clastic rain at 0.5 and 1 x the tolerance / without: '
          f'{half[0]:.3f}, {stop[0]:.3f} (1 ka steps; want {want_h[0]:.3f}, '
          f'{want_s[0]:.3f}), {half[1]:.3f}, {stop[1]:.3f} (0.5 ka; want '
          f'{want_h[1]:.3f}, {want_s[1]:.3f})')


def bench_water_quality():
    """56: water-quality response: a uniform 23 degrees C of
    [paleoEnvironment.temperature] on the table [[18, 0], [28, 1]] halves
    the production, 30 degrees leaves it whole, and without the field the
    run stops with an error"""
    fac = ('name = "a"\nsediment = 1\nmax_rate = 0.2\nextinction = 0.05\n'
           'saturation = 60\ncellular = false\n')
    resp = 'temperature_response = [[18, 0], [28, 1]]\n'
    z = np.full((6, 4), -5.0)
    sea = [[0, 0], [10, 0]]
    env = ('[paleoEnvironment.water]\nopen_edges = ["east"]\n'
           '[paleoEnvironment.temperature]\nprofile = [[0, {t:g}], '
           '[100, {t:g}]]\n')
    base = _mini_run('', [fac], z, sea, steps=10, nsed=3,
                     extra=env.format(t=23))['a']
    half = _mini_run('', [fac + resp], z, sea, steps=10, nsed=3,
                     extra=env.format(t=23))['a']
    whole = _mini_run('', [fac + resp], z, sea, steps=10, nsed=3,
                      extra=env.format(t=30))['a']
    none = _mini_run('', [fac + resp], z, sea, steps=10, nsed=3)
    err = 'needs the field ENV_TEMPERATURE' in none['log']
    ok = abs(half / base - 0.5) < 1e-3 and abs(whole / base - 1) < 1e-6 \
        and err
    check('56 water-quality response', ok,
          f'made at 23 and 30 degrees C / without the table: '
          f'{half / base:.4f} (want 0.5), {whole / base:.4f} (want 1); '
          f'error without [paleoEnvironment]: {err}')


def bench_failure_depth():
    """57: slope failure over a depth of the column ([slope_failure]
    failure_depth): a 30 degree step of 10 m of 40 degree sand under a
    2 cm drape of 20 degree mud fails on the top layer alone and stands
    with failure_depth = 5 m; 2.5 m of sand on 2.5 m of mud at 32 degrees
    takes the mean of the two tangents over 5 m (31.03 degrees) and loses
    the ground above it"""
    from sedarch.processes.slope_failure import _fail, _tan_deg, _DX, _DY
    from sedarch.numerics import REAL
    cs = 100.0
    tanc = np.array([_tan_deg(40.0), _tan_deg(20.0)], np.float64)

    def step(layers, angle, depth):
        top = np.zeros((2, 1), REAL)
        top[0, 0] = REAL(cs * math.tan(math.radians(angle)))
        sed = np.zeros((2, 8, 2), REAL)
        nlay = np.array([len(layers) + 1, 1], np.int64)
        sed[0, 0] = sed[1, 0] = (REAL(500.0), REAL(0.0))  # basement
        for k, lay in enumerate(layers):
            sed[0, k + 1] = lay
        change = np.zeros((2, 1), REAL)
        failed = _fail(top, sed, nlay, 2, change, np.float64(cs),
                       REAL(1e4), tanc, np.zeros(2, np.bool_), False,
                       _tan_deg(2.0), _tan_deg(0.5), False, False, _DX,
                       _DY, 100, np.float64(depth))[0]
        return failed / cs ** 2, float(-change[0, 0])

    drape = [(10.0, 0.0), (0.0, 0.02)]
    lost_top, _ = step(drape, 30.0, 0.0)
    lost_deep, _ = step(drape, 30.0, 5.0)
    half = [(0.0, 2.5), (2.5, 0.0)]
    _, scar = step(half, 32.0, 5.0)
    tm = 0.5 * (tanc[0] + tanc[1])
    want = cs * (math.tan(math.radians(32.0)) - tm)
    ok = lost_top > 1.0 and lost_deep == 0.0 and abs(scar - want) < 1e-3
    check('57 slope failure over a depth', ok,
          f'drape step: top layer loses {lost_top:.2f} m, 5 m depth '
          f'{lost_deep:.2f} m (want > 1, 0); sand on mud: scar '
          f'{scar:.4f} m (want {want:.4f}, mean angle '
          f'{math.degrees(math.atan(tm)):.2f} degrees)')


def bench_supply():
    """50: carbonate supply: on a channel of the platform top fed from the
    open sea at one end, the steady share left in the water follows
    cosh((L - x)/l) / cosh(L/l), l = sqrt(e K w / P), and what is made
    equals what is mixed in"""
    from sedarch.carbonatePlatform.environment import supply_share, \
        SECONDS_PER_KA
    nx, cs, w, P, K, e = 80, 100.0, 5.0, 0.5, 10.0, 1.5e-5
    d = np.full((nx, 1), w)
    d[0] = 100.0
    made = np.full(nx, P)
    made[0] = 0.0
    c = supply_share(d, made, cs, K, e, 50.0)
    lam = math.sqrt(e * K * SECONDS_PER_KA * w / P)
    # the open sea reaches the face between nodes 0 and 1 (its depth is
    # the mean); x from the first platform node
    x = (np.arange(1, nx) - 1) * cs
    L = (nx - 1.5) * cs
    ana = np.cosh((L - x) / lam) / np.cosh(L / lam)
    a = e * K * SECONDS_PER_KA / cs ** 2
    inflow = a * 0.5 * (100.0 + w) * (1.0 - c[1])
    used = float((made * c).sum())
    err = float(np.abs(c[1:] / c[1] - ana / ana[0]).max())
    check('50 carbonate supply', err < 0.01 and
          abs(inflow - used) < 1e-6 * used,
          f'l {lam:.0f} m, share at the far end {c[-1]:.4f}, largest '
          f'difference from cosh {err:.4f}; mixed in {inflow:.6g}, made '
          f'{used:.6g} m3/ka per m2 of node')


def _solver_run(kind, eta, loose, d, a, k, ex, ey, dx, sea, src, tl, dur,
                steps, wrap, fixed=0):
    """Steps of dur ka of the active layer with the given solver; returns
    eta, loose, settled, sub-steps of the last step"""
    from sedarch.carbonatePlatform import transport as tr
    lam = math.log(2.0) / tl
    settled = np.zeros_like(loose)
    work = np.empty_like(loose)
    m = 1
    for _ in range(steps):
        if fixed:
            m = fixed
        else:
            cmax = loose.max(axis=(1, 2)) + src.max(axis=(1, 2)) / lam
            m = tr.substeps(eta, sea, cmax, d, a, k, ex, ey, dx, dur,
                            (wrap, wrap))
            m = max(m, int(math.ceil(dur / tl - 1e-9)))
        h = dur / m
        for _ in range(m):
            if kind == 'exact':
                tr.advect(loose, eta, sea, d, a, k, ex, ey, dx, h,
                          (wrap, wrap), work)
                loose, work = work, loose
                tr.settle(loose, src, lam, h, eta, settled)
            else:
                loose = tr.explicit_step(kind, loose, eta, sea, d, a, k, ex,
                                         ey, dx, h, (wrap, wrap), src, lam,
                                         settled)
    return eta, loose, settled, m


def bench_solvers():
    """52: transport_solver and transport_substeps: exact, forward Euler
    and fourth-order Runge-Kutta against the analytical loose layer
    C(t) = S t½/ln 2 (1 - e^(-lam t)) of a uniform source, the mass
    budget on a sloping, drifting floor, the floor diffusivity D = d C, and
    a fixed sub-step count above the Courant limit"""
    nan1 = np.full(1, np.nan)
    # (a) uniform source, no transport: C(t) against the exact curve
    S, tl, T = 0.05, 2.5, 3.0
    lam = math.log(2.0) / tl
    want = S / lam * (1 - math.exp(-lam * T))
    errs = {}
    for kind in ('exact', 'euler', 'rk4'):
        row = []
        for n in (1, 4, 16):
            _, c, _, _ = _solver_run(kind, np.zeros((3, 1)),
                                     np.zeros((1, 3, 1)), np.zeros(1),
                                     np.zeros(1), np.ones(1), nan1, nan1,
                                     100.0, 0.0, np.full((1, 3, 1), S), tl,
                                     T, 1, False, fixed=n)
            row.append(abs(float(c.mean()) / want - 1))
        errs[kind] = row
    order = {k: math.log(v[1] / v[2], 4) if v[2] > 0 else float('inf')
             for k, v in errs.items()}
    ok = (errs['exact'][0] < 1e-12 and order['euler'] > 0.9 and
          order['rk4'] > 3.5)
    check('52 solvers, uniform source', ok,
          f'C at {T:g} ka against S t/ln2 (1 - e^-lam t), relative error '
          f'with 1, 4, 16 sub-steps: ' + '; '.join(
              f'{k} ' + ', '.join(f'{e:.1e}' for e in v)
              for k, v in errs.items()) +
          f' (order euler {order["euler"]:.2f}, rk4 {order["rk4"]:.2f})')
    # (b) mass on a sloping floor with drift: made = loose + settled
    rng = np.random.default_rng(5)
    for kind in ('exact', 'euler', 'rk4'):
        eta = -5 - 3 * rng.random((30, 20))
        c0 = 0.1 * rng.random((2, 30, 20))
        src = 0.02 * rng.random((2, 30, 20))
        d = np.array([3000.0, 500.0])
        a = np.array([200.0, 150.0])
        k = np.array([0.1, 0.1])
        ex = np.array([np.nan, 0.6])
        ey = np.array([np.nan, -0.8])
        _, c, st, m = _solver_run(kind, eta, c0.copy(), d, a, k, ex, ey,
                                  100.0, 0.0, src, 2.0, 1.0, 20, True)
        before = c0.sum() + src.sum() * 20.0
        err = abs((c.sum() + st.sum()) / before - 1)
        check(f'52 solvers, mass ({kind})', err < 1e-12,
              f'{m} sub-steps a step, relative change {err:.1e}, least '
              f'loose {c.min():.2e} m')
    # (c) the floor diffuses with D = d C for every solver
    dx, nx = 10.0, 400
    x = (np.arange(nx) - nx / 2) * dx
    dd = np.array([5000.0])
    rd, tl = 0.005, 1.0
    c = rd * tl / math.log(2.0)
    for kind in ('exact', 'euler', 'rk4'):
        bump = 0.05 * np.exp(-x ** 2 / (2 * 60.0 ** 2))
        eta = (-50.0 + bump)[:, None].copy()
        loose = np.full((1, nx, 1), c)
        var0 = float((x ** 2 * bump).sum() / bump.sum())
        src = np.full((1, nx, 1), rd)
        Tn = 200
        # breakdown of the floor at rd balances what settles
        from sedarch.carbonatePlatform import transport as tr
        lam = math.log(2.0) / tl
        settled = np.zeros_like(loose)
        work = np.empty_like(loose)
        for _ in range(Tn):
            cmax = loose.max(axis=(1, 2)) + rd / lam
            m = tr.substeps(eta, 0.0, cmax, dd, np.zeros(1), np.ones(1),
                            nan1, nan1, dx, 1.0, (False, False))
            m = max(m, 1)
            h = 1.0 / m
            for _ in range(m):
                eta -= rd * h
                if kind == 'exact':
                    tr.advect(loose, eta, 0.0, dd, np.zeros(1), np.ones(1),
                              nan1, nan1, dx, h, (False, False), work)
                    loose, work = work, loose
                    tr.settle(loose, src, lam, h, eta, settled)
                else:
                    loose = tr.explicit_step(kind, loose, eta, 0.0, dd,
                                             np.zeros(1), np.ones(1), nan1,
                                             nan1, dx, h, (False, False),
                                             src, lam, settled)
        an = eta[:, 0] - np.median(eta[:, 0])
        var1 = float((x ** 2 * an).sum() / an.sum())
        D = (var1 - var0) / (2 * Tn)
        check(f'52 solvers, diffusivity ({kind})',
              abs(D / (5000.0 * c) - 1) < 0.03,
              f'D {D:.2f} m2/ka against d C {5000.0 * c:.2f}')
    # (d) a fixed count above the Courant limit
    eta = -5 - 3 * np.random.default_rng(7).random((30, 20))
    out = {}
    for kind in ('exact', 'euler', 'rk4'):
        for fixed in (0, 1):
            _, c, st, m = _solver_run(kind, eta.copy(), np.full((1, 30, 20),
                                      0.05), np.array([3000.0]),
                                      np.array([200.0]), np.array([0.1]),
                                      nan1, nan1, 100.0, 0.0,
                                      np.full((1, 30, 20), 0.01), 2.0, 1.0,
                                      5, True, fixed=fixed)
            out[kind, fixed] = (m, float(c.min()), float(c.max()))
    need = out['exact', 0][0]
    ok = (all(out[k, 0][1] > -1e-6 for k in ('exact', 'euler', 'rk4'))
          and need > 1)
    check('52 solvers, fixed sub-steps', ok,
          f'the Courant limit asks {need} sub-steps a step; with them '
          f'least/most loose ' + ', '.join(
              f'{k} {out[k, 0][1]:.3f}/{out[k, 0][2]:.3f}'
              for k in ('exact', 'euler', 'rk4')) + ' m; with 1 ' +
          ', '.join(f'{k} {out[k, 1][1]:.3g}/{out[k, 1][2]:.3g}'
                    for k in ('exact', 'euler', 'rk4')) + ' m')


def bench_depth_table():
    """53: profile "table": the compiled rate equals the numpy one at the
    knots and between them, flat beyond; a table sampled from the light
    curve grows the same column as the light curve (to the error of the
    sampling); and a factory's own production_curve of 0.5 halves what it
    makes beside an identical factory without one"""
    from types import SimpleNamespace as NS
    from sedarch.carbonatePlatform import production as pp
    knots = np.array([[0.0, 1.0], [5.0, 0.8], [20.0, 0.3], [60.0, 0.0]])
    f = NS(profile='table', depth_table=knots, max_rate=0.5, peak_depth=0.0,
           width=1.0, sharpness=1.0)
    w = np.concatenate([knots[:, 0] + 1e-9, np.linspace(0.01, 90, 500)])
    shape = pp.shape_array([f])
    table = pp.table_row(f)[None, :]
    one = np.ones(1)
    got = np.array([pp._rate(x, 0, np.array([0.5]), one, one, 400.0,
                             np.zeros(1, np.bool_), np.zeros(1), table,
                             shape) for x in w])
    want = pp.table_rate(w, 0.5, knots)
    err = float(np.max(np.abs(got - want)))
    # a table sampled every 0.1 m from the light curve
    I0, k, Ik = 400.0, 0.8, 60.0
    d = np.round(np.arange(0.0, 60.05, 0.1), 10)
    lt = np.column_stack([d, np.tanh(I0 * np.exp(-k * d) / Ik)])
    g = NS(profile='table', depth_table=lt, max_rate=0.5, peak_depth=0.0,
           width=1.0, sharpness=1.0)
    light = NS(profile='light', depth_table=None, max_rate=0.5,
               peak_depth=0.0, width=1.0, sharpness=1.0)
    cols = []
    for fac, tab in ((g, pp.table_row(g)), (light, np.zeros(pp.TABLE))):
        top = np.array([-3.0])
        prod = np.zeros((1, 1))
        pp.grow(top, 0.0, 0.0, 5.0, np.ones((1, 1)), np.array([0.5]),
                np.array([k]), np.array([Ik]), I0, np.zeros(1, np.bool_),
                np.zeros(1), tab[None, :], pp.shape_array([fac]), prod)
        cols.append(float(prod[0, 0]))
    a = ('max_rate = 0.5\nextinction = 0.8\nsaturation = 60\n'
         'cellular = false\n')
    r = _mini_run('', ['name = "a"\nsediment = 1\n' + a,
                       'name = "b"\nsediment = 2\n' + a +
                       'production_curve = [[0, 0.5], [40, 0.5]]'],
                  np.full((6, 4), -40.0), [[0, 0], [40, 0]])
    ratio = r.get('b', 0) / max(r.get('a', 0), 1e-30)
    ok = (err < 1e-12 and abs(cols[0] / cols[1] - 1) < 2e-3 and
          abs(ratio - 0.5) < 1e-5)
    check('53 depth table and own production curve', ok,
          f'compiled against numpy rate, largest difference {err:.1e} m/ka; '
          f'5 ka from 3 m: table of the light curve every 0.1 m '
          f'{cols[0]:.5f} m, light curve {cols[1]:.5f} m; own curve 0.5: '
          f'b/a {ratio:.6f}')


def bench_drift_fields():
    """54: drift_fields: a further wave field to 90 deg moves the loose
    layer exactly as the same drift given as drift_direction = 90; two
    opposite fields of the same strength cancel; mass is kept"""
    from types import SimpleNamespace as NS
    from sedarch.carbonatePlatform import transport as tr
    nx, ny = 40, 6
    eta = np.full((nx, ny), -5.0)
    c0 = np.zeros((1, nx, ny))
    c0[0, 10:14, :] = 0.2
    d, k = np.zeros(1), np.array([0.1])

    def run(a, ex, ey, extra):
        c, out = c0.copy(), np.empty_like(c0)
        for _ in range(20):
            tr.advect(c, eta, 0.0, d, a, k, ex, ey, 100.0, 0.05,
                      (False, True), out, extra)
            c, out = out, c
        return c
    one = run(np.array([500.0]), np.array([1.0]), np.array([0.0]), None)
    field = tr.extra_fields([NS(drift_fields=np.array([[90.0, 500.0,
                                                         0.1]]))])
    two = run(np.zeros(1), np.array([np.nan]), np.array([np.nan]), field)
    both = tr.extra_fields([NS(drift_fields=np.array(
        [[90.0, 500.0, 0.1], [270.0, 500.0, 0.1]]))])
    still = run(np.zeros(1), np.array([np.nan]), np.array([np.nan]), both)
    diff = float(np.max(np.abs(one - two)))
    moved = float(np.sum(one[0] * np.arange(nx)[:, None]) /
                  np.sum(one[0]) - np.sum(c0[0] * np.arange(nx)[:, None]) /
                  np.sum(c0[0]))
    rest = float(np.max(np.abs(still - c0)))
    mass = abs(two.sum() / c0.sum() - 1)
    ok = diff < 1e-14 and moved > 0.5 and rest < 1e-14 and mass < 1e-14
    check('54 further wave fields', ok,
          f'field to 90 deg against drift_direction 90: largest difference '
          f'{diff:.1e} m (centre moved {moved:.2f} cells to +x); two '
          f'opposite fields: {rest:.1e} m; mass {mass:.1e}')


def bench_calibration():
    """55: the measured values of C9.1, recomputed from the papers:
    supply_yield from the largest possible CaCO3 loss of Bahama Bank water
    and from the mean rate and half-time (Broecker and Takahashi 1966: 54e-5
    mol/l, mud of 1 g CaCO3 per cm3, 50 mg cm-2 yr-1, half-time 80 days,
    depth 4.5 m); supply_mixing from the age of the water 67 km in on a bank
    87 km wide (150-250 days; a(x) = x (2W - x) / 2K); the supply model with
    these values against their share left (exp(-age / T)) and mean rate;
    soil_rate from the calcic horizons of Machette (1985: stage IV 0.5-1 m in
    about 500 ka) against his mass rate 0.26 g cm-2 ka-1; the coral limit of
    Rogers (1990) as a gross rate; Schlager's (1981) units"""
    import math
    from sedarch.carbonatePlatform.environment import supply_share
    yr, day = 365.25, 86400.0
    e_loss = 54e-5 * 1000 * 100.0 / 1e6      # mol/l -> g/m3 -> m (1 g/cm3)
    w, t_half, rate = 4.5, 80.0, 0.5         # m, days, m/ka (50 mg/cm2/yr)
    T = t_half / math.log(2)                 # days
    e_rate = rate / 1000 / yr * T / w        # m/day * days / m
    W, x0 = 87e3, 67e3
    K = {a: x0 * (2 * W - x0) / (2 * a * day) for a in (150, 200, 250)}
    # the supply model on a 1 km strip, open sea at x = 0
    d = np.full((88, 1), w)
    d[0, 0] = 60.0
    P0 = e_loss * w / (T / yr) * 1000        # m/ka at full supply
    c = supply_share(d, np.full(88, P0), 1000.0, K[200], e_loss, 50.0)
    age = 67 * (2 * 87 - 67) * 1e6 / (2 * K[200] * day)
    left = math.exp(-age / T)
    mean_rate = float((P0 * c[1:]).mean())
    # Machette: thickness route against the mass route (bulk density of
    # the horizon that makes them equal)
    soil = (0.5 / 500, 1.0 / 500)            # m/ka
    rho = [0.26 / (v * 100) for v in soil]   # g/cm2/ka over cm/ka
    gross = 10e-3 * 365.25 / 1.0 * 10        # mg/cm2/d -> m/ka at 1 g/cm3
    ok = (abs(e_loss - 5.4e-5) < 1e-12 and 3e-5 < e_rate < 4e-5 and
          80 < K[250] < K[150] < 300 and abs(age - 200) < 1e-6 and
          0.5 < c[67] / left < 4 and 0.5 < mean_rate / rate < 1.5 and
          1.0 < rho[1] < rho[0] < 3.0)
    check('55 calibration values', ok,
          f'supply_yield {e_loss:.2g} (loss) and {e_rate:.2g} (rate, '
          f'half-time); supply_mixing {K[250]:.0f}-{K[150]:.0f} m2/s (200 '
          f'days: {K[200]:.0f}); with these the model leaves {c[67]:.2f} '
          f'of the supply 67 km in (exp(-age / T): {left:.2f}) and makes '
          f'{mean_rate:.2f} m/ka on the bank (measured 0.5); soil_rate '
          f'{soil[0]:.3f}-{soil[1]:.3f} m/ka, matching 0.26 g cm-2 ka-1 at '
          f'{rho[1]:.1f}-{rho[0]:.1f} g CaCO3 per cm3; 10 mg cm-2 d-1 is {gross:.0f} m/ka gross at 1 '
          f'g/cm3; 1 um/yr = 1 mm/ka, so Schlager\'s 10-100 um/yr is '
          f'0.01-0.1 m/ka')


def bench_flow_thickness():
    """gravity_flow_thickness: a load goes as flows of that thickness. By
    hand, a flow H thick leaves its node (first speed over U_stop) where
    S > U_stop^2 (1 / K + 1 / (2 g' dx)), K = 8 g Cv H / (f (1 + a)),
    whatever the load of the node; the last ramp node is the foot"""
    from sedarch.carbonatePlatform import crossplatform as cp
    dx, conc, H, stop = 100.0, 0.07, 2.0, 3.0
    load = H * conc / (1.0 - 0.5)
    K = 8 * 9.81 * conc * H / (0.04 * 1.43)
    gw = 9.81 * conc * (2710.0 - 1025.0) / 1025.0
    crit = stop ** 2 * (1 / K + 1 / (2 * gw * dx))
    ny = 11
    got = {}
    err = 0.0
    for name, fac, total, h in (('under', 0.97, 14.0, H),
                                ('over', 1.03, 14.0, H),
                                ('one flow', 0.97, 14.0, 0.0)):
        x = np.arange(61) * dx
        z = np.tile((-20.0 - fac * crit * x)[:, None], (1, ny))
        g = np.zeros((61, ny, 1))
        g[2, 5, 0] = total
        out = np.zeros(g.shape)
        lost = np.zeros(1)
        # stop thickness above a flow's load: a flow lays all where it ends
        cp.gravity(g, z, 0.0, dx, np.array([2.5e-4]), conc, 0.1, stop, 1.0,
                   0.0, 10.0, 0.0, False, False, 1, out, lost, h,
                   load if h else 0.0)
        err = max(err, abs(out.sum() + lost.sum() - total))
        got[name] = out[2, 5, 0] / total
    n = [cp._flows(v, load) for v in (0.01, load, 1.5 * load, 14.0)]
    # the first flows stay and steepen their node until it passes crit
    rise = 0.03 * crit * dx
    stay = np.ceil(rise / load) * load / 14.0
    ok = (abs(load - 0.28) < 1e-12 and n == [1, 1, 2, 50] and err < 1e-9
          and got['over'] == 0.0 and abs(got['under'] - stay) < 1e-9
          and got['one flow'] == 0.0)
    check('59 gravity flow thickness', ok,
          f'a flow 2 m thick carries {load:.2f} m; loads of 0.01, 0.28, '
          f'0.42 and 14 m go as {n} flows; start slope by hand '
          f'{crit:.4f}: of 14 m, {got["over"]:.3f} stays on a slope 3 % '
          f'steeper, {got["under"]:.3f} on one 3 % gentler (by hand '
          f'{stay:.3f}, until the node is steep enough), '
          f'{got["one flow"]:.3f} of it as one flow; mass {err:.1e}')


def bench_shed_excess():
    """58: what the factories make beyond the room under sea level
    (shed_excess): a light factory on a floor 1 m deep for 5 ka keeps 1 m
    and sheds the rest, kept + shed equals what it makes on a deep floor
    with no limit; a floor at sea level keeps nothing and sheds the full
    rate times the time; off (wet < 0) it keeps the same 1 m"""
    from types import SimpleNamespace as NS
    I0, k, Ik, g = 400.0, 0.8, 60.0, 0.5
    fac = NS(profile='light', depth_table=None, max_rate=g, peak_depth=0.0,
             width=1.0, sharpness=1.0)

    def run(depth, wet):
        top = np.array([-depth])
        prod = np.zeros((1, 1))
        ex = np.zeros((1, 1))
        pp.grow_shed(top, 0.0, 0.0, 5.0, np.ones((1, 1)), np.array([g]),
                     np.array([k]), np.array([Ik]), I0,
                     np.zeros(1, np.bool_), np.zeros(1),
                     np.zeros((1, pp.TABLE)), pp.shape_array([fac]), prod,
                     ex, wet)
        return float(prod[0, 0]), float(ex[0, 0])

    kept, shed = run(1.0, 1e-6)
    full = 5.0 * g * math.tanh(I0 / Ik)  # rate at the surface, 5 ka
    k0, s0 = run(0.0, 1e-6)
    ko, so = run(1.0, -1.0)
    ok = (abs(kept - 1.0) < 1e-9 and abs(kept + shed - full) < 1e-3 * full
          and k0 == 0.0 and abs(s0 - full) < 1e-3 * full
          and abs(ko - 1.0) < 1e-9)
    check('58 production beyond the room shed', ok,
          f'1 m deep, 5 ka: kept {kept:.6f} m, shed {shed:.6f} m, sum '
          f'{kept + shed:.6f} (want {full:.6f}); at sea level kept {k0:g}, '
          f'shed {s0:.6f}; off: kept {ko:.6f}')


def bench_soil():
    """51: soil: the platform sediment of the top soil_depth of a dry
    column is altered from the top down, at most the rate times the time;
    the volume of each column stays and wet columns are untouched"""
    from sedarch.carbonatePlatform.environment import alter_to_soil
    from sedarch.numerics import REAL
    # classes: 0 carbonate, 1 clastic, 2 soil; layers from the base up
    sed = np.zeros((3, 3, 3), REAL)
    for c in range(3):
        sed[c, 0] = (0.6, 0.0, 0.0)
        sed[c, 1] = (0.5, 0.2, 0.0)
    nlay = np.array([2, 2, 2], np.int64)
    carb = np.array([True, False, False])
    dry = np.array([True, True, False])
    before = sed.sum(axis=(1, 2)).copy()
    out0 = alter_to_soil(sed[:1], nlay[:1], carb, 2, dry[:1], 0.8, 1.0)
    out1 = alter_to_soil(sed[1:2], nlay[1:2], carb, 2, dry[1:2], 0.3, 1.0)
    out2 = alter_to_soil(sed[2:], nlay[2:], carb, 2, dry[2:], 0.8, 1.0)
    # column 0: the top layer (0.7 m, 0.5 carbonate) all, then 0.3 m of the
    # 0.6 m below at its share of carbonate (half of it): 0.5 + 0.3 = 0.8
    ok = (abs(out0[0] - 0.8) < 1e-6 and abs(sed[0, 1, 2] - 0.5) < 1e-6 and
          abs(sed[0, 0, 2] - 0.3) < 1e-6 and abs(out1[0] - 0.3) < 1e-6 and
          abs(sed[1, 1, 2] - 0.3) < 1e-6 and sed[1, 0, 2] == 0 and
          out2[0] == 0 and sed[2, :, 2].sum() == 0 and
          np.allclose(sed.sum(axis=(1, 2)), before, atol=1e-6) and
          np.all(sed[:, :, 1] == np.array([[0, 0.2, 0]] * 3, REAL)))
    check('51 soil', ok,
          f'dry column to 1 m with 0.8 m allowed: {out0[0]:.3f} m altered '
          f'(0.5 in the top layer, 0.3 below); with 0.3 m allowed '
          f'{out1[0]:.3f}, all in the top layer; wet column {out2[0]:.0f}; '
          f'volumes and the clastic class unchanged')

def main():
    bench_curve()
    bench_still()
    bench_rising()
    bench_pelagic()
    bench_steps()
    bench_automaton()
    bench_rules()
    bench_neighbour_production()
    bench_reach()
    bench_depth_limit()
    bench_exposure()
    bench_depth_weight()
    bench_bell()
    bench_wave_occupancy()
    bench_equilibrium()
    bench_mass()
    bench_diffusivity()
    bench_drift()
    bench_edges_per_axis()
    bench_dry_land()
    bench_statistics_by_hand()
    bench_ks()
    bench_order()
    bench_entropy()
    bench_onshore()
    bench_tidal_classes()
    bench_preserved()
    bench_compaction()
    bench_meteoric()
    bench_inclusions()
    bench_wedge()
    bench_psf()
    bench_steepest()
    bench_cross()
    bench_trajectory()
    bench_colonise_by()
    bench_covered_nodes()
    bench_abandon()
    bench_reworked()
    bench_breaks_down_to()
    bench_clastic()
    bench_supply()
    bench_water_quality()
    bench_failure_depth()
    bench_shed_excess()
    bench_flow_thickness()
    bench_soil()
    bench_solvers()
    bench_depth_table()
    bench_drift_fields()
    bench_calibration()
    print('all ok' if not FAIL else f'{len(FAIL)} failed: ' +
          ', '.join(FAIL))
    return 1 if FAIL else 0


if __name__ == '__main__':
    sys.exit(main())
