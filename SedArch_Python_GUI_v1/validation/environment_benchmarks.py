"""Benchmarks of the paleoEnvironment producer communities.

  python3 validation/environment_benchmarks.py

1. Logistic growth: one producer, dx/dt = r x (1 - x/K), follows
   x = K x0 e^(r t) / (K + x0 (e^(r t) - 1)), and lays down
   production x integrated: (production K / r) ln(1 + x0 (e^(r T) - 1)/K).
2. Two competing producers reach the fixed point of
   r1 = b1 x1 - a12 x2, r2 = b2 x2 - a21 x1 (both above 0).
3. Predator and prey (Lotka-Volterra, Bitzer and Salas 2001, eqs. 1-2):
   dx/dt = a x - p x y, dy/dt = -c y + q x y keep
   V = q x - c ln x + p y - a ln y over a cycle.
4. Three competing producers at a constant sea level (Bitzer and Salas
   2001, experiment 1, Table 1): species 2 appears near 29 ka and
   species 3 near 37 ka, species 1 dies out, the space (30 m) is filled
   near 42 ka; production starts at 0.4 m/ka and reaches 3.2 m/ka.
5. Mola de Xert, one column (Bitzer and Salas 2001, Table 2; observed
   column Fig. 22): 70 m of water, clastic rain 1.7 cm/ka, subsidence
   0.1 m/ka over the last 700 ka of 1.9 Ma. The column has about 15 m of
   clastics at the base, then orbitolines with about 20 % lime mud, a
   coral interval from about 59 m, then rudists with two thirds lime mud;
   142 m in all.

Parameters per year in the papers are converted to per ka (x 1000);
harm by mud and clastics is per m and does not change.
"""

from __future__ import annotations

import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))

from sedarch.paleoEnvironment.producers import advance  # noqa: E402


def column(x0, depth0, growth, crowding, prod, step, total, zmax=None,
           trap=None, death=None, mudp=None, mud_harm=None, effect=None,
           seed=None, full=None, deepen=lambda t: 0.0,
           clastic=lambda t, z: 0.0, record=None):
    """Run one node; returns (time, populations, depth, laid per producer,
    mud, clastic) per step"""
    npr = len(x0)
    z = lambda v, d=0.0: np.array(v if v is not None else [d] * npr,
                                  np.float64)
    x = np.array([x0], np.float64)
    depth = np.array([float(depth0)])
    tr = np.zeros((npr, 4, 4))
    for i in range(npr):
        tr[i, 0] = trap[i] if trap is not None else [0, 0, 0, zmax[i]]
    has = np.zeros((npr, 4), np.bool_)
    eff = np.zeros((npr, npr)) if effect is None else np.array(effect,
                                                                 float)
    out = []
    t = 0.0
    while t < total - 1e-9:
        pr = np.zeros((1, npr))
        mud = np.zeros(1)
        su = np.zeros((1, npr))
        cl = clastic(t, depth[0])
        advance(x, depth, np.array([deepen(t) - cl]), np.zeros(1),
                np.zeros(1), np.array([cl]), step, z(growth), z(crowding),
                np.array(full if full is not None else [False] * npr,
                         np.bool_), z(death), z(prod), z(mudp), z(mud_harm),
                z(None), z(None), z(seed, 1e-12), tr, has, eff, 0, pr, mud,
                su)
        t += step
        out.append((t, x[0].copy(), depth[0], pr[0].copy(), mud[0],
                    cl * step))
    return out


def logistic():
    r, k, x0, c, T = 2.0, 0.8, 0.01, 1.0, 6.0
    run = column([x0], 1000.0, [r], [r / k], [c], 0.25, T,
                 trap=[[0, 0, 2000, 2000]])
    err = 0.0
    laid = 0.0
    for t, x, _, p, _, _ in run:
        e = math.exp(r * t)
        want = k * x0 * e / (k + x0 * (e - 1))
        err = max(err, abs(x[0] - want) / want)
        laid += p[0]
    want = c * k / r * math.log(1 + x0 * (math.exp(r * T) - 1) / k)
    return err, abs(laid - want) / want


def competition():
    r1, r2, b1, b2, a12, a21 = 3.0, 2.0, 4.0, 3.0, 1.0, 1.5
    run = column([0.01, 0.01], 1000.0, [r1, r2], [b1, b2], [0, 0], 1.0,
                 40.0, trap=[[0, 0, 2000, 2000]] * 2,
                 effect=[[0, -a12], [-a21, 0]])
    m = np.array([[b1, a12], [a21, b2]])
    want = np.linalg.solve(m, [r1, r2])
    got = run[-1][1]
    return got, want, float(np.max(np.abs(got - want) / want))


def predator_prey():
    a, p, c, q = 1.0, 2.0, 1.0, 2.0  # fixed point (0.5, 0.5)
    run = column([0.8, 0.3], 1000.0, [a, 0.0], [0.0, 0.0], [0, 0], 0.05,
                 20.0, trap=[[0, 0, 2000, 2000]] * 2, death=[0.0, c],
                 effect=[[0, -p], [q, 0]])
    v = lambda x, y: q * x - c * math.log(x) + p * y - a * math.log(y)
    v0 = v(0.8, 0.3)
    drift = max(abs(v(*r[1]) - v0) for r in run) / v0
    return drift


def experiment1():
    birth = [2.0, 3.0, 5.0]
    run = column([0.4, 1e-4, 1e-4], 30.0, birth, birth, [1, 1, 3], 0.1,
                 60.0, zmax=[50, 30, 10],
                 effect=[[0, -1, -10], [-1, 0, -2], [0, 0, 0]],
                 seed=[1e-4] * 3)
    first = lambda i: next(r[0] for r in run if r[1][i] > 0.05)
    filled = next(r[0] for r in run if r[2] <= 1e-9)
    p0 = run[0][3].sum() / 0.1
    pmax = max(r[3].sum() for r in run) / 0.1
    return first(1), first(2), filled, run[-1][1][0], p0, pmax


def mola_de_xert():
    birth = [20.0, 10.0, 10.0]
    run = column([1e-6] * 3, 70.0, birth, birth, [1, 5, 3], 0.5, 1900.0,
                 zmax=[55, 25, 15], mudp=[0.2, 0.2, 6], mud_harm=[0, 0.1, 0],
                 effect=[[0, -100, -500], [-1, 0, -100], [0, 0, 0]],
                 seed=[0.001] * 3,
                 deepen=lambda t: 0.1 if t >= 1200 else 0.0,
                 clastic=lambda t, z: 0.017 if z > 0 else 0.0)
    lay = np.array([np.r_[r[3], r[4], r[5] if r[2] > 0 else 0.0]
                    for r in run])  # orb coral rudist mud clastic
    cum = np.cumsum(lay.sum(axis=1))
    first = np.argmax(lay[:, 0] > lay[:, 4])  # carbonate takes over
    base = cum[first - 1] if first else 0.0
    orb = (cum > base + 5) & (cum < 55)
    mud_orb = lay[orb, 3].sum() / lay[orb, :4].sum()
    coral = lay[:, 1] > 0.5 * lay.sum(axis=1)
    i = np.where(coral)[0]
    c0, c1 = cum[i[0] - 1], cum[i[-1]]
    top = cum > 80
    mud_top = lay[top, 3].sum() / lay[top].sum()
    return base, mud_orb, c0, c1 - c0, mud_top, cum[-1]


def main():
    bad = False

    def say(text, ok):
        nonlocal bad
        bad |= not ok
        print(f'{text}  {"ok" if ok else "FAIL"}')

    e, m = logistic()
    say(f'logistic growth: population within {100 * e:.2e} %, deposit '
        f'within {100 * m:.2f} % of the closed form', e < 1e-6 and m < 0.5e-2)
    got, want, e = competition()
    say(f'two competitors: fixed point {got[0]:.4f} {got[1]:.4f}, closed '
        f'form {want[0]:.4f} {want[1]:.4f}', e < 1e-4)
    d = predator_prey()
    say(f'predator and prey: invariant kept within {100 * d:.2f} % over '
        "about three cycles", d < 1e-3)
    t2, t3, tf, x1, p0, pm = experiment1()
    say(f'Bitzer and Salas (2001) experiment 1: species 2 at {t2:.1f} ka '
        f'(29), species 3 at {t3:.1f} ka (37), filled at {tf:.1f} ka (42), '
        f'species 1 left {x1:.1e}, production {p0:.2f} (0.4) to {pm:.2f} '
        '(3.2) m/ka',
        27 <= t2 <= 31 and 35 <= t3 <= 40 and 40 <= tf <= 44 and x1 < 1e-3
        and abs(p0 - 0.4) < 0.02 and 2.6 <= pm <= 3.4)
    base, mo, c0, ct, mt, tot = mola_de_xert()
    say(f'Mola de Xert column: clastic base {base:.1f} m (15), lime mud '
        f'{100 * mo:.0f} % with the orbitolines (20), corals from '
        f'{c0:.1f} m (59) over {ct:.1f} m (5-10 observed, 7 simulated), '
        f'lime mud {100 * mt:.0f} % with the rudists (66), {tot:.1f} m in '
        'all (142)',
        12 <= base <= 18 and 0.12 <= mo <= 0.22 and 54 <= c0 <= 64 and
        2 <= ct <= 10 and 0.6 <= mt <= 0.7 and 130 <= tot <= 150)
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
