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
"""Facies statistics of the platform's deposition (Burgess 2013, Sect. 2.7).

The record is the facies each node deposits in each step (0: none, the
step is a hiatus there; 1, 2, ...: the factory that lays the most, where
the platform lays more than a threshold) with the thickness laid.

- Stratigraphic completeness: the share of node-steps that deposit.
- Progradation / aggradation: over the successions without their hiatuses,
  a vertical transition to the same facies counts as aggradation, one to a
  different facies as progradation (lateral migration).
- Transition probabilities: the embedded Markov matrix of the successions
  with their hiatuses ("none" is a state), and of the successions without
  them; only changes of state are counted, each row divided by its sum.
- Unit thicknesses at one node against an exponential of the same mean,
  F(t) = 1 - exp(-t / mean), with the Kolmogorov-Smirnov test: D the
  largest offset of the two distributions, lambda = (sqrt(N) + 0.12 +
  0.11 / sqrt(N)) D and p = Q_KS(lambda) = 2 sum_j (-1)^(j-1)
  exp(-2 j^2 lambda^2) (Press et al. 1992). A unit is a run of
  depositional steps of one facies; hiatuses do not end it.
"""

import math

import numpy as np


def completeness(fac):
    """Share of the entries of fac (steps, nodes) that deposit"""
    fac = np.asarray(fac)
    return float((fac > 0).mean()) if fac.size else 0.0


def progradation_aggradation(fac):
    """(different-facies, same-facies) vertical transitions of the
    successions in fac (steps, nodes), hiatuses left out"""
    fac = np.asarray(fac)
    prog = agg = 0
    for j in range(fac.shape[1]):
        s = fac[:, j]
        s = s[s > 0]
        if len(s) > 1:
            same = int(np.count_nonzero(s[1:] == s[:-1]))
            agg += same
            prog += len(s) - 1 - same
    return prog, agg


def transitions(fac, nstates):
    """Counts (nstates, nstates) of the changes of state from row to
    column in the successions of fac (steps, nodes), 0 = no deposit"""
    fac = np.asarray(fac, np.int64)
    m = np.zeros((nstates, nstates), np.int64)
    a, b = fac[:-1].ravel(), fac[1:].ravel()
    k = a != b
    np.add.at(m, (a[k], b[k]), 1)
    return m


def transitions_deposited(fac, nstates):
    """As transitions, over the successions with their hiatuses left
    out (the changes of facies from one deposit to the next)"""
    fac = np.asarray(fac, np.int64)
    m = np.zeros((nstates, nstates), np.int64)
    for j in range(fac.shape[1]):
        c = fac[:, j]
        c = c[c > 0]
        if len(c) > 1:
            k = c[1:] != c[:-1]
            np.add.at(m, (c[:-1][k], c[1:][k]), 1)
    return m


def probabilities(counts):
    rows = counts.sum(axis=1, keepdims=True)
    return np.divide(counts, rows, out=np.zeros(counts.shape),
                     where=rows > 0)


def units(fac, thick):
    """Thicknesses of the facies units of one succession (fac, thick:
    (steps,)); a hiatus does not end a unit"""
    out = []
    last = 0
    for f, t in zip(fac, thick):
        if f <= 0:
            continue
        if f != last:
            out.append(0.0)
            last = f
        out[-1] += float(t)
    return np.array(out)


def spatial_entropy(state, wrap=(False, False)):
    """Spatial entropy of a map of states (Drummond and Dugan 1999, as
    Burgess 2013 uses it for the factory map): the share of the pairs of
    edge neighbours that hold different states (empty is a state); pairs
    across an edge count where that axis wraps. 0 for a uniform map, 1 for
    a checkerboard, 1 - sum p^2 for a random one (0.75 with four equal
    states)"""
    a = np.asarray(state)
    diff = tot = 0
    for ax in (0, 1):
        n = a.shape[ax]
        if n < 2:
            continue
        if wrap[ax] and n > 2:
            d = a != np.roll(a, 1, axis=ax)
        else:
            d = (np.diff(a, axis=ax) != 0)
        diff += int(d.sum())
        tot += d.size
    return diff / tot if tot else 0.0


def unit_facies(fac):
    """Facies of the units of one succession, in the order of units()"""
    out = []
    last = 0
    for f in fac:
        if f > 0 and f != last:
            out.append(int(f))
            last = f
    return np.array(out, np.int64)


def markov_order(seq, nfac):
    """Markov order metric m of a succession of facies units (Burgess 2016,
    eqs 1-3): the embedded transition-probability matrix T (rows: from,
    columns: to, only changes of facies), the sum of each wrapped diagonal
    j = 1 .. F - 1 (diag(T, j) + diag(T, j - F)), and m = (largest -
    smallest sum) / F: 1 for perfect asymmetric cycles, 0.5 for perfect
    symmetric ones, near 0 without order"""
    f = int(nfac)
    if f < 2 or len(seq) < 2:
        return 0.0
    c = np.zeros((f, f))
    a, b = seq[:-1] - 1, seq[1:] - 1
    keep = a != b
    np.add.at(c, (a[keep], b[keep]), 1.0)
    t = probabilities(c)
    i = np.arange(f)
    sums = [t[i, (i + j) % f].sum() for j in range(1, f)]
    return float((max(sums) - min(sums)) / f)


def runs_order(thick):
    """Runs order metric r of the unit thicknesses (Burgess 2016, eq. 4):
    each unit after the first is in a run of thickening (I) or thinning
    (D) units, counted by its place in the run; r = (sum I + sum D) / n
    (an equal thickness ends both runs)"""
    t = np.asarray(thick, np.float64)
    n = len(t)
    if n < 2:
        return 0.0
    si = sd = 0
    tot = 0
    for k in range(1, n):
        if t[k] > t[k - 1]:
            si, sd = si + 1, 0
        elif t[k] < t[k - 1]:
            si, sd = 0, sd + 1
        else:
            si = sd = 0
        tot += si + sd
    return tot / n


def order_test(seq, thick, nfac, shuffles=5000, seed=1):
    """Order of a succession of units against shuffled ones (Burgess 2016):
    each of the shuffles makes n random swaps of two units (facies and
    thickness together; a swap that would put two units of one facies
    together is skipped and another pair drawn); pm and pr are the shares
    of shuffles with m and r at least the observed. Returns (n, m, pm, r,
    pr)"""
    seq = np.asarray(seq, np.int64)
    if len(seq):
        # facies numbered from 1 without gaps (Burgess 2016)
        kinds, seq = np.unique(seq, return_inverse=True)
        seq = seq.astype(np.int64) + 1
        nfac = len(kinds)
    thick = np.asarray(thick, np.float64)
    n = len(seq)
    m0, r0 = markov_order(seq, nfac), runs_order(thick)
    if n < 3:
        return n, m0, math.nan, r0, math.nan
    g = np.random.default_rng(seed)
    ge_m = ge_r = 0
    for _ in range(int(shuffles)):
        f = seq.copy()
        h = thick.copy()
        done = tries = 0
        while done < n and tries < 50 * n:
            tries += 1
            a, b = g.integers(0, n, 2)
            if a == b or f[a] == f[b]:
                continue
            ok = True
            for k, v in ((a, f[b]), (b, f[a])):
                for q in (k - 1, k + 1):
                    if 0 <= q < n and q != a and q != b and f[q] == v:
                        ok = False
            if not ok:
                continue
            f[a], f[b] = f[b], f[a]
            h[a], h[b] = h[b], h[a]
            done += 1
        ge_m += markov_order(f, nfac) >= m0 - 1e-12
        ge_r += runs_order(h) >= r0 - 1e-12
    return n, m0, ge_m / shuffles, r0, ge_r / shuffles


def q_ks(lam):
    """Kolmogorov-Smirnov significance (Press et al. 1992)"""
    if lam < 1e-9:
        return 1.0
    s, sign, prev = 0.0, 1.0, 0.0
    for j in range(1, 101):
        term = sign * 2.0 * math.exp(-2.0 * j * j * lam * lam)
        s += term
        if abs(term) <= 1e-3 * prev or abs(term) <= 1e-8 * s:
            return min(max(s, 0.0), 1.0)
        sign = -sign
        prev = abs(term)
    return 1.0


def ks_exponential(t):
    """(N, mean, D, p) of the thicknesses t against an exponential of the
    same mean; N < 2 gives D = p = NaN"""
    t = np.sort(np.asarray(t, np.float64))
    n = len(t)
    if n < 2 or t.mean() <= 0:
        return n, float(t.mean()) if n else 0.0, math.nan, math.nan
    mean = float(t.mean())
    f = 1.0 - np.exp(-t / mean)
    hi = np.arange(1, n + 1) / n
    lo = np.arange(0, n) / n
    d = float(max(np.max(np.abs(hi - f)), np.max(np.abs(f - lo))))
    rn = math.sqrt(n)
    return n, mean, d, q_ks((rn + 0.12 + 0.11 / rn) * d)
