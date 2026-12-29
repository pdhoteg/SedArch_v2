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
"""Growth in place ([[growth]], stage 6): the exact solution of the growth
of the surface under a moving sea.

Equations (STAGE6_SPECIFICATION, section 2)
  (1) light-limited growth, Bosscher and Schlager (1992), water depth w > 0:
        G(w) = G_m tanh((I_0 / I_k) e^(-k w))
  (2) change of the surface z under the sea level s(t):
        dz/dt = sum_j m_j c_j f_j(t) G_j(s(t) - z)
      m the map, c the energy, bed-speed and clarity factors (fixed in a
      step), f the time curve; level_curve gives G as a table instead of eq. 1
  (4) mud in suspension, spread by mixing and lost by settling:
        div(L^2 grad T) - T + R = 0, no flux through the shoreline or the
        edge, L^2 = D h / w_s in every wet cell (h water depth, D mixing,
        w_s settling speed of the finest sediment, Soulsby 1997)

How it is solved (section 4)
  The step is cut at every point of the sea-level curve and of the time
  curves, and further where a time curve changes by more than TIME_SHARE
  of its largest value in one piece. A piece in which a time curve changes
  is checked by step doubling: it is halved while it and its two halves
  differ by more than DOUBLING_TOLERANCE at any cell, and the two halves
  are taken (pieces with constant time curves are exact). In a piece the sea moves at a steady
  rate sigma and every time curve is taken at its exact mean. In the depth
  w = s - z eq. 2 is dw/dt = sigma - H(w), with H = sum_j a_j G_j(w)
  piecewise linear between the depth points of all groups: between two
  points it is linear and has an exact exponential solution. Each cell goes
  from one depth point to the next (the exact time to reach it), or to its
  exact end position when the piece ends first. The thickness of each group
  is the exact integral of its own rate along that path, so the parts add up
  to the rise of the surface. Where H jumps and the flow on both sides points
  at the jump (a reef held at sea level), the cell stays there and the
  groups share the growth sigma by the Filippov combination of their rates
  on the two sides. No sub-steps, no stability limit.

Laws of depth G_j(w), normalised (the group's factor is G_m)
  light keys    eq. 1 as a table, a point every TABLE_SPACING m down to the
                depth where G < TABLE_FLOOR G_m; none above sea level
  level_curve   the curve, against elevation above sea level (as given)
  fuzzy rules   1 under water, 0 above sea level (the rate is in a_j)
  none          1 everywhere (sediment supply: rate x map at any depth)
"""

from __future__ import annotations

import math

import numpy as np

from ..errors import InputError
from ..numerics import REAL
from . import fuzzy as fz
from .wave_shoreface import settling_speed

# Numerical choices (section 4; tested by halving and doubling)
# m between the points of the eq. 1 table: numerical choice, ASSUMED. The
# specification's 0.25 m failed its own doubling check (at 0.5 m the 60 to
# 30 m test was 0.0113 m off, limit 0.01), so it is halved: 0.25 m must pass
TABLE_SPACING = 0.125
TABLE_FLOOR = 1.0e-6   # the table ends where G < this x G_m (4.6)
TIME_SHARE = 0.10      # a piece changes a time curve by at most this (4.1)
# Step doubling of the pieces with a time curve that changes (4.1, added 23
# December): a piece is halved while one piece and its two halves differ by
# more than DOUBLING_TOLERANCE (m, numerical tolerance, ASSUMED) at any cell,
# down to DOUBLING_SHORTEST of the step; reaching it without meeting the
# tolerance is an error
DOUBLING_TOLERANCE = 1.0e-4
DOUBLING_SHORTEST = 1.0e-6
CG_TOLERANCE = 1.0e-8  # relative residual of eq. 4 (4.7)
CG_MOST = 100000       # iterations of conjugate gradients at most (guard, ASSUMED)

# The "tropical" preset as eq. 1 (decision 1): I_0 / I_k = 10 and
# k = 0.08 1/m, inside the published ranges (I_0/I_k 4.4 to 45, k 0.04 to
# 0.16 1/m; Bosscher and Schlager 1992 as quoted by the CarboKitten manual)
TROPICAL_LIGHT_RATIO = 10.0
TROPICAL_EXTINCTION = 0.08  # 1/m

# Horizontal mixing of the mud, m2/s (decision 3): ASSUMED. Not well known;
# with h = 10 m and w_s = 1e-4 m/s it gives L of about 170 m
MUD_MIXING = 0.3

SECONDS_PER_KA = 1000.0 * 365.25 * 86400.0


# ---------------------------------------------------------------------------
# Laws of depth

class DepthLaw:
    """G(w)/G_m of one group, piecewise linear in the water depth w (m,
    positive under water) with jumps allowed at its points.

    points   depth points, increasing
    shallow  value at each point from the shallower side
    deep     value at each point from the deeper side
    Shallower than the first point the value is shallow[0], deeper than
    the last deep[-1]. Without points the value is `flat` everywhere."""

    def __init__(self, points=(), shallow=(), deep=(), flat=1.0):
        self.points = np.asarray(points, np.float64)
        self.shallow = np.asarray(shallow, np.float64)
        self.deep = np.asarray(deep, np.float64)
        self.flat = float(flat)

    def sides(self, at):
        """Values from the shallower and the deeper side at the depths at
        (increasing): (shallow, deep)"""
        at = np.asarray(at, np.float64)
        p = self.points
        if not p.size:
            v = np.full(at.shape, self.flat)
            return v, v.copy()
        i = np.searchsorted(p, at, side='left')  # p[i-1] < at <= p[i]
        exact = (i < p.size) & (p[np.minimum(i, p.size - 1)] == at)
        lo = np.maximum(i - 1, 0)
        hi = np.minimum(i, p.size - 1)
        run = p[hi] - p[lo]
        frac = np.where(run > 0, (at - p[lo]) / np.where(run > 0, run, 1),
                        0.0)
        inner = self.deep[lo] + frac * (self.shallow[hi] - self.deep[lo])
        inner = np.where(i == 0, self.shallow[0], inner)
        inner = np.where(i >= p.size, self.deep[-1], inner)
        ii = np.minimum(i, p.size - 1)
        sh = np.where(exact, self.shallow[ii], inner)
        dp = np.where(exact, self.deep[ii], inner)
        return sh, dp


def light_law(ratio, extinction, spacing=TABLE_SPACING, floor=TABLE_FLOOR):
    """Eq. 1 / G_m as a table: tanh(ratio e^(-k w)), ratio = I_0 / I_k; no
    growth above sea level"""
    k = float(extinction)
    r = float(ratio)
    # Depth where tanh(r e^(-k w)) = floor (tanh x is x for small x)
    end = math.log(r / math.atanh(floor)) / k if r > math.atanh(floor) \
        else 0.0
    n = int(math.ceil(end / spacing))
    w = np.arange(n + 1) * spacing
    g = np.tanh(r * np.exp(-k * w))
    w = np.append(w, (n + 1) * spacing)  # then nothing
    g = np.append(g, 0.0)
    shallow = g.copy()
    shallow[0] = 0.0  # above sea level: no light-limited growth
    return DepthLaw(w, shallow, g)


def curve_law(curve):
    """A level curve (factor against elevation above sea level) as a law of
    depth; flat beyond its ends, as curves are"""
    x = np.asarray(curve.x, np.float64)
    y = np.asarray(curve.y, np.float64)
    if not x.size:
        return DepthLaw(flat=1.0)
    d = -x[::-1]  # depth, increasing
    v = y[::-1]
    pts, sh, dp = [], [], []
    i = 0
    while i < d.size:
        j = i
        while j + 1 < d.size and d[j + 1] == d[i]:
            j += 1
        pts.append(d[i])
        sh.append(v[i])  # first of equal depths: the higher elevation
        dp.append(v[j])
        i = j + 1
    return DepthLaw(pts, sh, dp)


def wet_law():
    """1 under water, 0 above sea level: growth that stops at sea level"""
    return DepthLaw([0.0], [0.0], [1.0])


def merged(laws):
    """Depth points of all laws and their values on both sides,
    (points, shallow (groups, points), deep (groups, points))"""
    pts = np.unique(np.concatenate([lw.points for lw in laws] +
                                   [np.zeros(0)]))
    if not pts.size:  # laws without points: one point keeps their value
        pts = np.zeros(1)
    sh = np.zeros((len(laws), pts.size))
    dp = np.zeros((len(laws), pts.size))
    for j, lw in enumerate(laws):
        sh[j], dp[j] = lw.sides(pts)
    return pts, sh, dp


def segment_lines(pts, sh, dp):
    """p, q (groups, segments) with G = p + q w on each segment: segment 0
    shallower than the first point, segment K deeper than the last"""
    nj, k = sh.shape
    p = np.zeros((nj, k + 1))
    q = np.zeros((nj, k + 1))
    if k == 0:
        return p, q
    p[:, 0] = sh[:, 0]
    p[:, k] = dp[:, k - 1]
    if k > 1:
        run = np.diff(pts)
        q[:, 1:k] = (sh[:, 1:] - dp[:, :-1]) / run
        p[:, 1:k] = dp[:, :-1] - q[:, 1:k] * pts[:-1]
    return p, q


# ---------------------------------------------------------------------------
# One piece: sea at a steady rate, the coefficients fixed

def _phi(beta, dt):
    """(1 - e^(-beta dt)) / beta, dt for beta -> 0"""
    x = beta * dt
    # numerical switch: below it the series' error is under 1e-16 of phi
    small = np.abs(x) < 1e-8
    safe = np.where(small, 1.0, beta)
    return np.where(small, dt * (1.0 - 0.5 * x), -np.expm1(-x) / safe)


def _psi(beta, dt):
    """(dt - phi) / beta: the integral of phi over the time"""
    x = beta * dt
    # numerical switch: the series' error (x^3/120) is under 1e-14 of psi
    small = np.abs(x) < 1e-4
    safe = np.where(small, 1.0, beta)
    series = dt * dt * (0.5 - x / 6.0 + x * x / 24.0)
    return np.where(small, series, (dt - _phi(beta, dt)) / safe)


def _reach(beta, dist):
    """Time to move dist (> 0) along the exponential path whose first
    speed is 1: phi(t) = dist; inf where it is never reached"""
    x = beta * dist
    # numerical switch: below it log1p and the series agree to round-off
    small = np.abs(x) < 1e-12
    ok = x < 1.0
    safe = np.where(small | ~ok, 1.0, beta)
    t = np.where(small, dist * (1.0 + 0.5 * x),
                 -np.log1p(-np.where(ok, x, 0.0)) / safe)
    return np.where(ok | small, t, np.inf)


def solve_piece(w, a, sigma, tau, pts, sh, dp, p, q, most=1000000):
    """Move every cell over a piece of duration tau (ka).

    w      depth at the start (cells), double
    a      (groups, cells) coefficients a_j = factor map c f (m/ka)
    sigma  rate of the sea (m/ka)
    Returns (depth at the end, thickness grown by each group (groups,
    cells), number of events)."""
    nj, nc = a.shape
    k = pts.size
    grown = np.zeros((nj, nc))
    w = np.array(w, np.float64)
    left = np.full(nc, float(tau))
    # Cells where nothing grows just follow the sea
    act = np.flatnonzero(a.sum(axis=0) > 0)
    w_all = w + sigma * tau
    w_all[act] = w[act]
    w = w_all
    if not act.size or tau <= 0:
        return w, grown, 0
    i = np.searchsorted(pts, w[act], side='left')
    at_point = (i < k) & (pts[np.minimum(i, max(k - 1, 0))] == w[act]) \
        if k else np.zeros(act.size, bool)
    idx = i.copy()  # point index (at a point) or segment index
    came = np.zeros(act.size, np.int8)  # +1 came down from a point, -1 up
    events = 0
    for _ in range(most):
        if not act.size:
            break
        events += act.size
        aa = a[:, act]
        done = np.zeros(act.size, bool)
        # Cells at a point
        on = np.flatnonzero(at_point)
        if on.size:
            ip = idx[on]
            gl = sh[:, ip]
            gr = dp[:, ip]
            hl = (aa[:, on] * gl).sum(axis=0)
            hr = (aa[:, on] * gr).sum(axis=0)
            vl = sigma - hl
            vr = sigma - hr
            held = (vl >= 0) & (vr <= 0)
            if held.any():
                h = on[held]
                den = vr[held] - vl[held]
                lam = np.where(den != 0, vr[held] / np.where(den != 0, den,
                                                            1), 0.5)
                rate = aa[:, h] * (lam * gl[:, held] +
                                   (1 - lam) * gr[:, held])
                grown[:, act[h]] += rate * left[act[h]]
                w[act[h]] = pts[ip[held]]
                left[act[h]] = 0.0
                done[h] = True
            mv = ~held
            down = mv & (vr > 0)
            up = mv & ~down
            m = on[down]
            at_point[m] = False
            idx[m] = ip[down] + 1
            came[m] = 1
            m = on[up]
            at_point[m] = False
            idx[m] = ip[up]
            came[m] = -1
        # Cells in a segment
        ins = np.flatnonzero(~at_point & ~done)
        if ins.size:
            c = act[ins]
            sg = idx[ins]
            pj = p[:, sg]
            qj = q[:, sg]
            alpha = (aa[:, ins] * pj).sum(axis=0)
            beta = (aa[:, ins] * qj).sum(axis=0)
            w0 = w[c]
            v = sigma - alpha - beta * w0
            # Rounding can turn the speed against the way the cell came
            # from a point: it stays there
            still = (v == 0) | ((came[ins] > 0) & (v < 0)) | \
                ((came[ins] < 0) & (v > 0))
            v = np.where(still, 0.0, v)
            tgt_i = np.where(v > 0, sg, sg - 1)
            has = (v != 0) & (tgt_i >= 0) & (tgt_i < k)
            tgt = np.where(has, pts[np.clip(tgt_i, 0, max(k - 1, 0))]
                           if k else 0.0, w0)
            dist = np.where(has, (tgt - w0) / np.where(v != 0, v, 1), 0.0)
            tstar = np.where(has, _reach(beta, np.maximum(dist, 0.0)),
                             np.inf)
            rem = left[c]
            reach = tstar < rem
            dt = np.where(reach, tstar, rem)
            phi = _phi(beta, dt)
            psi = _psi(beta, dt)
            wint = w0 * dt + v * psi
            grown[:, c] += aa[:, ins] * (pj * dt + qj * wint)
            w_new = np.where(reach, tgt, w0 + v * phi)
            w[c] = w_new
            left[c] = np.where(reach, rem - dt, 0.0)
            done[ins[~reach]] = True
            r = ins[reach]
            at_point[r] = True
            idx[r] = tgt_i[reach]
            came[r] = 0
        keep = ~done
        act, at_point, idx, came = act[keep], at_point[keep], idx[keep], \
            came[keep]
    else:
        raise RuntimeError('growth: a piece did not end')
    return w, grown, events


# ---------------------------------------------------------------------------
# Pieces of a step

def _curve_mean(curve, a, b):
    """Exact mean of a curve over (a, b) inside which it is linear"""
    if not len(curve):
        return 1.0
    return float(curve.evaluate(0.5 * (a + b)))


def _largest_abs(curve):
    return float(np.abs(curve.y).max()) if len(curve) else 0.0


def pieces(begin, end, sea_curve, time_curves, share=TIME_SHARE):
    """Times that cut the step (begin, end): the points of the sea-level
    curve and of the time curves inside it, then cut further where a time
    curve changes by more than share of its largest value"""
    begin, end = float(begin), float(end)
    cuts = [begin, end]
    for c in [sea_curve] + list(time_curves):
        if len(c):
            x = np.asarray(c.x, np.float64)
            cuts.extend(x[(x > begin) & (x < end)].tolist())
    cuts = np.unique(np.array(cuts))
    out = [cuts[0]]
    for a, b in zip(cuts[:-1], cuts[1:]):
        n = 1
        if share > 0:
            for c in time_curves:
                big = _largest_abs(c)
                if big <= 0:
                    continue
                fa = float(c.evaluate(a))
                fb = 2.0 * float(c.evaluate(0.5 * (a + b))) - fa  # b from left
                # 1e-12: round-off guard so an exact multiple is not cut once more
                n = max(n, int(math.ceil(abs(fb - fa) / (share * big) -
                                         1e-12)))
        for i in range(1, n + 1):
            out.append(b if i == n else a + (b - a) * i / n)
    return np.array(out)


def _sea_piece(sea_curve, a, b):
    """Sea level at a (from the right) and its steady rate in (a, b)"""
    if not len(sea_curve):
        return 0.0, 0.0
    s0 = float(sea_curve.evaluate(a))
    sm = float(sea_curve.evaluate(0.5 * (a + b)))
    return s0, (sm - s0) / (0.5 * (b - a))


# ---------------------------------------------------------------------------
# Groups

def light_keys(g):
    """Are the light keys of eq. 1 given in group g?"""
    return g.surface_light is not None or g.saturating_light is not None \
        or g.light_extinction is not None


def group_law(g, ruled, spacing=TABLE_SPACING, floor=TABLE_FLOOR):
    """The law of depth of group g; ruled: it has fuzzy rules"""
    if ruled:
        return wet_law()
    if light_keys(g):
        return light_law(float(g.surface_light) / float(g.saturating_light),
                         g.light_extinction, spacing, floor)
    if g.factory == 'tropical' and (g.level_from_factory or
                                    not len(g.level_curve)):
        return light_law(TROPICAL_LIGHT_RATIO, TROPICAL_EXTINCTION, spacing,
                         floor)
    if len(g.level_curve):
        return curve_law(g.level_curve)
    return DepthLaw(flat=1.0)


def check_groups(groups, shape):
    """Values of the groups that growth cannot have. Raises InputError."""
    for i, g in enumerate(groups):
        gid = f'[[growth]] {i + 1}'
        if not (np.isfinite(g.factor) and g.factor >= 0):
            raise InputError(f'{gid}: factor ({g.factor:g}) must be 0 or '
                             'more (the largest growth rate, m/ka)')
        if g.map is not None and np.asarray(g.map).size:
            m = np.asarray(g.map, np.float64)
            bad = ~(np.isfinite(m) & (m >= 0))
            if bad.any():
                ix, iy = np.argwhere(bad)[0][:2]
                raise InputError(f'{gid}: the map is {m[ix, iy]:g} at node '
                                 f'({ix + 1}, {iy + 1}); it must be 0 or '
                                 'more')
        for k in ('level_curve', 'time_curve', 'energy_curve',
                  'clarity_curve', 'bed_speed_curve'):
            c = getattr(g, k)
            if len(c) and (np.asarray(c.y) < 0).any():
                raise InputError(f'{gid}: {k} has a value below 0; a '
                                 'growth factor must be 0 or more')


def uses_bed_speed(groups):
    """Does any group read the speed of the waves at the bed?"""
    return any(len(g.bed_speed_curve) for g in groups)


def uses_turbidity(groups, sets, rules):
    """Does any group read the turbidity (clarity curve or a fuzzy rule on
    clastic_rate)?"""
    if any(len(g.clarity_curve) for g in groups):
        return True
    for _, conds, _ in rules:
        for name, _ in conds:
            if sets[name][0] == 'clastic_rate':
                return True
    return False


def grown_sediments(groups):
    """Indices (from 0) of the sediments that a group grows"""
    return sorted({int(REAL(g.sed_id) + REAL(0.5)) - 1 for g in groups})


def not_grown(strata, grown):
    """Thickness (m) of the sediment that is not grown, (nx, ny)"""
    d = strata.deposit()
    keep = np.ones(strata.nsed, bool)
    keep[grown] = False
    return d[:, :, keep].sum(axis=2)


# ---------------------------------------------------------------------------
# Muddy water, eq. 4

def spread_mud(rate, depth, cellside, length=None, mixing=MUD_MIXING,
               settling=1e-4, tol=CG_TOLERANCE):
    """Turbidity T (m/ka) from the rate R (m/ka) at which sediment that is
    not grown builds up, under water (depth > 0) only: div(L^2 grad T) - T
    + R = 0, no flux through the shoreline or the edge. length: L (m)
    everywhere (clarity_distance; 0: no spreading); otherwise L^2 = mixing
    (m2/s) x depth / settling (m/s). Conjugate gradients with the diagonal
    as preconditioner, to the relative residual tol. Returns (T, iterations)."""
    r = np.where(depth > 0, np.asarray(rate, np.float64), 0.0)
    wet = depth > 0
    if length is not None:
        if length <= 0:
            return r, 0
        l2 = np.where(wet, float(length) ** 2, 0.0)
    else:
        l2 = np.where(wet, mixing * np.maximum(depth, 0.0) / settling, 0.0)
    dx2 = float(cellside) ** 2
    # Face conductances between two wet cells (arithmetic mean of L^2)
    kx = np.where(wet[1:, :] & wet[:-1, :],
                  0.5 * (l2[1:, :] + l2[:-1, :]), 0.0) / dx2
    ky = np.where(wet[:, 1:] & wet[:, :-1],
                  0.5 * (l2[:, 1:] + l2[:, :-1]), 0.0) / dx2
    diag = np.ones(r.shape)
    diag[1:, :] += kx
    diag[:-1, :] += kx
    diag[:, 1:] += ky
    diag[:, :-1] += ky

    def apply(t):
        out = diag * t
        out[1:, :] -= kx * t[:-1, :]
        out[:-1, :] -= kx * t[1:, :]
        out[:, 1:] -= ky * t[:, :-1]
        out[:, :-1] -= ky * t[:, 1:]
        return np.where(wet, out, t)

    b = r
    nb = math.sqrt(float((b * b).sum()))
    if nb == 0:
        return np.zeros(r.shape), 0
    x = b / diag
    res = b - apply(x)
    z = res / diag
    d = z.copy()
    rz = float((res * z).sum())
    it = 0
    while math.sqrt(float((res * res).sum())) > tol * nb:
        if it >= CG_MOST:
            raise RuntimeError('growth: the turbidity did not converge')
        ad = apply(d)
        alpha = rz / float((d * ad).sum())
        x += alpha * d
        res -= alpha * ad
        z = res / diag
        rz_new = float((res * z).sum())
        d = z + (rz_new / rz) * d
        rz = rz_new
        it += 1
    return np.where(wet, x, 0.0), it


def finest_settling(diameters):
    """Settling speed (m/s, Soulsby 1997) of the finest sediment (mm)"""
    d = float(np.min(np.asarray(diameters, np.float64))) * 1e-3
    return settling_speed(d)


# ---------------------------------------------------------------------------
# A step

def coefficients(groups, shape, wave_energy, turbidity, rates, bed_speed=(),
                 slope=()):
    """factor x map x energy factor x clarity factor x bed-speed factor (x
    fuzzy rate) of each group, (groups, nx, ny), double; the time curve comes
    on top. bed_speed: the largest speed of the waves at the bed (m/s),
    slope: that of the bed (degrees)"""
    out = np.zeros((len(groups),) + tuple(shape))
    we = wave_energy if np.asarray(wave_energy).size else np.zeros(shape)
    tb = turbidity if np.asarray(turbidity).size else np.zeros(shape)
    for j, g in enumerate(groups):
        c = np.full(shape, float(g.factor))
        if g.map is not None and np.asarray(g.map).size:
            m = np.asarray(g.map, np.float64)
            c *= m if m.ndim == 2 else m[:, :, 0]
        if len(g.energy_curve):
            c *= g.energy_curve.evaluate(we)
        if len(g.clarity_curve):
            c *= g.clarity_curve.evaluate(tb)
        if len(g.bed_speed_curve):
            v = bed_speed if np.asarray(bed_speed).size else np.zeros(shape)
            part = g.bed_speed_curve.evaluate(v)
            if g.bed_speed_slope is not None:
                part = np.where(np.asarray(slope) > float(g.bed_speed_slope),
                                1.0, part)
            c *= part
        if rates[j] is not None:
            c *= rates[j]
        out[j] = c
    return out


def fuzzy_rates(groups, sets, rules, top, sea, wave_energy, turbidity,
                cellside):
    """Rate (m/ka) of each group with fuzzy rules at the start of the step
    (Nordlund 1999, processes/fuzzy.py); None for the others"""
    out = [None] * len(groups)
    if not rules:
        return out
    shape = top.shape
    inputs = {
        'water_depth': float(sea) - np.asarray(top, np.float64),
        'wave_energy': (np.asarray(wave_energy, np.float64)
                        if np.asarray(wave_energy).size else np.zeros(shape)),
        'clastic_rate': (np.asarray(turbidity, np.float64)
                         if np.asarray(turbidity).size else np.zeros(shape)),
        'slope': fz.slope_degrees(top, cellside),
    }
    for j in sorted({g for g, _, _ in rules}):
        rr = [(c, t) for g, c, t in rules if g == j]
        out[j] = fz.infer(sets, rr, inputs)
    return out


def grow(top, begin, end, sea_curve, groups, coeff, laws, share=TIME_SHARE,
         tolerance=DOUBLING_TOLERANCE, shortest=DOUBLING_SHORTEST):
    """Grow over the step (begin, end): top (nx, ny) and coeff (groups, nx,
    ny) as from coefficients(); laws one per group. Returns (thickness of
    each group (groups, nx, ny), number of pieces, number of events).
    Double precision throughout. tolerance 0: no step doubling."""
    shape = top.shape
    nj = len(groups)
    z = np.asarray(top, np.float64).ravel().copy()
    a0 = coeff.reshape(nj, -1)
    pts, sh, dp = merged(laws)
    p, q = segment_lines(pts, sh, dp)
    cuts = pieces(begin, end, sea_curve, [g.time_curve for g in groups],
                  share)
    grown = np.zeros((nj, z.size))
    count = [0, 0]  # pieces, events
    least = shortest * (float(end) - float(begin))

    def solve(zz, ta, tb):
        s0, sigma = _sea_piece(sea_curve, ta, tb)
        f = np.array([_curve_mean(g.time_curve, ta, tb) for g in groups])
        _, dg, ev = solve_piece(s0 - zz, a0 * f[:, None], sigma, tb - ta,
                                pts, sh, dp, p, q)
        count[1] += ev
        return dg

    def varies(ta, tb):
        for g in groups:
            c = g.time_curve
            if len(c) and float(c.evaluate(ta)) != \
                    2.0 * float(c.evaluate(0.5 * (ta + tb))) - \
                    float(c.evaluate(ta)):
                return True
        return False

    def doubled(zz, ta, tb, one):
        """Grown over (ta, tb) by step doubling; one: the piece in one go"""
        tm = 0.5 * (ta + tb)
        h1 = solve(zz, ta, tm)
        h2 = solve(zz + h1.sum(axis=0), tm, tb)
        two = h1 + h2
        diff = float(np.abs(two.sum(axis=0) - one.sum(axis=0)).max())
        if diff <= tolerance:
            count[0] += 2
            return two
        if tb - ta <= 2.0 * least:
            raise RuntimeError(
                f'growth: step doubling reached its shortest piece '
                f'({tb - ta:.3g} ka from {ta:g} ka) and the halves still '
                f'differ by {diff:.3g} m (tolerance {tolerance:g} m)')
        d1 = doubled(zz, ta, tm, h1)
        z1 = zz + d1.sum(axis=0)  # the first half changed, so its end too
        return d1 + doubled(z1, tm, tb, solve(z1, tm, tb))

    for ta, tb in zip(cuts[:-1], cuts[1:]):
        if tb - ta <= 0:
            continue
        one = solve(z, ta, tb)
        if tolerance > 0 and varies(ta, tb):
            dg = doubled(z, ta, tb, one)
        else:
            dg = one
            count[0] += 1
        grown += dg
        z += dg.sum(axis=0)
    return grown.reshape((nj,) + shape), count[0], count[1]


def lay_growth(strata, top, groups, grown):
    """Put the thickness grown by each group into the top layer, as its
    sediment, and raise the surface"""
    load = strata.new_load()
    total = grown.sum(axis=0)
    for j, g in enumerate(groups):
        i = int(REAL(g.sed_id) + REAL(0.5)) - 1
        load[:, :, i] += grown[j].astype(REAL)
    strata.lay(load)
    top[...] = (np.asarray(top, np.float64) + total).astype(top.dtype)
    return total


__all__ = ['DepthLaw', 'light_law', 'curve_law', 'wet_law', 'merged',
           'segment_lines', 'solve_piece', 'pieces', 'group_law',
           'check_groups', 'uses_turbidity', 'uses_bed_speed',
           'grown_sediments', 'not_grown',
           'spread_mud', 'finest_settling', 'coefficients', 'fuzzy_rates',
           'grow', 'lay_growth', 'MUD_MIXING', 'TABLE_SPACING',
           'TABLE_FLOOR', 'TIME_SHARE', 'CG_TOLERANCE', 'DOUBLING_TOLERANCE',
           'DOUBLING_SHORTEST',
           'TROPICAL_LIGHT_RATIO', 'TROPICAL_EXTINCTION']
