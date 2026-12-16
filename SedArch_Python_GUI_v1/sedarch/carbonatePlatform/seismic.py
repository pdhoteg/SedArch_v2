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
"""From the platform to seismic: one section of what the platform laid,
taken through texture, compaction, diagenesis, rock physics and an earth
model to synthetic seismic ([carbonatePlatform.seismic]; the workflow of
Li and AlKawai 2026, CarboSeis v0.1, with its tables as the defaults).

1. Layers. The record holds, for each step and node of the section, what
   each factory laid, what was taken back, the surface at the end of the
   step and the sea level. What survives of each step is the running total
   of the net thickness cut back by every later minimum (erosion takes
   the youngest first); a surviving layer keeps the factory shares of
   what was laid in its step. What lies under the first recorded step
   (start_time) is the basement. The water depth of deposition is the sea
   level less the surface at the end of the step.
2. Textures (Dunham: boundstone, grainstone, packstone, wackestone,
   mudstone, argillaceous): each factory gives its texture shares in
   shallow, mid and deep water; the classes are weighed by logistic steps
   at the fair-weather and storm wave bases (width `class_width`).
3. Compaction: porosity phi0 exp(-c z) by texture (shares weigh phi0 and
   c), the solid of each layer kept: its compacted base z2 solves
   (z2 - z1) - phi0 / c (exp(-c z1) - exp(-c z2)) = solid (Newton), from
   the top of each column down; the top of a column lies `overburden`
   plus its depth below the highest column under the sea floor.
4. Exposure: the time a layer spends within `meteoric_zone` m of a
   surface above sea level (depth = what was laid on it since), from its
   own step on.
5. Diagenesis: porosity split into interparticle, stiff (mouldic, vuggy)
   and crack pores by texture; meteoric m = exposure / (exposure +
   meteoric_time) adds mouldic_gain m g to the stiff pores and takes
   cement_loss m g from the interparticle ones (g: boundstone +
   grainstone + half the packstone); burial cement exp(-rate (z - depth))
   on the interparticle pores below `burial_cement_depth`; optional
   dolomite and leaching zones under the platform top; argillaceous
   texture holds `clay_share` clay.
6. Rock physics: Voigt-Reuss-Hill mineral mix; dry pores by differential
   effective medium (Runge-Kutta 4, `medium_steps`) with the spheroid P
   and Q factors of Berryman (1980) at the three aspect ratios; Gassmann
   brine (or brine and gas, Wood) substitution.
7. Earth model: water (1500 m/s, 1.03 g/cm3), clastic overburden and fill
   (Vp = clastic_velocity + clastic_gradient x burial, at most
   clastic_max_velocity; Gardner density 0.31 Vp^0.25; Castagna Vs),
   the compacted platform, the basement; Backus averages (P and S moduli
   harmonic, density arithmetic) on a `depth_step` grid, traces every
   `trace_spacing` m.
8. Seismic: normal-incidence reflectivity; level 1: spikes at their two-way
   times on a fine grid, convolved with a zero-phase Ricker and resampled;
   level 2: point-spread imaging in depth (Lecomte et al. 2015), the
   Ricker band at the window's median velocity and the dips up to
   `max_dip` (tapered over 10 degrees), in overlapping windows, scaled so
   that a flat reflector has the level-1 amplitude, then put into time.
"""

from __future__ import annotations

import math

import numpy as np

TEXTURES = ('boundstone', 'grainstone', 'packstone', 'wackestone',
            'mudstone', 'argillaceous')
WATER_V, WATER_RHO = 1500.0, 1.03


# 1. Layers

def preserved(net):
    """Thickness each step leaves (steps, nodes): the running total of the
    net thickness cut back by every later minimum, on a base at the
    deepest level reached (0 or below)"""
    total = np.cumsum(net, axis=0)
    later_min = np.minimum.accumulate(total[::-1], axis=0)[::-1]
    base = np.minimum(later_min[:1], 0.0)
    return np.maximum(np.diff(later_min, axis=0, prepend=base), 0.0)


# 2. Textures

def _logistic(u):
    return 1.0 / (1.0 + np.exp(-np.clip(u, -60.0, 60.0)))


def class_weights(depth, fair, storm, width):
    """Weights of the shallow, mid and deep classes at water depth"""
    a = _logistic((depth - fair) / width)
    b = _logistic((depth - storm) / width)
    return 1.0 - a, a - b, b


def textures(shares, depth, tables, fair, storm, width):
    """Texture fractions (layers, 6, nodes) from the factory shares
    (layers, factories, nodes); tables (factories, 3, 6)"""
    w = class_weights(depth, fair, storm, width)
    tab = np.asarray(tables, float)
    out = np.zeros((shares.shape[0], len(TEXTURES), shares.shape[2]))
    for c in range(3):
        out += np.einsum('lfn,ft->ltn', shares * w[c][:, None, :],
                         tab[:, c, :])
    return out


def _normalised(tex):
    s = tex.sum(axis=1, keepdims=True)
    n = tex.shape[1]
    return np.where(s > 0, tex / np.where(s > 0, s, 1.0), 1.0 / n)


# 3. Compaction

def compact(h, tex, phi0_t, c_t, top_burial, iterations=8):
    """Compacted thickness, porosity, mid burial depth and solid of each
    layer (layers, nodes; layer 0 the oldest); c_t in 1/m"""
    w = _normalised(tex)
    phi0 = np.einsum('ltn,t->ln', w, np.asarray(phi0_t, float))
    c = np.einsum('ltn,t->ln', w, np.asarray(c_t, float))
    solid = h * (1.0 - phi0)
    hc = np.zeros_like(h)
    mid = np.zeros_like(h)
    z1 = np.asarray(top_burial, float).copy()
    for k in range(h.shape[0] - 1, -1, -1):
        p0, ck, sk = phi0[k], c[k], solid[k]
        z2 = z1 + sk / np.maximum(1.0 - p0 * np.exp(-ck * z1), 1e-6)
        for _ in range(iterations):
            e1, e2 = np.exp(-ck * z1), np.exp(-ck * z2)
            g = (z2 - z1) - p0 / ck * (e1 - e2) - sk
            z2 = z2 - g / (1.0 - p0 * e2)
        z2 = np.maximum(z2, z1)
        hc[k] = z2 - z1
        mid[k] = 0.5 * (z1 + z2)
        z1 = z2
    phi = np.where(hc > 1e-9, 1.0 - solid / np.where(hc > 1e-9, hc, 1.0),
                   phi0 * np.exp(-c * mid))
    return hc, np.clip(phi, 0.0, 0.95), mid, solid


# 4. Exposure

def exposure_time(h, exposed_time, zone):
    """Time (ka) each layer spends within zone m of an exposed surface;
    h (steps, nodes) preserved thickness, exposed_time (steps, nodes) the
    time the surface was above sea level in each step. A layer counts
    from its own step (the surface is then its top) to the last step that
    has laid less than zone m on it"""
    nl, n = h.shape
    above = np.cumsum(h, axis=0)          # m laid up to each step
    run = np.cumsum(exposed_time, axis=0)
    before = np.vstack([np.zeros((1, n)), run[:-1]])
    out = np.zeros((nl, n))
    steps = np.arange(nl)
    for j in range(n):
        last = np.searchsorted(above[:, j], above[:, j] + zone,
                               side='left') - 1
        last = np.clip(last, steps, nl - 1)
        out[:, j] = run[last, j] - before[:, j]
    return out


# 5. Diagenesis

def diagenesis(phi, tex, exposure, mid, below_top, q):
    """Pores by type and minerals of each layer (dict of arrays)"""
    w = _normalised(tex)
    w = np.where(tex.sum(axis=1, keepdims=True) > 0, w, 0.0)
    share = np.einsum('ltn,tp->lpn', w, np.asarray(q.pore_shares, float))
    share /= np.maximum(share.sum(axis=1, keepdims=True), 1e-12)
    inter, stiff, crack = (phi * share[:, i] for i in range(3))
    grainy = w[:, 0] + w[:, 1] + 0.5 * w[:, 2]
    if q.meteoric_time > 0:
        m = exposure / (exposure + q.meteoric_time)
        stiff = stiff + q.mouldic_gain * m * grainy
        inter = np.maximum(inter - q.cement_loss * m * grainy, 0.0)
    if q.burial_cement_rate > 0:
        deep = np.maximum(mid - q.burial_cement_depth, 0.0)
        inter = inter * np.exp(-q.burial_cement_rate * 1e-3 * deep)
    dol = np.zeros_like(phi)
    if q.dolomite_zone > 0:
        zone = below_top < q.dolomite_zone
        dol = np.where(zone, q.dolomite_share, 0.0)
        inter = np.where(zone, np.maximum(inter + q.dolomite_gain, 0.0),
                         inter)
    if q.leaching_zone > 0:
        stiff = np.where(below_top < q.leaching_zone,
                         stiff + q.leaching_gain, stiff)
    clay = w[:, 5] * q.clay_share
    calcite = np.clip(1.0 - dol - clay, 0.0, 1.0)
    return {'inter': inter, 'stiff': stiff, 'crack': crack,
            'phi': inter + stiff + crack, 'calcite': calcite,
            'dolomite': dol, 'clay': clay}


# 6. Rock physics (moduli GPa, density g/cm3)

def hill(fracs, k, g, rho):
    """Voigt-Reuss-Hill bulk and shear moduli and density of a mix"""
    kv = sum(f * a for f, a in zip(fracs, k))
    gv = sum(f * a for f, a in zip(fracs, g))
    kr = 1.0 / sum(f / a for f, a in zip(fracs, k))
    gr = 1.0 / sum(f / a for f, a in zip(fracs, g))
    return 0.5 * (kv + kr), 0.5 * (gv + gr), sum(
        f * a for f, a in zip(fracs, rho))


def spheroid_pq(km, gm, alpha, ki=0.0, gi=0.0):
    """P and Q of spheroidal inclusions (ki, gi) of aspect ratio alpha < 1
    in a matrix (km, gm): Berryman (1980), in the form of Mavko et al.,
    The Rock Physics Handbook, Sect. 4.8; P = Tiijj / 3, Q = Tijij / 5,
    which tend to the sphere values as alpha tends to 1"""
    a = float(alpha)
    th = a / (1.0 - a * a) ** 1.5 * (math.acos(a) - a * math.sqrt(1 - a * a))
    f = a * a / (1.0 - a * a) * (3.0 * th - 2.0)
    r = 3.0 * gm / (3.0 * km + 4.0 * gm)
    A = gi / gm - 1.0
    B = (ki / km - gi / gm) / 3.0
    s = 3.0 - 4.0 * r
    f1 = 1 + A * (1.5 * (f + th) - r * (1.5 * f + 2.5 * th - 4.0 / 3.0))
    f2 = (1 + A * (1 + 1.5 * (f + th) - 0.5 * r * (3 * f + 5 * th))
          + B * s + 0.5 * A * (A + 3 * B) * s
          * (f + th - r * (f - th + 2 * th * th)))
    f3 = 1 + A * (1 - (f + 1.5 * th) + r * (f + th))
    f4 = 1 + 0.25 * A * (f + 3 * th - r * (f - th))
    f5 = A * (-f + r * (f + th - 4.0 / 3.0)) + B * th * s
    f6 = 1 + A * (1 + f - r * (f + th)) + B * (1 - th) * s
    f7 = 2 + 0.25 * A * (3 * f + 9 * th - r * (3 * f + 5 * th)) + B * th * s
    f8 = A * (1 - 2 * r + 0.5 * f * (r - 1) + 0.5 * th * (5 * r - 3)) + \
        B * (1 - th) * s
    f9 = A * ((r - 1) * f - r * th) + B * th * s
    tiijj = 3.0 * f1 / f2
    tijij = 2.0 / f3 + 1.0 / f4 + (f4 * f5 + f6 * f7 - f8 * f9) / (f2 * f4)
    return tiijj / 3.0, tijij / 5.0


def sphere_pq(km, gm, ki=0.0, gi=0.0):
    """P and Q of spheres (Mavko et al., Sect. 4.8)"""
    z = gm / 6.0 * (9 * km + 8 * gm) / (km + 2 * gm)
    return (km + 4.0 / 3.0 * gm) / (ki + 4.0 / 3.0 * gm), \
        (gm + z) / (gi + z)


def dry_frame(km, gm, pores, alphas, steps=20):
    """Dry moduli: empty pores of several aspect ratios (porosities pores)
    added in fixed proportions by differential effective medium,
    (1 - y) dK/dy = -K P, (1 - y) dG/dy = -G Q, Runge-Kutta 4"""
    km = np.asarray(km, float)
    gm = np.asarray(gm, float)
    total = sum(np.broadcast_to(p, km.shape) for p in pores)
    part = [np.where(total > 0, p / np.where(total > 0, total, 1.0), 0.0)
            for p in pores]

    def slope(k, g, y):
        dk = np.zeros_like(k)
        dg = np.zeros_like(g)
        for w, a in zip(part, alphas):
            p, q = spheroid_pq(k, g, a)
            dk -= w * k * p
            dg -= w * g * q
        return dk / (1.0 - y), dg / (1.0 - y)

    k, g = km.copy(), gm.copy()
    hs = total / steps
    for i in range(steps):
        y = i * hs
        a1 = slope(k, g, y)
        a2 = slope(k + 0.5 * hs * a1[0], g + 0.5 * hs * a1[1], y + 0.5 * hs)
        a3 = slope(k + 0.5 * hs * a2[0], g + 0.5 * hs * a2[1], y + 0.5 * hs)
        a4 = slope(k + hs * a3[0], g + hs * a3[1], y + hs)
        k = np.maximum(k + hs / 6 * (a1[0] + 2 * a2[0] + 2 * a3[0] + a4[0]),
                       1e-6)
        g = np.maximum(g + hs / 6 * (a1[1] + 2 * a2[1] + 2 * a3[1] + a4[1]),
                       1e-6)
    return k, g


def gassmann(kdry, km, kfl, phi):
    phi = np.maximum(phi, 1e-9)
    return kdry + (1 - kdry / km) ** 2 / (
        phi / kfl + (1 - phi) / km - kdry / km ** 2)


def elastic(d, q, gas=None):
    """Vp, Vs (m/s) and density (g/cm3) of the layers from diagenesis d;
    gas: gas saturation of each layer (None: brine)"""
    km, gm, rhom = hill([d['calcite'], d['dolomite'], d['clay']],
                        [q.calcite[0], q.dolomite[0], q.clay[0]],
                        [q.calcite[1], q.dolomite[1], q.clay[1]],
                        [q.calcite[2], q.dolomite[2], q.clay[2]])
    phi = d['phi']
    if gas is None:
        kfl = np.full_like(phi, q.brine[0])
        rhofl = np.full_like(phi, q.brine[2])
    else:
        kfl = 1.0 / (gas / q.gas[0] + (1 - gas) / q.brine[0])
        rhofl = gas * q.gas[2] + (1 - gas) * q.brine[2]
    rho = (1 - phi) * rhom + phi * rhofl
    kd, gd = dry_frame(km, gm, [d['inter'], d['stiff'], d['crack']],
                       q.pore_aspect_ratios, q.medium_steps)
    ks = gassmann(kd, km, kfl, phi)
    vp = np.sqrt((ks + 4.0 / 3.0 * gd) / rho) * 1e3
    vs = np.sqrt(gd / rho) * 1e3
    return vp, vs, rho


# 7. Earth model

def clastic(depth, q):
    """Vp, Vs, density of the clastic overburden and fill at depth"""
    b = np.maximum(depth - q.water_depth, 0.0)
    vp = np.minimum(q.clastic_velocity + q.clastic_gradient * b,
                    q.clastic_max_velocity)
    # Vs of the mudrock line, held at 0 where Vp is under 1360 m/s (the
    # line gives no shear strength there; our choice, not a fixed floor)
    return vp, np.maximum((vp - 1360.0) / 1.16, 0.0), 0.31 * vp ** 0.25


class EarthModel:
    """Depth grid (cells, traces) of Vp, Vs, density and the carbonate
    layer of each cell (-1 none)"""

    def __init__(self, x, top, base, vp, vs, rho, q):
        """top, base: (layers, traces) depths (m below sea level) of the
        layers' tops and bases; vp, vs, rho: the layers'"""
        dz = q.depth_step
        zmax = float(base.max()) + q.basement_thickness
        nz = int(math.ceil(zmax / dz))
        edges = np.arange(nz + 1) * dz
        nt = len(x)
        self.x, self.dz = np.asarray(x, float), dz
        self.z = 0.5 * (edges[1:] + edges[:-1])
        self.vp = np.zeros((nz, nt))
        self.vs = np.zeros((nz, nt))
        self.rho = np.zeros((nz, nt))
        self.layer = -np.ones((nz, nt), int)
        self.top, self.base = top, base
        bvp, bvs, brho = q.basement
        nl = top.shape[0]
        for j in range(nt):
            ctop = float(top[:, j].min())
            cl = edges[(edges > q.water_depth) & (edges < ctop)]
            cb = np.concatenate([[q.water_depth], cl, [ctop]])
            cv, cs, cr = clastic(0.5 * (cb[1:] + cb[:-1]), q)
            order = np.arange(nl - 1, -1, -1)
            keep = order[(base[order, j] - top[order, j]) > 1e-9]
            bounds = np.concatenate([[0.0], cb, base[keep, j],
                                     [zmax + dz]])
            pv = np.concatenate([[WATER_V], cv, vp[keep, j], [bvp]])
            ps = np.concatenate([[0.0], cs, vs[keep, j], [bvs]])
            pr = np.concatenate([[WATER_RHO], cr, rho[keep, j], [brho]])
            pl = np.concatenate([[-1], -np.ones(len(cv), int), keep, [-1]])
            th = np.diff(bounds)
            m = pr * (pv * 1e-3) ** 2
            g = pr * (ps * 1e-3) ** 2

            def cell(v):
                run = np.concatenate([[0.0], np.cumsum(th * v)])
                return np.diff(np.interp(edges, bounds, run)) / dz
            inv_m = cell(1.0 / m)
            dens = cell(pr)
            inv_g = cell(np.where(g > 0, 1.0 / np.maximum(g, 1e-12), 1e12))
            self.rho[:, j] = dens
            self.vp[:, j] = np.sqrt(1.0 / inv_m / dens) * 1e3
            self.vs[:, j] = np.where(
                inv_g < 1e6, np.sqrt(1.0 / np.maximum(inv_g, 1e-12) / dens)
                * 1e3, 0.0)
            at = np.clip(np.searchsorted(bounds, self.z, side='right') - 1,
                         0, len(pl) - 1)
            self.layer[:, j] = pl[at]

    @property
    def impedance(self):
        return self.rho * self.vp

    def twt(self):
        """Two-way time (s) at the top of each cell"""
        t = np.zeros_like(self.vp)
        t[1:] = 2.0 * np.cumsum(self.dz / self.vp[:-1], axis=0)
        return t

    def time_of(self, depth):
        """Two-way time (s) of depths (n, traces)"""
        t = self.twt()
        zt = np.arange(self.vp.shape[0]) * self.dz
        return np.array([np.interp(depth[:, j], zt, t[:, j])
                         for j in range(depth.shape[1])]).T


# 8. Seismic

def reflectivity(z):
    r = np.zeros_like(z)
    r[1:] = (z[1:] - z[:-1]) / (z[1:] + z[:-1])
    return r


def ricker(f0, dt):
    """Zero-phase Ricker sampled at dt, its peak on the middle sample"""
    half = int(round(2.0 / (f0 * dt)))
    t = np.arange(-half, half + 1) * dt
    a = (math.pi * f0 * t) ** 2
    return (1 - 2 * a) * np.exp(-a)


def ricker_band(f, f0):
    """Amplitude spectrum of a Ricker, 1 at f0"""
    u = (f / f0) ** 2
    return u * np.exp(1.0 - u)


def level1(em, f0, dt, fine):
    """Convolution in two-way time: (times, section (samples, traces))"""
    r = reflectivity(em.impedance)
    t = em.twt()
    nf = int(math.ceil(t[-1].max() / fine)) + 2
    spikes = np.zeros((nf, r.shape[1]))
    pos = t / fine
    i0 = np.floor(pos).astype(int)
    w1 = pos - i0
    cols = np.broadcast_to(np.arange(r.shape[1]), r.shape)
    np.add.at(spikes, (i0, cols), r * (1 - w1))
    np.add.at(spikes, (np.minimum(i0 + 1, nf - 1), cols), r * w1)
    w = ricker(f0, fine)
    out = np.empty_like(spikes)
    half = len(w) // 2
    n2 = 1 << int(math.ceil(math.log2(nf + len(w))))
    wf = np.fft.rfft(w, n2)
    for j in range(spikes.shape[1]):
        c = np.fft.irfft(np.fft.rfft(spikes[:, j], n2) * wf, n2)
        out[:, j] = c[half:half + nf]
    step = int(round(dt / fine))
    data = out[::step]
    return np.arange(data.shape[0]) * dt, data


def psf_filter(nz, nx, dz, dx, vref, f0, max_dip):
    kz = np.fft.fftfreq(nz, dz)[:, None]
    kx = np.fft.fftfreq(nx, dx)[None, :]
    band = ricker_band(0.5 * np.hypot(kx, kz) * vref, f0)
    dip = np.degrees(np.arctan2(np.abs(kx), np.abs(kz)))
    h = band * np.clip((max_dip + 5.0 - dip) / 10.0, 0.0, 1.0)
    return h / (h[:, 0].sum() / nz)


def level2_depth(em, f0, max_dip, window):
    """Point-spread image in depth (cells, traces)"""
    r = reflectivity(em.impedance)
    nz, nx = r.shape
    n = max(2, int(round(window / em.dz)))
    hop = max(1, n // 2)
    taper = np.sin(np.pi * (np.arange(n) + 0.5) / n) ** 2
    pz = 1 << int(math.ceil(math.log2(2 * n)))
    px = 1 << int(math.ceil(math.log2(2 * nx)))
    dx = em.x[1] - em.x[0] if nx > 1 else 1.0
    img = np.zeros_like(r)
    wsum = np.zeros(nz)
    for start in range(-hop, nz, hop):
        lo, hi = max(start, 0), min(start + n, nz)
        if hi <= lo:
            continue
        tw = taper[lo - start:hi - start]
        seg = np.zeros((pz, px))
        seg[:hi - lo, :nx] = r[lo:hi] * tw[:, None]
        h = psf_filter(pz, px, em.dz, dx, float(np.median(em.vp[lo:hi])),
                       f0, max_dip)
        out = np.real(np.fft.ifft2(np.fft.fft2(seg) * h))
        img[lo:hi] += out[:hi - lo, :nx]
        wsum[lo:hi] += tw
    return img / np.maximum(wsum, 1e-9)[:, None]


def to_time(em, field, dt):
    """A depth section in two-way time (times, section)"""
    tc = em.twt() + em.dz / em.vp
    nt = int(math.ceil(em.twt()[-1].max() / dt)) + 1
    t = np.arange(nt) * dt
    out = np.zeros((nt, field.shape[1]))
    for j in range(field.shape[1]):
        out[:, j] = np.interp(t, tc[:, j], field[:, j], left=0.0, right=0.0)
    return t, out


# The chain

def run_chain(rec, cellside, tables, q, f0=None):
    """The whole chain on a section record; returns a dict of results.

    rec: dict of arrays of the section, steps along axis 0: 'laid' (steps,
    factories, nodes) m laid by each factory, 'net' (steps, nodes) m net,
    'top' (steps, nodes) surface at the end of the step, 'sea' (steps,)
    sea level at the end, 'dt' (steps,) ka, 'time' (steps,) ka at the end.
    tables: (factories, 3, 6) texture shares of the factories."""
    f0 = q.frequency if f0 is None else f0
    laid = np.maximum(np.asarray(rec['laid'], float), 0.0)
    h = preserved(np.asarray(rec['net'], float))
    tot = laid.sum(axis=1)
    shares = np.where(tot[:, None, :] > 0,
                      laid / np.where(tot > 0, tot, 1.0)[:, None, :], 0.0)
    top = np.asarray(rec['top'], float)
    sea = np.asarray(rec['sea'], float)
    depth = sea[:, None] - top                       # water at deposition
    exposed = (depth < 0) * np.asarray(rec['dt'], float)[:, None]
    tex = textures(shares, depth, tables, q.fair_weather_wave_base,
                   q.storm_wave_base, q.class_width)
    nl, n = h.shape
    x = (np.arange(n) + 0.5) * cellside
    base_elev = top[-1] - h.sum(axis=0)
    top_unc = base_elev + h.sum(axis=0)
    burial = q.overburden + (top_unc.max() - top_unc)
    hc, phi_c, mid, solid = compact(h, tex, q.surface_porosity,
                                    np.asarray(q.porosity_decay) * 1e-3,
                                    burial)
    exposure = exposure_time(h, exposed, q.meteoric_zone)
    elev_base = base_elev[None, :] + np.cumsum(hc, axis=0) - hc
    plat = float((elev_base + hc)[-1].max())
    datum = q.water_depth + q.overburden
    d_top = datum + plat - (elev_base + hc)
    d_bot = datum + plat - elev_base
    dia = diagenesis(phi_c, tex, exposure, mid, d_top - datum, q)
    gas = None
    if q.gas_column > 0:
        gas = np.where(0.5 * (d_top + d_bot) < datum + q.gas_column,
                       q.gas_saturation, 0.0)
    vp, vs, rho = elastic(dia, q, gas)
    xt = np.arange(x[0], x[-1] + 1e-6, q.trace_spacing)

    def along(a):
        return np.array([np.interp(xt, x, row) for row in a])
    em = EarthModel(xt, along(d_top), along(d_bot), along(vp), along(vs),
                    along(rho), q)
    out = dict(h=h, hc=hc, phi_compacted=phi_c, depth=depth, tex=tex,
               shares=shares, exposure=exposure, mid=mid, vp=vp, vs=vs,
               rho=rho, d_top=d_top, d_bot=d_bot, x=x, xt=xt, em=em,
               platform=datum, **{'dia_' + k: v for k, v in dia.items()})
    dt = q.sample_interval * 1e-3
    out['t1'], out['l1'] = level1(em, f0, dt, q.fine_interval * 1e-3)
    out['l2_depth'] = level2_depth(em, f0, q.max_dip, q.psf_window)
    out['t2'], out['l2'] = to_time(em, out['l2_depth'], dt)
    return out


# Zones and measures (the base case of Li and AlKawai 2026, Table 8)

def zones(top, base, platform, x, interior_within=15.0, margin_width=300.0,
          least=10.0, basin_within=50.0):
    """0 none, 1 interior, 2 margin, 3 slope, 4 basin floor of each column:
    interior where the carbonate top lies within interior_within m of the
    platform top; margin within margin_width m of the interior; basin
    floor where the top lies within basin_within m of the deepest top;
    columns thinner than least m are none"""
    thick = base - top
    cls = np.zeros(len(x), int)
    inner = (top - platform) < interior_within
    cls[inner] = 1
    if inner.any():
        xi = x[inner]
        dist = np.minimum(np.abs(x - xi.min()), np.abs(x - xi.max()))
        marg = ~inner & (dist <= margin_width) & (thick > least)
        cls[marg] = 2
        rest = ~inner & ~marg & (thick > least)
        cls[rest] = 3
        deep = float(np.max(top[thick > least])) if (thick > least).any() \
            else float(np.max(top))
        cls[rest & (top > deep - basin_within)] = 4
    return cls


def _largest_near(t, data, at, half=0.004):
    dt = t[1] - t[0]
    k = int(round(half / dt))
    out = np.full(len(at), np.nan)
    for j, a in enumerate(at):
        i = int(round(a / dt))
        seg = data[max(i - k, 0):i + k + 1, j]
        if seg.size:
            out[j] = abs(seg[np.argmax(np.abs(seg))])
    return out


def measures(res, names, fair=10.0, meteoric_time=20.0):
    """Measures by zone (dict name -> list of 4 values: interior, margin,
    slope, basin floor) and the zone of every column and trace"""
    em = res['em']
    ctop = res['d_top'].min(axis=0)
    cbase = res['d_bot'][0]
    czone = zones(ctop, cbase, res['platform'], res['x'])
    ttop = em.top.min(axis=0)
    tzone = zones(ttop, em.base[0], res['platform'], em.x)
    h, hc = res['h'], res['hc']
    ttime = em.time_of(ttop[None, :])[0]
    # reflection coefficient at the carbonate top: between the last cell
    # wholly above it and the first wholly below (the cell it cuts mixes
    # the two)
    nzc = len(em.z)
    below = np.clip(np.searchsorted(em.z, ttop + 0.5 * em.dz - 1e-9), 1,
                    nzc - 1)
    above = np.clip(np.searchsorted(em.z, ttop - 0.5 * em.dz + 1e-9,
                                    side='right') - 1, 0, below - 1)
    imp = em.impedance
    j = np.arange(len(em.x))
    rc = ((imp[below, j] - imp[above, j]) /
          (imp[below, j] + imp[above, j]))
    a1 = _largest_near(res['t1'], res['l1'], ttime)
    a2 = _largest_near(res['t2'], res['l2'], ttime)
    dip = np.degrees(np.arctan(np.abs(np.gradient(ttop, em.x))))
    out = {}

    def col(name, f):
        out[name] = [f(czone == z) for z in (1, 2, 3, 4)]

    def trc(name, f):
        out[name] = [f(tzone == z) for z in (1, 2, 3, 4)]

    def wmean(v, m, w):
        s = w[:, m].sum()
        return float((v[:, m] * w[:, m]).sum() / s) if s > 0 else math.nan

    def wmedian(v, m, w):
        a, b = v[:, m].ravel(), w[:, m].ravel()
        keep = b > 0
        if not keep.any():
            return math.nan
        a, b = a[keep], b[keep]
        o = np.argsort(a)
        c = np.cumsum(b[o])
        return float(a[o][np.searchsorted(c, 0.5 * c[-1])])

    med = lambda v, m: float(np.median(v[m])) if m.any() else math.nan
    col('columns', lambda m: int(m.sum()))
    col('laid thickness, median (m)', lambda m: med(h.sum(axis=0), m))
    col('compacted thickness, median (m)', lambda m: med(hc.sum(axis=0), m))
    col('water depth of deposition, median (m)',
        lambda m: wmedian(res['depth'], m, h))
    col('share laid above the fair-weather wave base',
        lambda m: wmean((res['depth'] < fair).astype(float), m, h))
    col(f'share exposed over {meteoric_time:g} ka',
        lambda m: wmean((res['exposure'] > meteoric_time).astype(float),
                        m, h))
    col('porosity after diagenesis, mean',
        lambda m: wmean(res['dia_phi'], m, hc))
    col('porosity before diagenesis, mean',
        lambda m: wmean(res['phi_compacted'], m, hc))
    col('Vp, mean (m/s)', lambda m: wmean(res['vp'], m, hc))
    col('density, mean (g/cm3)', lambda m: wmean(res['rho'], m, hc))
    col('impedance, mean (m/s g/cm3)',
        lambda m: wmean(res['vp'] * res['rho'], m, hc))
    trc('top reflection coefficient, median', lambda m: med(rc, m))
    trc('top reflection positive, share of traces',
        lambda m: float((rc[m] > 0).mean()) if m.any() else math.nan)
    trc('top amplitude level 1, median', lambda m: med(a1, m))
    trc('top amplitude level 2 / level 1, median',
        lambda m: med(a2 / np.where(a1 > 0, a1, np.nan), m))
    trc('dip of the carbonate top, 90th percentile (deg)',
        lambda m: float(np.percentile(dip[m], 90)) if m.any() else math.nan)
    for i, t in enumerate(TEXTURES):
        col(f'texture: {t}', lambda m, i=i: wmean(
            _normalised(res['tex'])[:, i], m, h))
    for i, f in enumerate(names):
        col(f'factory: {f}', lambda m, i=i: wmean(res['shares'][:, i], m, h))
    return out, czone, tzone
