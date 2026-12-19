"""Stratigraphic analysis of a result: Wheeler diagram, systems tracts and
fault growth.

Needs only NumPy (and Matplotlib for the figures). A result is given as a
Model: arrays per time step k = 0 (initial state) .. n-1, nodes (ix, iy)
with x = ix * cellside, y = iy * cellside (model coordinates, as the fault
traces and channel sources):

    top      (n, nx, ny)  surfaces as written (without the tectonics)
    tect     (n, nx, ny)  TECTONICS: uplift summed since the start
    throw    (n, nx, ny)  FAULT_THROW: fault displacement in each step, or None
    frac     (n, nsed, nx, ny)  sediment fractions of the deposit of each step
                          (with lateral motion of faults: of the deposit now
                          at the node, as HORIZON_DX and HORIZON_DY give)
    shift    (n, nx, ny)  HORIZON_SHIFT (compaction; with lateral motion of
                          faults, the surface written less the horizon now
                          at the node), or None

A surface of step k lay at top[k] + tect[k] when it formed; at the end of
the run it lies at top[k] + tect[-1] - shift[k], cut by the later surfaces.

Wheeler diagram (time against distance along a section): for each step and
section point, preserved deposit, deposit removed by later erosion, erosion
in the step, or hiatus (no deposition).

Systems tracts, from the shoreline trajectory along the section and the
relative sea-level change at the shoreline (sea level less the tectonic
uplift) in each step:
    FSST  relative sea level falling (forced regression)
    TST   relative sea level rising, shoreline moving landward
    LST   rising, shoreline moving basinward, after a forced regression
    HST   rising, shoreline moving basinward, after a transgression
A step with a still shoreline keeps the tract of the step before. Key
surfaces at the base of a step where the tract changes: BSFR (basal surface
of forced regression), SB (sequence boundary: the end of a forced
regression), MRS (maximum regressive surface), MFS (maximum flooding
surface).

Fault growth, along each fault trace: the throw (displacement of the up
side less that of the down side, measured at a distance on each side), its
rate in each step, and the thickness of each layer on both sides with the
expansion index (down-side / up-side thickness: above 1 for growth strata).
"""
from __future__ import annotations

import math
import os

import numpy as np

TRACTS = ('FSST', 'LST', 'TST', 'HST')
TRACT_COLOURS = {'FSST': (0.85, 0.35, 0.25), 'LST': (0.95, 0.75, 0.25),
                 'TST': (0.35, 0.65, 0.35), 'HST': (0.30, 0.50, 0.85),
                 '-': (0.85, 0.85, 0.85)}
# Wheeler classes
HIATUS, PRESERVED, REMOVED, EROSION = 0, 1, 2, 3
CLASS_NAMES = ('hiatus', 'preserved', 'removed later', 'erosion')
SED_COLOURS = {2.0: (0.80, 0.45, 0.20), 0.25: (0.98, 0.85, 0.35),
               0.02: (0.45, 0.50, 0.40), 1.0: (0.40, 0.75, 0.85)}
SED_NAMES = {2.0: 'gravel', 0.25: 'sand', 0.02: 'mud', 1.0: 'carbonate'}


def num(v, dec=3):
    """Number as text for the tables (nan for missing values)"""
    if v is None or not np.isfinite(v):
        return 'nan'
    s = f'{v:.{dec}f}'
    return '0.' + '0' * dec if s == '-0.' + '0' * dec else s


# ------------------------------------------------------------------ model

class Model:
    def __init__(self, cellside, time, sea, top, tect=None, throw=None,
                 frac=None, shift=None, diameters=()):
        self.cellside = float(cellside)
        self.time = np.asarray(time, dtype=np.float64)
        self.sea = np.asarray(sea, dtype=np.float64)
        self.top = np.asarray(top, dtype=np.float64)
        n, nx, ny = self.top.shape
        self.n, self.nx, self.ny = n, nx, ny
        zero = np.zeros_like(self.top)
        self.tect = zero if tect is None else np.asarray(tect, np.float64)
        self.throw = None if throw is None else np.asarray(throw, np.float64)
        self.shift = zero if shift is None else np.asarray(shift, np.float64)
        self.frac = None if frac is None else np.asarray(frac, np.float64)
        self.diameters = [float(d) for d in diameters]
        self.names = [SED_NAMES.get(round(d, 3), f'{d:g} mm')
                      for d in self.diameters]
        # Surfaces when they formed and at the end of the run
        self.abs_top = self.top + self.tect
        surf = self.top + self.tect[-1] - self.shift
        for k in range(n - 2, -1, -1):
            surf[k] = np.minimum(surf[k], surf[k + 1])
        self.surf = surf
        self.thick = np.diff(surf, axis=0)                 # (n-1, nx, ny)

    def layer_colours(self):
        """RGB of each deposit layer (n-1, nx, ny, 3) from its composition"""
        if self.frac is None or not self.diameters:
            return np.full(self.thick.shape + (3,), 0.7)
        cols = np.array([SED_COLOURS.get(round(d, 3), (0.6, 0.6, 0.6))
                         for d in self.diameters])
        f = self.frac[1:]
        s = f.sum(axis=1, keepdims=True)
        f = np.where(s > 0, f / np.where(s > 0, s, 1), 0)
        return np.einsum('kixy,ic->kxyc', f, cols)


# ---------------------------------------------------------------- section

class Section:
    """Points along a straight line, every cellside, at the nearest nodes"""

    def __init__(self, m: Model, x0=None, y0=None, x1=None, y1=None):
        cs = m.cellside
        if x0 is None:        # Default: west to east through the middle
            x0, x1 = 0.0, (m.nx - 1) * cs
            y0 = y1 = (m.ny // 2) * cs
        self.ends = (float(x0), float(y0), float(x1), float(y1))
        length = math.hypot(x1 - x0, y1 - y0)
        npts = max(2, int(round(length / cs)) + 1)
        t = np.linspace(0.0, 1.0, npts)
        self.x = x0 + t * (x1 - x0)
        self.y = y0 + t * (y1 - y0)
        self.dist = t * length                               # m
        self.ix = np.clip(np.rint(self.x / cs).astype(int), 0, m.nx - 1)
        self.iy = np.clip(np.rint(self.y / cs).astype(int), 0, m.ny - 1)
        # Landward end: the higher end of the initial surface
        z0 = m.abs_top[0][self.ix, self.iy]
        q = max(1, npts // 10)
        self.reversed = z0[-q:].mean() > z0[:q].mean()

    def values(self, grid):
        return grid[..., self.ix, self.iy]

    def from_land(self):
        """Distances from the landward end (m)"""
        return self.dist[-1] - self.dist if self.reversed else self.dist


# ---------------------------------------------------------------- wheeler

def wheeler(m: Model, sec: Section, min_thick=0.01):
    """Wheeler classes (n-1, npts), net change and preserved thickness"""
    net = sec.values(np.diff(m.top, axis=0))        # change in each step
    kept = sec.values(m.thick)                      # left at the end
    cls = np.full(net.shape, HIATUS, dtype=int)
    cls[net > min_thick] = REMOVED
    cls[kept > min_thick] = PRESERVED
    cls[net < -min_thick] = EROSION
    dominant = np.full(net.shape, -1, dtype=int)
    if m.frac is not None and m.frac.shape[1] > 0:
        f = sec.values(m.frac[1:])                   # (n-1, nsed, npts)
        dominant = np.where(f.sum(axis=1) > 0, f.argmax(axis=1), -1)
    return cls, net, kept, dominant


def shoreline(m: Model, sec: Section):
    """Shoreline of each step: distance from the landward end (m) of the
    first section point below sea level, and its index (nan / -1: none)"""
    zs = sec.values(m.abs_top)                      # (n, npts)
    order = np.arange(len(sec.dist))
    if sec.reversed:
        order = order[::-1]
    pos = np.full(m.n, np.nan)
    idx = np.full(m.n, -1, dtype=int)
    land = sec.from_land()
    for k in range(m.n):
        wet = np.nonzero(zs[k][order] < m.sea[k])[0]
        if wet.size and wet[0] > 0:
            idx[k] = order[wet[0]]
            pos[k] = land[idx[k]]
    return pos, idx


def systems_tracts(m: Model, sec: Section, smooth=1):
    """Systems tract of each step 1..n-1, with the shoreline position,
    its move (m, + basinward), the relative sea-level change at the
    shoreline (m) and the key surface at the base of the step"""
    pos, idx = shoreline(m, sec)
    if smooth > 1:      # Running mean of the shoreline over smooth steps
        p = pos.copy()
        h = smooth // 2
        for k in range(m.n):
            w = pos[max(0, k - h):k + h + 1]
            w = w[np.isfinite(w)]
            p[k] = w.mean() if w.size else np.nan
        pos = p
    tracts, moves, drsl, surfaces = ['-'], [np.nan], [np.nan], ['']
    prev, last = None, None          # previous tract, last FSST or TST
    for k in range(1, m.n):
        dx = pos[k] - pos[k - 1]
        i = idx[k - 1] if idx[k - 1] >= 0 else idx[k]
        if i < 0 or not np.isfinite(dx):
            tracts.append('-'); moves.append(np.nan); drsl.append(np.nan)
            surfaces.append('')
            continue
        d = (m.sea[k] - m.sea[k - 1]) - \
            (m.tect[k][sec.ix[i], sec.iy[i]] - m.tect[k - 1][sec.ix[i],
                                                             sec.iy[i]])
        if d < 0:
            t = 'FSST'
        elif dx < -0.5 * m.cellside:
            t = 'TST'
        elif dx > 0.5 * m.cellside:
            t = 'LST' if last == 'FSST' else 'HST'
        else:
            t = prev if prev in TRACTS else 'HST'
        if t in ('FSST', 'TST'):
            last = t
        s = ''
        if prev in TRACTS and t != prev:
            if t == 'FSST':
                s = 'BSFR'
            elif prev == 'FSST':
                s = 'SB, MRS' if t == 'TST' else 'SB'
            elif t == 'TST':
                s = 'MRS'
            elif prev == 'TST':
                s = 'MFS'
        prev = t
        tracts.append(t); moves.append(dx); drsl.append(d); surfaces.append(s)
    return dict(tract=tracts, shoreline=pos, move=np.array(moves),
                drsl=np.array(drsl), surface=surfaces)


def write_wheeler(m, sec, cls, net, kept, dominant, st, path_prefix):
    """<prefix>_tracts.csv (one row per step) and <prefix>_cells.csv (one
    row per step and section point)"""
    with open(path_prefix + '_tracts.csv', 'w') as f:
        f.write('step,time_ka,sea_level_m,shoreline_from_land_km,'
                'shoreline_move_km,rel_sea_level_change_m,tract,'
                'surface_at_base\n')
        for k in range(m.n):
            f.write(f'{k},{num(m.time[k], 3)},{num(m.sea[k], 3)},'
                    f'{num(st["shoreline"][k] / 1000, 3)},'
                    f'{num(st["move"][k] / 1000, 3)},'
                    f'{num(st["drsl"][k], 3)},{st["tract"][k]},'
                    f'{st["surface"][k]}\n')
    land = sec.from_land()
    names = m.names
    with open(path_prefix + '_cells.csv', 'w') as f:
        f.write('step,time_ka,x_m,y_m,distance_km,from_land_km,class,'
                'net_change_m,preserved_m,dominant_sediment\n')
        for k in range(cls.shape[0]):
            for i in range(cls.shape[1]):
                d = dominant[k, i]
                dn = names[d] if 0 <= d < len(names) and \
                    cls[k, i] == PRESERVED else ''
                f.write(f'{k + 1},{num(m.time[k + 1], 3)},'
                        f'{num(sec.x[i], 1)},{num(sec.y[i], 1)},'
                        f'{num(sec.dist[i] / 1000, 3)},'
                        f'{num(land[i] / 1000, 3)},{CLASS_NAMES[cls[k, i]]},'
                        f'{num(net[k, i], 4)},{num(kept[k, i], 4)},{dn}\n')


def plot_wheeler(m, sec, cls, st, title, path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    dist = sec.dist / 1000
    rgb = sec.values(np.moveaxis(m.layer_colours(), -1, 0))  # (3, n-1, np)
    rgb = np.moveaxis(rgb, 0, -1)
    img = np.ones(cls.shape + (3,))
    img[cls == PRESERVED] = rgb[cls == PRESERVED]
    img[cls == REMOVED] = (0.80, 0.80, 0.80)
    img[cls == EROSION] = (0.90, 0.30, 0.30)
    t = m.time
    fig = plt.figure(figsize=(13, 9))
    gs = fig.add_gridspec(2, 3, width_ratios=[1, 0.06, 0.18],
                          height_ratios=[1, 1.25], hspace=0.3, wspace=0.05)
    # Section coloured by systems tract
    ax = fig.add_subplot(gs[0, 0])
    surf = sec.values(m.surf)                      # (n, npts)
    for k in range(1, m.n):
        c = TRACT_COLOURS.get(st['tract'][k], (0.8, 0.8, 0.8))
        ax.fill_between(dist, surf[k - 1], surf[k], color=c, lw=0)
        if st['surface'][k]:
            ax.plot(dist, surf[k - 1], 'k-', lw=0.9)
    ax.fill_between(dist, surf[0].min() - 10, surf[0], color='0.85', lw=0)
    ax.plot(dist, surf[-1], 'k-', lw=0.8)
    ax.axhline(m.sea[-1], color='b', ls='--', lw=0.8)
    ax.set_xlim(dist[0], dist[-1])
    ax.set_ylabel('m')
    ax.set_title('Section coloured by systems tract (black: key surfaces; '
                 'blue: final sea level)')
    ax.legend(handles=[Patch(color=TRACT_COLOURS[n], label=n)
                       for n in TRACTS], loc='lower left', fontsize=8,
              ncol=4)
    # Wheeler diagram
    ax = fig.add_subplot(gs[1, 0])
    ax.imshow(img, origin='lower', aspect='auto', interpolation='nearest',
              extent=(dist[0], dist[-1], t[0], t[-1]))
    land = sec.from_land()
    shore = st['shoreline']
    sx = np.where(np.isfinite(shore),
                  (sec.dist[-1] - shore if sec.reversed else shore) / 1000,
                  np.nan)
    ax.plot(sx, t, 'k-', lw=1.2, label='shoreline')
    for k in range(1, m.n):
        if st['surface'][k]:
            ax.axhline(t[k - 1], color='k', ls=':', lw=0.8)
            ax.text(dist[-1], t[k - 1], ' ' + st['surface'][k], fontsize=7,
                    va='center', ha='left', clip_on=False)
    ax.set_xlabel('distance along the section (km)')
    ax.set_ylabel('time (ka)')
    ax.set_title('Wheeler diagram\ncolour: composition of the preserved '
                 'deposit; grey: removed later; red: erosion; white: hiatus',
                 fontsize=10)
    ax.legend(loc='upper right', fontsize=8)
    # Tract band
    axb = fig.add_subplot(gs[1, 1], sharey=ax)
    for k in range(1, m.n):
        axb.axhspan(t[k - 1], t[k], color=TRACT_COLOURS.get(st['tract'][k]))
    axb.set_xticks([])
    axb.tick_params(labelleft=False)
    axb.set_title('tract', fontsize=9)
    # Sea level and relative sea level at the shoreline
    axs = fig.add_subplot(gs[1, 2], sharey=ax)
    axs.plot(m.sea, t, 'b-', lw=1.2, label='sea level')
    rsl = np.concatenate([[0.0], np.nancumsum(np.nan_to_num(st['drsl'][1:]))])
    axs.plot(rsl + m.sea[0], t, 'k--', lw=1, label='relative')
    axs.tick_params(labelleft=False)
    axs.set_xlabel('m')
    axs.legend(fontsize=7, loc='lower right')
    axs.set_title('sea level', fontsize=9)
    fig.suptitle(title)
    fig.savefig(path, dpi=110, bbox_inches='tight')
    plt.close(fig)


# ----------------------------------------------------------------- faults

def read_traces(path):
    """Fault traces from a run file ([[fault]] trace) or from a text file
    of x y rows, one fault per block (blank lines between faults)"""
    if path.lower().endswith('.toml'):
        try:
            import tomllib
        except ImportError:                          # Python < 3.11
            import tomli as tomllib
        with open(path, 'rb') as f:
            run = tomllib.load(f)
        faults = run.get('fault', [])
        if isinstance(faults, dict):
            faults = [faults]
        traces = []
        for flt in faults:
            tr = flt.get('trace')
            if isinstance(tr, dict) and 'include' in tr:
                inc = tr['include']
                if not os.path.exists(inc):
                    inc = os.path.join(os.path.dirname(path), inc)
                with open(inc, 'rb') as f:
                    tr = next(iter(tomllib.load(f).values()))
            if tr:
                traces.append([(float(p[0]), float(p[1])) for p in tr])
        return traces
    traces, cur = [], []
    with open(path) as f:
        for line in f:
            s = line.split('#')[0].split()
            if not s:
                if cur:
                    traces.append(cur)
                cur = []
                continue
            cur.append((float(s[0]), float(s[1])))
    if cur:
        traces.append(cur)
    return traces


def fault_profiles(m: Model, trace, offset=None, use_tectonics=False):
    """Throw, throw rate and layer thickness on both sides of one fault,
    at points every cellside along its trace"""
    cs = m.cellside
    offset = 2 * cs if offset is None else offset
    pts = np.array(trace, dtype=np.float64)
    seglen = np.hypot(*np.diff(pts, axis=0).T)
    total = seglen.sum()
    npts = max(2, int(round(total / cs)) + 1)
    s = np.linspace(0.0, total, npts)
    cum = np.concatenate([[0.0], np.cumsum(seglen)])
    x = np.interp(s, cum, pts[:, 0])
    y = np.interp(s, cum, pts[:, 1])
    seg = np.clip(np.searchsorted(cum, s, side='right') - 1, 0,
                  len(seglen) - 1)
    d = np.diff(pts, axis=0) / np.maximum(seglen, 1e-9)[:, None]
    nxv, nyv = -d[seg, 1], d[seg, 0]                # left normal

    def node(xx, yy):
        ix = np.rint(xx / cs).astype(int)
        iy = np.rint(yy / cs).astype(int)
        ok = (ix >= 0) & (ix < m.nx) & (iy >= 0) & (iy < m.ny)
        return np.clip(ix, 0, m.nx - 1), np.clip(iy, 0, m.ny - 1), ok

    lx, ly, lok = node(x + offset * nxv, y + offset * nyv)
    rx, ry, rok = node(x - offset * nxv, y - offset * nyv)
    ok = lok & rok
    if m.throw is not None and not use_tectonics:
        disp = np.cumsum(m.throw, axis=0)
    else:
        disp = m.tect - m.tect[0]
    left = disp[:, lx, ly]
    right = disp[:, rx, ry]
    # Down side: the side that moved down more over the run
    down_left = np.nansum(np.where(ok, left[-1] - right[-1], 0)) < 0
    up, down = (right, left) if down_left else (left, right)
    (ux, uy), (dx_, dy_) = ((rx, ry), (lx, ly)) if down_left else \
        ((lx, ly), (rx, ry))
    throw = np.where(ok, up - down, np.nan)          # (n, npts)
    dt = np.diff(m.time)
    rate = np.full_like(throw, np.nan)
    rate[1:] = np.diff(throw, axis=0) / np.where(dt != 0, dt, np.nan)[:, None]
    th_up = np.where(ok, m.thick[:, ux, uy], np.nan)  # (n-1, npts)
    th_down = np.where(ok, m.thick[:, dx_, dy_], np.nan)
    return dict(s=s, x=x, y=y, throw=throw, rate=rate, th_up=th_up,
                th_down=th_down, down_left=down_left)


def expansion(th_down, th_up, min_thick=0.01):
    with np.errstate(divide='ignore', invalid='ignore'):
        return np.where(th_up > min_thick, th_down / th_up, np.nan)


def write_faults(m, profiles, path_prefix, min_thick=0.01):
    """<prefix>_profiles.csv (each step and trace point) and
    <prefix>_summary.csv (each fault and step)"""
    with open(path_prefix + '_profiles.csv', 'w') as f:
        f.write('fault,step,time_ka,distance_km,x_m,y_m,throw_m,'
                'throw_rate_m_per_ka,thick_down_m,thick_up_m,'
                'expansion_index\n')
        for j, p in enumerate(profiles):
            ei = expansion(p['th_down'], p['th_up'], min_thick)
            for k in range(1, m.n):
                for i in range(len(p['s'])):
                    f.write(f'{j + 1},{k},{num(m.time[k], 3)},'
                            f'{num(p["s"][i] / 1000, 3)},{num(p["x"][i], 1)},'
                            f'{num(p["y"][i], 1)},{num(p["throw"][k, i], 3)},'
                            f'{num(p["rate"][k, i], 4)},'
                            f'{num(p["th_down"][k - 1, i], 3)},'
                            f'{num(p["th_up"][k - 1, i], 3)},'
                            f'{num(ei[k - 1, i], 3)}\n')
    with open(path_prefix + '_summary.csv', 'w') as f:
        f.write('fault,step,time_ka,length_km,max_throw_m,mean_throw_m,'
                'max_rate_m_per_ka,mean_rate_m_per_ka,thick_down_m,'
                'thick_up_m,expansion_index\n')
        for j, p in enumerate(profiles):
            length = p['s'][-1] / 1000
            for k in range(1, m.n):
                th, rt = p['throw'][k], p['rate'][k]
                down = np.nanmean(p['th_down'][k - 1])
                upt = np.nanmean(p['th_up'][k - 1])
                ei = down / upt if np.isfinite(upt) and upt > min_thick \
                    else np.nan
                f.write(f'{j + 1},{k},{num(m.time[k], 3)},{num(length, 3)},'
                        f'{num(np.nanmax(th), 3)},{num(np.nanmean(th), 3)},'
                        f'{num(np.nanmax(rt), 4)},{num(np.nanmean(rt), 4)},'
                        f'{num(down, 3)},{num(upt, 3)},{num(ei, 3)}\n')


def plot_faults(m, profiles, title, path, nprofiles=6):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    nf = len(profiles)
    fig, axes = plt.subplots(nf, 3, figsize=(14, 3.6 * nf), squeeze=False,
                             gridspec_kw=dict(width_ratios=[1.6, 1, 1]))
    t = m.time
    ks = np.unique(np.linspace(1, m.n - 1, nprofiles).round().astype(int))
    cmap = plt.get_cmap('viridis')
    for j, p in enumerate(profiles):
        ax = axes[j, 0]
        for k in ks:
            ax.plot(p['s'] / 1000, p['throw'][k],
                    color=cmap((k - 1) / max(m.n - 2, 1)),
                    label=f'{t[k]:g} ka')
        ax.set_xlabel('distance along the trace (km)')
        ax.set_ylabel('throw (m)')
        ax.set_title(f'Fault {j + 1}: throw along strike')
        ax.legend(fontsize=7, ncol=2)
        ax = axes[j, 1]
        rate = p['rate'][1:]
        ax.plot(t[1:], np.nanmax(rate, axis=1), 'k-', label='max')
        ax.plot(t[1:], np.nanmean(rate, axis=1), 'k--', label='mean')
        ax.set_xlabel('time (ka)')
        ax.set_ylabel('throw rate (m/ka)')
        ax.set_title('throw rate')
        ax.legend(fontsize=7)
        ax = axes[j, 2]
        ax.plot(t[1:], np.nanmean(p['th_down'], axis=1), 'k-',
                label='down side')
        ax.plot(t[1:], np.nanmean(p['th_up'], axis=1), 'k--',
                label='up side')
        ax.set_xlabel('time of deposition (ka)')
        ax.set_ylabel('mean layer thickness (m)')
        ax.set_title('growth strata')
        ax.legend(fontsize=7)
    fig.suptitle(title)
    fig.tight_layout()
    fig.savefig(path, dpi=110, bbox_inches='tight')
    plt.close(fig)
