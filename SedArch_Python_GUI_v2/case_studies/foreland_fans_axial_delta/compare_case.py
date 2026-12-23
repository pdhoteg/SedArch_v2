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
"""Compare the foreland runs with Clevis (2003, chapter 3; Clevis et al.
2004, Sedimentology 51).

    python case_studies/foreland_fans_axial_delta/compare_case.py [RUN ...]

For each run, at the end of each thrust pulse (active or quiet):
  * the axial shoreline: the westernmost land node along the river axis
    (y = 25 km). The thesis: basin-wide retreat while the thrust moves
    (flexural subsidence), forced progradation while it is quiet;
  * the alluvial fans: how far south of the thrust front the deposit of
    the pulse is fan gravel (gravel share above FAN_GRAVEL). The thesis:
    the fans retreat while the thrust moves and prograde in quiescence;
  * the delta-plain slope along the axis (the thesis: about 0.0025 in
    forced progradation);
then over the run:
  * the alluvial and the marine sedimentation (km3/kyr; land or sea at
    the end of each step) and how much of their variance follows the
    thrust pulses and the eustasy (the thesis, Fig. 6c-d: the alluvial
    rate follows the tectonics, the marine rate the sea level), up to
    RATE_KA while the embayment still holds sea, less the trend of the
    filling basin;
  * the share of the embayment (south of the front) still under the sea
    at 1.9 Myr (the thesis: almost entirely filled).
Writes comparison.png per run and comparison_all.png.
"""

from __future__ import annotations

import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

import make_case as mc                      # noqa: E402
import sedarch_check as sc                  # noqa: E402

GRAVEL = 0
FAN_GRAVEL = 0.3                            # gravel share: fan deposit
DELTA_SLOPE = 0.0025                        # the thesis's delta plain
FILLED_KA = 1900.0
RATE_KA = 1000.0                            # ka: rates compared up to here
INLET_SKIP = 3.0                            # km left out next to the inlet


class Run:
    def __init__(self, name, path=None):
        self.name = name
        self.s = mc.SCENARIOS[name]
        self.r = sc.Result(path or os.path.join(HERE, name, 'output',
                                                'result.gridb'))
        r = self.r
        self.cs = r.cellside / 1000.0
        self.xk = np.arange(r.nx) * self.cs
        self.yk = np.arange(r.ny) * self.cs
        self.time = np.asarray(r.time, float)
        self.jaxis = int(round(mc.INLET[1] / self.cs))
        self.jfront = int(round(mc.FRONT_Y / self.cs))
        self.lay = r.thickness()                    # (n-1, nx, ny)

    def k_at(self, t):
        return int(np.argmin(abs(self.time - t)))

    def land(self, k):
        return self.r.abs_top[k] > self.r.sea[k]

    def shoreline(self, k):
        """x (km) of the westernmost land node connected to the inlet
        along the axis"""
        land = self.land(k)[:, self.jaxis]
        i = len(land) - 1
        while i > 0 and land[i - 1]:
            i -= 1
        return self.xk[i] if land[-1] else self.xk[-1]

    def delta_slope(self, k):
        """slope of the land along the axis (m/m): a linear fit from the
        shoreline to INLET_SKIP km short of the inlet (the source node
        holds what the river has not yet carried off, a spike of up to a
        few km in some steps)"""
        z = self.r.abs_top[k][:, self.jaxis]
        x0 = self.shoreline(k)
        m = (self.xk >= x0) & (self.xk <= mc.INLET[0] - INLET_SKIP)
        if m.sum() < 3:
            return float('nan')
        return float(np.polyfit(self.xk[m] * 1000.0, z[m], 1)[0])

    def fan_reach(self, k0, k1):
        """km south of the front over which the deposit of steps k0..k1
        is fan gravel (median over x)"""
        th = self.lay[k0:k1].sum(axis=0)
        gr = (self.lay[k0:k1] * self.r.frac[k0 + 1:k1 + 1, GRAVEL]
              ).sum(axis=0)
        share = np.where(th > 0.1, gr / np.maximum(th, 1e-9), 0.0)
        reach = []
        for i in range(self.r.nx):
            j = self.jfront
            while j > 0 and share[i, j - 1] >= FAN_GRAVEL:
                j -= 1
            reach.append((self.jfront - j) * self.cs)
        return float(np.median(reach))

    def rates(self):
        """alluvial and marine sedimentation (km3/kyr) per step"""
        area = self.r.cellside ** 2 / 1e9
        al, ma = [], []
        for k in range(1, len(self.time)):
            th = np.maximum(self.lay[k - 1], 0.0)
            th[:, self.jfront:] = 0.0              # the basin only
            land = self.land(k)
            dt = self.time[k] - self.time[k - 1]
            al.append(th[land].sum() * area / dt)
            ma.append(th[~land].sum() * area / dt)
        return np.array(al), np.array(ma)

    def pulses(self):
        """(t0, t1, active) for each pulse"""
        p, d = self.s['pulse'], self.s['duration']
        if not p:
            return [(t, min(t + 250, d), None) for t in range(0, d, 250)]
        out, t, on = [], 0, True
        while t < d:
            out.append((t, min(t + p, d), on))
            t += p
            on = not on
        return out

    def forcing(self):
        """thrust activity and sea level at the step ends"""
        t = self.time[1:]
        if self.s['pulse']:
            act = ((t - 1e-6) // self.s['pulse'] % 2 == 0).astype(float)
        else:
            act = np.full(t.shape, 0.5)
        sl = np.asarray(self.r.sea[1:], float)
        return act, sl

    def embayment_sea(self, t=FILLED_KA):
        k = self.k_at(t)
        sea = ~self.land(k)[:, :self.jfront]
        return float(sea.mean())


def explained(y, x):
    """share of the variance of y explained by a linear fit on x"""
    if np.std(x) == 0 or np.std(y) == 0:
        return 0.0
    c = np.corrcoef(y, x)[0, 1]
    return float(c * c)


def measures(run):
    out = dict(phases=[])
    for t0, t1, on in run.pulses():
        k0, k1 = run.k_at(t0), run.k_at(t1)
        out['phases'].append(dict(t0=t0, t1=t1, on=on,
                                  shore=run.shoreline(k1),
                                  fan=run.fan_reach(k0, k1),
                                  slope=run.delta_slope(k1)))
    al, ma = run.rates()
    act, sl = run.forcing()
    out['al'], out['ma'] = al, ma
    # while the embayment still holds sea (to RATE_KA), less the trend of
    # the filling basin (a quadratic in time)
    t = run.time[1:]
    m = t <= RATE_KA

    def detrend(y):
        return y[m] - np.polyval(np.polyfit(t[m], y[m], 2), t[m])
    a, b = detrend(al), detrend(ma)
    out['al_tect'] = explained(a, act[m])
    out['al_sl'] = explained(a, sl[m])
    out['ma_tect'] = explained(b, act[m])
    out['ma_sl'] = explained(b, sl[m])
    out['sea'] = run.embayment_sea()
    return out


def report(run, m):
    print(f'== {run.name}: {run.s["text"]}')
    print('   pulse (ka)    thrust   shoreline x km   fan gravel reach km'
          '   delta-plain slope')
    for p in m['phases']:
        on = 'steady' if p['on'] is None else ('active' if p['on']
                                               else 'quiet')
        print(f'   {p["t0"]:5d}-{p["t1"]:5d}  {on:7s}  {p["shore"]:8.1f}'
              f'          {p["fan"]:8.1f}             {p["slope"]:.4f}')
    print(f'   alluvial sedimentation {m["al"].mean():.3f} km3/kyr: '
          f'variance from the thrust pulses {m["al_tect"]:.2f}, from the '
          f'sea level {m["al_sl"]:.2f} (0-{RATE_KA:g} ka, detrended)')
    print(f'   marine sedimentation   {m["ma"].mean():.3f} km3/kyr: '
          f'variance from the thrust pulses {m["ma_tect"]:.2f}, from the '
          f'sea level {m["ma_sl"]:.2f} (0-{RATE_KA:g} ka, detrended)')
    print(f'   embayment under the sea at {FILLED_KA:g} ka: '
          f'{100 * m["sea"]:.0f} % (thesis: almost entirely filled)')
    print(f'   thesis: shoreline retreats while active, progrades while '
          f'quiet; fans retreat while active; delta slope about '
          f'{DELTA_SLOPE}')


def draw(run, m, ax):
    t = run.time[1:]
    ax[0].plot(t, m['al'], 'C1', lw=0.8, label='alluvial')
    ax[0].plot(t, m['ma'], 'C0', lw=0.8, label='marine')
    for t0, t1, on in run.pulses():
        if on:
            ax[0].axvspan(t0, t1, color='0.9', zorder=0)
    ax[0].set_xlabel('time (ka)')
    ax[0].set_ylabel('km3/kyr')
    ax[0].legend(fontsize=7)
    ax[0].set_title(f'{run.name}: sedimentation (grey: thrust active)',
                    fontsize=8)
    th = run.r.surf[-1] - run.r.surf[0]
    im = ax[1].imshow(th.T, origin='lower', cmap='viridis',
                      extent=[0, run.xk[-1], 0, run.yk[-1]])
    ax[1].axhline(mc.FRONT_Y, color='w', lw=0.6)
    ax[1].axhline(mc.INLET[1], color='w', lw=0.4, ls=':')
    ax[1].set_title('deposit (m)', fontsize=8)
    ax[1].figure.colorbar(im, ax=ax[1], shrink=0.8)
    j = run.jaxis
    for k in range(0, len(run.time), 5):
        ax[2].plot(run.xk, run.r.surf[k][:, j], color='0.6', lw=0.3)
    ax[2].plot(run.xk, run.r.surf[-1][:, j], 'k', lw=1)
    ax[2].set_xlabel('x (km)')
    ax[2].set_ylabel('m')
    ax[2].set_title('axial section (y 25 km), horizons every 50 kyr',
                    fontsize=8)


def main(argv):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    names = argv or [n for n in mc.SCENARIOS if os.path.exists(
        os.path.join(HERE, n, 'output', 'result.gridb'))]
    runs = []
    for n in names:
        run = Run(n)
        m = measures(run)
        report(run, m)
        fig, ax = plt.subplots(1, 3, figsize=(16, 4.5))
        draw(run, m, ax)
        fig.tight_layout()
        fig.savefig(os.path.join(HERE, n, 'comparison.png'), dpi=100)
        plt.close(fig)
        runs.append((run, m))
    if len(runs) > 1:
        fig, ax = plt.subplots(len(runs), 3, figsize=(16, 4.2 * len(runs)),
                               squeeze=False)
        for (run, m), a in zip(runs, ax):
            draw(run, m, a)
        fig.tight_layout()
        fig.savefig(os.path.join(HERE, 'comparison_all.png'), dpi=90)
        plt.close(fig)


if __name__ == '__main__':
    main(sys.argv[1:])
