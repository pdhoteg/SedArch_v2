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
"""Stability of the explicit schemes ([stability]): what each scheme needed
and used, and the settings that change it.

The explicit schemes split a step into increments (sub-steps or passes).
Each call tells the monitor how many it used, the diffusion number reached
(D dt / dx^2 for the fastest sediment, where the scheme is a diffusion)
against its explicit limit, and whether its cap on increments cut the call
short. Slope dispersion is solved implicitly and stable for any number
(processes/slope_diffusion.py): its limit is set for accuracy. So is the
movement of sediment by waves (processes/wave_shoreface.py), which counts its
sub-steps; its cap is their shortest length. Recording reads the run only:
the results are those of the run without the monitor.

[stability] changes the increments:
  diffusion_number  largest diffusion number of a sub-step of slope
                    dispersion (default 1) and, up to their explicit limit
                    0.25, of an increment of hillslope diffusion; the
                    increments are those that keep it. Without it, or above
                    0.25, hillslope takes 4 x its number rounded up, at
                    least 5, which keeps 0.25
  cap_factor        factor on every cap of increments and passes
  on_limit          "warn" (default) or "stop": stop the run when a cap cut
                    a call short

The log ends with a table: per scheme the most increments of a step, the
highest number reached and its limit, the calls cut short by the cap, and
the overshoots; warnings say what to change.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

from ..config import StabilitySettings
from ..io.numbers import format_g
from ..numerics import REAL
from ..processes.slope_diffusion import DIFFUSION_NUMBER

# The explicit schemes that report to the monitor
DISPERSION, WAVES, HILLSLOPE, SALT, SHEET_FLOW, STREAM_POWER, \
    GROWTH, TIDES, SLOPE_FAILURE = range(9)
_COUNT = 9
EXPLICIT_LIMIT = 0.25  # Diffusion number of the explicit schemes
_NAMES = ('slope dispersion', 'waves', 'hillslope', 'salt',
          'sheet flow', 'stream power', 'growth', 'tides', 'slope failure')
# What each scheme counts
_UNITS = ('sub-steps', 'sub-steps', 'sub-steps', 'sub-steps', 'increments',
          'increments', 'increments', 'passes', 'passes')


@dataclass
class _Totals:
    calls: int = 0
    most: int = 0  # most increments of a call
    number: float = 0.0  # highest number reached
    limit: float = 0.0
    capped: int = 0  # calls cut short by the cap
    first_capped: int = -1  # step of the first
    most_needed: float = 0.0
    limited: int = 0  # flux-limited nodes


def _g(x, prec):
    """A number written with prec significant digits"""
    return format(float(x), f'.{prec}g')


@dataclass
class Stability:
    settings: StabilitySettings = field(default_factory=StabilitySettings)
    step: int = 0  # step under way (from 0), for the messages
    totals: list = field(default_factory=lambda: [_Totals()
                                                   for _ in range(_COUNT)])
    ties: int = 0
    reversed: int = 0
    worst: float = 0.0
    must_stop: bool = False
    stop_message: str = ''

    def diffusion_number(self) -> float:
        """Largest diffusion number of an increment of the explicit schemes
        (0: the scheme's own count)"""
        n = self.settings.diffusion_number
        return n if n <= REAL(EXPLICIT_LIMIT) else REAL(0)

    def dispersion_number(self) -> float:
        """Largest diffusion number of a sub-step of slope dispersion"""
        return float(self.settings.diffusion_number) or DIFFUSION_NUMBER

    def cap(self, cap: int) -> int:
        """Cap of increments or passes of a scheme whose own cap is cap"""
        f = self.settings.cap_factor
        if f == 1:
            return cap
        c = math.ceil(float(cap) * float(f))
        return 2000000000 if c > 2.0e9 else max(1, int(c))

    def _cap_hit(self, s, needed, used):
        t = self.totals[s]
        t.capped += 1
        if t.first_capped < 0:
            t.first_capped = self.step
        t.most_needed = max(t.most_needed, needed)
        if self.settings.stop and not self.must_stop:
            self.must_stop = True
            m = f'{_NAMES[s]} in step {self.step + 1} needed '
            if needed > used:
                m += (f'{math.ceil(needed)} {_UNITS[s]}, more than its cap '
                      f'of {used}')
            else:
                m += f'more than its cap of {used} {_UNITS[s]}'
            m += (' ([stability] on_limit = "stop"; raise cap_factor or '
                  'shorten the step)')
            self.stop_message = m

    def record(self, s, used, number, limit, needed):
        """One call of a scheme: increments used, the number reached and its
        limit (0: not a diffusion), and the increments needed (more than
        used: the cap cut the call short)"""
        t = self.totals[s]
        t.calls += 1
        t.most = max(t.most, int(used))
        t.number = max(t.number, float(number))
        if limit > 0:
            t.limit = float(limit)
        if needed > used:
            self._cap_hit(s, float(needed), int(used))

    def passes(self, s, used, capped):
        """One call that ran passes until it settled: capped when it had
        not"""
        t = self.totals[s]
        t.calls += 1
        t.most = max(t.most, int(used))
        if capped:
            self._cap_hit(s, 0.0, int(used))

    def reversals(self, ties, reversed_, worst):
        self.ties += int(ties)
        self.reversed += int(reversed_)
        self.worst = max(self.worst, float(worst))

    def limited(self, s, nodes):
        """Nodes where a flux limiter cut the flux (hillslope)"""
        self.totals[s].limited += int(nodes)

    def describe(self, say):
        """Settings, for the log (nothing when [stability] is not given)"""
        st = self.settings
        if st.diffusion_number == 0 and st.cap_factor == 1 and not st.stop:
            return
        line = 'Stability: '
        if st.diffusion_number > 0:
            line += (f'diffusion number at most '
                     f'{format_g(st.diffusion_number)} per increment (' +
                     ('dispersion, hillslope)' if self.diffusion_number() > 0
                      else 'slope dispersion only; the explicit schemes keep '
                      f'{EXPLICIT_LIMIT})'))
        else:
            line += "each scheme's own increments"
        say(line + f', caps x {format_g(st.cap_factor)}, '
            f'{"stop" if st.stop else "warn"} when a cap is reached')

    def report(self, say):
        """Table and warnings after the run"""
        if not any(t.calls > 0 for t in self.totals):
            return
        say('Stability of the explicit schemes (most increments of a call; '
            'diffusion number D dt / dx2 of the fastest sediment and its '
            'explicit limit; calls cut short by the cap):')
        say(f'  {"scheme":<18}{"calls":>8}{"most":>12}{"number":>9}'
            f'{"limit":>8}{"capped":>8}')
        for k, t in enumerate(self.totals):
            if t.calls == 0:
                continue
            line = f'  {_NAMES[k]:<18}{t.calls:>8}{t.most:>12}'
            if k == GROWTH:  # solved exactly (stage 6): pieces, no limit
                line += f'{"exact":>9}{"-":>8}'
            elif t.limit > 0:
                line += f'{t.number:9.3f}{t.limit:8.3f}'
            else:
                line += f'{"-":>9}{"-":>8}'
            say(line + f'{t.capped:>8}')
        if self.ties > 0:
            part = 100.0 * self.reversed / self.ties if self.ties > 0 else 0.0
            say(f'  slope dispersion: {self.reversed} of {self.ties} ties '
                f'between neighbours ({_g(part, 2)} %) turned the other way '
                'round by more than 1 cm in one increment, at most '
                f'{_g(self.worst, 3)} m')
        hs = self.totals[HILLSLOPE]
        if hs.limited > 0:
            say(f'  hillslope: the flux limiter cut the flux at {hs.limited} '
                'node sub-steps')
        for k, t in enumerate(self.totals):
            if k != DISPERSION and t.limit > 0 and \
                    t.number > t.limit * 1.0000001:
                say(f'WARNING: {_NAMES[k]}: the diffusion number reached '
                    f'{_g(t.number, 3)}, above the explicit limit '
                    f'{_g(t.limit, 3)}: pits and peaks can overshoot; '
                    '[stability] diffusion_number = 0.2 takes more '
                    'increments')
            if t.capped > 0 and k != WAVES:  # They have their own warning
                line = (f'WARNING: {_NAMES[k]}: {t.capped} call(s) cut short '
                        f'by the cap of {_UNITS[k]} (first in step '
                        f'{t.first_capped + 1}')
                if t.most_needed > 0:
                    line += f', up to {math.ceil(t.most_needed)} needed'
                say(line + '); [stability] cap_factor raises the cap, or '
                    'shorten the step')
