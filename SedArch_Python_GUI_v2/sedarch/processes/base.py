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
"""The interface of a transport process.

A simulation runs a list of processes on the model state in every
(sub-)step. Every process is first prepared for the (sub-)step, then each
runs in turn.
"""

from __future__ import annotations

import sys

from ..numerics import REAL


class StepTime:
    """A step, or a sub-step of it"""
    __slots__ = ('step', 'begin', 'duration', 'end', 'limit')

    def __init__(self, istep, begin, duration, limit):
        self.step = istep               # 0 for the first step
        self.begin = REAL(begin)        # ka
        self.duration = REAL(duration)  # ka
        self.end = REAL(self.begin + self.duration)
        # end of the span as the step was divided (end but for rounding)
        self.limit = REAL(limit)


class Process:
    name = ''

    def __init__(self, cfg, log=sys.stderr):
        self.cfg = cfg
        self.log = log

    def say(self, *text):
        print(*text, sep='', file=self.log)

    def describe(self):
        """Describe the settings in the log"""

    def prepare(self, t: StepTime, state):
        """Runs before any process of the (sub-)step"""

    def run(self, t: StepTime, state) -> bool:
        """Change the state over the (sub-)step; False on failure (a
        message is written to the log)"""
        return True

    def report_totals(self):
        """Totals of the run, written after the surface budget"""

    def failed(self, t: StepTime, what=None) -> bool:
        self.say(f'\nERROR: {what or self.name} failed in step {t.step + 1}')
        return False

    def not_number(self, t: StepTime, what, ix, iy) -> bool:
        self.say(f'\nERROR: {self.name} made the {what} NaN or infinite in '
                 f'step {t.step + 1} at node (ix, iy) = ({ix}, {iy})')
        return False
