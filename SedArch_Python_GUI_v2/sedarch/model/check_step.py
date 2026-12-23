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
"""The check run, --check-step (stage 7 specification, section 2.4).

It runs the same file three times:
  1. as given,
  2. with twice the sub-steps ([time] substeps),
  3. as given, from a starting surface shaken by up to --check-shake m
     (default 0.05 m, ASSUMED).
For 2 against 1 and 3 against 1 it reports the mean, the 99th percentile
and the largest difference of the surface at the end, the change in land
area and the change in the volume of each sediment. When the first is not
larger than the second, more sub-steps cannot be shown to help: it says
so. The difference of 2 against 1 is an estimate of the error of the step,
not a bound.

The results of runs 2 and 3 are written next to the result of run 1, with
.check2 and .check3 before the extension; without a result file they are
not written.
"""

from __future__ import annotations

import os
import sys

import numpy as np

from ..io.numbers import format_g

SHAKE = 0.05  # m, largest shake of the starting surface (ASSUMED)


def _end(sim):
    """Surface (with tectonics), land area (km2) and volume of each
    sediment (km3) at the end of a run"""
    s = sim.state
    top = s.top.astype(np.float64)
    area = float(s.cellside) ** 2
    land = float(np.count_nonzero(top > float(sim.sealevel_last))) * area
    vol = s.strata.by_class(s.strata.inventory()) if s.strata.ncopy > 1 \
        else s.strata.inventory()
    return top, land * 1e-6, np.asarray(vol, np.float64) * area * 1e-9


def _side(path, tag):
    stem, ext = os.path.splitext(path)
    return f'{stem}.{tag}{ext}'


def _compare(a, b):
    d = np.abs(b[0] - a[0]).ravel()
    return (float(d.mean()), float(np.percentile(d, 99)), float(d.max()),
            b[1] - a[1], b[2] - a[2])


def check_step(infile, settings=(), shake=SHAKE, err=sys.stderr,
               make=None) -> bool:
    """Run infile three times and report (section 2.4). make(infile, err,
    settings) builds a Simulation (model/simulation.py by default)."""
    if make is None:
        from .simulation import Simulation

        def make(f, e, st):
            return Simulation(f, err=e, settings=st)
    names = ('as given', 'twice the sub-steps',
             f'shaken by up to {format_g(shake)} m')
    ends = []
    for k in range(3):
        print(f'\nCheck run {k + 1} of 3: {names[k]}', file=err)
        sim = make(infile, err, settings)

        def adjust(cfg, k=k):
            if k == 1:
                cfg.time.substeps = 2 * int(cfg.time.substeps)
                cfg.structure.substeps = type(cfg.structure.substeps)(
                    cfg.time.substeps)
            if k == 2:
                cfg.testing.start_shake = float(shake)
            if k and cfg.output:
                cfg.output = _side(cfg.output, f'check{k + 1}')
            if k:  # runs 2 and 3 write no checkpoints
                cfg.checkpoint.every = 0
                cfg.checkpoint.times = cfg.checkpoint.times[:0]
        sim.adjust = adjust
        if not sim.run() or not sim.ok or sim.state is None:
            print(f'ERROR: check run {k + 1} did not end normally', file=err)
            return False
        ends.append(_end(sim))
    step = _compare(ends[0], ends[1])
    scatter = _compare(ends[0], ends[2])
    say = lambda line: print(line, file=err)  # noqa: E731
    say('\nCheck of the step (2: twice the sub-steps, 3: the start shaken, '
        'each against 1):')
    say('  runs   mean dz, m   99 %, m   largest, m   land area, km2')
    for tag, c in (('2 - 1', step), ('3 - 1', scatter)):
        say(f'  {tag}  {c[0]:11.4g}  {c[1]:8.4g}  {c[2]:11.4g}  {c[3]:+15.4g}')
    say('  volume of each sediment, km3 (2 - 1 / 3 - 1): ' + ', '.join(
        f'{format_g(a)} / {format_g(b)}' for a, b in zip(step[4],
                                                          scatter[4])))
    if not step[0] > scatter[0]:
        say('  The difference of the step is not larger than the scatter of '
            'the start: more sub-steps cannot be shown to help.')
    else:
        say('  The difference of the step is larger than the scatter of the '
            'start; it estimates the error of the step (not a bound).')
    return True
