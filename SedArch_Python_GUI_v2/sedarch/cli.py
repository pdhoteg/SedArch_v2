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
"""SedArch command line program.

Usage: python -m sedarch [options] run1.toml [run2.toml ...]
Each run file is a separate run (see model/simulation.py).
  --set key=value   change a value of the run files as read (any number of
                    times), e.g. --set dispersion[1].factor=0.05
  --measures file   write the [[measure]] values of file at the end of each
                    run to measures.csv next to its result
  --ensemble file   run the ensemble of file (see model/ensemble.py)
  --restart file    go on from checkpoint file (one run file; see
                    model/checkpoint.py)
  --check-step      run each run file three times (as given, with twice the
                    sub-steps, from a shaken start) and report how much the
                    step changes the result (model/check_step.py)
  --check-shake m   the largest shake of the start of --check-step (0.05 m)
"""

from __future__ import annotations

import sys
import time

from .io.numbers import format_g
from .model.simulation import Simulation

VERSION = 'Rev. 1.0'


def _usage():
    e = sys.stderr
    print('No run file given', file=e)
    print('Usage: SedArch [--set key=value ...] [--measures file] run.toml '
          '[run2.toml ...]', file=e)
    print('       SedArch [--set key=value ...] --restart file.ckpt run.toml',
          file=e)
    print('       SedArch --ensemble ensemble.toml', file=e)
    print('   OR: SedArch run.toml > result.grid', file=e)
    print('Note: In the last case, do not give output in the run file.',
          file=e)
    print('  --set key=value   change a value of the run files as read (any '
          'number of', file=e)
    print('                    times), e.g. --set dispersion[1].factor=0.05',
          file=e)
    print('  --measures file   write the [[measure]] values of file at the '
          'end of each', file=e)
    print('                    run to measures.csv next to its result',
          file=e)
    print('  --ensemble file   run the ensemble of file (see '
          'model/ensemble.py)', file=e)
    print('  --restart file    go on from checkpoint file (one run file; see',
          file=e)
    print('                    model/checkpoint.py)', file=e)
    print('  --check-step      run each run file three times (as given, with '
          'twice the', file=e)
    print('                    sub-steps, from a shaken start) and report '
          'the differences', file=e)
    print('  --check-shake m   the largest shake of the start of '
          '--check-step (0.05 m)', file=e)


def main(argv=None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    print(f'Program SedArch, {VERSION} - NO WARRANTY', file=sys.stderr)
    begin = time.monotonic()
    runfiles, settings = [], []
    measures = ensemble = restart = ''
    check = False
    shake = None
    i = 0
    while i < len(argv):
        arg = argv[i]
        i += 1
        if not arg:
            continue
        if arg == '--check-step':
            check = True
            continue
        if arg in ('--set', '--measures', '--ensemble', '--restart',
                   '--check-shake'):
            if i >= len(argv):
                print(f'ERROR: {arg} needs a value', file=sys.stderr)
                return 1
            val = argv[i]
            i += 1
            if arg == '--set':
                settings.append(val)
            elif arg == '--measures':
                measures = val
            elif arg == '--restart':
                restart = val
            elif arg == '--check-shake':
                try:
                    shake = float(val)
                except ValueError:
                    shake = float('nan')
                if not shake >= 0 or shake == float('inf'):
                    print(f"ERROR: --check-shake needs a size in m of at "
                          f"least 0, not '{val}'", file=sys.stderr)
                    return 1
            else:
                ensemble = val
            continue
        if arg[0] == '-':
            print(f"WARNING: Ignoring unknown option '{arg}'",
                  file=sys.stderr)
            continue
        runfiles.append(arg)
    if not runfiles and not ensemble:
        _usage()
        return -1
    if restart and (len(runfiles) != 1 or ensemble):
        print('ERROR: --restart needs one run file (the one that wrote the '
              'checkpoint)', file=sys.stderr)
        return 1
    if shake is not None and not check:
        print('WARNING: --check-shake is used only with --check-step',
              file=sys.stderr)
    if check and (restart or ensemble or measures):
        print('ERROR: --check-step runs run files from their start; it '
              'cannot be used with --restart, --ensemble or --measures',
              file=sys.stderr)
        return 1
    ok = True
    if check:
        from .model.check_step import SHAKE, check_step
        for infile in runfiles:
            print('\n' + '=' * 58, file=sys.stderr)
            print(f'Check of the step, run file = {infile}', file=sys.stderr)
            ok = check_step(infile, settings,
                            SHAKE if shake is None else shake) and ok
        elapsed = time.monotonic() - begin
        print('\nCheck completed ' + ('normally.' if ok else 'with errors.'),
              file=sys.stderr)
        print(f'Total elapsed time = {format_g(elapsed)} sec',
              file=sys.stderr)
        return 0 if ok else 1
    if ensemble:
        if runfiles or settings or measures:
            print('WARNING: with --ensemble, run files, --set and --measures '
                  'are ignored', file=sys.stderr)
        from .model.ensemble import run_ensemble
        ok = run_ensemble(ensemble)
        elapsed = time.monotonic() - begin
        print('\nRun completed ' + ('normally.' if ok else 'with errors.'),
              file=sys.stderr)
        print(f'Total elapsed time = {format_g(elapsed)} sec',
              file=sys.stderr)
        return 0 if ok else 1
    for infile in runfiles:
        print('\n' + '=' * 58, file=sys.stderr)
        print(f'Run file = {infile}', file=sys.stderr)
        sim = Simulation(infile, settings=settings, measure_file=measures,
                         restart=restart)
        if not sim.run():
            return -1
        ok = ok and sim.ok
    elapsed = time.monotonic() - begin
    print('\nRun completed ' + ('normally.' if ok else 'with errors.'),
          file=sys.stderr)
    print(f'Total elapsed time = {format_g(elapsed)} sec', file=sys.stderr)
    return 0 if ok else 1


if __name__ == '__main__':
    raise SystemExit(main())
