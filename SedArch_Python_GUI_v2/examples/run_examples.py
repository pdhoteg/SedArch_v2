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
"""Run the examples, several at a time.

    python examples/run_examples.py                 # all, 4 at a time
    python examples/run_examples.py -j 2 04_birdsfoot_lobes 13_basin_floor_lobes

Run from the SedArch_Python_GUI_v2 folder. Each run's log goes to
examples/<name>/output/run.log. An example with an ensemble.toml runs its
ensemble (python -m sedarch --ensemble). An example with a variants
folder also runs each variants/<v>.toml, its log to output/<v>/run.log.
"""

from __future__ import annotations

import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)


def run(name):
    out = os.path.join(HERE, name, 'output')
    os.makedirs(out, exist_ok=True)
    t0 = time.monotonic()
    with open(os.path.join(out, 'run.log'), 'w') as log:
        ens = os.path.join(HERE, name, 'ensemble.toml')
        args = ['--ensemble', f'examples/{name}/ensemble.toml'] \
            if os.path.exists(ens) else [f'examples/{name}/run.toml']
        rc = subprocess.call([sys.executable, '-m', 'sedarch'] + args,
                             cwd=ROOT,
                             stdout=log, stderr=subprocess.STDOUT)
    vdir = os.path.join(HERE, name, 'variants')
    for v in sorted(os.listdir(vdir)) if os.path.isdir(vdir) else []:
        if not v.endswith('.toml'):
            continue
        vo = os.path.join(out, v[:-5])
        os.makedirs(vo, exist_ok=True)
        with open(os.path.join(vo, 'run.log'), 'w') as log:
            rc = rc or subprocess.call(
                [sys.executable, '-m', 'sedarch',
                 f'examples/{name}/variants/{v}'], cwd=ROOT,
                stdout=log, stderr=subprocess.STDOUT)
    status = 'ok' if rc == 0 else f'FAILED ({rc})'
    print(f'{name:28s} {status}  {time.monotonic() - t0:6.0f} s', flush=True)
    return rc


def main(argv):
    jobs = 4
    if argv[:1] == ['-j']:
        jobs, argv = int(argv[1]), argv[2:]
    names = argv or sorted(n for n in os.listdir(HERE) if n[:2].isdigit())
    with ThreadPoolExecutor(jobs) as ex:
        rcs = list(ex.map(run, names))
    return 0 if not any(rcs) else 1


if __name__ == '__main__':
    raise SystemExit(main(sys.argv[1:]))
