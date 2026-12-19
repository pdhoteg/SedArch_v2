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
"""Build and run the SW Madagascar reef case, then compare the scenarios.

    python case_studies/madagascar_reef/run_case.py           # all scenarios
    python case_studies/madagascar_reef/run_case.py Full

Part 1 (400 to 150 ka) runs first, unless its result is already there;
the sea-level scenarios then continue from it in parallel (one process
each), as the paper restarted them from its Baseline run at 150 ka. A log
is written next to each result. Run from anywhere: the runs are started in
the SedArch_Python_GUI_v1 folder.
"""

from __future__ import annotations

import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)

import make_case as mc  # noqa: E402
import compare_case  # noqa: E402

FIRST = 'Baseline_400_150'


def start(name):
    out = os.path.join(HERE, name, 'output')
    os.makedirs(out, exist_ok=True)
    log = open(os.path.join(out, 'run.log'), 'w')
    p = subprocess.Popen([sys.executable, '-m', 'sedarch',
                          os.path.join(mc.REL, name, 'run.toml')],
                         cwd=ROOT, stdout=log, stderr=subprocess.STDOUT)
    print(f'{name}: started')
    return p, log, time.time()


def wait(name, job):
    p, log, t0 = job
    p.wait()
    log.close()
    ok = p.returncode == 0
    print(f'{name}: {"done" if ok else "FAILED"} in {time.time() - t0:.0f} s')
    return ok


def main(argv):
    names = argv or list(mc.RUNS)
    mc.build()
    if not os.path.exists(os.path.join(HERE, FIRST, 'output',
                                       'result.gridb')):
        if not wait(FIRST, start(FIRST)):
            return 1
    jobs = {name: start(name) for name in names}
    failed = [name for name, job in jobs.items() if not wait(name, job)]
    compare_case.main([n for n in names if n not in failed])
    return 1 if failed else 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
