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
"""Build and run the fault-block platform scenarios, then compare them.

    python case_studies/fault_block_platform/run_case.py            # all scenarios
    python case_studies/fault_block_platform/run_case.py H1_horst

Scenarios run in parallel (one process each); a log is written next to
each result. Run from anywhere: the runs are started in the
SedArch_Python_GUI_v1 folder.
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


def main(argv):
    names = argv or list(mc.SCENARIOS)
    mc.build()
    procs = {}
    for name in names:
        out = os.path.join(HERE, name, 'output')
        os.makedirs(out, exist_ok=True)
        log = open(os.path.join(out, 'run.log'), 'w')
        procs[name] = (subprocess.Popen(
            [sys.executable, '-m', 'sedarch',
             os.path.join(mc.REL, name, 'run.toml')],
            cwd=ROOT, stdout=log, stderr=subprocess.STDOUT), log, time.time())
        print(f'{name}: started')
    failed = []
    for name, (p, log, t0) in procs.items():
        p.wait()
        log.close()
        ok = p.returncode == 0
        print(f'{name}: {"done" if ok else "FAILED"} in {time.time() - t0:.0f} s')
        if not ok:
            failed.append(name)
    compare_case.main([n for n in names if n not in failed])
    return 1 if failed else 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
