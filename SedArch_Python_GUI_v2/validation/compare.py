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
"""compare.py - run the sample inputs and compare the outputs with output/.

The reference outputs in output/ were written in single precision. By
default the samples run in single precision (SEDARCH_PRECISION=32) and must
give the same bytes: a change to the code that is not meant to change
results must write the same bytes. With --double they run in double
precision (the engine's default) and the differences are measured instead.

Commands (run from SedArch_Python_GUI_v1):

    # run every sample (input/*.toml), 4 at a time, and compare with output/
    python3 validation/compare.py

    # some samples only, against another reference folder
    python3 validation/compare.py simple waves --ref /path/to/reference

    # compare files already written (no run)
    python3 validation/compare.py --no-run --work /tmp/sedarch_check

    # run in double precision and measure the differences
    python3 validation/compare.py --double

A run that continues an earlier result (continue_from) starts after the
run that writes that result; such a chain runs as one job.

Runs go to a work folder (default: a new temporary folder) that gets a link
to input/ and its own output/, so output/ here is never written. Each sample
is reported as
    SAME      the output equals the reference, byte for byte
    DIFF      it does not (the first differing line is shown)
    MISSING   no output, or no reference file
    FAILED    the run returned an error (its log is in the work folder)

With --double each sample is reported as
    CLOSE     total deposited volume within 1% of the reference
    CHECK     it is not
with the largest and the RMS difference of the deposited thickness (final
surface minus initial surface, in m) and the difference of the deposited
volume. Channels, basins and faults pick paths and cells by comparing
levels, so small rounding differences can move a channel or a lobe: local
thickness differences can be large while the volume stays the same.
"""

from __future__ import annotations

import argparse
import os
import re
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent

_OUTPUT_RE = re.compile(r'^\s*output\s*=\s*"([^"]*)"', re.MULTILINE)
_CONTINUE_RE = re.compile(r'^\s*continue_from\s*=\s*"([^"]*)"', re.MULTILINE)


def _key(toml: Path, regex) -> str:
    m = regex.search(toml.read_text(encoding='utf-8', errors='replace'))
    return os.path.basename(m.group(1)) if m else ''


def output_name(toml: Path) -> str:
    return _key(toml, _OUTPUT_RE)


def chains(names):
    """Runs grouped so that a run comes after the run whose result it
    continues (when both are in names)"""
    writer = {output_name(ROOT / 'input' / f'{n}.toml'): n for n in names}
    after = {}
    for n in names:
        prev = writer.get(_key(ROOT / 'input' / f'{n}.toml', _CONTINUE_RE))
        if prev and prev != n:
            after[n] = prev
    groups = []
    for n in names:
        if n in after:
            continue
        group = [n]
        for prev in group:  # grows while iterating: all later runs
            group.extend(m for m in names if after.get(m) == prev)
        groups.append(group)
    return groups


def first_difference(a: Path, b: Path) -> str:
    with open(a, 'rb') as fa, open(b, 'rb') as fb:
        for n, (la, lb) in enumerate(zip(fa, fb), 1):
            if la != lb:
                return (f'line {n}: {la[:60].decode(errors="replace").rstrip()}'
                        f' | {lb[:60].decode(errors="replace").rstrip()}')
    return 'one file is longer'


def run_one(name: str, work: Path, double=False) -> tuple[int, float]:
    t0 = time.monotonic()
    env = {**os.environ, 'PYTHONPATH': str(ROOT),
           'SEDARCH_PRECISION': '64' if double else '32'}
    with open(work / f'log_{name}.txt', 'w') as log:
        rc = subprocess.call(
            [sys.executable, '-m', 'sedarch', f'input/{name}.toml'],
            cwd=work, stdout=subprocess.DEVNULL, stderr=log, env=env)
    return rc, time.monotonic() - t0


def measure(a: Path, b: Path) -> tuple[bool, str]:
    """(close, text) differences of result a from reference b"""
    import numpy as np
    if str(ROOT) not in sys.path:
        sys.path.insert(0, str(ROOT))
    from sedarch.io.result_file import read_result
    ra, rb = read_result(str(a)), read_result(str(b))
    if len(ra.layers) != len(rb.layers):
        return False, f'{len(ra.layers)} layers, reference {len(rb.layers)}'
    def thickness(r):
        return (r.layers[-1].surface.astype(np.float64) -
                r.layers[0].surface.astype(np.float64))
    ta, tb = thickness(ra), thickness(rb)
    d = np.abs(ta - tb)
    va, vb = float(ta.sum()), float(tb.sum())
    scale = max(abs(vb), float(np.abs(tb).sum()), 1e-6)
    dvol = (va - vb) / scale
    text = (f'max {d.max():8.3g} m  rms {np.sqrt((d * d).mean()):8.3g} m  '
            f'(max thickness {np.abs(tb).max():7.3g} m)  '
            f'volume {100 * dvol:+7.3f}%')
    return abs(dvol) <= 0.01, text


def compare(name: str, work: Path, ref: Path, rc=0, secs=None,
            double=False) -> str:
    out = output_name(ROOT / 'input' / f'{name}.toml')
    tm = f'{secs:7.1f}s ' if secs is not None else ''
    if rc != 0:
        return f'{name:28s} {tm}FAILED (see {work}/log_{name}.txt)'
    a, b = work / 'output' / out, ref / out
    if not out or not a.exists() or not b.exists():
        return f'{name:28s} {tm}MISSING {out}'
    if double:
        close, text = measure(a, b)
        return f'{name:28s} {tm}{"CLOSE" if close else "CHECK"}   {text}'
    if a.read_bytes() == b.read_bytes():
        return f'{name:28s} {tm}SAME'
    return f'{name:28s} {tm}DIFF    {first_difference(a, b)}'


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('names', nargs='*',
                    help='samples to run (default: all of input/*.toml)')
    ap.add_argument('--ref', default=str(ROOT / 'output'),
                    help='reference output folder (default: output/)')
    ap.add_argument('--work', help='work folder (default: a new temporary '
                    'folder)')
    ap.add_argument('--jobs', type=int, default=4, help='runs at a time')
    ap.add_argument('--no-run', action='store_true',
                    help='only compare what is in the work folder')
    ap.add_argument('--double', action='store_true',
                    help='run in double precision and measure the '
                    'differences')
    args = ap.parse_args(argv)
    double = args.double

    names = args.names or sorted(p.stem for p in (ROOT / 'input').glob(
        '*.toml'))
    ref = Path(args.ref).resolve()
    if args.work:
        work = Path(args.work).resolve()
    elif args.no_run:
        ap.error('--no-run needs --work')
    else:
        work = Path(tempfile.mkdtemp(prefix='sedarch_check_'))
    (work / 'output').mkdir(parents=True, exist_ok=True)
    if not (work / 'input').exists():
        (work / 'input').symlink_to(ROOT / 'input')
    print(f'Work folder: {work}\nReference:   {ref}\n')

    results = []
    if args.no_run:
        for n in names:
            print(line := compare(n, work, ref, double=double))
            results.append(line)
    else:
        def job(group):
            lines = []
            for n in group:
                rc, secs = run_one(n, work, double)
                line = compare(n, work, ref, rc, secs, double)
                print(line, flush=True)
                lines.append(line)
            return lines
        with ThreadPoolExecutor(max_workers=max(1, args.jobs)) as ex:
            results = [ln for lines in ex.map(job, chains(names))
                       for ln in lines]

    word = 'CLOSE' if double else 'SAME'
    same = sum(f' {word}' in r for r in results)
    print(f'\n{same} of {len(results)} {word}')
    return 0 if same == len(results) else 1


if __name__ == '__main__':
    raise SystemExit(main())
