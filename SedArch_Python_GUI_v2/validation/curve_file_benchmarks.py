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
"""Benchmarks of the curves (sedarch/core/curves.py) and of the map and
result files (sedarch/io/records.py, text_grid.py, gridb.py).

1. Curves: a curve on a straight line gives the line at 1000 positions;
   the ends hold, an empty curve gives the caller's value, a jump gives the
   later point, one point is a constant; a map gives the same values as its
   nodes one by one, in the shape of the positions; points with decreasing
   x or not finite are refused.
2. Round trips: random numbers, lists, maps and stacks written and read back
   are the same 32-bit values, in binary and in text with 9 digits;
   sediment fractions keep 3 decimals in text.
3. Odd but valid text files (Windows line ends, tabs, commas, comments,
   values on the keyword line) give the same records as the plain file.
4. Broken files (short row, missing value, word among numbers, unequal maps
   of a stack, decimal commas, too large numbers, cut-off file, map sizes
   that cannot be) are refused with a message that names the file
   and, in text, the line.
5. Results: a result of three steps, text and binary, is read to continue
   from and to export; a step without surface or with maps of another size
   is refused; a write that fails is an error. A map without a last line
   end gives a warning.
6. A result cut off in its last step, at a record end (binary) or anywhere
   (text), is refused or gives a warning.
7. A result of one step is exported with the same maps from both formats.
8. A .grid or .gridb map under another name is refused, as bathymetry and as
   any other map, with a message that names the file; X Y Z files with header
   lines and IRAP grids are read as before.

Run from the SedArch_Python_GUI_v2 folder:
    python3 validation/curve_file_benchmarks.py
"""

import contextlib
import io
import os
import struct
import subprocess
import sys
import tempfile

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from sedarch.core.curves import Curve, CurveError  # noqa: E402
from sedarch.errors import InputError  # noqa: E402
from sedarch.io.grid_file import read_grid_file  # noqa: E402
from sedarch.io.records import (  # noqa: E402
    BLANK_LINE, Record, RecordError, RecordWriter, ResultWriteError,
    read_records)
from sedarch.io.result_export import (  # noqa: E402
    ExportError, read_result_steps)
from sedarch.io.result_file import _sed_index, read_result  # noqa: E402
from sedarch.io.surface_import import read_surface_points  # noqa: E402
from sedarch.io.surface_names import layer_surface_name  # noqa: E402
from sedarch.numerics import REAL  # noqa: E402

FAIL = []
F32 = np.float32


def check(name, ok, text):
    print(f'{"ok  " if ok else "FAIL"} {name}: {text}')
    if not ok:
        FAIL.append(name)


def error_of(action, kind=InputError):
    """The message of the error an action raises ('' if it raises none)"""
    try:
        action()
    except kind as e:
        return str(e)
    return ''


def same(a, b):
    """Whether two values have the same shape and bits"""
    a, b = np.asarray(a), np.asarray(b)
    return a.dtype == b.dtype and a.shape == b.shape and \
        a.tobytes() == b.tobytes()


# 1. Curves

def bench_curves():
    rng = np.random.default_rng(1)
    x = np.sort(rng.uniform(-500, 100, 40))
    line = Curve(x, 3.5 - 0.25 * x)
    at = rng.uniform(x[0], x[-1], 1000)
    # Against the line through the points as stored, in double precision
    want = np.interp(at, line.x, line.y)
    err = np.abs(line.evaluate(at) - want).max()
    exact = Curve([-512, -64, 0, 256], [131.5, 19.5, 3.5, -60.5])
    at2 = rng.uniform(-512, 256, 1000)
    err2 = np.abs(exact.evaluate(at2) - (3.5 - 0.25 * at2)).max()
    check('1 straight line', max(err, err2) < 1e-12,
          f'largest error at 1000 positions {max(err, err2):.1e}')

    c = Curve([0, 10, 10, 20], [1, 2, 5, 7])
    got = [float(c(t)) for t in (-5, 0, 10, 20, 99)]
    below = float(c.evaluate(np.nextafter(10.0, 0)))
    one = Curve([3], [4])
    check('1 ends and jump', got == [1, 1, 5, 7, 7] and
          abs(below - 2) < 1e-12 and one(-9) == one(3) == one(9) == 4,
          f'y at -5, 0, 10, 20, 99: {got}; just before 10: {below:.12g}')
    empty = Curve()
    check('1 empty curve', empty(5) == 0 and empty(5, 1) == 1 and
          np.all(empty(np.zeros((2, 3)), 1) == 1) and len(empty) == 0 and
          empty(np.zeros((2, 3))).shape == (2, 3), "the caller's value")

    m = rng.uniform(-30, 40, (17, 11))
    m[3, :4] = 0, 10, 20, 15
    nodes = np.array([[c(v) for v in row] for row in m])
    check('1 map', same(c(m), nodes), 'same bits as the nodes one by one')

    messages = [error_of(lambda: Curve([0, 2, 1], [0, 0, 0]), CurveError),
                error_of(lambda: Curve([0, 1], [0, np.nan]), CurveError),
                error_of(lambda: Curve([0, 1], [0]), CurveError)]
    shapes = [(), (1,), (1, 1), (3, 1), (0,)]
    got = [c(np.full(s, 5.0)) for s in shapes]
    check('1 shapes', [np.shape(v) for v in got] == shapes and
          all(isinstance(v, np.ndarray) for v in got[1:]) and
          all(v.dtype == REAL for v in got) and
          empty(np.zeros((1, 1))).shape == (1, 1),
          'the result has the shape of the positions')
    check('1 wrong points', all(messages), '; '.join(messages))


# 2. Round trips

def _random_values(rng):
    def f32(shape):
        v = rng.standard_normal(shape) * 10.0 ** rng.integers(-30, 30, shape)
        return F32(v)
    return [Record('NUMBER_A', f32(())), Record('LIST_A', f32(7)),
            Record('MAP_A', f32((5, 4))), Record('MAP_ROW', f32((6, 1))),
            Record('MAP_COLUMN', f32((1, 6))),
            Record('STACK_A', f32((4, 3, 5))), Record('TITLE', 'a b, c = d')]


def _write(path, records):
    out = RecordWriter(path)
    out.start()
    for r in records:
        out.write(r)


def bench_round_trip(folder):
    rng = np.random.default_rng(2)
    for ext in ('.gridb', '.grid'):
        path = os.path.join(folder, 'round' + ext)
        n = bad = 0
        for _ in range(50):
            records = _random_values(rng)
            _write(path, records)
            back = list(read_records(path))
            if [r.keyword for r in back] != [r.keyword for r in records]:
                bad += 1
                continue
            for a, b in zip(records, back):
                n += 1
                if a.kind == 'text':
                    ok = b.text() == a.text()
                else:
                    ask = {'number': Record.number, 'list': Record.vector,
                           'map': Record.map, 'stack': Record.stack}[a.kind]
                    ok = same(ask(a), ask(b))
                bad += not ok
        check(f'2 round trip {ext}', bad == 0, f'{n} values, {bad} differ')

    path = os.path.join(folder, 'decimals.grid')
    z = F32(rng.uniform(-3000, 500, (8, 6)))
    _write(path, [Record('SURFACE_N5', F32(z)), Record('SED1', z / 4000)])
    a, b = [r.map() for r in read_records(path)]
    err = np.abs(b.astype(float) - z / 4000).max()
    check('2 decimals in text', same(F32(a), F32(z)) and err < 5.1e-4,
          f'surface exact, fractions: largest difference {err:.2e}')


# 3. Odd but valid files

PLAIN = '''TITLE = "a = b ! c"
CELLSIDE = 100
SED_DIAMETERS = 1 0.1 0.01

TIME = 0
BATHYMETRY =
 1 2 3
 4 5 6
STACK =
 1 2
 3 4

 5 6
 7 8
'''


def _records_of(path, text):
    with open(path, 'wb') as f:
        f.write(text.encode('latin-1'))
    return list(read_records(path))


def bench_odd_files(folder):
    path = os.path.join(folder, 'odd.grid')
    plain = _records_of(path, PLAIN)
    shapes = [r.value if r.kind == 'text' else r.value.shape for r in plain]
    check('3 plain file', shapes == ['a = b ! c', (), (3,), (), (3, 2),
                                     (2, 2, 2)] and
          plain[4].map()[2, 0] == 3 and plain[4].map()[0, 1] == 4 and
          plain[5].stack()[1, 0, 1] == 6,
          'shapes and order (west to east, south to north, map by map)')
    cases = {
        'Windows line ends': PLAIN.replace('\n', '\r\n'),
        'tabs': PLAIN.replace('\n ', '\n\t').replace('2 3', '2\t\t3'),
        'commas': PLAIN.replace('1 2 3', '1, 2,3').replace('1 0.1 0.01',
                                                           '1,0.1,0.01'),
        'comments': '! a note\n' + PLAIN.replace(
            ' 4 5 6', '! between rows = 7\n 4 5 6  ! north row'),
        'values on the keyword line': PLAIN.replace(
            'BATHYMETRY =\n 1 2 3', 'BATHYMETRY = 1 2 3'),
        'exponents': PLAIN.replace(' 4 5 6', ' 4e0 +5.0 0.6E+01'),
        'no line end at the end': PLAIN.rstrip('\n'),
        'blank lines at the end': PLAIN + '\n\n',
        'no space at the equal sign': PLAIN.replace('CELLSIDE = ', 'CELLSIDE='),
    }
    for name, text in cases.items():
        got = _records_of(path, text)
        ok = [r.keyword for r in got] == [r.keyword for r in plain] and all(
            a.value == b.value if a.kind == 'text' else
            b.kind != 'text' and same(a.value, b.value)
            for a, b in zip(plain, got))
        check(f'3 {name}', ok, 'same records')


# 4. Broken files

def bench_broken_files(folder):
    path = os.path.join(folder, 'broken.grid')
    cases = {  # text, line the message must name
        'short row': (PLAIN.replace(' 4 5 6', ' 4 5'), 8),
        'missing value': (PLAIN.replace(' 4 5 6', ' 4,,6'), 8),
        'word among numbers': (PLAIN.replace(' 4 5 6', ' 4 five 6'), 8),
        'number run into a word': (PLAIN.replace(' 4 5 6', ' 4 5x 6'), 8),
        'unequal maps of a stack': (PLAIN.replace(' 7 8\n', ''), 13),
        'values without keyword': ('1 2 3\n' + PLAIN, 1),
        'quote not closed': (PLAIN.replace(' ! c"', ''), 1),
        'cut off in a row': (PLAIN[:-3], 14),
        'no value after the last comma': (PLAIN.replace(' 4 5 6', ' 4,5,6,'),
                                          8),
        'decimal commas': (PLAIN.replace(' 4 5 6', ' 4,5 5,5'), 8),
        'decimal commas, three': (PLAIN.replace(' 4 5 6', ' 4,5\t5 6,5'), 8),
        'decimal commas in every row': (PLAIN.replace(
            ' 1 2 3\n 4 5 6', ' 1,5 2,5\n 3,5 4,5'), 7),
        'number too large': (PLAIN.replace(' 4 5 6', ' 4 1e39 6'), 8),
        'number far too large': (PLAIN.replace(' 4 5 6', ' 4 5 -1e999'), 8),
    }
    for name, (text, line) in cases.items():
        message = error_of(lambda: _records_of(path, text), RecordError)
        check(f'4 {name}', message.startswith(f'{path}:{line}:'),
              message.replace(folder + os.sep, '') or 'no message')
    message = error_of(lambda: [r.map() for r in _records_of(
        path, 'MAP =\n 1 2\n 3 4\n\n 5 6\n 7 8\n')], RecordError)
    check('4 stack where a map is asked', 'MAP' in message,
          message.replace(folder + os.sep, '') or 'no message')
    message = error_of(lambda: list(read_records(path + 'x')), RecordError)
    check('4 no such file', path + 'x' in message, 'refused')

    got = [r.value.tolist() for r in _records_of(
        path, 'A = 1, 2, 3\nB = 1,2,3\nC = 1 , 2,3\nD = inf -inf 3e38\n')]
    check('4 commas and infinity that are right', got[:3] == [[1, 2, 3]] * 3
          and got[3][:2] == [np.inf, -np.inf], 'read')

    # Binary: cut at every byte, the file is refused or ends at a record
    path = os.path.join(folder, 'cut.gridb')
    records = [Record('TITLE', 'cut'), Record('LIST', F32([1, 2])),
               Record('MAP', np.ones((3, 2), F32)),
               Record('STACK', np.ones((2, 2, 2), F32))]
    _write(path, records)
    with open(path, 'rb') as f:
        data = f.read()
    ends = set()
    for k in range(len(records) + 1):
        _write(path, records[:k])
        ends.add(os.path.getsize(path))
    wrong = 0
    for n in range(len(data)):
        with open(path, 'wb') as f:
            f.write(data[:n])
        message = error_of(lambda: list(read_records(path)), RecordError)
        wrong += (path not in message) if n not in ends else message != ''
    check('4 cut-off binary file', wrong == 0,
          f'cut at each of {len(data)} bytes, {wrong} not noticed')
    message = error_of(lambda: _records_of(path, PLAIN), RecordError)
    check('4 text named .gridb', path in message,
          message.replace(folder + os.sep, '') or 'no message')
    huge = 2 ** 32 - 1
    for kind, flag, size in ((3, b'', (huge, 0)), (3, b'', (0, huge)),
                             (4, b'\0', (huge, huge, 0)),
                             (4, b'\0', (0, huge, huge)),
                             (4, b'\0', (huge, huge, huge)),
                             (3, b'', (0, 7))):
        with open(path, 'wb') as f:
            f.write(b'SEDGRIDB' + struct.pack('<IBH', 1, kind, 1) + b'M' +
                    flag + struct.pack(f'<{len(size)}I', *size))
        message = error_of(lambda: list(read_records(path)), RecordError)
        check('4 map size ' + ' x '.join(map(str, size)), path in message,
              message.replace(folder + os.sep, '') or 'no message')


# 5. Results

def _result(rng, nstep=3):
    """Records of a small result and its steps"""
    steps = [{'TIME': F32(t), 'SURFACE': F32(rng.uniform(-90, 9, (5, 4))),
              'SED1': F32(rng.uniform(0, 1, (5, 4))),
              'TECTONICS': F32(rng.uniform(-1, 1, (5, 4)))}
             for t in range(-nstep, 0)]
    records = [Record('TITLE', 'Test'), Record('SED_DIAMETERS', F32([0.1])),
               Record('CELLSIDE', F32(250))]
    for i, s in enumerate(steps):
        records += [BLANK_LINE, Record('TIME', s['TIME']),
                    Record('SEALEVEL', F32(1.5)),
                    Record(layer_surface_name(i, s['TIME']), s['SURFACE']),
                    Record('SED1', s['SED1']),
                    Record('TECTONICS', s['TECTONICS'])]
    records.append(Record('HORIZON_SHIFT',
                          F32(rng.uniform(0, 1, (5, 4, nstep)))))
    return records, steps


def bench_results(folder):
    rng = np.random.default_rng(5)
    records, steps = _result(rng)
    for ext, tolerance in (('.gridb', 0.0), ('.grid', 5.1e-4)):
        path = os.path.join(folder, 'result' + ext)
        _write(path, records)
        log = io.StringIO()
        res = read_result(path, log)
        out = read_result_steps(path)
        err = max(np.abs(a.surface - s['SURFACE']).max()
                  for a, s in zip(res.layers, steps))
        err = max(err, *(np.abs(a.sed[0] - s['SED1']).max()
                         for a, s in zip(res.layers, steps)))
        exact = all(same(F32(a.maps['TECTONICS']), s['TECTONICS'])
                    for a, s in zip(res.layers, steps)) and \
            same(F32(res.shift), records[-1].value)
        exact = exact and all(same(F32(a.surface), s['SURFACE'])
                              for a, s in zip(res.layers, steps))
        ok = len(res.layers) == len(steps) and res.title == 'Test' and \
            res.geometry['CELLSIDE'] == 250 and not log.getvalue() and \
            out.time == [float(s['TIME']) for s in steps] and \
            out.names == ['SED1', 'TECTONICS'] and len(out.shift) == 3
        check(f'5 result {ext}', ok and exact and err <= tolerance,
              f'{len(res.layers)} steps; largest difference {err:.1e}')

    path = os.path.join(folder, 'wrong.gridb')
    _write(path, [r for r in records if not r.keyword.startswith('SURFACE')])
    message = error_of(lambda: read_result(path))
    check('5 step without surface', 'no surface' in message,
          message.replace(folder + os.sep, ''))
    _write(path, [Record(r.keyword, r.value[:, :3]) if
                  r.keyword == 'SURFACE_N1' else r for r in records])
    message = error_of(lambda: read_result(path))
    check('5 map of another size', '5 x 3' in message,
          message.replace(folder + os.sep, ''))

    path = os.path.join(folder, 'grid.grid')
    _write(path, [Record('NX', 5), Record('NY', 4), Record('CELLSIDE', 62.5),
                  Record('BATHYMETRY', steps[0]['SURFACE'])])
    g = read_grid_file(path)
    _write(path, [Record('NX', 6), Record('BATHYMETRY', g.values)])
    message = error_of(lambda: read_grid_file(path))
    check('5 map file', g.header['CELLSIDE'] == '62.5' and
          (g.nx, g.ny, g.name) == (5, 4, 'BATHYMETRY') and 'NX' in message,
          message.replace(folder + os.sep, ''))

    with open(path, 'w') as f:
        f.write('MAP =\n 1 2\n 3 -40.')
    log = io.StringIO()
    g = read_grid_file(path, log)
    check('5 map without a last line end', g.values[1, 1] == -40 and
          'WARNING' in log.getvalue() and '-40' in log.getvalue(),
          log.getvalue().strip().replace(folder + os.sep, ''))

    message = error_of(lambda: RecordWriter(os.path.join(
        folder, 'none', 'r.gridb')).start(), ResultWriteError)
    check('5 write to no folder', 'cannot write' in message,
          message.replace(folder + os.sep, ''))


def _read_both(path):
    """(messages of the two readers of results, their warnings)"""
    log = io.StringIO()
    with contextlib.redirect_stderr(log):
        return (error_of(lambda: read_result(path)),
                error_of(lambda: read_result_steps(path), ExportError),
                log.getvalue())


def bench_cut_results(folder):
    """A result cut off at every record end and, as text, at every byte"""
    records, _ = _result(np.random.default_rng(6))
    records = records[:-1]  # HORIZON_SHIFT: not missed
    records += [Record('SALT_THICKNESS', np.ones((5, 4), F32)),
                Record('SALT_ROOF', np.ones((5, 4), F32))]
    start = [i for i, r in enumerate(records) if r.keyword == 'TIME'][-1]
    path = os.path.join(folder, 'cut.gridb')
    refused = {}
    for n in range(start + 1, len(records) + 1):
        _write(path, records[:n])
        a, b, _ = _read_both(path)
        refused[records[n - 1].keyword] = bool(a), bool(b)
    want = {k: (k not in ('TECTONICS', 'SALT_ROOF'),) * 2 for k in refused}
    check('6 last step cut at the end of a record', refused == want,
          ', '.join(k for k in refused if refused[k][0]) + ': refused')

    # A map that a process of an earlier stage wrote: only a warning
    wave = Record('WAVE_ERG_MAP', np.ones((5, 4), F32))
    records, _ = _result(np.random.default_rng(6))
    shift = records.pop()
    full = []
    for r in records:
        full.append(r)
        if r.keyword == 'TECTONICS':
            full.append(wave)
    _write(path, full[:-1])
    a, b, log = _read_both(path)
    check('6 last step without a map of a process', not a and not b and
          'WAVE_ERG_MAP' in log, log.split('\n')[0].replace(folder + os.sep, ''))
    _write(path, full[:-1] + [shift])
    a, b, log = _read_both(path)
    check('6 the same, volumes after it', not (a or b or log), 'no message')
    _write(path, full + [Record('HORIZON_DX', shift.value)])
    a, b, log = _read_both(path)
    check('6 HORIZON_DX without HORIZON_DY', 'HORIZON_DY' in a and
          'HORIZON_DY' in b, a.replace(folder + os.sep, ''))

    path = os.path.join(folder, 'cut.grid')
    _write(path, full)
    with open(path, 'rb') as f:
        data = f.read()
    last = data.rindex(b'TIME')
    silent = []
    for n in range(last, len(data) - 1):
        with open(path, 'wb') as f:
            f.write(data[:n])
        a, b, log = _read_both(path)
        if not (a and b) and not log and n != last:
            silent.append(n)
    check('6 text result cut in its last step', not silent,
          f'{len(data) - 1 - last} places, {len(silent)} not noticed')
    message = error_of(lambda: list(map(
        _sed_index, ('SED\u00b2', 'SED\u0662', 'SED1'))), Exception)
    check('6 keywords like SEDn', not message and
          [_sed_index(k) for k in ('SED\u00b2', 'SED\u0662', 'SED12', 'SEDX')]
          == [0, 0, 12, 0], message or 'SED and other digits: not a sediment')


def bench_one_step_export(folder):
    """A run of one step: its volumes hold one map, which text gives as a
    map; both formats must export the same"""
    records, steps = _result(np.random.default_rng(7), 2)
    records[-1] = Record('HORIZON_SHIFT', records[-1].value)
    for name in ('BACKSTRIP_THICKNESS', 'BACKSTRIP_SUBSIDENCE'):
        records.append(Record(name, steps[0]['TECTONICS'][:, :, None]))
    out = []
    for ext in ('.gridb', '.grid'):
        path = os.path.join(folder, 'one' + ext)
        _write(path, records)
        r = read_result_steps(path)
        out.append((r.names, [m['BACKSTRIP_THICKNESS'].tobytes()
                              for m in r.maps[-1:]]))
    check('7 export of one step', out[0] == out[1] and
          'BACKSTRIP_SUBSIDENCE' in out[0][0], ', '.join(out[0][0]))


def bench_map_under_another_name(folder):
    """Read as X Y Z points, the first three numbers of each row, a map would
    become a small wrong grid"""
    rows = '\n'.join(' '.join(f'{ix + iy / 8:g}' for ix in range(6))
                     for iy in range(5)) + '\n'
    head = 'NX = 6\nNY = 5\nCELLSIDE = 100\n'
    grids = {'a.gridm32': head + 'BATHYMETRY =\n' + rows,
             'b.txt': '# a map\n\nBATHYMETRY = # m\n' + rows,
             'c': (head + 'BATHYMETRY =\n' + rows).replace('\n', '\r\n')}
    for name, text in grids.items():
        with open(os.path.join(folder, name), 'w', newline='') as f:
            f.write(text)
    _write(os.path.join(folder, 'd.gridb'),
           [Record('BATHYMETRY', np.zeros((6, 5), F32))])
    os.replace(os.path.join(folder, 'd.gridb'), os.path.join(folder, 'd.bin'))
    missed = []
    for name in (*grids, 'd.bin'):
        path = os.path.join(folder, name)
        log = io.StringIO()
        if read_surface_points(path, 1, log) is not None or \
                f"'{path}' is a map" not in log.getvalue():
            missed.append(name)
    check('8 map under another name', not missed,
          f'{len(grids) + 1} files refused' if not missed else
          f'read as points: {missed}')

    run = os.path.join(folder, 'run.toml')
    plain = '[bathymetry]\nfile = "{}"\n'
    other = ('[grid]\nnx = 6\nny = 5\ncellside = 100\n[bathymetry]\n'
             'plane = {{ z0 = 0, slope_x = 0, slope_y = 0 }}\n'
             '[[bedrock_unit]]\nbase = "{}"\nfractions = [1]\n'
             'erodibility = 1\n')
    missed = []
    for kind, text in (('bathymetry', plain), ('bedrock unit', other)):
        with open(run, 'w') as f:
            f.write(text.format(os.path.join(folder, 'a.gridm32')) +
                    '[sediments]\ndiameters = [1]\nbase_fractions = [1]\n'
                    '[time]\nstep_duration = 1\nstep_count = 1\n'
                    'sealevel = 0\n')
        out = subprocess.run([sys.executable, '-m', 'sedarch', run],
                             capture_output=True, text=True, cwd=ROOT)
        if out.returncode == 0 or \
                "a.gridm32' is a map" not in out.stdout + out.stderr:
            missed.append((kind, (out.stdout + out.stderr)[-300:]))
    check('8 the run stops', not missed, 'bathymetry and bedrock unit'
          if not missed else str(missed))

    points = '\n'.join(f'{100 * ix} {100 * iy} {ix + iy}'
                       for iy in range(5) for ix in range(6)) + '\n'
    good = {'x.xyz': points, 'x.txt': 'X Y Z\n' + points,
            'x.dat': '# points\nunits = m\nNX = 6\nx, y, z\n' +
            points.replace(' ', ', '),
            'x.evg': '# Type: scattered data\n' + points,
            'x.irap': '-996 2 100 100\n0 100 0 100\n2 0 0 0\n'
            '0 0 0 0 0 0 0\n1 2 3 4\n'}
    counts = []
    for name, text in good.items():
        path = os.path.join(folder, name)
        with open(path, 'w') as f:
            f.write(text)
        got = read_surface_points(path, 1, io.StringIO())
        counts.append(len(got[0]) if got else 0)
    check('8 points and IRAP grids', counts == [30, 30, 30, 30, 4],
          f'points read: {counts}')


def main():
    with tempfile.TemporaryDirectory() as folder:
        bench_curves()
        bench_round_trip(folder)
        bench_odd_files(folder)
        bench_broken_files(folder)
        bench_results(folder)
        bench_cut_results(folder)
        bench_one_step_export(folder)
        bench_map_under_another_name(folder)
    print(f'\n{len(FAIL)} failed' + (': ' + ', '.join(FAIL) if FAIL else ''))
    return 1 if FAIL else 0


if __name__ == '__main__':
    sys.exit(main())
