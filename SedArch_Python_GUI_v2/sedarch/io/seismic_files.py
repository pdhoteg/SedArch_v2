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
"""SEG-Y and LAS files (synthetic seismic and synthetic wells).

SEG-Y (revision 1): a 3200-byte textual header of 40 lines of 80 characters
in EBCDIC, a 400-byte binary header, then each trace as a 240-byte trace
header and its samples; all numbers big-endian, the samples IEEE floats
(format code 5), no extended headers. Trace header bytes used (from 1): 1-4
and 5-8 trace sequence, 9-12 inline, 13-16 crossline, 21-24 CDP number,
29-30 trace identification (1, seismic), 35-36 data use (1, production),
41-44 and 45-48 surface elevation, 69-70 elevation scalar (-100), 71-72
coordinate scalar (-100), 73-80 source X/Y, 81-88 group X/Y, 89-90
coordinate units (1, length), 115-116 samples, 117-118 sample interval
(microseconds), 181-188 CDP X/Y, 189-192 inline, 193-196 crossline.

LAS 2.0: ~Version, ~Well (STRT, STOP, STEP, NULL, WELL, X, Y and the values
given), ~Curve and ~ASCII sections, the first curve the depth index.
"""

from __future__ import annotations

import math
import struct
from dataclasses import dataclass, field

import numpy as np

_EBCDIC_PUNCT = {'.': 0x4B, '<': 0x4C, '(': 0x4D, '+': 0x4E, '&': 0x50,
                 '*': 0x5C, ')': 0x5D, ';': 0x5E, '-': 0x60, '/': 0x61,
                 ',': 0x6B, '%': 0x6C, '_': 0x6D, '>': 0x6E, '?': 0x6F,
                 ':': 0x7A, '#': 0x7B, '@': 0x7C, "'": 0x7D, '=': 0x7E,
                 '"': 0x7F}


def _ebcdic(c: str) -> int:
    """EBCDIC (code page 037) of an ASCII character; others: a space"""
    if '0' <= c <= '9':
        return 0xF0 + ord(c) - ord('0')
    if 'A' <= c <= 'I':
        return 0xC1 + ord(c) - ord('A')
    if 'J' <= c <= 'R':
        return 0xD1 + ord(c) - ord('J')
    if 'S' <= c <= 'Z':
        return 0xE2 + ord(c) - ord('S')
    return _EBCDIC_PUNCT.get(c, 0x40)


def _centi(v) -> int:
    """Value times 100, rounded, as an int32 (coordinates with scalar -100)"""
    c = math.floor(float(v) * 100.0 + 0.5)
    return int(max(-2147483648.0, min(2147483647.0, c)))


@dataclass
class SegyTrace:
    inline_no: int = 1
    crossline_no: int = 1
    x: float = 0.0  # world coordinates (m)
    y: float = 0.0
    elevation: float = 0.0  # surface elevation (m)
    samples: np.ndarray = field(
        default_factory=lambda: np.zeros(0, np.float32))


class SeismicFileError(Exception):
    pass


def write_segy(path, text, dt, traces):
    """Write a SEG-Y file; text: up to 40 lines of the textual header (each
    cut to 76 characters, upper case); dt in ms. All traces must have the
    same number of samples (at most 65535; dt at most 65 ms). Raises
    SeismicFileError."""
    ns = len(traces[0].samples) if traces else 0
    x = float(dt) * 1000.0
    dtus = int(math.floor(x + 0.5)) if x >= 0 else -int(math.floor(-x + 0.5))
    if ns > 65535 or dtus < 1 or dtus > 65535:
        raise SeismicFileError(f"'{path}': SEG-Y holds at most 65535 samples "
                               'of at most 65 ms')
    for t in traces:
        if len(t.samples) != ns:
            raise SeismicFileError(f"'{path}': traces of different lengths")
    head = bytearray([0x40] * 3200)
    for line in range(40):
        s = 'C%2d ' % (line + 1)
        if line < len(text):
            s += text[line][:76]
        for i, c in enumerate(s[:80]):
            if 'a' <= c <= 'z':
                c = c.upper()
            head[line * 80 + i] = _ebcdic(c)
    b = bytearray(400)

    def p16(buf, at, v):
        struct.pack_into('>h', buf, at, ((int(v) + 0x8000) & 0xFFFF) - 0x8000)

    def p32(buf, at, v):
        struct.pack_into('>i', buf, at, int(v))

    p32(b, 4, 1)  # line number
    p32(b, 8, 1)  # reel number
    p16(b, 12, 1)  # traces per ensemble
    p16(b, 16, dtus)
    p16(b, 18, dtus)
    p16(b, 20, ns)
    p16(b, 22, ns)
    p16(b, 24, 5)  # IEEE float
    p16(b, 26, 1)  # ensemble fold
    p16(b, 28, 4)  # horizontally stacked
    p16(b, 54, 1)  # metres
    p16(b, 300, 0x0100)  # revision 1.0
    p16(b, 302, 1)  # fixed trace length
    p16(b, 304, 0)  # no extended textual headers
    try:
        with open(path, 'wb') as f:
            f.write(head)
            f.write(b)
            for k, t in enumerate(traces):
                h = bytearray(240)
                p32(h, 0, k + 1)
                p32(h, 4, k + 1)
                p32(h, 8, t.inline_no)
                p32(h, 12, t.crossline_no)
                p32(h, 20, k + 1)
                p32(h, 24, 1)
                p16(h, 28, 1)
                p16(h, 34, 1)
                p32(h, 40, _centi(t.elevation))
                p32(h, 44, _centi(t.elevation))
                p16(h, 68, -100)
                p16(h, 70, -100)
                p32(h, 72, _centi(t.x))
                p32(h, 76, _centi(t.y))
                p32(h, 80, _centi(t.x))
                p32(h, 84, _centi(t.y))
                p16(h, 88, 1)
                p16(h, 114, ns)
                p16(h, 116, dtus)
                p32(h, 180, _centi(t.x))
                p32(h, 184, _centi(t.y))
                p32(h, 188, t.inline_no)
                p32(h, 192, t.crossline_no)
                f.write(h)
                f.write(np.asarray(t.samples, '>f4').tobytes())
    except OSError:
        raise SeismicFileError(f"cannot write '{path}'")


@dataclass
class LasCurve:
    mnemonic: str
    unit: str
    description: str
    values: list = field(default_factory=list)  # NaN: the null value


@dataclass
class LasParam:
    """A value of the ~Well section after the standard ones"""
    mnemonic: str
    unit: str
    value: float
    description: str


def write_las(path, well, x, y, step, params, curves):
    """Write a LAS 2.0 file; curves[0] is the depth index (equal steps of
    step metres). Raises SeismicFileError."""
    if not curves:
        raise SeismicFileError(f"cannot write '{path}'")
    depth = curves[0].values
    n = len(depth)
    out = ['~VERSION INFORMATION']

    def line(fmt, *a):
        out.append(fmt % a)

    line(' %-5s.%-9s %-24s: %s', 'VERS', '', '2.0',
         'CWLS LOG ASCII STANDARD - VERSION 2.0')
    line(' %-5s.%-9s %-24s: %s', 'WRAP', '', 'NO', 'ONE LINE PER DEPTH STEP')
    out.append('~WELL INFORMATION')
    line(' %-5s.%-9s %-24.4f: %s', 'STRT', 'M', depth[0] if n else 0.0,
         'START DEPTH')
    line(' %-5s.%-9s %-24.4f: %s', 'STOP', 'M', depth[-1] if n else 0.0,
         'STOP DEPTH')
    line(' %-5s.%-9s %-24.4f: %s', 'STEP', 'M', float(step), 'STEP')
    line(' %-5s.%-9s %-24s: %s', 'NULL', '', '-999.25', 'NULL VALUE')
    line(' %-5s.%-9s %-24s: %s', 'WELL', '', well, 'WELL')
    line(' %-5s.%-9s %-24.2f: %s', 'X', 'M', float(x), 'X (WORLD)')
    line(' %-5s.%-9s %-24.2f: %s', 'Y', 'M', float(y), 'Y (WORLD)')
    for p in params:
        line(' %-5s.%-9s %-24.4f: %s', p.mnemonic, p.unit, float(p.value),
             p.description)
    out.append('~CURVE INFORMATION')
    for c in curves:
        line(' %-8s.%-9s %-21s: %s', c.mnemonic, c.unit, '', c.description)
    out.append('~ASCII')
    for i in range(n):
        row = []
        for c in curves:
            v = float(c.values[i]) if i < len(c.values) else math.nan
            if not math.isfinite(v):
                v = -999.25
            row.append(' %14.4f' % v)
        out.append(''.join(row))
    try:
        with open(path, 'w', newline='\n') as f:
            f.write('\n'.join(out) + '\n')
    except OSError:
        raise SeismicFileError(f"cannot write '{path}'")
