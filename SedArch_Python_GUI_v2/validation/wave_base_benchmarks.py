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
"""Tests of the wave base of [[dispersion]] (processes/wave_base.py).

    python3 validation/wave_base_benchmarks.py
"""

import os
import sys
from types import SimpleNamespace

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                '..'))
from sedarch.core.strata import Strata  # noqa: E402
from sedarch.numerics import REAL, SINGLE  # noqa: E402
from sedarch.processes.wave_base import (apply_wave_base,  # noqa: E402
                                         shore_distance)

TOL = 1e-3 if SINGLE else 1e-9
failed = []


def check(ok, text):
    print(('ok    ' if ok else 'FAIL  ') + text)
    if not ok:
        failed.append(text)


def shelf():
    """A shelf that falls from 10 m above the sea to 90 m below it, 100 m
    cells, with two layers"""
    nx, ny = 50, 8
    top = np.repeat(np.linspace(10.0, -90.0, nx)[:, None], ny, 1)
    top += 0.2 * np.sin(np.arange(ny))
    s = Strata(nx, ny, [1.0, 2.0, 1.0])
    for f in ([0.1, 0.3, 0.6], [0.6, 0.3, 0.1]):
        s.open_layer()
        s.lay(np.broadcast_to(np.array(f, REAL) * REAL(5), (nx, ny, 3)))
    s.open_layer()
    return top.astype(REAL), s


def group(base, rate=0.0, length=0.0):
    return [SimpleNamespace(wave_base=base, wave_erosion_rate=rate,
                            shoreface_length=length)]


def main():
    top0, s0 = shelf()
    sea = 0.0
    wet = top0 < sea
    for base, rate, length in ((20, 0, 0), (20, 1.5, 0), (15, 0, 1000)):
        top, s = top0.copy(), s0.copy()
        apply_wave_base(top, s, 100.0, sea, 2.0, group(base, rate, length))
        name = f'base {base} m, rate {rate} m/ka, shoreface {length} m'
        dz = top.astype(float) - top0
        depth = np.full(top.shape, float(base))
        if length:
            d = shore_distance(top0.astype(float), sea, 100.0)
            depth *= np.minimum(1.0, d / length) ** (2 / 3)
        check(np.abs(dz[~wet]).max() == 0, f'{name}: land stays as it is')
        above = wet & (top0 > sea - depth)
        want = np.maximum(sea - depth - top0, -2.0 * rate if rate else -1e9)
        check(np.abs(dz - want)[above].max() < TOL,
              f'{name}: the floor above it is cut to it or by the rate')
        check((top - (sea - depth))[wet & ~above].max() < TOL,
              f'{name}: nothing is laid above it')
        check(abs(dz.sum()) < TOL and -dz.min() > 1,
              f'{name}: the volume is kept ({-dz[dz < 0].sum():.1f} m moved)')
        bed = s.thickness().astype(float) - s0.thickness()
        # Below the layers the basement is cut: it is not in the layers
        check((bed - dz).min() > -TOL and
              np.abs((bed - dz)[dz > -10]).max() < TOL,
              f'{name}: the layers follow the surface')
    top, s = top0.copy(), s0.copy()
    apply_wave_base(top, s, 100.0, sea, 2.0, group(0))
    check(np.array_equal(top, top0) and np.array_equal(s.layers, s0.layers),
          'no wave base: nothing changes')
    print(f'{len(failed)} failed')
    return 1 if failed else 0


if __name__ == '__main__':
    sys.exit(main())
