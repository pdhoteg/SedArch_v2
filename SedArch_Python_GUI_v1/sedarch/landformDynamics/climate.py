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
"""Rain of landformDynamics: the rain (m/a) on every node at a time.

- `rain`: one value for the whole land;
- `[[landformDynamics.rain_period]]`: periods from `start` to `end` (ka)
  with their own `rate` or `map`; where several hold, the last in the
  file is used; outside all of them, `rain`;
- `rain_per_km`: rain grows (or, below 0, falls) linearly with the height
  above sea level, by that many m/a per km; never below 0;
- `[landformDynamics.orographic]`: the linear model of orographic
  precipitation of Smith and Barstad (2004, J. Atmos. Sci. 61, 1377-1391):
  the rain of a steady moist wind over the land surface h,

      P^(k, l) = Cw i s h^ / ((1 - i m Hw)(1 + i s tc)(1 + i s tf))

  (their eq. 49), s = U k + V l, m the vertical wavenumber of their eq. 12
  (the root that decays or radiates upward), Cw the uplift sensitivity,
  Hw the moisture scale height, tc and tf the condensation and fallout
  times. It is added to the rain of the time (`rain` or a period) times
  `wet_share`, the share of the time this wind blows, and the sum is cut
  at 0 (their eq. 40). The grid is surrounded by ground that falls
  smoothly to sea level, so the transform does not wrap around.

The rain also sets the erodibility when `rain_exponent` is above 0:
K' = K P^rain_exponent (P in m/a), as erodibility grows with mean rain
(Ferrier, Huppert and Perron 2013, Nature 496, 206-209).
"""

from __future__ import annotations

import numpy as np

SECONDS_PER_YEAR = 365.25 * 86400.0
WATER_DENSITY = 1000.0  # kg/m3


def varies(st):
    """True when the rain is not one value for the whole run"""
    return bool(st.rain_periods or st.rain_per_km != 0.0
                or getattr(st, 'orographic', None) is not None)


def rain_at(st, tka, nx, ny):
    """Rain (m/a) of the period that holds at tka (ka), or `rain`: a float,
    or an (n,) array in column order for a map"""
    rain = float(st.rain)
    for p in st.rain_periods:
        if p.start <= tka < p.end:
            rain = (np.asarray(p.map, np.float64).ravel(order='F')
                    if p.map is not None else float(p.rate))
    return rain


def rain_field(st, tka, z, sea, nx, ny, cs=1.0):
    """Rain (m/a) on every node (n,), column order; z the surface (n,),
    cs the cell side (m)"""
    n = nx * ny
    rain = rain_at(st, tka, nx, ny)
    r = np.full(n, rain) if np.isscalar(rain) else rain.copy()
    o = getattr(st, 'orographic', None)
    if o is not None:
        h = np.maximum(z - sea, 0.0).reshape((nx, ny), order='F')
        storm = orographic_rain(h, cs, o)
        r = np.maximum(r + float(o.wet_share) * storm.ravel(order='F'), 0.0)
    if st.rain_per_km != 0.0:
        h = np.maximum(z - sea, 0.0)
        r = np.maximum(r + float(st.rain_per_km) * h * 1.0e-3, 0.0)
    return r


def erodibility_field(k, exponent, rain):
    """Erodibility (n,) of the nodes: k, or k rain^exponent"""
    if exponent == 0.0:
        return np.full(rain.size, float(k))
    return float(k) * np.power(rain, float(exponent))


def wind_vector(speed, azimuth):
    """(U, V) m/s of a wind from `azimuth` (degrees clockwise from north);
    x to the east (first grid index), y to the north"""
    az = np.radians(float(azimuth))
    return -float(speed) * np.sin(az), -float(speed) * np.cos(az)


def transfer(h, cs, u, v, o, hydrostatic=False):
    """Orographic rain (m/a, uncut) of the periodic surface h (nx, ny), m,
    by eq. 49 of Smith and Barstad (2004); hydrostatic: m of their eq. 13
    in place of eq. 12"""
    nx, ny = h.shape
    k = 2.0 * np.pi * np.fft.fftfreq(nx, cs)[:, None]
    lw = 2.0 * np.pi * np.fft.fftfreq(ny, cs)[None, :]
    sig = u * k + v * lw
    kk = k * k + lw * lw
    nn = float(o.buoyancy_frequency) ** 2
    s2 = sig * sig
    with np.errstate(divide='ignore', invalid='ignore'):
        if hydrostatic:
            m = np.sign(sig) * np.sqrt(nn / s2 * kk) + 0j
        else:
            q = (nn - s2) / s2 * kk
            m = np.where(q >= 0.0, np.sign(sig) * np.sqrt(np.abs(q)),
                         1j * np.sqrt(np.abs(q)))
        p = (float(o.uplift_sensitivity) * 1j * sig * np.fft.fft2(h)
             / ((1.0 - 1j * m * float(o.moisture_scale_height))
                * (1.0 + 1j * sig * float(o.condensation_time))
                * (1.0 + 1j * sig * float(o.fallout_time))))
    p[sig == 0.0] = 0.0
    rate = np.real(np.fft.ifft2(p))  # kg/m2/s
    return rate * SECONDS_PER_YEAR / WATER_DENSITY


def orographic_rain(h, cs, o):
    """Orographic rain (m/a, uncut, may be below 0) of the land heights h
    (nx, ny) above sea level, with the wind of o"""
    nx, ny = h.shape
    px, py = max(nx, 8), max(ny, 8)  # pad on each side
    g = np.pad(np.asarray(h, np.float64), ((px, px), (py, py)), mode='edge')
    wx = np.ones(nx + 2 * px)
    wx[:px] = 0.5 * (1.0 - np.cos(np.pi * np.arange(px) / px))
    wx[px + nx:] = wx[:px][::-1]
    wy = np.ones(ny + 2 * py)
    wy[:py] = 0.5 * (1.0 - np.cos(np.pi * np.arange(py) / py))
    wy[py + ny:] = wy[:py][::-1]
    g *= wx[:, None] * wy[None, :]
    u, v = wind_vector(o.wind_speed, o.wind_azimuth)
    return transfer(g, cs, u, v, o)[px:px + nx, py:py + ny]
