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
"""Checks of sedarch.highEnergyEvents against published values.

  python3 validation/high_energy_benchmarks.py

Boulders
  1  Nandasena, Paris and Tanaka (2011), Marine Geology 281, 70-84,
     doi:10.1016/j.margeo.2011.02.005, Appendix A: revised minimum flow
     speed of 244 boulders (376 values; rolling equation for submerged and
     subaerial boulders, lifting equation for joint-bounded blocks), water
     density 1020 kg/m3, Cd 1.95, Cl 0.178. Inputs and results are printed to
     1 decimal, so a difference of up to 0.15 m/s is rounding.
  2  Nott (2003), Earth and Planetary Science Letters 210, 269-276,
     doi:10.1016/S0012-821X(03)00104-3, Table 1 (Exmouth beach rock): the
     submerged tsunami heights (water density 1020 kg/m3, as the caption
     says) and joint-bounded ones (these fit 1000 kg/m3). The subaerial
     column is not checked: it fits neither the printed equation (25) nor
     (27), and its last row (0.9 m) is above the submerged value.
Sand sheets
  3  Jaffe and Gelfenbaum (2007), Sedimentary Geology 200, 347-361,
     doi:10.1016/j.sedgeo.2007.01.013, base case (10 cm sheet of 0.15 mm sand,
     5 m deep flow): speed 9.1 m/s (laboratory eddy viscosity), 7.8 m/s
     (linear), roughness 2.17e-5 m; and the changes of speed they give for
     changes of the inputs (their section 4; the resuspension changes are
     from 1e-4).
  4  Moore, McAdoo and Ruffman (2007), Sedimentary Geology 200, 336-346,
     doi:10.1016/j.sedgeo.2007.01.012: shear velocity 10.8-12.5 cm/s moves the
     largest clast (1.5 cm, 2770 kg/m3) at Shields 0.045-0.06. Their flow,
     depth 2.5-2.8 m, speed 1.9-2.2 m/s, Froude 0.37-0.44: the reach (about
     190 m) and D84 (about 2 cm) are only in their figures, so here they are
     the values that fit, and the check is that one reach gives all three
     ranges over the shear velocity range, the deeper flow being the slower.
     (Their remark that doubling the reach doubles the depth and adds 5% to
     the speed is approximate: depth times speed exactly doubles; here the
     depth grows 1.84 times and the speed 9%.)
Coastal boulders, field case
  5  May, Engel, Brill, Cuadra, Lagmay, Santiago, Suarez, Reyes and Brückner
     (2015), Earth Surface Dynamics 3, 543-558,
     doi:10.5194/esurf-3-543-2015, Eastern Samar (Typhoon Haiyan 2013):
     Table 2 axes and drag coefficients, limestone 2400 kg/m3, sea water
     1020 kg/m3, Cl 0.178, friction 0.7 (their case 1); the minimum
     sliding and overturning speeds in their text and Fig. 7, and more than
     16 m/s to lift the joint-bounded ESA 5.
"""

from __future__ import annotations

import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))

import numpy as np  # noqa: E402

from sedarch.core.strata import Strata  # noqa: E402
from sedarch.highEnergyEvents import advection, boulders, sandsheet  # noqa
from sedarch.highEnergyEvents import coastal, floods  # noqa: E402
from sedarch.highEnergyEvents.settings import EventSettings  # noqa: E402

RESULTS = []
VALUES = []      # check, item, published, module, unit
BOULDERS = []    # Nandasena 2011 Appendix A: boulder, setting, pub., module
OUT = os.path.join(HERE, 'output')


def value(check_name, item, published, module, unit='m/s'):
    VALUES.append((check_name, item, published, module, unit))


def check(name, ok, detail):
    RESULTS.append(ok)
    print(f"{'PASS' if ok else 'FAIL'}  {name}: {detail}")


def nandasena():
    k = boulders.BoulderCoefficients(water_density=1020.0)
    path = os.path.join(HERE, 'data', 'nandasena2011_appendix_a.csv')
    with open(path) as f:
        rows = list(csv.DictReader(l for l in f if not l.startswith('#')))
    errs = []
    for r in rows:
        a, b, c = float(r['a']), float(r['b']), float(r['c'])
        rho = float(r['density']) * 1000.0
        for key, setting in (('speed_submerged', 'submerged'),
                             ('speed_joint_bounded', 'joint_bounded')):
            if r[key] == '':
                continue
            t = boulders.threshold(
                boulders.Boulder(r['boulder'], a, b, c, rho, setting), k)
            u = t.rolling if setting == 'submerged' else t.lifting
            errs.append(abs(u - float(r[key])))
            BOULDERS.append((r['boulder'], setting, float(r[key]), u))
    within = sum(e <= 0.05 for e in errs)
    check('Nandasena 2011 Appendix A', len(rows) == 244 and max(errs) <= 0.15,
          f'{len(rows)} boulders, {len(errs)} speeds, largest difference '
          f'{max(errs):.3f} m/s, {within} within 0.05 m/s')


def nott():
    # a, b, c, tsunami submerged, tsunami joint bounded (m)
    table = [(3.0, 2.1, 0.7, 1.4, 4.6), (2.4, 1.8, 0.7, 1.0, 3.7),
             (2.8, 1.8, 0.6, 1.2, 4.3), (2.2, 1.5, 0.5, 1.0, 3.4),
             (2.0, 1.2, 0.7, 0.5, 3.1)]
    worst = 0.0
    for a, b, c, hsm, hjb in table:
        for setting, h, rw in (('submerged', hsm, 1020.0),
                               ('joint_bounded', hjb, 1000.0)):
            k = boulders.BoulderCoefficients(water_density=rw, drag=2.0)
            u = boulders.threshold(
                boulders.Boulder('', a, b, c, 2100.0, setting), k).nott
            worst = max(worst, abs(boulders.nott_wave_heights(u)[0] - h))
    check('Nott 2003 Table 1', worst <= 0.065,
          f'largest difference {worst:.3f} m (printed to 0.1 m)')


def jaffe():
    s = sandsheet.SheetSettings()

    def speed(depth=5.0, d=0.15e-3, t=0.10, g0=1.4e-4, eddy='laboratory'):
        s2 = sandsheet.SheetSettings(resuspension_coefficient=g0,
                                     eddy_profile=eddy)
        return sandsheet.invert_sheet(t, depth, [d], [1.0], s2)

    r = speed()
    lin = speed(eddy='linear')
    value('Jaffe 2007 base case', 'laboratory eddy viscosity', 9.1, r.speed)
    value('Jaffe 2007 base case', 'linear eddy viscosity', 7.8, lin.speed)
    check('Jaffe 2007 base case',
          abs(r.speed - 9.1) / 9.1 < 0.03 and abs(lin.speed - 7.8) / 7.8 < 0.03
          and abs(r.roughness - 2.17e-5) / 2.17e-5 < 0.03,
          f'speed {r.speed:.2f} (9.1), linear {lin.speed:.2f} (7.8) m/s, '
          f'roughness {r.roughness:.3g} (2.17e-5) m')
    b = r.speed
    b4 = speed(g0=1e-4).speed
    cases = [
        ('resuspension 1e-4 -> 1e-3', speed(g0=1e-3).speed / b4 - 1, -0.44,
         0.03),
        ('resuspension 1e-4 -> 1e-5', speed(g0=1e-5).speed / b4 - 1, 1.20,
         0.06),
        ('depth 15 -> 5 m', b / speed(depth=15).speed - 1, 0.22, 0.03),
        ('depth 2 -> 1 m', speed(depth=1).speed / speed(depth=2).speed - 1,
         0.23, 0.03),
        ('thickness +10%', speed(t=0.11).speed / b - 1, 0.03, 0.01),
        ('grain size +10%', speed(d=0.165e-3).speed / b - 1, 0.05, 0.015),
    ]
    for name, got, want, tol in cases:
        check(f'Jaffe 2007 {name}', abs(got - want) <= tol,
              f'{100 * got:+.1f}% ({100 * want:+.0f}%)')
    # A sheet of two classes: the inversion recovers the flow that made it
    d = [0.125e-3, 0.25e-3]
    fw = sandsheet.forward_sheet(4.0, d, [0.6, 0.4], speed=5.0, s=s)
    inv = sandsheet.invert_sheet(fw.thickness, 4.0, d, fw.sheet_shares, s)
    value('forward then inverse', 'two-class sheet at 5.0 m/s', 5.0,
          inv.speed)
    check('forward then inverse', abs(inv.speed - 5.0) < 0.01 and
          inv.converged, f'speed 5.0 -> sheet {100 * fw.thickness:.2f} cm '
          f'-> {inv.speed:.3f} m/s, bed shares '
          f'{inv.bed_shares.round(3).tolist()}')


def moore():
    lo = advection.largest_grain_shear_velocity(0.015, 0.045, 2770., 1000.)
    hi = advection.largest_grain_shear_velocity(0.015, 0.06, 2770., 1000.)
    check('Moore 2007 shear velocity',
          abs(lo - 0.108) < 0.001 and abs(hi - 0.125) < 0.001,
          f'{100 * lo:.1f}-{100 * hi:.1f} cm/s (10.8-12.5)')
    # Fine peak settling velocity 0.028 m/s from their Rouse numbers
    # (0.55-0.63 at 12.5-10.8 cm/s)
    slow = advection.depth_and_speed(lo, 0.02 / 30, 0.028, 190.0)
    fast = advection.depth_and_speed(hi, 0.02 / 30, 0.028, 190.0)
    value('Moore 2007 depth and speed', 'speed, Shields 0.045', 1.9,
          slow.speed)
    value('Moore 2007 depth and speed', 'speed, Shields 0.06', 2.2,
          fast.speed)
    ok = (2.4 <= fast.depth < slow.depth <= 2.85 and
          1.85 <= slow.speed < fast.speed <= 2.25 and
          0.36 <= slow.froude < fast.froude <= 0.46)
    check('Moore 2007 depth and speed', ok,
          f'depth {fast.depth:.2f}-{slow.depth:.2f} m (2.5-2.8), speed '
          f'{slow.speed:.2f}-{fast.speed:.2f} m/s (1.9-2.2), Froude '
          f'{slow.froude:.2f}-{fast.froude:.2f} (0.37-0.44)')


def _beach_event(froude, nx=80, cs=10.0):
    """One event on a beach (shoreface 1:60 to -15 m, land 1:150), uniform
    bed of 1, 0.5, 0.25, 0.125 mm; the sheet thickness and mean size along
    the middle row"""
    ny = 3
    x = (np.arange(nx) + 0.5) * cs
    z = np.maximum(np.where(x < 300, (x - 300) / 60, (x - 300) / 150), -15)
    top = np.repeat(z[:, None], ny, axis=1)
    d = np.array([1.0, 0.5, 0.25, 0.125])
    frac = np.array([0.15, 0.4, 0.3, 0.15])
    strata = Strata(nx, ny, frac)
    strata.open_layer()
    s = EventSettings(on=True, event_times=[0.0], shore_flow_depth=4.0,
                      froude_number=froude, inundation_distance=580.0,
                      source_depth=8.0, source_thickness=0.1)
    ws = coastal.settling_velocities(d, s, 1)
    ero, dep = np.zeros(top.shape), np.zeros(top.shape)
    coastal.run_event(top, strata, 0.0, s, cs, ws, ero, dep)
    th = dep[:, 1]
    lay = strata.store[np.arange(nx) + nx, 0].astype(float)
    mean = np.where(th > 0, (lay * d).sum(1) / np.maximum(lay.sum(1), 1e-30),
                    0.0)
    return th, mean


def coastal_inverse():
    """A sheet laid at Froude 0.9 is inverted for the Froude number (and so
    the speed) from its landward fining alone, by a search over Froude"""
    th, mean = _beach_event(0.9)
    wet = th > 1e-4

    def misfit(fr):
        _, m = _beach_event(fr)
        return float(np.sum((m[wet] - mean[wet]) ** 2))
    lo, hi = 0.3, 2.0
    for _ in range(40):          # golden-section search
        a = hi - 0.618 * (hi - lo)
        b = lo + 0.618 * (hi - lo)
        if misfit(a) < misfit(b):
            hi = b
        else:
            lo = a
    fr = 0.5 * (lo + hi)
    shore = 4.0 - 0.5 * 10.0 * 4.0 / 580.0
    check('coastal event forward then inverse', abs(fr - 0.9) < 0.01,
          f'Froude 0.9 -> sheet {100 * th.max():.1f} cm thinning to 0 over '
          f'{10 * wet.sum():.0f} m, fining {mean[wet][0]:.3f} -> '
          f'{mean[wet][-1]:.3f} mm -> Froude {fr:.3f}, shore speed '
          f'{fr * math.sqrt(9.81 * shore):.2f} m/s')


def outburst_floods():
    """Chamoli 2021 and South Lhonak 2023 (published hydraulics)"""
    # Pandey et al. 2022 (doi:10.1080/19475705.2021.2023661): section 89 m
    # above the Rishiganga dam, area 517.9 m2, hydraulic radius 7.8 m,
    # slope 0.059, n 0.04 -> 24.04 m/s, 12,448 m3/s
    r = 7.8
    u = r ** (2.0 / 3.0) * math.sqrt(0.059) / 0.04
    value('Pandey 2022 Chamoli Manning speed', 'speed', 24.04, u)
    value('Pandey 2022 Chamoli Manning speed', 'discharge', 12448.0,
          517.9 * u, 'm3/s')
    check('Pandey 2022 Chamoli Manning speed',
          abs(u / 24.04 - 1) < 0.01 and abs(517.9 * u / 12448 - 1) < 0.01,
          f'{u:.2f} m/s (24.04), {517.9 * u:.0f} m3/s (12448)')
    # Sattar et al. 2025 (doi:10.1126/science.ads2659): Chungthang peak
    # 5340 m3/s, 9 m deep, 9 m/s, Manning n 0.05; width Q / (h U); the
    # slope that fits is solved for and the depth and speed found again
    # from Q (a check of the solver, not of the paper)
    w = 5340.0 / 81.0
    rr = w * 9.0 / (w + 18.0)
    sl = (9.0 * 0.05 / rr ** (2.0 / 3.0)) ** 2
    h, u = floods.manning_depth(5340.0, w, sl, 0.05)
    value('Sattar 2025 Chungthang depth and speed', 'depth', 9.0, h, 'm')
    value('Sattar 2025 Chungthang depth and speed', 'speed', 9.0, u)
    check('Sattar 2025 Chungthang depth and speed', abs(h - 9) < 0.01 and
          abs(u - 9) < 0.01, f'width {w:.1f} m, slope {sl:.4f} -> '
          f'{h:.2f} m, {u:.2f} m/s (9, 9)')
    sattar_erosion()
    # Shugar et al. 2021 (doi:10.1126/science.abh4455): front speeds
    # 12-25 m/s carried boulders over 20 m. Speed to roll a 20 m cube
    # (Nandasena 2011, submerged) should lie in that range; Chamoli was a
    # debris flow, so this is rough only
    need = math.sqrt(20.0 * 2 * 1.65 * 9.81 / (1.95 + 0.178))
    value('Shugar 2021 Chamoli 20 m boulders',
          'rolling of a 20 m cube (front 12-25 m/s)', float('nan'), need)
    check('Shugar 2021 Chamoli 20 m boulders', 12 <= need <= 25,
          f'{need:.1f} m/s needed to roll a 20 m cube in water (front '
          f'12-25 m/s; a debris flow moves them at lower speed)')


# Sattar et al. 2025 (doi:10.1126/science.ads2659), table S3: erosion in
# the first 30 km below South Lhonak Lake, where no landslides were
# triggered, per 5 km reach (10^6 m3)
SATTAR_REACHES = (3.03, 1.79, 2.24, 4.28, 1.54, 3.56)


def sattar_erosion():
    """Example 63 (Engelund-Hansen capacity, 9 m deep and 9 m/s): erosion
    per metre of valley between the entry and the mouth (x 0.1-1.95 km),
    read from its result file, against the measured range"""
    from sedarch.io.result_file import read_result
    path = os.path.join(os.path.dirname(HERE), 'examples',
                        '63_outburst_flood_fan', 'output', 'result.gridb')
    per_m = [v * 1e6 / 5000.0 for v in SATTAR_REACHES]
    lo, hi = min(per_m), max(per_m)
    if not os.path.exists(path):
        check('Sattar 2025 valley erosion per metre', False,
              'run example 63 first')
        return
    r = read_result(path)
    cs = float(r.geometry['CELLSIDE'])
    d = (np.asarray(r.layers[1].surface, float) -
         np.asarray(r.layers[0].surface, float))
    col = np.where(d < 0, -d, 0.0).sum(axis=1) * cs   # m3 per m along x
    i0, i1 = int(100 // cs), int(1950 // cs)
    mean = float(col[i0:i1].mean())
    value('Sattar 2025 valley erosion per metre',
          f'example 63 mean (measured {lo:.0f}-{hi:.0f}, mean '
          f'{sum(per_m) / len(per_m):.0f})', sum(per_m) / len(per_m), mean,
          'm3/m')
    check('Sattar 2025 valley erosion per metre', lo <= mean <= hi,
          f'example 63: {mean:.0f} m3/m (range {col[i0:i1].min():.0f}-'
          f'{col[i0:i1].max():.0f}) against {lo:.0f}-{hi:.0f} m3/m measured '
          f'in the first 30 km (no landslides; there the discharge was up to '
          f'48500 m3/s, at Chungthang 5340 m3/s): order of magnitude only')


# May et al. 2015 (doi:10.5194/esurf-3-543-2015), Eastern Samar, Table 2
# and text: a, b, c (m), boulder drag coefficient, published speed (m/s)
# for case 1 (limestone 2400, sea water 1020 kg/m3, Cl 0.178, mu 0.7)
MAY_2015 = [
    ('ESA 1', (4.6, 2.3, 1.1), 2.1, 'rolling', 6.7),
    ('ESA 5', (4.0, 2.8, 1.7), 1.35, 'rolling', 8.2),
    ('ESA 7', (5.3, 3.0, 2.9), 0.85, 'sliding', 7.6),
    ('ESA 7', (5.3, 3.0, 2.9), 0.85, 'rolling', 8.9),
    ('ESA 9', (9.0, 4.5, 3.5), 1.4, 'sliding', 7.4),
    ('ESA 9', (9.0, 4.5, 3.5), 1.4, 'rolling', 9.55),  # Fig. 7 (text 9.6)
]


def may2015():
    worst, out = 0.0, []
    for name, axes, cd, mode, pub in MAY_2015:
        k = boulders.BoulderCoefficients(water_density=1020.0, drag=cd,
                                         lift=0.178, friction=0.7)
        t = boulders.threshold(boulders.Boulder(name, *axes, 2400.0), k)
        v = getattr(t, mode)
        worst = max(worst, abs(v - pub))
        value('May 2015 Eastern Samar boulder speeds', f'{name} {mode}', pub,
              v)
        out.append(f'{name} {mode} {v:.2f} ({pub})')
    check('May 2015 Eastern Samar boulder speeds', worst <= 0.1,
          '; '.join(out) + f'; largest difference {worst:.2f} m/s')
    # ESA 5 was quarried from the cliff edge: joint bounded, lift only;
    # May et al. give more than 16 m/s
    k = boulders.BoulderCoefficients(water_density=1020.0, drag=1.35,
                                     lift=0.178, friction=0.7)
    t = boulders.threshold(boulders.Boulder('ESA 5', 4.0, 2.8, 1.7, 2400.0,
                                            'joint_bounded'), k)
    value('May 2015 ESA 5 joint bounded', 'ESA 5 lifting (more than 16)',
          16.0, t.lifting)
    check('May 2015 ESA 5 joint bounded', abs(t.lifting - 16) <= 0.5,
          f'lifting {t.lifting:.2f} m/s (published: more than 16)')


def write():
    """the published and module values, in validation/output"""
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, 'high_energy_benchmarks.csv'), 'w',
              newline='') as f:
        w = csv.writer(f)
        w.writerow(['check', 'item', 'published', 'module', 'unit'])
        for c, i, p, m, u in VALUES:
            w.writerow([c, i, '' if math.isnan(p) else f'{p:g}', f'{round(m, 3):g}',
                        u])
    with open(os.path.join(OUT, 'nandasena2011_appendix_a.csv'), 'w',
              newline='') as f:
        w = csv.writer(f)
        w.writerow(['boulder', 'setting', 'published_m_s', 'module_m_s',
                    'equation'])
        for b, st, p, m in BOULDERS:
            w.writerow([b, st, f'{p:g}', f'{m:.3f}',
                        'rolling' if st == 'submerged' else 'lifting'])
    print(f'values written to {os.path.relpath(OUT)}')


def main():
    nandasena()
    nott()
    jaffe()
    moore()
    coastal_inverse()
    outburst_floods()
    may2015()
    print(f'{sum(RESULTS)}/{len(RESULTS)} passed')
    write()
    return 0 if all(RESULTS) else 1


if __name__ == '__main__':
    sys.exit(main())
