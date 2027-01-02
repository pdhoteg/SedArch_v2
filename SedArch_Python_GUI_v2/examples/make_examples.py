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
"""Build the example runs in examples/<name>/.

    python examples/make_examples.py            # all examples
    python examples/make_examples.py name ...   # selected examples
    python examples/make_examples.py --truth
        # observations of delta_calibration (a run with known values)

Each example folder gets run.toml, maps/*.grid, curves/*.toml and NOTE.md.
Most examples use the same grid: 160 x 100 nodes, 100 m cells (16 x 10 km),
x west to east, y south to north. Unless stated, land is in the west and the
basin in the east. Run from the SedArch_Python_GUI_v2 folder:

    python -m sedarch examples/<name>/run.toml
"""

from __future__ import annotations

import os
import re
import sys

import math
import numpy as np

# River sediment supply. The source rows of the examples below are written
# as they were for the old river code, which added each rate (m3/s) x
# 3.1e6 s to the river every step, whatever the step length. The present
# code reads a long-term mean rate, so build() converts the sediment
# columns of each [[channel]] (not those of turbidity currents, whose rates
# are those during an event) and the ensemble ranges of those columns:
# mean rate = old value x 3.1e6 / (step_duration in s). The same functions
# converted the run files on 22 Dec 2026.
OLD_SECONDS = 3.1e6  # s: what the old rule added per step, x the rate
SECONDS_PER_KA = 1000 * 365.25 * 86400
NOTE = ('# sediment: long-term mean rate (converted 22 Dec 2026 from the old '
        'per-step rule: \u00d7 3.1e6 s / step)')
MEASURED = '# sediment: long-term mean rate (pores included), from'  # rates as
# they are, not of the old rule: a [[channel]] with this line is left alone
STALE = '# (the sediment rates are the volume of one step / 3.1e6 s, see make_case)'


def _step_seconds(text):
    m = re.findall(r'^step_duration\s*=\s*([-+0-9.eE]+)', text, re.M)
    if len(m) != 1:
        raise ValueError(f'{len(m)} step_duration keys')
    return float(m[0]) * SECONDS_PER_KA


def _mean_rates(text):
    """(converted text, [(channel number, kind)]) kind: 'converted',
    'turbidity' (event_period / event_duration: left as it is), 'done'
    (already converted, or measured mean rates)"""
    factor = OLD_SECONDS / _step_seconds(text)
    lines = text.split('\n')
    out, report, k, i = [], [], 0, 0
    while i < len(lines):
        if not lines[i].startswith('[[channel]]'):
            out.append(lines[i])
            i += 1
            continue
        j = i + 1
        while j < len(lines) and not lines[j].startswith('['):
            j += 1
        block = lines[i:j]
        k += 1
        if any(re.match(r'event_(period|duration)\s*=', x) for x in block):
            report.append((k, 'turbidity'))
            out += block
        elif NOTE in block or any(x.startswith(MEASURED) for x in block):
            report.append((k, 'done'))
            out += block
        else:
            report.append((k, 'converted'))
            rows = False
            for x in block:
                if x == STALE:
                    continue  # replaced by NOTE above sources
                if x.startswith('sources = ['):
                    out.append(NOTE)
                    out.append(x)
                    rows = True
                    continue
                if rows and x.startswith(']'):
                    rows = False
                if rows:
                    m = re.match(r'^(\s*)\[([^\]]*)\](.*)$', x)
                    if not m:
                        raise ValueError(f'source row not understood: {x!r}')
                    v = [s.strip() for s in m.group(2).split(',')]
                    v = v[:3] + [f'{float(s) * factor:g}' for s in v[3:]]
                    x = f'{m.group(1)}[{", ".join(v)}]{m.group(3)}'
                out.append(x)
        i = j
    return '\n'.join(out), report


def _mean_rate_ensemble(text, run_text):
    """Parameters of ensemble text whose key is a sediment column of a
    channel source (channel[k].sources[r][c], c of 4 or more): min, max and
    start converted with the run's step"""
    factor = OLD_SECONDS / _step_seconds(run_text)
    out, sed, n = [], False, 0
    for x in text.split('\n'):
        if x.startswith('['):
            sed = False
        m = re.match(r'key = "channel\[\d+\]\.sources\[\d+\]\[(\d+)\]"', x)
        if m:
            sed = int(m.group(1)) >= 4
        m = re.match(r'^(min|max|start) = ([-+0-9.eE]+)(.*)$', x)
        if sed and m:
            x = f'{m.group(1)} = {float(m.group(2)) * factor:g}{m.group(3)}'
            n += 1
        out.append(x)
    return '\n'.join(out), n


NX, NY, CS = 160, 100, 100.0
HERE = os.path.dirname(os.path.abspath(__file__))
X = (np.arange(NX) * CS)[:, None] * np.ones((1, NY))   # (nx, ny), m
Y = np.ones((NX, 1)) * (np.arange(NY) * CS)[None, :]
XK, YK = X / 1000.0, Y / 1000.0                          # km

CLASTIC = [2.0, 0.25, 0.02]          # gravel, sand, mud (mm)
MIXED = [2.0, 0.25, 0.02, 1.0]       # + carbonate grains grown in place
PELAGIC = [0.25, 0.004, 0.03]        # sand, clay, carbonate ooze (forams)

# Dispersion multiplier vs elevation above sea level: strongest in the
# surf zone, weak on land and in deep water
DISP_LEVEL = [[-200, 0.5], [-60, 1.0], [-30, 2.0], [-15, 4.0], [-5, 8.0],
              [0, 10.0], [5, 2.0], [20, 1.0], [100, 1.5], [400, 3.0]]
# Carbonate factory: photic zone, best in the top 10 m, nothing above sea
CARB_LEVEL = [[-80, 0.0], [-50, 0.05], [-30, 0.2], [-15, 0.6], [-8, 1.0],
              [-2, 1.0], [0, 0.0]]
# Reef growth vs wave energy: needs agitated water
CARB_ENERGY = [[0, 0.1], [100, 0.2], [250, 0.6], [400, 1.0]]


# ---------------------------------------------------------------- helpers

def smooth(a, passes):
    for _ in range(passes):
        p = np.pad(a, 1, mode='edge')
        a = (p[:-2, 1:-1] + p[2:, 1:-1] + p[1:-1, :-2] + p[1:-1, 2:]
             + 4 * p[1:-1, 1:-1]) / 8.0
    return a


def noise(amp, seed, passes=8):
    """Smooth random relief, standard deviation amp (m)"""
    r = smooth(np.random.default_rng(seed).standard_normal((NX, NY)), passes)
    return r / r.std() * amp


def profile(xs_km, zs, along=None):
    """Elevation interpolated along x (or another coordinate in km)"""
    return np.interp(XK if along is None else along, xs_km, zs)


def gauss(x0, y0, r, amp=1.0):
    return amp * np.exp(-(((XK - x0) ** 2 + (YK - y0) ** 2) / (r * r)))


def valley(y0, depth, width, x0=-1.0, x1=99.0, taper=1.0):
    """Channel-shaped low along x between x0 and x1 (km)"""
    w = np.exp(-((YK - y0) / width) ** 2)
    on = np.clip(np.minimum(XK - x0, x1 - XK) / taper, 0, 1)
    return -depth * w * on


def write_grid(path, name, z, cs=None):
    """A map; cs: cell side of an example on its own grid (None: the common
    160 x 100 grid of 100 m cells)"""
    z = np.asarray(z, float)
    if cs is None:
        assert z.shape == (NX, NY), z.shape
    nx, ny = z.shape
    with open(path, 'w') as f:
        f.write(f'NX = {nx}\nNY = {ny}\nCELLSIDE = {cs or CS:g}\n'
                f'{name} =\n')
        for iy in range(ny):
            f.write(' '.join(f'{v:.2f}' for v in z[:, iy]) + '\n')


def fmt_rows(rows, indent='  '):
    out = []
    for r in rows:
        out.append(indent + '[' + ', '.join(f'{v:g}' for v in r) + '],')
    return '\n'.join(out)


def write_curve(path, rows, comment):
    with open(path, 'w') as f:
        f.write(f'# {comment}\ncurve = [\n{fmt_rows(rows)}\n]\n')


def sine_sealevel(t_end, dt, base, amp, period, trend=0.0, phase=0.0):
    t = np.arange(0, t_end + dt / 2, dt)
    z = base + trend * t + amp * np.sin(2 * np.pi * (t / period) + phase)
    return [[float(a), round(float(b), 2)] for a, b in zip(t, z)]


# ---------------------------------------------------------------- examples
#
# Each function returns a dict:
#   title, analog, check (what to compare with the analog), process (short
#   line), maps {file: (NAME, array)}, curves {file: (rows, comment)},
#   toml (body after the [grid] table; paths written as {D}/...)

EX = {}


def example(fn):
    EX[fn.__name__] = fn
    return fn


def _disp(factor, curve='disp_level'):
    return (f'[[dispersion]]\nfactor = {factor:g}  # m2/ka\n'
            f'level_curve = {{ include = "{{D}}/curves/{curve}.toml" }}\n')


def _drop_tables(body, heads):
    """body without the TOML tables whose header line starts with one of
    heads (with their sub-tables)"""
    out, skip = [], False
    for line in body.split('\n'):
        if line.startswith('['):
            skip = any(line.startswith(h) for h in heads)
        if not skip:
            out.append(line)
    return '\n'.join(out).replace('\n\n\n', '\n\n')


def _time(dt, n, sea, curve=None):
    s = (f'[time]\nstart = 0\nstep_duration = {dt:g}  # ka\n'
         f'step_count = {n}  # {dt * n:g} ka in all\nsealevel = {sea:g}  # m\n')
    if curve:
        s += f'sealevel_curve = {{ include = "{{D}}/curves/{curve}.toml" }}\n'
    else:
        s += f'sealevel_curve = [[0, {sea:g}]]  # constant\n'
    return s


def _sed(d, base):
    return (f'[sediments]\ndiameters = [{", ".join(f"{v:g}" for v in d)}]'
            f'  # mm\nbase_fractions = [{", ".join(f"{v:g}" for v in base)}]\n')


def _channel(sources, factor=1, period=None, duration=None,
             comment='', width=None, thickness=None):
    s = f'[[channel]]{"  # " + comment if comment else ""}\n'
    s += f'factor = {factor:g}\n'
    if period is not None:
        s += f'event_period = {period:g}  # ka\n'
        s += f'event_duration = {duration:g}  # s\n'
    if width is not None:
        s += f'source_width = {width:g}  # m\n'
    if thickness is not None:
        s += f'source_thickness = {thickness:g}  # m\n'
    s += ('sources = [  # x (m), y (m), water (m3/s), sediment of each type '
          '(m3/s)\n' + fmt_rows(sources) + '\n]\n')
    return s


def _wave(az, amp, period, factor=1.0, sed=None):
    s = f'[[wave]]\nfactor = {factor:g}\n'
    if sed is not None:
        s += f'sed_factor = {sed:g}  # waves move sediment\n'
    rows = [[a, amp, period] for a in (az if isinstance(az, list) else [az])]
    s += ('sources = [  # azimuth (deg), amplitude (m), period (s)\n' +
          fmt_rows(rows) + '\n]\n')
    return s


def _growth(factor, sed_id, energy=False, gmap=None):
    s = (f'[[growth]]\nfactor = {factor:g}  # m/ka\nsed_id = {sed_id}\n'
         'level_curve = { include = "{D}/curves/carb_level.toml" }\n')
    if energy:
        s += 'energy_curve = { include = "{D}/curves/carb_energy.toml" }\n'
    if gmap:
        s += f'map = "{{D}}/maps/{gmap}.grid"\n'
    return s


def _curves(*names):
    lib = {'disp_level': (DISP_LEVEL, 'dispersion multiplier vs elevation '
                          'above sea level (m)'),
           'carb_level': (CARB_LEVEL, 'carbonate growth multiplier vs '
                          'elevation above sea level (m)'),
           'carb_energy': (CARB_ENERGY, 'carbonate growth multiplier vs '
                           'wave energy')}
    return {n: lib[n] for n in names}


# 1 -------------------------------------------------------------- alluvial
@example
def scree_apron():
    z = profile([0, 2.0, 2.4, 16], [420, 170, 150, 90]) + noise(1.5, 1)
    for yc in (2.5, 5.2, 7.8):                       # three range-front canyons
        z += valley(yc, 25, 0.25, -1, 2.3, 0.4)
    # Jayko (2005), Table 3: y of the source (m), fan volume (m3), watershed
    # (m2) of S Badwater 2, 4 and 3
    fans = [(2500, 18477439, 5225226), (5200, 22303292, 6118007),
            (7800, 6447842, 3872495)]
    mix = [0.4, 0.4, 0.2]                             # ASSUMED
    rows = ''
    for y, volume, area in fans:
        # 1-in-50-year flood: cfs, square miles
        q = 760 * (area / 2.589988e6) ** 0.506 * 0.0283168
        rate = volume / (24 * SECONDS_PER_KA)
        rows += (f'  [2000, {y}, {q:.3g}, ' +
                 ', '.join(f'{rate * m:.4g}' for m in mix) + '],\n')
    share = 5 * 3600 / (0.05 * SECONDS_PER_KA)        # 5 h every 50 a
    return dict(
        title='Scree apron: coalescing alluvial fans at a range front',
        process='ephemeral floods from three canyons, no sea',
        analog='Three neighbouring fans south of Badwater on the Black '
               'Mountains front, Death Valley, California (Jayko 2005, '
               'Earth-Science Reviews 73, 271-289, '
               'doi:10.1016/j.earscirev.2005.04.009, Table 3: S Badwater 2, '
               '4 and 3)',
        check='Numbers of the run as given, at 100 ka; the first number '
              'of each three is the fan at y = 2.5 km, then 5.2 and 7.8 km. '
              'Distances are from the source, slopes and radii means and '
              'medians over directions within 30 degrees of straight out '
              'from the front.\n\n'
              '- Radius of the deposit of 1 m and more: 2.3, 2.2 and 1.95 '
              'km.\n'
              '- Slope in the first km 4.5, 4.9 and 2.3 % (2.6, 2.8 and 1.3 '
              'degrees), in the second 2.0, 2.2 and 1.0 %, in the third 0.6, '
              '0.7 and 0.6 %: concave, falling away from the apex.\n'
              '- Grain sizes 50, 1 and 0.05 mm: 69, 14 and 17 % of the '
              'deposit within 0.5 km of the sources, 9, 61 and 30 % beyond 2 '
              'km.\n'
              '- Thickness 59, 65 and 25 m at the sources, 18, 20 and 6 m 1 '
              'km out, 1.5 to 3 m 2 km out.\n'
              '- The fans merge: a deposit of 1 m and more joins the first '
              'and second since 36 ka and the second and third since 40 ka. '
              'At the end it is nowhere thinner than 11 m between the first '
              'two sources, 0.4 km out from the front, and than 7 m between '
              'the others, 0.6 km out.\n\n'
              '**Measured inputs.** Supply: the volumes of the three fans, '
              '18477439, 22303292 and 6447842 m3, over the 24 ka since which '
              'they grew (Jayko 2005, Table 3). Water: the 1-in-50-year '
              'flood of their watersheds of 5.2, 6.1 and 3.9 km2, Q = 760 '
              'A^0.506 (cfs, square miles; Gotvald et al. 2012, as given in '
              'doi:10.3133/sir20205082, eq. 2): 30.7, 33.2 and 26.4 m3/s. '
              'Size 50 mm: median of the late Pleistocene fan surfaces of '
              'northern Death Valley, 50 +- 5 mm, grains above 5 mm only '
              '(Brooke et al. 2018, doi:10.1029/2018JF004622).\n\n'
              '**Against nature.** The measured fans hold what came down in '
              'some 24 ka; the run goes on at that rate for 100 ka and holds '
              'about four times as much. At 24 ka its fans are 1.4, 1.3 and '
              '0.9 km in radius, 40, 42 and 16 m thick at the sources, 3.9, '
              '4.2 and 2.0 % steep in the first km, and not yet merged. Small '
              'fans of Death Valley are much steeper: the means in the table '
              'of Volker et al. (2007, doi:10.1016/j.geomorph.2006.10.008) '
              'are 5.7 and 15 degrees (10 and 27 %), 2 to 12 times the first '
              'km here. The run shows the form, the fining and the merging, '
              'not the slope. The source is a fixed point, so each cone also '
              'builds back towards the mountain and leaves ground 4 to 15 m '
              'lower than the source behind it, which a real canyon mouth '
              'does not have.\n\n'
              '**Assumed.** One 1-in-50-year flood of 5 h every 50 a (5 h is '
              'the length of the rain of one storm elsewhere in Death '
              'Valley), the sizes 1 and 0.05 mm, the shares 0.4, 0.4 and 0.2 '
              'of the supply, the grains of the older ground, and the same '
              'supply for 100 ka. The volumes are upper limits. The supply '
              'in flood is some 660 to 2000 times what the river law gives '
              'for the river it would shape itself (the log says so), and its '
              'mean grain, 25.5 mm, lies just outside the rivers measured for '
              'that law.\n\n'
              '**Other floods.** The same supply with the 1-in-25-year flood '
              '(403 A^0.506: 16.3, 17.6 and 14 m3/s, flood_share 2.28e-5) and '
              'the 1-in-100-year flood (1350 A^0.506: 54.5, 59.1 and 46.9 '
              'm3/s, 5.7e-6), 5 h each, changes little: slope in the first km '
              '4.4, 4.7 and 2.3 % and 4.9, 5.3 and 2.5 %; thickness at the '
              'second source 63 and 68 m; radius within 0.2 km; grain shares '
              'near the sources and beyond 2 km within 4 points; all three '
              'merged since 38 and 40 ka.',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves=_curves('disp_level'),
        toml='[sediments]\n'
        '# 50 mm: median of the late Pleistocene fan surfaces of northern '
        'Death Valley, 50 +- 5 mm,\n'
        '# grains above 5 mm only (Brooke et al. 2018, '
        'doi:10.1029/2018JF004622, section 4.2);\n'
        '# 1 and 0.05 mm: ASSUMED\n'
        'diameters = [50, 1, 0.05]  # mm\n'
        'base_fractions = [0.3, 0.4, 0.3]  # ASSUMED\n' +
        _time(2, 50, -500).replace(
            '100 ka in all', '100 ka in all; the measured fans grew in some '
            '24 ka, that the supply held for 100 ka is ASSUMED') +
        _disp(0.05) +
        '[[channel]]  # flash floods\nfactor = 1\n'
        '# one 1-in-50-year flood of 5 h every 50 a: ASSUMED (5 h: length of '
        'the rain of the storm of\n'
        "# October 2015 at Scotty's Castle, doi:10.3133/sir20205082, not of "
        'a flood measured here)\n'
        f'flood_share = {share:.3g}\n'
        '# water: 1-in-50-year flood of each watershed, Q = 760 A^0.506 '
        '(cfs, square miles; Gotvald et al.\n'
        '# 2012, as given in doi:10.3133/sir20205082, eq. 2)\n' + MEASURED +
        ' the fan volumes of Jayko (2005,\n'
        '# Table 3), 18477439, 22303292 and 6447842 m3, over 24 ka: upper '
        'limits (built since about 24 ka);\n'
        '# shares of the sizes 0.4, 0.4, 0.2: ASSUMED\n'
        'sources = [  # x (m), y (m), water (m3/s), sediment of each type '
        '(m3/s)\n' + rows + ']\n')


@example
def braided_gravel_sheet():
    z = profile([0, 16], [70, 6]) + noise(0.6, 2, 4)   # 0.4 % slope
    year = SECONDS_PER_KA / 1000
    bed = 260000 / year                         # m3/s
    mud = 3.1e9 / (2650 * (1 - 0.4)) / year     # 3.1 Mt/a, pores included
    row = (f'  [100, 5000, 1520, {bed * 0.7:.4g}, {bed * 0.3:.4g}, '
           f'{mud:.4g}],\n')
    return dict(
        title='Braided gravel sheet: a high-load river on a steep plain',
        process='one gravel river, strong lateral reworking',
        analog='The Waimakariri River on the Canterbury Plains, New Zealand '
               '(Hudson 2005, Environment Canterbury Report R05/15; Hicks et '
               'al. 2002, IAHS Publ. 276, 373-380)',
        check='Numbers of the run as given, at 5 ka; the four reaches are '
              '0.2-4, 4-8, 8-12 and 12-15.8 km from the west edge, slopes '
              'and thicknesses means within 1 km of the middle.\n\n'
              '- Slope 0.44, 0.46, 0.46 and 0.43 % (0.39 to 0.41 % at the '
              'start; the measured bed 0.48 %).\n'
              '- Thickness 6.8, 4.5, 2.3 and 0.4 m, at most 10.0 m; the '
              'surface rises more than 1 m on 65.6 of the 160 km2.\n'
              '- Shares of 28, 0.5 and 0.02 mm in the deposit: 90, 5 and 5 % '
              'in the first 4 km, 89, 6 and 5 % at 4-8 km, 88, 7 and 5 % at '
              '8-12 km, 82, 13 and 5 % beyond: a gravel sheet with little mud '
              'that hardly fines.\n'
              '- The river changes its course 364 times.\n'
              '- As much as 98 % of the supply leaves the grid, nearly all of '
              'it mud: 99.9 % of the mud, 99 % of the sand, 76 % of the '
              'gravel, 83 % of the bedload.\n\n'
              '**Measured inputs.** Mean annual flood 1520 m3/s, bedload '
              '260000 +- 10000 m3/a (Griffiths 1991) and suspended load 3.1 '
              'Mt/a (Hicks 1998), all as given by Hudson (2005, p. 1). Size '
              '28 mm: d50 of the bed at Crossbank, where the bed slopes 0.48 '
              '% and is 1 km wide (Hicks et al. 2002, citing Carson and '
              'Griffiths 1989, J. Hydrol. 109, 201-220).\n\n'
              '**Assumed.** The flood lasts one day a year (flood_share '
              '0.00274). The bedload volume includes the pores and is 70 % '
              'gravel and 30 % sand. The suspended load has 2650 kg/m3 and '
              'porosity 0.4 and is all of 0.02 mm. The sizes 0.5 and 0.02 mm, '
              'the grains of the older ground, mud_with_sand 0.05 (the '
              'default 1, made for sand rivers with floodplains, would make '
              'half of the sheet mud), and the same rates for 5 ka.\n\n'
              '**Against nature.**\n\n'
              '- The river law has one channel, 160 m wide and 2.4 m deep in '
              'flood, not braids over a bed 1 km wide. For the load of the '
              'flood that matters less than it seems: by the same law one '
              'channel needs a slope of 0.40 %, twelve channels that share '
              'water and load 0.49 %.\n'
              '- The assumed flood time decides the outcome (table). With '
              '1.5 days a year the river carries its whole load, cuts one '
              'channel and builds no sheet; with 12 hours the sheet is three '
              'times as thick at the source.\n'
              '- Gravel leaves over the east edge, and at times over the '
              'south and north edges; in nature it stops short of the '
              'coast.\n'
              '- The load in flood is some 470 times what the law gives for a '
              'river that shapes its own bed (the log says so), and its mean '
              'grain, 19.8 mm, is finer than in the rivers measured for the '
              'law (27 to 167.5 mm).\n'
              '- The low strip in the first 100 m, behind the source, is not '
              'a landform: a river that comes in over a grid edge is not '
              'let back to that edge, so the sheet does not fill it.\n\n'
              '| Flood time, supply | Slope by reach (%) | Mean thickness 0.2-4 '
              'km (m) | Thickest (m) | Area above 1 m (km2) | Changes of '
              'course | Bedload that leaves (%) |\n'
              '|---|---|---|---|---|---|---|\n'
              '| 0.5 day a year | 0.64, 0.62, 0.50, 0.44 | 19.6 | 27.0 | 102 '
              '| 1498 | 46 |\n'
              '| **1 day a year (this run)** | 0.44, 0.46, 0.46, 0.43 | 6.8 | '
              '10.0 | 65.6 | 364 | 83 |\n'
              '| 1.5 days a year | 0.40, 0.39, 0.42, 0.38 | none, cut by up '
              'to 4.3 m | 0.8 | 0 | 0 | 100 |\n'
              '| 1 day a year, supply x 1.5 | 0.55, 0.55, 0.50, 0.44 | 14.8 | '
              '20.1 | 101 | 1069 | 71 |',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves=_curves('disp_level'),
        toml='[sediments]\n'
        '# 28 mm: d50 of the bed at Crossbank (Hicks et al. 2002, citing '
        'Carson and Griffiths 1989);\n'
        '# 0.5 and 0.02 mm: ASSUMED\n'
        'diameters = [28, 0.5, 0.02]  # mm\n'
        'base_fractions = [0.2, 0.5, 0.3]  # ASSUMED\n' +
        _time(0.1, 50, -100) + _disp(0.03) +
        '[[channel]]  # gravel river\nfactor = 1\n'
        '# mud laid with the sand and gravel, parts per part: ASSUMED (the '
        'default 1 is of sand rivers\n'
        '# with floodplains and would make half of the sheet mud)\n'
        'mud_with_sand = 0.05\n'
        'flood_share = 0.00274  # the mean annual flood lasts one day a '
        'year: ASSUMED\n'
        '# water: mean annual flood, 1520 m3/s (Hudson 2005, p. 1)\n' +
        MEASURED + ' the bedload of 260000 +- 10000 m3/a\n'
        '# (Griffiths 1991) and the suspended load of 3.1 Mt/a (Hicks 1998), '
        'both as given by Hudson\n'
        '# (2005, p. 1). ASSUMED: the bedload volume includes the pores and is '
        '70 % gravel and 30 % sand;\n'
        '# the suspended load has 2650 kg/m3 and porosity 0.4 and is all of '
        'the 0.02 mm size\n'
        'sources = [  # x (m), y (m), water (m3/s), sediment of each type '
        '(m3/s)\n' + row + ']\n')


FERRIDAY_SLOPE = 8.14e-5   # start: 6.03e-5, the slope of the river for its
#                            load, x 1.35 for the length of its bends


def ferriday(cs=500.0, seed=3, slope=FERRIDAY_SLOPE):
    """(ground, sinking map) of example 03: a valley 140 km long and 50 km
    wide between uplands 20 km wide and 20 m higher (ASSUMED) (nx, ny), m; so
    wide that the river does not reach the side of the grid. The ground
    stands at 9.5 m 30 km above the lower edge, the middle of the reach that
    is judged; the sinking map is 1 in the valley, 0 on the uplands and on the
    lower edge, the base level of the river"""
    nx, up = round(140e3 / cs), round(20e3 / cs)
    ny = round(50e3 / cs) + 2 * up
    x = np.arange(nx) * cs
    r = smooth(np.random.default_rng(seed).standard_normal((nx, ny)), 6)
    z = (9.5 - (x - 110e3) * slope)[:, None] + r / r.std() * 0.25
    sink = np.ones((nx, ny))
    sink[-1] = 0
    for side in (slice(0, up), slice(ny - up, ny)):
        z[:, side] += 20
        sink[:, side] = 0
    return z, sink


@example
def sinuous_floodbelt():
    z, sink = ferriday()
    return dict(
        cellside=500,
        title='Sinuous floodbelt: the Mississippi near Ferriday, last 5,000 '
              'years',
        process='One great mud-rich river with bends on a plain that sinks '
                '1.5 m/ka, between uplands; 5,000 years in steps of 50 (280 '
                'x 180 cells of 500 m; judged in the last 60 km of the '
                'valley)',
        analog='Mississippi floodplain near Ferriday, Louisiana (Aslan and '
               'Autin 1999, Journal of Sedimentary Research 69, 800-815, '
               'belts and plain; Saucier 1994, Geomorphology and Quaternary '
               'Geologic History of the Lower Mississippi Valley, levees; '
               'Kesel et al. 1992, Earth Surface Processes and Landforms 17, '
               '711-733, load and bends; Hudson and Kesel 2000, Geology 28, '
               '531-534, bends; Wu et al. 2025, doi:10.1126/sciadv.adv7637, '
               'banks)',
        check='**Main result.** Ten random grounds, this run among them; '
              'mean and range. Water, load and banks are those of the real '
              'river and nothing is set from the belts; **its sand spreads '
              'too widely**.\n'
              '\n'
              'Fits nature:\n'
              '\n'
              '- Mud where no belt came: 6.4 m thick (5.2 to 7.9); nature 5 '
              'to 10 m. This is no test: the sinking is set to it.\n'
              '- The speed of the bends along the river, 19 m/yr, is near '
              'the 24 m/yr of Kesel et al. (1992), somewhat slower; in the '
              'fastest place of each bend it is too low (below).\n'
              '\n'
              'Does not fit:\n'
              '\n'
              '- **Over 1 m of sand lies under 95 % of the valley (93 to '
              '99).** On the map of Aslan and Autin (1999, fig. 2) belts '
              'take up about 55 % (46 to 67, our reading). The map does not '
              'show buried belts, so the two are not quite the same thing.\n'
              '- **Belts are 29 km wide (17 to 50)**, side by side without '
              'mud between them; nature 5 to 10 km (simple) and 10 to 15 km '
              '(complex).\n'
              '- **The river comes to one place 4.4 times (3.8 to 5.2)**; '
              'nature 3 belts in 5,000 years. It changes course 7 times in '
              'the whole valley of 140 km.\n'
              '- **Belts 13 m thick (12 to 14)**; nature 20 to 30 m. That is '
              'the depth of the pools in the bends; the model has one mean '
              'depth.\n'
              '- The river stands 1.1 m above the plain over 5 km away; the '
              'crests of the levees 4.6 m (Saucier 1994).\n'
              '\n'
              '**The result depends on the distance from the inlet.** The '
              'river enters straight at one point: its first 20 widths (39 '
              'km) are held straight, and the speed of its bends grows to '
              'its full value over the next 20, to 77 km. So sand and belts '
              'widen down the valley. Mean and range of the ten grounds:\n'
              '\n'
              '| Distance from the inlet (km) | Over 1 m of sand (% of the '
              'valley) | Width of a belt (km) |\n'
              '|---|---|---|\n'
              '| 10 to 40 | 24 (9 to 34) | 3.0 (2.5 to 3.5) |\n'
              '| 40 to 80 | 68 (47 to 85) | 8.5 (4.5 to 19) |\n'
              '| **80 to 138, the part that is judged** | 95 (93 to 99) | 29 '
              '(17 to 50) |\n'
              '\n'
              'The last 60 km are judged because the straight inlet touches '
              'them least. This was set before the first run. In windows of '
              '20 km from 80 km on, the sand covers 94, 96 and 96 %: it no '
              'longer clearly rises (last less first 2.4 +- 1.9 points, '
              'standard error). The belts are 27, 29 and 37 km wide there '
              '(each +- 4), so they may still be growing. A window nearer '
              'the inlet comes close to the map, 52 % at 40 to 60 km, but '
              'for the wrong reason: the bends have not grown yet. **That is '
              'not a match.**\n'
              '\n'
              '**What a map would show.** A belt under mud may still show on '
              'a map by its levees, but under how much mud is not known. So '
              'both counts are given, in % of the valley: over 1 m of sand '
              'anywhere 95; last belt under less than 0.5 m of mud 38 (25 to '
              '59), under less than 1 m 56 (43 to 73), under less than 2 m '
              '77 (71 to 86). The second is close to 55, but the limit '
              'decides it: this is not a match.\n'
              '\n'
              '**Why the sand spreads.** By the bends, not by changes of '
              'course: 84 % of the valley is first reached by the river '
              'moving slowly sideways and 3 % by a jump of over 5 km; the '
              'rest it held from the start or never reached. A belt is 10 km '
              'wide after 600 years, 17.5 after 1,000 and 23.5 after 1,800; '
              'the complex belts of nature, 10 to 15 km, are about 1,800 '
              'years old. Without bends the sand lies under 14 %, in belts '
              '2.8 km wide, and the river hardly ever changes course. When '
              'the river jumps it does not seek its old belts, which stand '
              'higher: 46 % of the cells it comes to are old belt, 64 % of '
              'the ground there is.\n'
              '\n'
              '**The speed of the bends.** `bank_migration` 0.06 was set '
              'once, from the 59 m/yr of Hudson and Kesel (2000), the mean '
              'over the bends near Natchez of the fastest place in each. '
              'That was before mud slowed the banks in the model. With '
              '`mud_bank_speed`, measured on this river (Wu et al. 2025), '
              "this run gives 32 m/yr in Hudson's measure and 19 along the "
              'whole river, where Kesel et al. (1992) have 24. So the bends '
              "move at about half of Hudson's speed and somewhat under "
              "Kesel's, **and even so the sand is too wide**. The measured "
              'speeds already hold the mud of the banks, so the two inputs '
              "count it twice. With 0.115, which gives 57 m/yr in Hudson's "
              'measure and 33 along the river, the sand lies under 99.5 % of '
              'the valley.\n'
              '\n'
              '**This run** is ground 3, the first of the ten. It was fixed '
              'as the stored one before the settings and the program were '
              'final, and kept without regard to its result: sand under 93 % '
              'of the valley, belts 22 km wide, 7 changes of course, 4.2 '
              'comings to one place, 30 and 18 m/yr.\n'
              '\n'
              '**Measured inputs.** Water 30,000 m3/s, the effective '
              'discharge at Vicksburg (Biedenharn and Thorne 1994, as given '
              'in a guide of the US Army Corps of Engineers). Load 363 '
              'million m3/yr, 33 of them bed load, taken as the sand (Kesel '
              'et al. 1992, table II; the bed load is their assumption). Mud '
              "banks at 0.31 of the speed of the river's own belt (0.26 to "
              '0.37, from Wu et al. 2025, fig. 7A, with clay as 73 % of the '
              'mud). A change of course at 0.8 channel depths above the '
              'plain (Mohrig et al. 2000). Flood mud thins over 2,550 m '
              '(Tornqvist and Bridge 2002, at Bayou Lafourche) to 0.2 of the '
              'rise of the bed far away (Karssenberg and Bridge 2008). '
              'Valley 50 km wide (Aslan and Autin 1999).\n'
              '\n'
              '**Derived.** `flood_share` 0.47, from a mean flow of 16,105 '
              'm3/s (Kesel et al. 1992) and 13 % of the days above 30,000 '
              '(0.46 to 0.53). Slope of the ground 8.1e-5, that of the river '
              'for its load times 1.35 for the length of its bends; the '
              'valley has 5e-5 to 7e-5.\n'
              '\n'
              '**Assumed.** Sinking of 1.5 m/ka, for the 5 to 10 m of mud of '
              'the last 5,000 years: **the thickness of the plain is an '
              'input.** Grains of 0.3 and 0.02 mm; the volumes of the load '
              'hold pores; the older ground is 80 % mud, mixed evenly; one '
              'flood discharge for all of the flood time; uplands 20 m high '
              'and 80 % mud (the bluffs at Natchez are higher; 43 m above '
              'the plain changes little, see the table); a plain that begins '
              '2.5 to 3.5 river widths from the river, which rests on the '
              'levees of this river and is ASSUMED for others (half or twice '
              'the distance: 6 to 9 changes of course, the sand the same '
              'within about its scatter).\n'
              '\n'
              '**What the model lacks.** The pools of the bends, so belts '
              'are too thin; high levees; point bars muddier upward; mud '
              'that fills the courses the river has left (only loops cut off '
              'can fill, with `mud_plugs`); a river divided between two '
              'courses, which Aslan and Autin (1999) give as the likelier '
              'cause of the narrow belts. In nature the river of the '
              'southern valley changed its course four times in 5,000 years, '
              'mostly into courses it had left before (Aslan et al. 2005, '
              'Journal of Sedimentary Research 75, 650-664); this one '
              'changes more often, and has no rule that leads it back into '
              'them. 30,000 m3/s is above the rivers '
              "measured for the law of the river's shape (up to 21,600).\n"
              '\n'
              '**The side of the grid.** The river cuts into the uplands. '
              'With uplands 20 km wide it stays 7 km or more from the side '
              'on all ten grounds, with 30 km 15 km, and the numbers are the '
              'same within their scatter. With 5 km it reaches the side on '
              'all ten. There the side cuts off a bend and the river takes a '
              'new course, which is not real.\n'
              '\n'
              '**Other inputs,** one change each, means of ten grounds. '
              'Changes: changes of course in the valley of 140 km; the rest '
              'in the last 60 km of it. Speeds: mean of the fastest place of '
              'each bend (Hudson) and mean along the river (Kesel). For '
              'chance: the standard error of the base is 0.2 changes, 0.6 % '
              'of sand and 3 km of width.\n'
              '\n'
              '| Run | Changes of course | Comings to one place | Over 1 m '
              'of sand (% of the valley) | Belt under less than 0.5, 1, 2 m '
              'of mud (%) | Width of a belt (km) | Speed, Hudson (m/yr) | '
              'Speed, Kesel (m/yr) |\n'
              '|---|---|---|---|---|---|---|---|\n'
              '| **As given** | 7.1 | 4.4 | 95 | 38, 56, 77 | 29 | 32 | 19 |\n'
              '| No bends | 0.3 | 1.4 | 14 | 11, 11, 13 | 3 | - | - |\n'
              '| Bends set to 59 m/yr in this run (`bank_migration` 0.115) | '
              '10.0 | 5.9 | 99.5 | 63, 79, 92 | 50 | 57 | 33 |\n'
              '| Sand supply half | 1.8 | 2.3 | 89 | 51, 68, 83 | 41 | 34 | '
              '19 |\n'
              '| Sand supply three times | 18.0 | 8.9 | 92 | 36, 48, 63 | 15 '
              '| 34 | 22 |\n'
              '| Sinking 1.0 m/ka | 5.6 | 3.5 | 92 | 54, 71, 86 | 31 | 33 | '
              '18 |\n'
              '| Sinking 2.0 m/ka | 9.4 | 5.8 | 94 | 32, 48, 67 | 24 | 32 | '
              '19 |\n'
              '| `avulsion_depths` 0.4 | 24.1 | 11.8 | 97 | 35, 52, 74 | 27 '
              '| 36 | 24 |\n'
              '| `avulsion_depths` 1.2 | 1.6 | 2.0 | 91 | 53, 67, 82 | 39 | '
              '31 | 17 |\n'
              '| Plain looked for at half the distance | 5.9 | 3.9 | 95 | '
              '40, 57, 79 | 34 | 31 | 18 |\n'
              '| Plain looked for at twice the distance | 9.2 | 4.9 | 93 | '
              '43, 57, 74 | 27 | 33 | 20 |\n'
              '| `mud_bank_speed` 0.20 | 5.9 | 4.1 | 89 | 36, 52, 69 | 18 | '
              '28 | 16 |\n'
              '| `mud_bank_speed` 0.26 | 7.7 | 4.5 | 91 | 36, 53, 72 | 23 | '
              '31 | 19 |\n'
              '| `mud_bank_speed` 0.37 | 8.6 | 4.7 | 98 | 39, 59, 80 | 40 | '
              '35 | 21 |\n'
              '| `mud_bank_speed` 1: mud slows nothing | 10.6 | 4.9 | 100 | '
              '52, 70, 91 | 50 | 42 | 26 |\n'
              '| `mud_plugs` on | 7.9 | 4.8 | 95 | 40, 57, 76 | 31 | 32 | 19 '
              '|\n'
              '| Steps of 25 years | 7.1 | 4.1 | 91 | 39, 55, 74 | 30 | 33 | '
              '19 |\n'
              '| Cells of 250 m | 8.2 | 4.7 | 93 | 41, 59, 78 | 28 | 30 | 18 '
              '|\n'
              '| Cells of 1,000 m: too coarse, half a river width | 7.8 | '
              '4.8 | 96 | 43, 59, 79 | 39 | 35 | 22 |\n'
              '| Uplands 30 km wide | 7.4 | 4.9 | 94 | 40, 58, 76 | 29 | 33 '
              '| 20 |\n'
              '| Uplands 5 km wide: the river reaches the side of the grid | '
              '4.3 | 5.6 | 91 | 29, 45, 68 | 30 | 36 | 22 |\n'
              '| Uplands 43 m high, not 20 | 9.5 | 4.4 | 94 | 38, 55, 77 | '
              '31 | 30 | 19 |\n'
              '| 20,000 years (one ground) | 34.0 | 18.1 | 100 | 29, 46, 56 '
              '| 50 | 31 | 20 |\n'
              '\n'
              '`output/belts.png` shows the sand, when the river was last at '
              'each place, and a section.',
        maps={'bathymetry': ('BATHYMETRY', z), 'subsidence': ('TECTONICS',
                                                              sink)},
        curves={},
        toml='''[sediments]
# 0.3 mm: ASSUMED; the point bars are fine to medium sand (Aslan and Autin 1999)
# 0.02 mm: ASSUMED; silt and clay together
diameters = [0.3, 0.02]  # mm
# the older ground: Lower Holocene muds with bodies of sand (Aslan and Autin 1999); the
# shares and the even mixture ASSUMED
base_fractions = [0.2, 0.8]

[time]
start = 0
step_duration = 0.05  # ka
step_count = 100  # 5 ka in all
sealevel = -100  # m, far below: the lower edge of the grid is the base level
sealevel_curve = [[0, -100]]  # constant

[[channel]]  # Mississippi River
factor = 1
# water: the effective discharge at Vicksburg, about the bank tops (Biedenharn and Thorne
# 1994, as given in a guide of the US Army Corps of Engineers; the paper itself not read)
# load of the mean year over the load of a year all in flood. DERIVED: mean flow 16,105 m3/s
# (Kesel et al. 1992, fig. 2) and 13 % of the days above 30,000 (the guide): 0.46 to 0.53
flood_share = 0.47
avulsion_depths = 0.8  # Mohrig et al. (2000), the default; NOTE.md shows 0.4 and 1.2
# the height that is held against it: the bed above the plain beside the river, as Mohrig et
# al. (2000) measure it, not the rise of the bed since the course was taken. The plain is
# looked for 2.5 to 3.5 widths away: by the levees of this river (Aslan and Autin 1999)
avulsion_above_plain = true
# k: set once, with banks that all give way alike, so that the fastest place of each bend moves
# as measured near Natchez, 59 m/yr (Hudson and Kesel 2000); never from the belts. The banks
# of mud below slow it: NOTE.md gives the speed of this run
bank_migration = 0.06
bank_height = true  # high banks slow the bends (Limaye and Lamb 2013, eq. 12)
# speed of a bank of mud alone, share of that in the river's own belt: lower Mississippi, Wu
# et al. (2025, fig. 7A), with clay as 73 % of the mud: 0.31 (0.26 to 0.37)
mud_bank_speed = 0.31
full_width = true  # the river is about four cells wide
belt_to_depth = true  # the belt reaches one depth below the bed (Karssenberg and Bridge 2008)
# mud of floods: 2550 m MEASURED beside Bayou Lafourche, an old arm in the delta (Tornqvist and
# Bridge 2002, table 1); that it holds at Ferriday is ASSUMED
flood_mud_length = 2550  # m
flood_mud_far_share = 0.2  # Karssenberg and Bridge (2008); about 0 at Lafourche
mud_with_sand = 1  # the default: half of what the river lays in its belt is mud
# sediment: long-term mean rate (pores included), from the 363 million m3/yr that reach the
# lower river, 33 of them bed load, taken as the sand (Kesel et al. 1992, table II; the bed
# load is their assumption, 10 % of the suspended load). ASSUMED: the volumes hold pores
sources = [  # x (m), y (m), water (m3/s), sediment of each type (m3/s)
  [500, 44750, 30000, 1.04571, 10.4571],
]

[[tectonics]]
# m/ka. The room for 7.5 m of plain, the middle of the 5 to 10 m of backswamp mud of the last
# 5,000 years (Aslan and Autin 1999): the thickness of the plain is an input
factor = -1.5
map = "{D}/maps/subsidence.grid"
''')


# 2 ---------------------------------------------------------------- coasts
def _shelf(seed, depth=6.0, upland=40.0, coast_km=4.0):
    """Eroding upland in the west (the rivers' sediment source), coast at
    coast_km, shallow shelf deepening to `depth` m at the east edge; sea
    level 0"""
    return profile([0, coast_km, 16], [upland, 0, -depth]) + \
        noise(0.3, seed, 6)


# River source: water (m3/s) and sediment (m3/s) of gravel, sand, mud; most
# of the load is picked up by erosion of the upland on the way
def _river(y, water=300, gravel=0.002, sand=0.006, mud=0.009, x=100):
    return [x, y, water, gravel, sand, mud]


@example
def birdsfoot_lobes():
    # Bay flat 2.3 m below MLLW, which is the sea level 0 here (Shaw 2013,
    # ch. 3); the low plain of 3 km and the ramp of 1 km: ASSUMED
    z = profile([0, 3, 4, 16], [1, 0.3, -2.3, -2.3]) + noise(0.1, 4, 6)
    supply = 25.6e9 / (2650 * (1 - 0.4)) / (SECONDS_PER_KA / 1000)  # m3/s
    row = f'  [100, 5000, 4800, 0, {supply * 0.18:.4g}, {supply * 0.82:.4g}],\n'
    return dict(
        title="Bird's-foot lobes: river-dominated delta into calm water",
        process='one mud-rich river into a shallow bay, no waves, no tides',
        analog='Wax Lake Delta, Louisiana, 1973-2016 (Shaw 2013, PhD thesis, '
               'University of Texas at Austin; Shaw et al. 2018, Earth '
               'Surface Dynamics 6, 1155-1168, doi:10.5194/esurf-6-1155-2018)',
        check='Numbers of the run as given, after 43 years (1973-2016). "Delta" '
              'is ground higher than 0.43 m below sea level where the bay was '
              'deeper at the start; "land" is ground above sea level where '
              'the bay was below it.\n\n'
              '- Delta 69.4 km2, land 54.7 km2. The delta grows by 1.75 '
              'km2/a, the land by 1.37 km2/a (lines fitted to years 1-38, '
              'before the river finds an edge of the grid; over years 1-29 it '
              'is 1.64 and 1.29).\n'
              '- Advance: the farthest tip about 280 m/a, the front averaged '
              'over the width of the grid 177 m/a.\n'
              '- 65 % sand in the delta (measured 67 %, to which the mud was '
              'calibrated), 46 % in the whole deposit, with 1.1 m of mostly '
              'mud over the rest of the bay.\n'
              '- Foreset slope 0.17 % over the first 500 m beyond the front '
              '(0.11 to 0.23 %), 0.32 % in the steepest 100 m.\n'
              '- 10 % of the sand and 79 % of the mud leave the grid.\n'
              '- The river reaches the south edge of the grid in year 39 '
              '(2012). From then on its sand leaves there: compare growth '
              'rates before that year, not the final area.\n- Much of this is '
              'chance. The floor of the bay has a random roughness of 0.1 m. '
              'On eight such floors, this run among them, the river built '
              'seven deltas; on the eighth it left over the side of the grid '
              'at once. The seven grew by 1.52 to 1.74 km2/a, but ended with '
              '35 to 70 km2, 65 to 77 % sand and the river first at an edge '
              'in year 24 to 39. This run is one of the two largest.\n\n'
              '**Measured inputs.** Water 4800 m3/s: this daily discharge is '
              'exceeded 6 % of the time, 1986-2012 (Shaw 2013, ch. 4). Supply '
              '25.6 Mt/a, 18 % sand: the lower end of 25.6-38.4 Mt/a (Kim et '
              'al. 2009, supplement, as cited by Shaw 2013, ch. 2). Bay flat '
              '2.3 m below mean lower low water, taken as sea level, and sand '
              'of 0.18 mm (Shaw 2013, ch. 3). mud_with_sand 0.49: a delta of '
              '67 % sand (Roberts et al. 1997, as cited by Shaw 2013).\n\n'
              '**Calibrated, not measured: the mud of 0.004 mm.** It is set '
              'so that the delta, not the whole deposit, holds the measured '
              '67 % sand (Roberts et al. 1997, as cited by Shaw 2013, ch. 2). '
              'It was set with an earlier rule for the direction of the '
              'river, which gave 68 %; the present rule gives 65 %, and the '
              'size was left as it was, because chance alone moves the share '
              'by more. The source says 67 % "sandy deposits", which may mean '
              'sandy beds; the match assumes grains of sand. The size stands '
              'in for the tides and waves that carry mud out of the bay, '
              'which this example leaves out. The sand share is therefore no '
              'test of the model, and the growth depends on the choice '
              '(table).\n\n'
              '**Assumed.** One flood discharge for the whole flood time (its '
              'share of the time is measured), 2650 kg/m3 and porosity 0.4, '
              'the low plain of 1 to 0.3 m over 3 km, the ramp of 1 km, the '
              'grains of the older ground, and a constant sea level.\n\n'
              '**Against nature.**\n\n'
              '- Area: Shaw et al. (2018) give 38.6 km2 in 1974, 113.4 km2 in '
              '2016 and a steady 1.72 km2/a. They join the tips of the '
              'channels under water into one outline, with the water between '
              'the islands and what had been built under water before 1974; '
              'the run starts from an empty bay and counts only ground above '
              '-0.43 m. So compare the growth: 1.75 (years 1-38) against 1.72 '
              'km2/a. The match is partly luck: 32 and 38.4 Mt/a, also '
              'measured, give 2.1 and 2.7 km2/a. The land above water was 50 '
              'km2 in 2015 (Olliver and Edmonds 2017, as cited by Shaw et al. '
              '2018), here it is 55 km2. That too is partly chance: on the '
              'seven deltas it is 25 to 55.\n'
              '- Advance: the sources disagree. Channel tips advance 60-116 '
              'm/a (Shaw et al. 2018), but a model fitted to surveys gives '
              '270 m/a and 5.0 km2/a above -0.43 m for 1980-2002 (Parker and '
              'Sequeiros 2006, as cited by Shaw 2013). The farthest tip here '
              'is as fast as the second, the area grows as in the first.\n'
              '- Foreset: at most 0.1-0.2 % in the west and 1 % in the east '
              '(Shaw 2013); the run is like the west.\n'
              '- Form: the river has one channel at a time and moves its '
              'mouth, so it lays lobe beside lobe. The Wax Lake Delta has '
              'several channels at once, with islands between them. The bed '
              'of the river here meets the sea at sea level.\n'
              '- The strip raised along the river on the low plain, up to 1.8 '
              'm above it when the river is longest, is its bed: a river that '
              'grows longer over a flat bay must stand higher at the source '
              'to keep its slope of 0.014 %. That it stands above the plain '
              'as a bare ridge one cell wide is a limit of the model, which '
              'builds no levees.\n\n'
              '| Run | Delta (km2) | Growth before the edge (km2/a) | Land '
              '(km2) | Sand in the delta (%) | Sand in the whole deposit (%) '
              '| Sand, mud that leave (%) | River at an edge in year |\n'
              '|---|---|---|---|---|---|---|---|\n'
              '| **As given: 25.6 Mt/a, mud 0.004 mm** | 69.4 | 1.75 | 54.7 | '
              '65 | 46 | 10, 79 | 39 |\n'
              '| 32 Mt/a | 67.4 | 2.14 | 53.8 | 66 | 47 | 29, 84 | 32 |\n'
              '| 38.4 Mt/a | 72.7 | 2.68 | 57.2 | 64 | 47 | 38, 86 | 28 |\n'
              '| Steps of 1/3 year | 68.7 | 1.74 | 53.6 | 65 | 46 | 10, 79 | '
              '39 |\n'
              '| Mud 0.0025 mm | 49.9 | 1.38 | 38.8 | 84 | 65 | 17, 91 | 34 '
              '|\n'
              '| Mud 0.005 mm | 79.9 | 2.12 | 58.4 | 52 | 38 | 18, 73 | 34 |\n'
              '| Mud 0.02 mm | 118.1 | 5.7 | 61.2 | 18 | 17 | 57, 59 | 15 '
              '|\n\n'
              'The final areas depend on the year in which the river finds an '
              'edge, the growth before that does not: compare the growth.',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves=_curves('disp_level'),
        toml='[sediments]\n'
        '# 2 mm: not supplied; 0.18 mm: the sand of the delta (Shaw 2013, '
        'ch. 3)\n'
        '# 0.004 mm: CALIBRATED, not measured. Set so that the delta (ground '
        'above -0.43 m where the\n'
        '# bay was deeper) holds the measured 67 % sand; with the present rule '
        'for the direction of\n'
        '# the river it holds 65 % (NOTE.md: chance alone moves it by '
        'more). The size stands in for\n'
        '# the tides and waves that carry mud out of the bay, which this '
        'example leaves out (see NOTE.md\n'
        '# for other sizes)\n'
        'diameters = [2, 0.18, 0.004]  # mm\n'
        'base_fractions = [0, 0.4, 0.6]  # ASSUMED\n' +
        _time(0.001, 43, 0) + _disp(0.02) +
        '[[channel]]  # Wax Lake Outlet\nfactor = 1\n'
        '# mud laid with the sand, parts per part: the delta is 67 % sand '
        '(Roberts et al. 1997, as\n'
        '# cited by Shaw 2013)\n'
        'mud_with_sand = 0.49\n'
        '# water: a daily discharge of 4800 m3/s is exceeded 6 % of the time, '
        '1986-2012 (Shaw 2013,\n'
        '# ch. 4); ASSUMED: that one discharge stands for the whole flood '
        'time\n'
        'flood_share = 0.06\n' +
        MEASURED + ' 25.6 Mt/a, 18 % of it sand,\n'
        '# the lower end of 25.6-38.4 Mt/a (Kim et al. 2009, supplement, as '
        'cited by Shaw 2013, ch. 2);\n'
        '# ASSUMED: 2650 kg/m3 and porosity 0.4\n'
        'sources = [  # x (m), y (m), water (m3/s), sediment of each type '
        '(m3/s)\n' + row + ']\n')


@example
def cuspate_wavefront():
    z = profile([0, 4, 12, 14, 16], [40, 0, -5, -30, -50]) + noise(0.3, 5, 6)
    src = [_river(5000)]
    return dict(
        title='Cuspate wavefront: wave-dominated delta',
        process='river plus strong onshore swell that moves sediment',
        analog='Sao Francisco delta, Brazil',
        check='Smooth arcuate to cuspate shoreline, sand concentrated in a '
              'belt along the coast, shoreline advancing about 2 km at the '
              'river mouth, mud pushed offshore; sand that escapes the coast '
              'collects at the foot of the shelf break.',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves=_curves('disp_level'),
        toml=_sed(CLASTIC, [0.0, 0.5, 0.5]) + _time(2, 50, 0) +
        _disp(0.04) + _channel(src, comment='trunk river') +
        _wave(90, 1.5, 8, 1.0, 0.3))


@example
def tidal_funnel():
    # Today's Fly River delta in km. Funnel: about 11 km wide at the apex
    # (x = 10 km) and 92 km at the coast (x = 120 km), channels 8 m deep; the
    # front falls from 5 to 17 m over 20 km, the prodelta to 45 m over 10 km
    x, y = XK * 10, YK * 10
    half = np.interp(x, [0, 10, 120], [1.0, 5.5, 46.0])
    off = y - 50
    # The water ends over 1.5 km of bank, and the coast beside the funnel
    # falls to the front over 6 km, so that no step is left at its corners
    wet = np.clip((half - np.abs(off)) / 1.5, 0, 1)
    sea, deep = [120, 140, 150, 160], [-5, -17, -45, -48]
    bed = np.interp(x, [0, 112] + sea, [-8, -8] + deep)
    coast = np.interp(x, [0, 118, 124] + sea[1:], [3, 3, -7.4] + deep[1:])
    z = wet * bed + (1 - wet) * coast
    # Long islands of the size of Kiwai (60 x 5-10 km) or smaller: first and
    # last x, place across the funnel (-1 to 1) and width. Places: SCHEMATIC
    for x0, x1, across, width in ((25, 60, 0, 4), (55, 118, 0.33, 7),
                                  (62, 120, -0.33, 7), (80, 121, 0, 5),
                                  (92, 121, 0.66, 4), (92, 121, -0.66, 4)):
        s = np.clip((x - x0) / (x1 - x0), 0, 1)
        hw = width / 2 * np.sqrt(np.sin(np.pi * s))
        on = np.clip(hw - np.abs(off - across * half) + 0.5, 0, 1)
        on = on * ((x > x0) & (x < x1))
        z = np.maximum(z, 3 * on + z * (1 - on))
    z = z + noise(0.3, 6, 4)
    # 85 Mt/a as volume with pores (2650 kg/m3, porosity 0.4: ASSUMED)
    supply = 85e9 / (2650 * (1 - 0.4)) / (SECONDS_PER_KA / 1000)  # m3/s
    row = (f'  [1000, 50000, 6500, 0, {supply * 0.1:.4g}, '
           f'{supply * 0.9:.4g}],\n')
    return dict(
        title='Tidal funnel: the Fly River delta at its real size',
        process='one river into the head of a funnel 110 km long, 11 km '
                'wide at the apex and 92 km at the coast, with channels 8'
                ' m deep between long islands; the tide erodes, carries '
                'and lays down the sediment; no waves (160 x 100 cells of'
                ' 1 km, 500 years in 50 steps)',
        analog='Fly River delta, Gulf of Papua, Papua New Guinea (Harris'
               ' et al. 1993, sediment budget and accumulation rates; '
               'Wolanski et al. 1995, Estuarine, Coastal and Shelf '
               'Science 40, 321-337, mud and tides; Harris et al. 1996, '
               'Journal of Sedimentary Research 66, 801-819; Harris et '
               'al. 2004, Continental Shelf Research 24, 2431-2454, '
               'currents; Canestrelli et al. 2010, Journal of '
               'Geophysical Research 115, F04033, tides and channels; '
               'Winterwerp et al. 2012, Journal of Geophysical Research '
               '117, C10020, erosion constants)',
        check='**Main result.** After the first century the shares change '
              'slowly: the estuary takes 34, then 27 % of what the river '
              'brings, the prodelta 27 to 30 %. Over 500 years the prodelta '
              'takes 26 % (measured: 26), the estuary 38 %, the front only 2 '
              '% (measured: 28), the distal delta 12 % (measured: 1); 22 % '
              'leaves the grid. One input is chosen, not measured: the older '
              "ground starts to erode at 1 m/s, because the Fly's channels "
              'keep about 1 m/s and their area. **That the channels keep '
              'their depth and the front holds its place is therefore partly '
              'put in and is no test of the model.** The shares by zone, how '
              'steady they are, and the rates are the comparison.\n'
              '\n'
              'Matches:\n'
              '\n'
              '- Share of the prodelta, 26 % (27 to 30 % in each century '
              'after the first). It is mostly mud from the river. The factor '
              'of the tide and the mud size change this share (4 to 27 %, '
              'last table), so the close agreement is partly luck. It also '
              'hangs on a limit in the program: a load settles at most once '
              'in half a tide. Without it for the mud the prodelta takes 7 % '
              'and the estuary 82 %.\n'
              '- Front, prodelta and distal delta together 40 %, 45 % in the '
              'last century; measured 55 % (34 to 76).\n'
              '- The 20-40 m contours advance 6.3 m/a; measured about 6.\n'
              '\n'
              'Misses:\n'
              '\n'
              '- **The front holds but hardly grows:** 0.05 cm/a, '
              'measured 1.7.\n'
              '- **Too much goes to the distal delta,** 12 %, and its share '
              'rises over the run, to 16 % in the last two centuries.\n'
              '- **The prodelta grows too slowly:** 1.34 cm/a, or 2.1 at the '
              'density Harris et al. use; measured 4.0.\n'
              '- **The head of the delta fills.** West of x = 60 km the open '
              'water shrinks from 1369 to 634 km2, and what is left is 2.1 m '
              'deep. In the whole estuary it shrinks by 24 %; no major change '
              'is known in nature.\n'
              '- Sand and mud of the river spread alike (44 and 45 % stay in '
              'the estuary, 22 and 22 % on the prodelta). In nature the front '
              'is sand and the prodelta mud.\n'
              '\n'
              '**After 500 years.** "Net" is what was laid less what was '
              'eroded, "own" the river\'s own sediment that lies there at '
              'the end, both in % of what the river brought. The zones '
              'go by the depth at the start.\n'
              '\n'
              '| | Net (%) | Own (%) | Net rate (cm/a) | Mud in what was '
              'laid (%) | Nature: share (%), rate (cm/a), mud (%) |\n'
              '|---|---|---|---|---|---|\n'
              '| Estuary, 4624 km2 | 38 | 45 | 0.44 | 84 | not measured |\n'
              '| Delta front, under 17 m, 2049 km2 | 2 | 1 | 0.05 | 16 | 28, '
              '1.7, under 20 |\n'
              '| Prodelta, 17-45 m, 1025 km2 | 26 | 22 | 1.34 | 77 | 26, 4.0, '
              'over 90 |\n'
              '| Distal, over 45 m, 923 km2 | 12 | 11 | 0.70 | 84 | 1, 0.39, '
              '- |\n'
              '| Off the grid | 22 | 21 | - | - | 45, with the estuary |\n'
              '\n'
              'Nature: Harris et al. (1993). They take 1 m3 of deposit '
              'as 1 t; here it holds 1.59 t, so at their density the '
              'rates of the run are 1.6 times higher. Their areas are '
              '1440, 526 and 235 km2.\n'
              '\n'
              '**By century,** net in % of what the river brought in it '
              '(cm/a):\n'
              '\n'
              '| Years | 0-100 | 100-200 | 200-300 | 300-400 | 400-500 |\n'
              '|---|---|---|---|---|---|\n'
              '| Estuary | 67 (0.78) | 34 (0.39) | 33 (0.38) | 28 (0.32) | 27 '
              '(0.32) |\n'
              '| Delta front | 3 (0.08) | 2 (0.06) | 2 (0.04) | 1 (0.03) | 1 '
              '(0.03) |\n'
              '| Prodelta | 15 (0.80) | 29 (1.49) | 30 (1.55) | 28 (1.47) | '
              '27 (1.40) |\n'
              '| Distal | 4 (0.21) | 11 (0.61) | 14 (0.79) | 16 (0.93) | 16 '
              '(0.94) |\n'
              '\n'
              '**Channels and currents.**\n'
              '\n'
              '| | Run | Nature |\n'
              '|---|---|---|\n'
              '| Mean depth of the open water in the estuary (partly put in) '
              '| 7.3 m, at the end 7.0 m; deepest 11.7 m | about 8 m (Spencer '
              '1975, as cited by Harris et al. 1993) |\n'
              '| Open water in the estuary | 4624 to 3531 km2 | no major '
              'change (Baker 1999 and Wolanski et al. 1998, as cited by '
              'Canestrelli et al. 2010) |\n'
              '| Peak current, channels, median (partly put in) | 1.04 m/s, '
              'at the end 0.84 m/s | about 1 m/s at spring tides, highest '
              '1.35 (Harris et al. 2004); about 1.5 in the southern channel '
              '(Wolanski et al. 1995) |\n'
              '| Peak current, 15 km off the coast | 0.75 m/s, at the end '
              '0.64 m/s | under 0.5 m/s (Harris et al. 2004) |\n'
              '\n'
              '**How much stays in the estuary? The measurements '
              'disagree.**\n'
              '\n'
              '- Harris et al. (1993) dated cores: 47 of 85 Mt/a, between 29 '
              'and 65, so 55 % (34 to 76) is laid seaward of the mouths. The '
              'run: 40 %.\n'
              '- Harris et al. (2004) reason that the net amount leaving the '
              "mouths should be about the river's whole load, since islands "
              'and channels do not grow. In the run 62 % leaves, 73 % in the '
              'last century.\n'
              '- Wolanski et al. (1995) infer from fluxes in the southern '
              'channel that at least 75 % of the fine sediment may be trapped '
              'in the estuary. They warn that the net flux is the small '
              'difference of two very large ones. In the run 45 % of the '
              "river's mud lies there.\n"
              '\n'
              '**The older ground.** The critical velocity of 1 m/s is '
              'ASSUMED and not measured for the Fly. With the drag that '
              'makes 0.5 m/s 0.3 Pa (Canestrelli et al. 2010) it is 1.2 '
              'Pa; 0.1 to 5 Pa are usual (Winterwerp et al. 2012). Firm '
              'ground is known there: cores from 5-7 m of water held '
              'compacted fine sand, and the sand banks lie on clays '
              'older than the Holocene (Harris et al. 1993). The older '
              'ground is its own sediment in `run.toml`, sand of the '
              'same 0.1 mm as the river\'s. A limit of this device: once '
              'eroded and laid down again it still needs 1 m/s, although '
              'it is loose then. With 0.5 m/s, where the loose mud of '
              'the bed starts to move, the tides dig up the channels and '
              'the front (table), because in the model every bed erodes '
              'until its peak current is down to its critical velocity.\n'
              '\n'
              '**What the model lacks.**\n'
              '\n'
              '- Its tides spread the load too well: the dispersion along the '
              'channels is about 2000 m2/s at a peak current of 0.5 m/s and '
              '9000 at 1 m/s, 20 to 300 times the 30 to 100 m2/s of Wolanski '
              'et al. (1995). A smaller dispersion alone does not help: with '
              'an excursion of 1.2 km (about 65 m2/s) 93 % stays in the '
              'estuary and nothing reaches the prodelta. In nature something '
              'else carries the load out.\n'
              '- Settling at slack water, the differences between ebb '
              'and flood, the circulation driven by the salt, and fluid '
              'mud (Wolanski et al. 1995; Harris et al. 2004).\n'
              '- Waves and wind, which rework the front in the '
              'trade-wind season and make the bed of the estuary erode '
              'up to four times faster (Wolanski et al. 1995), and the '
              'coastal current.\n'
              '- The head fills because the river drops its load where '
              'the sea starts, at the apex. Slow settling in fresh water '
              'does not explain it: with mud of 0.01 mm the head fills '
              'as much.\n'
              '\n'
              '**Measured inputs.** Water 6500 m3/s, 25 % more or less '
              'with the seasons (Wolanski et al. 1997, as cited by '
              'Harris et al. 2004; also Harris et al. 1996; Wolanski et '
              'al. 1995 and Canestrelli et al. 2010 give 6000). Load 85 '
              'Mt/a, 10 % of it bed load, taken as sand of 0.1 mm (Ok '
              'Tedi Mining Ltd 1988, as cited by Harris et al. 1993; '
              'Harris et al. 1996), the load before the mine. Critical '
              'velocity of the river\'s sediment 0.5 m/s, where the mud '
              'of the bed starts to erode (Wolanski et al. 1995). '
              'Channels 8 m deep, front 5-17 m, prodelta 17-45 m (Harris '
              'et al. 1993); front 20 km wide (Harris et al. 2004); apex '
              '110 km inland, islands of the size of Kiwai, 60 x 5-10 '
              'km, or smaller (Canestrelli et al. 2010).\n'
              '\n'
              '**Derived.** Tidal range 2.46 m: twice the root of the '
              'summed squares of the six amplitudes in Canestrelli et '
              'al. (2010, fig. 3). The tide is 4 m at spring and 1 m at '
              'neap tides (Wolanski et al. 1995). Mud 0.035 mm: not a '
              'measured grain size but the grain that settles at 1 mm/s, '
              'the speed in sea water at 0.4 g/l, the mean of the river '
              '(Wolanski et al. 1995, fig. 7, read from the plot). They '
              'measured 2 to 5 mm/s at 1 to 10 g/l and 0.05 to 0.6 mm/s '
              'in fresh water. The grains themselves are finer: 0.005 mm '
              'in suspension, 0.007-0.018 mm on the prodelta (Harris et '
              'al. 1993).\n'
              '\n'
              '**Assumed.** The critical velocity of the older ground; '
              '0.5 m/s also for the river\'s sand; the tide factor of 10 '
              'm/ka, which sets how fast the bed gives way (as an '
              'erosion constant it is 5e-7 kg/m2/s, 20 to 1000 times '
              'below the usual ones of Winterwerp et al. 2012); the '
              'places of the islands (schematic), the widths of the '
              'funnel (roughly after the map of Canestrelli et al. 2010, '
              'fig. 1b), the width of the prodelta (10 km), the land at '
              '3 m, older ground of sand only, 2650 kg/m3 and porosity '
              '0.4, a constant sea level.\n'
              '\n'
              '**Other inputs.** Zones in the order estuary, front, prodelta, '
              'distal delta. Runs that differ only by rounding differ by '
              'about 2 points, with mud of 0.07 mm by 11.\n'
              '\n'
              '| Run | Net, and off the grid (%) | Net, last century (%) '
              '| River\'s sediment kept in the estuary (%) | Mean depth '
              'of the estuary (m) | Peak current in the channels at the '
              'end (m/s) | Advance (m/a) |\n'
              '|---|---|---|---|---|---|---|\n'
              '| **As given** | 38, 2, 26, 12; 22 | 27, 1, 27, 16 | 45 | 7.0 '
              '| 0.84 | 6.3 |\n'
              '| Older ground 0.5 m/s | 17, -20, 38, 26; 39 | 53, 4, 12, 10 | '
              '62 | 9.8 | 0.55 | 11.5 |\n'
              '| Older ground 0.8 m/s | 32, -1, 30, 15; 24 | 36, 1, 22, 17 | '
              '47 | 7.8 | 0.71 | 7.6 |\n'
              '| Older ground 1.35 m/s | 45, 1, 23, 11; 20 | 30, 1, 28, 16 | '
              '46 | 6.4 | 0.92 | 5.6 |\n'
              '| No tide | 100, 0, 0, 0; 0 | 98, 1, 0, 0 | 100 | 6.4 | - | '
              '0.0 |\n'
              '| Tidal range 1.84 m (M2 alone) | 68, 6, 16, 2; 8 | 61, 11, '
              '18, 3 | 69 | 5.6 | 0.61 | 3.0 |\n'
              '| Tidal range 4 m (spring tide) | -16, -16, 24, 18; 90 | 0, '
              '-5, 9, 11 | 22 | 9.6 | 1.07 | 6.4 |\n'
              '| Tide factor 1 m/ka | 68, 1, 12, 3; 15 | 41, 2, 24, 7 | 69 | '
              '4.9 | 0.80 | 2.6 |\n'
              '| Tide factor 3 m/ka | 48, 1, 22, 9; 20 | 23, 2, 32, 15 | 51 | '
              '5.8 | 0.89 | 5.1 |\n'
              '| Tide factor 30 m/ka | 36, 2, 27, 13; 21 | 38, 1, 23, 17 | 47 '
              '| 7.7 | 0.73 | 7.0 |\n'
              '| Mud 0.01 mm (0.09 mm/s) | 37, 1, 12, 5; 44 | 24, 1, 12, 6 | '
              '44 | 7.0 | 0.85 | 2.4 |\n'
              '| Mud 0.07 mm (4 mm/s) | 64, 1, 4, 1; 17 | 60, 0, 3, 1 | 68 | '
              '6.8 | 0.69 | 0.8 |\n'
              '| Steps of 5 years | 38, 2, 25, 12; 23 | 32, 1, 25, 18 | 45 | '
              '7.0 | 0.83 | 6.3 |\n'
              '| Tidal excursion 1.2 km | 93, 3, 0, 0; 4 | 96, 0, 0, 0 | 95 | '
              '5.8 | 0.50 | 0.1 |\n'
              '\n'
              '- Older ground: 0.8 to 1.35 m/s gives much the same '
              'shares; at 0.5 m/s the front is lost and the prodelta is '
              'built of older ground.\n'
              '- The tidal range matters most. With 4 m, the spring '
              'tide, the estuary and the front lose ground and 90 % '
              'leaves the grid. Without tide everything stays in the '
              'estuary.\n'
              '- Factor: from 3 to 30 m/ka the prodelta takes 22 to 27 %. '
              'With 1 m/ka the bed answers so slowly that 500 years are not '
              'enough (12 %, 24 % in the last century).\n'
              '- Mud: finer mud leaves the grid, coarser mud stays in '
              'the estuary. The prodelta gets less in both.\n'
              '- Half the time step changes little.',
        cellside=1000.0,
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves={},
        toml='[sediments]\n'
        '# 1, 0.1 mm: the older ground, everything that is there at the '
        'start. Taken as sand of the\n'
        '# same size as the river\'s (the estuary is mostly sand, Harris et '
        'al. 1993), but firmer: see\n'
        '# critical_velocity. The river brings none\n'
        '# 2, 0.1 mm: the mean size of the bed load of the river (Harris et '
        'al. 1996)\n'
        '# 3, 0.035 mm: not a measured grain size. It is the grain that '
        'settles '
        'at 1 mm/s, the speed\n'
        '# measured for the mud in sea water at 0.4 g/l, the mean of the '
        'river (Wolanski et al.\n'
        '# 1995, fig. 7, read from the plot). Faster in thicker sea water, '
        'slower in fresh water:\n'
        '# NOTE.md shows other sizes. The grains measure 0.005 mm in '
        'suspension (Wolanski et al. 1995)\n'
        '# and 0.007 to 0.018 mm on the prodelta (Harris et al. 1993)\n'
        'diameters = [0.1, 0.1, 0.035]  # mm\n'
        'base_fractions = [1, 0, 0]\n' +
        _time(0.01, 50, 0) +
        '[tide]\n'
        '# 2.46 m, derived: 2 x the root of the summed squares of the '
        'amplitudes of M2, S2, N2, K1, K2\n'
        '# and O1 at Umuda Island (0.921, 0.590, 0.419, 0.305, 0.160, 0.147 '
        'm; Canestrelli et al.\n'
        '# 2010, fig. 3). The tide is 4 m at spring and 1 m at neap tides '
        '(Wolanski et al. 1995)\n'
        'range = 2.46  # m\n'
        '# ASSUMED: how fast the bed gives way; NOTE.md shows 1, 3, 10 and '
        '30\n'
        'factor = 10  # m/ka\n'
        '# River sediment 0.5 m/s: the mud of the bed starts to erode '
        '(Wolanski et al. 1995); ASSUMED\n'
        '# the same for the sand.\n'
        '# Older ground 1 m/s: ASSUMED, not measured for the Fly. Chosen '
        'because its channels keep\n'
        '# about 1 m/s and their area. With the drag that makes 0.5 m/s 0.3 '
        'Pa (Canestrelli et al.\n'
        '# 2010) it is 1.2 Pa; 0.1 to 5 Pa are usual (Winterwerp et al. '
        '2012). Firm ground is known\n'
        '# there: compacted fine sand in cores, clays under the sand banks '
        '(Harris et al. 1993)\n'
        'critical_velocity = [1, 0.5, 0.5]  # m/s, per sediment\n'
        '[[channel]]  # Fly River\nfactor = 1\n'
        '# water: mean 6500 m3/s, varying by only 25 % with the seasons, so '
        'it stands for the whole\n'
        '# year (Wolanski et al. 1997, as cited by Harris et al. 2004)\n'
        'flood_share = 1\n' +
        MEASURED + ' 85 Mt/a, 10 % of it bed\n'
        '# load, taken as the sand (Harris et al. 1993, 1996), the load '
        'before the mine;\n'
        '# ASSUMED: 2650 kg/m3 and porosity 0.4\n'
        'sources = [  # x (m), y (m), water (m3/s), sediment of each type '
        '(m3/s)\n' + row + ']\n'
        '[provenance]  # tells the river\'s own sediment from the older '
        'ground the tides rework\n'
        'basement = "old_ground"\nchannel = ["river"]\n')


@example
def strandplain_drift():
    z = profile([0, 4, 12, 14, 16], [40, 0, -6, -30, -50]) + noise(0.3, 7, 6)
    src = [_river(1500, 300, 0.001, 0.009, 0.005)]
    return dict(
        title='Strandplain drift: wave-built shoreface fed by longshore drift',
        process='small river in the south, oblique swell from the south-east',
        analog='Nayarit strandplain, Pacific coast of Mexico',
        check='Shoreline prograding 1-3 km, most at the river and tapering '
              'downdrift to the north (asymmetric strandplain), sandy '
              'shoreface over offshore mud.',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves=_curves('disp_level'),
        toml=_sed(CLASTIC, [0.0, 0.5, 0.5]) + _time(2, 50, 0) +
        _disp(0.05) + _channel(src, comment='feeder river') +
        _wave(135, 1.5, 9, 1.0, 0.3))


# 3 ------------------------------------------------------------- carbonates
# Waves off Saadiyat, north-western sector (Hamza et al. 2018, table 4): middle
# of the class of the significant height (m), share of the time; the periods
# (s) are those of fig. 7, the longest with the highest waves (ASSUMED)
SAADIYAT = [(0.125, 3.5, 0.0723), (0.375, 3.5, 0.0559), (0.75, 5.0, 0.0701),
            (1.25, 6.7, 0.0353), (1.75, 7.5, 0.0038), (2.25, 7.5, 0.0006)]


@example
def ooid_ramp():
    # Shore at 1 km; 2, 5 and 10 m of water 0.7, 1.25 and 2.9 km off it
    # (Loreau and Purser 1973, fig. 9), then 35 cm/km
    z = profile([0, 1, 1.7, 2.25, 3.9, 16],
                [1.5, 0, -2, -5, -10, -14.24]) + noise(0.1, 8, 6)
    sea = [[0, 0.2], [0.5, 0.2], [1.8, 1], [3.1, 1], [5.8, 0], [7.1, 0]]
    waves = ''.join(
        f'[[wave]]  # {h:g} m high, {100 * f:.2f} % of the time\n'
        'factor = 1\n'
        f'sed_factor = {f:g}\n'
        f'sources = [[90, {h / 2:g}, {t:g}]]  # azimuth (deg), amplitude (m), '
        'period (s)\n' for h, t, f in SAADIYAT)
    return dict(
        title='Ooid ramp: carbonate ramp without a rim',
        process='open coast swept by the waves of the north-western wind, over '
                'the last 7.1 thousand years: ooids grow in less than 3 m of '
                'water, skeletal sand down to the end of the grid; the waves '
                'carry both down the slope; sea level rises 1 m above '
                'today\'s and falls back',
        analog='Ooid sands of western Sabkha Matti near Sila, Abu Dhabi, '
               'Persian Gulf (Loreau and Purser 1973, pp. 288-290, figs. 8 '
               'and 9)',
        check='A gentle ramp without a rim, with a shoal of ooid sand along '
              'the shore. At the end the water is 2, 5 and 10 m deep at 0.9, '
              '1.25 and 6.0 km from the shore (map: 0.7, 1.25 and 2.9 km). '
              'Ooids make up 94 % of the top 10 cm in less than 1 m of water, '
              '89 % at 1-2 m, 80 % at 2-5 m and 5 % at 5-10 m (nature: '
              'nearly pure on a flat 0.5 km wide down to about 2 m, then '
              'rapidly skeletal sand; 10-90 % at 2-5 m on the tidal delta '
              'near Abu Dhabi). The deposit is at most 4.8 m thick (mean '
              'along the coast) and thinner than 2 m in 90 % of the sea '
              '(nature: up to about 10 m, large areas less than 2 m; Kassler '
              '1973). Steepest slope 0.5 degrees (mean along the coast; 1.3 '
              'between two cells).\n\n'
              '**What is put in and what comes out.** Put in: the sea floor '
              'at the start is today\'s, so the agreement of the 2 and 5 m '
              'contours proves little; the depths where ooids grow are '
              'given. The thickness follows from the ASSUMED growth rates: '
              'with ooids at half and at twice the rate it is 4.0 and 5.9 m. '
              'Results: the ooids stay in a belt along the shore, the '
              'ooid share falls with depth, and the front of the shoal '
              'steepens from 0.3 to 0.5 degrees but builds no rim. The shore ends 1.0 km farther out; this '
              'comes from the fall of sea level: with today\'s sea level '
              'throughout it does not move, and without growth it goes back '
              '0.3 km.\n\n'
              '**Limits.** The 10 m contour ends at twice its distance on '
              'the map: the floor there is nearly flat, and 1.4 m of skeletal '
              'sand moves the contour far. At 2-5 m there are more ooids than '
              'the rapid change at Sila suggests. The front of the shoal '
              'becomes uneven along the coast (its 3 m contour by 0.5 km), '
              'from the small relief of the start and waves that come '
              'exactly square to the coast; with waves at 45 degrees it stays '
              'straight. No tide, no currents along the coast, no wind-blown '
              'sand, no mud. The well-known ooid shoals of eastern Abu Dhabi '
              'are not used: they lie on tidal deltas, which need tides and '
              'inlets.\n\n'
              '**Measured inputs.** Distances of the 2, 5 and 10 m contours: '
              'read from fig. 9 of Loreau and Purser (1973). Slope farther '
              'out 35 cm/km (Purser and Seibold 1973, p. 3). Ooids 0.35 mm '
              '(0.3-0.4 mm on the flat, Loreau and Purser). Skeletal sand '
              '0.5 mm: the limit between the medium and the coarse shell '
              'sands of Wagner and van der Togt (1973, types 1 and 2). Ooids '
              'in less than 3 m of water (Wagner and van der Togt, p. 140). '
              'Sea level: 0.2 m above today\'s 7.1-6.9 thousand years ago, at '
              'least 1 m after 5.3-4.6, today\'s by 1.4-1.2 (Lokier et al. '
              '2015). Waves: heights and their share of the time in the '
              'north-western sector, measured in 6 m of water off Saadiyat '
              '(Hamza et al. 2018, table 4), one group for each class.\n\n'
              '**ASSUMED.** Growth 1.0 m/ka for ooids and 0.2 m/ka for '
              'skeletal sand (no source gives a rate; not fitted). The sea '
              'floor of 7.1 thousand years ago is today\'s. Land rising 1.5 m '
              'in 1 km; relief of 0.1 m. Sea level straight between the '
              'dates, 1 m from 5.3 to 4.0 thousand years ago (1 m is a '
              'minimum). Ooids grow fully from 0.5 to 2 m of water; skeletal '
              'sand fully from 2 m to 20 m, the wave base (Purser and Seibold '
              '1973), and none below 36 m. The waves of Saadiyat, some 270 km '
              'to the east, hold at Sila and in deep water; they come square '
              'to the coast; the highest waves have the longest periods; '
              'waves from other directions are left out.\n\n'
              '**Sources.** Purser, B.H. (ed.) 1973, The Persian Gulf, '
              'Springer, doi:10.1007/978-3-642-65545-6 (chapters by Kassler, by Loreau and Purser, by Purser '
              'and Seibold, and by Wagner and van der Togt). Lokier et al. '
              '2015, Quaternary Research, doi:10.1016/j.yqres.2015.04.007. '
              'Hamza et al. 2018, Water 10, 985, doi:10.3390/w10080985.',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves={'sealevel': (sea, 'sea level (time ka, level m); 0 is '
                             '7.1 ka ago'),
                'ooid_level': ([[-3, 0], [-2, 1], [-0.5, 1], [0, 0]],
                               'growth of ooids vs elevation above sea level '
                               '(m)'),
                'skeletal_level': ([[-36, 0], [-20, 1], [-2, 1], [0, 0]],
                                   'growth of skeletal sand vs elevation '
                                   'above sea level (m)')},
        toml='[sediments]  # ooids, skeletal sand\n'
        'diameters = [0.35, 0.5]  # mm\nbase_fractions = [0, 1]\n' +
        _time(0.1, 71, 0, 'sealevel') +
        '[wave_fronts]\ntransport = "average"\n' + waves +
        '[[growth]]  # ooids\nfactor = 1  # m/ka, ASSUMED\nsed_id = 1\n'
        'level_curve = { include = "{D}/curves/ooid_level.toml" }\n'
        '[[growth]]  # skeletal sand\nfactor = 0.2  # m/ka, ASSUMED\n'
        'sed_id = 2\n'
        'level_curve = { include = "{D}/curves/skeletal_level.toml" }\n')


TEXTS09 = dict(
    title=(
        'Windward rim: barrier reef in front of a lagoon'),
    process=(
        'a barrier reef facing the trade wind grows for 8.3 thousand years '
        'on an older, drowned limestone while the sea rises 8 m; reef grows'
        ' only where the fastest waves at the bed, those of rare storms, '
        'are fast enough to keep sediment off it, and sand settles '
        'elsewhere; the waves carry loose reef sand behind the crest'),
    analog=(
        'Belize barrier reef at Carrie Bow Cay (Ruetzler and Macintyre '
        '1982; Shinn et al. 1982; Gischler and Hudson 2004)'),
    check=(
        'A reef with a steep front that reaches the sea, a sand flat behind'
        ' it, and a lagoon that deepens to the west. The report gives '
        'places in metres along the measured transect (0 is 2.74 km from '
        'the west edge of the grid). The bed lies less than 1 m deep for '
        '534 m behind the front of the crest, then slopes to 4.1 m of water'
        ' 1 km and 14.8 m 2 km behind it. The top metre of the flat is 77 %'
        ' loose sand (nature: sand and rubble); at the crest 31 % is loose '
        '(cores: 31 %, put in).\n\n'
        '**What does not agree.** The front of the crest lies at 444 m, 170'
        ' m too far seaward (nature: 275 m). There is no water over core '
        'RC1, where nature has 6.7 m, and 2.9 m instead of 10 m at 480 m. '
        'Seaward of 540 m the reef drowns: 33.5 m of water at 595 m, where '
        'nature has a sand trough 23 m deep, and no outer ridge (nature: '
        '12-14 m deep at 625-645 m). Cells of 25 m are too large for that '
        'ridge: with 12.5 m the bed at the shelf edge is steeper than 30 '
        'degrees, reef grows there, and a ridge one cell wide stands 11 m '
        'above the bed behind it, 23 m deep at 648 m. The flat is more than'
        ' twice too wide (nature: about 200 m) and lies at sea level. The '
        'lagoon is 17.5 m deep at the west edge (core CB2, close to it: 7.3'
        ' m). No waves pass the crest (another model for this reef: 12-21 %'
        ' of their height). The reef top under the cay reaches the sea 4.8 '
        'thousand years ago; 21 of the 36 dated corals of the barrier lie '
        'below it, as a coral must, and 15 above it, by up to 5.3 m.\n\n'
        '**What the speed curve does.** Without it '
        '(`variants/no_speed_curve.toml`) the crest is at the same place, '
        'the flat reaches to the west edge and there is no lagoon; the bed '
        'at 595 m comes up to 12.9 m. With it reef grows where the storm '
        'moves the water at the bed faster than 0.6 m/s, and quiet sand '
        'settles elsewhere. Behind the reef and on the deep outer slope the'
        ' water is slower. Without the storm no reef reaches the sea.\n\n'
        '**What is put in and what comes out.** Put in: the older limestone'
        ' with its edge, sea level, the growth rate, its decrease with '
        'depth, the limits of speed, the waves, and the shares of bound '
        'reef and loose sand. No map says where the reef is. Results: the '
        'place of the crest, the flat, the lagoon, the loose sand on the '
        'flat. The crest stays at 422-445 m with half the time step, cells '
        'of 50 and 12.5 m, usual waves from 52 or 97 degrees or of 1.4 m '
        'and 6.8 s, and another older surface behind the reef. It lies at '
        '445 m with a limit of 0.5 m/s and at 360 m with 0.8 m/s; at 311 m '
        'with a storm of 3 m and 7.5 s; at 335 m if the speeds of the paper'
        ' are those of the root-mean-square wave; at 228 m with a surface '
        'rate of 3.25 m/ka and 536 m with 7.8 m/ka. The depth of the lagoon'
        ' in the west depends on the ASSUMED older surface: 12.5 m at the '
        'west edge if that is level and 7.5 m if it rises to 10.8 m.\n\n'
        '**Measured inputs.** Older limestone: 15.7 m deep under the cay; '
        'not reached at 25.0 m in core RC1, 60 m seaward of the crest '
        '(Shinn et al. 1982, table 5); at least 35 m deep under the sand '
        'trough (23 m of water, more than 12 m of sand); shelf edge at 645 '
        'm (Ruetzler and Macintyre 1982); slopes below it from James and '
        'Ginsburg (1979). Sea level: solid line of fig. 5 of Gischler and '
        'Hudson (2004), digitised. Growth 4.9 m/ka at the surface: the mean'
        ' of their 10 pairs of dates from 5 m of water or more, each '
        'divided by the growth law at its depth; 68.7 % corals and cemented'
        ' rock, 31.3 % loose (the same). Growth falls in a straight line '
        'from the surface to 0 at 51 m (coral Montastrea annularis at '
        'Carrie Bow Cay, Graus and Macintyre 1982, p. 445). Sand of quiet '
        "water at a tenth of the reef's rate (Shinn et al. 1982, p. 73). "
        'Usual waves 1.0-1.5 m high, 4-5 s (Kjerfve 1982, p. 60), from 74.5'
        ' degrees (Burke 1982), 70 % of the time. Storm: the largest waves '
        'in 2005-2013 outside the hurricane season, 3.8 m and 9.1 s '
        '(Guannel et al. 2016, table 2). Friction of live coral 0.2 (the '
        'same, table 1). Limits of reef growth: below 0.6 m/s at the bed '
        'sediment covers it, above 4 m/s it is bare pavement, and on slopes'
        ' over 30 degrees no sediment stays (Graus and Macintyre 1989).\n\n'
        '**ASSUMED.** The limits of speed say where reefs occur; here '
        'growth is full between them and nothing outside. The wave height '
        'of the paper is the significant one. The limit of 4 m/s is never '
        'reached (at most 2.7 m/s). The storm lasts one of 14000 '
        'three-hourly records; its share of the time only matters for the '
        'sand it moves, because the fastest waves of all count for growth. '
        'It comes from the direction of the usual waves. The older surface:'
        ' at its least possible depth where a core or probe did not reach '
        'it, 21 m deep 3.1 km behind the cay, straight between; its slope '
        "below the edge is today's; relief 0.5 m. Bound reef does not move:"
        ' it is put in as blocks of 10 m. Loose sand 1 mm (medium sand to '
        'gravel in the grooves, no median given), sand of quiet water 0.18 '
        'mm (very fine to medium). The usual height is a significant one, '
        'so the run has 0.88 m as root-mean-square height. No hurricanes, '
        'tides or currents.\n\n'
        '**Sources.** Ruetzler, K. and Macintyre, I.G. (eds) 1982, '
        'Smithsonian Contributions to the Marine Sciences 12 (chapters by '
        'Ruetzler and Macintyre, by Kjerfve, by Shinn et al., by Graus and '
        'Macintyre, and by Burke). Graus, R.R. and Macintyre, I.G. 1989, '
        'Coral Reefs 8, 9-18. Gischler, E. and Hudson, J.H. 2004, '
        'Sedimentary Geology 164, 223-236. James, N.P. and Ginsburg, R.N. '
        '1979, International Association of Sedimentologists Special '
        'Publication 3 (extracts reprinted in 1990). Guannel, G. et al. '
        '2016, PLoS ONE 11, e0158094, doi:10.1371/journal.pone.0158094.'))


# The older limestone under the reef at Carrie Bow Cay: metres along the study
# transect of Ruetzler and Macintyre (1982, fig. 5; 0 in the lagoon, reef crest
# at 245-275 m, seaward positive) and height (m, today's sea level is 0).
# Measured: 15.7 m deep under the cay; not reached at 25.0 m in core RC1 (60 m
# seaward of the crest; Shinn et al. 1982, table 5); at least 35 m deep under
# the sand trough at 595 m (23 m of water and more than 12 m of sand); the edge
# at 645 m; from there today's slopes (James and Ginsburg 1979): 50 degrees to
# 65 m, a wall to 120 m, 37.5 degrees to 140 m and 25 degrees to 200 m, then 10
# degrees. The rest is ASSUMED: straight lines through the least depths, 21 m
# 3.1 km behind the cay, and that the slope was then as it is today
CARRIE_BOW_ROCK = ([-3010, 90, 335, 595, 645, 668.6, 670.2, 696.3, 825, 1960],
                   [-21, -15.7, -25, -35, -36.9, -65, -120, -140, -200, -400])
CARRIE_BOW_ZERO = 2740.0   # m from the west: the zero of the transect
# Sea level (ka before present, m), the solid line of Gischler and Hudson
# (2004, fig. 5), digitised; 0 today
BELIZE_SEA = [(8.5, -9.23), (8.3, -8.11), (8, -6.64), (7.5, -4.82),
              (7, -3.54), (6.5, -2.72), (6, -2.21), (5.5, -1.84), (5, -1.58),
              (4.5, -1.35), (4, -1.17), (3.5, -0.98), (3, -0.81),
              (2.5, -0.65), (2, -0.51), (1.5, -0.4), (1, -0.29),
              (0.5, -0.18), (0, 0)]
# m/ka at the surface: the mean of the 10 pairs of dates of Gischler and Hudson
# (2004, tables 1 and 2) that grew under 5 m of water or more, each divided by
# the growth law at its depth
REEF_RATE = 4.9
REEF_BOUND = 0.687   # corals and cemented rock; the rest is loose sand
LAGOON_RATE = 0.49   # m/ka, a tenth of the reef's (Shinn et al. 1982, p. 73)
# Speed of the waves at the bed (m/s) between which Caribbean reefs build, and
# the slope (degrees) above which no sediment stays, so that corals grow in
# slower water too (Graus and Macintyre 1989, fig. 1 and pp. 13-14). The step
# at 0.6 m/s is drawn as a short ramp up to their 0.62 m/s
REEF_SPEED = [[0.6, 0], [0.62, 1], [4, 1], [4, 0]]
REEF_SLOPE = 30


def carrie_bow_rock(cs=25.0, relief=0.5, seed=9):
    """The surface of the older limestone, with an ASSUMED relief (m, standard
    deviation) of about 100 m across"""
    nx, ny = round(4000 / cs), round(1000 / cs)
    x = np.arange(nx) * cs - CARRIE_BOW_ZERO
    r = smooth(np.random.default_rng(seed).standard_normal((nx, ny)), 6)
    return np.interp(x, *CARRIE_BOW_ROCK)[:, None] + r / r.std() * relief


@example
def windward_rim():
    sea = [[round(8.3 - t, 1), z] for t, z in BELIZE_SEA[1:]]

    def grow(name, rate, sed, curve, more=''):
        return (f'[[growth]]  # {name}\nfactor = {rate:.4g}  # m/ka\n'
                f'sed_id = {sed}\n'
                'level_curve = { include = "{D}/curves/reef_level.toml" }\n'
                f'bed_speed_curve = {{ include = "{{D}}/curves/{curve}.toml" '
                '}\n' + more)
    slope = f'bed_speed_slope = {REEF_SLOPE}  # degrees\n'
    reef = (grow('bound reef', REEF_RATE * REEF_BOUND, 1, 'reef_speed',
                 slope),
            grow('loose sand of the reef', REEF_RATE * (1 - REEF_BOUND), 2,
                 'reef_speed', slope))
    lagoon = grow('sand of quiet water', LAGOON_RATE, 3, 'quiet_speed')
    # the same without the speed curves, for the variant
    path = 'examples/09_windward_rim'
    free = {g.replace('{D}', path): '\n'.join(
        k for k in g.replace('{D}', path).split('\n') if 'speed' not in k)
        for g in reef}
    return dict(
        TEXTS09,
        cellside=25.0,
        maps={'bathymetry': ('BATHYMETRY', carrie_bow_rock())},
        curves={'sealevel': (sea, 'sea level (time ka, level m); 0 is 8.3 ka '
                             'ago (Gischler and Hudson 2004, fig. 5)'),
                'reef_level': ([[-51, 0], [0, 1], [0, 0]], 'growth vs '
                               'elevation above sea level (m): the straight '
                               'line of Graus and Macintyre (1982)'),
                'reef_speed': (REEF_SPEED, 'growth of the reef vs the speed '
                               'of the waves at the bed (m/s): Graus and '
                               'Macintyre (1989)'),
                'quiet_speed': ([[0.6, 1], [0.62, 0]], 'sand of quiet water '
                                'vs the speed of the waves at the bed (m/s): '
                                'where the reef does not grow')},
        variants={'no_speed_curve': (
            [], 'the reef grows alike in quiet and in rough water',
            {**free, '\n' + lagoon.replace('{D}', path): ''})},
        toml='[sediments]  # bound reef (blocks no wave moves), loose reef '
        'sand, sand of quiet water\n'
        'diameters = [10000, 1, 0.18]  # mm\nbase_fractions = [1, 0, 0]\n' +
        _time(0.1, 83, -8.11, 'sealevel') +
        '[wave_fronts]\ntransport = "shoreface"\nfriction = 0.2  # live '
        'coral\n'
        '[[wave]]\nfactor = 0.7  # share of the time\nsed_factor = 1\n'
        'sources = [[74.5, 0.442, 4.5]]  # azimuth (deg), amplitude (m): '
        'root-mean-square height 0.884 m = 1.25 m / 1.414, period (s)\n'
        '[[wave]]  # the largest waves outside hurricanes\n'
        'factor = 7.1e-5  # share of the time: 1 of 14000 records\n'
        'sed_factor = 1\nsources = [[74.5, 1.344, 9.1]]  # '
        'root-mean-square height 2.687 m = 3.8 m / 1.414\n' +
        ''.join(reef) + lagoon)


@example
def lagoon_ring():
    r = np.hypot(XK - 8, YK - 5)
    # summit platform at -18 m ringed by a shallow rim
    z = np.interp(r, [0, 2.6, 3.1, 3.5, 4.2, 7, 12],
                  [-18, -16, -6, -6, -60, -600, -1500])
    z += noise(0.3, 10, 6)
    tect = np.interp(r, [0, 12], [1.0, 0.6])     # subsiding volcano
    sl = [[0, 0], [100, 10]]
    return dict(
        title='Lagoon ring: atoll on a subsiding volcanic cone',
        process='thermal subsidence, carbonate growth by depth and wave '
                'energy, swell from all sides',
        analog='Enewetak / Bikini atolls, Marshall Islands',
        check='Ring-shaped reef keeping up at sea level, deeper central '
              'lagoon with fine sediment, steep outer flanks; windward side '
              'better developed.',
        maps={'bathymetry': ('BATHYMETRY', z), 'subsidence': ('TECTONICS',
                                                              tect)},
        curves={**_curves('disp_level', 'carb_level', 'carb_energy'),
                'sealevel': (sl, 'sea level (time ka, level m)')},
        toml=_sed(MIXED, [0.0, 0.2, 0.8, 0.0]) + _time(2, 50, 0, 'sealevel')
        + _disp(0.03) + _wave([90, 0, 180, 270], 1.5, 10) +
        _growth(1.0, 4, energy=True) +
        '[[tectonics]]\nfactor = -0.3  # m/ka, subsidence\n'
        'map = "{D}/maps/subsidence.grid"\n')


@example
def reef_versus_river():
    z = profile([0, 4, 13, 14, 16], [40, 0, -30, -150, -300]) + \
        noise(0.3, 11, 6)
    gmap = 1.0 - 0.95 * np.exp(-((YK - 3.0) / 2.0) ** 2) * \
        np.clip((10 - XK) / 6, 0, 1)                  # turbid water near river
    src = [_river(3000) + [0.0]]  # no carbonate from the river
    return dict(
        title='Reef versus river: mixed carbonate-siliciclastic shelf',
        process='river in the south, reef growth suppressed in its turbid '
                'plume (growth map)',
        analog='Central Great Barrier Reef shelf (Burdekin River), Australia',
        check='Clastic wedge in the south, carbonate in clear water to the '
              'north, a reef at the shelf break, interfingering at the '
              'clastic-carbonate boundary.',
        maps={'bathymetry': ('BATHYMETRY', z), 'clarity': ('GROWTH', gmap)},
        curves=_curves('disp_level', 'carb_level', 'carb_energy'),
        toml=_sed(MIXED, [0.0, 0.4, 0.6, 0.0]) + _time(2, 50, 0) +
        _disp(0.03) + _channel(src, comment='river') +
        _wave(90, 1.5, 9) + _growth(0.5, 4, energy=True, gmap='clarity'))


@example
def pinnacle_field():
    z = profile([0, 16], [-10, -35]) + noise(0.5, 12, 6)
    seeds = [(3, 2.5), (5, 7.5), (7.5, 4.5), (10, 1.8), (10.5, 7.8),
             (13, 5.2), (4.2, 5.0), (8.5, 8.8)]
    hill = sum(gauss(x, y, 0.45) for x, y in seeds)
    z += 6 * hill                                     # knolls on the ramp
    gmap = np.clip(hill * 1.2, 0.05, 1.0)             # reef seeds
    sl = [[0, 0], [100, 30]]
    return dict(
        title='Pinnacle field: isolated reefs on a drowning ramp',
        process='fast relative rise, growth only where reef seeds exist',
        analog='Silurian pinnacle reefs of the Michigan Basin; modern '
               'pinnacles of the South China Sea',
        check='Steep-sided isolated build-ups that keep up with sea level '
              'while the ramp between them drowns and gets only thin mud.',
        maps={'bathymetry': ('BATHYMETRY', z), 'reef_seeds': ('GROWTH', gmap)},
        curves={**_curves('disp_level', 'carb_level'),
                'sealevel': (sl, 'sea level (time ka, level m)')},
        toml=_sed(MIXED, [0.0, 0.3, 0.7, 0.0]) + _time(2, 50, 0, 'sealevel')
        + _disp(0.02) + _growth(2.0, 4, gmap='reef_seeds'))


# 4 -------------------------------------------------------------- deepwater
def _slope(seed, brk=4.0, shelf=0.002, slope=0.05, rise=0.008):
    zb = -10 - shelf * 1000 * brk
    zt = zb - slope * 1000 * 3.0
    z = profile([0, brk, brk + 3.0, 16],
                [-10, zb, zt, zt - rise * 1000 * (16 - brk - 3.0)])
    return z + noise(0.5, seed, 6)


# Navy Fan, km from the south-west corner of the map. Depths (m): points read
# by eye off the 10 m contours of Normark and Piper (1984, fig. 2); below 1890
# in the north-west basin and in the middle of the south-west basin, where the
# figure has no contour, ASSUMED so that the floor falls less than 1:500.
NAVY_DEPTHS = {
    1650: [
        (51.08, 30.81)],
    1665: [
        (47.42, 30.81)],
    1685: [
        (46.08, 31.13)],
    1700: [
        (42.26, 35.48), (42.31, 34.41), (42.04, 33.6), (40.97, 33.06),
        (41.51, 32.58), (42.2, 31.99), (43.01, 31.51), (44.62, 31.94),
        (45.43, 31.83), (45.16, 31.51), (44.62, 31.67), (43.66, 31.08),
        (41.67, 31.24), (41.02, 30.75), (41.02, 30.38), (41.67, 30.11),
        (41.13, 28.76)],
    1710: [
        (41.83, 35.48), (41.83, 34.3), (40.86, 33.49), (39.95, 32.96),
        (40.59, 32.42), (43.17, 31.24), (41.67, 31.34), (40.59, 30.54),
        (40.43, 30.11), (40.81, 29.03)],
    1720: [
        (41.45, 36.02), (41.4, 34.68), (40.32, 33.6), (39.68, 32.96),
        (40.32, 32.26), (41.13, 31.88), (40.59, 31.29), (39.89, 30.48),
        (40.22, 29.3), (39.25, 28.49)],
    1730: [
        (40.48, 36.45), (40.54, 35.22), (39.52, 34.14), (38.92, 33.06),
        (39.09, 32.26), (39.78, 32.04), (39.09, 31.83), (38.6, 31.08),
        (39.14, 29.57), (38.44, 28.23)],
    1740: [
        (40, 36.29), (39.89, 35.38), (39.35, 34.78), (38.71, 33.76),
        (37.96, 33.06), (38.28, 32.37), (38.01, 32.15), (37.9, 30.91),
        (37.74, 30.11), (37.96, 28.76)],
    1750: [
        (38.17, 36.45), (38.17, 34.95), (37.74, 33.87), (36.88, 33.6),
        (37.58, 32.74), (37.04, 32.26), (36.77, 31.45), (36.13, 30.65),
        (33.87, 30.05)],
    1760: [
        (37.42, 36.29), (37.42, 34.14), (36.29, 33.76), (36.13, 33.33),
        (36.88, 32.74), (36.18, 32.53), (35.86, 31.18), (35.48, 30.65),
        (34.14, 30.38)],
    1770: [
        (36.88, 36.45), (36.45, 34.68), (35.48, 34.25), (34.89, 33.6),
        (35.7, 32.96), (34.68, 32.53), (34.62, 31.18), (34.84, 30.43),
        (33.76, 30.48)],
    1780: [
        (35.48, 36.83), (35.86, 36.29), (34.95, 35.32), (34.41, 33.98),
        (34.52, 33.6), (34.03, 32.96), (34.57, 32.8), (34.19, 32.15),
        (34.14, 30.97)],
    1790: [
        (34.95, 37.1), (34.25, 35.48), (33.55, 34.41), (33.92, 33.44),
        (33.39, 32.69), (34.41, 32.9), (33.98, 32.37), (32.58, 31.88),
        (32.69, 31.61)],
    1800: [
        (34.25, 37.63), (33.49, 35.48), (32.85, 34.52), (33.06, 33.87),
        (32.31, 33.71), (31.99, 32.53), (32.26, 31.4), (33.01, 31.56),
        (32.53, 30.91), (32.31, 30.27)],
    1810: [
        (32.9, 37.63), (32.58, 35.75), (32.26, 34.68), (31.67, 33.76),
        (31.4, 32.26), (31.61, 31.45), (32.2, 30.91), (31.51, 30.38),
        (31.34, 29.57), (33.33, 29.57), (34.68, 28.49)],
    1820: [
        (32.1, 37.47), (31.4, 36.02), (31.51, 34.95), (30.91, 33.6),
        (30.54, 32.53), (31.08, 31.61), (31.18, 30.91), (30.48, 30.54),
        (30.32, 29.57), (31.72, 28.49), (32.15, 28.98), (33.6, 27.9),
        (35.48, 27.69)],
    1830: [
        (31.08, 37.63), (30.22, 36.02), (30.54, 35.48), (30.91, 34.95),
        (30.38, 34.3), (30.32, 33.6), (29.52, 32.26), (29.84, 30.91),
        (29.35, 29.57), (30.11, 28.39), (31.18, 27.9), (32.26, 28.28),
        (33.87, 26.94), (35.75, 27.26)],
    1840: [
        (30.11, 37.85), (29.57, 36.83), (29.68, 35.75), (29.03, 34.68),
        (29.3, 34.14), (28.92, 33.06), (28.6, 31.99), (28.71, 30.91),
        (28.33, 29.57), (29.57, 27.96), (30.91, 27.26), (31.45, 26.61),
        (32.8, 26.13), (35.75, 26.61)],
    1850: [
        (28.49, 40.32), (29.35, 38.71), (28.87, 37.63), (28.82, 36.29),
        (28.17, 34.95), (27.85, 33.87), (28.23, 32.8), (26.99, 31.72),
        (26.83, 30.38), (28.23, 27.96), (29.57, 26.88), (30.38, 26.08),
        (32.8, 24.19), (32.8, 23.39)],
    1860: [
        (27.69, 41.94), (28.49, 39.52), (28.6, 38.71), (27.26, 37.1),
        (27.2, 35.75), (26.77, 34.68), (26.4, 33.76), (26.77, 32.69),
        (25.54, 31.45), (25.81, 29.84), (27.42, 27.15), (29.03, 25.81),
        (30.75, 24.19), (30.65, 22.31)],
    1870: [
        (26.34, 42.47), (28.12, 39.25), (26.72, 38.17), (26.34, 36.83),
        (25.11, 34.95), (25.54, 33.98), (25.27, 33.33), (24.25, 32.53),
        (24.46, 30.65), (25.27, 29.03), (26.34, 26.34), (28.23, 24.57),
        (26.88, 23.55), (25.27, 21.77)],
    1880: [
        (24.46, 44.89), (26.45, 43.01), (26.51, 40.86), (25.54, 38.98),
        (24.73, 37.1), (23.92, 36.02), (23.12, 34.41), (22.96, 35.48),
        (22.04, 29.41), (23.92, 27.96), (24.46, 26.34), (25.91, 24.73),
        (25.27, 22.58)],
    1890: [
        (23.92, 44.62), (24.09, 41.4), (23.92, 39.78), (23.23, 38.82),
        (22.31, 40.32), (21.77, 28.71), (22.85, 26.88), (24.46, 24.73),
        (24.46, 22.58)],
    1892: [
        (15.59, 53.23), (15.05, 51.61), (18.82, 50), (20.97, 47.85),
        (19.35, 47.31), (22.58, 45.7), (20.43, 43.55)],
    1900: [
        (19.35, 27.1), (20.97, 27.96), (21.77, 26.34), (23.12, 23.92),
        (23.44, 22.58), (22.31, 21.88)],
    1910: [
        (17.58, 26.61), (20.16, 26.72), (21.24, 25.81), (21.51, 23.66),
        (20.7, 22.31)],
    1920: [
        (16.67, 27.42), (17.2, 26.45), (18.98, 25.27), (18.55, 24.19),
        (16.67, 23.12), (16.45, 22.04), (16.94, 20.97), (12.37, 24.19),
        (12.37, 18.82), (13.98, 13.44), (16.67, 8.06), (9.14, 6.99),
        (16.4, 13.44)],
}
# Edge of the fan (same figure), open to the canyon in the east
NAVY_EDGE = [
    (14.84, 54.14), (15.59, 53.66), (19.35, 51.08), (22.58, 47.31),
    (26.08, 43.55), (28.49, 40.86), (30.11, 38.71), (31.18, 37.74),
    (34.14, 37.53), (37.1, 36.56), (40.86, 36.51), (41.61, 36.34),
    (42.47, 34.95), (43.01, 33.33), (43.55, 32.74), (45.7, 32.15),
    (47.42, 31.4), (51.08, 31.4), (51.08, 30.22), (47.58, 30.22),
    (46.24, 30.54), (45.16, 31.24), (44.35, 31.29), (43.28, 30.65),
    (42.47, 29.57), (40.86, 28.49), (37.63, 27.9), (36.83, 28.76),
    (34.95, 30.38), (33.33, 31.08), (32.74, 30.75), (32.74, 30.38),
    (34.95, 28.76), (36.02, 27.42), (36.18, 25.81), (35.48, 24.46),
    (34.95, 23.98), (32.8, 23.28), (30.11, 21.67), (27.69, 22.96),
    (26.88, 22.58), (24.73, 21.77), (22.04, 21.83), (19.35, 21.24),
    (17.74, 19.62), (17.47, 17.2), (16.4, 15.86), (18.82, 11.83), (19.89, 8.6),
    (16.83, 5.38), (7.96, 6.34), (9.14, 9.14), (11.29, 11.83), (11.56, 15.59),
    (10.75, 24.19), (10.75, 30.65), (11.29, 32.37), (11.72, 32.26),
    (11.83, 29.57), (12.9, 28.76), (14.78, 28.49), (16.13, 27.53),
    (18.82, 27.31), (21.51, 29.57), (22.58, 30.11), (22.85, 32.26),
    (22.69, 35.48), (22.15, 38.71), (20.43, 41.94), (19.35, 45.7),
    (18.55, 46.77), (14.52, 51.08), (14.25, 52.15)]
# Channel down the active system: x, y, depth of its floor (m), width (m; Normark
# and Piper 1984, fig. 1; between their sections ASSUMED)
NAVY_CHANNEL = [
    (51.08, 30.81, 1650, 700), (47.42, 30.81, 1665, 700),
    (45.43, 31.67, 1700, 710), (43.17, 31.24, 1712, 1000),
    (41.13, 31.88, 1722, 900), (39.78, 32.04, 1732, 840),
    (38.28, 32.37, 1742, 840), (37.58, 32.74, 1752, 700),
    (36.88, 32.74, 1762, 600), (35.7, 32.96, 1772, 430),
    (34.84, 32.58, 1783, 430), (34.09, 31.94, 1794, 430),
    (33.12, 31.45, 1803, 450), (32.2, 30.91, 1812, 450),
    (31.18, 30.86, 1821, 450), (30.11, 30.81, 1828, 450)]


def navy_floor(cs=250.0):
    """(elevation (m), is it fan) of Navy Fan on cells of cs m. Between the
    points linear over triangles; the channel cut in at least three cells of
    125 m wide; beside the fan basin sides of 50 m/km (ASSUMED, about the
    slope of the contours there)"""
    from matplotlib.path import Path
    from matplotlib.tri import LinearTriInterpolator, Triangulation
    nx, ny = int(51000 / cs), int(57000 / cs)
    x = (np.arange(nx) + 0.5)[:, None] * cs / 1000 * np.ones((1, ny))
    y = np.ones((nx, 1)) * (np.arange(ny) + 0.5)[None, :] * cs / 1000
    p = np.array([(a, b, d) for d, v in NAVY_DEPTHS.items() for a, b in v],
                 float)
    z = LinearTriInterpolator(Triangulation(p[:, 0], p[:, 1]), p[:, 2])(x, y)
    out = np.ma.getmaskarray(z)
    z = np.ma.filled(z, 0.0)
    for i, j in zip(*np.nonzero(out)):      # outside the points: the nearest
        z[i, j] = p[np.argmin((p[:, 0] - x[i, j]) ** 2 +
                              (p[:, 1] - y[i, j]) ** 2), 2]
    fan = Path(NAVY_EDGE).contains_points(
        np.c_[x.ravel(), y.ravel()]).reshape(nx, ny)
    z = smooth(z, max(1, round(2 * (250.0 / cs) ** 2)))
    q = np.pad(fan, 1)
    rim = np.argwhere(fan & ~(q[:-2, 1:-1] & q[2:, 1:-1] & q[1:-1, :-2] &
                              q[1:-1, 2:]))
    for i, j in np.argwhere(~fan):
        d = ((rim - (i, j)) ** 2).sum(axis=1)
        k = int(np.argmin(d))
        z[i, j] = z[tuple(rim[k])] - 50.0 * math.sqrt(d[k]) * cs / 1000
    for (xa, ya, da, wa), (xb, yb, db, wb) in zip(NAVY_CHANNEL[:-1],
                                                  NAVY_CHANNEL[1:]):
        dx, dy = xb - xa, yb - ya
        s = np.clip(((x - xa) * dx + (y - ya) * dy) / (dx * dx + dy * dy),
                    0, 1)
        off = 1000 * np.hypot(x - xa - s * dx, y - ya - s * dy)      # m
        z = np.where(off <= max((wa + wb) / 4, 187.5),
                     np.maximum(z, da + s * (db - da)), z)
    return -z, fan


NAVY_AREAS = ('upper fan', 'NW middle and lower fan', 'NW basin',
              'SW middle and lower fan', 'SW basin')
# Volume of the two measured beds in them, 1e6 m3 with pores, sand and mud
# (Bowen et al. 1984, table 1; trace: 0)
NAVY_BEDS = {'I': ((0, 0, 0, 0.6, 0), (1.5, 7, 12, 1.5, 0)),
             'II': ((0.9, 8, 0, 4.8, 0), (0.9, 4, 10, 3.6, 0))}


def navy_areas(fan, cs=250.0):
    """1 to 5: the areas of NAVY_AREAS, 0 off the fan; the lines between them
    read off Bowen et al. (1984, fig. 2)"""
    nx, ny = fan.shape
    x = (np.arange(nx) + 0.5)[:, None] * cs / 1000
    y = (np.arange(ny) + 0.5)[None, :] * cs / 1000
    # west edge of the upper fan, along the spur ridge in the south
    upper = x > np.interp(y, [0, 31.02, 33.23, 36.67],
                          [32.67, 32.67, 34.6, 36.64])
    north = (y > np.interp(x, [23.23, 32.2], [30.02, 30.81])) & \
        ((x > 21) | (y > 36))  # not the north end of the south-west basin
    nw = (y - 39.14) * (25.86 - 22.69) > (x - 22.69) * (41.77 - 39.14)
    sw = (x < 18.71) | (y < 21.51)
    out = np.where(north, np.where(nw, 3, 2), np.where(sw, 5, 4))
    # east of the upper fan's edge and south of the ridge: middle fan
    ridge = (y < 31.02) & (y < np.interp(x, [32.67, 37.63], [31.02, 27.9]))
    return np.where(fan, np.where(upper & ~ridge, 1, out), 0)


# Fan sediments, mm: 0.105 (3.25 phi, sand laid beside the channel; Bowen et
# al. 1984) and two of mud with the settling speeds they use for the mud of
# the north-west fan and of its basin, 3e-3 and 1e-3 m/s
NAVY_GRAINS = [0.105, 0.0615, 0.0365]


def navy_flows():
    """{bed: (water (m3/s), sediment (m3/s of grains, each size), duration
    (s), width (m), thickness (m))} of the two measured flows at section 2 of
    Bowen et al. (1984)"""
    out = {}
    for bed, u, h, seconds in (('I', 0.75, 20.0, 5e5), ('II', 1.5, 10.0, None)):
        sand, mud = (sum(v) for v in NAVY_BEDS[bed])
        grains = 0.6e6 * np.array([sand, 0.3 * mud, 0.7 * mud])  # m3; the
        # split of the mud ASSUMED
        water = 1000.0 * h * u
        if seconds is None:  # from the concentration at Froude number 1
            c = u * u / (1.65 * 9.81 * h)
            seconds = float(f'{grains.sum() / (water * c):.3g}')
        out[bed] = (water, grains / seconds, seconds, 1000.0, h)
    return out


TEXTS13 = dict(
    title='Basin-floor lobes: Navy Fan',
    process=
        'seven turbidity currents in 10 000 years on the real sea floor of '
        'a small fan in 1650 to 1920 m of water, 204 x 228 cells of 250 m; '
        'the two youngest widespread beds are measured, the other flows are '
        'assumed to be like the sandy one',
    analog=
        'Navy Fan, California Borderland (Normark et al. 1979; Piper and '
        'Normark 1983; Bowen et al. 1984; Normark and Piper 1984)',
    check=
        '**Main result.** The two measured beds, each run alone on today\'s '
        'sea floor, land on the right parts of the fan in part only. The '
        'middle and lower fan in the north-west gets about what it has in '
        'nature (Turbidite I 10.3 against 7, Turbidite II 11.1 against 12 '
        'million m3). The basin beyond it gets a third of its mud, and five '
        'times too much of the sandy bed stays on the upper fan. The shares '
        'change with the cell size, so they are no fine measure.\n\n'
        '**Read this first.** The run starts from today\'s sea floor, which '
        'already holds these beds and the lobes. It shows where flows go on '
        'it and what they lay, not how the present lobes were built. No '
        'value was fitted to the result.\n\n'
        'Matches:\n\n'
        '- Both flows leave the channel at its first bend and go on '
        'north-west over the bank, as in nature (Bowen et al. call it flow '
        'stripping).\n'
        '- North-west middle and lower fan: Turbidite II 11.1 against 12, '
        'Turbidite I 10.3 against 7.\n'
        '- Turbidite I in the south-west, 2.1 against 2.1 (3.0 and 0.8 with '
        'other cells, so partly luck). Its mud is 7 cm thick on the '
        'north-west middle and lower fan (median); measured 3 to 10 cm.\n'
        '- Turbidite I at the first bend: 0.50 m/s, 20 m thick, 22 m3/s of '
        'sediment; Bowen et al. derive 0.70 m/s, 25 m and 15 m3/s.\n\n'
        'Misses:\n\n'
        '- **The north-west basin gets a third of its bed:** 3.7 against 12 '
        'and 3.6 against 10. The mud is 10 cm thick in its southern half; '
        'measured 40 to 55 cm.\n'
        '- **Too much of Turbidite II stays on the upper fan:** 9.0 against '
        '1.8, most of it in a heap up to 9.8 m high beside the inflow. The '
        'measured bed is centimetres to decimetres thick.\n'
        '- **Too little of Turbidite II in the south-west:** 3.0 against '
        '8.4.\n'
        '- **Some goes where nature has none:** 0.7 and 1.5 to the '
        'south-west basin, 3.2 and 4.1 up the basin sides, whose slope is '
        'assumed.\n'
        '- **The currents take in too much water:** on the north-west fan '
        'and in the basin they carry 4 and 7 times the water that Bowen et '
        'al. derive, and they are too wide.\n'
        '- **The history piles up too high:** 18 m near the second bend. In '
        'nature all beds of the last 10 000 years together are less than 2 '
        'm thick; in the run 1.7 % of the fan gets more than that from the '
        'six sandy flows.\n'
        '- **The history digs too deep:** up to 7.6 m, and more than 2 m over '
        '1.9 km2 at the first bend and upstream of it. In nature these '
        'currents changed the older shape of the fan only slightly (Piper '
        'and Normark 1983).\n\n'
        '**Each measured flow alone** (the two variants). Net volume with '
        'pores, million m3. Nature: Bowen et al. (1984, table 1).\n\n'
        '| | Upper fan | NW middle and lower fan | NW basin | SW middle and '
        'lower fan | SW basin | Beside the fan |\n'
        '|---|---|---|---|---|---|---|\n'
        '| Turbidite I, run | 2.5 | 10.3 | 3.7 | 2.1 | 0.7 | 3.2 |\n'
        '| nature | 1.5 | 7 | 12 | 2.1 | 0 | - |\n'
        '| Turbidite II, run | 9.0 | 11.1 | 3.6 | 3.0 | 1.5 | 4.1 |\n'
        '| nature | 1.8 | 12 | 10 | 8.4 | 0 | - |\n\n'
        '**The flow at the sections of Bowen et al.** (1984, table 4; they '
        'derive these numbers from the bed and the channel). Where the '
        'current of the run has divided, speed and thickness are means and '
        'width, water and sediment are sums. For Turbidite II they give '
        'only about 1.5 m/s in the upper valley, a thickness of less than '
        '10 m at the bend and 40 % leaving the channel there.\n\n'
        '| | Speed (m/s) | Thickness (m) | Width (m) | Water (m3/s) | '
        'Sediment (m3/s) |\n'
        '|---|---|---|---|---|---|\n'
        '| Turbidite I, first bend | 0.50 | 20 | 6900 | 64 000 | 22 |\n'
        '| nature | 0.70 | 25 | 800 | 14 000 | 15 |\n'
        '| Turbidite I, north-west fan | 0.34 | 34 | 14 600 | 160 000 | 15 |\n'
        '| nature | 0.32 | 15 | 8000 | 38 000 | 16 |\n'
        '| Turbidite I, north-west basin | 0.20 | 71 | 20 700 | 280 000 | 6 '
        '|\n'
        '| nature | 0.12 | 75 | 3000 | 38 000 | 14 |\n'
        '| Turbidite II, first bend | 1.17 | 18 | 4500 | 80 000 | 174 |\n'
        '| Turbidite II, north-west fan | 0.72 | 30 | 14 600 | 280 000 | '
        '124 |\n'
        '| Turbidite II, north-west basin | 0.31 | 98 | 20 900 | 460 000 | '
        '54 |\n\n'
        '**Cell size.** Same table, other cells. In the 125 m run more '
        'stays near the inflow and less gets to the basin, so finer cells '
        'do not close the gap.\n\n'
        '| | Upper fan | NW middle and lower fan | NW basin | SW middle and '
        'lower fan | SW basin | Beside the fan |\n'
        '|---|---|---|---|---|---|---|\n'
        '| Turbidite I, 500 m | 0.8 | 10.5 | 3.7 | 3.0 | 0.9 | 3.7 |\n'
        '| Turbidite I, 250 m | 2.5 | 10.3 | 3.7 | 2.1 | 0.7 | 3.2 |\n'
        '| Turbidite I, 125 m | 10.5 | 8.6 | 1.1 | 0.8 | 0.2 | 1.5 |\n'
        '| Turbidite II, 500 m | 6.8 | 11.2 | 1.9 | 4.3 | 4.5 | 3.4 |\n'
        '| Turbidite II, 250 m | 9.0 | 11.1 | 3.6 | 3.0 | 1.5 | 4.1 |\n'
        '| Turbidite II, 125 m | 13.9 | 8.9 | 2.5 | 1.9 | 2.3 | 2.7 |\n\n'
        '**The history (`run.toml`).** Seven flows in the last 10 000 '
        'years: six like Turbidite II, 500 years apart from 10 to 7 ka ago, '
        'then one like Turbidite I at the end. The number is the sum of the '
        'beds counted on the two sides of the fan, four in the north and '
        'three in the south (Piper and Normark 1983). Turbidites I and II '
        'lie on both sides, so some flows are probably counted twice, and '
        'four to seven flows fit the cores. All but the youngest are older '
        'than 7000 years. Only two beds are measured: that the others were '
        'like Turbidite II, and their even spacing, are ASSUMED. Where a '
        'flow goes is a result.\n\n'
        '| Flow | Upper fan | NW middle and lower fan | NW basin | SW '
        'middle and lower fan | SW basin | Beside the fan |\n'
        '|---|---|---|---|---|---|---|\n'
        '| 1, sandy | 9.0 | 11.1 | 3.6 | 3.0 | 1.5 | 4.1 |\n'
        '| 2, sandy | 4.7 | 13.4 | 4.1 | 3.3 | 2.2 | 4.6 |\n'
        '| 3, sandy | 2.7 | 13.4 | 4.1 | 3.2 | 4.4 | 4.3 |\n'
        '| 4, sandy | 4.3 | 11.4 | 4.9 | 3.6 | 3.9 | 4.1 |\n'
        '| 5, sandy | 2.1 | 13.3 | 4.4 | 4.3 | 4.7 | 3.4 |\n'
        '| 6, sandy | 2.3 | 12.9 | 4.0 | 4.0 | 5.0 | 4.0 |\n'
        '| 7, muddy | 0.9 | 9.0 | 1.6 | 3.9 | 4.4 | 2.8 |\n'
        '| All | 25.9 | 84.5 | 26.8 | 25.3 | 26.1 | 27.1 |\n\n'
        'Every flow goes to both sides, most of it north. The part that '
        'goes south grows as the beds fill the way north: the last flow, '
        'the same as Turbidite I alone, lays 8.3 in the south instead of '
        '2.8. Four flows instead of seven (three sandy, one muddy) give '
        '20.8, 45.1, 14.6, 12.7, 10.4 and 15.6.\n\n'
        '**Do lobes form?** Lobes of nature are 2 to 3 km long and 5 to 10 '
        'm high (Normark et al. 1979). In a trial that is not stored, 20 '
        'sandy flows 100 years apart (the spacing and their likeness to '
        'Turbidite II ASSUMED) stand for the frequent sandy flows of the '
        'lowstand, 18 000 to 20 000 years ago. They do not build the three '
        'lobes of the fan. One body of 2 x 2.5 km, up to 12.7 m high, forms '
        'near lobe A in the north-west; at lobe B about 1 m is laid and at '
        'lobe C 0.2 m. The largest bodies lie elsewhere: 28 m beside the '
        'inflow, 25 m at the second bend, and a sheet 6 x 12 km and up to 8 '
        'm thick at the foot of the north-west fan.\n\n'
        '**Measured inputs.**\n\n'
        '- Sea floor: about 270 points read by eye off the 10 m depth '
        'contours of Normark and Piper (1984, fig. 2), depths and widths of '
        'the channel from their fig. 1, joined by straight lines on cells '
        'of 250 m. The fan covers 553 km2, in nature 560.\n'
        '- Volumes of sand and mud of both beds, with 40 % pores (Bowen et '
        'al. 1984, table 1).\n'
        '- Turbidite I: 0.75 m/s, 20 m thick, 1000 m wide, 500 000 s, '
        'within the 2 to 9 days they give.\n'
        '- Turbidite II: about 1.5 m/s.\n'
        '- Sand 0.105 mm, the sand laid beside the channel. Settling speed '
        'of the mud 3 mm/s on the north-west fan and 1 mm/s in its basin. '
        'The diameters of the mud in `run.toml` are the grains that settle '
        'at these speeds, not measured grain sizes.\n\n'
        '**Derived.** Turbidite II 10 m thick and lasting 92 700 s: from '
        'its speed, a Froude number of 1 and its volume, with the width of '
        '1000 m of Turbidite I.\n\n'
        '**Assumed.** The mud is 30 % of the coarser and 70 % of the finer '
        'kind. Older ground of 40 % sand, 20 % coarser and 40 % finer mud. '
        'Basin sides of 50 m/km. The deepest parts of both basins, inside '
        'the last contour. The inflow lies in the channel on the upper fan, '
        'where the current of Turbidite I is described, so the canyon is '
        'left out. The strength of the mud against erosion and its settling '
        'under a current are the defaults of the program; both rest on '
        'experiments with the mud of one lake.\n\n'
        '**Left out.** The rain of fine sediment between the flows, 0.1 mm '
        'a year, about 1 m in 10 000 years; slow creep of the sea floor, '
        'for which no measured value was found; the change of sea level, '
        'which matters little in 1800 m of water.\n\n'
        '**References.** Bowen, A.J., Normark, W.R. and Piper, D.J.W. '
        '(1984). Modelling of turbidity currents on Navy Submarine Fan, '
        'California Continental Borderland. Sedimentology 31, 169-185 (read '
        'in the reprint in Stow, D.A.V., ed., 1992, Deep-Water Turbidite '
        'Systems, International Association of Sedimentologists). Normark, '
        'W.R. and Piper, D.J.W. (1984). Navy Fan, California Borderland: '
        'growth pattern and depositional processes. Geo-Marine Letters 3, '
        '101-108. Normark, W.R., Piper, D.J.W. and Hess, G.R. (1979). '
        'Distributary channels, sand lobes, and mesotopography of Navy '
        'Submarine Fan, California Borderland, with applications to ancient '
        'fan sediments. Sedimentology 26, 749-774. Piper, D.J.W. and '
        'Normark, W.R. (1983). Turbidite depositional patterns and flow '
        'characteristics, Navy Submarine Fan, California Borderland. '
        'Sedimentology 30, 681-694.')


@example
def basin_floor_lobes():
    z, fan = navy_floor()
    x, y = 162 * 250, 127 * 250                    # section 2, channel floor
    flow = navy_flows()
    group = {}
    for bed, period, comment in (
            ('II', 0.5, 'sandy flows like Turbidite II, six from 10 to 7 ka '
             'ago (ASSUMED)'),
            ('I', 10, 'the muddy flow of Turbidite I, once, at the end')):
        water, sed, seconds, width, thick = flow[bed]
        group[bed] = _channel(
            [[x, y, water] + [float(f'{v:.4g}') for v in sed]],
            period=period, duration=seconds, width=width, thickness=thick,
            comment=comment)
    group['II'] = group['II'].replace(
        'sources = [', 'time_curve = [[-10, 1], [-7, 1], [-6.9, 0], [0, 0]]  '
        '# none after 7 ka ago\nsources = [')
    return dict(
        TEXTS13,
        cellside=250.0,
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves=_curves('disp_level'),
        toml=_sed(NAVY_GRAINS, [0.4, 0.2, 0.4]).replace(
            'diameters', '# sand, and the mud that settles at 3 and at 1 mm/s '
            '(Bowen et al. 1984)\ndiameters').replace(
            '0.2, 0.4]', '0.2, 0.4]  # ASSUMED') +
        _time(0.5, 20, 0).replace('start = 0', 'start = -10') +
        group['II'] + group['I'],
        variants={
            'turbidite_I': (('[[channel]]  # sandy',),
                            'the measured flow of Turbidite I alone',
                            {'step_count = 20  # 10 ka in all':
                             'step_count = 1  # one flow',
                             'event_period = 10 ': 'event_period = 0.5 '}),
            'turbidite_II': (('[[channel]]  # the muddy',),
                             'the measured flow of Turbidite II alone',
                             {'step_count = 20  # 10 ka in all':
                              'step_count = 1  # one flow'})})


TEXTS14 = dict(
    title=
        'Gullied slope: gullies buried by mud',
    process=
        'eleven gullies, put in at the start, are buried by 40 m of mud '
        'in 40 000 years. **The run does not show how gullies start, grow'
        ' or fill.** The slope is 10 x 4 km in 300 to 750 m of water, '
        'with cells of 25 m',
    analog=
        'Continental slope off northern California, north of the Eel '
        'River (Spinelli and Field 2001; Field et al. 1999)',
    check=
        '**Main result.** From 25 ka ago on, the gullies keep their shape'
        ' exactly while the mud buries them. Nature did the same, but '
        'only until 18 ka ago. The rest of the known history is missed: '
        'the gullies hardly grow before 25 ka, and none fills after 18 '
        'ka.\n\n'
        '**What is put in and what comes out.** The gullies, their '
        'number, spacing, width, relief and heads are inputs. So is the '
        'mud, 1 m in 1000 years and even over the slope, and with it the '
        'thickness between the surfaces. An even rain must keep the shape'
        ' of the bed, so the match of the drape is a check of the program'
        ' and of the idea of an even rain, not a discovery. Results are '
        'what the currents do to the gullies, and that nothing else in '
        'the run fills them.\n\n'
        'Spinelli and Field map four surfaces. Relief is the height of '
        'the ridges, 62 to 138 m from the axis, over the lowest cell of '
        'the gully, the mean from 250 m below the source of the current '
        'to the edge of the grid.\n\n'
        '| Surface | Age (ka) | Relief, nature (m) | Relief, run (m) | '
        'Heads, nature (m of water today) | Heads, run |\n'
        '|---|---|---|---|---|---|\n'
        '| Lowest gullied (LGS) | about 40 | 1.5 | 1.50 (put in) | 400 to'
        ' 500 | 427 to 502 (put in) |\n'
        '| Largest gullies (MGS) | about 25 | 2.1 | 1.52 | 300 to 450 | '
        '427 to 503 |\n'
        '| Lowstand | 18 | 1.8 | 1.52 | about 400 | 427 to 503 |\n'
        '| Sea floor | 0 | 1.4 | 1.52 | about 400 | 427 to 503 |\n\n'
        'The spread of nature is large (standard deviation 1.5 to 2.2 m),'
        ' and each surface has other gullies in its mean. Field et al. '
        '(1999) give only about 0.5 m for the gullies on the sea floor. '
        'The two older ages are estimates of the authors from the rate of'
        ' 1 m in 1000 years.\n\n'
        '| | Nature | Run |\n'
        '|---|---|---|\n'
        '| Where the relief grows from 40 to 25 ka | everywhere, more '
        'down the slope | only the first 750 m below the source: 2.02 m '
        'at 250 m, 1.79 at 500 m, 1.47 at 1 km, 1.50 at 4 km |\n'
        '| Width | 75 to 150 m at all depths | 93 m put in, 110 m at the '
        'end |\n'
        '| Mud, 40 to 25 ka (m) | about 17 (fig. 4, by eye) | 14.7 |\n'
        '| Mud, 25 to 18 ka (m) | about 5 (fig. 4), 5 to 12 (fig. 7), by '
        'eye | 7.0 |\n'
        '| Mud, 18 ka to today (m) | 10 to 20, mostly 15 to 20 | 18.0 |\n'
        '| Gullies filled since 18 ka | about half | 0 of 11 |\n'
        '| Taken by one flow | less than 0.5 m | at most about 0.06 m |\n\n'
        'Matches:\n\n'
        '- From 25 to 18 ka floor and ridge get the same 7.0 m. In nature'
        ' the drape is even on the middle slope; on the upper and lower '
        'slope the floors get slightly more.\n'
        '- The buried surfaces lie at about the right depths, because the'
        ' rate is an input taken from the same slope.\n\n'
        'Misses:\n\n'
        '- **Hardly any growth:** 0.02 m in the mean instead of 0.6 m. It'
        ' is largest at the source and gone 1 km below it; in nature it '
        'grows down the slope. That relief just below the sources comes '
        'near the 2.1 m of nature means nothing.\n'
        '- **Nothing fills:** nature lost 0.4 m of relief and half of its'
        ' gullies after 18 ka. The authors think of near-bed currents or '
        'internal waves, which the run does not have.\n'
        '- **The heads do not move.** In nature they went up the slope by'
        ' the time of the largest gullies and back later.\n'
        '- **The gullies do not join.** They are straight lines put in '
        'side by side.\n\n'
        '**Why the currents do so little.** A current grows wider and '
        'thicker than its gully within a few hundred metres. The program '
        'lets it wear its whole width alike, so floor and ridge go down '
        'together: the currents take 0.3 m from both in 15 000 years and '
        'lay nothing.\n\n'
        '**Controls** (not stored).\n\n'
        '| Run | Mean relief 40 ka (m) | 25 ka | 0.25 km below the '
        'source, 25 ka | 1 km, 25 ka |\n'
        '|---|---|---|---|---|\n'
        '| This example | 1.50 | 1.52 | 2.02 | 1.47 |\n'
        '| Rain only | 1.50 | 1.50 | 1.50 | 1.50 |\n'
        '| Steps of 500 years | 1.50 | 1.52 | 2.02 | 1.47 |\n'
        '| Cells of 50 m | 1.12 | 1.15 | 1.51 | 1.09 |\n'
        '| Cells of 12.5 m | 1.31 | 1.34 | 1.80 | 1.27 |\n'
        '| Mud with 70 % pores | 1.50 | 1.55 | 2.58 | 1.44 |\n\n'
        'The other cells do not start at 1.50 m because their centres '
        'miss the axis of the gullies; what counts is the change. Growth '
        'near the source follows the pores of the mud, so its size is no '
        'result to rely on.\n\n'
        '**Measured inputs.**\n\n'
        '- Slope: distances between the depth contours of Spinelli and '
        'Field (2001, fig. 2), read by eye on nine lines along the '
        'gullies, 300 to 700 m of water in 9.0 km. That is 2.0 to 3.0 '
        'degrees, 2.5 in the mean; Field et al. (1999) give less than 2 '
        'to 4.0 degrees. The last kilometre goes on at the same gradient.\n'
        '- Gullies: relief 1.5 m, about 100 m wide, heads in 400 to 500 m'
        ' of water, spacing 180 to 1000 m with a mean of 380 (Field et '
        'al. 1999).\n'
        "- Mud: 1 m in 1000 years, the authors' mean since 18 ka, used by"
        ' them for the older mud as well. It is the thickness as it lies '
        'today, so it is not compacted again.\n'
        '- Grains: 0.0059 to 0.0084 mm, the range of core Y450 in 450 m '
        'of water on this slope, without sand (Alexander and Simoneau '
        '1999).\n\n'
        '**Assumed.**\n\n'
        '- **Everything about the currents.** Nothing was measured: 1 '
        'm/s, 1.5 m thick, 100 m wide, 25 hours, two in 1000 years, a '
        'Richardson number of 0.33, one source per gully, none after 25 '
        'ka. Many others would do, and no better set was searched for.\n'
        '- The form of the spacing (180 m and an exponential part), drawn'
        ' once with the fixed seed 14. This draw gives 200 to 500 m, 323 '
        'in the mean, closer than in nature.\n'
        '- Heads spread evenly over their range of depth, each gully '
        'reaching its full relief over 300 m; the V shape; the same 1.5 m'
        ' for all.\n'
        '- Equal parts of the two grain sizes; 40 % pores, the default of'
        ' the program (no value was found for this slope).\n'
        '- The strength of the mud against erosion, the default of the '
        'program.\n\n'
        '**Left out.** The change of sea level: the grid lay in about 200'
        ' m of water or more all the time. The start of the gullies, '
        'older than the run. Slow creep of the sea floor, for which no '
        'measured rate was found. The lower part of the gullies: they are'
        ' 10 to 15 km long in nature, and 5 to 8 km fit in the grid, '
        'which therefore begins at 300 m of water, just above the heads.\n\n'
        '**References.** Alexander, C.R. and Simoneau, A.M. (1999). '
        'Spatial variability in sedimentary processes on the Eel '
        'continental slope. Marine Geology 154, 243-254. Field, M.E., '
        'Gardner, J.V. and Prior, D.B. (1999). Geometry and significance '
        'of stacked gullies on the northern California slope. Marine '
        'Geology 154, 271-286. Spinelli, G.A. and Field, M.E. (2001). '
        'Evolution of continental slope gullies on the northern '
        'California margin. Journal of Sedimentary Research 71, 237-245.')


# Slope north of the Eel River: water depth (m) against distance (km) down the
# slope, read by eye off the depth contours of Spinelli and Field (2001, fig.
# 2) on nine lines along the gullies; the last 1 km goes on at the gradient
# of 600 to 700 m
EEL_SLOPE = ([0, 1.9, 4.7, 6.9, 9.0, 10.0], [300, 400, 500, 600, 700, 748])
GULLY = dict(relief=1.5, width=100.0, ramp=300.0)     # m
EEL_SCALE = 220.0   # m: an exponential part cut at 820 m has the mean 200 m
EEL_START = -40                                       # ka
EEL_RAIN = 1.0                                        # m/ka


def eel_gullies(cs=25.0, width=4000.0, seed=14):
    """Axis y and head x (m) of the gullies put in. Spacing: 180 m and an
    exponential part, at most 1000 m, 380 m in the mean (Field et al. 1999
    give least, most and mean; the form is ASSUMED); heads evenly spread
    over 400 to 500 m of water of today"""
    rng = np.random.default_rng(seed)
    y, out = 200.0, []
    while y < width - 200:
        deep = rng.uniform(400, 500)
        out.append(((math.floor(y / 25) + 0.5) * 25,
                    1000 * float(np.interp(deep, EEL_SLOPE[1],
                                           EEL_SLOPE[0]))))
        step = 1e9
        while step > 820:
            step = rng.exponential(EEL_SCALE)
        y += 180 + step
    return out


def eel_slope(cs=25.0, width=4000.0):
    """The bed 40 ka ago: today's slope less the mud laid since, with the
    gullies, V-shaped"""
    nx, ny = round(10000 / cs), round(width / cs)
    x, y = (np.arange(nx) + 0.5) * cs, (np.arange(ny) + 0.5) * cs
    z = -np.interp(x / 1000, *EEL_SLOPE) + EEL_START * EEL_RAIN
    z = np.repeat(np.round(z, 2)[:, None], ny, 1)
    for axis, head in eel_gullies(cs, width):
        v = np.clip(1 - np.abs(y - axis) / (GULLY['width'] / 2), 0, 1)
        z -= GULLY['relief'] * v[None] * np.clip(
            (x - head) / GULLY['ramp'], 0, 1)[:, None]
    return z


def eel_sources():
    """One current at the head of each gully, where it has its full relief:
    1 m/s, 1.5 m thick, 100 m wide, Richardson number 0.33; all ASSUMED"""
    u, h, b, ri = 1.0, 1.5, 100.0, 0.33
    mud = ri * u ** 3 * b / (1.65 * 9.81)
    return [[(math.floor((head + GULLY['ramp']) / 25) + 0.5) * 25, axis,
             u * h * b, float(f'{mud / 2:.4g}'), float(f'{mud / 2:.4g}')]
            for axis, head in eel_gullies()]


@example
def gullied_slope():
    return dict(
        TEXTS14,
        cellside=25.0,
        maps={'bathymetry': ('BATHYMETRY', eel_slope())},
        curves=_curves('disp_level'),
        toml=_sed([0.0084, 0.0059], [0.5, 0.5]).replace(
            'diameters', '# clayey silt: mean grain sizes of core Y450, 7.4 '
            'to 6.9 phi (Alexander and Simoneau 1999)\ndiameters').replace(
            '0.5, 0.5]', '0.5, 0.5]  # ASSUMED') +
        _time(1, 40, 0).replace('start = 0', f'start = {EEL_START}') +
        '[pelagic]  # mud from the river plumes, even over the slope\n'
        f'rate = {EEL_RAIN:g}  # m/ka, pores included (Spinelli and Field '
        '2001)\ncomposition = [0.5, 0.5]  # ASSUMED\n' +
        _channel(eel_sources(), period=0.5, duration=90000, width=100,
                 thickness=1.5,
                 comment='currents down the gullies, all ASSUMED').replace(
            'sources = [', 'time_curve = [[-40, 1], [-25, 1], [-24.9, 0], '
            '[0, 0]]  # none after 25 ka ago\nsources = ['))


# 5 -------------------------------------------------------------- tectonics
# Bear Lake, read from fig. 6 of Colman (2006), +-0.15 km: latitude, west
# shore, [(depth in m, place) ...], east shore; places in km east of 111 25' W
BEAR_LAKE = [
    (42.120, 5.5, [(1, 7.5)], 9.8),
    (42.110, 3.6, [(5, 8.5)], 12.1),
    (42.090, 2.68, [(10, 7.35), (11.5, 9.5), (10, 10.99)], 12.47),
    (42.075, 2.4, [(10, 5.35), (20, 9.1), (20.5, 10.2), (20, 11.25),
                   (10, 11.95)], 13.05),
    (42.060, 2.2, [(10, 3.86), (20, 6.03), (30, 9.2), (31, 10.3),
                   (30, 11.24), (20, 11.77), (10, 12.19)], 12.90),
    (42.040, 1.78, [(10, 2.87), (20, 4.05), (30, 5.83), (40, 8.85),
                    (42, 10.2), (40, 11.26), (30, 11.85), (20, 11.95),
                    (10, 12.15)], 12.67),
    (42.015, 0.39, [(10, 0.97), (20, 2.20), (30, 3.95), (40, 6.43),
                    (45.5, 9.3), (40, 11.26), (30, 11.63), (20, 11.75),
                    (10, 11.89)], 12.47),
    (41.990, 0.23, [(10, 0.65), (20, 1.02), (30, 2.73), (40, 5.53),
                    (50, 8.74), (51.5, 9.3), (50, 9.95), (40, 10.64),
                    (30, 10.89), (20, 11.05), (10, 11.29)], 11.68),
    (41.970, 0.88, [(10, 1.39), (20, 1.90), (30, 3.10), (40, 5.60),
                    (50, 8.90), (54, 9.9), (50, 10.68), (40, 11.08),
                    (30, 11.22), (20, 11.33), (10, 11.49)], 11.68),
    (41.953, 1.55, [(10, 2.10), (20, 2.60), (30, 3.70), (40, 6.10),
                    (50, 8.20), (58, 9.9), (50, 10.87), (40, 10.95),
                    (30, 11.00), (20, 11.05), (10, 11.10)], 11.22),
    (41.945, 1.95, [(10, 2.35), (20, 2.73), (30, 3.85), (40, 6.10),
                    (50, 8.00), (60, 9.85), (60, 10.55), (50, 10.62),
                    (40, 10.68), (30, 10.75), (20, 10.85), (10, 10.95)],
     11.05),
    (41.930, 1.76, [(10, 2.27), (20, 2.64), (30, 4.21), (40, 5.92),
                    (50, 7.96), (57, 8.9), (50, 9.74), (40, 10.15),
                    (30, 10.34), (20, 10.48), (10, 10.62)], 10.75),
    (41.905, 2.96, [(10, 3.60), (20, 3.88), (30, 4.62), (40, 6.10),
                    (49.5, 9.2), (40, 9.95), (30, 10.10), (20, 10.24),
                    (10, 10.43)], 10.52),
    (41.885, 3.98, [(10, 4.37), (20, 4.72), (30, 4.97), (40, 6.36),
                    (46, 8.3), (40, 9.75), (30, 9.81), (20, 9.90),
                    (10, 10.01)], 10.18),
    (41.865, 4.09, [(10, 4.65), (20, 4.88), (30, 5.57), (40, 7.3),
                    (40, 8.9), (30, 9.37), (20, 9.50), (10, 9.57)], 9.69),
    (41.855, 4.20, [(10, 4.75), (20, 5.30), (30.5, 7.2), (20, 9.2),
                    (10, 9.5)], 9.70),
    (41.850, 4.30, [(10, 5.5), (12, 7.0), (10, 8.5)], 9.70),
    (41.843, 5.2, [(3, 7.0)], 9.0)]
# East Bear Lake fault, near the east shore but behind the two fans (place,
# latitude), south to north
BEAR_LAKE_FAULT = [(9.75, 41.840), (10.90, 41.935), (12.50, 42.000),
                   (12.95, 42.122)]
# Eden creeks: latitude, slope of the canyon floor, catchment (km2)
EDEN_CREEKS = [(41.985, 0.0075, 137.28), (41.920, 0.02, 96.54)]


def _bear_lake_y(lat):
    """y (m) of a latitude: the north shore lies at 33 km"""
    return 33000 - (42.122 - lat) * 111200


def _bear_lake_depth(lat, km):
    """Depth (m) of the lake of today along one latitude"""
    la = np.array([r[0] for r in BEAR_LAKE])
    k = int(np.clip(np.searchsorted(-la, -lat) - 1, 0, len(la) - 2))
    f = np.clip((la[k] - lat) / (la[k] - la[k + 1]), 0, 1)
    a, b = BEAR_LAKE[k], BEAR_LAKE[k + 1]
    west, east = ((1 - f) * a[i] + f * b[i] for i in (1, 3))
    s = (km - west) / (east - west)
    out = 0
    for (_, w, mid, e), part in ((a, 1 - f), (b, f)):
        at = (np.array([w] + [m[1] for m in mid] + [e]) - w) / (e - w)
        out = out + part * np.interp(s, at, [0] + [m[0] for m in mid] + [0])
    return out


def bear_lake(seed=1):
    """(ground, base of the hard rock) of example 15, (171, 371) cells of
    100 m: the floor of today without the two fans, its east flank drawn to
    the fault; land from a few measured heights. Random ground 0.1 m"""
    x, y = np.arange(171) * 100.0, np.arange(371) * 100.0
    lat = 42.122 - (33000 - y) / 111200
    rows = BEAR_LAKE[::-1]
    la = [r[0] for r in rows]
    west, east = (np.interp(lat, la, [r[i] for r in rows]) for i in (1, 3))
    fault = np.interp(lat, [f[1] for f in BEAR_LAKE_FAULT],
                      [f[0] for f in BEAR_LAKE_FAULT])
    shore = np.where((lat < 42.10) & (lat > 41.855), fault, east)
    hill = np.where(lat > 42.06, 2.2, np.where(lat < 41.865, 4.1, west))
    z = np.zeros((171, 371))
    for j in range(371):
        km = x / 1000 - 2.5
        d = np.zeros(171)
        if la[0] <= lat[j] <= la[-1]:
            d = _bear_lake_depth(lat[j], west[j] + (km - west[j]) * (
                east[j] - west[j]) / (shore[j] - west[j]))
        plain = 0.5 + 1.43e-4 * max(y[j] - 33000, 0) + \
            0.02 * 111200 * max(la[0] - lat[j], 0)
        h = np.where(d > 0, -d, plain)
        h = np.where(km < hill[j], np.maximum(h, np.interp(
            1000 * (hill[j] - km), [0, 1000, 2600], [0.5, 84, 385])), h)
        z[:, j] = np.where(km > fault[j], np.maximum(h, np.interp(
            1000 * (km - fault[j]), [0, 400, 1240], [0.5, 130, 370])), h)
    for at, slope, _ in EDEN_CREEKS:
        yc = round(_bear_lake_y(at) / 100) * 100
        for j in np.nonzero(abs(y - yc) <= 150)[0]:
            out = 1000 * (x / 1000 - 2.5 - fault[j])
            z[:, j] = np.where(out > 0, 0.5 + slope * out, z[:, j])
    z += np.random.default_rng(seed).normal(0, 0.1, (371, 171)).T
    hard = np.where(x[:, None] >= 1000 * (fault + 2.5), -2000.0, 9000.0)
    return z, hard


@example
def halfgraben_lake():
    z, hard = bear_lake()
    lake = [[-100, 0], [-48, 0], [-47, 11], [-39, 11], [-38, 0], [-18, 0],
            [-17.5, -40], [-15.5, -40], [-15, 8], [-14.8, -17.5],
            [-12.8, -17.5], [-12.5, -40], [-12, -17.5], [-11.5, 2],
            [-10, -17.5], [-9, -17.5], [-8.5, 0], [-8, 0], [-7.5, -17.5],
            [-7, -17.5], [-6.8, 0], [-6.5, 0], [-6, -17.5], [-4.7, -17.5],
            [-4.5, 0], [-3.6, 0], [-3.5, -17.5], [-2.7, -17.5], [-2.5, 0],
            [-2, -17.5], [-1.5, -17.5], [-0.7, 0], [0, 0]]
    river = [[-100, 1], [-17, 1], [-16.99, 0], [-11.8, 0], [-11.79, 1],
             [-11.2, 1], [-11.19, 0], [-8.5, 0], [-8.49, 1], [-8, 1],
             [-7.99, 0], [0, 0]]
    creeks = []
    for at, _, km2 in EDEN_CREEKS:
        # 39 m3 of rock per km2 and year, 30 % of it bed load (ASSUMED)
        bed = km2 * 1e6 * 0.039 * 0.30 / SECONDS_PER_KA
        km = np.interp(at, [f[1] for f in BEAR_LAKE_FAULT],
                       [f[0] for f in BEAR_LAKE_FAULT])
        creeks.append(f'  [{round(1000 * (km + 2.5) + 1200, -2):g}, '
                      f'{round(_bear_lake_y(at) / 100) * 100}, 3.3, '
                      f'{bed / 3:.4e}, {bed * 2 / 3:.4e}, 0, 0],\n')
    trace = [[round(1000 * (km + 2.5)), round(_bear_lake_y(at))]
             for km, at in BEAR_LAKE_FAULT]

    def fault(throw, rows, comment):
        return (f'[[fault]]  # {comment}\n'
                f'factor = {throw / math.sin(math.radians(70)):.4f}  # m/ka '
                f'along the fault: {throw:g} vertical\n'
                'type = "normal"\ndip = 70\n'
                'hw_side = -1  # hanging wall west of the trace\n'
                'profile = "inclined_shear"  # a fault that flattens down\n'
                'detachment_depth = 9000  # m\nfw_decay = 3000\n'
                'fw_ratio = 0.2\ntaper = "none"\n'
                'trace = [\n' + fmt_rows(rows).replace('e+04', '0000')
                + '\n]\n')

    return dict(
        cellside=100,
        title='Half-graben lake: Bear Lake, the last 100,000 years',
        process='A lake that sinks along one fault on its east side, with dated '
                'lake levels, mud, a river from the north and two creeks '
                'from the fault side; 200 steps of 500 years (171 x 371 '
                'cells of 100 m, the whole lake)',
        analog='Bear Lake, Utah and Idaho (Colman 2006, Sedimentary Geology '
               '185, 113-125, thickness, depth and delta; McCalpin 2003, '
               'Utah Geological Survey Miscellaneous Publication 03-4, '
               'fault and fan; Smoot and Rosenbaum 2009, '
               'doi:10.1130/2009.2450(12), lake level, abstract)',
        check='**Main result.** Ten random grounds (0.1 m): mean and '
              'range. The fault, the lake levels and the water of Bear '
              'River are measured, and the ranges were written before the'
              ' runs. **The fill above 97,000 years has the right form '
              'and nearly the right thickness. The younger layers are too'
              ' thin, the lake too shallow, the delta and the fans too '
              'small.** Nothing was tuned. Nature is fig. 6 of Colman '
              '(2006), read to 0.15 km, unless said.\n'
              '\n'
              '| Measure | Nature | Model | Within the range set |\n'
              '|---|---|---|---|\n'
              '| Ratio of thickness near the fault to farther west, above'
              ' 97,000 years (middle, south, north line) | 1.40, 1.47, '
              '1.60 | 1.40, 1.26, 1.68 | yes |\n'
              '| The same above 35,000 years (middle, south) | 1.56, 1.52'
              ' | 1.51, 1.49 | yes |\n'
              '| Depth of the 97,000 year horizon in core BL00-1 | 51 m |'
              ' 46 m | yes |\n'
              '| Thickness above 97,000 years at 13 points | 30 to 48 m |'
              ' 0.83 of it; 8 points within 25 % | **just not** (9 '
              'needed) |\n'
              '| Thickness above 35,000 years at 14 points | 10 to 20 m |'
              ' 0.43 of it; none within 25 % | **no** |\n'
              '| Depth of today at 20 points | 27 to 55 m | 5.6 m less; '
              'typical miss 7.6 m | just (8 m) |\n'
              '| Deepest place | 63 m | 44 m | **no** |\n'
              '| Bear River delta, length and width | over 10 and about 4'
              ' km | 3.4 (2.6 to 4.4) and 6.1 km (5.4 to 7.6) | length '
              '**no**, width yes |\n'
              '| Top of its sand, outer third | 20 to 25 m down | 13 m (2'
              ' to 25) | **no** |\n'
              '| Land part of the North and South Eden fans | about 2 km2'
              ' each | 0.66 and 0.48 km2 | **no** |\n'
              '| Their slope toward the lake | 1.2 and about 2 % | 0.6 '
              'and 0.7 % | yes, but half of nature |\n'
              '| Sand and gravel in the deep floor | silt and clay | none'
              ' | yes |\n'
              '\n'
              '**These do not count as tests.** The mud against depth '
              '(none above 21.5 m, 0.99 m/ka at 60 m, a straight line '
              'between) is read from the layer above 7,000 years, so the '
              'bare shallow bench is put in. **The floor 100,000 years '
              'ago is ASSUMED to be that of today. From a flat floor at '
              '27 m the fill is only half of nature,** so the good fit '
              'above 97,000 years rests on that choice.\n'
              '\n'
              '**Why the lake is too shallow and the young layers too '
              'thin.** 2.5 km from the fault the floor sinks 0.35 m/ka, '
              'but at the depth of today the measured mud of the last '
              '7,000 years is 0.8 m/ka. So the model lake fills until mud'
              ' and sinking are equal, and by then little mud falls. In '
              'nature 50 m took 97,000 years and the last 6 m only 7,000:'
              ' the mud came faster lately, or is less pressed together, '
              'or the fault has moved faster (Laabs et al. 2001, abstract, give more'
              ' slip since 15,000 years than since 130,000). The model '
              'has steady mud, steady sinking and no compaction. With a '
              'throw of 1.05 m/ka the depth and the young layers come '
              'closer, but the old fill gets too thick. No steady rate '
              'that was run fits all three.\n'
              '\n'
              '**The delta** is built mostly north of the lake of today: '
              'a third of its sand reaches the lake, and it turns toward '
              'the sinking side, while the real one lies in the '
              'northwest. It changes by chance: rounding the heights of '
              'ground 1 to 1 cm gives 4.8 km, outside the range of the '
              'ten. Its sand comes in until 17,000 years ago, as given; '
              'the real one lies just above the horizon of 97,000, with '
              'its flanks buried.\n'
              '\n'
              '**This run** is ground 1, its heights rounded to 1 cm: '
              'delta 4.8 x 4.8 km with its top at 24 m; fans 0.64 and '
              '0.50 km2.\n'
              '\n'
              '**Measured inputs.** Throw 0.58 m/ka, at least 22.1 m in '
              '38,000 years in the North Eden trenches (McCalpin 2003; a '
              'lower limit, he says, that may still be too high if the '
              'floor tilts back). The sinking fades west by the form of '
              'the fault, 70 degrees at the surface and 20 degrees at 6 '
              'km below the sea (Kendrick 1994, in McCalpin 2003), not by'
              ' the thickness of the fill. Lake level: Smoot and '
              'Rosenbaum (2009), and the Jensen Spring shore, 11 m up '
              'from 47,000 to 39,000 years ago (table 1 of McCalpin). '
              'Water of Bear River: gauge 10039500. Gravel 30 mm (trench '
              'logs of McCalpin). Carbonate 31 % of the mud (Kaufman et '
              'al. 2009, doi:10.1130/2009.2450(14), abstract).\n'
              '\n'
              '**Derived.** Sand of Bear River, 0.0103 km3/ka: the '
              'transport law at the slope of its valley.\n'
              '\n'
              '**Assumed.** Water and load of the two creeks (3.3 m3/s in'
              ' flood; 39 m3 of rock per km2 and year, 30 % of it sand '
              'and gravel); 0.1 m/ka of throw north of the lake; the east'
              ' side rises by 0.2 of the throw on the west side and its '
              'rock is not cut; lake at the level of today where no other'
              ' is dated; where Bear River enters; sizes of sand and mud.'
              '\n'
              '\n'
              '**What the model lacks.** Mud that grows or falls with '
              'climate, compaction, single earthquakes, waves that keep '
              'the bench bare, and slides on the fans.\n'
              '\n'
              '**Other inputs,** one change each, on ground 1. Ratios are'
              ' model over nature, the mean of the points.\n'
              '\n'
              '| Run | Above 97,000 | Above 35,000 | Depth of today, mean'
              ' miss (m) | Deepest (m) | Delta length (km) | Fans, land '
              '(km2) |\n'
              '|---|---|---|---|---|---|---|\n'
              '| **As given** | 0.83 | 0.43 | -5.6 | 44 | 4.1 | 0.61, '
              '0.49 |\n'
              '| Throw 0.33 m/ka | 0.67 | 0.25 | -11.2 | 36 | 6.5 | 1.35,'
              ' 0.90 |\n'
              '| Throw 1.05 m/ka | 1.15 | 0.82 | +3.8 | 58 | 2.1 | 0.45, '
              '0.32 |\n'
              '| Fault flat at 4 km, not 9 (Evans 1991) | 0.60 | 0.19 | '
              '-12.0 | 43 | 6.7 | 0.65, 0.53 |\n'
              '| Dip 65, flat at 7.6 km (Coogan and Royse 1990) | 0.82 | '
              '0.41 | -5.9 | 44 | 2.9 | 0.62, 0.47 |\n'
              '| Flat floor at the start | 0.50 | 0.33 | -7.0 | 44 | 3.6 '
              '| 0.76, 0.50 |\n'
              '| Mud even at every depth, 0.54 m/ka | 1.30 | 1.12 | -21.6'
              ' | 39 | 6.2 | 1.01, 0.61 |\n'
              '| Mud against the mean level since 7,000 years, 9.6 m '
              'lower | 1.04 | 0.49 | -14.3 | 36 | 5.1 | 0.64, 0.51 |\n'
              '| Sand of Bear River 0.003 km3/ka | 0.83 | 0.43 | -5.6 | '
              '44 | 1.8 | 0.60, 0.49 |\n'
              '| Sand of Bear River 0.028 km3/ka | 0.83 | 0.43 | -5.6 | '
              '44 | 6.7 | 0.62, 0.48 |\n'
              '| Load of the creeks half | 0.83 | 0.43 | -5.6 | 44 | 4.1 '
              '| 0.28, 0.21 |\n'
              '| Load of the creeks twice | 0.83 | 0.43 | -5.6 | 44 | 4.1'
              ' | 1.78, 1.20 |\n'
              '| Water of the creeks 1.1 m3/s | 0.83 | 0.43 | -5.6 | 44 |'
              ' 4.1 | 0.64, 0.49 |\n'
              '| Water of the creeks 9.8 m3/s | 0.83 | 0.43 | -5.6 | 44 |'
              ' 4.1 | 0.58, 0.45 |\n'
              '| Steps of 250 years | 0.83 | 0.43 | -5.7 | 44 | 5.3 | '
              '0.68, 0.54 |\n'
              '| Cells of 200 m | 0.83 | 0.43 | -5.6 | 44 | 3.4 | 0.48, '
              '0.48 |',
        maps={'bathymetry': ('BATHYMETRY', z), 'hard_rock': ('BASE', hard)},
        curves={'lake_level': (lake, 'lake level (time ka, level m from the '
                                     'lake of today)'),
                'bear_river': (river, 'Bear River in the lake (time ka, 1 '
                                      'or 0)')},
        toml='[sediments]  # gravel, sand, silt and clay, carbonate mud\n'
        'diameters = [30, 0.25, 0.013, 0.004]  # mm\n'
        'base_fractions = [0, 0, 1, 0]\n'
        '[time]\nstart = -100\nstep_duration = 0.5  # ka\n'
        'step_count = 200  # 100 ka in all\n'
        'sealevel = 0  # m, the lake of today\n'
        'sealevel_curve = { include = "{D}/curves/lake_level.toml" }\n'
        '[pelagic]  # mud against depth, from the layer above 7 ka\n'
        'rate = 0.99  # m/ka\ncomposition = [0, 0, 0.69, 0.31]\n'
        'min_depth = 21.5  # m\nfull_depth = 60\n'
        '[[bedrock_unit]]  # east of the fault: rivers do not cut it\n'
        'base = "{D}/maps/hard_rock.grid"\nerodibility = 0\n'
        'fractions = [0.3, 0.3, 0.4, 0]\n'
        '[[channel]]  # Bear River, while it ran into the lake\n'
        'factor = 1\nflood_share = 0.083\n'
        'time_curve = { include = "{D}/curves/bear_river.toml" }\n'
        + MEASURED + ' the transport law at the slope of its valley\n'
        'sources = [  # x (m), y (m), water (m3/s), sediment of each type '
        '(m3/s)\n'
        f'  [8500, 36800, 50.7, 0, {0.0103e9 / SECONDS_PER_KA:.4e}, 0, 0],'
        '\n]\n'
        '[[channel]]  # North and South Eden creeks\nfactor = 1\n'
        + MEASURED + ' an ASSUMED erosion of 39 m3/km2/yr\n'
        'sources = [  # x (m), y (m), water (m3/s), sediment of each type '
        '(m3/s)\n' + ''.join(creeks) + ']\n'
        + fault(0.58, trace, 'East Bear Lake fault, southern section')
        + fault(0.1, [trace[-1], [trace[-1][0], 37000]],
                'north of the lake: slower')
        + '[provenance]\nchannel = ["bear", "north_eden", "south_eden"]\n')


@example
def thrustfront_wedge():
    z = profile([0, 16], [40, -20]) + noise(0.5, 16, 6)
    flex = np.interp(XK, [0, 5, 16], [0.0, -1.0, -0.1])  # flexural moat
    trace = [[3000, 10000], [3300, 5000], [3000, 0]]
    src = [[300, 2500, 300, 0.004, 0.005, 0.004],
           [300, 7500, 300, 0.004, 0.005, 0.004]]
    return dict(
        title='Thrust-front wedge: foreland basin in front of a thrust',
        process='reverse fault uplift, flexural subsidence, transverse '
                'rivers',
        analog='South-Pyrenean foreland (Tremp-Graus basin), Spain',
        check='Uplifted hanging wall shedding coarse fans, asymmetric '
              'foredeep wedge thickest next to the thrust front, fining and '
              'thinning toward the foreland.',
        maps={'bathymetry': ('BATHYMETRY', z), 'flexure': ('TECTONICS',
                                                           flex)},
        curves=_curves('disp_level'),
        toml=_sed(CLASTIC, [0.2, 0.4, 0.4]) + _time(2, 50, 0) +
        _disp(0.04) + _channel(src, comment='transverse rivers') +
        '[[tectonics]]\nfactor = 0.4  # m/ka x map: flexural subsidence\n'
        'map = "{D}/maps/flexure.grid"\n'
        '[[fault]]\nfactor = 1.0  # m/ka\ntype = "reverse"\ndip = 30\n'
        'hw_side = 1  # hanging wall west of the trace (trace runs south)\n'
        'hw_decay = 3000\nfw_ratio = -1  # foreland not uplifted\n'
        'taper = "none"\ntrace = [\n' + fmt_rows(trace) + '\n]\n')


# Lake Hazar: the corner of the grid in UTM 37N (m), and the Master Fault, read
# from fig. 4 of Garcia Moreno et al. (2011); on land along the strikes in
# their text, N63E in the west and N65E in the east
HAZAR_CORNER = 520000, 4249000
HAZAR_FAULT = [[488117, 4234957], [523757, 4253116], [527744, 4255148],
               [532639, 4257727], [536791, 4259983], [542878, 4263573],
               [543706, 4264038], [546969, 4265559], [583221, 4282464]]


def hazar_floor(depth=150.0, cs=100.0):
    """A flat floor in a strip along the fault, 3.2 km wide on its north side
    and 2.3 km on its south, slopes of 1 in 10, land to 300 m (ASSUMED)"""
    line = np.array(HAZAR_FAULT, float) - HAZAR_CORNER
    x, y = np.meshgrid(np.arange(0, 32001, cs), np.arange(0, 21001, cs),
                       indexing='ij')
    off = np.full(x.shape, np.inf)
    north = np.zeros(x.shape, bool)
    along = np.zeros(x.shape)
    start = -np.hypot(*(line[1] - line[0]))
    for a, b in zip(line[:-1], line[1:]):
        n = np.hypot(*(b - a))
        u = (b - a) / n
        s = np.clip((x - a[0]) * u[0] + (y - a[1]) * u[1], 0, n)
        d = np.hypot(x - a[0] - s * u[0], y - a[1] - s * u[1])
        near = d < off
        off[near] = d[near]
        along[near] = (start + s)[near]
        north[near] = (u[0] * (y - a[1]) - u[1] * (x - a[0]) > 0)[near]
        start += n
    inside = np.minimum(np.where(north, 3200, 2300) - off,
                        np.minimum(along - 1500, 26500 - along))
    return np.clip(-0.1 * inside, -depth, 300)


@example
def releasing_bend_trough():
    trace = [[x - HAZAR_CORNER[0], y - HAZAR_CORNER[1]]
             for x, y in HAZAR_FAULT]
    # so that the lake gets the same mud every year, though it deepens
    mud = [[-285.5, 19.34], [-273.5, 19.64], [-261.5, 19.95],
             [-249.5, 20.27], [-237.5, 20.59], [-225.5, 20.92],
             [-213.5, 21.27], [-201.5, 21.62], [-189.5, 21.62],
             [-177.5, 21.96], [-165.5, 22.30], [-153.5, 22.66],
             [-141.5, 22.84], [-129.5, 23.21], [-117.5, 23.59],
             [-105.5, 23.76], [-93.5, 24.16], [-81.5, 24.56], [-69.5, 24.97],
             [-57.5, 25.39], [-45.5, 25.82], [-33.5, 26.16], [-21.5, 26.14],
             [-9.5, 26.55], [-0.5, 26.86]]
    mud_no_fault = [[-285.5, 19.34], [-273.5, 20.20], [-261.5, 21.14],
             [-249.5, 22.16], [-237.5, 23.29], [-225.5, 24.54],
             [-213.5, 25.94], [-201.5, 27.50], [-189.5, 29.26],
             [-177.5, 31.27], [-165.5, 33.56], [-153.5, 36.23],
             [-141.5, 39.35], [-129.5, 43.06], [-117.5, 47.54],
             [-105.5, 53.07], [-93.5, 60.05], [-81.5, 69.14], [-69.5, 81.48],
             [-57.5, 99.17], [-45.5, 126.69], [-33.5, 175.33],
             [-21.5, 284.62], [-9.5, 755.49], [-0.5, 1000.00]]
    check = (
        '**Main result.** The ranges were written before the runs. '
        '**The bend makes a trough in the right part of the lake, '
        'and the mud laid down earlier is carried away from it, as '
        'in nature. The trough is far too shallow.** Nothing was '
        'tuned. The 3 km of slip and the total of mud are put in, '
        'so they are no tests.\n'
        '\n'
        '| Measure | Nature | Model | Range set before | Within it '
        '|\n'
        '|---|---|---|---|---|\n'
        '| Deepest base of the fill to the thickest place of fig. '
        '11 | 0 | 1.5 km for the mean place, **3.5 km for the '
        'single deepest cell**; both in the northeast third | 2 km '
        'or less, northeast third | yes for the mean place, **no** '
        'for the single cell |\n'
        '| Older layers are thickest farther southwest on the '
        'north side, 4 equal slices of slip | yes | yes: 144, 243 '
        'and 233 m from slice to slice | yes | yes |\n'
        '| That shift over the slip of the north side | - | 0.55 '
        'to 0.63 | 0.5 to 1.5 | yes, but not with other cut-offs |\n'
        '| Base of the fill, deepest less Flat Basin | 416 m | 161 '
        'm, 0.39 of nature | 0.5 to 1.5 | **no** |\n'
        '| The same without the fault, over that with it | - | '
        '0.09 | less than 0.2 | yes |\n'
        '\n'
        'Without the fault the thickest place does not move, so '
        'the second and third row are the work of the fault.\n'
        '\n'
        '**How far to trust this.**\n'
        '\n'
        '- **The pass on the place of the trough depends on the '
        'rule.** "Deepest" and "thickest" are the mean place of '
        'all cells within 2 % of the most, a rule chosen after a '
        'first run that an error in the program had spoiled. The '
        'trough is long and flat: these cells run along 7.3 km of '
        'the fault. So their mean is its middle, and any one cell '
        'says little. Every variant with the fault gives 0.8 to '
        '1.7 km, so the test hardly tells them apart.\n'
        '- **The size of the shift depends on it too;** its '
        'direction does not:\n'
        '\n'
        '| Cells within | Trough to thickest place (km) | The same '
        'from the fault alone, no mud (km) | Steps of the layers '
        'northeast (m) | Shift over slip, old to young |\n'
        '|---|---|---|---|---|\n'
        '| the single most | 3.51 | 3.60 | 87, 446, 583 | 0.99, '
        '1.37, 1.55 |\n'
        '| 1 % | 1.55 | 1.55 | 218, 185, 174 | 0.51, 0.48, 0.46 |\n'
        '| **2 %, the rule** | 1.54 | 1.61 | 144, 243, 233 | 0.55, '
        '0.63, 0.62 |\n'
        '| 5 % | 1.59 | 1.63 | 72, 189, 235 | 0.44, 0.57, 0.63 |\n'
        '\n'
        '- **The shift of the layers needs mud that grows with '
        'depth.** With even mud the thickest place moves the other '
        'way (cut-offs of 1, 2 and 5 %), or back and forth (single '
        'cell). Seen as means over 500 m, the second slice also '
        'lies out of order.\n'
        '- The program gives each side half of the slip, so 1.5 km '
        'moves north of the fault.\n'
        '\n'
        '**Why it is too shallow.** The sinking follows from the '
        'angle between the line and the motion, and from the dip: '
        'at most 242 m here. Motion toward N70E, 5 degrees more, '
        'gives 0.57 of nature. The direction N65E is ASSUMED: it is '
        'the strike of the long straight Havri Fault to the east '
        'in the paper. Published plate motions give N40E to N91E '
        'here, so they do not settle it.\n'
        '\n'
        '**A ridge that is not real.** On the fault at the bend, a '
        'strip some 400 m wide holds little old mud, and the rock '
        'under it stands about 85 m higher than beside it. The '
        'bend does open there, by about 200 m. But the program '
        'stretches the old mud over the gap and keeps the height '
        'of the ground, so rock fills the place (ASSUMED). The '
        'measures above take the deepest base beside this strip.\n'
        '\n'
        '**Not tested, only shown.** Water today 183 m at most and '
        '82 m in the Flat Basin (nature 210 and 71 m). Mean mud '
        '165 m in the Deep Basin and 127 m in the Flat Basin '
        '(nature 205 and 53 m). Mud north over south of the fault '
        '0.97, where nature has far more in the north: the fault '
        'rule lowers both sides alike. In the paper the thickest '
        'places of two young layers lie about 900 m apart (685 m '
        'of it along the fault, read by hand); they have no age. '
        'An older pair is "speculative" in the paper.\n'
        '\n'
        '**A conflict in nature.** The mud of today in the Flat '
        'Basin, 1 mm in a year, would give 286 m in 286,000 years. '
        'Fig. 11 shows about 50 m. So that rate did not hold, or '
        'mud is missing, or the time is wrong.\n'
        '\n'
        '**From the paper.** The line, the 3 km, '
        '1600 m/s in the mud. The slip rate, 10.5 m/ka, '
        'gives 286,000 years. Mud 0.365 m/ka: the mean fill of '
        'fig. 11 over that time.\n'
        '\n'
        '**Assumed.** A flat floor 150 m deep at the start, the '
        'same with and without the fault; a constant lake level; '
        'dip 60 degrees; motion toward N65E; sinking that fades over 1.5 km from the '
        'fault; mud in a straight line with depth (that deeper '
        'places get more is published: Terasmaa 2005); the same '
        'volume of mud every year.\n'
        '\n'
        '**What the model lacks.** Rivers and the fan in the west, '
        'side faults, compaction, slides and changes of the lake '
        'level.\n'
        '\n'
        '**Other inputs,** one change each. The shift is that of '
        'the three older slices, over the slip of the north side.\n'
        '\n'
        '| Run | Trough to thickest place (km) | Shift | Layers in '
        'order | Relief over nature | Deepest water today (m) |\n'
        '|---|---|---|---|---|---|\n'
        '| **As given** | 1.5 | 0.55 to 0.63 | yes | 0.39 | 183 |\n'
        '| Without the fault | 2.8 | 0 | no | 0.03 | 1, full |\n'
        '| Motion N61E | 1.6 | 0.70 to 0.97 | yes | 0.23 | 1, full '
        '|\n'
        '| Motion N70E | 1.6 | 0.55 to 0.77 | yes | 0.57 | 417 |\n'
        '| Motion N90E | 1.7 | 0.12 to 0.21 | yes | 1.14 | 1274 |\n'
        '| Dip 50 | 1.6 | 0.52 to 0.78 | yes | 0.28 | 120 |\n'
        '| Dip 65 | 1.6 | 0.58 to 0.78 | yes | 0.47 | 235 |\n'
        '| Mud even at every depth | 1.5 | -0.51 to -0.41 | **no** '
        '| 0.39 | 276 |\n'
        '| A third of the mud | 1.6 | 0.51 to 0.62 | yes | 0.39 | '
        '327 |\n'
        '| Three times the mud (the lake fills, only 24 of 43 km3 '
        'find room) | 1.5 | 2.8 to 6.2 | no meaning | 0.40 | 2, '
        'full |\n'
        '| Floor 250 m deep at the start | 0.8 | 0.56 to 0.62 | '
        'yes | 0.52 | 256 |\n'
        '| Cells of 200 m | 1.5 | 0.62 to 0.86 | yes | 0.36 | 179 |\n'
        '| Steps of 500 years | 1.5 | 0.53 to 0.63 | yes | 0.39 | '
        '183 |\n'
        '\n'
        'Motion toward N90E reaches the relief of nature, but with '
        '1.3 km of water.')
    return dict(
        cellside=100,
        title='Releasing-bend trough: Lake Hazar, 3 km of slip',
        process='A lake on a left-lateral fault that bends; its floor sinks '
                'at the bend and fills with mud while the two sides slide '
                'past each other; 286 steps of 1000 years (321 x 211 cells '
                'of 100 m)',
        analog='Lake Hazar, East Anatolian Fault, Turkey (Garcia Moreno et '
               'al. 2011, fault, fill and slip: figs 4, 9 and 11)',
        check=check,
        maps={'bathymetry': ('BATHYMETRY', hazar_floor())},
        curves={'mud': (mud, 'multiplier of the mud rate (time ka)'),
                'mud_no_fault': (mud_no_fault, 'the same for the run without '
                                 'the fault (time ka)')},
        variants={'no_fault': (['[[fault]]'], 'the same lake and the same '
                               'mud without the fault',
                               {'curves/mud.toml':
                                'curves/mud_no_fault.toml'})},
        toml='[sediments]\ndiameters = [0.008]  # mm\nbase_fractions = [1]\n'
        '[time]\nstart = -286\nstep_duration = 1  # ka\n'
        'step_count = 286  # 3 km of slip at 10.5 m/ka\n'
        'sealevel = 0  # m, the lake (ASSUMED constant)\n'
        '[pelagic]  # mud, more in deeper water (a straight line: ASSUMED)\n'
        'rate = 0.365  # m/ka: 104 m, the mean fill of fig. 11, in 286 ka\n'
        'composition = [1]\nmin_depth = 0\n'
        'full_depth = 2000  # m: deeper than the lake, so the line goes on\n'
        'time_curve = { include = "{D}/curves/mud.toml" }\n'
        '[[fault]]  # Master Fault\nfactor = 10.49  # m/ka: 3 km in 286 ka\n'
        'type = "sinistral"\ndip = 60\n'
        'strike = 65  # direction of the motion\n'
        'hw_decay = 1500\nfw_decay = 1500\n'
        'taper = "none"  # the fault continues off the grid\n'
        'lateral = true  # the ground moves with the two sides\n'
        'trace = [\n' + '\n'.join(f'  [{a}, {b}],' for a, b in trace) +
        '\n]\n')


# 6 ------------------------------------------------ sequence stratigraphy
def _delta_run(seed, sealevel_rows, sl0, comment, water=300,
               sed=(0.002, 0.006, 0.009), waves=True):
    z = profile([0, 4, 11, 13, 16], [40, 0, -10, -60, -90]) + \
        noise(0.3, seed, 6)                               # shelf edge 11 km
    src = [_river(5000, water, *sed)]
    toml = (_sed(CLASTIC, [0.0, 0.4, 0.6]) + _time(2, 50, sl0, 'sealevel') +
            _disp(0.04) + _channel(src, comment='trunk river'))
    if waves:
        toml += _wave(90, 1.0, 8, 1.0, 0.5)
    return z, toml, {**_curves('disp_level'),
                     'sealevel': (sealevel_rows, comment)}


@example
def falling_stage_wedge():
    sl = [[0, 0], [100, -70]]
    z, toml, curves = _delta_run(18, sl, 0, 'sea level (time ka, m): steady '
                                 'fall')
    return dict(
        title='Falling-stage wedge: forced regression',
        process='sea level falls 70 m in 100 ka',
        analog='Late Pleistocene forced-regressive wedges, Rhone shelf '
               '(Gulf of Lions)',
        check='Shoreline steps basinward and downward, offlapping thin '
              'sandy wedges, top truncated by subaerial erosion, rivers '
              'incise the abandoned shelf.',
        maps={'bathymetry': ('BATHYMETRY', z)}, curves=curves, toml=toml)


@example
def drowning_shoreline():
    sl = [[0, -60], [20, -40], [60, -10], [100, 0]]
    z, toml, curves = _delta_run(19, sl, -60, 'sea level (time ka, m): fast '
                                 'then slowing rise', water=200)
    return dict(
        title='Drowning shoreline: transgression',
        process='60 m rise, fast at first, with modest supply',
        analog='Holocene transgression of the US mid-Atlantic shelf',
        check='Shoreline moves landward, backstepping retrogradational '
              'sands, thin transgressive lag and offshore mud drape over '
              'the shelf.',
        maps={'bathymetry': ('BATHYMETRY', z)}, curves=curves, toml=toml)


@example
def cyclothem_stack():
    sl = sine_sealevel(100, 2, -30, 30, 50, trend=0.1, phase=np.pi / 2)
    z, toml, curves = _delta_run(20, sl, sl[0][1], 'sea level (time ka, m): '
                                 '50 ka cycles of 60 m on a slow rise')
    return dict(
        title='Cyclothem stack: highstand and lowstand cycles',
        process='two full 60 m sea-level cycles on a slow rise',
        analog='Late Pleistocene shelf-margin deltas of the Gulf of Mexico '
               '(Lagniappe delta)',
        check='Alternating highstand deltas on the shelf and lowstand '
              'wedges at the shelf edge, transgressive mud between them, '
              'stacked sequences.',
        maps={'bathymetry': ('BATHYMETRY', z)}, curves=curves, toml=toml)


def _gironde(x, y):
    """The Gironde valley at the lowstand and the ground around it (m above
    today's sea level). x: km from the landward edge, the mouth at 130.5;
    y: km from the axis of the valley"""
    up = 130.5 - x                                  # km upstream of the mouth
    # Ground beside the valley: coastal plain 0.038 m/km to 115 km inland,
    # alluvial plain 0.28 m/km (Allen and Posamentier 1993), 2 m at the mouth
    # ASSUMED; shelf 35 m deep at 10 km (Lericolais et al. 2001, text) and 50,
    # 100 and 200 m at 35, 85 and 130 km (read from their fig. 1)
    bay = 2 + 0.038 * 115
    ground = np.interp(up, [-130, -85, -35, -10, 0, 115, 215],
                       [-200, -100, -50, -35, 2, bay, bay + 28])
    # Floor: 45 m deep at the mouth; inland read from the boreholes of Allen
    # and Posamentier (1993, fig. 5, A-A'); straight to 70 m deep 50 km off,
    # where the valley ends (Lericolais et al. 2001)
    floor = np.interp(up, [-50, 0, 50, 74, 94, 106, 115, 136],
                      [-70, -45, -37, -30, -23.5, -16, -10.5, -5])
    # Full width (km): inland read from the map of Allen and Posamentier
    # (fig. 2), scaled so that the widest reach is their 20 km; 11.4 at the
    # mouth and 4.3 at 75 km (sections B-B' and C-C', fig. 5); 5.6 off the
    # mouth (Lericolais et al. 2001, fig. 3)
    width = np.interp(up, [-10, 0, 8, 21, 27, 38, 59, 66, 75, 115, 136],
                      [5.6, 11.4, 18, 20, 19, 12, 12.5, 6, 4.3, 6, 5])
    # Across: 0 the floor, 1 the ground beside it, by the distance from the
    # axis over the half width: B-B' at the mouth (the mean of its two
    # sides), C-C' at 75 km and off the mouth, between them in proportion
    u = np.abs(y) / (width / 2)
    side_b = np.interp(u, [0, 0.25, 0.5, 0.65, 0.85, 1],
                       [0, 0.12, 0.21, 0.41, 0.55, 1])
    side_c = np.interp(u, [0, 0.72, 1], [0, 0, 1])
    part = np.interp(up, [-10, 0, 75], [1, 0, 1])
    side = part * side_c + (1 - part) * side_b
    valley = floor + (ground - floor) * side
    cut = (up >= -50) & (u < 1)
    return np.where(cut, np.minimum(valley, ground), ground), cut


@example
def incised_valley_fill():
    x, y = XK * 15, YK * 15                         # km, cells of 1.5 km
    z, _ = _gironde(x, y - 75)
    z = z + noise(0.3, 21, 6)
    # Mt/a as volume with pores (2650 kg/m3, porosity 0.4: ASSUMED)
    rate = 1e9 / (2650 * (1 - 0.4)) / (SECONDS_PER_KA / 1000)  # m3/s
    row = (f'  [750, 75000, 4000, 0, {rate * 0.35:.4g}, {rate * 0.35:.4g}, '
           f'{rate * 2.2:.4g}],\n')
    return dict(
        title='Incised valley fill: the Gironde since 18 ka BP at its real '
              'size',
        process='the valley of the Gironde as it was at the lowstand 18 '
                'ka BP, 45 m deep at the mouth and up to 20 km wide, '
                'fills with the load of its river while the sea rises '
                '120 m and then stands; rivers and tides, no waves (160 '
                'x 100 cells of 1.5 km, 18 ka in 36 steps)',
        analog='Gironde estuary, south-west France (Allen and '
               'Posamentier 1993, Journal of Sedimentary Petrology 63, '
               '378-391, valley, fill and tides; Lericolais et al. 2001, '
               'Marine Geology 175, 183-197, the valley on the shelf; '
               'Kapsimalis et al. 2004, Journal of Coastal Research, '
              'Special Issue 41, river load and size of the estuary; '
              'Fuentes-Cid et al. 2014, Comptes Rendus Geoscience '
              '346, 28-36, flood)',
        check='**Main result.** The valley is an input, taken from boreholes '
              'and seismic lines; the run shows how it fills from the '
              'lowstand to today. The order of events is the known one: the '
              'river passes through to the shelf while the sea is low, the '
              'sea floods the valley, and since 4 ka BP a delta fills its '
              'head. But the fill falls short: **the open estuary is 898 km2 '
              'where nature has about 560, the delta front stands 63 km from '
              'the mouth where nature has it at 33 to 40, and the outer '
              'valley stays nearly empty** (fill in its axis 12 m near the '
              'mouth; nature up to 45). Much of this is the budget and not '
              'the processes: see "Is there enough sediment?".\n'
              '\n'
              'Matches:\n'
              '\n'
              '- Since 4 ka BP hardly any gravel or sand of the river passes '
              'the mouth (1 %); nature the same (Allen 1972, as cited by '
              'Allen and Posamentier 1993).\n'
              '- Before the sea came in, the river laid only its own bed in '
              'the valley, and from 95 to 40 km that bed is 7 to 14 m thick; '
              'nature about 10 m.\n'
              '\n'
              'Misses:\n'
              '\n'
              '- **Hardly any fill in the outer valley.** The mean fill of '
              'the section is 1 m near the mouth, 2 m at 20 km and 3 m at 40 '
              'km. In nature the axis holds 45 m at the mouth, the upper '
              'part, up to 25 m, sand that waves and tides brought in from '
              'the open coast. There are no waves and no coastal sand here.\n'
              '- **The open estuary is 60 % too large** (853 km2 of it below '
              'low water).\n'
              '- **Too little mud leaves:** 16 % of the mud of the last 4 ka '
              'passes the mouth, and on other random grounds less (below). In '
              'nature it is between about 25 % (Castaing 1981, as cited by '
              'Allen and Posamentier 1993) and about 60 % (Kapsimalis et al. '
              '2004): the two papers disagree, and the run is outside both.\n'
              '- **The river cuts 14 m below the measured floor,** one '
              'cell (1.5 km) wide, from the mouth to 50 km inland. To '
              'the model the Tertiary carbonate is loose gravel of 2 mm.\n'
              '- **Half of the river bed is mud** where nature has '
              'gravel and coarse sand: the rule for rivers lays one part '
              'of mud with each part of sand and gravel.\n'
              '- **The plain at the head grows too high,** 12 m at the '
              'bayline (nature about 5). There the river leaves the valley '
              'from 2.5 ka BP on and runs over the plain beside it. On this '
              'ground it reaches the open coast 15 km beside the mouth for '
              'most of two of the last three steps and builds a second delta '
              'there, up to 13 m thick.\n'
              '\n'
              '**Where the river\'s sediment lies,** in % of what it '
              'brought: all (gravel, sand, mud).\n'
              '\n'
              '| | Whole run, 32.8 km3 | Last 4 ka | Nature today |\n'
              '|---|---|---|---|\n'
              '| Valley, mouth to bayline | 36 (40, 40, 35) | 63 (39, 57, 67) '
              '| all of the sand, about 40 to 75 % of the fines |\n'
              '| Inland of the bayline | 7 (19, 10, 5) | 17 (47, 24, 11) | |\n'
              '| Beside the valley | 2 (3, 4, 1) | 8 (13, 18, 5) | |\n'
              '| Shelf | 53 (36, 45, 57) | 11 (0, 0, 15) | about 25 to 60 % '
              'of the fines |\n'
              '| Off the grid | 2 | 1 | |\n'
              '\n'
              'Half of the load of the 18 ka lies on the shelf. Most of it '
              'went there before the sea reached the valley, when nature too '
              'had it pass through. No measured share is known to us.\n\n'
              '**How much of this is chance.** Ten grounds with other random '
              'roughness of 0.3 m, this one among them, keep 62 to 76 % of '
              'the last 4 ka in the valley (mean 70), and 1 to 16 % of the '
              'mud passes the mouth (mean 6). This run is the one that loses '
              'most. The mud goes out when the river, off its course at the '
              'bayline, happens to reach the coast beside the mouth. The open '
              'estuary is 864 to 918 km2 on the ten, its front 57 to 69 km '
              'from the mouth.\n'
              '\n'
              '**Along the valley,** in its axis (m). Nature: Allen and '
              'Posamentier (1993), text and fig. 5, read from the plot; '
              '"ground" is today\'s estuarine plain, so there is less '
              'fill under the present channels.\n'
              '\n'
              '| km from the mouth | Fill, run | River bed at its base, '
              'run | Ground today, run | Nature |\n'
              '|---|---|---|---|---|\n'
              '| 2 | 12 | 12 | -48 | fill up to 45, the river bed up to 15 |\n'
              '| 20 | 15 | 15 | -38 | present channel at about -11 |\n'
              '| 40 | 12 | 12 | -33 | river bed about 10, present channel at '
              'about -10 |\n'
              '| 60 | 34 | 8 | 0 | river bed 7, plain at 2 to 3 |\n'
              '| 75 | 37 | 14 | 2 | river bed 6 to 10, plain at 3 |\n'
              '| 95 | 29 | 7 | 5 | river bed 4 to 5, plain at 4 |\n'
              '| 115, the bayline | 35 | 35, all of the fill | 12 | fill 10 '
              '(text), plain at 5 |\n'
              '\n'
              'Inland of the delta front the valley is full, so the '
              'thickness there is the room that was put in and no test '
              'of the model.\n'
              '\n'
              '**The sequence upward** at 60 to 95 km: river bed, half of it '
              'mud (nature: gravel and coarse sand); then mud, 74 to 97 % '
              '(nature: tidal sand and mud); then the delta of the last 4 ka, '
              '58 to 97 % mud with sand and gravel at the top. The sand of '
              'the estuary mouth is missing. The run shows no tidal sand '
              'bars; cells of 1.5 km cannot hold them.\n'
              '\n'
              '**When the sea came in.** Over the floor at the mouth at 8.5 '
              'ka BP, at 40 km at 7.5 and at 75 km at 6.5; nature about 10 ka '
              'BP near the present estuary (Feral 1970, as cited by Allen and '
              'Posamentier 1993). This follows from the assumed sea level and '
              'the measured floor and is no test.\n'
              '\n'
              '**Open estuary** from the mouth to 80 km, where the rivers '
              'meet: 369 km2 at 8 ka BP, 898 at 6, 997 at 4, 952 at 2 and 898 '
              'today. Nature, about 560 km2, is derived and not a published '
              'area: the estuary narrows from at most 11 km near the mouth to '
              'less than 3 km where the rivers meet, 80 km inland (Kapsimalis '
              'et al. 2004), taken as straight sides. The map of Allen and '
              'Posamentier (fig. 2) gives 450 to 730 for the same reach (our '
              'reading; its scale bar and the distances in the text '
              'disagree). At 4 ka BP nearly the whole valley is under water: '
              'that area is the width that was put in.\n'
              '\n'
              "**Is there enough sediment?** Below today's sea level the "
              'valley of the run holds 33 km3. If the present estuary were 10 '
              'm deep on average, about the depth of its channels, about 6 '
              "km3 of water would be left and 27 km3 filled. At today's load "
              'the river brought 18 km3 in the 10 ka since the flooding. So '
              'sand from the coast, a larger load in the past or a smaller '
              'valley is needed, whatever the model. With twice the load the '
              'estuary shrinks to 763 km2 and the front comes to 56 km, but '
              'then 42 % of the mud passes the mouth and the bed load piles '
              'up inland; it is not used here, as nothing measured supports '
              'it.\n'
              '\n'
              '**Can the model cut this valley?** Tested apart, with the same '
              'river and tides from 100 ka BP on ground of loose gravel, sand '
              'and mud without a valley (cells of 2 km, steps of 1 and 0.5 '
              "ka): it cuts to 34 to 35 m below today's sea level near the "
              'mouth with the longer steps and to 43 to 44 m with the shorter '
              'ones (nature 45), but one cell (2 km) wide where nature has up '
              'to 20 km. A river of the model does not widen its valley. That '
              'is why the valley is given here.\n'
              '\n'
              '**Measured inputs.** Valley floor 45 m deep at the mouth, '
              'inland by the boreholes of Allen and Posamentier (1993, '
              'fig. 5); widest 20 km (their text), its width along the '
              'valley from their map (fig. 2), 11.4 km at the mouth and '
              '4.3 km at 75 km with the shapes across from their '
              'sections B-B\' and C-C\'. Off the mouth 5.6 km wide, ending '
              '50 km out at -70 m (Lericolais et al. 2001). Coastal '
              'plain 0.038 m/km, alluvial plain 0.28 m/km, bayline at '
              '115 km (Allen and Posamentier 1993). Shelf 35 m deep 10 '
              'km off the mouth, 50, 100 and 200 m at 35, 85 and 130 km '
              '(Lericolais et al. 2001, text and fig. 1). Lowstand at 18 '
              'ka BP, present sea level since 4 ka BP (Fairbanks 1989, '
              'as cited by Allen and Posamentier 1993). River in flood '
              '4000 m3/s, the flood peak of January 2013 (Fuentes-Cid '
              'et al. 2014). Load 0.7 Mt/a of bed '
              'load and 2.2 Mt/a in suspension (Migniot 1971 and '
              'Castaing 1981, as cited by Kapsimalis et al. 2004).\n'
              '\n'
              '**Derived.** Tidal range 3.95 m, from 5 m at spring and '
              '2.5 m at neap tides (Allen and Posamentier 1993): two '
              'tides of 1.875 and 0.625 m amplitude make these, and the '
              'range is twice the root of their summed squares.\n'
              '\n'
              '**Assumed.**\n'
              '\n'
              '- Sea level: -120 m at the lowstand (the papers say only '
              'that the shore was at or near the shelf edge) and a '
              'straight rise from 18 to 4 ka BP.\n'
              '- River: today\'s load for all of the 18 ka; in flood 3 % '
              'of the time; half of the bed load gravel; grains of 2, '
              '0.5 and 0.01 mm; one river, although two meet 80 km '
              'inland.\n'
              '- Tide: today\'s range at all times; factor 10 m/ka; '
              'critical velocities 1.5 m/s for the older ground and the '
              'gravel, 0.5 m/s for sand and mud.\n'
              '- Older ground: grains of 2 mm, without cement.\n'
              '- Valley: straight, the same on both sides; widths scaled '
              'so that the widest reach is 20 km, because the scale bar '
              'of the map does not fit the distances in the text; its '
              'shape between the sections in proportion; its floor off '
              'the mouth straight to -70 m. One seismic line has more '
              'than 30 m of cut in 35 m of water 10 km off, so about -65 '
              'm where the run has -50 (table).\n'
              '- Ground beside the valley: 2 m high at the mouth; '
              'roughness of 0.3 m. 2650 kg/m3 and porosity 0.4.\n'
              '\n'
              '**What the model lacks.** Waves and the drift along the '
              'coast, which feed the mouth with sand; the widening of '
              'valleys; the circulation driven by the salt, which holds '
              'the mud; hard rock under the river in this set-up.\n'
              '\n'
              '**Other inputs,** one change each. Chance alone (see above) '
              'moves the mud past the mouth by up to 15 points and the '
              'estuary by up to 54 km2, so smaller differences between two '
              'rows mean nothing.\n'
              '\n'
              '| Run | Kept in the valley, whole run (%) | Last 4 ka: '
              'gravel/sand/mud (%) | Mud past the mouth, last 4 ka (%) | '
              'Open estuary (km2) | Delta front (km from the mouth) | '
              'Lowest cut 2 km inside the mouth (m) | Fill at 2 and 20 '
              'km (m) |\n'
              '|---|---|---|---|---|---|---|---|\n'
              '| **As given** | 36 | 39/57/67 | 16 | 898 | 63 | -60 | 12, 15 '
              '|\n'
              '| Other random roughness of the ground | 39 | 37/60/81 | 3 | '
              '878 | 60 | -60 | 6, 15 |\n'
              '| No tide | 41 | 36/55/69 | 13 | 839 | 56 | -60 | 21, 17 |\n'
              '| Tidal range 2.5 m (neap) | 37 | 34/51/61 | 21 | 864 | 58 | '
              '-60 | 15, 15 |\n'
              '| Tidal range 5 m (spring) | 33 | 41/57/66 | 18 | 918 | 69 | '
              '-60 | 0, 13 |\n'
              '| Tide factor 3 m/ka | 35 | 34/53/66 | 16 | 902 | 63 | -60 | '
              '12, 15 |\n'
              '| Tide factor 30 m/ka | 36 | 33/53/66 | 15 | 904 | 63 | -60 | '
              '3, 15 |\n'
              '| River in flood 10 % of the time | 45 | 75/86/90 | 5 | 878 | '
              '60 | -71 | 0, 7 |\n'
              '| A quarter of the bed load gravel | 38 | 47/66/76 | 12 | 884 '
              '| 60 | -63 | 1, 16 |\n'
              '| Mud 0.02 mm | 36 | 33/50/61 | 20 | 873 | 60 | -60 | 8, 15 |\n'
              "| No mud laid with the river's sand and gravel | 37 | 48/72/98 "
              '| 2 | 932 | 72 | -60 | 0, 11 |\n'
              '| Steps of 0.25 ka | 36 | 43/64/77 | 8 | 904 | 63 | -63 | 0, '
              '15 |\n'
              '| Older ground 1 m/s | 35 | 38/55/64 | 19 | 909 | 63 | -60 | '
              '14, 15 |\n'
              '| Older ground 2 m/s | 34 | 35/51/59 | 23 | 918 | 68 | -60 | '
              '3, 15 |\n'
              '| Half the load | 36 | 59/74/86 | 4 | 994 | 90 | -78 | 0, 4 |\n'
              '| Twice the load | 31 | 11/18/30 | 42 | 763 | 56 | -57 | 17, '
              '19 |\n'
              '| Lowstand at -100 m | 39 | 41/58/69 | 15 | 857 | 54 | -55 | '
              '3, 11 |\n'
              '| Ground beside the valley 10 m higher | 41 | 66/84/91 | 2 | '
              '850 | 56 | -60 | 12, 15 |\n'
              '| Straight floor, 0.23 m/km, rounder valley | 33 | 32/38/51 | '
              '24 | 878 | 66 | -46 | 1, 14 |\n'
              '| Valley floor at -65 m 10 km off the mouth | 36 | 34/54/67 | '
              '15 | 902 | 63 | -61 | 7, 16 |\n'
              '| Cells of 1 km | 37 | 47/66/75 | 12 | 908 | 62 | -61 | 6, 19 '
              '|\n'
              '\n'
              '- The tide changes little: without it the estuary is 839 km2, '
              'with 5 m 918.\n'
              '- No input alone gives the size of today\'s estuary; the '
              'load matters most.\n'
              '- The time in flood sets how deep the river cuts: 25 m below '
              'the measured floor with 10 %.\n'
              '- Ground 10 m higher beside the valley keeps the river inside '
              'it: the valley then keeps 87 % of the last 4 ka, but the '
              'estuary is still 850 km2.\n'
              '- Smaller cells, shorter steps and another valley shape change '
              'little, except close to the mouth: how deep the river cuts '
              'there and the fill on top are the least certain numbers.',
        cellside=1500.0,
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves={},
        toml='[sediments]\n'
        '# 1: the older ground, Tertiary carbonate, everything that is there '
        'at the start. ASSUMED to\n'
        '# give way like loose gravel of 2 mm; the river brings none\n'
        '# 2, 3 and 4: gravel, sand and mud of the river. Grain sizes '
        'ASSUMED; NOTE.md shows mud of 0.02 mm\n'
        'diameters = [2, 2, 0.5, 0.01]  # mm\n'
        'base_fractions = [1, 0, 0, 0]\n'
        '[time]\n'
        'start = -18  # ka: the lowstand (Allen and Posamentier 1993)\n'
        'step_duration = 0.5  # ka\n'
        'step_count = 36  # 18 ka in all\n'
        'sealevel = 0  # m\n'
        '# Present level since 4 ka BP (Allen and Posamentier 1993). '
        'ASSUMED: -120 m at the lowstand and\n'
        '# a straight rise\n'
        'sealevel_curve = [[-18, -120], [-4, 0], [0, 0]]\n'
        '[tide]\n'
        '# 3.95 m, derived from 5 m at spring and 2.5 m at neap tides (Allen '
        'and Posamentier 1993): two\n'
        '# tides of 1.875 and 0.625 m amplitude; 2 x the root of their '
        'summed squares. ASSUMED the same\n'
        '# at all times\n'
        'range = 3.95  # m\n'
        '# ASSUMED: how fast the bed gives way; NOTE.md shows 3, 10 and 30\n'
        'factor = 10  # m/ka\n'
        '# ASSUMED; NOTE.md shows 1 and 2 m/s for the older ground\n'
        'critical_velocity = [1.5, 1.5, 0.5, 0.5]  # m/s, per sediment\n'
        '[[channel]]  # Garonne and Dordogne, taken as one river\n'
        'factor = 1\n'
        '# water: 4000 m3/s, the flood peak of January 2013 (Fuentes-Cid et '
        'al. 2014). The share of\n# the time is ASSUMED\n'
        'flood_share = 0.03\n' +
        MEASURED + ' 0.7 Mt/a of bed\n'
        '# load and 2.2 Mt/a in suspension (Migniot 1971 and Castaing 1981, '
        'as cited by Kapsimalis\n'
        '# et al. 2004). ASSUMED: the same for 18 ka,\n'
        '# half of the bed load gravel, 2650 kg/m3 and porosity 0.4\n'
        'sources = [  # x (m), y (m), water (m3/s), sediment of each type '
        '(m3/s)\n' + row + ']\n'
        '[provenance]  # tells the river\'s own sediment from the older '
        'ground\n'
        'basement = "old_ground"\nchannel = ["river"]\n')


def _wave_currents(k=0.39, drag=0.01, mixing=0.2, gamma=0.78):
    return (f'[wave_currents]  # longshore current and sand drift, published '
            f'equations\ntransport_coefficient = {k:g}  # of the CERC (1984) '
            f'drift, significant height\ndrag = {drag:g}  # bottom friction of '
            f'the current\nmixing = {mixing:g}  # lateral mixing across the '
            f'surf zone\nbreaker_index = {gamma:g}  # breaking height over '
            f'depth\n')


@example
def longshore_spit():
    # Straight coast in the south; north of y = 6 km the coast steps back
    # west into a bay, so the drift runs on past the corner into deeper water
    # Steep shoreface and deep water offshore, so that the swell reaches
    # the coast; the bay floor is a 15 m deep platform, below the surf zone
    bay = 1 / (1 + np.exp(-(YK - 6.2) / 0.4))              # 0 south, 1 bay
    xs = 5.0 - 3.5 * bay                                   # shoreline x (km)
    z = np.interp(XK - xs, [-6, 0, 0.3, 0.8, 1.5, 2.5, 4, 20],
                  [30, 0, -2, -6, -15, -60, -100, -100])
    floor = np.interp(XK, [0, 1.5, 3, 7, 9, 16], [0, -10, -15, -15, -100, -100])
    z = z + bay * (np.maximum(z, floor) - z)
    z = smooth(z, 2) + noise(0.2, 22, 6)
    src = [_river(1000, 300, 0.0, 0.012, 0.004)]
    return dict(
        title='Longshore spit: drift-built spit at a coastal corner',
        process='river in the south, oblique swell from the east-south-east '
                'driving a longshore current to the north; the coast steps '
                'back west into a 15 m deep bay north of y = 6 km; sandy '
                'coastal plain',
        analog='Sandy Hook spit, New Jersey',
        check='Sand leaves over the edges and none comes in (the default), '
              'so the only new sand is that of the small river. The '
              'shoreline in the south holds its place while the shoreface '
              'below it is worn by up to about 12 m; the sand is laid down '
              'deeper, most of it 25-45 m deep: a belt along the southern '
              'coast up to some 20 m thick and a lobe round the corner, at '
              'y = 5.5-7 km, up to some 24 m thick. The longshore current '
              'reaches 0.9 m/s in the first step and fades along most of '
              'the coast as the shoreface deepens. No spit grows across the'
              ' bay mouth: that takes much more sand from beyond the south '
              'edge. [wave_currents] south_inflow gives such a supply (m3/s'
              ' of each sediment) or, with "continues", sand without a '
              'limit, which in steps of 0.02 ka builds a shoal across the '
              'bay to the north edge within 60 years.',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves=_curves('disp_level'),
        toml=_sed(CLASTIC, [0.0, 0.8, 0.2]) + _time(2, 50, 0) +
        _disp(0.02) + _channel(src, comment='feeder river') +
        _wave(120, 1.5, 9, 1.0, 0.1) + _wave_currents())


def _sheet_flow(factor, sed, plume, smap, comment=''):
    return (f'[[sheet_flow]]{"  # " + comment if comment else ""}\n'
            f'factor = {factor:g}  # water (m3/s) per unit of the source map\n'
            f'sed_factor = {sed:g}  # sediment (m3) per m3/s of water, '
            f'unit slope and ka\n'
            f'plume_length = {plume:g}  # m, plume length of the finest '
            f'sediment\n'
            f'map = "{{D}}/maps/{smap}.grid"\n')


@example
def sheetflood_fan_delta():
    # Steep range in the west, a gravelly piedmont and a narrow coastal plain,
    # then a steep coast into deep water; rain over a catchment in the range
    # runs off as sheet flow, which builds a fan delta into the sea
    z = np.interp(XK, [0, 2.0, 4.3, 4.5, 5.0, 7.0, 16],
                  [500, 150, 3, 0, -20, -300, -500])
    z = smooth(z, 2) + noise(1.0, 23, 6)
    catch = np.exp(-((YK - 5.0) / 1.2) ** 2) * (XK < 1.8)
    return dict(
        title='Sheetflood fan delta: unconfined floods building a fan into '
              'the sea',
        process='a steep range in the west with a 3 km wide catchment, a '
                'gravelly piedmont and a narrow coastal plain, then a steep '
                'coast into deep water; rain over the catchment runs off as '
                'sheet flow (30 m3/s on average), eroding the range and '
                'spreading over the piedmont to the sea, where its load '
                'settles: coarse grains next to the coast, mud in a plume',
        analog='Dahab and Nuweiba fan deltas, Gulf of Aqaba',
        check='The catchment lowered by sheet flow (about 60 m in 100 ka); '
              'a gravel fan up to about 25 m thick spreading from the range '
              'front, sandier down the fan; at the coast a sandy fan delta '
              'building about 0.4 km out into the sea opposite the '
              'catchment, while the coast on either side, without supply, '
              'retreats a little; mud carried offshore in the plume, about '
              '2 m thick next to the delta and a few cm thick 6 km out. '
              'The flow is spread thin over the fan (a few cm deep for the '
              'long-term mean discharge, listed as SFLOW_DEPTH_MAP).',
        maps={'bathymetry': ('BATHYMETRY', z),
              'catchment': ('SOURCES', catch)},
        curves=_curves('disp_level'),
        toml=_sed(CLASTIC, [0.3, 0.5, 0.2]) + _time(2, 50, 0) +
        _disp(0.02) + _sheet_flow(0.07, 2e6, 2000, 'catchment',
                                  'rain over the catchment'))


# Carbonate growth multiplier vs turbidity (rate, m/ka, at which sediment
# that is not grown builds up nearby): reefs need clear water
CARB_CLARITY = [[0, 1.0], [0.003, 1.0], [0.01, 0.3], [0.02, 0.0]]


@example
def reef_gap_fans():
    # Arid coast as in sheetflood_fan_delta, with a shallow reef platform
    # along the shore; two catchments in the range feed two fan deltas
    z = np.interp(XK, [0, 2.0, 4.3, 4.5, 5.2, 5.5, 7.0, 16],
                  [500, 150, 3, 0, -8, -40, -300, -500])
    z = smooth(z, 2) + noise(1.0, 24, 6)
    catch = (np.exp(-((YK - 2.5) / 0.8) ** 2) +
             np.exp(-((YK - 7.5) / 0.8) ** 2)) * (XK < 1.8)
    return dict(
        title='Reef gap fans: fringing reef cut by fan deltas',
        process='arid coast with a steep range, a gravelly piedmont and a '
                'shallow reef platform along the shore; two catchments in '
                'the range shed sheet floods that build fan deltas at y = 2.5 '
                'and 7.5 km; carbonate grows on the platform where the water '
                'is clear, less where the fans bring in sediment',
        analog='Fringing reefs of the Gulf of Aqaba between Eilat and '
               'Nuweiba, with gaps at the wadi fan deltas',
        check='A reef 30 to 45 m thick grows to sea level between and beyond '
              'the fans and builds the edge of the platform about 0.4 km '
              'seawards; opposite each fan there is a gap about 2.7 km wide '
              'with less than 10 m of carbonate, filled by up to 15 m of sand '
              'and gravel from the fan. The water off the fans is turbid '
              '(TURBIDITY_MAP 0.05-0.10 m/ka after 20 ka; the reef stops '
              'growing at 0.02) and clear between them (0.004-0.006). The '
              'reef grows fastest in the first steps and slows as it reaches '
              'sea level. Steps of 4, 1 and 0.5 ka change the bed by 2 to '
              '3 % of its change and the gaps from 2.3 to 3.0 km. In nature: '
              'fans form at the wadi mouths of this coast, and a reef near '
              'Eilat ends abruptly at a fan-like bulge of pebbles (Shaked et '
              'al. 2002, EGU Stephan Mueller Spec. Publ. Ser. 2, 105-111); no '
              'measured width of a gap was found to compare with. Limits: '
              'sea level stays the same for 100 ka, which it did not in '
              'nature, so the reef has no drowned or exposed terraces; the '
              'catchments lose 24 m on average (0.24 m/ka, ASSUMED through '
              'sed_factor, not measured); the shore moves about as far '
              'seawards at the fans as between them, so the fans do not stand '
              'out as bulges.',
        maps={'bathymetry': ('BATHYMETRY', z),
              'catchments': ('SOURCES', catch)},
        curves={**_curves('disp_level', 'carb_level'),
                'carb_clarity': (CARB_CLARITY, 'carbonate growth multiplier '
                                 'vs turbidity (m/ka)')},
        toml=_sed(MIXED, [0.3, 0.5, 0.2, 0.0]) + _time(2, 50, 0) +
        _disp(0.02) + _sheet_flow(0.07, 2e6, 2000, 'catchments',
                                  'rain over the catchments') +
        _growth(1.0, 4) +
        'clarity_curve = { include = "{D}/curves/carb_clarity.toml" }\n')


# Porosity of young sediment falling with burial (Athy's law); muds start
# loose and compact fastest
def _compaction(porosity, decay):
    return ('[compaction]\n'
            f'porosity = [{", ".join(f"{v:g}" for v in porosity)}]'
            '  # at the surface, per sediment\n'
            f'decay_length = [{", ".join(f"{v:g}" for v in decay)}]'
            '  # m, depth where the porosity falls to 1/e\n')


@example
def compacting_mud_delta():
    z = _shelf(25)
    sub = np.clip((XK - 3.0) / 5.0, 0, 1)               # basinward ramp
    src = [_river(5000, 400, 0.1, 0.8, 3.0)]  # high supply: thick muds
    return dict(
        title='Compacting mud delta: a muddy delta sinking under its own '
              'weight',
        process='mud-rich river delta on a slowly subsiding shelf, its '
                'muds compacting as they are buried',
        analog='Mississippi River delta plain, Louisiana (subsidence by '
               'compaction of Holocene muds)',
        check='Mud-rich delta (about 75 % mud) about 10 m thick across the '
              'subsiding shelf and up to about 19 m in a lobe 2-4 km off the '
              'old shoreline; the shoreline builds about 1 km out at the '
              'river mouth, 0.2 km on average. Horizons sink after they form '
              'where mud thickens over them, by up to about 2 m (summary: '
              'horizon lowering by compaction); the surface budget of the '
              'run shows compaction taking about 4 % of the net deposit '
              '(0.023 of 0.60 km3). The rates are far below the mm/a of the '
              'Holocene Mississippi delta plain, whose muds were laid down '
              'much faster.',
        maps={'bathymetry': ('BATHYMETRY', z), 'subsidence': ('TECTONICS',
                                                              sub)},
        curves=_curves('disp_level'),
        toml=_sed(CLASTIC, [0.0, 0.3, 0.7]) + _time(2, 50, 0) +
        _disp(0.03) + _channel(src, comment='muddy trunk river')
        + '[[tectonics]]\nfactor = -0.3  # m/ka x map: basinward '
        'subsidence\nmap = "{D}/maps/subsidence.grid"\n' +
        _compaction([0.35, 0.45, 0.75], [2000, 1500, 300]))


def _fault(factor, trace, comment='', **kw):
    s = f'[[fault]]{"  # " + comment if comment else ""}\n'
    s += f'factor = {factor:g}  # m/ka\n'
    for k, v in kw.items():
        s += f'{k} = {v}\n'
    return s + 'trace = [\n' + fmt_rows(trace) + '\n]\n'


@example
def relay_ramp_rift():
    z = profile([0, 4, 16], [60, 8, -25]) + noise(0.5, 26, 6)
    f1 = [[5000, 500], [5000, 6500]]     # western fault, south
    f2 = [[7000, 4000], [7000, 9500]]    # eastern fault, north
    src = [_river(5250, 300, 0.01, 0.03, 0.03),  # through the relay ramp
           _river(2000, 100, 0.004, 0.006, 0.002)]  # over the footwall
    common = dict(type='"normal"', dip=60, hw_side='1  # hanging wall east',
                  hw_decay=3000, fw_decay=1500, fw_ratio=0.2,
                  taper='"elliptical"')
    return dict(
        title='Relay ramp rift: two overlapping normal faults that link',
        process='two en-echelon normal faults overlapping across a relay '
                'ramp; a river enters the rift through the ramp; the faults '
                'hard-link through the ramp half way through the run; the '
                'faults move at the start of each step, in two sub-steps',
        analog='relay ramps of the Gulf of Suez rift, Egypt, and of the '
               'Gulf of Corinth rift, Greece',
        check='Before linkage (40 ka) two hanging-wall depocentres, about '
              '28 m of subsidence each, are separated by the relay ramp '
              '(about 13 m at x = 6.2, y = 5.2 km), which carries the '
              'river into the rift; the log reports the link. After it a '
              'diagonal breaching fault cuts the ramp and the joined fault '
              'subsides along its whole length: at the ramp from 0.33 to '
              'about 0.97 m/ka, and its fill thickens from about 7 m before '
              'the link to about 42 m after it. The summary shows the '
              'faulted area growing (fault subsidence first step: max 0.89 '
              'm/ka over 53 km2; last step: max 1.05 m/ka over 60 km2), '
              'wedges thickening into the faults (max about 71 m), '
              'footwalls eroded (about 0.4 km3) and the shoreline about '
              '1.3 km farther west. Changing order to "end" or substeps '
              'changes the fill a little (0.84 to 0.95 km3 for end/1 to '
              'start/4), never the fault motion.',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves=_curves('disp_level'),
        toml=_sed(CLASTIC, [0.2, 0.4, 0.4]) + _time(2, 50, 0) +
        '[structure]\norder = "start"  # faults move before transport\n'
        'substeps = 2\n' +
        _disp(0.03) +
        _channel(src, comment='relay river and footwall stream')
        + _fault(1.0, f1, 'western fault: links to the eastern one',
                 **common, link_to=2,
                 link_threshold='40  # m of slip: links at 40 ka',
                 time_curve='[[0, 1], [40, 1], [40.5, 1.6], [100, 1.6]]'
                 '  # faster once linked: 1.6 x longer')
        + _fault(1.0, f2, 'eastern fault', **common))


# Regional subsidence: the plate bends under the deposit and the water
# (flexure), and the lithosphere stretched by an older rift cools and sinks
# (thermal subsidence)
@example
def flexural_sag_delta():
    z = profile([0, 2, 9, 12, 16], [60, 0, -20, -70, -90]) + \
        noise(0.3, 27, 6)                               # shelf edge 10 km
    beta = 1.2 + 0.8 * np.clip((XK - 2.0) / 12.0, 0, 1) + \
        0.3 * gauss(12.0, 5.0, 3.0)                     # stretched eastward
    src = [_river(5000, 400, 0.01, 0.04, 0.06)]
    return dict(
        title='Flexural sag delta: a shelf-edge delta loading a cooling '
              'rift margin',
        process='river delta building over a passive margin 2 Myr after '
                'rifting: the stretched lithosphere cools and sinks '
                '(stretching factor 1.2 in the west to 2.2 in the east), '
                'and a thin elastic plate (Te 1 km) bends under the '
                'deposit and the water filling the space',
        analog='post-rift deltas of the Nile and Niger margins, whose '
               'thick deltaic wedges are carried by flexural and thermal '
               'subsidence',
        check='Thermal subsidence grows eastward with the stretching, from '
              'about 1.3 m in the west to about 4.7 m over the most '
              'stretched area (x = 12 km) in 200 ka (summary: thermal '
              'subsidence at the end). The plate bends down under the '
              'shelf-edge wedge (up to about 22 m thick) by up to about 1.9 '
              'm, over a band wider than the wedge, and rises by up to about '
              '1.3 m under the eroded upland in the west (summary: flexural '
              'deflection at the end, positive down). Together they lower '
              'the margin by up to about 6.6 m (TECTONICS is minus the sum '
              'of FLEX_DEFLECTION and THERMAL_SUBS). The river channels '
              'cross the sinking shelf and build the wedge on the slope '
              '(about 0.53 km3); the shoreline steps about 0.4 km back.',
        maps={'bathymetry': ('BATHYMETRY', z), 'beta': ('THERMAL_BETA',
                                                        beta)},
        curves=_curves('disp_level'),
        toml=_sed(CLASTIC, [0.0, 0.4, 0.6]) + _time(5, 40, 0) +
        _disp(0.02) + _channel(src, comment='trunk river') +
        '[flexure]\nelastic_thickness = 1000  # m: flexural parameter '
        'about 5 km\nmantle_density = 3300  # kg/m3\n'
        'sediment_density = 2300  # deposits\nwater_density = 1030\n' +
        '[thermal]\nbeta = "{D}/maps/beta.grid"  # stretching factor\n'
        'rift_end = -2000  # ka: stretching ended 2 Myr before the start\n'
        'time_constant = 62800  # ka\n')


# Lateral motion: the sediment columns move with the fault blocks
@example
def offset_fan_belt():
    z = profile([0, 4, 5, 11, 16], [70, 14, 10, 0, -30]) + \
        noise(0.5, 28, 6)                       # mountain front at 4.5 km
    trace = [[4500, -1000], [4500, 11000]]               # runs north
    src = [_river(3500, 200, 0.01, 0.04, 0.03),
           _river(7000, 200, 0.01, 0.04, 0.03)]
    return dict(
        title='Offset fan belt: river fans carried along a strike-slip '
              'fault',
        process='two rivers cross a dextral strike-slip fault at the foot '
                'of an upland; the eastern block, with the fans built on '
                'it, moves south past the western block (20 m/ka, 2 km in '
                '100 ka); the sediment columns move with the blocks',
        analog='alluvial fans offset along the Dead Sea Transform '
               '(Arava valley) and streams offset by the San Andreas '
               'fault (Carrizo Plain)',
        check='No vertical motion on the straight fault (fault subsidence '
              '0): the blocks only slide, and the log budget shows the '
              'lateral motion. Each block carries its columns 1 km, the '
              'eastern one south and the western one north: the base is '
              'offset by -1 to 1 km in y and none in x, the mid-run layer by '
              'half that (summary: lateral offset). The rivers leave the '
              'upland at the fault; their fans are dragged south with the '
              'eastern block while new fans build at the river exits, so the '
              'deposit (about 0.30 km3, up to about 14 m thick) forms a belt '
              'stretched along the fault (south-north section at x = 5.5 km) '
              'rather than two round fans, with a sharp seam at the fault '
              'where the layers of the two blocks meet. Where a block moves '
              'in over the grid edge (south-west, north-east) the edge '
              'columns are copied in.',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves=_curves('disp_level'),
        toml=_sed(CLASTIC, [0.2, 0.4, 0.4]) + _time(2, 50, 0) +
        _disp(0.03) + _channel(src, comment='upland rivers') +
        _fault(20.0, trace, 'dextral fault: the columns move', type='"dextral"',
               dip=80, hw_side='1  # eastern block (right of the trace)',
               hw_decay=2000, taper='"none"  # continues off the grid',
               lateral='true',
               lateral_decay='0  # rigid blocks'))


@example
def listric_rollover_delta():
    z = profile([0, 3, 6, 16], [15, 2, -20, -60]) + noise(0.5, 29, 6)
    trace = [[6000, -1000], [6000, 11000]]               # runs north
    src = [_river(3000, 300, 0.002, 0.008, 0.012),
           _river(7000, 300, 0.002, 0.008, 0.012)]
    return dict(
        title='Listric rollover delta: growth fault with inclined shear',
        process='a listric normal fault (dip 60 at the surface, flattening '
                'into a detachment at 3 km) cuts a delta shelf; the hanging '
                'wall collapses by antithetic inclined shear (60 degrees), '
                'so it subsides most at the fault and rolls over toward it; '
                'two rivers feed the delta across the fault',
        analog='syn-depositional growth faults of the Niger Delta and the '
               'Texas Gulf Coast (Frio Formation)',
        check='Fault subsidence per step is the same at the start and the '
              'end (constant slip, about 1.15 m/ka at the fault). After '
              '150 m of slip the hanging wall has sunk about 100 m next to '
              'the fault, half of that 2 km away and a tenth 6 km away '
              '(detachment depth / tan(dip), widened by the shear angle): '
              'a rollover basin dipping back toward the fault. It fills '
              'with a growth wedge up to about 80 m thick against the fault '
              '(west-east section at y = 5 km), sand and gravel at its foot, '
              'thinning basinward; the rivers cannot keep up, so the '
              'shoreline steps back about 2 km and the footwall coastal '
              'plain keeps only channel belts.',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves=_curves('disp_level'),
        toml=_sed(CLASTIC, [0.2, 0.4, 0.4]) + _time(2, 50, 0) +
        _disp(0.04) + _channel(src, comment='delta rivers') +
        _fault(1.5, trace, 'listric growth fault', type='"normal"', dip=60,
               hw_side='1  # hanging wall east of the trace',
               fw_ratio=0.1, taper='"none"  # continues off the grid',
               profile='"inclined_shear"', detachment_depth=3000,
               shear_angle='60  # antithetic shear, from horizontal'))


@example
def blind_thrust_fold():
    z = profile([0, 4, 16], [60, 25, -5]) + noise(0.5, 30, 6)
    trace = [[9000, 10500], [9000, -500]]       # runs south: hanging wall west
    src = [_river(2500, 300, 0.004, 0.006, 0.006),
           _river(7500, 300, 0.004, 0.006, 0.006)]
    return dict(
        title='Blind thrust fold: fault-propagation fold with growth strata',
        process='a blind thrust (dip 30, tip 1.2 km deep) folds the plain '
                'above it by trishear (apex 60 degrees); the tip propagates '
                'upward twice as fast as the slip (P/S 2); two rivers from '
                'the upland cross the growing fold',
        analog='Wheeler Ridge fault-propagation fold (San Joaquin Valley, '
               'California) and the growth strata of Sant Llorenc de '
               'Morunys (south Pyrenees)',
        check='No surface break: the log gives at most 0.35 m of uplift per '
              'm of slip. After 200 m of slip the fold crest at x = 7.5 km '
              'stands about 70 m higher, the backlimb falls off westward and '
              'a forelimb about 2.5 km wide drops to the foreland (west-east '
              'section at y = 5 km); the tip rises from 1.2 to 1.0 km, which '
              'steepens the forelimb. The fold plunges to the north and '
              'south (elliptical taper, south-north section at x = 8 km). '
              'The rivers are ponded behind the fold: a backlimb basin with '
              'up to about 10 m of gravel, sand and mud at x = 3-6 km; the '
              'crest is bare or eroded, a thin coarse strip lies on the '
              'upper forelimb and little sediment reaches the foreland.',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves=_curves('disp_level'),
        toml=_sed(CLASTIC, [0.2, 0.4, 0.4]) + _time(2, 50, 0) +
        _disp(0.04) + _channel(src, comment='upland rivers') +
        _fault(2.0, trace, 'blind thrust', type='"reverse"', dip=30,
               hw_side='1  # hanging wall west of the trace (trace runs '
                       'south)',
               fw_ratio='-1  # foreland not uplifted',
               taper='"elliptical"  # fold plunges at both ends',
               profile='"trishear"',
               tip_depth='1200  # m below the surface',
               trishear_angle=60, propagation=2))


@example
def footwall_uplift_gulf():
    z = profile([0, 5, 6.5, 9, 16], [120, 30, 0, -80, -200]) + \
        noise(0.5, 31, 6)
    trace = [[6500, 0], [6700, 5000], [6500, 10000]]     # runs north
    src = [_river(3000, 300, 0.006, 0.006, 0.004),
           _river(7000, 300, 0.006, 0.006, 0.004)]
    return dict(
        title='Footwall uplift gulf: elastic dislocation on a rift margin',
        process='a normal fault (dip 50, from the surface to 10 km depth) '
                'moves an elastic crust: the hanging wall subsides and the '
                'footwall rises, both fading over several km (Okada '
                'solution, slip tapered toward the fault tips); rivers '
                'cross the rising footwall into the deepening gulf',
        analog='southern margin of the Gulf of Corinth (Greece): uplifted '
               'footwall terraces and Gilbert-type fan deltas',
        check='The log gives the response: at most 0.65 m of hanging-wall '
              'subsidence and 0.14 m of footwall uplift per m of slip, at '
              'the fault centre (step about sin(50) = 0.77 of the slip), '
              'less toward the tips. After 150 m of slip the footwall next '
              'to the fault has risen about 17 m, still about 9 m 2.5 km '
              'away, and the hanging wall has sunk about 85 m, still 20 m 8 '
              'km away: broad, smooth flanks, unlike the decay profile. The '
              'rivers cut into the rising upland; the coast stays at the '
              'fault scarp, worn back about 0.8 km; the eroded sediment '
              'builds a coarse wedge up to about 75 m thick against the '
              'fault and fan deltas spreading into the gulf, mud farther out '
              '(west-east section at y = 5 km).',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves=_curves('disp_level'),
        toml=_sed(CLASTIC, [0.2, 0.4, 0.4]) + _time(2, 50, 0) +
        _disp(0.04) + _channel(src, comment='footwall rivers') +
        _fault(1.5, trace, 'rift border fault', type='"normal"', dip=50,
               hw_side='1  # hanging wall east of the trace',
               taper='"elliptical"', profile='"elastic"',
               bottom_depth='10000  # m: lower edge of the fault'))


@example
def fault_bend_piggyback():
    z = profile([0, 5, 8, 16], [80, 30, 2, -25]) + noise(0.5, 32, 6)
    trace = [[6000, 10500], [6000, -500]]       # runs south: hanging wall west
    src = [_river(3000, 300, 0.006, 0.008, 0.008),
           _river(7000, 300, 0.006, 0.008, 0.008)]
    return dict(
        title='Fault-bend piggy-back basin: a thrust sheet over a ramp',
        process='a thrust sheet slides east (8 m/ka) from a lower flat at '
                '2 km depth up a 25 degree ramp onto an upper flat at '
                '400 m depth that runs on under the foreland; the ground '
                'passing over the ramp rises (fault-bend fold) and the sheet '
                'carries it, with the basin on its back, toward the '
                'foreland; two rivers from the hinterland cross the fold',
        analog='piggy-back (thrust-top) basins of the south-central '
               'Pyrenees (Ager and Tremp basins on the Montsec sheet) and '
               'the Pine Mountain thrust sheet, Appalachians',
        check='The log gives 0.42 m of uplift per m of slip (sin 25) '
              'between the surface ends of the two axial surfaces, 0.9 to '
              '4.7 km west of the trace (x = 1.3 to 5.1 km), none '
              'elsewhere. The sheet moves 800 m east in 100 ka (lateral '
              'offset of the base 0.8 km, up to 1 km where a column is '
              'stretched at the front of the ramp): the ground lifted over '
              'the ramp is carried off it, so a flat-crested anticline '
              'about 340 m high forms between a back limb at x = 1.3-2 km '
              'and a forelimb pushed east to x = 5-6 km (west-east section '
              'at y = 5 km). The rivers cross the rising fold and build '
              'deltas on the sheet in front of it (the piggy-back basin, '
              'carried east with the sheet); the eroded forelimb sheds an '
              'apron up to about 65 m thick at its foot, and thin strips '
              'of deposit cling to the back limb.',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves=_curves('disp_level'),
        toml=_sed(CLASTIC, [0.2, 0.4, 0.4]) + _time(2, 50, 0) +
        _disp(0.04) + _channel(src, comment='hinterland rivers') +
        _fault(8.0, trace, 'flat-ramp-flat thrust', type='"reverse"', dip=25,
               hw_side='1  # hanging wall west of the trace (trace runs '
                       'south)',
               taper='"none"  # continues off the grid',
               profile='"fault_bend"',
               detachment_depth='2000  # m: lower flat',
               flat_depth='400  # m: upper flat under the foreland',
               lateral='true  # the sheet carries its columns',
               lateral_decay=0))


@example
def detachment_fold_growth():
    z = profile([0, 3, 16], [10, -30, -60]) + noise(0.5, 33, 6)
    trace = [[9000, 10500], [9000, -500]]                # fold axis
    src = [_river(3000, 300, 0.002, 0.008, 0.012),
           _river(7000, 300, 0.002, 0.008, 0.012)]
    return dict(
        title='Detachment fold growth strata: a fold rising in a delta '
              'front',
        process='shortening of 1 m/ka over a detachment at 1.5 km depth '
                'folds the shelf into an anticline 6 km wide that plunges '
                'to the north and south; two deltas build out from the '
                'west toward and over the growing fold',
        analog='growth strata over detachment folds of the Niger Delta '
               'toe and of the Zagros (Dezful embayment)',
        check='The log gives 0.5 m of crest uplift per m of shortening '
              '(1.5 km depth / 3 km half-width) at the fold centre, less '
              'toward its ends. The crest rises about 50 m in 100 ka at the '
              'centre and emerges as an island (final surface); the deltas '
              'are held back behind the fold: up to about 8 m of layers '
              'thicken into the syncline west of it (x = 3-7 km) and thin '
              'and onlap onto the rising limb (growth strata, west-east '
              'section at y = 5 km); the crest gets no deposit and its '
              'flanks are reworked into strips of sand and gravel; mud '
              'reaches the deeper water east of the fold around its '
              'plunging ends (south-north section at x = 9 km: the fold '
              'dies out to the north and south).',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves=_curves('disp_level'),
        toml=_sed(CLASTIC, [0.2, 0.4, 0.4]) + _time(2, 50, 0) +
        _disp(0.04) + _channel(src, comment='delta rivers') +
        _fault(1.0, trace, 'shortening taken up by the fold',
               type='"reverse"', hw_side=1, taper='"elliptical"',
               profile='"detachment_fold"',
               detachment_depth='1500  # m',
               fold_width='3000  # m: half-width'))


def _stream_power(k, runoff, transport, plume=2000, comment=''):
    return (f'[stream_power]{"  # " + comment if comment else ""}\n'
            f'erodibility = {k:g}  # m/ka per (m3/s)^m at unit slope\n'
            f'm = 0.5  # discharge exponent\nn = 1  # slope exponent\n'
            f'runoff = {runoff:g}  # m/a of rain running off the land\n'
            f'transport = {transport:g}  # m3 per m3/s, unit slope and ka\n'
            f'sediment_erodibility = 2  # deposits erode twice as fast\n'
            f'plume_length = {plume:g}  # m\n')


@example
def thrust_range_foreland():
    z = profile([0, 6, 9, 16], [120, 20, 0, -40]) + noise(3.0, 34, 4)
    trace = [[6500, 8500], [6500, 1500]]        # runs south: hanging wall west
    return dict(
        title='Thrust range and foreland: a rising range cut by rivers',
        process='a thrust ramp (dip 30, 1 m/ka of slip) under a coastal '
                'plain lifts a block 4 km wide and 7 km long, plunging at '
                'its ends, at 0.5 m/ka into a range over 500 ka; rain '
                '(1 m/a of runoff) drains down the land along the steepest '
                'paths, through hollows and lakes, to the sea and cuts the '
                'range by stream power (detachment-limited incision); the '
                'debris builds fans at the foot of the range, fills the '
                'trough behind it and pushes the coast out',
        analog='young ranges at thrust fronts with transverse rivers, '
               'such as the Siwalik front of the Himalaya and the '
               'foothills of western Taiwan (in form only: the Siwalik front '
               'rises up to 15 mm/a, Lave and Avouac 2000, this range '
               '0.5 mm/a)',
        check='The log gives 0.5 m of uplift per m of slip (sin 30) over the '
              'range (x = 2.5-6.5 km, y = 1.5-8.5 km, less toward its ends): '
              '250 m in 500 ka at the centre. Stream power lowers it by '
              'about 1.7 km3 (a third of the 5.6 km3 of uplift): the crest '
              'only by 20 to 30 m, the edges of the steep front and back by '
              '110 to 130 m, cut into valleys about 25-45 m deep that reach '
              'back into the range (at x = 5-6 km). The debris builds '
              'gravelly fans up to about 100 m thick at the foot of the front '
              '(x = 6.6-7.5 km; they slope 6 degrees at the top and less than '
              '2 degrees from x = 7.8 km) and up to about 95 m thick in the '
              'trough behind the range (x = 1-2.4 km), sand over the coastal '
              'plain, and moves the coast about 2.1 km out (mean shoreline '
              'x = 8.8 to 10.9 km), with mud spread offshore. About 0.29 km3 '
              'reaches the sea and 0.08 km3 is carried off the grid, mostly '
              'mud in the plume. With steps of 20 to 1.25 ka the eroded and '
              'the laid down volume change by 1 % or less, the volume '
              'brought to the sea by up to 10 %. Unlike nature: the hanging '
              'wall rises straight up and is not carried over the foreland, '
              'and the plate does not bend under it, so no foredeep forms.',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves={'disp_level': ([[-200, 0.5], [-60, 1], [-30, 2], [-15, 4],
                                [-5, 8], [0, 10], [5, 0.2], [400, 0.2]],
                               'dispersion multiplier vs elevation above '
                               'sea level (m): weak on land, where the '
                               'rivers shape the range')},
        toml=_sed(CLASTIC, [0.2, 0.4, 0.4]) + _time(10, 50, 0) +
        _disp(0.04) +
        _fault(1.0, trace, 'thrust ramp under the range', type='"reverse"',
               dip=30, hw_side='1  # hanging wall west of the trace',
               taper='"elliptical"  # the range plunges at its ends',
               profile='"fault_bend"', detachment_depth='2000  # m') +
        _stream_power(100, 1.0, 1e8, comment='rivers cutting the range'))


@example
def thrust_load_foredeep():
    z = profile([0, 5, 9, 16], [100, 30, 0, -30]) + noise(3.0, 35, 4)
    trace = [[5000, 10500], [5000, -500]]       # runs south: hanging wall west
    return dict(
        title='Thrust-load foredeep: a flexural foreland basin',
        process='a thrust ramp (dip 30, 2 m/ka of slip) lifts a sheet 4 km '
                'wide at 1 m/ka into a range over 500 ka; the thickened '
                'crust is a load (2600 kg/m3) on a thin elastic plate '
                '(Te 500 m), which bends down under and in front of the '
                'range; rivers cut the range by stream power and fill the '
                'foredeep, and the sea floods it',
        analog='flexural foreland basins in front of growing thrust '
               'belts: the Ebro basin (Pyrenees), the Swiss Molasse '
               '(Alps) and the Ganges foredeep (Himalaya), at a small '
               'scale',
        check='The log gives 0.5 m of uplift per m of slip over the sheet (x '
              '= 1-5 km) and lists the structural uplift density 2600 kg/m3 '
              'for the flexure. The plate bends down by up to about 200 m '
              'under the range (x = 3 km, y = 5 km), about 135 m at the '
              'thrust front, fading eastward to nothing at x = 13 km with a '
              'slight bulge (about 3 m up) beyond (summary: flexural '
              'deflection at the end, positive down; less toward the north '
              'and south ends of the grid, where the load stops). The range '
              'still rises to about 390 m. The foredeep in front of it sinks '
              'below sea level, the shoreline steps back about 3.6 km to the '
              'thrust front (mean x = 8.9 to 5.3 km), and the debris of the '
              'range (about 3.8 km3 eroded) fills it with a wedge that '
              'thickens toward the front: about 200 m of gravel and sand at '
              'its foot, thinning to about 10 m of mud 4 km out (west-east '
              'section at y = 5 km); a river keeps a gap through the range '
              'near y = 4 km, and the hinterland trough behind the range '
              'fills with up to about 75 m.',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves={'disp_level': ([[-200, 0.5], [-60, 1], [-30, 2], [-15, 4],
                                [-5, 8], [0, 10], [5, 0.2], [400, 0.2]],
                               'dispersion multiplier vs elevation above '
                               'sea level (m): weak on land, where the '
                               'rivers shape the range')},
        toml=_sed(CLASTIC, [0.2, 0.4, 0.4]) + _time(10, 50, 0) +
        _disp(0.04) +
        _fault(2.0, trace, 'thrust ramp under the range', type='"reverse"',
               dip=30, hw_side='1  # hanging wall west of the trace',
               taper='"none"  # continues off the grid',
               profile='"fault_bend"', detachment_depth='2000  # m') +
        _stream_power(100, 1.0, 1e8, comment='rivers cutting the range') +
        '[flexure]\nelastic_thickness = 500  # m: flexural parameter about 3 km\n'
        'mantle_density = 3300  # kg/m3\n'
        'sediment_density = 2300  # deposits\nwater_density = 1030\n'
        'tectonic_density = 2600  # the thrust sheet loads the plate\n')


_RANGE_DISP = ([[-200, 0.5], [-60, 1], [-30, 2], [-15, 4], [-5, 8], [0, 10],
                [5, 0.2], [400, 0.2]],
               'dispersion multiplier vs elevation above sea level (m): '
               'weak on land, where rivers and hillslopes shape the range')


def _hillslope(k, sc=0, comment=''):
    s = (f'[hillslope]{"  # " + comment if comment else ""}\n'
         f'diffusivity = {k:g}  # m2/ka: soil creep on land\n')
    if sc:
        s += f'critical_slope = {sc:g}  # non-linear creep near this slope\n'
    return s


@example
def orographic_range_rain():
    z = profile([0, 6, 9, 16], [120, 20, 0, -40]) + noise(3.0, 36, 4)
    trace = [[6500, 8500], [6500, 1500]]        # runs south: hanging wall west
    return dict(
        title='Orographic range: rain on the windward front, hillslope creep',
        process='the thrust range of example 34 (dip 30, 1 m/ka of slip, '
                'fault-bend fold) rises in a wind from the sea in the east; '
                'the rain (0.6 m/a of runoff at sea level) doubles every km '
                'of height and grows on slopes facing the wind, so the '
                'eastern front is wetter than the western back slope; '
                'rivers cut it by stream power and soil creep (hillslope '
                'diffusion, non-linear near a slope of 0.6) rounds the '
                'valley sides; the erosion and exhumation of each step are '
                'written as maps',
        analog='ranges with a windward-lee rainfall contrast, such as the '
               'Southern Alps of New Zealand and the Olympic Mountains '
               '(Washington), at a small scale',
        check='The log lists the orographic rain (gradient 1 per km, wind '
              'from 90 degrees, windward factor 20) and the hillslope '
              'diffusivity. Over 500 ka the EXHUMATION map (eroded '
              'thickness summed since the start; structure_analysis.py '
              'gives its mean along y = 5 km per km) is about twice as '
              'large on '
              'the eastern, windward front of the range (x = 5-6.5 km, mean '
              'about 85 m) as on its western back slope (x = 2.5-4 km, about '
              '35 m); without the orographic rain the two are close (about '
              '55 and 45 m). Hillslope creep moves about 0.3 km3 of ground '
              'into the valleys and onto the plains at the foot of the '
              'range (the hillslope row of the surface budget) and the fans '
              'at the foot of the eastern front (up to about 90 m) are '
              'thicker than the fill of the trough behind the range (up to '
              'about 75 m).',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves={'disp_level': _RANGE_DISP},
        toml=_sed(CLASTIC, [0.2, 0.4, 0.4]) + _time(10, 50, 0) +
        _disp(0.04) +
        _fault(1.0, trace, 'thrust ramp under the range', type='"reverse"',
               dip=30, hw_side='1  # hanging wall west of the trace',
               taper='"elliptical"  # the range plunges at its ends',
               profile='"fault_bend"', detachment_depth='2000  # m') +
        _stream_power(100, 0.6, 1e8, comment='rivers cutting the range') +
        'rain_gradient = 1  # rain doubles every km of height\n'
        'wind_azimuth = 90  # wind from the east (the sea)\n'
        'windward_factor = 20  # more rain on slopes facing the wind\n' +
        _hillslope(20, 0.6, 'soil creep on the slopes') +
        '[maps]\nerosion = true  # EROSION and EXHUMATION of every step\n')


@example
def critical_taper_wedge():
    z = profile([0, 9, 12, 16], [100, 10, 0, -30]) + noise(2.0, 37, 4)
    traces = [[[3500, 10500], [3500, -500]], [[6000, 10500], [6000, -500]],
              [[8500, 10500], [8500, -500]]]
    kw = dict(type='"reverse"', dip=30, hw_side=1,
              taper='"none"  # continues off the grid',
              profile='"fault_bend"', detachment_depth='1500  # m')
    return dict(
        title='Critical-taper wedge: thrusts that break forward in turn',
        process='three thrusts 2.5 km apart over a detachment at 1.5 km '
                'depth (dip 30, 2 m/ka of slip each when active) take the '
                'shortening one at a time: a new thrust starts in front of '
                'the wedge when its surface slopes at the critical taper '
                '(3 degrees) from its highest crest to the next thrust, an '
                'inner thrust slips out of sequence when the wedge is below '
                'it; rivers erode the wedge and fill the foreland',
        analog='forward-breaking thrust wedges with out-of-sequence '
               'thrusting, such as the Taiwan foothills and the sub-Andean '
               'belt of Bolivia, at a small scale',
        check='The log reports when each thrust starts (in sequence, from '
              'west to east: the middle one at 150 ka and the eastern one '
              'at 360 ka, each once the wedge reaches the critical taper of '
              '3 degrees) and when an inner one slips out of sequence to '
              'build the wedge back up (the western one from 160 ka, the '
              'middle one from 370 ka). The crests rise in turn, the inner '
              'ones highest (about 330-410 m at the end, the frontal one '
              'about 150 m), and the surface of the wedge from x = 3 to 9 '
              'km keeps close to the critical taper (about 3 degrees). The '
              'FAULT_THROW of each step shows which thrust slipped '
              '(structure_analysis.py lists where the largest throw is '
              'through time). The '
              'rivers cut the crests (EXHUMATION up to about 350 m) and the '
              'debris fills the lows between the sheets and the foreland '
              'in front of the active thrust.',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves={'disp_level': _RANGE_DISP},
        toml=_sed(CLASTIC, [0.2, 0.4, 0.4]) + _time(10, 60, 0) +
        _disp(0.04) +
        ''.join(_fault(2.0, t, f'thrust {i + 1}', **kw)
                for i, t in enumerate(traces)) +
        '[thrust_sequence]  # one thrust at a time\n'
        'faults = [1, 2, 3]  # hinterland to foreland\n'
        'rule = "taper"\n'
        'critical_taper = 3  # degrees\n' +
        _stream_power(50, 0.5, 1e8, comment='rivers cutting the wedge') +
        _hillslope(10, comment='soil creep on the slopes') +
        '[maps]\nerosion = true  # EROSION and EXHUMATION of every step\n')


@example
def trishear_folded_layers():
    z = profile([0, 16], [-3, -12]) + noise(0.5, 38, 6)
    trace = [[9000, 10500], [9000, -500]]       # hanging wall west
    sl = [[0, 0], [150, 150], [250, 180]]
    return dict(
        title='Trishear folded layers: a blind thrust folds a carbonate '
              'platform',
        process='a carbonate platform keeps up with a fast sea-level rise '
                'for 150 ka (pre-growth beds, about 150 m); then a blind '
                'thrust (dip 30, 2 m/ka, upper tip 400 m deep, apex 60 '
                'degrees, P/S 1) folds it by trishear for 100 ka while the '
                'platform keeps growing over the fold; the buried layers '
                'move with the displacement at their own depth '
                '(fold_layers), so the older beds, nearer the tip, fold '
                'more tightly than the surface and the growth strata',
        analog='fault-propagation folds with growth strata such as the '
               'Sant Llorenc de Morunys fold (south Pyrenees) and the '
               'folded carbonate platforms of the Zagros',
        check='The log reports the folding of buried layers. The platform '
              'keeps up with the sea-level rise: about 150 m of pre-growth '
              'beds (0-150 ka). In the west-east section at y = 5 km the '
              'horizons are folded over the tip, and the older the horizon '
              'the steeper and narrower its forelimb: about 23.5 degrees '
              'over 100 m for the oldest, 15 degrees over 200 m in the '
              'middle of the pre-growth beds, about 10 degrees in the '
              'growth strata and 8.4 degrees at the surface (structure_'
              'analysis.py with --x 6 12). With fold_layers = false all '
              'pre-growth horizons keep one forelimb (14 degrees over 200 '
              'm). The growth strata (150-250 ka) thin from about 30 m off '
              'the fold to 0-2 m over the crest, which grows up to sea '
              'level. HORIZON_SHIFT holds how far each horizon moved apart '
              'from the surface: up to about 40 m on the forelimb.',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves={**_curves('carb_level'),
                'sea_level': (sl, 'sea level (time ka, level m)')},
        toml=_sed(MIXED, [0.1, 0.4, 0.4, 0.1]) +
        _time(2.5, 100, 0, 'sea_level') +
        '[[dispersion]]\nfactor = 0.02  # m2/ka\n' +
        _growth(1.2, 4) +
        _fault(2.0, trace, 'blind thrust', type='"reverse"', dip=30,
               hw_side='1  # hanging wall west of the trace',
               fw_ratio='-1  # foreland not uplifted',
               taper='"elliptical"  # the fold plunges at both ends',
               profile='"trishear"',
               tip_depth='400  # m below the surface',
               trishear_angle=60, propagation=1,
               time_curve='[[0, 0], [150, 0], [150.5, 1], [250, 1]]  '
                          '# starts at 150 ka') +
        '[structure]\nfold_layers = true  # buried layers fold at their '
        'own depth\nfold_depth_step = 10  # m\n')


@example
def thrust_stack_repeat():
    z = profile([0, 4, 7, 16], [40, 5, -15, -30]) + noise(0.5, 39, 6)
    traces = [[[6000, 10500], [6000, -500]], [[9000, 10500], [9000, -500]]]
    src = [_river(3000, 300, 0.01, 0.03, 0.03),
           _river(7000, 300, 0.01, 0.03, 0.03)]
    kw = dict(type='"reverse"', dip=30, hw_side=1,
              taper='"none"  # continues off the grid',
              profile='"fault_bend"', detachment_depth='1500  # m',
              lateral='true  # the sheet carries its columns',
              lateral_decay=0)
    return dict(
        title='Thrust stack: imbricates carry their hanging wall over the '
              'basin fill',
        process='deltas fill a basin for 100 ka; then two emergent thrusts '
                '(dip 30, 10 m/ka) break forward one after the other '
                '(thrust sequence by slip: 600 m on the western one, then '
                'the eastern one); each carries its hanging wall east over '
                'the footwall (stack_thrusts), so the basin fill in front '
                'of it is overridden and buried under the sheet: a repeated '
                'section, summed in FAULT_BURIED',
        analog='imbricate thrust stacks with repeated sections, such as '
               'the foothills of the Canadian Rockies and the Moine thrust '
               'belt (Scotland), at a small scale',
        check='The log lists the thrust sequence and reports when the '
              'eastern thrust takes the slip (after 600 m on the western '
              'one, at 160 ka). Each sheet moves east over its footwall by '
              'its heave: FAULT_BURIED shows a strip east of each trace '
              'where the basin fill of the footwall now lies under the '
              'sheet, about 0.5 km wide and 3-26 m thick (thicker towards '
              'the basin) at x = 6 km, about 0.3 km wide and 10-20 m thick '
              'at x = 9 km, about 0.13 km3 in all (structure_analysis.py). '
              'Without stack_thrusts the sheet stops at the trace and the '
              'overridden columns are lost.',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves=_curves('disp_level'),
        toml=_sed(CLASTIC, [0.2, 0.4, 0.4]) + _time(2, 100, 0) +
        _disp(0.04) + _channel(src, comment='delta rivers') +
        ''.join(_fault(10.0, t, f'thrust {i + 1}',
                       time_curve='[[0, 0], [100, 0], [100.5, 1], [200, 1]]'
                                  '  # starts at 100 ka', **kw)
                for i, t in enumerate(traces)) +
        '[thrust_sequence]  # forward-breaking\n'
        'faults = [1, 2]\nrule = "slip"\nslip = 600  # m on each before the '
        'next\n' +
        '[structure]\nstack_thrusts = true  # hanging wall over the '
        'footwall\n')


def _slope_failure(angles, runout, fine=0, turb=0.5, comment=''):
    s = (f'[slope_failure]{"  # " + comment if comment else ""}\n'
         f'critical_angle = [{", ".join(f"{a:g}" for a in angles)}]'
         '  # degrees, per sediment: steeper ground fails\n'
         f'runout_angle = {runout:g}  # degrees: debris flows stop on '
         'gentler ground\n')
    if fine:
        s += (f'fine_diameter = {fine:g}  # mm: finer grains run on as '
              'turbidity currents\n'
              f'turbidite_angle = {turb:g}  # degrees: where they stop\n')
    return s


PROCESS_40 = ('the river Meganitis lays gravel, sand and mud at a straight coast '
              'for 6000 years at constant sea level and builds a delta into 350 m '
              'of water. Every step of 50 years holds one strong earthquake (19 % '
              'g): ground steeper than 14.2 degrees (gravel), 9.2 '
              '(sand) or 15.2 (mud) fails; the debris stops on ground gentler '
              'than 2 degrees and the mud runs on as turbidity currents down to '
              '0.3 degrees')
CHECK_40 = (
    'Numbers of the run as given, at 6 ka. Slopes are means over the '
    'rows of the grid where the coast grew by 100 m or more; in '
    'brackets the slopes in front of the river.\n'
    '\n'
    '| | Run | Nature |\n'
    '|---|---|---|\n'
    '| Delta front, first 150 m | 10.8 (12.1) degrees | 14 (Papatheodorou and '
    'Ferentinos 1997), 15-35 (Beckers et al. 2018) |\n'
    '| Slope below it, to 250 m of water | 10.9 (12.6) degrees | 8 |\n'
    '| Apron | 1.6 degrees | 2 |\n'
    '| Plain along the river | 1.16 degrees | 1.1 |\n'
    '| Thickness on the front | 65 m on average, at most 100 m | 40-60 m in '
    'the Holocene, in places over 100 m |\n'
    '| Thickness on front and slope | 25 m on average, 4.2 m/ka | 3-5 m/ka on '
    'prodeltas of western Greece |\n'
    '| Failed in one earthquake | 0.20 to 2.7 million m3, median 1.5 | 1995, '
    'off the Meganitis: 5 m over 0.2 km2, 1 million |\n'
    '| Single scars | 1300 m3 to 2.6 million, median 96000; 92 % in the range '
    'of 1995 | 1995, four sites: 4000 to 3 million |\n'
    '| Depth of the scars | 0.8 to 14 m on 80 % of the area, median 3.6, at '
    'most 31 m; half of the volume from more than 10 m | 5-6 m |\n'
    '| Thickness of the lobes | 0.5 to 1.3 m on 80 % of the area, at most 3.3 '
    'm | 2-10 m |\n'
    '\n'
    '- Of the 0.55 km3 of deposit 35 % lies on land, 10 % on the front, 22 % '
    'on the slope and 34 % on the apron and the floor. Nothing leaves the '
    'grid.\n'
    '- The shore moves out by 750 m at the river and 510 m on average.\n'
    '- SLOPE_FAILURE_MAP shows the scars at the shore and the lobes 1.5 to 5 '
    'km from it: the debris passes the slope, which is steeper than 2 '
    'degrees, and leaves gravel and sand on the apron while mud covers the '
    'slope.\n'
    '- Without `[slope_failure]` the front stands at 26 degrees on average, '
    'up to 38, and 1 % of the deposit reaches the apron and the floor.\n'
    '\n'
    '**What the run was given and what it shows.** Given: the angles '
    'at which ground fails, the 2 degrees where debris stops (so the '
    'apron) and the time in flood (so the slope of the plain). Shown: '
    'how much fails, the size of the scars, the thickness of the '
    'deposit and where it lies.\n'
    '\n'
    '**Measured inputs.** Suspended load 60000 m3/a (class 40000 to '
    '80000), bedload to suspended load 35:65, bed of 31.8 mm, 55.8 m '
    'wide, slope 1.1 degrees (Watkins et al. 2020, catchment 67). Sea '
    'floor: 8 degrees down to 250 m of water, then the 300 and 350 m '
    'contours of fig. 2a of Papatheodorou and Ferentinos (1997). '
    'Strength of the mud and earthquakes of 19-30 % g in 50 years '
    '(Lykousis et al. 2009).\n'
    '\n'
    '**Assumed.** The river floods with 170 m3/s, which gives the '
    'measured width by the law of the program, for 4.7 hours a year, '
    'which lets it carry its load on the measured slope. A quarter of '
    'the suspended load is sand, mud is 0.02 mm. Friction angles of 35 '
    '(gravel) and 30 degrees (sand), and wet ground twice as heavy as '
    'under water. mud_with_sand 0.05, the dispersion, the grains of '
    'the older ground, the starting noise of 0.5 m, 0.3 degrees for '
    'the turbidity currents. No uplift, subsidence, waves or change of '
    'sea level.\n'
    '\n'
    '**Against nature.**\n'
    '\n'
    '- There is no break between a steep front and a gentler slope: mud and '
    'sand settle close to the shore, the mud stands up to 15.2 degrees, and '
    'in front of the river the upper slope steepens to nearly that (14.9 '
    'degrees over its first 500 m).\n'
    '- The scars are uneven, not slabs of 5 m, and the lobes are too '
    'thin. The rule takes away all the ground above the critical '
    'slope; failure_depth only sets the depth over which the angle is '
    'averaged. The debris spreads until its surface has 2 degrees.\n'
    '- The channel 40 m deep off the river mouth does not form: floods '
    'do not run on under water here.\n'
    '- With 25 % g the sand fails at 3.4 and the gravel at 8.4 '
    'degrees, while the sea floor starts at 8: no delta grows, and 98 '
    '% of the supply ends on the apron and the floor. All ground above '
    'its angle fails in every earthquake, so only the low end of the '
    'expected acceleration can be used.\n'
    '- With `submarine_only = true` the last cell of land cannot fail: a '
    'cliff of up to 48 degrees stays at the shore and a quarter less fails.\n'
    '- In plan the shore lies between an arc and a triangle, nearer the arc '
    '(38 m off it and 54 m off the triangle, root mean square). The river '
    'draws it: without `[slope_failure]` it does the same (42 and 72 m).\n'
    '- Thin mud reaches the north and south edges of the grid (at most 7 m), '
    'where it cannot leave.\n'
    '\n'
    '| Run | Front, slope (degrees) | Shore, most (m) | Failed in a '
    'step, median (million m3) | Failed in all (km3) | On apron and '
    'floor (%) |\n'
    '|---|---|---|---|---|---|\n'
    '| **This run** | 10.8, 10.9 | 750 | 1.5 | 0.185 | 34 |\n'
    '| No `[slope_failure]` | 25.9, 10.8 | 1100 | - | 0 | 1 |\n'
    '| Angles without an earthquake: 35, 30, 25 | 21.1, 11.0 | 1000 | 0.43 | '
    '0.055 | 10 |\n'
    '| 25 % g: 8.4, 3.4, 6.9 | no delta | 0 | 4.6 | 0.543 | 98 |\n'
    '| submarine_only = true | 16.6, 10.8 | 950 | 1.1 | 0.135 | 25 |\n'
    '| Suspended load 40000 m3/a | 10.2, 10.7 | 700 | 1.1 | 0.137 | 37 |\n'
    '| Suspended load 80000 m3/a | 10.7, 11.3 | 800 | 1.8 | 0.234 | 32 |\n'
    '| In flood 1 day a year | 9.3, 12.1 | 900 | 2.4 | 0.292 | 53 |\n'
    '| No dispersion | 11.2, 10.8 | 750 | 1.5 | 0.192 | 35 |\n'
    '| failure_depth 0 | 10.3, 10.9 | 750 | 1.5 | 0.189 | 34 |\n'
    '| Other starting noise | 10.8, 10.9 | 750 | 1.5 | 0.187 | 34 |\n'
    '| An earthquake every 25 years | 10.5, 10.9 | 750 | 0.74 | 0.190 | 35 |\n'
    '| An earthquake every 100 years | 10.9, 10.9 | 750 | 2.9 | 0.175 | 32 |\n'
    '| Cells of 100 m | 9.8, 10.7 | 800 | 1.5 | 0.186 | 34 |\n'
    '| Cells of 100 m, 10 % of the suspended load is sand | 9.5, 11.2 | 800 | '
    '1.2 | 0.157 | 29 |\n'
    '| Cells of 100 m, 50 % of the suspended load is sand | 9.1, 10.1 | 700 | '
    '2.1 | 0.249 | 45 |\n'
    '\n'
    'With 1 day in flood a year the plain is gentler, 0.73 degrees. Steps of '
    '25 and 100 years change the bed by 3 and 5 % of the change of height, '
    'and by 2 % without `[slope_failure]`; another starting noise changes it '
    'by 4 %. The run takes about 15 minutes; with cells of 100 m it takes 2 '
    'minutes and gives nearly the same numbers.')


@example
def fan_delta_collapse():
    # The Meganitis fan delta on a 50 m grid: a plain at the measured slope of
    # the river bed, a straight shore and the sea floor off the river mouth
    # (Papatheodorou and Ferentinos 1997: 8 degrees, then the 300 and 350 m
    # contours of their fig. 2a), without the delta front
    cs, nx, ny = 50.0, 160, 120
    x = np.arange(nx) * cs / 1000
    tan = math.tan
    plain = tan(math.radians(1.1))
    foot = 2 + 0.25 / tan(math.radians(8))       # 250 m of water, km
    z = np.interp(x, [0, 2, foot, 4.4, 5.25, 8],
                  [2000 * plain, 0, -250, -300, -350, -350])
    rough = _smooth_noise(40, nx, ny)
    z = z[:, None] + 0.5 * rough / rough.std()
    year = SECONDS_PER_KA / 1000
    suspended = 60e3 / year                      # m3/s, pores included
    bed = suspended * 35 / 65
    row = (f'  [100, 3000, 170, {bed:.4g}, {suspended * 0.25:.4g}, '
           f'{suspended * 0.75:.4g}],\n')
    return dict(
        title='Fan-delta collapse: slumps, debris lobes and turbidites',
        process=PROCESS_40,
        analog='The fan delta of the Meganitis river west of Aigio, Gulf of '
               'Corinth, Greece (Papatheodorou and Ferentinos 1997, Mar. '
               'Geol. 137, 287-304; Lykousis et al. 2009, Int. J. Earth '
               'Sci. 98, 807-822; Beckers et al. 2018, Nat. Hazards Earth '
               'Syst. Sci. 18, 1411-1425; Watkins et al. 2020, Basin Res., '
               'doi:10.1111/bre.12444)',
        check=CHECK_40,
        cellside=cs,
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves=_curves('disp_level'),
        toml='[sediments]\n'
        '# 31.8 mm: d50 of the river bed near the mouth, and 0.25 mm: typical '
        'sand (Watkins et al.\n'
        '# 2020, table 1 and sect. 3.4); 0.02 mm: ASSUMED\n'
        'diameters = [31.8, 0.25, 0.02]  # mm\n'
        'base_fractions = [0.3, 0.3, 0.4]  # ASSUMED\n' +
        _time(0.05, 120, 0).replace('[time]\n', '[time]\n'
        '# One step is 50 years and holds one strong earthquake: 19 to 30 % g '
        'is expected in 50\n'
        '# years (Lykousis et al. 2009). The step is part of the setting; do '
        'not change it alone.\n'
        '# Sea level at its present height for 6 ka, no uplift or '
        'subsidence: ASSUMED\n') +
        _disp(0.02).replace('[[dispersion]]\n', '[[dispersion]]\n'
        '# creep and stirring by small waves: ASSUMED; without it the run '
        'is nearly the same\n') +
        '[[channel]]  # the Meganitis\nfactor = 1\n'
        'mud_with_sand = 0.05  # as example 02: ASSUMED\n'
        '# share of the time in flood at which the river carries its sand and '
        'gravel on the\n'
        '# measured slope of its bed, 1.1 degrees: 4.7 hours a year\n'
        'flood_share = 0.00054\n'
        '# water: the flood whose width is the measured one, 55.8 m, by the '
        'law of the program\n' +
        MEASURED + ' a suspended load of 60000 m3/a\n'
        '# (class 40000 to 80000, Watkins et al. 2020, fig. 3) and bedload to '
        'suspended load 35:65\n'
        '# (sect. 3.4). ASSUMED: a quarter of the suspended load is sand; '
        'all the bedload is 31.8 mm\n'
        'sources = [  # x (m), y (m), water (m3/s), sediment of each type '
        '(m3/s)\n' + row + ']\n' +
        _slope_failure([14.2, 9.2, 15.2], 2, 0.05, 0.3).replace(
            '[slope_failure]\n', '[slope_failure]\n'
            '# Critical angles under an earthquake of 19 % g, the low end of '
            'what is expected in 50\n'
            '# years. Mud: strength of Lykousis et al. (2009, table 4). '
            'Gravel and sand: friction\n'
            '# angles 35 and 30 degrees less atan(0.19 x 2), 2 the wet over '
            'the submerged weight:\n'
            '# ASSUMED. Without an earthquake: 35, 30 and 25 degrees\n') +
        '# the shore fails with the front, whose face is under water; with '
        'true the last cell of\n'
        '# land cannot fail and stays as a cliff\n'
        'submarine_only = false\n'
        'failure_depth = 5  # m: thickness of the slabs that failed in 1995 '
        '(Papatheodorou and Ferentinos 1997)\n')


def _karst(rate, soluble, cover, comment=''):
    return (f'[karst]{"  # " + comment if comment else ""}\n'
            f'rate = {rate:g}  # m of soluble sediment dissolved per ka '
            'above the sea\n'
            f'soluble = [{", ".join(str(i) for i in soluble)}]  # sediments '
            'that dissolve\n'
            f'cover = {cover:g}  # m of insoluble sediment that seals the '
            'surface\n')


@example
def karst_cycle_platform():
    # Flat-topped carbonate platform with a margin at x = 10 km; sea level
    # swings 20 m in 40 ka cycles while rising slowly, so every lowstand
    # exposes the platform top
    z = profile([0, 10.0, 11.0, 16], [-4, -6, -40, -300]) + \
        noise(0.4, 41, 6)
    sl = sine_sealevel(200, 2, 0, 10, 40, trend=0.05)
    return dict(
        title='Karst cycle platform: exposure surfaces on a carbonate '
              'platform',
        process='carbonate growth on a flat-topped platform under glacial '
                'sea-level cycles (20 m swings every 40 ka, rising 10 m in '
                '200 ka); each lowstand exposes the platform top, where '
                'rain dissolves the carbonate at 0.1 m/ka (0.5 m of '
                'insoluble cover would seal it, but the grown carbonate is '
                'pure and leaves no residue)',
        analog='Pleistocene of the Bahamas and Florida Keys (stacked '
               'highstand units separated by karstified exposure surfaces '
               'and terra rossa)',
        check='Five exposure periods of 28-32 ka (EXPOSURE_MAP), one per '
              'lowstand, from 14-46 ka to 172-200 ka; the outer margin is '
              'exposed for a shorter time and the slope (x > 11.4 km) '
              'stays under water. Each period dissolves about 3 m of the '
              'platform top (KARST_MAP), 15 m in all, 1.6 km3 against 4.4 '
              'km3 grown (budget row "karst"). Most of it is grown again '
              'in the next highstand, so the platform ends only about 3 m '
              'thinner (20 m of carbonate against 23 m without [karst]); '
              'in the section each highstand unit is cut by an exposure '
              'surface where its top was dissolved, with no layers from '
              'the exposed steps. The rate, 100 mm/ka, lies in the 50-120 '
              'mm/ka calculated for Middle Caicos (Mylroie and Mylroie '
              '2016, GSA Annual Meeting, poster); Guam gives about 50 '
              'mm/ka (Mylroie and Mylroie 2017, doi 10.1144/SP466.2), '
              'with which this run would dissolve 8 m and end 21.6 m '
              'thick. The 20 m sea-level swings are smaller than the '
              'glacial ones of the Pleistocene (about 120 m).',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves={**_curves('disp_level', 'carb_level'),
                'sealevel': (sl, 'sea level (time ka, level m)')},
        toml=_sed(MIXED, [0.0, 0.3, 0.7, 0.0]) +
        _time(2, 100, sl[0][1], 'sealevel') + _disp(0.02) +
        _growth(1.0, 4) + _karst(0.1, [4], 0.5, 'dissolution when exposed'))


def _tide(rng, factor, uc, comment=''):
    return (f'[tide]{"  # " + comment if comment else ""}\n'
            f'range = {rng:g}  # m, tidal range\n'
            f'factor = {factor:g}  # m/ka, erosion rate scale\n'
            f'critical_velocity = [{", ".join(f"{u:g}" for u in uc)}]'
            '  # m/s, per sediment\n')


@example
def macrotidal_estuary():
    # Coastal plain 2.5-3.5 m above sea level (above high water) cut by a
    # funnel-shaped embayment
    # 0.6 km wide at its head (x = 3 km) and 6 km wide at its mouth
    # (x = 11 km), a few m deep; open shelf beyond
    z = profile([0, 3.0, 11.0, 13.0, 16], [3.5, 3.0, 2.5, -12, -25])
    half = np.clip(0.3 + 2.7 * (XK - 3.0) / 8.0, 0.3, 3.0)
    inside = np.exp(-((YK - 5.0) / half) ** 4) * (XK > 2.6)
    z = z - inside * (z - profile([0, 3.0, 11.0, 13.0, 16],
                                  [-1.0, -1.5, -6.0, -12, -25]))
    z += noise(0.3, 42, 6)
    src = [_river(5000, 300, 0.0, 0.004, 0.012, x=100)]
    return dict(
        title='Macrotidal estuary: tidal channels, sand bars and mud flats',
        process='a river brings sand and mud to the head of a funnel-shaped '
                'estuary with a 4 m tidal range; the tidal prism drains '
                'through the estuary, its currents scour the channels where '
                'they are faster than the critical velocity of the grains '
                '(sand 0.35 m/s, mud 0.2 m/s) and the load settles where '
                'the water is quiet',
        analog='Severn estuary and Bristol Channel (UK); Cobequid Bay - '
               'Salmon River estuary, Bay of Fundy (Canada)',
        check='Peak tidal currents (TIDE_VELOCITY_MAP) reach 2.5 m/s in the '
              'first step and settle at 1.2-1.5 m/s as the channels deepen '
              'to fit the prism; they stay near 0.2 m/s on the flats. Two '
              'channels, 300-400 m wide, cut along the estuary and deepen '
              'seaward (thalweg 4 m at x = 6 km, 8 m at 8 km, 11-12 m at the '
              'mouth, 1-6 m below the start) around a sand bar up to 5 m '
              'thick at x = 9-12 km. The rest of the estuary fills with mud '
              'flats, 1.7 m on average, and the intertidal area grows from '
              '17 % to 47 % of the estuary. The channels keep 76 % sand, the '
              'flats 23 %. Without [tide] the river sand spreads over the '
              'estuary floor (59 % sand), there are no channels deeper than '
              '3 m and the intertidal area stays below 20 %.',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves=_curves('disp_level'),
        toml=_sed(CLASTIC, [0.0, 0.5, 0.5]) + _time(2, 50, 0) +
        _disp(0.02) + _channel(src, comment='river') +
        _tide(4, 0.02, [1.0, 0.35, 0.2], 'semidiurnal tide'))


def _pelagic(rate, comp, hemi, hcomp, shore, mind, fulld, carb, lyso, ccd,
             comment=''):
    return (f'[pelagic]{"  # " + comment if comment else ""}\n'
            f'rate = {rate:g}  # m/ka, pelagic rain\n'
            f'composition = [{", ".join(f"{v:g}" for v in comp)}]'
            '  # parts per sediment\n'
            f'hemipelagic = {hemi:g}  # m/ka at the shore\n'
            'hemipelagic_composition = '
            f'[{", ".join(f"{v:g}" for v in hcomp)}]\n'
            f'shore_length = {shore:g}  # m, decay away from the shore\n'
            f'min_depth = {mind:g}  # m, no rain in shallower water\n'
            f'full_depth = {fulld:g}  # m, full rain below\n' +
            (f'carbonate = [{", ".join(str(c) for c in carb)}]'
             '  # dissolves below the lysocline\n'
             f'lysocline = {lyso:g}  # m\n'
             f'ccd = {ccd:g}  # m, carbonate compensation depth\n'
             if ccd else ''))


@example
def pelagic_drape_ccd():
    # Coastal plain, shelf to x = 5 km, slope to a basin floor 1.4-1.8 km
    # deep; no river: the shelf, slope and basin get only the rain, moved
    # on by slope dispersion
    z = profile([0, 2.0, 5.0, 9.0, 16], [40, 0, -60, -1400, -1800]) + \
        noise(0.5, 43, 6)
    return dict(
        title='Pelagic drape and CCD: hemipelagic mud, carbonate ooze and '
              'a condensed basin floor',
        process='a sediment-starved margin where only rain arrives: '
                'hemipelagic mud, 0.3 '
                'm/ka at the shore falling off over 2.5 km, and pelagic '
                'carbonate ooze (80 % carbonate, 20 % clay) at 0.03 m/ka; '
                'the carbonate dissolves below the lysocline (900 m) and '
                'none reaches the floor below the CCD (1400 m)',
        analog='Pleistocene hemipelagic drape of the northern Gulf of '
               'Mexico slope; carbonate ooze above the CCD and red clay '
               'below it on the flanks of the Ontong Java Plateau',
        check='The rain (PELAGIC_MAP, budget row "pelagic", 2.0 km3) '
              'drapes the whole margin below 20 m of water: up to 57 m on '
              'the upper slope (x = 5-6 km, 0.11 m/ka), 30 m at 1 km '
              'depth and only 4-6 m on the basin floor in 500 ka, a '
              'condensed section of 8-12 m/Ma; the inner shelf gets '
              'little (the rain ramps up from 20 to 100 m of water). The '
              'ooze in the top layer rises offshore as the hemipelagic '
              'clay thins, from 10 % on the outer shelf to 40-45 % at '
              '0.9-1.2 km depth, and vanishes below the CCD (x > 9 km, '
              'deeper than 1.4 km), where only clay is laid down (the '
              'composition map shows the carbonate belt on the slope). '
              'Without [pelagic] the slope and basin get nothing.',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves=_curves('disp_level'),
        toml=_sed(PELAGIC, [0.4, 0.6, 0.0]) + _time(10, 50, 0) +
        _disp(0.005) +
        _pelagic(0.03, [0, 0.2, 0.8], 0.3, [0, 1, 0], 2500, 20, 100,
                 [3], 900, 1400, 'rain from the water column'))


def _organic(prod, stagnant=0, omz=None, comment=''):
    s = (f'[organic]{"  # " + comment if comment else ""}\n'
         f'productivity = {prod:g}  # gC/m2/a, primary production\n')
    if stagnant:
        s += (f'stagnant_depth = {stagnant:g}  # m of water trapped below '
              'the sill: anoxic\n')
    if omz:
        s += (f'omz_top = {omz[0]:g}  # m, oxygen-minimum zone\n'
              f'omz_bottom = {omz[1]:g}  # m\n')
    return s


@example
def silled_basin_source_rock():
    # Shelf deepening gently to 150 m at the east edge, with an enclosed
    # basin 600 m deep behind sills 100-150 m deep; only rain reaches it
    zb = profile([0, 1.5, 4.0, 16], [20, 0, -80, -150])
    bowl = np.clip(1 - ((XK - 9.0) / 4.0) ** 2 - ((YK - 5.0) / 3.5) ** 2,
                   0, None)
    z = zb - 470 * np.sqrt(bowl) + noise(0.5, 44, 6)
    return dict(
        title='Silled basin source rock: organic-rich mud under stagnant '
              'water',
        process='hemipelagic clay and pelagic ooze rain on a shelf and '
                'into an enclosed basin; the '
                'water below its sills is stagnant and anoxic, so more of '
                'the organic carbon of the surface production (250 '
                'gC/m2/a) is buried there than on the oxic shelf',
        analog='Cariaco Basin (Venezuela) and the Black Sea (laminated '
               'organic-rich muds); Kimmeridge Clay of the North Sea',
        check='The water below the sills (more than 100 m of it in the '
              'basin) holds no oxygen (OXYGEN_MAP 0 from x = 5.3 to 13 '
              'km) all through the run, while the shelf and the open '
              'water beyond the eastern sill stay oxic (close to 1). The '
              'basin floor aggrades 16-26 m of clay and ooze in 500 ka '
              '(3-5 cm/ka) and its TOC (TOC_MAP) is 7-9 %, rising to '
              '10-17 % at the foot of the steep wall, where less mud '
              'dilutes the carbon; the wall itself stays bare rock. The '
              'oxic shelf has 1-2 % and the water outside the sill 0.7 %. '
              'The run buries 130 Mt of organic carbon; with '
              'stagnant_depth = 0 (no stagnation) the basin floor gets '
              '0.3-0.5 % TOC and the run buries 30 Mt. A few nodes reach '
              '39 % (0.25 % of the deposit holds more than 15 %). The '
              'Cariaco Basin has 2-5 % TOC under water without oxygen '
              'below 300 m, at 30-140 cm/ka and 520 gC/m2/a (Riboulleau '
              'et al. 2011): the more carbon-rich mud of this run goes '
              'with its slower deposition. The basin is made up, not a '
              'copy of Cariaco.',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves=_curves('disp_level'),
        toml=_sed(PELAGIC, [0.4, 0.6, 0.0]) + _time(10, 50, 0) +
        _disp(0.005) +
        _pelagic(0.02, [0, 0.3, 0.7], 0.1, [0, 1, 0], 3000, 20, 100, [3],
                 0, 0, 'rain from the water column') +
        _organic(250, 100, comment='organic carbon (TOC)'))



def _salt(viscosity, comment=''):
    s = f'[salt]{"  # " + comment if comment else ""}\n'
    s += ('thickness = "{D}/maps/salt.grid"  # m\n'
          'roof = "{D}/maps/roof.grid"  # m of overburden at the start\n')
    return s + (f'viscosity = {viscosity:.0e}  # Pa s\n'
                'load_spread = 500  # m: the overburden spreads the load\n'
                'salt_density = 2200  # kg/m3\n'
                'overburden_density = 2300  # kg/m3\n')


@example
def salt_withdrawal_minibasins():
    # Delta shelf over a salt layer 600 m thick east of x = 6 km
    # (pinching out at x = 4 km) under 400 m of overburden, thinned to
    # about 50 m over three spots (seeds of diapirs)
    z = profile([0, 2, 5, 16], [40, 0, -15, -35]) + noise(0.3, 45, 6)
    salt = 600 * np.clip((XK - 4.0) / 2.0, 0, 1)
    roof = 400 - 350 * np.maximum.reduce([gauss(10.0, 2.0, 0.6),
                                          gauss(12.5, 7.5, 0.6),
                                          gauss(14.5, 3.5, 0.6)])
    src = [_river(5000, 400, 0.05, 0.2, 0.3)]
    return dict(
        title='Salt withdrawal minibasins: a delta sinking into salt',
        process='two rivers build a delta over a salt layer 600 m thick; '
                'the load of the delta drives the salt away from under it '
                '(withdrawal minibasins) toward three spots with a thin '
                'roof, which rise as diapirs',
        analog='northern Gulf of Mexico salt basin (Pliocene-Pleistocene '
               'minibasins); Lower Congo Basin, Angola',
        check='The salt (SALT_THICKNESS, 65.7 km3, the same at the end) '
              'flows toward the three thin-roofed spots, which rise as '
              'diapirs: 31 m in the first 50 ka and 82-90 m in 200 ka (about '
              '0.45 m/ka; TECTONICS), domes about 1.5 km wide whose crests '
              'come up from 24-32 m to 0-4 m below the sea; there the roof '
              'is stripped (SALT_ROOF 0) and the salt, up to 690 m thick, '
              'reaches the floor. Rim synclines 9-15 m deep ring them and '
              'hold the thickest deposit (12-15 m), with the older layers '
              'arched over the domes. The delta lobe (x = 5-9 km) sinks 5 m '
              'on average (up to 10 m) and keeps 4.8 m of sediment, against '
              '3.2 m without the salt, and the salt edge (x = 4.5-5 km) '
              'sinks into an 8 m trough filled with 4.5 m (1.5 m without '
              'salt). The run keeps 0.46 km3 of deposit, 0.30 km3 without '
              'the salt. The salt thins to no less than 500 m (no welds).',
        maps={'bathymetry': ('BATHYMETRY', z), 'salt': ('SALT', salt),
              'roof': ('ROOF', roof)},
        curves=_curves('disp_level'),
        toml=_sed(CLASTIC, [0.0, 0.4, 0.6]) + _time(5, 40, 0) +
        _disp(0.02) + _channel(src, comment='trunk river') +
        _salt(1e17, 'salt layer under the delta'))


# Backstripping: the deposits of each step taken back to the surface
# (decompacted) and replaced by water, to recover the tectonic subsidence
@example
def backstripped_shelf_margin():
    z = profile([0, 3, 12, 16], [40, 0, -30, -45]) + noise(0.3, 46, 6)
    sub = np.clip((XK - 2.0) / 12.0, 0, 1)              # basinward ramp
    src = [_river(5000, 400, 0.1, 1.0, 3.0)]
    sl = sine_sealevel(200, 5, 0, 15, 100)
    return dict(
        title='Backstripped shelf margin: tectonic subsidence recovered '
              'from the deposits',
        process='muddy delta on a margin that sinks basinward (0 to 0.2 '
                'm/ka) and sinks further under its own load (local '
                'isostasy), its muds compacting, with two 30 m sea-level '
                'cycles; after the run the deposits are backstripped',
        analog='backstripping of passive-margin wells, US Atlantic margin '
               '(COST B-2) and North Sea',
        check='The margin sinks 0 to 40 m in 200 ka (0.2 m/ka x the ramp '
              'from x = 2 to 14 km); backstripping gives it as the '
              'water-loaded subsidence, rho_m / (rho_m - rho_w) = 1.45 times '
              'more: 0 to 58 m. Over the 90 km2 under the sea all run long '
              '(x > 6 km) BACKSTRIP_SUBSIDENCE at the end is within 0.9 m '
              'RMS of that (95 % within 1.5 m; max 58.3 against 58.1 m), and '
              'within 0.4 to 1.1 m RMS at every step, the most when sea '
              'level changes fastest (the plate takes the water load a step '
              'late). In the west the river cuts its valley into the upland '
              '(0.46 km3 eroded) and the plate rises up to 38 m under it '
              '(FLEX_DEFLECTION); the deposits do not record that, and the '
              'backstrip there is up to about 48 m off. The deposit (up to '
              '28 m, 71 % mud) compacts: horizons sink by up to 1.5 m; where '
              'the sea floor only built up, the deposit of the first 100 ka '
              'was up to 0.9 m (12 %) thicker at 100 ka than now, and '
              'BACKSTRIP_THICKNESS gives its thickness then within 0.3 m.',
        maps={'bathymetry': ('BATHYMETRY', z), 'subsidence': ('TECTONICS',
                                                              sub)},
        curves={**_curves('disp_level'),
                'sealevel': (sl, 'sea level (time ka, m): two 100 ka '
                             'cycles of 30 m')},
        toml=_sed(CLASTIC, [0.0, 0.3, 0.7]) + _time(5, 40, 0, 'sealevel') +
        _disp(0.03) + _channel(src, comment='trunk river') +
        '[[tectonics]]\nfactor = -0.2  # m/ka x map: basinward '
        'subsidence\nmap = "{D}/maps/subsidence.grid"\n' +
        '[flexure]\nelastic_thickness = 0  # local (Airy) isostasy\n'
        'mantle_density = 3300  # kg/m3\n'
        'sediment_density = 1600  # young, loose deposits\nwater_density = 1030\n' +
        _compaction([0.45, 0.55, 0.75], [2000, 1000, 300]) +
        '[backstrip]  # after the run: decompaction and tectonic subsidence\n'
        'grain_density = 2650  # kg/m3, every sediment\n'
        'mantle_density = 3300  # kg/m3\nwater_density = 1030  # kg/m3\n')


# Bedrock units: layered rock of different erodibility under the land
def _bedrock_unit(base, k, fractions=None, comment=''):
    s = f'[[bedrock_unit]]{"  # " + comment if comment else ""}\n'
    s += f'base = {base}\n'
    s += f'erodibility = {k:g}  # x [stream_power] erodibility\n'
    if fractions:
        s += (f'fractions = [{", ".join(f"{v:g}" for v in fractions)}]'
              '  # what it sheds\n')
    return s


@example
def cuesta_scarp_retreat():
    # Coastal upland on east-dipping layered rock (3 % dip, steeper than
    # the land): two weak shales and two hard sandstones over the basement
    z = profile([0, 10, 12, 16], [150, 5, -5, -25]) + noise(2.0, 47, 4)
    dip = 30.0 * XK                                   # m down to the east
    bases = {'shale_top': 200 - dip, 'sand_upper': 130 - dip,
             'shale_mid': 70 - dip, 'sand_lower': -80 - dip}
    up = np.clip(1.0 - XK / 10.0, 0, 1)              # uplift in the west
    return dict(
        title='Cuesta scarp retreat: rivers cutting layered rock',
        process='a coastal upland rises in the west (0.2 m/ka at the west '
                'edge, nothing from x = 10 km) over 500 ka while rain (1 m/a '
                'of runoff) cuts it by stream power; the rock under it is '
                'four layers dipping 3 % east, two weak shales (4 x the '
                'erodibility, shedding mud) and two hard sandstones (0.15 x, '
                'shedding sand), set by [[bedrock_unit]] base maps; the '
                'layers stay fixed in the rising rock, so the rivers strip '
                'them one after the other and the scarps of the sandstones '
                'retreat down the dip',
        analog='cuestas and retreating escarpments of gently dipping '
               'layered rock, such as the Book Cliffs and the Grand '
               'Staircase of the Colorado Plateau (Utah) and the Cotswold '
               'and Chiltern escarpments of southern England',
        check='BEDROCK_UNIT_MAP shows the outcrop belts: the upper shale '
              'over most of the land at first, then the upper sandstone, the '
              'middle shale (from about 100 ka) and the lower sandstone '
              '(from about 250 ka) come out in the west as the land is cut '
              'down. The scarp at the top of the lower sandstone (the east '
              'edge of the middle shale) moves east from x = 1.8 to 4.6 km '
              'between 100 and 500 ka: it retreats down the dip. Against a '
              'run without the units (the same input with no '
              '[[bedrock_unit]]), the sandstone outcrops end steeper (mean '
              'slope 33 against 24 m/km on the upper, 68 against 54 m/km on '
              'the lower sandstone), the middle shale gentler (22 against 36 '
              'm/km), and the hard rock holds the crest at 142 m against 119 '
              'm. The debris fills the sea (the coast moves from x = 11 km '
              'to the east edge), and the shales shed mud: the fill (x = '
              '11-16 km) is 7 % gravel and 36 % mud against 33 % gravel and '
              '14 % mud without the units. Stream power lowers the land by '
              '9.2 km3; most of the debris (7.5 km3) is carried off the '
              'grid.',
        maps={'bathymetry': ('BATHYMETRY', z), 'uplift': ('TECTONICS', up),
              **{k: ('BASE', v) for k, v in bases.items()}},
        curves={'disp_level': _RANGE_DISP},
        toml=_sed(CLASTIC, [0.2, 0.4, 0.4]) + _time(10, 50, 0) +
        _disp(0.04) +
        '[[tectonics]]\nfactor = 0.2  # m/ka x map: the west rises\n'
        'map = "{D}/maps/uplift.grid"\n' +
        _stream_power(100, 1.0, 1e10, comment='rivers cutting the upland') +
        _bedrock_unit('"{D}/maps/shale_top.grid"  # m, dips 3 % east', 4.0,
                      [0, 0.1, 0.9], 'upper shale: weak') +
        _bedrock_unit('"{D}/maps/sand_upper.grid"', 0.15, [0.1, 0.8, 0.1],
                      'upper sandstone: hard') +
        _bedrock_unit('"{D}/maps/shale_mid.grid"', 4.0, [0, 0.1, 0.9],
                      'middle shale: weak') +
        _bedrock_unit('"{D}/maps/sand_lower.grid"', 0.15, [0.1, 0.8, 0.1],
                      'lower sandstone: hard'))

def _factory(factor, sed_id, name, gmap=None, comment=''):
    s = (f'[[growth]]{"  # " + comment if comment else ""}\n'
         f'factor = {factor:g}  # m/ka\nsed_id = {sed_id}\n'
         f'factory = "{name}"  # preset depth and clarity curves\n')
    if gmap:
        s += f'map = "{{D}}/maps/{gmap}.grid"\n'
    return s


# Clastic grains plus three carbonate grains, one per factory
FACTORIES = [2.0, 0.25, 0.02, 1.0, 0.5, 0.01]


@example
def carbonate_factory_ramp():
    # Ramp from a low coast (x = 0) to 300 m of water at the east edge;
    # mud mounds nucleate on scattered patches of the outer ramp
    z = profile([0, 1.0, 6.0, 12.0, 16], [1, -5, -40, -150, -300]) + \
        noise(0.4, 48, 6)
    patches = np.clip((noise(1.0, 148, 3) - 0.8) * 2.0, 0, 1)
    return dict(
        title='Carbonate factory ramp: tropical shoal, cool-water ramp '
              'and mud mounds',
        process='three carbonate factories grow on a ramp from the coast to '
                '300 m of water over 100 ka at constant sea level, each a '
                '[[growth]] group with a factory preset for its depth and '
                'water-clarity curves: tropical (photozoan, 1 m/ka, light '
                'saturation in the top 20 m), cool-water (heterozoan, 0.2 '
                'm/ka, light-independent across the shelf to about 200 m) '
                'and mud mounds (microbial micrite, 0.4 m/ka below the '
                'agitated water, 20-300 m, on scattered patches given by a '
                'growth map)',
        analog='Lower Carboniferous (Mississippian) ramps of Ireland, '
               'Belgium and New Mexico: oolitic and skeletal shoals on the '
               'inner ramp, crinoidal skeletal sands on the mid ramp and '
               'Waulsortian mud mounds on the outer ramp',
        check='The factories sort themselves by depth. The tropical one '
              'fills the inner ramp to sea level and builds a flat-topped '
              'platform that progrades as its margin catches up from '
              'deeper water: the platform edge (first node deeper than '
              '5 m at y = 5 km) moves from x = 4.3 km at 20 ka to 6.5 km '
              'at 50 ka and 7.5 km at 100 ka, with the margin falling to '
              '-41 m within 1 km; its grains are 20-37 m thick at x = 4-8 '
              'km (1.74 km3). Cool-water skeletal sand peaks below it, '
              '16-19 m at 70-100 m of water (x = 7-10 km; 1.15 km3), '
              'thinning to nothing by 280 m. Mud mounds grow on their '
              'patches, up to 29 m high at 120 m of water (x = 10-11 km), '
              'more than 5 m on 24 km2 (0.42 km3), and none in the shallow '
              'water.',
        maps={'bathymetry': ('BATHYMETRY', z),
              'mound_patches': ('GROWTH', patches)},
        curves=_curves('disp_level'),
        toml=_sed(FACTORIES, [0.0, 0.3, 0.7, 0.0, 0.0, 0.0]) +
        _time(2, 50, 0) + _disp(0.02) +
        _factory(1.0, 4, 'tropical', comment='photozoan shoal grains') +
        _factory(0.2, 5, 'cool_water', comment='heterozoan skeletal sand') +
        _factory(0.4, 6, 'mud_mound', 'mound_patches',
                 comment='microbial micrite on patches'))


def _cementation(frm, to, marine, meteoric, comment=''):
    return (f'[cementation]{"  # " + comment if comment else ""}\n'
            f'from = [{", ".join(str(v) for v in frm)}]  # sediments cemented'
            f'\nto = [{", ".join(str(v) for v in to)}]  # their cemented '
            'sediment\n'
            f'marine_rate = {marine:g}  # part cemented per ka on the sea '
            'floor\n'
            'marine_depth = 1  # m below the sea floor\n'
            'marine_max_depth = 20  # m of water at most\n'
            f'meteoric_rate = {meteoric:g}  # part cemented per ka above the '
            'sea\n'
            'meteoric_depth = 10  # m below the surface\n')


@example
def cemented_platform_top():
    # The karst_cycle_platform setting: a flat-topped platform with a margin
    # at x = 10 km, exposed at every lowstand, and swell from the east
    z = profile([0, 10.0, 11.0, 16], [-4, -6, -40, -300]) + \
        noise(0.4, 49, 6)
    sl = sine_sealevel(200, 2, 0, 10, 40, trend=0.05)
    return dict(
        title='Cemented platform top: hardgrounds and meteoric cement',
        process='carbonate grows on a flat-topped platform under glacial '
                'sea-level cycles (20 m swings every 40 ka, rising 10 m in '
                '200 ka), with swell from the east and dispersion shedding '
                'the platform sand down its slope; [cementation] turns the '
                'carbonate grains (SED4) into cemented grains (SED5, given a '
                'diameter of 10 m so that they hardly move): meteoric '
                'cement at 0.05 per ka in the top 10 m while the platform '
                'is exposed, marine cement at 0.02 per ka in the top 1 m '
                'under at most 20 m of water',
        analog='Pleistocene of the Bahamas and Florida (meteoric '
               'cementation of exposed grainstones, aragonite to calcite '
               'below exposure surfaces) and the hardgrounds of shallow '
               'Persian Gulf and Bahamian platforms',
        check='CEMENT_MAP gives the thickness cemented in each step: most '
              'of it at the lowstands, when the platform top is exposed. '
              'CEMENT_FRACTION (written after the last step) gives the '
              'cemented part of the deposit of each step at the end: 80 % '
              'of the platform deposit (x < 10 km), all of it in the '
              'layers laid down between 20 and 140 ka, about half in the '
              'youngest highstand unit, which has not been exposed for '
              'long; 35 % at the margin (x = 10-11 km) and 1 % on the slope '
              '(x > 11 km), which stays under water. The cemented platform '
              'sheds less down its slope: against the same run without '
              '[cementation], the slope apron (x > 11 km) holds 0.76 '
              'against 0.93 km3 and the margin is a little steeper (3.3 '
              'against 3.0 degrees). 2.0 km3 is cemented in all (budget '
              'line "cementation turned ...").',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves={**_curves('disp_level', 'carb_level'),
                'sealevel': (sl, 'sea level (time ka, level m)')},
        toml=_sed(MIXED + [1.0e4], [0.0, 0.3, 0.7, 0.0, 0.0]) +
        _time(2, 100, sl[0][1], 'sealevel') + _disp(0.2) +
        _wave(90, 1.5, 8, sed=1.0) + _growth(1.0, 4) +
        _cementation([4], [5], 0.02, 0.05,
                     'grains of SED4 become cemented SED5'))


# ---------------------------------------------------------------- writing

# Synthetic seismic and wells: the result seen as a geophysicist would
def _synthetic(vm, rho, freq, dt, comment=''):
    return ('[synthetic]' + (f'  # {comment}' if comment else '') + '\n'
            f'matrix_velocity = [{", ".join(f"{v:g}" for v in vm)}]'
            '  # m/s, per sediment\n'
            f'grain_density = [{", ".join(f"{v:g}" for v in rho)}]'
            '  # kg/m3\n'
            'fluid_velocity = 1500  # m/s, pore water and sea\n'
            'fluid_density = 1030  # kg/m3\n'
            'basement_velocity = 2400  # m/s, older shelf deposits\n'
            'basement_density = 2100  # kg/m3\n'
            f'frequency = {freq:g}  # Hz, Ricker peak\n'
            f'sample_interval = {dt:g}  # ms\n'
            'well_step = 0.1  # m\n')


@example
def synthetic_seismic_margin():
    z = profile([0, 4, 11, 13, 16], [40, 0, -10, -60, -90]) + \
        noise(0.3, 52, 6)                                # shelf edge 11 km
    sub = np.clip((XK - 4.0) / 10.0, 0, 1)              # basinward ramp
    src = [_river(5000, 600, 0.2, 3.0, 6.0)]
    sl = sine_sealevel(200, 5, -10, 30, 100)
    return dict(
        title='Synthetic seismic margin: a shelf-margin delta seen in '
              'seismic and wells',
        process='sandy-muddy delta building out over a shelf edge into '
                '90 m of water, on a margin sinking basinward (0 to 0.6 '
                'm/ka), through two '
                '60 m sea-level cycles; after the run the deposits are '
                'turned into velocity and density, a high-resolution '
                'seismic dip line and strike line (SEG-Y) and three wells '
                '(LAS)',
        analog='high-resolution seismic of the Late Quaternary '
               'shelf-margin wedges of the Gulf of Lions (Rhone shelf)',
        check='The delta bypasses the shelf (5 m at W1_shelf) and builds a '
              'wedge of up to 53 m at the shelf margin (1.2 km3, 29 % sand); '
              'where the river enters (x = 0-1 km) a sandy fan piles up to '
              'about 90 m above the plain. In seismic.png the dip line shows '
              'the sea floor, clinoforms dipping basinward and downlapping '
              'onto the basement reflection between x = 10 and 15 km, and '
              'the strike line the mounded, overlapping lobes. Rock physics: '
              'the sea-floor muds (porosity 0.69) are slower than the water '
              '(1452 m/s, as measured in high-porosity clays), the sands '
              '1740-1850 m/s; the sea-floor reflection is about +0.19 on mud '
              'and +0.37 on sand. W3_slope: 39.2 m of deposit in 51.0 ms '
              '(mean velocity 1537 m/s, mostly mud). The SEG-Y trace at each '
              'well matches the SYN log (r = 0.9999); velocity and density '
              'made again from the logged porosity and fractions agree '
              'within 0.02 % (the rounding of the log), and the trace made '
              'again from the logged impedance matches the SEG-Y trace (r = '
              '0.994 to 0.999). With the 250 Hz wavelet (about 7 m '
              'wavelength in the sediment) beds thinner than a quarter '
              'wavelength (about 1.7 m) merge into one loop.',
        maps={'bathymetry': ('BATHYMETRY', z), 'subsidence': ('TECTONICS',
                                                              sub)},
        curves={**_curves('disp_level'),
                'sealevel': (sl, 'sea level (time ka, m): two 100 ka '
                             'cycles of 60 m around -10 m')},
        toml=_sed(CLASTIC, [0.0, 0.3, 0.7]) + _time(5, 40, -10, 'sealevel') +
        _disp(0.04) + _channel(src, comment='trunk river') +
        _wave(90, 1.0, 8, 1.0, 0.5) +
        '[[tectonics]]\nfactor = -0.6  # m/ka x map: basinward '
        'subsidence\nmap = "{D}/maps/subsidence.grid"\n' +
        _compaction([0.40, 0.45, 0.70], [2000, 1500, 500]) +
        _synthetic([5500, 5500, 3500], [2650, 2650, 2700], 250, 0.25,
                   'after the run: synthetic seismic and wells') +
        '[[seismic]]  # dip line along the river axis\n'
        'file = "dip_line.sgy"\ny = 5000  # m: the row nearest to it\n'
        '[[seismic]]  # strike line across the shelf edge\n'
        'file = "strike_line.sgy"\nx = 11500\n'
        '[[well]]\nname = "W1_shelf"\nx = 7000\ny = 5000\n'
        '[[well]]\nname = "W2_shelf_edge"\nx = 11500\ny = 5000\n'
        '[[well]]\nname = "W3_slope"\nx = 14000\ny = 5000\n')



# Provenance: every sediment entry point is a named source; the result maps
# the part of the deposit that came from each
@example
def rift_provenance_fans():
    z = profile([0, 5.8, 6.3, 12, 16], [70, 45, -25, -6, 12]) + \
        noise(0.4, 53, 6)                     # footwall west, dip slope east
    trace = [[6000, 0], [6200, 5000], [6000, 10000]]
    src = [[11000, 9800, 300, 0.00004, 0.0002, 0.0003],   # axial river
           [5500, 3000, 100, 0.0001, 0.00006, 0.00002],   # footwall fans
           [5500, 7000, 100, 0.0001, 0.00006, 0.00002],
           [14500, 5000, 200, 0.0, 0.0003, 0.0003]]       # dip-slope stream
    return dict(
        title='Rift provenance fans: footwall, axial and dip-slope supply',
        process='a marine half-graben on a normal border fault fed from '
                'three sides: gravelly fans off the footwall, an axial '
                'river from the north and a small stream down the '
                'hanging-wall dip slope; the eroded footwall bedrock is a '
                'fourth source. [provenance] names the sources and the '
                'result maps the part of the deposit from each; two '
                'synthetic wells log the sources with depth',
        analog='footwall fan deltas and axial deltas of the Gulf of Corinth '
               'rift (Greece) and the Gulf of Suez rift (Egypt), where '
               'clast and heavy-mineral provenance separates footwall from '
               'axial supply',
        check='The border fault drops the hanging wall by up to 72 m and the '
              'trough fills with a wedge of up to 64 m (0.82 km3 of deposit, '
              '32 % gravel). The log gives the source of the deposit: '
              'bedrock 0.442 km3 (54 %: the footwall scarp and the dip slope '
              'eroded and reworked), footwall fans 0.225 km3 (28 %), axial '
              'river 0.099 km3 (12 %), dip-slope stream 0.045 km3 (6 %); '
              'check_examples.py finds the same parts from the PROV_ maps of '
              'each step (within 1 %) and that they sum to 1 (within 3e-7). '
              'In provenance.png the sections show the fill starting with '
              'reworked bedrock and dip-slope sand, then footwall gravel '
              'along the fault interfingering with axial sand that spreads '
              'south from the north end of the trough. The wells log the '
              'sources with depth (PROV_ curves): W1_fault, 48.5 m, mostly '
              'footwall (54 %) with axial (17 %), bedrock (17 %) and '
              'dip-slope (12 %) beds; W2_axial, 18.0 m, axial 35 %, footwall '
              '47 %. Run without [provenance] the model is the same to '
              'roundoff (channel paths, sensitive to roundoff, move a '
              'little); a [[measure]] with sources = "axial" gives 0.0994 '
              'km3, as the log.',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves=_curves('disp_level'),
        toml=_sed(CLASTIC, [0.3, 0.4, 0.3]) + _time(2, 50, 0) +
        _disp(0.03) +
        _channel(src, comment='axial river, footwall fans, dip-slope stream') +
        _fault(1.0, trace, 'border fault', type='"normal"', dip=60,
               hw_side='1  # hanging wall east of the trace',
               hw_decay=4000, fw_decay=1500, fw_ratio=0.2,
               taper='"elliptical"') +
        '[provenance]  # names of the sources (same name: one source)\n'
        'basement = "bedrock"  # the basement and what is eroded from it\n'
        'channel = ["axial", "footwall", "footwall", "dipslope"]  # in the '
        'order of the channel sources\n' +
        _compaction([0.40, 0.45, 0.70], [2000, 1500, 500]) +
        _synthetic([5500, 5500, 3500], [2650, 2650, 2700], 120, 0.5,
                   'after the run: wells logging the sources') +
        '[[well]]  # hanging wall next to the fault\nname = "W1_fault"\n'
        'x = 6800\ny = 5000\n'
        '[[well]]  # axial delta\nname = "W2_axial"\nx = 7800\n'
        'y = 8500\n')


def _facies(name, comment='', depth=None, sediments=None, fraction=None,
            thickness=None, net=False):
    s = f'[[facies]]{"  # " + comment if comment else ""}\nname = "{name}"\n'
    if depth is not None:
        s += f'water_depth = [{depth[0]:g}, {depth[1]:g}]  # m below sea level\n'
    if sediments is not None:
        s += (f'sediments = [{", ".join(str(k) for k in sediments)}]\n'
              f'fraction = [{fraction[0]:g}, {fraction[1]:g}]  # part of the '
              'deposit made of them\n')
    if thickness is not None:
        s += (f'thickness = [{thickness[0]:g}, {thickness[1]:g}]  # m, deposit '
              'of the step\n')
    if net:
        s += 'net = true  # reservoir facies\n'
    return s


@example
def shoreface_facies_cycles():
    sl = sine_sealevel(100, 2, -5, 10, 50, phase=np.pi / 2)
    z = profile([0, 4, 16], [40, 0, -40]) + noise(0.3, 54, 6)
    sub = np.clip((XK - 2.0) / 10.0, 0, 1)              # basinward ramp
    src = [_river(5000, 600, 0.05, 0.8, 1.0)]
    toml = (_sed(CLASTIC, [0.0, 0.4, 0.6]) + _time(2, 50, sl[0][1],
                                                   'sealevel') +
            _disp(0.04) + _channel(src, comment='trunk river') +
            _wave(90, 1.0, 8, 1.0, 0.5))
    curves = {**_curves('disp_level'),
              'sealevel': (sl, 'sea level (time ka, m): two 20 m cycles')}
    return dict(
        title='Shoreface facies cycles: facies, net-to-gross and sand bodies',
        process='a wave-influenced delta on a shelf through two 20 m '
                'sea-level cycles; [[facies]] rules (grain fractions, water '
                'depth at deposition, bed thickness) class every step\'s '
                'deposit as fluvial channel, floodplain, shoreface, offshore '
                'transition, shelf sand or offshore mud; channel, shoreface '
                'and shelf sands are net. The result maps net-to-gross and '
                'the part of the net in the largest connected sand body; '
                'three synthetic wells log the facies',
        analog='regressive-transgressive shoreface cycles of the Upper '
               'Cretaceous Book Cliffs (Utah, USA) and the Late Quaternary '
               'Rhone shelf, where shoreface sands of each cycle are cut off '
               'from the next by transgressive mud',
        check='0.62 km3 of deposit, up to 15 m, as sea level falls to -15 m '
              'and rises to +5 m twice. The log gives the volume of each '
              'facies: offshore mud 0.37 km3 (60 %), shelf sand 0.10 (16 %), '
              'offshore transition 0.098 (16 %), shoreface 0.038 (6 %), '
              'fluvial channel 0.008 and floodplain 0.006 (1 % each); net '
              '0.146 km3, net-to-gross 0.24. The net forms 2692 bodies, but '
              'only 5 hold 1 % of the net or more: the largest, 0.123 km3 '
              '(84 % of the net), joins the shoreface and shelf sands over '
              'the delta front and shelf from 5 to 15 km (CONNECTED_FRACTION '
              'near 1 there); the channel sands of the river course and the '
              'coast form separate small bodies, the next 0.005 km3 or less. '
              'In facies.png net-to-gross is highest along the river course '
              'and the mouth; the section shows thin shoreface tongues at '
              '8-11 km and shelf sand beds at 10-15 km inside transition and '
              'mud; the wells log transition with thin shoreface beds (W1, '
              '14 %), transition and mud with a 0.9 m shoreface bed (W2), '
              'and mud and transition between shelf sands at the top and the '
              'base (W3, 24 % shelf sand). check_examples.py classes the '
              'deposits again from the SED maps and water depth (96 % agree: '
              'SED holds the top layer of a step), finds the net within 0.9 '
              '% of NET_THICKNESS, joins the bodies again (2572, the largest '
              '86 % of the net) and the same largest body as NET_BODY in '
              '99.4 % of the layers.',
        maps={'bathymetry': ('BATHYMETRY', z),
              'subsidence': ('TECTONICS', sub)}, curves=curves,
        toml=toml +
        '[[tectonics]]\nfactor = -0.2  # m/ka x map: basinward '
        'subsidence\nmap = "{D}/maps/subsidence.grid"\n' +
        _facies('fluvial_channel', 'above sea level, sandy', (-1000, 0),
                [1, 2], (0.6, 1), net=True) +
        _facies('floodplain', 'above sea level, the rest', (-1000, 0)) +
        _facies('shoreface', 'shallow marine sand', (0, 10), [1, 2],
                (0.5, 1), net=True) +
        _facies('offshore_transition', 'heterolithic', (0, 25), [1, 2],
                (0.2, 1)) +
        _facies('shelf_sand', 'deeper sand beds of 5 cm or more', None,
                [1, 2], (0.5, 1), (0.05, 1000), net=True) +
        _facies('offshore_mud', 'everything else') +
        _compaction([0.40, 0.45, 0.70], [2000, 1500, 500]) +
        _synthetic([5500, 5500, 3500], [2650, 2650, 2700], 120, 0.5,
                   'after the run: wells logging the facies') +
        '[[well]]  # inner wedge\nname = "W1_inner"\nx = 8000\ny = 5000\n'
        '[[well]]  # mid wedge\nname = "W2_mid"\nx = 10000\ny = 5000\n'
        '[[well]]  # outer wedge\nname = "W3_outer"\nx = 12000\ny = 5000\n')




@example
def delta_supply_ensemble():
    z = _shelf(50, depth=30.0)
    sub = np.clip((XK - 3.0) / 5.0, 0, 1)               # basinward ramp
    src = [_river(5000, 400, 0.1, 0.5, 2.0)]
    return dict(
        title='Delta supply ensemble: what moves the shoreline',
        process='a river delta on a subsiding shelf (the base run) run 40 '
                'times by an ensemble file (Morris method, 8 trajectories): '
                'sand supply, subsidence rate, sea level at the end and '
                'dispersion vary; measures: shoreline position, delta '
                'volume, sand fraction, net-to-gross at a well on the delta '
                'front and offshore mud',
        analog='Supply versus accommodation in shelf deltas (the '
               'shoreline-trajectory controls of the Holocene Rhone and Ebro '
               'deltas); sensitivity studies of forward models',
        check='members.csv holds the four values and five measures of each '
              'member, sensitivity.csv the Morris mu* (mean of the '
              'absolute elementary effects, in measure units per whole '
              'range), mu and sigma. Sea level controls the shoreline: mu* '
              '6.6 km over the 40 m range (mu negative: a fall moves it '
              'out), from 1.6-2.1 km at +20 m to 5.2-13.4 km at -20 m, '
              'where the shelf is laid bare (forced regression); then '
              'subsidence (0.86 km), sand supply (0.36 km) and dispersion '
              '(0.21 km, landward when stronger). Sand supply controls the '
              'sand fraction (mu* 0.18: 0.15-0.19 at 9.82e-06 m3/s, '
              '0.34-0.35 at 4.91e-05 m3/s; the others below 0.02) and the '
              'delta volume (0.15 km3; dispersion 0.11 km3, more erosion of '
              'the upland); sea level the offshore mud (1.7 m). '
              'Net-to-gross at the well responds most to sand supply (mu* '
              '0.34) and sea level (0.24), with sigma near mu*: the '
              'parameters interact there. 40 members, 4 at a time, take '
              'about 6 min.',
        maps={'bathymetry': ('BATHYMETRY', z), 'subsidence': ('TECTONICS',
                                                              sub)},
        curves=_curves('disp_level'),
        toml=_sed(CLASTIC, [0.0, 0.3, 0.7]) +
        '[time]\nstart = 0\nstep_duration = 2  # ka\nstep_count = 50  # '
        '100 ka in all\nsealevel = 0  # m\nsealevel_curve = [[0, 0], [100, '
        '0]]  # m; the ensemble changes the level at 100 ka\n' +
        _disp(0.03) + _channel(src, comment='trunk river') +
        '[[tectonics]]\nfactor = -0.2  # m/ka x map: basinward '
        'subsidence\nmap = "{D}/maps/subsidence.grid"\n',
        ensemble=ENSEMBLE_50)


ENSEMBLE_50 = """# Ensemble of {D}/run.toml: which parameter moves the shoreline?
# Run from the repository folder:
#   python -m sedarch --ensemble {D}/ensemble.toml

run = "{D}/run.toml"
output = "{D}/output/ensemble"
method = "morris"  # elementary effects
trajectories = 8  # 8 x (4 + 1) = 40 members
levels = 4
seed = 50
threads = 4

[[parameter]]
key = "channel[1].sources[1][5]"  # sand supply of the river (m3/s)
min = 0.2
max = 1.0

[[parameter]]
key = "tectonics[1].factor"  # subsidence (m/ka x map; negative: down)
min = -0.5
max = -0.05

[[parameter]]
key = "time.sealevel_curve[2][2]"  # sea level at 100 ka (m)
min = -20
max = 20

[[parameter]]
key = "dispersion[1].factor"  # m2/ka
min = 0.01
max = 0.1
scale = "log"

[[measure]]
name = "shoreline_km"  # mean distance of the shoreline from the west edge
kind = "shoreline"

[[measure]]
name = "delta_volume_km3"
kind = "volume"

[[measure]]
name = "sand_fraction"  # gravel and sand in the whole deposit
kind = "fraction"
sediments = [1, 2]

[[measure]]
name = "well_net_to_gross"  # layers with at least half gravel and sand
kind = "net_to_gross"
sediments = [1, 2]
cutoff = 0.5
x = [5000, 7000]
y = [4000, 6000]

[[measure]]
name = "offshore_mud_m"  # mean mud thickness beyond 10 km
kind = "thickness"
sediments = [3]
x = [10000, 16000]
"""


@example
def delta_calibration():
    e = dict(EX['delta_supply_ensemble']())    # the same base run
    e.update(
        title='Delta calibration: recovering supply, subsidence and sea '
              'level',
        process='a twin experiment on the base run of example 50: the run '
                'with sand supply 3.44e-05 m3/s, subsidence factor -0.3 and '
                'sea '
                'level -6 m at 100 ka (the truth, made by make_examples.py '
                '--truth) gives the observations: the sand fraction of the '
                'deposit, the shoreline, an isopach map and the map of the '
                'top surface (a seismic horizon); an ensemble file with method '
                'calibrate (Nelder-Mead simplex) starts from 1.47e-05 m3/s, '
                '-0.1 '
                'and +10 m and searches the three values that fit them best',
        analog='Calibration of stratigraphic forward models to wells and '
               'seismic horizons (inversion of supply, accommodation and '
               'sea level); twin experiments test that the values can be '
               'recovered',
        check=CHECK_51,
        ensemble=_observed(ENSEMBLE_51, OBSERVED_51))
    return e


def _observed(text, values):
    for k, v in values.items():
        text = text.replace(f'@{k}@', f'{v:g}')
    return text


# The sand supply of the truth: 0.7 in the old per-step units above, a
# long-term mean of 0.7 x 3.1e6 s / 2 ka
TRUTH_51 = ['channel[1].sources[1][5]=3.43816e-05', 'tectonics[1].factor=-0.3',
            'time.sealevel_curve[2][2]=-6']

CHECK_51 = ('members.csv holds the values, measures and misfit of each run '
            'in the order run (stage: start, reflect, expand, contract_out, '
            'contract_in, shrink), best.csv the best member. From 1.47e-05 '
            'm3/s, -0.1 and +10 m (misfit 113) the search stops after 22 '
            'iterations and 91 runs (simplex below 0.02 of each range) at '
            'sand supply 3.45e-05 m3/s, subsidence -0.301 and sea level '
            '-5.4 m (truth 3.44e-05, -0.3 and -6), misfit 0.035: the sand '
            'fraction (0.289 against 0.288) and the shoreline (4.70 against '
            '4.67 km) fit within their sigma, the maps to 0.69 m (isopach) '
            'and 0.69 m (top) RMS. The lobes of the delta move with any '
            'change of the values, so the maps do not fit exactly away from '
            'the truth; point measures (sand at one well) jump from run to '
            'run for the same reason and are not used as targets. Sand '
            'fraction pins the supply, the top surface the subsidence, the '
            'shoreline then the sea level. About 14 min with 4 runs at a '
            'time.')

# The measures of the truth run (make_examples.py --truth)
OBSERVED_51 = {'sand_fraction': 0.288422, 'shoreline_km': 4.673}

ENSEMBLE_51 = """# Calibration of {D}/run.toml to observations made by a run with known
# values (a twin experiment): can the values be found again?
# Run from the repository folder:
#   python -m sedarch --ensemble {D}/ensemble.toml

run = "{D}/run.toml"
output = "{D}/output/ensemble"
method = "calibrate"  # Nelder-Mead simplex
max_runs = 120
tolerance = 0.02  # of each range: stop when the simplex is this small
initial_step = 0.25
threads = 4

[[parameter]]
key = "channel[1].sources[1][5]"  # sand supply of the river (m3/s)
min = 0.2
max = 1.0
start = 0.3

[[parameter]]
key = "tectonics[1].factor"  # subsidence (m/ka x map; negative: down)
min = -0.5
max = -0.05
start = -0.1

[[parameter]]
key = "time.sealevel_curve[2][2]"  # sea level at 100 ka (m)
min = -20
max = 20
start = 10

[[measure]]
name = "sand_fraction"  # gravel and sand in the whole deposit
kind = "fraction"
sediments = [1, 2]

[[measure]]
name = "shoreline_km"  # mean distance of the shoreline from the west edge
kind = "shoreline"

[[measure]]
name = "isopach_rms_m"  # against the observed isopach
kind = "thickness_misfit"
map = "{D}/maps/observed_isopach.grid"

[[measure]]
name = "top_rms_m"  # against the observed top surface (a seismic horizon)
kind = "surface_misfit"
map = "{D}/maps/observed_top.grid"

[[measure]]
name = "delta_volume_km3"  # reported, not fitted
kind = "volume"

# Observations (from the truth run) and their uncertainty. The maps are
# matched to the noise of the lobes (which move with any change of the
# values): about 3 m
[[target]]
measure = "sand_fraction"
value = @sand_fraction@
sigma = 0.005

[[target]]
measure = "shoreline_km"
value = @shoreline_km@
sigma = 0.2

[[target]]
measure = "isopach_rms_m"
value = 0
sigma = 3

[[target]]
measure = "top_rms_m"
value = 0
sigma = 3
"""


# Restart: the full state written at chosen steps; a run continues from it
@example
def gulf_rift_checkpoints():
    z = profile([0, 4, 16], [60, 8, -30]) + noise(0.5, 55, 6)
    f1 = [[5000, 500], [5000, 6500]]     # western fault, south
    f2 = [[7000, 4000], [7000, 9500]]    # eastern fault, north
    src = [_river(5250, 300, 0.01, 0.03, 0.03),  # through the relay ramp
           _river(2000, 100, 0.004, 0.006, 0.002)]  # over the footwall
    common = dict(type='"normal"', dip=60, hw_side='1  # hanging wall east',
                  hw_decay=3000, fw_decay=1500, fw_ratio=0.2,
                  taper='"elliptical"')
    return dict(
        title='Gulf rift checkpoints: a long rift run written in four '
              'restartable parts',
        process='two en-echelon normal faults that hard-link half way '
                'through the run, a river through the relay ramp and a '
                'footwall stream, waves from the east, compaction, flexure '
                'of the plate under the fill and water, facies and a '
                'synthetic well; [checkpoint] writes the full state every '
                '15 steps (keep = "all"), and python -m sedarch --restart '
                'continues the run from any of them',
        analog='the linked border faults and fan deltas of the Gulf of '
               'Corinth rift (Greece), simulated as long runs that are '
               'stopped and continued',
        check='The run writes four checkpoints, result_15.ckpt to '
              'result_60.ckpt next to the result: the log names each '
              'with its size (85, 119, 153 and 187 MB: the state grows '
              'with the layers of every column). The model itself is a linked '
              'rift: the faults link at 50 ka (joined length 9.7 km) and '
              'speed up; 1.07 km3 of deposit, up to 93 m in the hanging '
              'walls, the plate bent down 0.7 to 1.5 m under it; facies: '
              'prodelta 60 %, basin mud 15 %, fan-delta front 14 % and '
              'top 7 % (net), net-to-gross 0.21, the largest sand body '
              '85 % of the net. Restarting with python -m sedarch --restart '
              'examples/55_gulf_rift_checkpoints/output/result_30.ckpt '
              'examples/55_gulf_rift_checkpoints/run.toml cuts the result '
              'back to step 30 (20.8 of 48.5 MB; check_examples.py lists '
              'each checkpoint, its step and the part of the result '
              'written up to it) and runs steps 31 to 60 again: result '
              'and well log are the same bytes as the full run, from any '
              'of the four. With --set time.step_count=70 the step-60 '
              'checkpoint continues the run to 140 ka, the same bytes as a '
              '70-step run. A restart is refused, with a message, when a '
              'parameter differs (e.g. --set flexure.elastic_thickness='
              '4000), when the result file is not the one written up to '
              'the checkpoint, when the run is shorter than the '
              'checkpoint, when the checkpoint is damaged, and when a file '
              'the run reads has changed (the initial state differs).',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves=_curves('disp_level'),
        toml=_sed(CLASTIC, [0.2, 0.4, 0.4]) + _time(2, 60, 0) +
        '[checkpoint]  # full state for a restart\n'
        'every = 15  # steps: after steps 15, 30, 45 and 60\n'
        'keep = "all"  # keep every checkpoint ("last": only the newest)\n' +
        '[structure]\norder = "start"  # faults move before transport\n'
        'substeps = 2\n' +
        _disp(0.03) +
        _channel(src, comment='relay river and footwall stream')
        + _wave(90, 1.0, 6, 1.0, 0.3)
        + _fault(1.0, f1, 'western fault: links to the eastern one',
                 **common, link_to=2,
                 link_threshold='50  # m of slip: links at 50 ka',
                 time_curve='[[0, 1], [50, 1], [50.5, 1.6], [200, 1.6]]'
                 '  # faster once linked')
        + _fault(1.0, f2, 'eastern fault', **common) +
        '[flexure]\nelastic_thickness = 3000  # m\n'
        'mantle_density = 3300  # kg/m3\n'
        'sediment_density = 2300  # deposits\nwater_density = 1030\n' +
        _compaction([0.40, 0.45, 0.70], [2000, 1500, 500]) +
        _facies('fan_delta_top', 'above sea level, coarse', (-1000, 0),
                [1, 2], (0.6, 1), net=True) +
        _facies('alluvial_mud', 'above sea level, the rest', (-1000, 0)) +
        _facies('fan_delta_front', 'shallow marine gravel and sand',
                (0, 15), [1, 2], (0.5, 1), net=True) +
        _facies('prodelta', 'heterolithic', (0, 40), [1, 2], (0.2, 1)) +
        _facies('basin_mud', 'everything else') +
        _synthetic([5500, 5500, 3500], [2650, 2650, 2700], 120, 0.5,
                   'after the run: a well in the relay depocentre') +
        '[[well]]  # hanging wall at the relay ramp\nname = "W1_relay"\n'
        'x = 6200\ny = 5200\n')


@example
def ria_stability_control():
    # Plateau 40 m above sea level cut by a drowned river valley (a ria):
    # steep walls, 0.8 km wide at its head (x = 3 km) and 2.4 km at its
    # mouth (x = 12 km), floor -2 to -14 m; open shelf beyond
    z = profile([0, 3.0, 12.0, 13.0, 16], [45, 42, 38, -15, -25])
    half = np.clip(0.4 + 0.8 * (XK - 3.0) / 9.0, 0.4, 1.2)
    inside = np.exp(-((YK - 5.0) / half) ** 6) * (XK > 2.6)
    z = z - inside * (z - profile([0, 3.0, 12.0, 13.0, 16],
                                  [2.0, -2.0, -14.0, -15, -25]))
    z += noise(0.5, 56, 4)
    src = [_river(5000, 200, 0.002, 0.006, 0.010, x=100)]
    return dict(
        title='Ria stability control: steep valley walls and a tide, '
              'with the increments that keep the schemes stable',
        process='a drowned river valley with steep walls fills with river '
                'sand and mud, slope dispersion, soil creep and a 6 m '
                'tide that keeps the mud moving (critical velocity 0.07 '
                'm/s); '
                '[stability] diffusion_number = 0.2 takes the increments '
                'that keep slope and wave dispersion and hillslope '
                'diffusion at a number of 0.2 (the default keeps the '
                'explicit limit 0.25; below 0.2 a pit or a peak does not '
                'turn round), and cap_factor = 15 '
                'raises the cap of tidal passes from 2000 to 30000; the '
                'log ends with a '
                'table of what every explicit scheme needed and used',
        analog='the rias of Galicia (NW Spain) and the drowned valleys of '
               'south-west England (Fal, Dart)',
        check='The run fills the ria: 77 % of the valley floor '
              'starts below sea level and 11 % is still below it after '
              '80 ka, under 11.6 m of fill on average (up to 29 m). The '
              'log ends with the stability table: slope dispersion took '
              'at most 17 increments a step and reached a diffusion '
              'number of 0.191 (limit 0.25); 0.01 % of the ties between '
              'neighbours turned the other way round by more than 1 cm in '
              'one increment, at most 0.90 m; the tides needed up to '
              '3553 passes, above their own cap of 2000 and under the '
              'raised cap of 30000; there is no warning. Delete the '
              '[stability] table and the run takes each scheme\'s own '
              'increments: dispersion 13 a step at most, the number '
              'reaches the limit 0.25 and 0.015 % of the ties turn '
              'round (at most 0.84 m), and the tides stop at 2000 '
              'passes in step 5 with mud still moving; the log warns '
              'about the tides. The valley fills a little differently '
              '(the surface differs by 0.31 m on average, up to 5 m '
              'where the river took another way). '
              'With --set '
              'stability.cap_factor=1 --set stability.on_limit=\'"stop"\' '
              'the run stops after step 5, the first step the tides need '
              'more than 2000 passes, with a message naming the scheme, '
              'the step and the cap, and python -m sedarch ends with an '
              'error (the steps written stay in the result). The numbers '
              'are those of double precision; with SEDARCH_PRECISION=32 '
              'the tides need up to 22894 passes, without the table they '
              'stop at their cap in 3 steps (the first is step 4), and '
              'the run with the cap of 2000 stops after step 4.',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves=_curves('disp_level'),
        toml=_sed(CLASTIC, [0.0, 0.5, 0.5]) + _time(2, 40, 0) +
        '[stability]  # explicit schemes: increments and caps\n'
        'diffusion_number = 0.2  # at most per increment (limit 0.25)\n'
        'cap_factor = 15  # on every cap of increments and passes\n'
        'on_limit = "warn"  # "stop": stop the run when a cap is reached\n' +
        _disp(0.05) + _channel(src, comment='river') +
        _hillslope(40, comment='soil creep on the plateau and walls') +
        _tide(6, 0.02, [1.0, 0.3, 0.07], 'semidiurnal tide; slow mud'))


# Reservoir export: the final layers as a corner-point grid, horizons as
# grids and points, the layers as a table
@example
def deltaic_reservoir_export():
    z = profile([0, 5, 16], [30, 0, -45]) + noise(0.3, 57, 6)
    sl = [[0, 0], [10, -3], [20, -8], [30, -12], [40, -9], [50, -3],
          [60, 2]]
    src = [_river(7500, 500, 0.02, 0.6, 0.5),   # sandy river, north
           _river(2500, 400, 0.0, 0.15, 0.9)]   # muddy river, south
    return dict(
        title='Deltaic reservoir export: corner-point grid, horizon grids '
              'and layer table',
        process='two rivers build a wave-influenced delta on a shelf '
                'through a 12 m fall and rise of sea level, with '
                'compaction, facies (channel and delta-front sands '
                'net) and the source of the deposit; after the run '
                'the final layers are exported as an Eclipse corner-point '
                'grid (model.grdecl: geometry, ACTNUM, PORO, grain '
                'fractions, facies, NTG, sources), the horizons as ZMAP+ '
                'and CPS-3 grids and as points, and the layers as a table',
        analog='the forced-regressive and transgressive deltaic wedges of '
               'the Late Pleistocene Rhone and Ebro shelves, built into '
               'reservoir grids for flow simulation and geomodelling',
        check='0.354 km3 of deposit, up to 11 m, mostly the shelf reworked '
              'by the waves (82 %, the rivers 10 % and 8 %); the log gives '
              'the facies (shelf mud 55 %, prodelta 30 %, delta front 9 %, '
              'floodplain 4 %, channel sand 2 %) and the net, and lists the '
              'five exported files. model.grdecl is a corner-point grid of '
              '160 x 100 x 12 cells (one per node and step, K = 1 the top): '
              'check_examples.py reads it back and finds the corner depths '
              'within 0.5 mm of the mean of the horizons around each corner, '
              'no corner with its base above its top, 68744 active cells '
              '(every layer of 1 cm or more) holding 0.3532 of the 0.3535 '
              'km3, the corner-point bulk volume 0.3535 km3, PORO within '
              '5e-5 of the Athy law of [compaction] worked out again from '
              'the grain fractions and depths (0.40 to 0.70, pore volume '
              '0.21 km3), FACIES and NETBODY as in the result in every '
              'active cell, NTG giving 0.035 km3 of net (net-to-gross 0.099) '
              'and PROV1-3 within 5e-5 of the PROV_ maps. The 13 horizons of '
              'model_zmap/ (ZMAP+), model_cps/ (CPS-3) and model.xyz, the '
              'top in model.zmap and model.cps, and the thickness and '
              'porosity of the 192000 rows of model.csv all match the result '
              'within 5e-5 m. reservoir.png shows the cells along the sandy '
              'river by porosity and by net, and the top horizon read from '
              'model.zmap. The numbers are those of double precision; with '
              'SEDARCH_PRECISION=32 they differ a little.',
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves={**_curves('disp_level'),
                'sealevel': (sl, 'sea level (time ka, m): 12 m fall and '
                             'rise')},
        top='export = [  # after the run: reservoir and mapping formats\n'
            '  "{D}/output/model.grdecl",\n  "{D}/output/model.zmap",\n'
            '  "{D}/output/model.cps",\n  "{D}/output/model.csv",\n'
            '  "{D}/output/model.xyz",\n]\n',
        toml=_sed(CLASTIC, [0.0, 0.4, 0.6]) +
        _time(5, 12, 0, 'sealevel') + _disp(0.04) +
        _channel(src, comment='sandy north, muddy south') +
        _wave(90, 1.0, 8, 1.0, 0.5) +
        _facies('channel_sand', 'above sea level, sandy', (-1000, 0),
                [1, 2], (0.6, 1), net=True) +
        _facies('floodplain', 'above sea level, the rest', (-1000, 0)) +
        _facies('delta_front', 'shallow marine sand', (0, 12), [1, 2],
                (0.5, 1), net=True) +
        _facies('prodelta', 'heterolithic', (0, 30), [1, 2], (0.2, 1)) +
        _facies('shelf_mud', 'everything else') +
        '[provenance]  # names of the sources\n'
        'basement = "shelf"  # the older shelf and what is eroded from it\n'
        'channel = ["north", "south"]  # in the order of the channel '
        'sources\n' +
        _compaction([0.40, 0.45, 0.70], [2000, 1500, 500]))


@example
def shelf_sediment_budget():
    z = profile([0, 4, 16], [25, 0, -40]) + noise(0.3, 58, 6)
    sub = np.clip((XK - 4.0) / 8.0, 0, 1)               # basinward ramp
    sl = [[0, 0], [20, -10], [30, -15], [40, -10], [60, 0]]
    src = [_river(5000, 500, 0.03, 0.3, 0.5)]
    return dict(
        title='Shelf sediment budget: volume of each grain class by '
              'process and step',
        process='a river and waves build a shelf through a 15 m fall and '
                'rise of sea level on a basinward-subsiding margin, with '
                'compaction; [budget] measures in every step how much of '
                'each grain class every process added to or took from the '
                'layers above the basement, and writes the table to '
                'budget.csv',
        analog='sediment budgets of late Quaternary shelves through a '
               'sea-level cycle, such as the Gulf of Lions and the Adriatic '
               'shelf, where supply, shoreface erosion and compaction are '
               'weighed against each other',
        check='0.318 km3 of sediment added above the basement: the river '
              '0.262 km3 (82 %), dispersion 0.045, the waves 0.014 (both '
              'take it from the old shelf), compaction -0.002; gravel 0.002, '
              'sand 0.129, mud 0.187 km3. The log ends with this table per '
              'process and class, and the sum of the processes equals the '
              'change of the grid between start and end. budget.csv has one '
              'row per step and process: the river adds 2 to 20 million m3 a '
              'step (0.153 km3 during the fall, 0.109 in the rise; it takes '
              'gravel away in steps 7, 27 and 30), the waves 0.012 km3 '
              'during the fall and 0.0025 in the rise, compaction takes '
              'about 0.07 million m3 a step. check_examples.py checks every '
              'row (all = the sum of the classes), the run totals against '
              'the log table (within the 4 decimals) and the classes against '
              'the final layers read from the result (thickness times grain '
              'fractions): these hold 0.315 km3, 1.1 % less, as a node '
              'eroded below its last surface and filled again within one '
              'step keeps a layer that the surfaces written at the step ends '
              'do not show. budget.png shows the change of each process per '
              'step and the cumulative change of each class with sea level. '
              'The numbers are those of double precision; with '
              'SEDARCH_PRECISION=32 they differ a little.',
        maps={'bathymetry': ('BATHYMETRY', z), 'subsidence': ('TECTONICS',
                                                              sub)},
        curves={**_curves('disp_level'),
                'sealevel': (sl, 'sea level (time ka, m): 15 m fall and '
                             'rise')},
        toml=_sed(CLASTIC, [0.0, 0.4, 0.6]) +
        _time(2, 30, 0, 'sealevel') + _disp(0.03) +
        _channel(src, comment='trunk river') +
        _wave(90, 1.0, 8, 1.0, 0.5) +
        '[[tectonics]]\nfactor = -0.2  # m/ka x map: basinward '
        'subsidence\nmap = "{D}/maps/subsidence.grid"\n' +
        _compaction([0.40, 0.45, 0.70], [2000, 1500, 500]) +
        '[budget]  # per step, per process and grain class\n'
        'file = "{D}/output/budget.csv"\n')


# World placement of example 59: UTM origin of node (0, 0) and the grid
# turned 20 degrees clockwise
W59 = dict(x0=612000.0, y0=4210000.0, rot=20.0)


def to_world(mx, my, w=W59):
    """Model coordinates (m) to world coordinates (as SedArch's grid)"""
    r = np.radians(w['rot'])
    mx, my = np.asarray(mx, float), np.asarray(my, float)
    return (w['x0'] + mx * np.cos(r) + my * np.sin(r),
            w['y0'] - mx * np.sin(r) + my * np.cos(r))


F59 = {'F1': [[5200, 300], [4900, 2500], [4700, 5000], [4900, 7500],
              [5300, 9700]],                 # border fault, hanging wall E
       'F2': [[11500, 8500], [11300, 5500], [11600, 2500]],  # antithetic
       'F3': [[8200, 1500], [8000, 4500]]}   # intra-basin, from the .xyz
# Base of the soft pre-rift cover: a plane in world coordinates (depth
# below sea level positive down, as interpreted in depth)
P59 = dict(d0=-35.0, gx=0.004, gy=0.0015)    # m, and m/m east and north


def cover_base_depth(x, y, w=W59, p=P59):
    return p['d0'] + p['gx'] * (x - w['x0']) + p['gy'] * (y - w['y0'])


@example
def imported_fault_interpretation():
    z = profile([0, 4.8, 5.2, 16], [70, 45, -10, -25]) + noise(1.0, 59, 6)
    src = [_river(9800, 300, 0.01, 0.1, 0.2, x=8000)]  # axial, from N
    # Faults from a Petrel-style CSV (F1, F2) with depth column
    csv = ['Fault,X,Y,Z']
    for name in ('F1', 'F2'):
        tx, ty = to_world(*np.array(F59[name]).T)
        csv += [f'{name},{x:.2f},{y:.2f},0.00' for x, y in zip(tx, ty)]
    # F3 and a stray stick in an XYZ file with 999 separators
    tx, ty = to_world(*np.array(F59['F3']).T)
    xyz = ['# fault sticks, X Y Z; lines end with 999 999 999']
    xyz += [f'{x:.2f} {y:.2f} -120.0' for x, y in zip(tx, ty)]
    xyz += ['999.000000 999.000000 999.000000']
    sx, sy = to_world([14000, 14300], [9000, 9500])
    xyz += [f'{x:.2f} {y:.2f} -80.0' for x, y in zip(sx, sy)]
    xyz += ['999.000000 999.000000 999.000000']
    # Cover base: depths on a 250 m north-up lattice over the grid
    cx, cy = to_world([0, 15900, 0, 15900], [0, 0, 9900, 9900])
    gx = np.arange(np.floor(cx.min() / 250) * 250, cx.max() + 500, 250)
    gy = np.arange(np.floor(cy.min() / 250) * 250, cy.max() + 500, 250)
    pts = ['# base of the pre-rift cover, depth (m below sea level)',
           '# X Y DEPTH']
    for y in gy:
        for x in gx:
            pts.append(f'{x:.1f} {y:.1f} {cover_base_depth(x, y):.3f}')
    D = '{D}'
    return dict(
        title='Imported fault interpretation: a half-graben from '
              'interpreted traces and horizons',
        process='a half-graben on a grid placed in UTM coordinates and '
                'turned 20 degrees; its three normal faults are read from '
                'interpretation exports (a Petrel-style CSV of fault '
                'traces, an X Y Z file of fault sticks separated by 999 '
                'rows) and the base of the soft pre-rift cover from a '
                'depth horizon of scattered points; the footwall is cut by '
                'stream power, faster in the cover than in the rock under '
                'it, and an axial river fills the basin',
        analog='half-graben basins built from seismic interpretation, as '
               'the Viking Graben tilted fault blocks (North Sea) and the '
               'Gulf of Corinth rift',
        check='The log lists what was imported: the cover base (4712 points, '
              'resampled on the turned grid), F1 and F2 from faults.csv (5 '
              'and 3 points) and line 1 of fault_sticks.xyz (2 points; the '
              'second stick is not used). The border fault lowers its '
              'hanging wall by up to 45 m and lifts the footwall by 6 m; the '
              'half-graben fills with up to 49 m of mostly muddy deposit '
              '(0.82 km3) while stream power cuts the footwall, through the '
              'soft cover first: the cover is the rock at the top on 79 km2 '
              'at the end. check_examples.py reads the interpretation files '
              'again, places them on the grid as SedArch does (origin '
              '612000, 4210000, turned 20 degrees) and finds the uplift '
              'stepping down across each imported trace within about 40 m of it on '
              'average (at most 85 m, under one cell; 63 profiles), and the '
              'cover at the surface at the start exactly where the ground is '
              'above the base resampled from the depth points (100 % of the '
              'nodes). imported.png shows the fault motion with the traces '
              'and the rock under the deposit at the end.',
        grid='xorigin = 612000  # m (UTM) of node (0, 0)\n'
             'yorigin = 4210000\n'
             'rotation = 20  # degrees clockwise\n',
        files={'interpretation/faults.csv': '\n'.join(csv) + '\n',
               'interpretation/fault_sticks.xyz': '\n'.join(xyz) + '\n',
               'interpretation/cover_base_depth.xyz': '\n'.join(pts) + '\n'},
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves=_curves('disp_level'),
        toml=_sed(CLASTIC, [0.1, 0.4, 0.5]) + _time(2.5, 40, 0) +
        _disp(0.03) +
        _channel(src, comment='axial river') +
        _stream_power(60, 1.0, 1e10, comment='rivers cutting the footwall') +
        _bedrock_unit('{ file = "' + D + '/interpretation/cover_base_depth.'
                      'xyz", z_factor = -1 }  # depths: positive down', 4.0,
                      [0, 0.2, 0.8], 'soft pre-rift cover') +
        _fault(0.6, [], 'border fault', type='"normal"', dip=60,
               hw_side=1, hw_decay=4000, fw_decay=2000, fw_ratio=0.15,
               taper='"elliptical"').replace(
            'trace = [\n\n]\n', 'trace = { file = "' + D +
            '/interpretation/faults.csv", name = "F1" }\n') +
        _fault(0.25, [], 'antithetic fault', type='"normal"', dip=60,
               hw_side=1, hw_decay=2000, fw_decay=1000, fw_ratio=0.1,
               taper='"elliptical"').replace(
            'trace = [\n\n]\n', 'trace = { file = "' + D +
            '/interpretation/faults.csv", name = "F2" }\n') +
        _fault(0.15, [], 'intra-basin fault: the first line of the sticks',
               type='"normal"', dip=60, hw_side=1, hw_decay=1500,
               fw_decay=800, fw_ratio=0.1, taper='"elliptical"').replace(
            'trace = [\n\n]\n', 'trace = { file = "' + D +
            '/interpretation/fault_sticks.xyz", name = 1 }\n'))


@example
def shelf_systems_tracts():
    z = _shelf(4)
    sub = np.clip((XK - 4.0) / 8.0, 0, 1)               # basinward ramp
    sl = [[0, 0], [24, 0], [40, -2], [56, -2], [64, 0], [110, 0]]
    src = [_river(5000)]
    return dict(
        title='Shelf systems tracts: shoreline trajectory through a '
              'sea-level cycle',
        process='a mud-rich river builds a delta into a shallow bay through '
                'a stillstand, a 2 m fall, a lowstand, a rise and a second '
                'stillstand, on a slowly basinward-subsiding margin; '
                '[sequence] measures the shoreline of the whole grid in '
                'every step, names the systems tract of the step from the '
                'relative sea-level change at the shoreline and the move of '
                'the shoreline, and maps the accommodation, A/S and the '
                'tract of each layer',
        analog='the shoreline-trajectory classes (Helland-Hansen and '
               'Martinsen 1996) and systems tracts (Catuneanu 2006) of late '
               'Quaternary shelf deltas built through a sea-level cycle, '
               'such as the forced-regressive wedges and lowstand deltas '
               'of the Rhone and Po shelves',
        check='The log ends with the tracts: HST 35 steps (0.142 km3 '
              'deposited), FSST 16 (0.041), TST 4 (0.010) and no LST, and '
              'the key surfaces in the order of the cycle: BSFR at 24 ka '
              '(sea level starts to fall), SB and MRS together at 56 ka (the '
              'rise starts while the lowstand shoreline is still, so there '
              'is no lowstand tract) and MFS at 64 ka (after the flooding '
              'the shoreline first moves 71 m basinward). The shoreline '
              'advances 0.85 km in the first highstand and 2.1 km in the '
              'fall (190-320 m a step), is still during the lowstand (20-30 '
              'm landward a step, under still_move, so the FSST goes on), '
              'goes back 1.8 km in the 8 ka rise and barely moves in the '
              'last 46 ka (under 0.1 km: the delta fills the flooded bay; a '
              'still shoreline keeps the tract). sequence.csv has a row a '
              'step; check_examples.py checks that every tract follows the '
              'rules from its relative sea-level change and shoreline move '
              '(55 of 55), works out the land area of every step again from '
              'the result (the same within 0.0001 km2) and checks the '
              'SYSTEMS_TRACT maps (55 of 55); strat_analysis.py '
              '(SedArchPostPro), from the shoreline along the dip section '
              'through the river only, picks the same tract in 49 of 55 '
              'steps. Of the deposit left at the end 0.102 km3 is HST, 0.025 '
              'FSST and 0.005 TST. sequence.png shows sea level, the '
              'shoreline and its move in each step coloured by tract, and '
              'the dip section with the layers by tract. The numbers are '
              'those of double precision; with SEDARCH_PRECISION=32 the '
              'lowstand shoreline moves basinward again (an LST of 4 steps, '
              'SB at 48 ka, MRS at 56 ka, MFS at 72 ka).',
        maps={'bathymetry': ('BATHYMETRY', z), 'subsidence': ('TECTONICS',
                                                              sub)},
        curves={**_curves('disp_level'),
                'sealevel': (sl, 'sea level (time ka, m): stillstand, 2 m '
                             'fall, lowstand, rise, stillstand')},
        toml=_sed(CLASTIC, [0.0, 0.4, 0.6]) +
        _time(2, 55, 0, 'sealevel') + _disp(0.02) +
        _channel(src, comment='trunk river') +
        '[[tectonics]]\nfactor = -0.02  # m/ka x map: basinward '
        'subsidence\nmap = "{D}/maps/subsidence.grid"\n' +
        '[sequence]  # shoreline trajectory and systems tracts\n'
        'file = "{D}/output/sequence.csv"\n')

@example
def upland_river_margin():
    z = profile([0, 6, 10, 13, 16], [80, 0, -8, -15, -60]) + noise(0.3, 61, 6)
    up = np.clip((6.0 - XK) / 6.0, 0, 1)                # upland block
    sl = [[0, 0], [40, -5], [60, -5], [80, 0], [100, 0]]
    return dict(
        title='Upland river margin: landform dynamics from source to shelf',
        process='an uplifting upland drains across a coastal plain to a '
                'shelf and slope; [landformDynamics] builds the drainage '
                'from the surface in every sub-step, cuts the valleys by '
                'stream power, lays part of the load on the plain and '
                'spreads the rest down the sea floor, while creep smooths '
                'land and sea floor; sea level falls 5 m and rises again',
        analog='small rivers feeding a narrow shelf from low hills (the '
               'lowland class, 100-500 m, of Milliman and Syvitski 1992), '
               'modelled as in the source-to-sink landscape-evolution '
               'studies of Salles et al. (2018) and Ding et al. (2019)',
        check=('The log ends with the landform-dynamics totals: the rivers erode 0.48 km3 and bring 0.40 km3 to the sea, creep moves 0.021 km3 and 0.16 km3 leaves over the open edges; the surface budget of landform dynamics is -0.161 km3, the same as the loss. The upland rises 30 m at its crest (uplift 0.3 m/ka) and stands at 108 m at the end; the rivers wear it down by 7.7 m on average (0.08 mm/a) and by up to 22 m in the valleys. Of the 0.31 km3 laid down, 0.16 km3 fills the coastal plain (x 6-10 km) up to sea level, 0.14 km3 builds the shelf (x 10-13 km) and 0.005 km3 reaches the slope; the mean shoreline advances 3.7 km (6.1 to 9.8 km). The deposit has the basement mix (gravel 10 %, sand 50 %, mud 40 %): this phase of landform dynamics does not sort grains. check_examples.py shows that budget.csv and the final layers of the result agree within 0.1 %. LD_DISCHARGE maps the drainage (up to 0.7 m3/s at the coast). Sub-steps: with 2 to 32 in each step the erosion stays within 0.5 %, but the place of the river mouths, and with it the deposit, changes: 0.33 km3 with 2 sub-steps, 0.31 km3 with 16 and with 32. The place of single lobes is not a result to rely on. Unlike nature: the plain fills to a flat at sea level and keeps no seaward slope, and with the open edges a third of the eroded rock leaves the grid.'),
        maps={'bathymetry': ('BATHYMETRY', z),
              'uplift': ('TECTONICS', up)},
        curves={'sealevel': (sl, 'sea level (time ka, m): stillstand, 5 m '
                             'fall, lowstand, rise, stillstand')},
        toml=_sed(CLASTIC, [0.1, 0.5, 0.4]) +
        _time(2, 50, 0, 'sealevel') +
        '[[tectonics]]\nfactor = 0.3  # m/ka x map: uplift of the upland\n'
        'map = "{D}/maps/uplift.grid"\n' +
        '[landformDynamics]\nedge = "extrapolate"\nrain = 1  # m/a\n'
        'substeps = 16\n'
        '[landformDynamics.rivers]\nerodibility = 1e-5\n'
        'floodplain_slope = 0.002\nfloodplain_share = 0.2\n'
        'lake_fill_limit = 5  # m\n'
        '[landformDynamics.offshore]\npasses = 5\npass_share = 0.4\n'
        'spreading_diffusivity = 500  # m2/ka\n'
        '[landformDynamics.creep]\nland_diffusivity = 5  # m2/ka\n'
        'seafloor_diffusivity = 20  # m2/ka\n'
        '[budget]  # grain-class budget\n'
        'file = "{D}/output/budget.csv"\n')


# ------------------------------------------------- high-energy events (62-65)
#
# Own grids: a beach strip of 10 m cells (1 x 0.2 km) and a valley of 25 m
# cells (3 x 0.775 km)

HEE_CLASSES = [1.0, 0.5, 0.25, 0.125]          # coarse to very fine sand (mm)


def _beach(nx=100, ny=20, cs=10.0, shore=300.0, land=150.0):
    """Shoreface 1:60 to the shoreline at shore (m), land 1:land"""
    x = (np.arange(nx) + 0.5) * cs
    z = np.where(x < shore, (x - shore) / 60.0, (x - shore) / land)
    return np.repeat(z[:, None], ny, axis=1)


def _events(times=None, recurrence=None, first=0.0, h0=4.0, fr=0.9,
            reach=580.0, depth=8.0, thick=0.1, runup=None):
    when = (f'event_times = [{", ".join(f"{t:g}" for t in times)}]  # ka\n'
            if times else
            f'recurrence = {recurrence:g}  # ka\nfirst_event = {first:g}  '
            '# ka\n')
    return ('[highEnergyEvents]\n' + when +
            f'shore_flow_depth = {h0:g}  # m above sea level at the shore\n'
            f'froude_number = {fr:g}\n'
            f'inundation_distance = {reach:g}  # m, run-up limit\n' +
            (f'runup_height = {runup:g}  # m above sea level at the limit\n'
             if runup is not None else '') +
            f'source_depth = {depth:g}  # m, shoreface eroded to this depth\n'
            f'source_thickness = {thick:g}  # m per event\n'
            'settling = "dietrich"\n')


INVERSE_62 = """# Inverse calculations with published inputs (SI units, diameters in mm):
#   python -m sedarch.highEnergyEvents {D}/inverse.toml {D}/output/inverse.csv
# See validation/high_energy_benchmarks.py for the published answers.

[boulder_coefficients]
water_density = 1020.0  # sea water (Nandasena et al. 2011)
froude_numbers = [0.5, 1.0, 2.0]  # flow depths are given for these
lift_range = [0.178, 1.5, 4.0]  # speeds for these lift coefficients

# Nandasena et al. 2011, Appendix A: Cairns 1 (they give 11.9 m/s, the
# rolling speed) and Exmouth 1 (6.1 m/s rolling, 9.0 m/s joint bounded)
[[boulder]]
name = "Cairns 1"
axes = [6.3, 5.8, 2.9]  # a, b, c (m)
density = 2700.0
setting = "submerged"

[[boulder]]
name = "Exmouth 1"
axes = [3.0, 2.1, 0.7]
density = 2100.0
setting = "submerged"

[[boulder]]
name = "Exmouth 1 joint bounded"
axes = [3.0, 2.1, 0.7]
density = 2100.0
setting = "joint_bounded"

[sand_sheet]
resuspension_coefficient = 1.4e-4
eddy_profile = "laboratory"

# Jaffe and Gelfenbaum 2007, base case: 10 cm of 0.15 mm sand, 5 m deep
[[sheet]]
name = "Jaffe base"
thickness = 0.10
flow_depths = [2.0, 5.0, 10.0]
diameters = [0.15]
shares = [1.0]

# Moore et al. 2007, Kuala Meurisi (Sumatra 2004)
[[advection]]
name = "Moore Sumatra"
largest_grain = 15.0
grain_density = 2770.0
critical_shields = [0.045, 0.06]
d84 = 20.0
settling_velocity = 0.028
reach = 190.0
"""


@example
def tsunami_sand_sheet():
    z = _beach(nx=250, shore=1800.0, land=120.0)
    return dict(
        title='Tsunami sand sheets on a beach and coastal plain',
        process='three tsunami waves ([highEnergyEvents], one each at 0.5, '
                '1.5 and 2.5 ka, so that each lays its own layer) each take '
                '0.012 m of sand from the shoreface down to 30 m and spread '
                'it over a coastal plain sloping 1:120 with a water surface '
                '4.85 m above sea level from the shore to the run-up limit '
                '580 m inland, Froude 0.9; every grain class settles along '
                'the way at its own rate',
        analog='the 2004 Indian Ocean tsunami deposit at Ranganathapuram, '
               'Tamil Nadu (Bahlburg and Weiss 2007; Tang and Weiss 2015; '
               'Tang et al. 2016): sheets 0.21 to 0.09 m thick at 120 to '
               '207 m inland (up to 0.3 m), moderately to well sorted '
               'coarse and medium sand with no landward fining, often three '
               'layers, run-up 580 m and 4.85 m high, flow at least 3.5 m '
               'deep, sand from water less than about 30 m deep',
        check=('The log ends with the high-energy totals: 3 events took 12960 m3 from the shoreface (0.012 m each from the sea floor shallower than 30 m) and laid all of it on land (the sheets keep the mass exactly). The flow is 4.8 m deep at the shore, 3.8 m at 120 m and 3.1 m at 207 m inland (Bahlburg and Weiss 2007: at least 3.5 m), with speeds 6.2, 5.5 and 5.0 m/s (published inversions 5.0 to 3.3 m/s, 2.9 to 2.5 m deep), and reaches 575 m inland. Each sheet (one layer per event, HEE_DEPOSIT) is 0.09 m thick at the shore and thins to 0.05 m at 207 m and 0.01 m at 400 m inland; it ends 555 m inland. The three together are 0.21, 0.17, 0.16 and 0.14 m thick at 120, 160, 177 and 207 m inland, against 0.21, 0.12, 0.10 and 0.09 m measured at Ranganathapuram: the source thickness is set so that the first value matches, and the model sheet then thins landward more slowly than the measured one. Between 120 and 207 m the mean grain size hardly changes (0.46 to 0.42 mm; coarse and medium sand 58 to 53 %), as at Ranganathapuram, where the sheet does not fine landward; further inland, where the flow is shallower and slower, the model sheet fines (0.30 mm at 400 m). inverse.toml runs the inverse calculations with published inputs (python -m sedarch.highEnergyEvents examples/62_tsunami_sand_sheet/inverse.toml): rolling speeds 11.87 and 6.07 m/s and joint-bounded lifting 9.04 m/s for Cairns 1 and Exmouth 1 (Nandasena et al. 2011: 11.9, 6.1 and 9.0), 8.96 m/s for the Jaffe and Gelfenbaum (2007) base sheet 5 m deep (9.1) and 1.93-2.19 m/s, 2.42-2.75 m deep for Moore et al. (2007).'),
        cellside=10.0,
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves={},
        files={'inverse.toml': INVERSE_62},
        toml=_sed(HEE_CLASSES, [0.15, 0.4, 0.3, 0.15]) +
        _time(1, 3, 0) + _events(times=[0.5, 1.5, 2.5], h0=4.85, depth=30.0,
                                 thick=0.012, runup=4.85))


@example
def outburst_flood_fan():
    nx, ny, cs = 120, 31, 25.0
    x = (np.arange(nx) + 0.5) * cs
    y = (np.arange(ny) + 0.5) * cs
    floor = np.where(x < 2000, 0.0149 * (2000 - x), -0.01 * (x - 2000))
    side = np.where(x[:, None] < 2000, 0.05 * np.abs(y[None, :] - y[ny // 2]),
                    0.0)
    z = floor[:, None] + side
    return dict(
        title='Glacial lake outburst flood: valley cut and fan delta',
        process='a glacial lake outburst flood ([[highEnergyEvents.flood]], '
                '5340 m3/s for 2 hours) runs down a valley of slope 0.015 '
                'into a lake; it cuts the valley floor and builds a fan '
                'delta at the mouth, gravel near the mouth and finer grains '
                'further out; Manning depth and speed in a 66 m wide channel '
                '(n 0.05), sediment capacity from the Engelund and Hansen '
                '(1967) total load',
        analog='the 2023 South Lhonak outburst flood, Sikkim (Sattar et al. '
               '2025, Science 387, eads2659, doi:10.1126/science.ads2659): '
               '5340 m3/s, 9 m deep and 9 m/s at Chungthang, Manning n 0.05; '
               '308 to 856 m3 of erosion per metre of valley in the first '
               '30 km below the lake, where no landslides were triggered '
               '(table S3)',
        check=('The log gives the transport factor from the Engelund and Hansen (1967) total load of the bed median (1 mm) at 5340 m3/s in the 66 m channel on the mean slope from the entry, 29.65, and ends with the flood totals: the flood eroded 672800 m3, brought 717000 m3 into the lake and carried 193200 m3 of the fine load out over the grid edge (the volumes brought and carried count again sediment that is laid and taken up again on the way). Along the valley, down to 1.68 km, HEE_FLOW_DEPTH and HEE_SPEED, the peak flow on the valley before it is cut, are 9.0 m and 9.0 m/s (Sattar et al. 2025: 9 m and 9 m/s at Chungthang for 5340 m3/s). In 2 hours at that discharge the flood cuts 27.3 m at its entry, 19.8 m at 0.6 km, 8.6 m at 1.35 km and 1.2 m at 1.85 km, nearly levelling the valley floor; the erosion is 362 m3 per metre of valley (89 to 681), against 308 to 856 m3 per metre measured in the first 30 km below the lake, where no landslides were triggered (Sattar et al. 2025, table S3; there the discharge was up to 48500 m3/s, so this is an order-of-magnitude check, made by validation/high_energy_benchmarks.py). With the calibrated transport_factor 0.1 used before, the flood eroded only 10 m3 per metre. At the mouth the flood builds a gravel fan delta, 0.85 m thick at 2.0 km (58 % 64 mm, 31 % 8 mm and 10 % 1 mm), 1.5 m at 2.1 km (80 % 64 mm), 2.1 m at 2.2 km (all 64 mm) and 3.6 m at its front at 2.35 km (71 % 8 mm and 29 % 1 mm), with sand (1 mm, 82 %) beyond it, 0.4 m at 2.4 km thinning to 0.07 m at 2.7 km: a fan delta fining outward from 2.2 km.'),
        cellside=cs,
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves={},
        toml=_sed([64.0, 8.0, 1.0, 0.125], [0.2, 0.3, 0.3, 0.2]) +
        _time(1, 2, 0) +
        '[highEnergyEvents]\n'
        '[[highEnergyEvents.flood]]\n'
        'times = [0.5]  # ka\n'
        'x = 112.5  # m, where the flood enters the grid\n'
        f'y = {y[ny // 2]:g}\n'
        'peak_discharge = 5340.0  # m3/s\n'
        'duration = 2.0  # hours\n'
        'transport = "engelund_hansen"  # capacity from the Engelund and '
        'Hansen (1967) total load (no factor)\n'
        'grain_size = 0  # mm (0: the median of the bed at the entry)\n'
        'keep_slope = true  # no pits cut by the flood\n'
        'plume_length = 2000.0  # m\n'
        'channel_width = 66.0  # m\n'
        'roughness = 0.05  # Manning n\n')


@example
def storm_washover_reworking():
    z = _beach(nx=140)  # 1.4 km: the shore moves 600 m inland
    return dict(
        title='Storm washover sheets reworked by a rising sea',
        process='storm surges every 2 ka ([highEnergyEvents], 2 m above '
                'sea level at the shore, Froude 0.6, 300 m inland) take '
                '0.02 m from the shoreface down to 5 m and lay thin sand '
                'sheets on the coastal plain while sea level rises 0.1 m/ka; '
                'as the shore moves landward the older sheets drown and the '
                'later surges erode them again from the shoreface',
        analog='washover sheets of transgressive barrier coasts (Donnelly et '
               'al. 2006) and the preservation question of tsunami and '
               'storm deposits (Szczucinski 2012)',
        check=('The log ends with the high-energy totals: 20 surges took 35000 m3 from the shoreface and laid it all on the land. The shoreline moves from 0.3 to 0.84 km as the sea rises 4 m. Each surge lays 6 to 12 m3 per metre of coast (more as the shoreface grows); of the sheets of the first 20 ka only 16 % is still there at the end, because the rising sea brings them into the shoreface that the later surges erode, while 76 % of the sheets of the last 20 ka is kept; 52 % of all the sand laid is preserved. The last sheet lies 0.84-1.0 km from the west edge and is up to 0.20 m thick.'),
        cellside=10.0,
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves={'sealevel': ([[0, 0], [40, 4]], 'sea level (time ka, m): '
                             'rise of 0.1 m/ka')},
        toml=_sed(HEE_CLASSES, [0.15, 0.4, 0.3, 0.15]) +
        _time(2, 20, 0, 'sealevel') +
        _events(recurrence=2.0, first=1.0, h0=2.0, fr=0.6, reach=300.0,
                depth=5.0, thick=0.02))


ENSEMBLE_65 = """# Ensemble of {D}/run.toml: what sets the thickness and grain size of a
# tsunami sand sheet?
# Run from the repository folder:
#   python -m sedarch --ensemble {D}/ensemble.toml

run = "{D}/run.toml"
output = "{D}/output/ensemble"
method = "morris"  # elementary effects
trajectories = 8  # 8 x (4 + 1) = 40 members
levels = 4
seed = 65
threads = 4

[[parameter]]
key = "highEnergyEvents.froude_number"
min = 0.5
max = 1.5

[[parameter]]
key = "highEnergyEvents.shore_flow_depth"  # m
min = 3
max = 6

[[parameter]]
key = "highEnergyEvents.inundation_distance"  # m
min = 300
max = 700

[[parameter]]
key = "highEnergyEvents.source_thickness"  # m per event
min = 0.006
max = 0.024

[[measure]]
name = "near_sheet_m"  # mean sheet thickness 0-100 m inland
kind = "thickness"
x = [1800, 1900]  # the shore is at 1.8 km

[[measure]]
name = "far_sheet_m"  # mean sheet thickness 300-400 m inland
kind = "thickness"
x = [2100, 2200]

[[measure]]
name = "land_volume_km3"  # sand on the land
kind = "volume"
x = [1800, 2500]

[[measure]]
name = "far_coarse_fraction"  # coarse and medium sand 300-400 m inland
kind = "fraction"
sediments = [1, 2]
x = [2100, 2200]
"""


@example
def tsunami_sensitivity_ensemble():
    e = tsunami_sand_sheet()
    e.update(
        title='Tsunami sand sheet: sensitivity ensemble',
        process='the sand sheets of tsunami_sand_sheet in a Morris ensemble '
                '(40 members) over the Froude number (0.5-1.5), the flow '
                'depth at the shore (3-6 m), the run-up distance (300-700 m) '
                'and the shoreface source (0.006-0.024 m per event)',
        analog='the sensitivity studies of tsunami sediment models (Jaffe '
               'and Gelfenbaum 2007; Tang and Weiss 2015)',
        check=('The members are written to output/ensemble. The sand on the land (land_volume_km3) depends on the shoreface source only (all of it is laid down). The source also sets the sheet thickness, near the shore (mu* 0.48 m over its whole range, against 0.07 for the flow depth and the Froude number and 0.04 for the run-up distance) and 300-400 m inland (0.047, then the run-up distance 0.034 and the flow depth 0.028). The share of coarse and medium sand 300-400 m inland is set by the Froude number (0.20) and the flow depth at the shore (0.20), much less by the run-up distance (0.05): deeper and faster flows carry the coarse grains further inland, so in this model the grain size of the distal sheet, not its thickness, records the flow.'),
        files={},
        ensemble=ENSEMBLE_65)
    return e


# Kalpakkam transect, Srinivasalu et al. (2007) Fig. 3I: ground elevation
# (m above mean sea level) every 10 m from the mean water line (0 m) to
# 700 m inland, digitised from the figure
KALPAKKAM_GROUND = [
    2.05, 1.89, 2.05, 2.47, 2.89, 3.11, 3.16, 3.16, 3.16, 3.16, 3.05, 3.00,
    2.95, 2.89, 2.79, 2.68, 2.53, 2.26, 2.11, 2.00, 2.00, 2.21, 2.26, 2.26,
    2.37, 2.37, 2.37, 2.53, 2.58, 2.63, 2.63, 2.63, 2.63, 2.68, 2.68, 2.74,
    2.74, 2.74, 2.84, 2.89, 2.95, 3.16, 3.53, 3.89, 4.05, 3.89, 3.58, 3.26,
    3.16, 2.95, 2.79, 2.53, 2.21, 2.26, 3.11, 3.47, 3.68, 3.84, 3.95, 4.00,
    3.95, 3.84, 4.00, 4.26, 4.63, 4.89, 5.11, 5.00, 4.79, 4.58, 4.37]


@example
def kalpakkam_tsunami_sheet():
    cs, shore, ny = 5.0, 1800.0, 10
    nx = int((shore + 700.0) / cs)
    x = (np.arange(nx) + 0.5) * cs
    ground = np.interp(x - shore, np.arange(71) * 10.0, KALPAKKAM_GROUND)
    z = np.where(x < shore, (x - shore) / 60.0, ground)
    z = np.repeat(z[:, None], ny, axis=1)
    return dict(
        title='Tsunami sand sheet on a measured coastal profile (Kalpakkam)',
        process='three tsunami waves ([highEnergyEvents], one each at 0.5, '
                '1.5 and 2.5 ka) each take sand from the shoreface down to '
                '30 m and spread it over the measured Kalpakkam profile '
                '(5 m cells) under a water surface falling from 5.5 m above '
                'sea level at the shore to 4.2 m at the run-up limit 420 m '
                'inland, Froude 0.9; every grain class settles along the '
                'way at its own rate',
        analog='the 2004 Indian Ocean tsunami deposit on the Kalpakkam '
               'transect, Tamil Nadu (Srinivasalu et al. 2007): inundation '
               '420 m, run-up 4.2 m, sheet up to 36 cm thick 50 m from the '
               'mean water line, thinning landward and ending near the '
               'inundation limit, mean grain size fining landward from 1.1 '
               'to 2.1 phi, two normally graded units from three waves',
        check=('The log ends with the high-energy totals: 3 events took 3240 m3 from the shoreface (0.012 m each, as in tsunami_sand_sheet) and laid all of it on land. The ground is the Kalpakkam transect of Srinivasalu et al. (2007, Fig. 3I), digitised every 10 m (KALPAKKAM_GROUND in make_examples.py); the shoreface (1:60), the source (to 30 m deep, 0.012 m per wave) and the grain mix are those of tsunami_sand_sheet, not measured here. The run-up distance (420 m) and height (4.2 m) are published; the water level at the shore was not measured on this transect and is fitted to the measured thickness: 5.0, 5.25, 5.5, 5.75 and 6.0 m give root-mean-square misfits of 4.2, 2.7, 1.9, 1.8 and 2.2 cm at 50, 100, 200, 300 and 400 m (the coast had water levels of 4 to 11 m). With 5.5 m the flow is 3.3 m deep and 5.1 m/s at the shore, 2.0 m and 4.0 m/s at 50 and 100 m, 2.7 m and 4.7 m/s in the low at 200 m, 1.2 m and 3.1 m/s at 400 m, and reaches 418 m. The three sheets together are 37.6, 23.8, 11.8, 5.7 and 1.9 cm thick at 50, 100, 200, 300 and 400 m against 36, 28, 12, 6 and 2 cm measured (Fig. 3J), and end at 418 m (measured about 430 m). The mean grain size fines landward from 1.2 phi (0.43 mm) near the shore to 1.8 phi (0.29 mm) at 200 m and 2.3 phi (0.20 mm) at 400 m, against 1.1 phi at 25 m, 1.4-1.5 phi at 40-50 m, 1.9 phi at 200 m and 2.1 phi at 440 m measured (read from Fig. 3K; the text of the paper gives 1.1-1.6 phi for this transect, so the values beyond 50 m are uncertain). The model differs near the shore: it lays 34-42 cm in the first 30 m, where the tsunami eroded the beach and berm and the measured sheet begins only about 25 m inland, so it holds 65 m3 of sand per metre of coast against about 54 m3 measured.'),
        cellside=cs,
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves={},
        toml=_sed(HEE_CLASSES, [0.15, 0.4, 0.3, 0.15]) +
        _time(1, 3, 0) + _events(times=[0.5, 1.5, 2.5], h0=5.5, reach=420.0,
                                 depth=30.0, thick=0.012, runup=4.2))



# ------------------------------------------------ landform climate (67)
#
# Own grid: 100 x 40 nodes, 1 km cells (100 x 40 km), so that the moist
# airflow of the orographic rain has room upwind and downwind of the range


@example
def orographic_rain_shadow():
    nx, ny, cs = 100, 40, 1000.0
    x = (np.arange(nx) + 0.5) * cs / 1000.0
    xk = x[:, None] * np.ones((1, ny))
    z = np.interp(xk, [0, 6, 10, 50, 90, 94, 100],
                  [-60, -10, 0, 400, 0, -10, -60])
    n = np.random.default_rng(67).normal(0.0, 1.0, (nx, ny))
    for _ in range(8):
        n = 0.2 * (n + np.roll(n, 1, 0) + np.roll(n, -1, 0) +
                   np.roll(n, 1, 1) + np.roll(n, -1, 1))
    z = z + 3.0 * n / np.abs(n).max()
    up = np.clip(1.0 - np.abs(xk - 50.0) / 38.0, 0, 1)  # range, crest 50 km
    return dict(
        title='Orographic rain shadow: a rising range under a moist west '
              'wind',
        process='a north-south range rises (up to 1 m/ka at the crest) '
                'between two coasts under a steady moist wind from the '
                'west; [landformDynamics.orographic] works out the rain in '
                'every sub-step from the surface with the linear model of '
                'Smith and Barstad (2004), with the atmosphere of their '
                'worked example, and adds it, for the tenth of the time '
                'the wind blows, to a background rain of 0.5 m/a; the '
                'rivers cut both flanks and carry the load to the two '
                'shelves',
        analog='mid-latitude ranges across moist westerlies with a wet '
               'windward and a dry lee flank, such as the Olympic '
               'Mountains, the case of Smith and Barstad (2004); '
               'rain-shadow ranges in landscape models (Roe et al. 2003)',
        check=("The log lists the orographic settings and ends with the landform-dynamics totals: the rivers erode 19.4 km3 and bring 17.9 km3 to the sea, and 5.0 km3 leaves over the open edges. check_examples.py adds the rain report and rain.png (surface and rain along the west-east profile). The rain peaks 10 km windward of the crest (2.78 m/a at x 40.5 km at the end; Smith and Barstad's Fig. 3b puts the peak of a 40 km wide ridge 11 km windward of the top), not on the crest: the forced ascent is felt upwind of the slope and the condensed water drifts downwind for some 15 km (wind 15 m/s times 1000 s). The peak grows with the range, from 2.01 to 2.78 m/a, as the model is linear in the height. Descent on the lee evaporates the cloud: from 12 km east of the crest (x 62.5 km) to the east coast the rain is 0, the 0.5 m/a background included, as on the dry north-east lee of the Olympic Mountains in the paper. Upwind of the range, over the western shelf, the rain is above the background (0.78 m/a at the west edge). The mean rain on the land is 1.98 m/a west of the crest and 0.37 m/a east of it, so the rivers erode 12.3 km3 from the windward flank and 7.1 km3 from the lee, and the western shelf gets 8.6 km3 of the deposit against 5.9 km3 in the east. The crest rises from 395 to 591 m (uplift 200 m in 200 ka) and stays at x 50.5 km: the divide does not move in this time. LD_RAIN maps the rain of each step and LD_DISCHARGE the drainage (up to 21 m3/s at the coast)."),
        cellside=cs,
        maps={'bathymetry': ('BATHYMETRY', z),
              'uplift': ('TECTONICS', up)},
        curves={},
        toml=_sed(CLASTIC, [0.1, 0.5, 0.4]) +
        _time(4, 50, 0) +
        '[[tectonics]]\nfactor = 1  # m/ka x map: uplift of the range\n'
        'map = "{D}/maps/uplift.grid"\n' +
        '[landformDynamics]\nedge = "extrapolate"\n'
        'rain = 0.5  # m/a, background\nsubsteps = 2\n'
        '[landformDynamics.orographic]  # Smith and Barstad (2004)\n'
        'wind_speed = 15  # m/s\n'
        'wind_azimuth = 270  # wind from the west\n'
        'buoyancy_frequency = 0.005  # 1/s, moist\n'
        'moisture_scale_height = 2500  # m\n'
        'condensation_time = 1000  # s\nfallout_time = 1000  # s\n'
        'uplift_sensitivity = 0.0083  # kg/m3\n'
        'wet_share = 0.1  # share of the time the moist wind blows\n'
        '[landformDynamics.rivers]\nerodibility = 5e-7\n'
        'floodplain_slope = 0.001\nfloodplain_share = 0.2\n'
        'lake_fill_limit = 5  # m\n'
        '[landformDynamics.offshore]\npasses = 5\npass_share = 0.4\n'
        'spreading_diffusivity = 5000  # m2/ka\n'
        '[landformDynamics.creep]\nland_diffusivity = 10  # m2/ka\n'
        'seafloor_diffusivity = 50  # m2/ka\n')



# ------------------------------------------- erosion laws (68-75)
#
# The same uplifting block (40 x 30 km, 1 km cells), its rim held at base
# level, 5 Ma of uplift at 1 m/ka in steps of 10 ka, under each river erosion law
# of [landformDynamics.rivers]. Parameters of Gasparini et al. (2007):
# U = 1e-3 m/a (an active range; theirs 1e-4), Kc = 5e-5 /a, a = 1.5, b = 1 (their Fig. 1-4), K = 5e-3
# 1/m (generalized abrasion, Fig. 3) and 1e-2 m^-0.5 (saltation, Fig. 1),
# W = (P A)^1/2, creep 1 m2/a (kd of Fig. 3)

LAW_RIVERS = {  # the river keys of each law
    'detachment': 'erodibility = 1e-4\narea_exponent = 0.5\n'
                  'slope_exponent = 1\n',
    'capacity': 'law = "capacity"\n',
    'linear_decline': 'law = "linear_decline"\nerodibility = 1e-4\n'
                      'area_exponent = 0.5\nslope_exponent = 1\n',
    'parabolic': 'law = "parabolic"\nerodibility = 1e-4\n'
                 'area_exponent = 0.5\nslope_exponent = 1\n',
    'abrasion': 'law = "abrasion"\nerodibility = 5e-3  # 1/m\n'
                'area_exponent = 0\nslope_exponent = 0\n',
    'cover': 'law = "cover"\nerodibility = 5e-3  # 1/m\n'
             'area_exponent = 0\nslope_exponent = 0\n',
    'saltation': 'law = "saltation"\nerodibility = 1e-2  # m^-0.5\n',
}
LAW_TEXT = {
    'detachment': ('Detachment-limited stream power',
                   'E = K (P A)^m S^n, the load plays no part (law '
                   '"detachment", the default; K = 1e-4, m = 1/2, n = 1)',
                   'detachment-limited bedrock rivers (Howard and Kerby '
                   '1983; Whipple and Tucker 1999)'),
    'capacity': ('Transport-limited rivers',
                 'the rivers carry their capacity Qc = Kc (P A)^1.5 S and '
                 'erode or lay down toward it (law "capacity", Whipple and '
                 'Tucker 2002 eq. 4-5)',
                 'transport-limited, alluvial and gravel-bed mountain '
                 'rivers (Willgoose et al. 1991; Whipple and Tucker 2002)'),
    'linear_decline': ('Linear decline of incision with the load',
                       'E = K (P A)^m S^n (1 - Qs/Qc): the load spends the '
                       'stream\'s power (law "linear_decline", the '
                       'undercapacity model; Whipple and Tucker 2002 '
                       'eq. 11)',
                       'the undercapacity model of Beaumont et al. (1992) '
                       'and Kooi and Beaumont (1994)'),
    'parabolic': ('Tools and cover, parabolic',
                  'E = K (P A)^m S^n (1 - 4 (Qs/Qc - 1/2)^2): the load is '
                  'both the tools and the cover, most incision at half '
                  'the capacity (law "parabolic", Whipple and Tucker 2002 '
                  'eq. 13)',
                  'the tools-and-cover effect of Sklar and Dietrich '
                  '(1998) in its parabolic form'),
    'abrasion': ('Abrasion by the bed load',
                 'E = K Qs/W (1 - Qs/Qc): wear by the bed load in a '
                 'channel W = (P A)^1/2 wide, the linear cover of Sklar '
                 'and Dietrich (law "abrasion", the generalized abrasion '
                 'model of Gasparini et al. 2007 eq. 27, after Parker '
                 '2004)',
                 'abrasion of bedrock channels by saltating bed load '
                 '(Sklar and Dietrich 2004; Gasparini et al. 2007 Fig. '
                 '3-4)'),
    'cover': ('Exponential bed cover',
              'E = K Qs/W exp(-Qs/Qc): the bare share of the bed falls '
              'exponentially with the load (law "cover", Turowski et al. '
              '2007 eq. 14), the same K as example 72',
              'the cover effect of Turowski et al. (2007), fitted to the '
              'erosion-mill data of Sklar and Dietrich (2001)'),
    'saltation': ('Saltation-abrasion',
                  'E = K Qs/W (1 - Qs/Qc) (P A)^-1/4 S^-1/2: wear by '
                  'saltating grains whose hops lengthen with the shear '
                  'stress (law "saltation", Gasparini et al. 2007 eq. 20, '
                  'from Sklar and Dietrich 2004)',
                  'the saltation-abrasion model of Sklar and Dietrich '
                  '(2004) as cast by Gasparini et al. (2007, Fig. 1)'),
}
LAW_CHECK = {
    'rock_units': ('The log lists the two units and the active layer and ends with the landform-dynamics totals: the rivers erode 5280 km3, creep moves 94 km3 and 5288 km3 leaves over the rim. BEDROCK_UNIT_MAP shows the rock at the surface: the mudstone until 1.02 Ma, the sandstone from 1.03 Ma (all of the block from 1.05 Ma) to 2.52 Ma, then the basement (all of it from 2.67 Ma); the flat units come out over the whole block within some 30-140 ka, as the relief is small against their thickness. The relief follows the rock: a mean of 17 m (at most 27 m) on the weak mudstone, 92 m (202 m) on the hard sandstone and 31 m (59 m) on the basement, each within 5 % of its last value less than 0.2 Ma after the rock comes out. check_examples.py prints, for the last step of each unit, the channel slope against the steady slope U/(f K) (P A)^-1/2 of its factor f: 1.01 on the mudstone, 1.03 on the sandstone and 1.03 on the basement, so at the same drainage area the channels are four times as steep on the sandstone as on the basement, as the law asks; without creep the slope is the steady one to 0.1 % on all three. Creep keeps a thin veneer of debris on the bed; a step cuts it first and then the rock with its own factor for the time left, so the hard rock is not hidden by its debris: active layers of 0, 0.5, 2 and 10 m give 1.02 to 1.04 on the sandstone. The rest of the report is as in examples 68-74, for the end (basement).'),
    'detachment': ('The log ends with the landform-dynamics totals: the rivers erode 5283 km3, creep moves 56 km3 and 5288 km3 leaves over the rim, the uplift of the block. check_examples.py prints the relief, the lowering against the uplift over the last 10 steps, the concavity of the channels and their slope against the steady-state slope of the law with the load Qs = U A (S = U/K (P A)^-1/2, the slope at which the law erodes as fast as the block rises), and draws law.png (the surface and the slope-area plot with that curve). The block reaches a steady state: it lowers as fast as it rises (ratio 1.000), stands at most 60 m high (mean 31 m) and the channels have the slope of the law (median ratio 1.01 for 2-9 cells of drainage, 1.03 for 10-39 cells and 1.04 above) with a concavity of 0.41 (the law: 0.5; creep rounds the heads). The load plays no part, so this is the reference for examples 69-74.'),
    'capacity': ('The rivers erode 5255 km3 and creep moves 110 km3; 5265 km3 leaves over the rim. check_examples.py prints the relief, the lowering against the uplift over the last 10 steps, the concavity of the channels and their slope against the steady-state slope of the law with the load Qs = U A (the transport slope S = U A/(Kc (P A)^1.5), Whipple and Tucker 2002), and draws law.png (the surface and the slope-area plot with that curve). The block is in a steady state (ratio 1.000), at most 107 m high (mean 52 m): the channels carry exactly the load of the uplift at their capacity (median slope ratio 1.00, 1.01 and 1.01 over the three ranges of drainage area). The concavity, 0.43, is that of the transport slope, which falls as A^-1/2 like the detachment slope of example 68, so the two laws cannot be told apart from steady-state slopes alone (Whipple and Tucker 2002), only from the height: the transport-limited block stands higher (mean 52 m against 31 m).'),
    'linear_decline': ("The rivers erode 5246 km3 and creep moves 108 km3; 5256 km3 leaves over the rim. check_examples.py prints the relief, the lowering against the uplift over the last 10 steps, the concavity of the channels and their slope against the steady-state slope of the law with the load Qs = U A (the sum of the detachment and the transport slopes, Whipple and Tucker 2002 eq. 14), and draws law.png (the surface and the slope-area plot with that curve). The block is in a steady state (ratio 1.000), at most 135 m high (mean 61 m), higher than both end members (68 and 69) because the slopes add: the load uses up part of the stream's power. The channels have the slope of eq. 14 (median ratios 0.99, 1.00 and 1.01), with a concavity of 0.43."),
    'parabolic': ('The rivers erode 5113 km3 and creep moves 1522 km3, 14 times as much as in example 70; 5174 km3 leaves over the rim. check_examples.py prints the relief, the lowering against the uplift over the last 10 steps, the concavity of the channels and their slope against the steady-state slope of the law with the load Qs = U A (Whipple and Tucker 2002 eq. 16), and draws law.png (the surface and the slope-area plot with that curve). The block lowers nearly as fast as it rises (ratio 0.997) but stands more than twice as high as example 70: at most 363 m (mean 139 m against 61 m). With no load the law does not cut, so the channel heads, which get their load only from creep, rise until the creep slopes deliver it; the hills are high and the valley floors low. Below the heads the channels have the slope of eq. 16 (median ratios 1.12 for 10-39 cells and 1.03 above; 1.46 at 2-9 cells, near the heads), with a concavity of 0.34.'),
    'abrasion': ('The rivers erode 5112 km3 and creep moves 1468 km3; 5179 km3 leaves over the rim. check_examples.py prints the relief, the lowering against the uplift over the last 10 steps, the concavity of the channels and their slope against the steady-state slope of the law with the load Qs = U A (Gasparini et al. 2007 eq. 30), and draws law.png (the surface and the slope-area plot with that curve). As in example 71 the law needs tools: the heads rise until creep feeds them (at most 423 m, mean 134 m) and the block lowers as fast as it rises (ratio 1.001). The channels have the slope of eq. 30 (median ratios 1.09 for 10-39 cells and 1.10 above, 1.52 at 2-9 cells), only a little above the transport slope, as the wear by the load is strong for K = 5e-3 1/m; the concavity is 0.39.'),
    'cover': ('The rivers erode 5112 km3 and creep moves 1473 km3; 5176 km3 leaves over the rim. check_examples.py prints the relief, the lowering against the uplift over the last 10 steps, the concavity of the channels and their slope against the steady-state slope of the law with the load Qs = U A (K Qs/W exp(-Qs/Qc) = U, Turowski et al. 2007; not below the transport slope, where the bed is all covered), and draws law.png (the surface and the slope-area plot with that curve). With the K of example 72 the exponential cover allows a lower slope than the linear one, but with this K the root lies below the transport slope, so the channels sit just above it (median ratios 1.09 for 10-39 cells, 1.15 above, 1.88 at 2-9 cells). Relief and creep are as in example 72 (at most 406 m, mean 136 m; ratio 0.997): at the scale of these cells the two cover forms differ little.'),
    'saltation': ('The rivers erode 4135 km3 and creep moves 2649 km3; 4475 km3 leaves over the rim, less than the uplift of 5320 km3: the block is still rising. check_examples.py prints the relief, the lowering against the uplift over the last 10 steps, the concavity of the channels and their slope against the steady-state slope of the law with the load Qs = U A (Gasparini et al. 2007 eq. 20), and draws law.png (the surface and the slope-area plot with that curve). The erosion rate of saltation-abrasion peaks at one slope: steeper channels make longer hops and fewer impacts. Below about 3 km2 of drainage even that peak erodes less than the uplift (0.86 U at 2 km2), so no steady state exists there (Gasparini et al. 2007): 177 of the 304 nodes with 2-9 cells of drainage have none, and the heads rise to 2356 m (mean 795 m), about six times the relief of examples 71-73, held only by creep. Lower down the channels are near the steady slope (median ratios 1.53 for 10-39 cells and 1.34 above), with a concavity of 0.55. The log reports 33 of the 500 sub-steps whose heights did not settle in 500 passes.'),
}


def _law_block(law, units=''):
    nx, ny, cs = 40, 30, 1000.0
    n = np.random.default_rng(68).normal(0.0, 1.0, (nx, ny))
    for _ in range(2):
        n = 0.2 * (n + np.roll(n, 1, 0) + np.roll(n, -1, 0) +
                   np.roll(n, 1, 1) + np.roll(n, -1, 1))
    up = np.ones((nx, ny))
    up[0, :] = up[-1, :] = up[:, 0] = up[:, -1] = 0.0  # the rim stays
    z = up * (1.0 + n / np.abs(n).max())  # 0 to 2 m of relief
    title, how, analog = LAW_TEXT[law]
    keys = LAW_RIVERS[law]
    if law != 'detachment':
        keys += ('capacity_coefficient = 5e-5  # Kc, /a\n'
                 'capacity_area_exponent = 1.5\n'
                 'capacity_slope_exponent = 1\n')
    if law in ('abrasion', 'cover', 'saltation'):
        keys += 'width_coefficient = 1  # W = (P A)^1/2, m\nwidth_exponent = 0.5\n'
    return dict(
        title=f'Erosion law: {title[0].lower()}{title[1:]}',
        process='a block 40 x 30 km, nearly flat at first, rises at '
                '1 m/ka for 5 Ma; its rim is held at base level and '
                'water and load leave over it; ' + how +
                '; creep (1 m2/a) moves the ground down the hillslopes, '
                'and the rivers take it up',
        analog=analog,
        check=LAW_CHECK.get(law, 'See check_examples.py.'),
        cellside=cs,
        maps={'bathymetry': ('BATHYMETRY', z),
              'uplift': ('TECTONICS', up)},
        curves={},
        toml=_sed(CLASTIC, [0.1, 0.5, 0.4]) +
        _time(10, 500, -100) +
        '[[tectonics]]\nfactor = 1  # m/ka x map: uplift of the block\n'
        'map = "{D}/maps/uplift.grid"\n' + units +
        '[landformDynamics]\nedge = "fixed"\nrain = 1  # m/a\n'
        '[landformDynamics.rivers]\n' + keys +
        '[landformDynamics.creep]\nland_diffusivity = 1000  # m2/ka\n')


@example
def law_detachment_block():
    return _law_block('detachment')


@example
def law_capacity_block():
    return _law_block('capacity')


@example
def law_linear_decline_block():
    return _law_block('linear_decline')


@example
def law_parabolic_block():
    return _law_block('parabolic')


@example
def law_abrasion_block():
    return _law_block('abrasion')


@example
def law_cover_block():
    return _law_block('cover')


@example
def law_saltation_block():
    return _law_block('saltation')


@example
def law_rock_units_block():
    e = _law_block('detachment', units=(
        _bedrock_unit('-1000  # m, flat', 3.0, [0, 0.1, 0.9],
                      'mudstone: weak') +
        _bedrock_unit('-2500', 0.25, [0.1, 0.8, 0.1], 'sandstone: hard')))
    e['toml'] = e['toml'].replace(
        'x [stream_power] erodibility', 'x the rivers\' erodibility').replace(
        'slope_exponent = 1\n', 'slope_exponent = 1\n'
        'sediment_erodibility = 1  # x erodibility, deposits\n'
        'active_layer = 2  # m: the rock shows through thinner deposits\n')
    e.update(
        title='Erosion law: rock units under an uplifting block',
        process='the block of example 68 (detachment-limited rivers) rises '
                'at 1 m/ka for 5 Ma through flat-lying rock: 1000 m of '
                'weak mudstone (3 x the erodibility, shedding mud) over '
                '1500 m of hard sandstone (0.25 x, shedding sand) over the '
                'basement (1 x), set by [[bedrock_unit]]; the rivers cut '
                'each unit in turn as the rock rises through the surface; '
                'creep spreads a thin veneer of debris, through which the '
                'rock shows over an active layer of 2 m',
        analog='uplifting ranges whose relief follows the rock type, hard '
               'units standing higher (Hack 1957; Duvall et al. 2004 for '
               'the steepness of channels on hard and weak rock)',
        check=LAW_CHECK.get('rock_units', 'See check_examples.py.'))
    return e


# ---- slopes and gravity flows (76-77) ----------------------------------
# 76: a ridge 1 km x 600 m at 10 m cells between channels held at base
# level (the rim) rises at 0.15 m/ka (the soil flux of Roering et al.
# 1999, Fig. 2: 0.075 mm/a x rho_r/rho_s 2) for 3 Ma; creep only, K 3.2
# m2/ka and Sc 1.25 (their calibration, Oregon Coast Range).
# 77: a mountain front (1 m/ka) shedding its load over a narrow shelf cut
# by a canyon onto a slope (0.07) and a basin floor (0.002); rain 0.5 m/a;
# the river load plunges at 1 kg/m3 (convective settling, Parsons et al.
# 2001) and runs to the foot of the slope (bypass 0.01); [slope_failure]
# with critical angles of 30, 20 and 8 degrees.


def _smooth_noise(seed, nx, ny, passes=2):
    n = np.random.default_rng(seed).normal(0.0, 1.0, (nx, ny))
    for _ in range(passes):
        n = 0.2 * (n + np.roll(n, 1, 0) + np.roll(n, -1, 0) +
                   np.roll(n, 1, 1) + np.roll(n, -1, 1))
    return n / np.abs(n).max()


@example
def nonlinear_creep_ridge():
    nx, ny, cs = 100, 60, 10.0
    up = np.ones((nx, ny))
    up[0, :] = up[-1, :] = up[:, 0] = up[:, -1] = 0.0
    z = up * (0.25 + 0.25 * _smooth_noise(76, nx, ny))  # 0 to 0.5 m
    return dict(
        title='Non-linear creep on a ridge',
        process='a ridge 1 km x 600 m (10 m cells), nearly flat at first, '
                'rises at 0.15 m/ka for 3 Ma between channels that hold '
                'its rim at base level and take the ground away; the '
                'rivers are off, and the ground creeps down the '
                'hillslopes with the non-linear law of Roering et al. '
                '(1999), q = K S / (1 - (S/Sc)^2), K 3.2 m2/ka and Sc 1.25 '
                '(their calibration for the Oregon Coast Range): the flux '
                'grows without bound as the slope nears Sc, so hillslopes '
                'are convex near the divides and planar below, never '
                'steeper than Sc',
        analog='soil-mantled hillslopes of the Oregon Coast Range, convex '
               'at the divides and planar below (Roering et al. 1999)',
        check=SLOPE_CHECK.get('creep', 'See check_examples.py.'),
        cellside=cs,
        maps={'bathymetry': ('BATHYMETRY', z),
              'uplift': ('TECTONICS', up)},
        curves={},
        toml=_sed(CLASTIC, [0.1, 0.5, 0.4]) +
        _time(10, 300, -100) +
        '[[tectonics]]\nfactor = 0.15  # m/ka x map: uplift of the block\n'
        'map = "{D}/maps/uplift.grid"\n'
        '[landformDynamics]\nedge = "fixed"\nrain = 1  # m/a\n'
        '[landformDynamics.rivers]\nerodibility = 0  # creep only\n'
        '[landformDynamics.creep]\n'
        'land_diffusivity = 3.2  # m2/ka, K (Roering et al. 1999)\n'
        'limit_slope = 1.25  # Sc\n')


@example
def canyon_fed_slope_apron():
    nx, ny, cs = 80, 50, 1000.0
    i = np.arange(nx)[:, None] * np.ones((1, ny))
    j = np.ones((nx, 1)) * np.arange(ny)[None, :]
    noise = _smooth_noise(77, nx, ny)
    z = np.where(i < 20, 10.0 + 0.5 * (19 - i) + 2.0 * noise,
        np.where(i < 24, -20.0 * (i - 19),
        np.where(i < 44, -100.0 - 70.0 * (i - 24),
                 -1500.0 - 2.0 * (i - 44)))) + np.where(i >= 20, noise, 0.0)
    canyon = (i >= 20) & (i <= 24) & (np.abs(j - 25) < 3)
    z = np.where(canyon, z - 60.0 * (1.0 - np.abs(j - 25) / 3.0), z)
    up = np.where(i < 18, 1.0, np.where(i < 20, 0.5, 0.0))
    return dict(
        title='Canyon-fed slope apron',
        process='a mountain front rising at 1 m/ka sheds its load over a '
                '4 km shelf cut by a canyon onto a slope of 0.07 and a '
                'basin floor; where the river load is denser than 1 kg/m3 '
                'the river plunges (a hyperpycnal flow) and the load runs '
                'down the sea floor to the foot of the slope (bypass slope '
                '0.01) before it spreads; the slope can fail where it is too '
                'steep ([slope_failure]); 1 Ma in 10 ka steps of 128 parts',
        analog='hyperpycnal flows and slope aprons fed by small mountainous '
               'rivers (Mulder and Syvitski 1995; Mulder et al. 2003)',
        check=SLOPE_CHECK.get('apron', 'See check_examples.py.'),
        cellside=cs,
        maps={'bathymetry': ('BATHYMETRY', z),
              'uplift': ('TECTONICS', up)},
        curves={},
        toml=_sed(CLASTIC, [0.1, 0.5, 0.4]) +
        _time(10, 100, 0) +
        '[[tectonics]]\nfactor = 1  # m/ka x map: uplift of the front\n'
        'map = "{D}/maps/uplift.grid"\n'
        '[landformDynamics]\nedge = "closed"\nrain = 0.5  # m/a\n'
        'substeps = 128  # per step: each lays its plunging load in one '
        'place\n'
        '[landformDynamics.rivers]\nerodibility = 1e-5\n'
        'area_exponent = 0.5\nslope_exponent = 1\n'
        '[landformDynamics.offshore]\npasses = 5\npass_share = 0.4\n'
        'spreading_diffusivity = 500  # m2/ka\n'
        'plunging_concentration = 1  # kg/m3 (Parsons et al. 2001)\n'
        'load_density = 1600  # kg/m3\n'
        'bypass_slope = 0.01  # the load runs on over steeper sea floor\n'
        '[landformDynamics.creep]\nland_diffusivity = 1000  # m2/ka\n'
        'seafloor_diffusivity = 20  # m2/ka\n'
        '[slope_failure]\n'
        'critical_angle = [30, 20, 8]  # degrees: gravel, sand, mud\n'
        'runout_angle = 2  # degrees: debris flows stop on gentler ground\n'
        'fine_diameter = 0.05  # mm: finer grains run on as turbidity '
        'currents\nturbidite_angle = 0.3  # degrees: where they stop\n')


# Producer communities of the Lower Aptian Mola de Xert platform (Bitzer
# and Salas 2001, Table 2; rates per year x 1000 = per ka): orbitolines
# and green algae, corals, rudists and green algae
XERT = [0.004, 1.0, 0.6, 0.5, 0.01]  # clay, orbitoline, coral and rudist
#                                       grains, lime mud (mm)


def _producer(name, sed, rate, zmax, prod, mud, mud_harm=0.0, harm=None):
    return (f'[[paleoEnvironment.producer]]\nname = "{name}"\n'
            f'sediment = {sed}\ngrowth_rate = {rate:g}  # 1/ka\n'
            f'crowding = {rate:g}  # 1/ka\nproduction = {prod:g}  # m/ka\n'
            f'mud_production = {mud:g}  # m/ka\n' +
            (f'mud_harm = {mud_harm:g}  # 1/m\n' if mud_harm else '') +
            (f'suspended_harm = [{", ".join(f"{v:g}" for v in harm)}]  '
             '# 1/ka per kg/m3 of each sediment in suspension\n'
             if harm else '') +
            'seed = 0.001\ninitial = 1e-6\n'
            f'depth = [0, 0, 0, {zmax:g}]  # m: growth falls linearly to '
            f'{zmax:g} m\n')


def _effect(name, by, rate):
    return (f'[[paleoEnvironment.interaction]]\nproducer = "{name}"\n'
            f'by = "{by}"\nrate = {rate:g}  # 1/ka\n')


@example
def producer_community_ramp():
    # Ramp from 2 m of water at the west edge to 75 m at the east edge,
    # subsiding 0.1 m/ka, with a steady rain of clay (1.7 cm/ka)
    z = profile([0, 16], [-2, -75]) + noise(0.3, 78, 6)
    return dict(
        title='Producer community ramp: orbitolines, corals and rudists',
        process='three producer communities with the published parameters '
                'of the Mola de Xert platform (Bitzer and Salas 2001, Table '
                '2) settle a ramp from 2 to 75 m of water that subsides '
                '0.1 m/ka for 600 ka under a constant sea level, with a '
                'steady clay rain of 1.7 cm/ka ([pelagic], none at the sea '
                'surface, all below 1 m). Each community grows logistically '
                'with a growth rate that falls linearly with depth to 55 m '
                '(orbitolines and green algae, 1 m/ka of grains and 0.2 m/ka '
                'of lime mud at full population), 25 m (corals, 5 and 0.2 '
                'm/ka, harmed by lime mud) and 15 m (rudists and green '
                'algae, 3 and 6 m/ka); corals and rudists crowd out the '
                'orbitolines and rudists the corals ([paleoEnvironment])',
        analog='Lower Aptian Mola de Xert carbonate platform, Maestrat '
               'Basin, Iberian Chain (Bitzer and Salas 2001; Salas and '
               'Martin-Closas 1991): basinal marls, an orbitoline and '
               'green-algae lime-mud ramp, a 5-10 m coral boundstone and '
               'rudist floatstones with much lime mud',
        check=('The producers fill the ramp to sea level wherever it '
               'started above about 52 m (67 % of the ramp is within 1 m of '
               'sea level after 600 ka); deeper, only the clay rain falls '
               '(10.2 m), so a steep platform margin builds at about 11 km. '
               'Each community is most of the deposit where its published '
               'depth range puts it: orbitolines 36 % at 45-50 m of starting '
               'depth, corals 15 % at 20-25 m, rudists 31 % at 0-5 m; lime '
               'mud is 39-61 % of the carbonate deposit. The deepest '
               'column built by the producers (50.8 m at 10.7 km) is '
               'orbitolines (72.4 m) under rudists with lime mud (37.8 m, '
               'from 300 ka), the order of the Mola de Xert succession; '
               'the coral boundstone is a thin band there and thickens '
               'landward (environment.png). Volumes (km3): orbitolines '
               '1.49, corals 0.78, rudists 2.02, lime mud 4.37, clay 1.12'),
        maps={'bathymetry': ('BATHYMETRY', z),
              'subsidence': ('TECTONICS', np.ones((NX, NY)))},
        curves={},
        toml=_sed(XERT, [1, 0, 0, 0, 0]) + _time(5, 120, 0) +
        '[[tectonics]]\nfactor = -0.1  # m/ka: subsidence\n'
        'map = "{D}/maps/subsidence.grid"\n'
        '[pelagic]\nrate = 0.017  # m/ka of clay (Bitzer and Salas 2001)\n'
        'composition = [1, 0, 0, 0, 0]\nmin_depth = 0  # m\n'
        'full_depth = 1  # m\n'
        '[paleoEnvironment]\nlime_mud_sediment = 5\n' +
        _producer('orbitolines', 2, 20, 55, 1, 0.2) +
        _producer('corals', 3, 10, 25, 5, 0.2, mud_harm=0.1) +
        _producer('rudists', 4, 10, 15, 3, 6) +
        _effect('orbitolines', 'corals', -100) +
        _effect('orbitolines', 'rudists', -500) +
        _effect('corals', 'orbitolines', -1) +
        _effect('corals', 'rudists', -100))


BAY = [0.004, 0.1, 0.5, 1.0, 2.0, 0.01]  # clay, fine sand, medium to
#   coarse sand, ramp grains, reef framework, lime mud (mm)
# Inflow nodes of the 20 x 18 mesh of Gratacos et al. (2009, Table 1):
# (edge, position along it as a fraction, m3/s, t/s of the three clastic
# grades)
BAY_RIVERS = [('east', 9 / 17, 3.5, (0.0042, 0.0018, 0.0015)),
              ('east', 14 / 17, 2.8, (0.0019, 0.0012, 0.00045)),
              ('north', 18 / 19, 2.2, (0.0002, 0.0003, 0.00039)),
              ('north', 16 / 19, 2.0, (0.00018, 0.00028, 0.00036)),
              ('north', 14 / 19, 1.8, (0.00016, 0.00026, 0.00034)),
              ('north', 12 / 19, 1.6, (0.00014, 0.00015, 0.00016))]


BAY_CS = 250.0  # m


def _bay_inflows(clastics=True):
    L, H = (NX - 1) * BAY_CS, (NY - 1) * BAY_CS
    out = ''
    for edge, frac, q, sup in BAY_RIVERS:
        x, y = (L, frac * H) if edge == 'east' else (frac * L, H)
        kg = [1000 * v if clastics else 0 for v in sup] + [0, 0, 0]
        out += (f'[[paleoEnvironment.inflow]]\nx = {x:g}  # m\ny = {y:g}  # m\n'
                f'discharge = {q:g}  # m3/s\nsediment_supply = '
                f'[{", ".join(f"{v:g}" for v in kg)}]  # kg/s\n'
                'salinity = 0\n')
    return out


@example
def river_fed_carbonate_bay():
    # Water deepens from 3 m at the north-east corner, where the rivers
    # come in, to 60 m at the south-west corner; the sea is open over the
    # west edge up to 12/17 of its length and over the south edge up to
    # 6/19 of its length (the open-boundary nodes of the mesh); land closes
    # the rest of those edges. A horst 8 m under water lies along the south.
    # 250 m cells: 40 x 25 km
    d = ((NX - 1 - X / CS) / (NX - 1) + (NY - 1 - Y / CS) / (NY - 1)) / 2
    depth = 3 + 57 * d
    horst = (YK < 2) & (XK > 7.2)  # 5 km wide, from 18 km
    depth = np.where(horst, np.minimum(depth, 8.0), depth)
    z = -depth + noise(0.2, 79, 6)
    z[X[:, 0] / CS > 6 / 19 * (NX - 1) + 0.01, 0] = 2.0  # closed south edge
    z[0, Y[0] / CS > 12 / 17 * (NY - 1) + 0.01] = 2.0  # closed west edge
    return dict(
        title='River-fed carbonate bay: suspended clastics and reefs',
        process='six rivers bring 13.9 m3/s of fresh water with clay, fine '
                'sand and medium to coarse sand into a bay open to the sea '
                'on the south-west; the steady potential flow, the dispersed '
                'and settling suspended load (settling and critical '
                'velocities of each grade) and the salinity are solved each '
                'ka ([paleoEnvironment.water], [[paleoEnvironment.inflow]], '
                '[paleoEnvironment.suspension]). A ramp community (growth '
                'to 55 m) and a reef community (to 30 m) grow where the '
                'suspended load does not kill them (suspended_harm of each '
                'grade), and the lime mud they make is carried and settles '
                'like a fourth grade. Inflows, settling and critical '
                'velocities, dispersivity, mixing and the producer '
                'parameters are those of the Langhian Valles-Penedes '
                'experiment of Gratacos et al. (2009, Table 1) for 20 ka in '
                '1 ka steps at a constant sea level (rates per year x 1000; '
                'the harm of each grade read as per kg/m3, the unit of its '
                'concentrations); the layout follows its open-boundary and '
                'inflow nodes on 40 x 25 km, the depths are schematic',
        analog='Early Langhian (middle Miocene) Valles-Penedes Basin, '
               'Catalan Coastal Ranges (Gratacos et al. 2009; Permanyer '
               '1990): fan deltas prograding from the faulted margin into a '
               'bay whose carbonate ramp and reefs grow on the Garraf horst, '
               'away from the clastic input',
        check=('The flow runs from the six mouths to the open south-west '
               '(fastest 64 m/day at a mouth, median 1.6 m/day in the first '
               'step); the river water brings the salinity below 1 over 89 % '
               'of the bay. '
               'Of the supply 85 % of the clay, 99.4 % of the fine sand and '
               '99.95 % of the coarser sand settle in the bay; the rest '
               'leaves over the open edges, and 94 % of the lime mud '
               'settles. The suspended load falls from 0.41 kg/m3 within '
               '2.5 km of a mouth to 0.02 kg/m3 beyond 20 km, and the '
               'carbonate share of the deposit rises from 14 % to 86 %: '
               'clastic tongues off the mouths, a carbonate ramp elsewhere '
               '(fields.png). The horst far from the mouths fills to sea '
               'level with carbonate only (8.0 m, 82 % reef), as on the '
               'Garraf horst; near the mouths the shallow water favours the '
               'reef community, but its deposit is mostly clastic. 64 % of '
               'the bay is within 1 m of sea level after 20 ka. Volumes '
               '(km3): clay 2.30, fine sand 1.57, coarser sand 1.27, ramp '
               '7.72, reef 2.62, lime mud 4.48'),
        cellside=BAY_CS,
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves={},
        toml=_sed(BAY, [1, 0, 0, 0, 0, 0]) + _time(1, 20, 0) +
        '[paleoEnvironment]\nlime_mud_sediment = 6\n'
        '[paleoEnvironment.salinity]\nopen_sea = 35\n'
        '[paleoEnvironment.water]\nopen_edges = ["west", "south"]\n'
        'mixing = 10.09  # m2/a at the surface (Kaufman et al. 1991)\n'
        'mixing_decay = 0.1  # 1/m\ndispersivity = 950  # m\n'
        '[paleoEnvironment.suspension]\n'
        'settling_velocity = [0.026, 0.049, 0.067, 0, 0, 0.03]  # m/day\n'
        'critical_velocity = [8.25, 20.35, 70.5, 0, 0, 25.25]  # m/day\n'
        'dry_density = 1590  # kg/m3: 2650 kg/m3 grains, porosity 0.4\n'
        'carry_lime_mud = true\n' + _bay_inflows() +
        _producer('ramp', 4, 10, 55, 15, 8, mud_harm=0.01,
                  harm=[60, 90, 110, 0, 0, 30]) +
        _producer('reef', 5, 20, 30, 25, 6, mud_harm=0.02,
                  harm=[90, 110, 210, 0, 0, 40]))


DUNE = [1.0, 0.5, 0.25, 0.125, 0.03]  # granules, coarse, medium and fine
#   sand, coarse silt (mm)
DUNE_CS = 500.0  # m


@example
def deflation_plain_lake():
    # An alluvial plain of loose sand and silt falls from 6 m at the west
    # edge to 1 m at 36 km; a closed lake 10 m deep (its level at 0 m)
    # lies from 40 to 56 km; the plain beyond rises from 1 to 4 m.
    # 500 m cells: 80 x 50 km
    xk = X / 1000.0 * DUNE_CS / CS
    z = np.interp(xk, [0, 36, 40, 44, 52, 56, 60, 80],
                  [6, 1, 0, -10, -10, 0, 1, 4]) + noise(0.2, 80, 6)
    return dict(
        title='Deflation plain and lake: wind-blown sand and loess',
        process='a unimodal west wind of 15 m/s at 10 m blowing 7 % of the '
                'time (drift potential 1021 vector units, as the Peruvian '
                'barchan field, 1034; Kok et al. 2012, Fig. 3.4) moves the '
                'loose sand of an alluvial plain for 10 ka in 0.5 ka steps '
                '([[paleoEnvironment.wind]], [paleoEnvironment.aeolian]). '
                'Each cell carries the saturated sand flux of Kawamura '
                '(1951, C = 2.78) with the fluid threshold of Shao and Lu '
                '(2000) for each grain size; the plain deflates down to the '
                'lake level, the granules the wind cannot lift stay behind, '
                'and the sand blown into the lake is laid there. Saltation '
                'lifts the coarse silt (sandblasting efficiency 1e-4 1/m, '
                'within 1e-5 to 1e-2 1/m; Kok et al. 2012, eq. 4.14), which '
                'settles downwind over L = U 2 eps/w^2 (Tsoar and Pye 1987, '
                'eps = 1 m2/s)',
        analog='Deflation of alluvial and outwash plains by strong '
               'unimodal winds, sand blown into a lake basin, and proximal '
               'loess downwind (Pye 1995; Tsoar and Pye 1987); wind regime '
               'of the Peruvian coastal barchan fields (Kok et al. 2012)',
        check=('The log ends with the aeolian totals: 8.82 km3 of sand '
               'lifted, 7.04 km3 laid and 1.78 km3 blown off the east '
               'edge; 1.72 km3 of dust lifted, 1.08 km3 laid as loess and '
               '0.65 km3 carried off. check_examples.py prints the sand '
               'flux, the deflation and its lag, the lake fill and the '
               'loess, and draws aeolian.png (a section along the middle '
               'row, the loess and the sand flux). The west plain carries '
               '39.0 m3/m/a of sand (median, first step): a barchan 50 m '
               'wide would move 50 Q/W = 39 m/a (Duran et al. 2010), within '
               'the 30-100 m/a observed (Kok et al. 2012). The plain is '
               'lowered 2.99 m on average (of 3.36 m above the lake); 91 % '
               'of it is stripped to the lake level under a lag of the 1 mm '
               'granules the wind cannot lift (fluid threshold 0.52 m/s, '
               'u* 0.45 m/s), 0.1 of the stripped column (0.31 m). 4.54 km3 '
               'of sand fills 83 % of the lake (5.99 km3 of water) from its '
               'upwind shore; along the middle row the front moves 13.5 of '
               '16 km. Loess settles beyond the sand front: 3.84 m at 44.2 '
               'km falling to 0.61 m at 55.8 km, an e-folding length of 6.4 '
               'km against L = 5.8 km for 0.03 mm silt; it accretes at 0.17 '
               'mm/a on average (0.38 mm/a at most), the order of loess '
               '(below 0.3 mm/a over long times, Pye 1995)'),
        cellside=DUNE_CS,
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves={},
        toml=_sed(DUNE, [0.1, 0.2, 0.3, 0.2, 0.2]) + _time(0.5, 20, 0) +
        '[[paleoEnvironment.wind]]\nspeed = 15  # m/s at 10 m\n'
        'blows_from = 270  # degrees\ntime_share = 0.07\n'
        '[paleoEnvironment.aeolian]\nflux_law = "kawamura"\n'
        'loose_basement = true\ndust_efficiency = 1e-4  # 1/m\n'
        'turbulent_exchange = 1  # m2/s\n')


# ------------------------------------------- environment classes (5d)

def _classes(setting, edges=None):
    s = ('[paleoEnvironment.classes]  # ENV_CLASS of each step\n'
         f'wave_setting = "{setting}"  # effective wave bases of '
         'Immenhauser (2009), Table 1\n')
    if edges is not None:
        s += 'open_edges = [' + ', '.join(f'"{e}"' for e in edges) + ']\n'
    return s


def _reef_builder(toml, name):
    key = f'name = "{name}"\n'
    assert toml.count(key) == 1
    return toml.replace(key, key + 'builds_reef = true\n')


def _half_graben(clastics):
    e = river_fed_carbonate_bay()
    toml = _reef_builder(e['toml'], 'reef')
    if not clastics:
        toml = toml.replace(_bay_inflows(), _bay_inflows(clastics=False))
    return e, toml + _classes('epeiric_basin', ['west', 'south'])


HG_PROCESS = ('the river-fed bay of the Langhian Valles-Penedes half-graben '
              '(Gratacos et al. 2009, Table 1; example 79) with each step '
              'classed by its environment ([paleoEnvironment.classes]): '
              'the reef community builds reefs, the water joined to the '
              'open south-west is shoreface, inner, mid and outer ramp by '
              'the effective fair-weather and storm wave bases of an '
              'epeiric-neritic basin (8 and 30 m, Immenhauser 2009, Table '
              '1; Burchette and Wright 1992), slope where the sea floor is '
              'steeper than 1 degree')


@example
def half_graben_fan_delta_reef():
    e, toml = _half_graben(True)
    return dict(
        title='Half-graben fan deltas and reefs: environment classes',
        process=HG_PROCESS + '; the six rivers bring their clay and sand '
                'as in example 79, and a twin run (next example) has the '
                'same rivers without sediment',
        analog=e['analog'],
        check=('The clastic shutdown against the twin run (82): within 5 km '
               'of a river mouth the deposit is 31 % carbonate (82: 100 %), '
               'reef in 0.24 of the node-steps (82: 0.93) and shoreface in '
               '0.34 (82: none); 5-10 km out 59 % carbonate and reef 0.22 '
               '(82: 0.78); beyond 10 km 84 % carbonate. Over the run '
               'shoreface takes 10 % of the node-steps; the ramp zones sit '
               'at their wave bases: inner ramp 0-6 m, shoreface 0-7.3 m, mid '
               'ramp 9-29 m, outer ramp 31-56 m deep (5th-95th percentiles), '
               'as the fan deltas of the Valles-Penedes margin end the reef '
               'and ramp next to them while the horst far from the rivers '
               'keeps its reefs (Gratacos et al. 2009). `check_examples.py` '
               'prints both runs by distance from the mouths and writes '
               'classes.png.'),
        cellside=BAY_CS, maps=e['maps'], curves={}, toml=toml)


@example
def half_graben_no_clastics():
    e, toml = _half_graben(False)
    return dict(
        title='Half-graben without clastic input: twin of the fan-delta run',
        process=HG_PROCESS + '; the six rivers bring the same fresh water '
                'but no sediment, the twin of the previous example',
        analog=e['analog'],
        check=('The twin of 81: with no clastic input the deposit is all '
               'carbonate up to the mouths and the reef takes 0.93 of the '
               'node-steps within 5 km of them (81: 0.24), 0.56 over the bay '
               '(81: 0.24); the deposit is 26.0 km3 (81: 20.0); shoreface '
               'only where nothing is laid. The ramp zones keep their '
               'depths: inner ramp 0-7 m, mid ramp 10-29 m, outer ramp 32-56 '
               'm.'),
        cellside=BAY_CS, maps=e['maps'], curves={}, toml=toml)


# Facies assemblages after the rules of Clavera-Gispert et al. (2017,
# section 4.3): a producer's grains over 40 % (benthic foraminifera, here
# the orbitolines, 35 %), within the environments where they grow
XERT_FACIES = (
    '[[facies]]\nname = "coral_boundstone"\nsediments = [3]\n'
    'fraction = [0.4, 1]  # part of the deposit\nenvironments = ["reef"]\n'
    '[[facies]]\nname = "rudist_floatstone"\nsediments = [4]\n'
    'fraction = [0.4, 1]\n'
    'environments = ["inner_ramp", "reef", "lagoon"]\n'
    '[[facies]]\nname = "orbitoline_packstone"\nsediments = [2]\n'
    'fraction = [0.35, 1]\n'
    'environments = ["inner_ramp", "mid_ramp", "outer_ramp"]\n'
    '[[facies]]\nname = "lime_mudstone"\nsediments = [5]\n'
    'fraction = [0.4, 1]\n'
    '[[facies]]\nname = "marl"\n')


@example
def classed_community_ramp():
    e = producer_community_ramp()
    toml = _reef_builder(e['toml'], 'corals') + \
        _classes('epeiric_basin') + XERT_FACIES
    return dict(
        title='Classed community ramp: ramp zones and facies assemblages',
        process='the three interacting producer communities of the Mola de '
                'Xert ramp (example 78; Bitzer and Salas 2001, Table 2) '
                'with each step classed by its environment: the coral '
                'boundstone builds reefs, and the ramp is inner ramp above '
                'the effective fair-weather wave base, mid ramp down to the '
                'effective storm wave base and outer ramp below it '
                '(Burchette and Wright 1992, Table 1), the bases of an '
                'epeiric-neritic basin (8 and 30 m, Immenhauser 2009, Table '
                '1), slope where the sea floor is steeper than 1 degree and '
                'basin beyond. Facies assemblages follow the rules of '
                'Clavera-Gispert et al. (2017): a producer\'s grains over 40 '
                '% (orbitolines, the benthic foraminifera, 35 %), within '
                'the environments where they grow ([[facies]] environments)',
        analog=e['analog'] + '; interacting carbonate producers on a ramp '
               '(Clavera-Gispert et al. 2017)',
        check=('The ramp zones follow the effective wave bases: at the first '
               'step the mid ramp lies at 13.0-30.0 m and the outer ramp '
               'from 30.0 m; over the run the producers keep the platform '
               'top 0.5 m deep (inner ramp, 63 % of the node-steps), the mid '
               'ramp 16-29 m, the outer ramp 33-75 m and the basin 66-115 m '
               'beyond the slope (29 %). Corals lie 80 % in reef, rudists 97 '
               '% in the inner ramp, orbitolines 38 % in the mid ramp and 33 '
               '% on the slope, the zonation of Bitzer and Salas (2001) and '
               'Clavera-Gispert et al. (2017). The facies by the 40 % rules: '
               'lime mudstone 65 %, marl 14 %, orbitoline packstone 12 %, '
               'coral boundstone 9 %; no rudist floatstone, as the lime mud '
               'is 60 % of the inner ramp (the rudists never reach 40 %). '
               '`check_examples.py` prints the classes, the facies and '
               'facies.png.'),
        maps=e['maps'], curves={}, toml=toml)


BEACH = [0.5, 0.25, 0.125]  # coarse, medium and fine sand (mm)
BEACH_CS = 1.0  # m


@example
def beach_fed_dune_field():
    # The sea in the west (1 m deep at the edge), the swash line at 10 m, a
    # steep foreshore to 1.5 m at 12 m and a flat dry beach to 72 m (1.2 m
    # above the water table); behind it a damp plain at the water table
    # (0.3 m above sea level). 1 m cells: 160 x 100 m
    x = X / CS * BEACH_CS
    z = np.interp(x, [0, 10, 12, 72, 74, 160], [-1, 0, 1.5, 1.5, 0.3, 0.3])
    return dict(
        title='Beach-fed coastal dune field: fetch-limited supply',
        process='an onshore west wind of 8.5 m/s at 10 m blows over a dry '
                'beach of loose sand, 60 m wide, for 3 years in steps of '
                '0.1 a; the sand moves as slabs (Werner 1995: slab height '
                '1/3 of the 1 m cell, hops of 5 cells, laid with '
                'probability 0.6 on '
                'sand and 0.4 on bare ground, shadow 15 degrees, repose 30 '
                'degrees, open edges) at the saturated flux of Duran et '
                'al. (2011). The beach is lifted down to the water table, '
                '0.3 m above sea level. Near the water the flux is fetch '
                'limited: a slab is lifted with probability sin(pi/2 F/Fc) '
                'at a fetch F from the swash line, Fc = 30 m, measured for '
                '8.5 m/s on a dry beach (Davidson-Arnott and Law 1990, '
                'through Bauer and Davidson-Arnott 2003, Fig. 2) '
                '([paleoEnvironment.aeolian] critical_fetch). Each step is '
                'classed by its environment',
        analog='Foredunes and transverse dunes fed by a sandy beach '
               '(Bauer and Davidson-Arnott 2003; Delgado-Fernandez 2010): '
               'the beach is the source, the fetch from the swash line '
               'limits its supply',
        check=('The fetch limit: in 3 years the beach is lowered 1.76 m '
               'within the critical fetch (30 m) of the swash line and 2.76 '
               'm in the next 30 m, a ratio of 0.64, the mean of sin(pi/2 '
               'F/Fc) over 0-Fc (2/pi; Bauer and Davidson-Arnott 2003, eq. '
               '2a). The dunes cover 11 % of the grid, up to 2 m high, and '
               'their sand reaches 148 m from the swash line; the wind-laid '
               'sand on the damp plain behind the beach is sand sheet.'),
        cellside=BEACH_CS,
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves={},
        toml=_sed(BEACH, [0.2, 0.6, 0.2]) + _time(0.0001, 30, 0) +
        '[[paleoEnvironment.wind]]\nspeed = 8.5  # m/s at 10 m\n'
        'blows_from = 270  # degrees\ntime_share = 1\n'
        '[paleoEnvironment.aeolian]\nloose_basement = true\n'
        'water_table_height = 0.3  # m\ndunes = "slabs"\n'
        'slab_edges = "open"\ncritical_fetch = 30  # m\n' +
        _classes('shallow_clastic_sea', ['west']))


ERG = [0.5, 0.25, 0.125]  # coarse, medium and fine sand (mm)
ERG_CS = 3.0  # m


@example
def sand_sea_damp_sheets():
    # A dry sand sea 10 m above the water table from 0 to 240 m falls to a
    # damp flat at the water table (0 m) from 270 to 450 m and rises again
    # to the east edge, which the periodic edges join to the west edge. No
    # sea: sea level 100 m below, the water table 100 m above it. 3 m
    # cells: 480 x 300 m
    x = X / CS * ERG_CS
    z = np.interp(x, [0, 240, 270, 450, 477], [10, 10, 0, 0, 10])
    return dict(
        title='Sand sea and damp sand sheets: water table control',
        process='a west wind of 15 m/s at 10 m blowing 7 % of the time '
                '(drift potential 1021 vector units; Kok et al. 2012, Fig. '
                '3.4) blows the loose sand of a sand sea for 1 ka in steps '
                'of 50 a as slabs (Werner 1995: slab height 1/3 of the 3 m '
                'cell, hops of 5 cells, 0.6 on sand and 0.4 on bare '
                'ground, shadow 15 degrees, repose 30 degrees, periodic '
                'edges) at the saturated flux of Duran et al. (2011). The '
                'ground is lifted down to the water table: the sand sea '
                'stands 10 m above it, the damp flat downwind lies at it, '
                'and the sand that crosses the flat climbs back onto the '
                'sand sea over the joined edges. Each step is classed by '
                'its environment: wind '
                'deposits no thicker than their height above the water '
                'table are sand sheets (high water table, Kocurek and '
                'Nielson 1986), the rest dunes',
        analog='Sand seas and their damp margins: dunes where sand is '
               'available, sand sheets where a high water table limits '
               'the sand the wind can take (Kocurek and Nielson 1986; '
               'Kocurek and Lancaster 1999)',
        check=('The water table control: 7 % of the wind-laid node-steps of '
               'the dry sand sea are sand sheet against 16 % on the damp '
               'flat at the water table (Kocurek and Nielson 1986); the sand '
               'sea keeps 29 m of relief, and the dunes that cross the flat '
               'stand 1.8 m above it on average. No sand leaves the grid '
               '(periodic edges).'),
        cellside=ERG_CS,
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves={},
        toml=_sed(ERG, [0.1, 0.6, 0.3]) + _time(0.05, 20, -100) +
        '[[paleoEnvironment.wind]]\nspeed = 15  # m/s at 10 m\n'
        'blows_from = 270  # degrees\ntime_share = 0.07\n'
        '[paleoEnvironment.aeolian]\nloose_basement = true\n'
        'water_table_height = 100  # m above sea level: at 0 m\n'
        'dunes = "slabs"\nslab_edges = "periodic"\n' +
        _classes('epeiric_basin'))  # no sea in this grid


LOESS = [64.0, 1.0, 0.25, 0.03, 0.015]  # rock (cobbles), granules, sand,
#   coarse and medium silt (mm)
LOESS_CS = 500.0  # m


@example
def outwash_loess_blanket():
    # An outwash plain of loose sand and silt falls from 5 m at the west
    # edge to 1 m at 30 km; a closed lake 15 m deep (its level at 0 m)
    # lies from 32 to 40 km; downwind an upland of rock rises from 2 m at
    # 42 km to 40 m at the east edge. 500 m cells: 80 x 50 km
    xk = X / 1000.0 * LOESS_CS / CS
    z = np.interp(xk, [0, 30, 32, 33, 39, 40, 42, 80],
                  [5, 1, 0, -15, -15, 0, 2, 40]) + noise(0.2, 86, 6)
    plain = xk < 31
    base = [np.where(plain, 0.0, 1.0)] + [
        np.where(plain, f, 0.0) for f in (0.2, 0.4, 0.25, 0.15)]
    maps = {'bathymetry': ('BATHYMETRY', z)}
    for k, b in enumerate(base):
        maps[f'base_{k + 1}'] = ('FRACTION', b)
    return dict(
        title='Outwash plain and loess blanket: dust downwind of a lake',
        process='a west wind of 15 m/s at 10 m blowing 7 % of the time '
                '(drift potential 1021 vector units; Kok et al. 2012, Fig. '
                '3.4) deflates an outwash plain of loose granules, sand and '
                'silt for 10 ka in 0.5 ka steps; the saltating sand '
                '(Kawamura 1951, C = 2.78) is caught by a lake, the silt '
                'goes up as dust (sandblasting efficiency 1e-4 1/m) and '
                'settles downwind over L = U 2 eps/w^2 (Tsoar and Pye 1987, '
                'eps = 1 m2/s) on an upland of rock the wind cannot lift '
                '(base_fractions maps: the plain loose sediment, the upland '
                'cobbles). Each step is classed by its environment',
        analog='Loess blankets downwind of glacial outwash plains, '
               'separated from the sand by a valley or lake (Pye 1995; '
               'Tsoar and Pye 1987)',
        check=('The loess blanket: the plain loses its silt in the first 1 '
               'ka, the lake takes 2.46 km3 (75 % sand) and the upland 0.49 '
               'km3 of loess, 1.07 m at 41 km thinning to 0.08 m at 71 km, '
               'an e-folding length of 15 km between the travel lengths of '
               'the two silts (L = 5.8 km for 0.03 mm and 92 km for 0.015 '
               'mm; Tsoar and Pye 1987); 0.33 km3 of dust leaves the grid.'),
        cellside=LOESS_CS,
        maps=maps,
        curves={},
        toml='[sediments]\ndiameters = [' + ', '.join(f'{v:g}' for v in LOESS)
        + ']  # mm\nbase_fractions = [' + ', '.join(
            f'"{{D}}/maps/base_{k + 1}.grid"' for k in range(len(LOESS))) +
        ']\n' + _time(0.5, 20, 0) +
        '[[paleoEnvironment.wind]]\nspeed = 15  # m/s at 10 m\n'
        'blows_from = 270  # degrees\ntime_share = 0.07\n'
        '[paleoEnvironment.aeolian]\nflux_law = "kawamura"\n'
        'loose_basement = true\ndust_efficiency = 1e-4  # 1/m\n'
        'turbulent_exchange = 1  # m2/s\n' +
        _classes('shallow_clastic_sea', []))


HOUR = 1 / (1000 * 365.25 * 24)  # ka
SLIP_CS = 20.0      # m: strike-slip drainage (160 x 100 nodes, 3.2 x 2 km)
FOREDEEP_CS = 5000.0  # m: foredeep strip (800 x 100 km)
FOREDEEP_TE = 25000.0  # m: its plate (D = 1e23 N m)


@example
def strike_slip_offset_drainage():
    # A bajada falls south at 4 % from 80 m to 0 m (sea far below); eight
    # gullies 3 m deep, 400 m apart, run straight down it; an east-west
    # strike-slip fault at y = 1 km carries the north block east.
    x = X / CS * SLIP_CS
    y = Y / CS * SLIP_CS
    z = 0.04 * y + noise(0.1, 87, 4)
    for x0 in np.arange(200.0, 3200.0, 400.0):
        z -= 3.0 * np.exp(-((x - x0) / 20.0) ** 2)
    east = np.where(y > 1000.0, 340.0, 0.0)
    return dict(
        title='Strike-slip offset of a drainage net',
        process='a bajada sloping 4 % south is cut by eight gullies 3 m '
                'deep and 400 m apart; an east-west dextral strike-slip '
                'fault crosses it at y = 1 km, and the north block moves '
                'east at 34 m/ka ([[horizontal_motion]], 340 m in 10 ka, '
                'the late Holocene slip rate of the San Andreas fault at '
                'Wallace Creek, 33.9 mm/a; Sieh and Jahns 1984) while '
                'the rivers (1 m/a of rain) and soil creep work the '
                'surface in 0.25 ka steps',
        analog='Offset and beheaded channels along the San Andreas fault '
               'at Wallace Creek, Carrizo Plain (Sieh and Jahns 1984)',
        check=('check_examples.py measures the offset of the gullies by '
              'cross-correlation and follows the steepest descent from each '
              'upstream gully across the fault at each step, and draws '
              'offset.png. The gullies 400 m north of the fault are offset '
              '340 m, the slip of the run, and those south of it not at '
              'all: the columns move whole. For the first 0.75 ka (26 m '
              'of offset, about the width of a gully) the upstream '
              'gullies still drain down their own offset lower reaches; '
              'from 1 ka they mostly end against the fault in pits (the '
              'interfluves moved in front of them act as shutter ridges) '
              'and one by one cut straight across, all of them from 4.25 ka '
              '(144 m of offset); the beheaded lower reaches are left '
              'dry. Wallace Creek kept its offset channel until about 240 '
              'm of offset before it cut straight across, 3.8 ka ago, and '
              'the new channel is now offset about 130 m (Sieh and Jahns '
              '1984): the gullies here are shallower (3 m) than Wallace '
              'Creek, so they are captured sooner.'),
        cellside=SLIP_CS,
        maps={'bathymetry': ('BATHYMETRY', z),
              'motion_east': ('DISPLACEMENT', east)},
        curves={},
        toml=_sed(CLASTIC, [0.1, 0.5, 0.4]) + _time(0.25, 40, -100) +
        '[[horizontal_motion]]  # the north block, 34 m/ka east\n'
        'start = 0  # ka\nend = 10  # ka\n'
        'east = "{D}/maps/motion_east.grid"  # m over the window\n'
        '[landformDynamics]\nedge = "fixed"\nrain = 1  # m/a\n'
        '[landformDynamics.rivers]\nerodibility = 1e-5\n'
        '[landformDynamics.creep]\nland_diffusivity = 5  # m2/ka\n')


@example
def migrating_flexural_foredeep():
    # A strip 800 km long (west-east) and 100 km wide: a thrust belt 150
    # km wide with 2 degree flanks (Flemings and Jordan 1989), 2.6 km
    # high, stands on a flat foreland (0 m) between 100 and 250 km; it is
    # thrust east at 10 mm/a for 20 Ma: every 0.5 Ma the ground west of
    # the deformation front (its east foot) moves 5 km (one cell) east
    # and the front steps 5 km on, from 250 to 450 km. [flexure] carries
    # only the change of load since the start, so the bend of the plate
    # under the starting belt is put in during the first ka.
    from check_examples import line_load_deflection
    from sedarch.config import FlexureSettings
    nx, ny = 160, 20
    xk = (np.arange(nx) * FOREDEEP_CS / 1000.0)[:, None] * np.ones((1, ny))
    rng = np.random.default_rng(88)
    belt = np.clip(34.92 * (75.0 - np.abs(xk - 175.0)), 0.0, None)
    z = belt + 0.5 * rng.standard_normal((nx, ny))
    bend = line_load_deflection(belt[:, 0], FOREDEEP_CS,
                                FlexureSettings(te=FOREDEEP_TE))
    maps = {'bathymetry': ('BATHYMETRY', z),
            'start_bend': ('TECTONICS', -bend[:, None] * np.ones((1, ny)))}
    motion = ''
    for k in range(40):
        front = 250.0 + 5.0 * k
        maps[f'motion_{k + 1:02d}'] = ('DISPLACEMENT',
                                       np.where(xk < front, 5000.0, 0.0))
        motion += (f'[[horizontal_motion]]  # front at {front:g} km\n'
                   f'start = {500 * k}  # ka\nend = {500 * (k + 1)}  # ka\n'
                   f'east = "{{D}}/maps/motion_{k + 1:02d}.grid"  # m\n')
    return dict(
        title='Migrating flexural foredeep in front of a thrust belt',
        process='a thrust belt 150 km wide with 2 degree flanks (2.6 km high) '
                'moves east over its foreland at 10 mm/a for 20 Ma '
                '([[horizontal_motion]] west of a deformation front that '
                'advances 5 km each 0.5 Ma); its load bends an elastic plate '
                'of Te 25 km (D = 1e23 N m = 1e30 dyne cm, the intermediate '
                'rigidity of Flemings and Jordan 1989) on a strip 100 km wide '
                'with free (broken) north and south sides, so the plate bends '
                'as in a cross-section; the flexure is updated every 0.1 Ma. '
                '[flexure] carries only the change of load since the start, '
                'so the bend of the plate under the starting belt (976 m at '
                'most, 452 m at the front) is worked out from the line-load '
                'solution and put in by [[tectonics]] during the first 1 ka. '
                'Creep with the lowest mountain transport coefficient of '
                'Flemings and Jordan (100 m2/a) wears the belt down and fills '
                'the basin; all of it is land (no sea, as in their non-marine '
                'model), and eroded and deposited rock have one density. '
                "ASSUMED: the program's default densities (2300 kg/m3 for the "
                'belt and its debris, 3300 kg/m3 for the mantle)',
        analog='Foreland basins migrating ahead of thrust belts: the '
               'diffusion and flexure model of Flemings and Jordan (1989, '
               'Figs 3-7, Table 3), in which the basin keeps its width and '
               'moves with the load at the thrust velocity',
        check=('check_examples.py sums the 2-D line-load solution (Turcotte '
               'and Schubert 2014, eqs 3.130-3.136) over the whole load of '
               'the run, the starting belt included, and draws foredeep.png. '
               'The plate follows it within 0.4 % of the largest deflection '
               'at 2 Ma and 1.4 % (10 m) from 14 Ma on. The start bend comes '
               'from the same solution, so only the change since the start '
               'tests the plate. At 10 Ma the deflection is 340 m at the '
               'front (solution 340 m) and 802 m at most (792 m), with the '
               'zero 70 km and a forebulge of 40 m 115 km ahead of the '
               'front. The foredeep is there from the first step. Its low '
               'stays 5-10 km ahead of the front, 339 m below the datum at 2 '
               'Ma and 217 m at 20 Ma, and moves 180 km in 18 Ma, 10.0 mm/a, '
               'the thrust velocity (to one 5 km cell, 0.3 mm/a). The belt '
               'is the only ridge: its summit falls from 1176 m at 2 Ma to '
               '576 m at 20 Ma, and the ground it has left does not rise '
               'into a second one. Creep spreads the load, so the forebulge '
               'comes nearer the front, from 125 to 110 km. The debris at '
               'the front is 126 m thick at 4 Ma and 51 m at 20 Ma. The fill '
               'the front overrides leaves the record (196 km2 of '
               'cross-section at the start, 150 km2 at the end; the '
               'lateral-motion row of the log).\n\n'
               '**Unlike nature.** Creep lowers the belt and no new '
               'thickening builds it up again; Flemings and Jordan keep '
               'their wedge at 2 degrees by accretion, load the plate with '
               'the whole thickened crust, and get basins 2.6-7 km deep and '
               '80-200 km wide (their Table 3). The basin here is only '
               '220-340 m deep because only the relief of the belt loads the '
               'plate. The belt starts at full height on ground that is flat '
               'until the first step bends it, and the basin starts empty, '
               'without the fill of its earlier history. The belt stands '
               'alone on the plate, so a second basin forms behind it (258 m '
               'below the datum at 2 Ma, 78 m at 20 Ma) and takes the '
               'thickest fill (699 m).'),
        cellside=FOREDEEP_CS,
        maps=maps,
        curves={},
        toml=_sed(CLASTIC, [0.1, 0.5, 0.4]) + _time(50, 400, -20000) +
        motion +
        '[[tectonics]]  # the bend of the plate under the starting belt\n'
        'factor = 1\nmap = "{D}/maps/start_bend.grid"  # m, < 0: down\n'
        'time_curve = [[0, 2], [1, 0]]  # adds up to 1 x map in 1 ka\n'
        f'[flexure]\nelastic_thickness = {FOREDEEP_TE:g}  '
        '# m (D = 1e23 N m)\n'
        'south_edge = "broken"  # free sides: a cross-section\n'
        'north_edge = "broken"\nupdate_interval = 100  # ka\n'
        '[landformDynamics]\nedge = "closed"\n'
        'rain = 1  # m/a (no rivers: erodibility 0)\n'
        '[landformDynamics.creep]\n'
        'land_diffusivity = 1e5  # m2/ka (100 m2/a)\n')


# Margin of Ding et al. (2019) along dip, every 10 km from 0 to 300 km: the
# surface (m) and the subsidence rate (m/ka), the means along strike of
# the maps of case_studies/ding2019_margin (built from the authors'
# published model input; uniform along strike)
MARGIN_Z = [990.9, 904.8, 811.7, 721.5, 634.4, 550.8, 471.1, 395.8, 325.3,
            259.9, 200.3, 146.8, 99.8, 59.5, 26.4, 0.3, -19.1, -32.0, -39.6,
            -44.0, -48.0, -56.1, -74.9, -113.5, -183.9, -300.7, -478.0,
            -720.3, -983.6, -1000.0, -1000.0]
MARGIN_SUB = [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -0.003,
              -0.005, -0.007, -0.009, -0.011, -0.013, -0.014, -0.015,
              -0.016, -0.017, -0.018, -0.019, -0.019, -0.020, -0.020]


@example
def margin_trajectories_wheeler():
    # A strip of the margin of Ding et al. (2019) 300 km along dip and 15
    # km along strike at 1 km: mountains, plain, shelf, slope and basin
    # floor; three sea-level cycles of 10 Myr, 0 to -50 m; subsidence
    # from the shoreline basinward
    nx, ny = 301, 16
    xk = np.arange(nx, dtype=float)[:, None] * np.ones((1, ny))
    km = np.arange(0, 301, 10.0)
    z = np.interp(xk, km, MARGIN_Z)
    rng = np.random.default_rng(89)
    z = z + np.where(z > 0, 0.5 * rng.random((nx, ny)), 0.0)
    sub = np.interp(xk, km, MARGIN_SUB) * 1000.0  # m/Ma
    t = np.arange(0, 30001, 100.0)
    sl = [[float(a), round(float(-25 * (1 - np.cos(2 * np.pi * a / 10000))),
                           4)] for a in t]
    return dict(
        title='Margin trajectories and Wheeler diagram',
        process='a strip of a source-to-sink margin (Ding et al. 2019) '
                'along dip: rivers erode mountains 1 km high and build '
                'deltas on a shelf 250 m deep, which subsides basinward, '
                'through three sea-level cycles of 10 Myr (0 to -50 m), '
                'with the river, deposition and creep settings of Ding et '
                'al.; [sequence] measures a dip section and three points '
                'every 0.1 Myr: the shoreline and the shelf edge and their '
                'trajectory classes, the accommodation and the sediment '
                '(dA, dS) and the stacking class from dA - dS, the deposit '
                'along the section, and the water depth and the sediment of '
                'every step along it (the Wheeler diagram)',
        analog='The quantitative stratigraphic analysis of Ding et al. '
               '(2019, Geosci. Model Dev. 12, 2571-2585) of a margin built '
               'through three sea-level cycles: shoreline and shelf-edge '
               'trajectory classes, accommodation succession, Wheeler '
               'diagram and sediment flux per unit width',
        check=('check_examples.py reads sections.csv, points.csv and wheeler.csv, takes the classes over windows of 0.5 Myr as Ding et al. do, compares them with their automatic classes (their Fig. 7) and draws wheeler.png (the Wheeler diagram of the section with the shoreline and the shelf edge, the trajectories against sea level, and dA - dS at the shoreline per window). The shoreline classes are, but for two single windows, DRTC 0-3, DTTC 3-5, TTC 5-9.5, DRTC 10-13, DTTC 13-15, TTC 15-20, DRTC 20-23, DTTC 23-25 and TTC 25-30 Myr, as Ding et al. in 55 of 60 windows (theirs: DRTC 0-4, 10-13.5, 20-23; DTTC 4-5, 13.5-15, 23-25; TTC 5-10, 15-20, 25-30). The shelf edge at the critical angle of 0.025 degrees agrees in 32 of 60: on this shelf the angle also picks the fronts of the deltas (in the ding2019_margin case 0.25 degrees with smoothing 2 keeps to the shelf break, which progrades from 238 to 253 km). dA - dS at the shoreline gives R (retrogradation) 3-10, 12.5-20 and 23-29.5 Myr and PA or APD in the falls, and the systems tracts put sequence boundaries (SB with MRS) at 3.5, 13.6 and 23.6 Myr (Ding et al.: 4.0, 13.5, 23.5). At the three wells dA adds up to the subsidence (210, 330, 420 m); the well at 180 km fills to sea level (dS 249 m), the one at 200 km ends 25 m deep, at the front of the last delta (dS 353 m), and the one at 220 km deepens from 76 to 90 m. The deposit along the section is mostly 1.8-2.4 km2/Myr in the first 10 Myr and falls to 1.1-1.6 km2/Myr in the last 10 Myr as the mountains wear down (Ding et al.: 0.7 rising to 2.0, then 1.5-2.8 km2/Myr). Unlike their margin, the plain of this strip is cut down to sea level and becomes a flat 100 km wide within 1 m of it, so the highstand shoreline floods far inland (to 81 km at 30 Myr).'),
        cellside=1000,
        maps={'bathymetry': ('BATHYMETRY', z),
              'subsidence': ('SUBSIDENCE', sub)},
        curves={'sealevel': (sl, 'sea level (time ka, level m): three '
                             'cosine cycles of 10 Myr, 0 to -50 m')},
        toml=_sed([0.1], [1]) + _time(100, 300, 0, 'sealevel') +
        '[[tectonics]]  # subsidence at a steady rate\n'
        'factor = 0.001  # m/ka per m/Ma\n'
        'map = "{D}/maps/subsidence.grid"  # m/Ma\n'
        '[landformDynamics]\nedge = "closed"\nrain = 2  # m/a\n'
        'substeps = 10\n'
        '[landformDynamics.rivers]\nerodibility = 2e-7\n'
        'area_exponent = 0.5\nslope_exponent = 1\n'
        'floodplain_slope = 0.001\nfloodplain_share = 0.25\n'
        'lake_fill_limit = 50  # m per step\n'
        '[landformDynamics.offshore]\npasses = 5\npass_share = 0.4\n'
        'spreading_diffusivity = 10000  # m2/ka (10 m2/a)\n'
        '[landformDynamics.creep]\nland_diffusivity = 10  # m2/ka\n'
        'seafloor_diffusivity = 50  # m2/ka\n'
        '[sequence]\nfile = "{D}/output/sequence.csv"\n'
        'sections = [[0, 7000, 300000, 7000]]  # m: dip section, land first\n'
        'points = [[180000, 7000], [200000, 7000], [220000, 7000]]  # m\n'
        'shelf_break_angle = 0.025  # degrees (Ding et al. 2019)\n'
        'section_file = "{D}/output/sections.csv"\n'
        'point_file = "{D}/output/points.csv"\n'
        'wheeler_file = "{D}/output/wheeler.csv"\n')



@example
def wave_fronts_shoal_breakwater():
    # 10 km (east) by 8 km (north) at 50 m: a ramp from 20 m deep in the
    # west to the shore at 8 km and land to 10 km; a submerged shoal
    # (top 6 m deep) at 3 km east, 6 km north, and a breakwater 3 km long
    # at 5 km east with a gap 150 m wide at 2 km north. Swell from the
    # west, 2 m high, 8 s (Tetzlaff 2005, Fig. 3B, C)
    nx, ny, cs = 201, 161, 50.0
    x = np.arange(nx, dtype=float)[:, None] * cs * np.ones((1, ny))
    y = np.arange(ny, dtype=float)[None, :] * cs * np.ones((nx, 1))
    z = -20.0 + 20.0 * x / 8000.0
    z = z + 6.5 * np.exp(-((x - 3000) ** 2 + (y - 6000) ** 2) / 800.0 ** 2)
    wall = (np.abs(x - 5000) < 1) & (y >= 500) & (y <= 3500) & \
        (np.abs(y - 2000) > 60)
    z = np.where(wall, 3.0, z)
    return dict(
        title='Wave fronts over a shoal and through a breakwater gap',
        process='a storm of 24 hours brings a swell from the west (2 m, 8 '
                's) over a ramp 20 m deep to a sandy shore 8 km away, in 4 '
                'steps of 6 hours; [wave_fronts] finds the first arrival of '
                'the fronts by fast marching, carries the energy along '
                'their normals with shoaling, refraction, bottom friction '
                '(Swart 1974) and the breaking of irregular waves (Battjes '
                'and Janssen 1978), and lets it spread behind a gap; a '
                'submerged shoal (top 6 m deep) focuses the waves behind it '
                'and a breakwater with a gap 150 m wide shelters the shore '
                'behind it; the waves move the sand at the full calculated '
                'rate (sed_factor 1). The breakwater is loose sand like the '
                'rest of the bed, so it wears',
        analog='The flow experiments of Tetzlaff (2005, J. Coastal Res. '
               '21, 610-617, Fig. 3): waves over an incline with a hump '
               'that concentrates their energy by refraction, and through '
               'a slit in a barrier, whose fronts spread as circles behind '
               'it (diffraction)',
        check=('check_examples.py reads WAVE_HEIGHT and WAVE_ERG_MAP and '
               'draws wavefronts.png. The swell of 2 m and 8 s brings 31.4 '
               'kW per m of crest; all of the 252.8 MW that enter the grid '
               'are lost in it. On the open coast the height follows '
               'linear shoaling at first and falls below it where the '
               'highest waves begin to break: 1.82 m at 15 m depth (1.83), '
               '1.81 m at 10 m (1.87), 1.42 m at 5 m (2.05), 0.93 m at 3 m '
               '(2.25). The most energy is lost at 5 m depth, although '
               'fewer than 1 % of the waves break at any one place deeper '
               'than 1.6 m. The shoal focuses the fronts into a narrow '
               'band behind it: 37 kW/m are lost between 4 and 7 km east '
               'within 0.5 km of its axis, against 24 kW/m on the open '
               'coast and 15 kW/m 1-1.5 km to either side, and the height '
               'reaches 3.0 m 4.2 km east, in 8.8 m of water. Behind the '
               'breakwater the waves are mostly 0.3 m high (median 0.32 m) '
               'against 1.81 m in front of it, and the shore gets 1.0 kW/m '
               'against 3.8. The energy that passes the 150 m gap spreads '
               'as wavelets: 1.65 m 500 m behind it on its axis, 0.43 m at '
               '30 and 0.38 m at 60 degrees off it. The floor is the same '
               'north and south of the gap but for the foot of the shoal, '
               'and so are the waves: the heights on the two sides agree within 0.02 m. In 24 hours the bed changes by -0.50 to +0.29 m, most at the breakwater, which loses 0.21 to 0.24 m along its walls and 0.50 m at its ends; 89,000 m3 of '
               'sand move. Where fronts meet, on the axis of the shoal and '
               'behind the middle of each wall, the energy runs on along a '
               'line one cell wide: the height there (up to 3.0 and 1.5 m) depends on the cell size and is not a prediction.'),
        cellside=cs,
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves={},
        toml=_sed([0.25], [1]) +
        '[time]\nstart = 0\n'
        f'step_duration = {6 * HOUR:.4g}  # ka: 6 hours\n'
        'step_count = 4  # a storm of 24 hours\nsealevel = 0  # m\n'
        'sealevel_curve = [[0, 0]]  # constant\n' +
        _wave(270, 1.0, 8, sed=1) +
        '[wave_fronts]  # Huygens fronts (Tetzlaff 2005)\n'
        'transport = "shoreface"  # followed in detail\n'
        'roughness = 0.000625  # m: 2.5 x 0.25 mm sand\n')


@example
def fuzzy_carbonate_platform():
    # 16 km (east) by 10 km (north) at 100 m: land in the west, a ramp
    # deepening east to 80 m and a bank rising to 6 m below sea level 9 km
    # out; a river brings sand and mud at the north-west; swell from the
    # east. Carbonate grows by four fuzzy rules after Nordlund (1999)
    x = np.arange(NX, dtype=float)[:, None] * CS * np.ones((1, NY))
    y = np.arange(NY, dtype=float)[None, :] * CS * np.ones((NX, 1))
    z = np.where(x < 1500, 5.0 - x * 5.0 / 1500, -(x - 1500) * 80 / 14500)
    z = z + 60.0 * np.exp(-((x - 9000) ** 2 + (y - 4000) ** 2) / 1200.0 ** 2)
    z = np.minimum(z, np.where(x > 2000, -6.0, z))
    return dict(
        title='Fuzzy-rule carbonate platform: reef, lagoon and muddy shore',
        process='carbonate grows by four fuzzy rules of the kind of Nordlund '
                '(1999): if the water is photic and exposed to the waves and '
                'clear then the growth is fast (reef, 1 m/ka), if photic, '
                'sheltered and clear then moderate (0.5 m/ka), if dim and '
                'clear then slow (0.2 m/ka), and if muddy then none; the '
                'sets are water depth (light after Bosscher and Schlager '
                '1992), the wave energy of [wave_fronts] and the clastic '
                'rate (turbidity, the clarity limits of the tropical '
                'factory); a ramp deepens east from a coast with a river '
                'that brings sand and mud, a bank rises to 6 m below sea '
                'level 9 km out, and a swell comes from the east',
        analog='The fuzzy-logic model of carbonate sedimentation of '
               'Nordlund (1999, Computers & Geosciences 25, 449-456), '
               'whose rules make a reef where the water is photic, warm, '
               'exposed and far from a river, and the production rates of '
               'tropical carbonate factories (Schlager 2003)',
        check=('check_examples.py reads WAVE_ERG_MAP and TURBIDITY_MAP, works out the rule rate for the fields of the first step and draws fuzzy.png. Where the river plume never reaches, the carbonate of the first step is the rule rate times 1 ka (3118 of 3161 nodes within 1 mm, all within 0.02 m: the wave map compared is the one at the end of the step). Over the run the clear sheltered shelf at 12-20 m grows 0.51 m/ka (rule: moderate, 0.5), the dim shelf at 40-60 m 0.20 m/ka (slow, 0.2), and the exposed photic nodes 0.96 m/ka in the first step (fast, 1); where the plume brings 0.1 m/ka of mud or more the rate falls to 0.35 m/ka on average, and the bank, 6 m deep at the start, grows up to sea level (0.1-1.0 m below it at the end, after 6.5 m of carbonate).'),
        curves={'disp_level': ([[-100, 1], [0, 1], [1, 0]],
                               'dispersion factor vs elevation (m): under '
                               'water')},
        maps={'bathymetry': ('BATHYMETRY', z)},
        toml=_sed([0.25, 0.02, 0.5], [0.5, 0.5, 0]) + _time(1, 20, 0) +
        _disp(0.02) +
        _channel([[200, 8500, 300, 0.01, 0.05, 0]], comment='muddy river') +
        _wave(90, 1.0, 8) +
        '[wave_fronts]  # wave energy for the rules\n'
        'transport = "shoreface"  # followed in detail\n'
        'roughness = 0.000625  # m\n'
        '[[growth]]  # carbonate: rate from the fuzzy rules\n'
        'factor = 1\nsed_id = 3\n'
        '[[fuzzy_set]]  # light (Bosscher and Schlager 1992)\n'
        'name = "photic"\nvariable = "water_depth"\n'
        'points = [[0, 1], [20, 1], [40, 0]]  # m, degree\n'
        '[[fuzzy_set]]\nname = "dim"\nvariable = "water_depth"\n'
        'points = [[20, 0], [40, 1], [60, 1], [100, 0]]  # m, degree\n'
        '[[fuzzy_set]]  # breaking and friction losses\n'
        'name = "exposed"\nvariable = "wave_energy"\n'
        'points = [[0, 0], [10, 1]]  # W/m2, degree\n'
        '[[fuzzy_set]]  # tropical factory clarity limits\n'
        'name = "muddy"\nvariable = "clastic_rate"\n'
        'points = [[0, 0], [0.1, 0.8], [0.3, 1]]  # m/ka, degree\n'
        '[[fuzzy_set]]\nname = "fast"\nvariable = "growth"\n'
        'points = [[0.9, 0], [1, 1], [1.1, 0]]  # m/ka, degree\n'
        '[[fuzzy_set]]\nname = "moderate"\nvariable = "growth"\n'
        'points = [[0.4, 0], [0.5, 1], [0.6, 0]]  # m/ka, degree\n'
        '[[fuzzy_set]]\nname = "slow"\nvariable = "growth"\n'
        'points = [[0.1, 0], [0.2, 1], [0.3, 0]]  # m/ka, degree\n'
        '[[fuzzy_set]]\nname = "none"\nvariable = "growth"\n'
        'points = [[0, 1], [0.1, 0]]  # m/ka, degree\n'
        '[[fuzzy_rule]]  # reef\n'
        'when = ["photic", "exposed", "not muddy"]\nthen = "fast"\n'
        '[[fuzzy_rule]]  # lagoon\n'
        'when = ["photic", "not exposed", "not muddy"]\nthen = "moderate"\n'
        '[[fuzzy_rule]]\nwhen = ["dim", "not muddy"]\nthen = "slow"\n'
        '[[fuzzy_rule]]\nwhen = ["muddy"]\nthen = "none"\n')


@example
def light_factory_mosaic():
    # 16 km (east) by 10 km (north) at 100 m: a strip of coast deepening
    # east at 0.3 % (Hidding et al. 2026, Fig. 8b: 0.3 % with a steeper
    # shore), from 2 m above sea level to 46 m deep; the sea rises
    # 0.05 m/ka (50 m/Myr). Three light-driven factories with the
    # default numbers of Hidding et al. (2026) take the nodes by the
    # automaton of Burgess (2013); no transport yet
    x = np.arange(NX, dtype=float)[:, None] * CS * np.ones((1, NY))
    z = np.where(x < 500, 2.0 - x * 4.0 / 500, -2.0 - (x - 500) * 0.003)
    fac = ('[[carbonatePlatform.factory]]\nname = "{n}"\nsediment = {s}\n'
           'max_rate = {g:g}  # m/ka\nextinction = {k:g}  # 1/m\n'
           'saturation = 60  # W/m2\n')
    return dict(
        title='Light-driven factory mosaic under a rising sea',
        process='three carbonate factories grow by light (Bosscher and '
                'Schlager 1992: P = max_rate tanh(I e^(-k w) / I_k), with '
                'the default rates of Hidding et al. 2026: euphotic '
                '0.5 m/ka and k 0.8 1/m, oligophotic 0.4 m/ka and 0.1 1/m, '
                'aphotic 0.1 m/ka and 0.005 1/m, I_k 60 W/m2, insolation '
                '400 W/m2) where the automaton of Burgess (2013) lets them '
                'hold the node (5 x 5 square, survive 4-10, colonise 6-10, '
                'round-robin priority); a ramp deepens east at 0.3 % and '
                'the sea rises 0.05 m/ka for 200 ka; the platform has no '
                'sediment transport yet (the active layer comes later)',
        analog='The CarboCAT cellular-automaton carbonate model (Burgess '
               '2013, Computers & Geosciences 53, 129-140) as rebuilt in '
               'CarboKitten (Hidding et al. 2026, Geosci. Model Dev. 19, '
               '6207-6229), whose coastal strip on a 0.3 % slope builds a '
               'flat-topped platform that keeps up with the relative '
               'rise near the shore and drowns offshore',
        check=('The log lists the factories and the automaton and ends with the volume of each: euphotic 0.12, oligophotic 1.08, aphotic 0.55 km3 (1.76 km3 in all). check_examples.py solves the light ODE of each factory apart (scipy) and draws platform.png (a section with the dominant factory of each 5 ka package, the occupancy at the end, the water depth at the start and the end). In the first step each factory grows the ODE on the 13847 under-water nodes it holds and nothing elsewhere (largest difference 2.5e-8 m). The automaton leaves 0.47 of the nodes empty and shares the rest equally (0.17, 0.18, 0.18); a node changes hands in 0.46 of the moves, so no pattern lasts. Alone, each factory would keep up with the 0.05 m/ka rise down to its balance depth (euphotic 5.2 m, oligophotic 39.7 m); the mosaic grows at the mean of the factories weighted by their shares, which equals the rise at 26.4 m. The ramp shoals out to 25.7 m of starting water and deepens beyond: water 3.2 to 0.1 m in the first 5 m, 10.0 to 3.3 m at 5-15 m, 20.0 to 14.0 m at 15-25 m, 29.9 to 31.8 m at 25-35 m and 40.9 to 45.9 m beyond. The deposit holds euphotic carbonate only in the top 5 m (0.30 of it there), is mostly oligophotic at 5-25 m (0.69-0.77) and mostly aphotic offshore (0.72 at 35-47 m). With no transport yet, the shifting mosaic leaves pinnacles of up to 31 m; the active layer of the next phase will smooth them.'),
        curves={'sealevel': ([[0, 0], [200, 10]],
                             'sea level (m) vs time (ka): 0.05 m/ka')},
        maps={'bathymetry': ('BATHYMETRY', z)},
        toml=_sed([0.5, 0.25, 0.1], [0, 0, 0]) + _time(1, 200, 0, 'sealevel')
        + '[carbonatePlatform]\ninsolation = 400  # W/m2\n'
        'edges = "mirror"\nrandom_seed = 1\n'
        + fac.format(n='euphotic', s=1, g=0.5, k=0.8)
        + fac.format(n='oligophotic', s=2, g=0.4, k=0.1)
        + fac.format(n='aphotic', s=3, g=0.1, k=0.005))


@example
def exposed_factory_cycles():
    # Model Run 2 of Burgess (2013, Table 2): 50 x 50 cells (the model has
    # no intrinsic scale; 100 m here), starting 2 m deep everywhere,
    # subsidence 50 m/Myr and two eustatic sinusoids (20 m over 0.5 Myr,
    # 5 m over 0.15 Myr), 1000 steps of 1 ka. The uniform subsidence is
    # put into the relative sea level (no transport, so the two are the
    # same). Factories of Table 2: 500, 400 and 100 m/Myr, k 0.8, 0.1 and
    # 0.005 1/m, surface light 2000 and saturation 300. Dry nodes are
    # dormant and the factory comes back when they flood (Sect. 2.5);
    # factories cannot live below the depth where their light factor
    # falls to 1e-6, and the grid wraps, as in the CarboCAT code. The code
    # also scales production by the like neighbours, with its optimum at
    # (max - min) / 2 = 3, below the minimum of 4: production falls from
    # 1 at 4 like neighbours to 1/7 at 10, our neighbour_production
    # [4, 4, 10]
    t = np.arange(0, 1001, 1.0)
    sea = (0.05 * t + 20 * np.sin(2 * np.pi * t / 500)
           + 5 * np.sin(2 * np.pi * t / 150))
    z = np.full((50, 50), -2.0)
    fac = ('[[carbonatePlatform.factory]]\nname = "{n}"\nsediment = {s}\n'
           'max_rate = {g:g}  # m/ka\nextinction = {k:g}  # 1/m\n'
           'saturation = 300\nmax_depth = "light"\n'
           'neighbour_production = [4, 4, 10]\n')
    return dict(
        title='Exposed factory cycles under two-period eustasy',
        process='three carbonate factories of Burgess (2013, Table 2: '
                '0.5, 0.4 and 0.1 m/ka, k 0.8, 0.1 and 0.005 1/m, surface '
                'light 2000 and saturation 300) on 50 x 50 cells starting '
                '2 m deep; the relative sea level rises 0.05 m/ka '
                '(subsidence) with eustatic sinusoids of 20 m over 500 ka '
                'and 5 m over 150 ka, for 1000 ka; dry nodes are dormant '
                'and get their factory back when they flood, each factory '
                'is barred below the depth where its light factor falls to '
                '1e-6, production falls from 1 at 4 like neighbours to 1/7 '
                'at 10 (as the CarboCAT code), and the grid wraps',
        analog='Model Run 2 of CarboCAT (Burgess 2013, Computers & '
               'Geosciences 53, 129-140, Sect. 2.8.2 and Table 3): catch-up '
               'growth on rising limbs, water 15 to 35 m deep at the end, '
               'laterally discontinuous exposure surfaces, stratigraphic '
               'completeness 0.42 and progradation/aggradation ratio 0.10',
        check=('The log lists the factories (each with its light depth limit: euphotic 19.6 m, oligophotic 157.1 m, aphotic 3142.5 m, and its neighbour production 4/4/10) and ends with the volume of each: euphotic 0.008, oligophotic 0.748, aphotic 0.061 km3. check_examples.py counts the measures of Table 3 of Burgess (2013) as the CarboCAT code does and draws cycles.png (the facies laid at x = 2.5 km through time with the sea level, the water depth at the end). All the dry nodes keep their factory while dry and grow nothing, and no factory holds a node below its light limit. Through the run the platform grows in catch-up: the water at the end is 3.1 to 29.6 m deep (mean 15.0; Burgess: 15 to 35 m). The two large falls (286 and 398 ka) expose the whole platform; the fall at 862 ka exposes 0.98 of it and the one at 743 ka none, so the late exposure surfaces are discontinuous, as Burgess describes. The stratigraphic completeness (wet and held steps) is 0.29 (Burgess: 0.42) and the progradation/aggradation ratio 0.059 (Burgess: 0.10): the same kind of strata, aggradational and full of hiatuses, but with fewer depositional steps and fewer facies changes. Known differences from the CarboCAT code: it moves the automaton and grows at the water depth of the end of the step (one Euler step), here the start of the step with the growth integrated over it; a reflooded node keeps its factory for one step there before the rules apply, here the rules apply at once; and the random start differs. No number was tuned to close the gap.'),
        cellside=100.0,
        curves={'sealevel': ([[a, b] for a, b in zip(t, sea)],
                             'relative sea level (m) vs time (ka): '
                             '0.05 t + 20 sin(2 pi t / 500) + '
                             '5 sin(2 pi t / 150)')},
        maps={'bathymetry': ('BATHYMETRY', z)},
        toml=_sed([0.5, 0.25, 0.1], [0, 0, 0])
        + _time(1, 1000, 0, 'sealevel')
        + '[carbonatePlatform]\ninsolation = 2000\n'
        'edges = "wrap"\non_exposure = "dormant"\nrandom_seed = 1\n'
        + fac.format(n='euphotic', s=1, g=0.5, k=0.8)
        + fac.format(n='oligophotic', s=2, g=0.4, k=0.1)
        + fac.format(n='aphotic', s=3, g=0.1, k=0.005))


@example
def active_layer_ramp():
    """The baseline run of CarboKitten (Hidding et al. 2026, Fig. 5 and
    Sect. 5.4.1; its ALCAP example input): three factories on a ramp with
    the active layer"""
    t = np.arange(0, 1001, 1.0)
    sea = 4 * np.sin(2 * np.pi * t / 200) + 0.05 * t
    x = (np.arange(100) + 0.5) * 150.0
    z = np.repeat((-x / 300.0)[:, None], 50, axis=1)
    fac = ('[[carbonatePlatform.factory]]\nname = "{n}"\nsediment = {s}\n'
           'max_rate = {g:g}  # m/ka\nextinction = {k:g}  # 1/m\n'
           'saturation = 60\nslope_transport = {d:g}  # m/ka ({y:g} m/yr)\n')
    return dict(
        title='Carbonate ramp with an active layer',
        process='the three factories of Hidding et al. (2026: 0.5, 0.4 and '
                '0.1 m/ka, k 0.8, 0.1 and 0.005 1/m, saturation 60 W/m2, '
                'insolation 400) on a ramp falling 1 m in 300 m (100 x 50 '
                'cells of 150 m); the sea level swings 4 m over 200 ka on '
                'subsidence of 0.05 m/ka, 1000 steps of 1 ka; what the '
                'factories make and 0.05 m/ka of the deposit broken down '
                'under water go into the active layer, move down the slope '
                '(50, 25 and 12.5 m/yr per unit slope) and settle with a '
                'half-life of 0.1 ka; the grid is mirrored in x and '
                'periodic in y (a strip of coast)',
        analog='the baseline run of CarboKitten (Hidding et al. 2026, '
               'Geosci. Model Dev. 19, 6207-6229, Fig. 5 and Sect. 5.4.1; '
               'the ALCAP example input of the CarboKitten code): a '
               'platform builds out over the ramp with a sloping, '
               'aphotic-dominated flank',
        check=('The log lists the factories with their active-layer settings and the edges (mirror in x, wrap in y) and ends with the volume of each (euphotic 1.034, oligophotic 2.458, aphotic 1.514 km3) and the active-layer totals: 4.405 km3 taken back from the deposit, 9.408 km3 settled, 0.002 km3 loose at the end, at most 58 transport sub-steps in a step. check_examples.py checks the mass of the active layer (made 5.006 + taken back 4.405 = settled 9.408 + loose 0.002 km3, difference 4e-6), compares the loose layer with (r + P) t / ln 2 (both 14.6 mm on the wet nodes in the second half, twice the 7.2 mm of the breakdown alone), so that the floor diffuses with D = d C of 730, 365 and 182 m2/ka for the three factories, and draws ramp.png (the section along the middle row with the dominant sediment of the layers, and what is made against the net deposit by water depth). A flat-topped platform grows at the landward end and keeps up with the sea (1.4 m of water on its top at the end), with a margin at x = 8.0 km and a flank dipping 2.5 degrees (the ramp: 0.19); the top is a mosaic of euphotic and oligophotic sediment, the flank and the toe that builds out over the ramp are oligophotic and aphotic. The active layer moves sediment from the shallows to the flank: the water 0-10 m deep makes 2.910 km3 and keeps 2.797 km3, the deeper zones receive more than they make (10-30 m 0.929 -> 0.981, 30-60 m 0.927 -> 0.978, > 60 m 0.207 -> 0.214 km3). Differences from the CarboKitten run: 1 ka steps instead of 0.2 ka (output size; the automaton moves 1000 times instead of 5000), production and settling integrated within the step instead of added once, and the deposit itself read for breakdown instead of a sediment buffer; the edges are theirs (mirrored in x, periodic in y); no number was tuned.'),
        cellside=150.0,
        curves={'sealevel': ([[a, b] for a, b in zip(t, sea)],
                             'relative sea level (m) vs time (ka): '
                             '4 sin(2 pi t / 200) + 0.05 t')},
        maps={'bathymetry': ('BATHYMETRY', z)},
        toml=_sed([0.5, 0.25, 0.1], [0, 0, 0])
        + _time(1, 1000, 0, 'sealevel')
        + '[carbonatePlatform]\ninsolation = 400\n'
        'edges = ["mirror", "wrap"]  # x, y: a strip of coast\n'
        'random_seed = 1\nsettling_half_life = 0.1  # ka (100 yr)\n'
        'breakdown_rate = 0.05  # m/ka (50 m/Myr)\n'
        + fac.format(n='euphotic', s=1, g=0.5, k=0.8, d=50000, y=50)
        + fac.format(n='oligophotic', s=2, g=0.4, k=0.1, d=25000, y=25)
        + fac.format(n='aphotic', s=3, g=0.1, k=0.005, d=12500, y=12.5))


@example
def trade_wind_atoll():
    """Our own set-up: a subsiding volcanic cone in a greenhouse world, the three factories with the active layer and a trade-wind
    drift to the west"""
    t = np.arange(0, 1001, 1.0)
    sea = (0.03 * t + 10 * np.sin(2 * np.pi * t / 100)
           + 5 * np.sin(2 * np.pi * t / 405))
    c = (np.arange(80) + 0.5) * 100.0 - 4000.0
    r = np.hypot(c[:, None], c[None, :])
    z = np.maximum(-3.0 - 0.1 * np.maximum(r - 1500.0, 0.0), -300.0)
    fac = ('[[carbonatePlatform.factory]]\nname = "{n}"\nsediment = {s}\n'
           'max_rate = {g:g}  # m/ka\nextinction = {k:g}  # 1/m\n'
           'saturation = 60\nmax_depth = "light"\n'
           'slope_transport = {d:g}  # m/ka ({y:g} m/yr)\n'
           'drift_speed = {a:.1f}  # m/ka: {b:g} m/yr at the peak\n'
           'drift_decay = 0.0361  # 1/m: fastest at 20 m\n'
           'drift_direction = 270  # towards the west\n')
    # Table 4 gives the peak speed; the peak of e^-x tanh x (x = 0.7218)
    peak = math.exp(-0.7218) * math.tanh(0.7218)
    return dict(
        title='Trade-wind atoll on a subsiding cone',
        process='a volcanic cone (a flat top 3 m deep and 1.5 km in radius, '
                'flanks of 5.7 degrees to a 300 m deep floor; 80 x 80 cells of '
                '100 m) subsides 0.03 m/ka under greenhouse eustatic cycles '
                'of 10 m over 100 ka and 5 m over 405 ka, 1000 ka in steps '
                'of 2 ka; the three light factories of Hidding et al. (2026), '
                'dormant on dry nodes and barred below their light '
                'limits, feed an active layer (half-life 0.1 ka, breakdown '
                '0.05 m/ka) that moves down the slope (20, 10 and 50 m/yr '
                'per unit slope) and drifts west with the trade-wind '
                'waves (at most 2, 0.5 and 2 m/yr, at 20 m of water)',
        analog='our own set-up, not a published run; the rates are those '
               'published for CarboKitten (Hidding et al. 2026, Table 4 '
               'and Fig. 15: an atoll under a westward wave drift, whose '
               'windward side grows steeper and richer in euphotic '
               'sediment) and the '
               'factories of Burgess (2013); subsidence of the size of the '
               '1.3 to 1.4 km of shallow-water limestone laid on the basalt '
               'of Enewetak since the Eocene (Ladd et al. 1953, Schlanger '
               '1963), about 0.03 m/ka; eustatic cycles of the size given '
               'for greenhouse times, a few to about 20 m on the '
               'eccentricity periods (Sames et al. 2016, Palaeogeogr. '
               'Palaeoclimatol. Palaeoecol. 441, 393-411)',
        check=('The log lists the factories with their drift and ends with the volume of each (euphotic 0.054, oligophotic 0.517, aphotic 1.845 km3) and the active-layer totals (2.953 km3 taken back, 5.368 km3 settled, 0.001 km3 loose at the end, at most 726 transport sub-steps in a step). check_examples.py checks the mass of the active layer (made 2.416 + taken back 2.953 = settled 5.368 + loose 0.001 km3), that every dry node keeps its factory through the lows (11 to 14 % of the grid dry at each), compares the leeward (west) and windward (east) halves and draws atoll.png (a west-east section through the centre with the dominant sediment, and the water depth at the last highstand). The cone grows a flat platform that keeps up with the cycles (at most 4.2 m of water over it at the highstand of 926 ka, sea 42.6 m; the run ends 11.7 m lower, so its top is then dry). The drift to the west makes the windward flank steeper than the leeward one (9.8 against 8.0 degrees; the cone 5.7) and builds the leeward flank further out, with 34.7 m of deposit on the west rim of the volcanic top against 31.8 m on the east rim and 1.230 against 1.186 km3 in the two halves; these agree with the atoll of Hidding et al. (2026, Fig. 15: a steeper windward side). Unlike their run, the euphotic sediment is not more common on the windward side (3 % of the west half, 2 % of the east): here it grows on the top, where the drift carries it west. Most of the deposit is aphotic (75 to 78 %) because the cone flanks are far larger than the top. No number was tuned.'),
        cellside=100.0,
        curves={'sealevel': ([[a, b] for a, b in zip(t, sea)],
                             'relative sea level (m) vs time (ka): '
                             '0.03 t + 10 sin(2 pi t / 100) + '
                             '5 sin(2 pi t / 405)')},
        maps={'bathymetry': ('BATHYMETRY', z)},
        toml=_sed([0.5, 0.25, 0.1], [0, 0, 0])
        + _time(2, 500, 0, 'sealevel')
        + '[carbonatePlatform]\ninsolation = 400\nedges = "closed"\n'
        'on_exposure = "dormant"\nrandom_seed = 1\n'
        'settling_half_life = 0.1  # ka (100 yr)\n'
        'breakdown_rate = 0.05  # m/ka (50 m/Myr)\n'
        + fac.format(n='euphotic', s=1, g=0.5, k=0.8, d=20000, y=20,
                     a=2000 / peak, b=2)
        + fac.format(n='oligophotic', s=2, g=0.4, k=0.1, d=10000, y=10,
                     a=500 / peak, b=0.5)
        + fac.format(n='aphotic', s=3, g=0.1, k=0.005, d=50000, y=50,
                     a=2000 / peak, b=2))


@example
def keep_up_factory_statistics():
    """Model Run 1 of Burgess (2013): the set-up of example 93 under a
    constant eustatic sea level, with the facies statistics in the log"""
    # as exposed_factory_cycles, without the eustatic sinusoids: the
    # relative sea level rises with the subsidence of 50 m/Myr only
    t = np.arange(0, 1001, 1.0)
    sea = 0.05 * t
    z = np.full((50, 50), -2.0)
    fac = ('[[carbonatePlatform.factory]]\nname = "{n}"\nsediment = {s}\n'
           'max_rate = {g:g}  # m/ka\nextinction = {k:g}  # 1/m\n'
           'saturation = 300\nmax_depth = "light"\n'
           'neighbour_production = [4, 4, 10]\n')
    return dict(
        title='Keep-up factories and their facies statistics',
        process='the three carbonate factories of Burgess (2013, Table 2) '
                'as in example 93 (50 x 50 cells starting 2 m deep, dormant '
                'dry nodes, light depth limits, production by like '
                'neighbours, a wrapped grid; dry nodes found at the sea level of '
                'the end of the step, after its subsidence, as the CarboCAT '
                'code orders it), under a relative sea level '
                'that rises 0.05 m/ka (subsidence) with no eustatic change, '
                'for 1000 ka in steps of 1 ka; the log ends with the facies '
                'statistics of the deposition (statistics = true)',
        analog='Model Run 1 of CarboCAT (Burgess 2013, Computers & '
               'Geosciences 53, 129-140, Sect. 2.8.1, Fig. 5 and 11 and '
               'Table 3): keep-up accumulation, about 500 of the 2500 cells '
               'held by each factory, progradation/aggradation ratio 0.20, '
               'stratigraphic completeness 0.55, unit thicknesses at the '
               'centre not exponential (Kolmogorov-Smirnov p 0.000)',
        check=('The log lists the factories (dry nodes dormant, found at the sea level of the end of the step) and ends with the volume of each (euphotic 0.586, oligophotic 0.523, aphotic 0.185 km3) and the facies statistics: the spatial entropy of the factory map falls from 0.740 at the random start to a mean of 0.356 over the steps (Burgess, Sect. 2.8.1: from 0.7 to a time average of 0.36), stratigraphic completeness 0.530 (Burgess: 0.55), progradation/aggradation 0.2017 (Burgess: 0.2026), the transition probabilities with and without the steps of no deposit, and the 105 facies units at the centre node (mean 0.49 m, largest 3.1 m) against an exponential of the same mean: Kolmogorov-Smirnov D 0.133, p 0.046, so not exponential at the 10 % level (Burgess: p 0.000, not exponential). Against 5000 shuffled successions (Burgess 2016) the 105 units show no evidence of order, in facies (Markov metric m 0.127, pm 0.245) or in thickness (runs metric r 1.390, pr 0.490): with constant eustasy the automaton alone makes no cycles at a node. check_examples.py repeats these lines and draws stats.png: the factories share the grid in a dynamic balance (in the second half on average 503 euphotic, 437 oligophotic and 381 aphotic nodes of 2500; Burgess, Fig. 5: about 500 each), the facies laid along y = 25 interfinger, and the unit thicknesses have too few thin beds against the exponential, as Burgess finds (Fig. 11). The platform keeps up: at the end the water is 0 to 12.5 m deep (mean 0.24 m). The dry nodes must be found after the step\'s subsidence (exposure_at = "end"): with the default (the start of the step) a node kept up to sea level counts as dry in every step, is left out of the automaton and never changes, so the euphotic factory takes 1495 of the nodes and the progradation/aggradation ratio falls to 0.014. No number was tuned; the random start differs from CarboCAT\'s.'),
        cellside=100.0,
        curves={'sealevel': ([[a, b] for a, b in zip(t, sea)],
                             'relative sea level (m) vs time (ka): 0.05 t')},
        maps={'bathymetry': ('BATHYMETRY', z)},
        toml=_sed([0.5, 0.25, 0.1], [0, 0, 0])
        + _time(1, 1000, 0, 'sealevel')
        + '[carbonatePlatform]\ninsolation = 2000\n'
        'edges = "wrap"\non_exposure = "dormant"\n'
        'exposure_at = "end"  # as CarboCAT: after the step\'s subsidence\n'
        'random_seed = 1\nstatistics = true  # facies statistics in the log\n'
        + fac.format(n='euphotic', s=1, g=0.5, k=0.8)
        + fac.format(n='oligophotic', s=2, g=0.4, k=0.1)
        + fac.format(n='aphotic', s=3, g=0.1, k=0.005))


@example
def onshore_island_progradation():
    """Self-organised islands from onshore transport, after Xi and Burgess
    (2022, Case 5): the factories of example 96 on their 20 x 6 km ramp,
    half of what they make carried landward along refracted paths"""
    t = np.arange(0, 2001, 1.0)
    sea = 0.05 * t
    nx, ny = 30, 100
    # a low-angle ramp, 4 m deep at the seaward edge (y = 0) to 0.5 m at
    # the landward edge (our choice: Xi and Burgess give no depths; from
    # 20 m the factories of Burgess (2013) settle near 15 m, a stable
    # subtidal state, and never reach the peritidal zone)
    z = np.tile(-(4.0 - 3.5 * np.arange(ny) / (ny - 1)), (nx, 1))
    fac = ('[[carbonatePlatform.factory]]\nname = "{n}"\nsediment = {s}\n'
           'max_rate = {g:g}  # m/ka\nextinction = {k:g}  # 1/m\n'
           'saturation = 300\nmax_depth = "light"\n'
           'neighbour_production = [4, 4, 10]\n'
           'transport_fraction = 0.5  # Xi and Burgess (2022)\n'
           'grain_size = 0.0005  # m: entrainment threshold 4.1 Pa\n'
           'repose_angle = 30  # deg (Warrlich et al. 2002, eq. 20)\n')
    return dict(
        title='Islands built by onshore transport',
        process='the three carbonate factories of Burgess (2013) as in '
                'example 96, on a 6 x 20 km ramp of 30 x 100 cells of 200 m '
                '(landward +y, 4 m to 0.5 m deep), subsidence 0.05 m/ka and '
                'no eustatic change for 2000 ka in steps of 1 ka; no growth '
                'in water under 1 m (shallowest_production); half of what '
                'each factory makes is carried landward along paths bent '
                'by Snell\'s law (onshore_transport = "refracted", '
                'sensitivity 5) where the waves entrain it (a surface flow '
                'stress of 10 Pa decaying over 2 m against the threshold of '
                '0.5 mm grains, Warrlich et al. 2002, eq. 20: water under '
                'about 1.8 m) and laid where the water is shallower than a '
                'depth drawn about 0.5 m; the facies statistics, with '
                'deposits in water under 1 m classed intertidal and above '
                'sea level supratidal (tidal_range), are in the log',
        analog='Xi and Burgess (2022, Sedimentology 69, 1769-1788), Case 5 '
               '(Table 1: subsidence 50 m/Myr, cellular automaton on, '
               'onshore transport with wave refraction, F = 5, no '
               'diffusion; 100 x 30 cells of 200 m, 2000 steps of 1 ka): '
               'islands prograde over the platform and the section at its '
               'centre has ordered facies (Table 2: pm 0.000) but no '
               'thickness order (pr 0.556); spatial entropy 0.082, '
               'completeness 0.27 (Table 1)',
        check=("The log lists the factories with their transport (half carried, 0.5 mm grains, repose 30 deg) and ends with their volumes (euphotic 4.658, oligophotic 5.339, aphotic 1.597 km3), the volume carried onshore (3.855 km3) and the facies statistics with the peritidal classes of Xi and Burgess (2022): completeness 0.547, progradation/aggradation 0.158, spatial entropy of the factory map 0.347 on average, and at the centre node (x 3 km, y 10 km, their section) 148 units whose facies show very strong evidence of order (Markov metric m 0.327, pm 0.0000; Xi and Burgess, Case 5: pm 0.000) and whose thicknesses do not (runs metric r 1.358, pr 0.695; Case 5: pr 0.556). check_examples.py repeats these lines and draws islands.png: in the second half 59 % of the deposit is laid subtidally and 41 % intertidally, almost none supratidally (Xi and Burgess: supratidal deposition is rare); at the end 35 % of the grid is intertidal, in patches that nucleate, migrate and are buried again (the depth class against time along x = 3 km), and the seaward edge deepens to 79 m. The same run without onshore transport (in scratch) also orders the facies, more weakly (m 0.186, pm 0.006, pr 0.984): there the platform top hovers at the 1 m limit of production and alternates between subtidal and intertidal by itself; it is not Xi and Burgess's Case 1, which has downslope transport and is disordered (pm 0.965). The spatial entropy (0.35) and completeness (0.55) are higher than theirs (Case 5: 0.082 and 0.27): their entropy is of the facies map with the peritidal classes, ours of the factory map, and their factory rates, light and automaton settings are not published, so ours are those of Burgess (2013). Our choices, not given by the paper: the ramp (4 m to 0.5 m; from a ramp 20 m deep these factories settle near 15 m and never reach the peritidal zone) and the wave entrainment (a surface flow stress of 10 Pa decaying over 2 m: water under about 1.8 m gives up its sediment; with all production carried from any depth the platform top only kept half of what it made and slowly drowned). Neither was fitted to the targets."),
        cellside=200.0,
        curves={'sealevel': ([[a, b] for a, b in zip(t, sea)],
                             'relative sea level (m) vs time (ka): 0.05 t')},
        maps={'bathymetry': ('BATHYMETRY', z)},
        toml=_sed([0.5, 0.25, 0.1], [0, 0, 0])
        + _time(1, 2000, 0, 'sealevel')
        + '[carbonatePlatform]\ninsolation = 2000\n'
        'edges = ["wrap", "mirror"]  # periodic along strike\n'
        'on_exposure = "dormant"\nexposure_at = "end"\n'
        'random_seed = 1\nstatistics = true\n'
        'shallowest_production = 1  # m: none in the intertidal zone\n'
        'tidal_range = 1            # m: statistics class shallower deposits\n'
        '                           #   as intertidal, emerged as supratidal\n'
        'onshore_transport = "refracted"\nonshore_direction = "north"\n'
        'refraction_sensitivity = 5\nwave_length = 50  # m\n'
        'deposit_depth = [0.5, 0.25]  # m, from Xi and Burgess Fig. 1C\n'
        'flow_stress = 10           # Pa at the surface (our choice) ...\n'
        'flow_stress_depth = 2      # m: ... so only water under about\n'
        '                           #   1.8 m gives up its sediment\n'
        + fac.format(n='euphotic', s=1, g=0.5, k=0.8)
        + fac.format(n='oligophotic', s=2, g=0.4, k=0.1)
        + fac.format(n='aphotic', s=3, g=0.1, k=0.005))

# Relative sea level of Morley et al. (2021) as Henglai et al. (2024, Fig. 3)
# show it for the Sarawak Basin: the tabulation of Hidding et al. (2026,
# research-paper repository, data/Morley_2021.txt), rows from 11.31 to
# 15.62 Ma; our own trace of Henglai's Fig. 3 agrees with it to 3 m on 147
# of 185 rows (median 0.9 m)
MORLEY_2021 = [  # age (Ma), sea level (m)
    (11.31, 21.603), (11.44, 19.04), (11.46, 16.257), (11.51, 2.9045),
    (11.52, 5.6141), (11.529, 8.2504), (11.53, 13.499), (11.629, 14.158),
    (11.63, 16.452), (11.66, 19.162), (11.72, 21.798), (11.86, 24.068),
    (12.03, 23.971), (12.05, 22.482), (12.13, 19.626), (12.18, 16.94),
    (12.2, 14.255), (12.22, 11.57), (12.25, 8.9094), (12.28, 6.1267),
    (12.42, 3.6124), (12.47, 16.989), (12.478, 1.1958), (12.48, 14.255),
    (12.49, 19.601), (12.51, 22.286), (12.54, 25.02), (12.57, 27.705),
    (12.61, 30.366), (12.66, 33.027), (12.72, 35.883), (12.78, 37.567),
    (12.79, 39.74), (12.81, 42.327), (12.82, 34.565), (12.84, 31.831),
    (12.85, 29.097), (12.889, 21.115), (12.89, 23.824), (12.9, 18.405),
    (12.909, 15.769), (12.91, 26.387), (13.03, 28.56), (13.04, 26.656),
    (13.06, 24.019), (13.15, 21.359), (13.16, 18.698), (13.17, 16.086),
    (13.18, 13.377), (13.2, 10.838), (13.209, 23.971), (13.21, 26.753),
    (13.22, 29.341), (13.23, 32.124), (13.238, 34.711), (13.24, 37.469),
    (13.25, 40.081), (13.26, 42.864), (13.29, 45.5), (13.36, 48.088),
    (13.49, 47.746), (13.5, 45.72), (13.51, 43.035), (13.53, 40.35),
    (13.55, 37.665), (13.57, 29.878), (13.59, 32.465), (13.61, 35.102),
    (13.69, 37.689), (13.74, 40.374), (13.79, 43.059), (13.86, 52.994),
    (13.868, 45.744), (13.87, 50.724), (14.04, 43.938), (14.088, 46.477),
    (14.09, 54.532), (14.12, 57.461), (14.31, 58.462), (14.52, 59.756),
    (14.56, 57.925), (14.6, 59.536), (14.62, 55.02), (14.66, 52.36),
    (14.69, 49.65), (14.79, 46.941), (14.82, 44.426), (14.849, 49.65),
    (14.85, 52.335), (14.859, 41.936), (14.86, 55.069), (14.92, 57.803),
    (14.95, 60.659), (14.99, 58.926), (15.06, 56.021), (15.07, 53.287),
    (15.09, 50.578), (15.1, 47.917), (15.12, 45.232), (15.19, 42.693),
    (15.21, 40.325), (15.26, 45.281), (15.27, 58.926), (15.29, 47.917),
    (15.298, 50.626), (15.3, 56.778), (15.33, 54.19), (15.39, 51.798),
    (15.48, 48.918), (15.55, 46.233), (15.62, 43.547),
]


@example
def central_luconia_platform():
    """The validation case of CarboKitten (Hidding et al. 2026, Sect. 4 and
    Table 3): a Middle Miocene isolated platform of Central Luconia
    (Henglai et al. 2024), with the set-up the CarboSeis paper lists for it
    (Li and AlKawai 2026, Table 9)"""
    # 70 x 50 cells of 100 m (the published grid is 140 x 100 of 50 m),
    # periodic. A pre-run of 500 ka grows a dome (top +45 m, radius
    # 0.2 x 5 km = 1 km, flanks 0.1, floor -70 m) under a sea level of
    # 30 + 30 sin(2 pi t / 200 ka) and 10 m/Myr of subsidence; the main run
    # then covers 15.48 to 11.48 Ma under the Morley curve and 150 m/Myr of
    # subsidence (put into the relative sea level, no transport of the
    # floor), 1 ka steps (published 400 yr), the automaton every 4 ka (10
    # steps of 400 yr). Factories of Table 9: euphotic 1800 and oligophotic
    # 800 m/Myr, k 0.6 and 0.1 1/m, I_k 60 W/m2, insolation 400; pelagic
    # 8 per Myr per m of water, k 0.6, outside the automaton; breakdown
    # 50 m/Myr, settling 100 yr, transport 2 m/yr for all
    t = np.arange(0, 4501, 1.0)
    age = np.array([a for a, _ in MORLEY_2021])
    lev = np.array([b for _, b in MORLEY_2021])
    pre = 30 + 30 * np.sin(2 * np.pi * t / 200) + 0.01 * t
    main = (np.interp(15.48 - (t - 500) / 1000, age, lev) + 5
            + 0.15 * (t - 500))
    sea = np.where(t <= 500, pre, main)
    x = (np.arange(70) + 0.5) * 100.0
    y = (np.arange(50) + 0.5) * 100.0
    d = np.hypot(x[:, None] - 3500, y[None, :] - 2500)
    z = np.maximum(-70.0, 45.0 - 0.1 * np.maximum(d - 1000.0, 0.0))
    fac = ('[[carbonatePlatform.factory]]\nname = "{n}"\nsediment = {s}\n'
           'max_rate = {g:g}  # {u}\nextinction = {k:g}  # 1/m\n'
           'saturation = 60\nslope_transport = 2000  # m/ka (2 m/yr)\n')
    return dict(
        title='Central Luconia isolated platform',
        process='the validation case of CarboKitten: euphotic (1.8 m/ka, '
                'k 0.6 1/m) and oligophotic (0.8 m/ka, k 0.1 1/m) factories '
                'in the automaton and a pelagic factory (0.008 per ka per m '
                'of water) outside it, insolation 400 W/m2, breakdown '
                '0.05 m/ka, settling half-life 0.1 ka and 2 m/yr transport '
                '(Li and AlKawai 2026, Table 9); a 500 ka pre-run grows a '
                'dome (top +45 m, radius 1 km, flanks 0.1, floor -70 m) '
                'under 30 + 30 sin(2 pi t / 200) m, then 4000 ka (15.48 to '
                '11.48 Ma) under the sea level of Morley et al. (2021) and '
                '150 m/Myr of subsidence; 70 x 50 cells of 100 m, periodic, '
                '1 ka steps, the automaton every 4 ka',
        analog='Middle Miocene platform of Central Luconia, offshore '
               'Malaysia (Cycle IV; Henglai et al. 2024, Mar. Petrol. Geol. '
               '163, 106763): five zones, about 650 m of carbonate in well '
               'D, a platform of about 30 km2 that backsteps to a pinnacle '
               'and drowns about 12 Ma; CarboKitten reproduces five '
               'parasequences, the pinnacle and about 550 m (Hidding et al. '
               '2026, Geosci. Model Dev. 19, 6207-6229, Fig. 7)',
        check=("The log lists the three factories and ends with their volumes (euphotic 1.983, oligophotic 2.388, pelagic 4.859 km3) and the active layer: what the factories made plus what breakdown took back (9.231 + 7.527 km3) equals what settled plus what is loose at the end (16.757 + 0.0005 km3). check_examples.py compares the main run with Henglai et al. (2024) and CarboKitten (Hidding et al. 2026, Sect. 4): 551 m are laid at the centre from 15.48 to 11.48 Ma (CarboKitten about 550 m; Henglai about 650 m in well D); the platform top (water under 20 m) shrinks from 9.8 to 4.0 km2, so the margins backstep to a pinnacle as Henglai's seismic shows (their top is larger, about 30 km2, on a 35 km2 grid here); the top is exposed at the falls of the Morley curve (18 falls expose most of it, Henglai: five zones bounded by partly exposed intervals); the top is euphotic and oligophotic (0.44 and 0.47), the slope and basin pelagic (0.95), and the flanks reach 32 deg. The platform does not drown: it keeps up to the end (water 0 m at 11.48 Ma), while Henglai date the drowning to about 12 Ma and put it down to more tectonic subsidence there than under the other Luconia platforms, which the uniform 150 m/Myr of the published set-up leaves out. luconia.png shows the section through the centre (dominant factory in 20 ka packages, 1 Myr lines) and the sea-level curve. No number was tuned; the grid is coarser (100 m) and the steps longer (1 ka) than published."),
        cellside=100.0,
        curves={'sealevel': ([[a, round(b, 4)] for a, b in zip(t, sea)],
                             'relative sea level (m) vs time (ka): pre-run '
                             '30 + 30 sin(2 pi t / 200) + 0.01 t to 500 ka, '
                             'then the Morley et al. (2021) curve at age '
                             '15.48 - (t - 500) / 1000 Ma + 5 + '
                             '0.15 (t - 500)')},
        maps={'bathymetry': ('BATHYMETRY', z)},
        toml=_sed([0.5, 0.25, 0.1], [0, 0, 0])
        + _time(1, 4500, 0, 'sealevel')
        + '[carbonatePlatform]\ninsolation = 400\n'
        'edges = "wrap"\nrandom_seed = 1\ncellular_every = 4  # ka\n'
        'settling_half_life = 0.1  # ka (100 yr)\n'
        'breakdown_rate = 0.05  # m/ka (50 m/Myr)\n'
        + fac.format(n='euphotic', s=1, g=1.8, u='m/ka', k=0.6)
        + fac.format(n='oligophotic', s=2, g=0.8, u='m/ka', k=0.1)
        + fac.format(n='pelagic', s=3, g=0.008, u='per ka per m of water',
                     k=0.6)
        + 'cellular = false\npelagic = true\n')



@example
def luconia_platform_seismic():
    """Example 97 taken to seismic ([carbonatePlatform.seismic]): the base
    case of CarboSeis (Li and AlKawai 2026), whose forward run is the same
    CarboKitten Luconia case"""
    e = dict(EX['central_luconia_platform']())
    # texture shares of their Table 2 (shallow, mid, deep); their fourth
    # facies, oligophotic sediment moved after breakdown, is not kept apart
    # here (it settles as oligophotic)
    tex = {'euphotic': ([0.7, 0.3, 0, 0, 0, 0], [0.4, 0.3, 0.3, 0, 0, 0],
                        [0, 0, 0.5, 0.5, 0, 0]),
           'oligophotic': ([0, 0.5, 0.5, 0, 0, 0], [0, 0, 0.6, 0.4, 0, 0],
                           [0, 0, 0, 0.4, 0.6, 0]),
           'pelagic': ([0, 0, 0, 0.4, 0.4, 0.2], [0, 0, 0, 0.3, 0.4, 0.3],
                       [0, 0, 0, 0.1, 0.4, 0.5])}
    toml = e['toml']
    for n, (a, b, c) in tex.items():
        key = f'name = "{n}"\n'
        v = lambda x: '[' + ', '.join(f'{y:g}' for y in x) + ']'
        toml = toml.replace(key, key + f'textures_shallow = {v(a)}\n'
                            f'textures_mid = {v(b)}\n'
                            f'textures_deep = {v(c)}\n')
    toml = toml.replace(
        'breakdown_rate = 0.05  # m/ka (50 m/Myr)\n',
        'breakdown_rate = 0.05  # m/ka (50 m/Myr)\n'
        '[carbonatePlatform.seismic]\n'
        'section_row = 25  # through the centre of the platform\n'
        'start_time = 500  # ka: the main run; the dome of the pre-run is '
        'the basement\n'
        'water_depth = 100  # m\noverburden = 2000  # m\n'
        'frequency = 30  # Hz\ntrace_spacing = 25  # m\n')
    e.update(
        title='Luconia platform to seismic',
        process='example 97 (the Central Luconia case of CarboKitten) with '
                'the dip section through the centre of the platform taken '
                'to seismic as in CarboSeis (Li and AlKawai 2026), from the '
                'start of the main run (the dome of the pre-run is the '
                'basement): '
                'textures by factory and water-depth class (their Table '
                '2), compaction by texture under 2000 m of clastics and '
                '100 m of water, meteoric and burial diagenesis, an '
                'inclusion model with Gassmann brine (Tables 3-4), an '
                'earth model on a 1 m grid with 25 m traces and a 30 Hz '
                'Ricker by convolution and by point-spread imaging',
        analog='the base case of CarboSeis v0.1 (Li and AlKawai 2026, '
               'EGUsphere 10.5194/egusphere-2026-6612, Sect. 6.2 and its '
               'table of measures by zone): interior 550 m compacting to '
               '402 m, porosity 0.27 before and 0.21 after diagenesis, Vp '
               '4356 m/s, density 2.36 g/cm3, a positive top reflection of '
               '0.24 and flanks of 24 deg',
        check=('The log ends with the zone table of row 25 (also in output/carbonate_zones.csv). check_examples.py prints it beside the base case of CarboSeis (interior / margin / slope / basin, theirs in brackets) and draws seismic.png (impedance and dominant texture in depth, the level-1 and level-2 sections in time). The interior lays 550 m (550) that compact to 408 m (402); porosity 0.276 before diagenesis (0.273) and 0.215 after (0.211); Vp 4432 m/s (4356), density 2.35 g/cm3 (2.36); boundstone, grainstone and packstone 0.36, 0.37, 0.24 (0.36, 0.39, 0.20). The basin floor lays 150 m (161) of mudstone and argillaceous carbonate (0.40 and 0.49; 0.40 and 0.50) at porosity 0.104 (0.104) and density 2.52 (2.52). The top of the carbonate is a hard kick on every trace, reflection coefficient 0.245 in the interior (0.244; 0.247, 0.237, 0.239 on margin, slope and basin against 0.252, 0.239, 0.238) and level-1 amplitude 0.256 (0.248); point-spread imaging keeps 0.97 of it in the interior and 0.95 on the slope (1.00, 0.97). The dip of the top at the 90th percentile is 5.3 deg in the interior (5.2) but 29 and 33 deg on the margin and slope (23, 24). Differences: the forward run is that of example 97 (100 m cells instead of 50 m, 1 ka steps instead of 0.4 ka), so the zones hold 19, 6, 14 and 31 columns (22, 12, 63 and 43 of 50 m), the flanks are steeper, and the platform top sits closer to sea level (depositional water depth 0.02 m against 0.14 m), so more of the interior lies longer than 20 ka in the meteoric zone (0.89 against 0.27); the transported oligophotic facies is not kept apart. Our choices: the basin zone (top within 50 m of the deepest top), 200 m of basement under the dome of the pre-run (start_time = 500 ka), spikes on a 0.1 ms grid. No number was tuned.'),
        toml=toml)
    return e

SLOPE_CHECK = {
    'creep': ('The log ends with the landform-dynamics totals: creep moves 1.615 km3 and 0.178 km3 leaves over the rim. check_examples.py prints the crest of the middle profile, the hillslope gradients against the steady state of eq. 8 of Roering et al. (1999) with the soil flux U x from the divide (S = Sc^2 (sqrt(K^2 + (2 U x/Sc)^2) - K)/(2 U x)), the steepest gradient against the limit slope and the lowering against the uplift over the last 10 steps, and draws slope.png (the profile and the gradients against the two steady states). The ridge is in a steady state (lowering/uplift 0.999) and has the shape of the law: convex at the divide and nearly planar below, the gradient rising from 0.42 to 1.18, within 1.0 % of eq. 8 at every link but the one into the rim. The crest stands 311.8 m high against 311.2 m for eq. 8; with linear creep (the same K) the gradient would grow without bound and the crest would need 2039 m. The steepest gradient stays below the limit slope (1.18 against 1.25); only the link into the rim, held at base level, is steeper (1.33), where the law is capped at 0.95 of the limit (r^2).'),
    'apron': ('The log ends with the landform-dynamics totals: the rivers erode 574 km3 from the rising land and bring all of it to the sea; hyperpycnal flows carry 516 km3 of it down the sea floor. check_examples.py prints the deposit on the shelf, the slope and the basin floor (zones from the first surface; the slope is the sea floor steeper than half its 95th-percentile gradient) and draws slope.png (the deposit and a section along the canyon). The shelf keeps only 11 km3 (mean 56 m) and the slope 134 km3 (mean 127 m, most of it at the shelf edge and at the foot; its middle stays almost bare, 0-5 m): the flows bypass them. The basin floor takes 429 km3: the apron, thickest at the foot of the slope (mean 371 m over the first 10 km, at most 438 m) and thinning seaward to about 85 m at the closed edge of the grid. The shoreline advances 5 km. The slope hardly fails: 0.2 km3 in 20 node failures. Without plunging (plunging_concentration = 0, the same run otherwise), the river load spreads from the mouths, the slope takes 410 km3, oversteepens and fails (224 km3 in 10133 node failures), and the first 10 km of the basin floor get 89 km3 instead of 185 km3. The step is split into 128 parts (substeps) because each part lays its plunging load in one place: with one part the load makes piles more than 700 m thick that then fail (157 km3), and both change with the step (157, 97 and 19 km3 for steps of 10, 5 and 2.5 ka). With parts of 0.08 ka, steps of 5, 10 and 20 ka give the same apron within 1 %; with parts of 0.04 ka its first 10 km get 3 % less and the sea floor beyond 5 % more.'),
}


@example
def downslope_carried_facies():
    """Model Run 3 of Burgess (2013): the run of example 96 with part of
    what the euphotic and oligophotic factories make carried down the
    slope as facies of its own, by the steepest-slope flows of
    CarboCATLite (downslope_transport)"""
    e = dict(EX['keep_up_factory_statistics']())
    toml = e['toml'].replace(
        _sed([0.5, 0.25, 0.1], [0, 0, 0]),
        _sed([0.5, 0.25, 0.1, 0.5, 0.25], [0, 0, 0, 0, 0]))
    toml = toml.replace(
        'statistics = true  # facies statistics in the log\n',
        'statistics = true  # facies statistics in the log\n'
        'downslope_transport = true  # CarboCATLite, steepest slope\n'
        'downslope_keep = 0.5  # laid where the slope is gentle '
        '(CarboCATLite)\n'
        'downslope_stop = 0.01  # m: thinner flows are laid (CarboCATLite)\n')
    # shares carried: Burgess (2013, Table 2); gradients and the chance
    # to carry on: CarboCATLite's parameter file (its factories 1 and 2:
    # 0.3 and 0.2, which it multiplies by the cell side in km, here 0.1,
    # and uses as the drop that starts a flow and the slope it goes on)
    for n, frac, sed, grad in (('euphotic', 0.75, 4, 0.03),
                               ('oligophotic', 0.25, 5, 0.02)):
        key = f'name = "{n}"\n'
        toml = toml.replace(key, key + f'transport_fraction = {frac:g}  '
                            f'# Burgess (2013, Table 2)\n'
                            f'transported_sediment = {sed}\n'
                            f'transport_gradient = {grad:g}  # m/m '
                            f'(CarboCATLite: {grad * 10:g} x 0.1 km)\n'
                            f'start_drop = {grad:g}  # m (CarboCATLite)\n'
                            f'carry_on_chance = 0.7  # (CarboCATLite)\n')
    e.update(
        title='Carried facies down the steepest slope',
        process='the run of example 96 (the three factories of Burgess '
                '2013, Table 2, on 50 x 50 cells of 100 m with a wrapped '
                'grid, relative sea level rising 0.05 m/ka, 1000 ka in steps '
                'of 1 ka) with the steepest-slope transport of CarboCATLite '
                '(downslope_transport = true): 0.75 of what the '
                'euphotic and 0.25 of what the oligophotic factory make '
                '(Burgess 2013, Table 2) starts a flow where the drop to '
                'the lowest neighbour is over 0.03 and 0.02 m; the flow '
                'goes to the lowest neighbour while the slope is over 0.03 '
                'and 0.02 m/m or, at each try, with a chance of 0.7, and '
                'else '
                'lays half where it is, all when under 1 cm (CarboCATLite\'s '
                'parameter file); it is laid as sediments 4 and 5 and '
                'counted as facies of their own in the statistics',
        analog='Model Run 3 of CarboCAT (Burgess 2013, Computers & '
               'Geosciences 53, 129-140, Sect. 2.8.3, Fig. 8 and Table 2): '
               'the transported facies make up 10 % of the planform area and '
               'are thinner than those made in place; the '
               'progradation/aggradation ratio rises to 0.57 from 0.20 '
               'without transport',
        check=('The flows carry 0.46 km3 (euphotic 0.35, oligophotic '
               '0.11). Carried facies are 0.27 of the map over the steps, '
               'against the 10 % of the planform area of Burgess (2013, '
               'Model Run 3), and the progradation/aggradation ratio rises '
               'from 0.20 without transport (example 96) to 0.90, against '
               'his 0.57: the steepest-slope flows carry more than his '
               '2013 rule did. The flows themselves follow CarboCATLite: on '
               'its own state of this run at step 51, its transport and '
               'ours (10 seeds each) lay 87.7 and 87.8 m of the 94.8 m '
               'moved, 0.58 and 0.575 of it in water 0.05 to 0.2 m deep, '
               'and their mean deposit maps correlate at 0.95. No number '
               'is tuned: the shares are his, the gradients and the chance '
               'to carry on are CarboCATLite\'s'),
        toml=toml)
    return e


@example
def current_swept_horst():
    """Model run 1 of Masiero et al. (2020): an isolated platform on a
    horst swept by a current, with suspension, bedload and gravity flows
    (cross_platform_transport)"""
    # steps of 2 ka (theirs 1 ka, 'a trade-off between model resolution
    # and run time', Table 1; ours the same trade-off: the result is
    # written each step)
    dt, n = 2.0, 500
    t = np.arange(0, dt * n + 1, 1.0)
    # eustasy: a 120 m sawtooth of period 250 ka, slow fall over 200 ka
    # and fast rise over 50 ka (Fig. 7c; the 200/50 split is our reading),
    # plus regional subsidence of 180 m/My (their Table 1)
    ph = np.mod(t, 250.0)
    eus = np.where(ph < 200.0, -120.0 * ph / 200.0,
                   -120.0 + 120.0 * (ph - 200.0) / 50.0)
    sea = eus + 0.18 * t
    # horst (Fig. 7b): crest 25 m deep, 6 km wide across x, flanks down
    # to 70 m over 1 km; 80 x 81 cells of 200 m (16 x 16.2 km, Table 1)
    nx, ny = 80, 81
    x = (np.arange(nx) + 0.5) * 200.0 - 8000.0
    d = np.clip((np.abs(x) - 3000.0) / 1000.0, 0.0, 1.0)
    z = np.tile((-25.0 - 45.0 * d)[:, None], (1, ny))
    # fault motion as a rate map (Table 1, horst): the hanging walls sink
    # 1 km and the footwall rises 0.1 km over their 3 My, 0.333 and
    # 0.033 m/ka; across the 1 km flanks the rate changes linearly (our
    # choice: no fault slip, the map moves the floor)
    tect = np.tile((d - 0.1 * (1.0 - d))[:, None], (1, ny))
    fac = ('[[carbonatePlatform.factory]]\nname = "{n}"\nsediment = {s}\n'
           'transported_sediment = {ts}\n'
           'max_rate = {g:g}  # m/ka (Masiero et al., Table 2)\n'
           'extinction = {k:g}  # 1/m (2025 CarboCAT parameter file)\n'
           'saturation = {sat:g}  # W/m2 (idem)\nmax_depth = "light"\n'
           'transport_fraction = {tf:g}  # Masiero et al., Table 2 (run 1)\n'
           'grain_size = {D:g}  # m (Table 2)\n'
           'repose_angle = {a:g}  # degrees (2025 CarboCAT)\n')
    toml = (_sed([0.5, 0.1, 0.05, 0.5, 0.1, 0.05], [0] * 6)
            + _time(dt, n, 0, 'sealevel')
            + '[carbonatePlatform]\ninsolation = 2250  # W/m2 (2025 CarboCAT)\n'
            'edges = "mirror"\nrandom_seed = 1\nstatistics = true\n'
            'cross_platform_transport = true\n'
            'flow_stress = 20  # Pa at the surface (2025 CarboCAT)\n'
            'flow_stress_depth = 1000  # m: its damping of 0.001/m (idem)\n'
            'current_depth_limit = 10  # m (2025 CarboCAT)\n'
            'current_azimuth = 90  # to +x: west is windward\n'
            'current_azimuth_spread = 22.5  # degrees: spread of the 2025 '
            'CarboCAT current file\n'
            'suspension_grain_size = 0.00009  # m (Table 3)\n'
            + fac.format(n='reef', s=1, ts=4, g=4.5, k=0.16, sat=400,
                         tf=0.4, D=0.0005, a=20)
            + fac.format(n='interior1', s=2, ts=5, g=2.5, k=0.1, sat=60,
                         tf=0.85, D=0.0001, a=20)
            + fac.format(n='interior2', s=3, ts=6, g=2.5, k=0.06, sat=70,
                         tf=0.85, D=0.00005, a=5)
            + '[[tectonics]]\nfactor = -0.3333  # m/ka x map: hanging walls '
            'sink 1 km in 3 My, the footwall rises 0.1 km (Table 1)\n'
            'map = "{D}/maps/fault_motion.grid"\n')
    return dict(
        title='Current-swept platform on a horst',
        process='an isolated platform on a horst (crest 25 m deep, 6 km '
                'wide, basins 70 m deep; 80 x 81 cells of 200 m) under '
                'regional subsidence of 180 m/My and a 120 m sawtooth '
                'eustasy of period 250 ka, 1000 ka in steps of 2 ka, with '
                'the three factories of Masiero et al. (2020): reef, '
                'interior 1 and interior 2 (4.5, 2.5 and 2.5 m/ka, grains '
                '0.5, 0.1 and 0.05 mm, 0.4, 0.85 and 0.85 of what they make '
                'free to move) on the light curves of the 2025 CarboCAT; '
                'a current of 15 Pa (20 tanh(1)) sweeps east (spread '
                '22.5 degrees), none deeper than 10 m (2025 CarboCAT); the 0.05 mm grains '
                'go in suspension, the others as bedload, and become '
                'gravity flows where the slope stress beats the current '
                '(cross_platform_transport = true); the hanging walls sink '
                '0.333 m/ka and the footwall rises 0.033 m/ka (1 and 0.1 km '
                'in their 3 My). Our choices: the fault motion as a rate '
                'map (no fault slip), no wave '
                'energy limits and no pelagic factory, only the first '
                '1000 of their 3000 ka, in steps of 2 ka (theirs 1 ka)',
        analog='Model run 1 of the enhanced CarboCAT (Masiero et al. 2020, '
               'Computers & Geosciences 138, 104453, Sect. 2.2, Fig. 8, '
               'Tables 1-3): an isolated horst platform with high-stand '
               'shedding of fine-grained sediment into the leeward basin; '
               'with more sediment free to move (run 1b) the platform '
               'accumulates less and the basins receive more',
        check=('The current and the gravity flows entrain 17.7 km3 of the '
               '52.4 km3 made (reef 2.1, interior 1 5.1, interior 2 10.5); '
               'gravity flows lay 10.1 km3, 2.3 km3 leaves the grid. The '
               'horst stays an isolated platform, its top 150 to 180 m '
               'above the start level, the windward basin floor 300 to '
               '330 m below and the leeward one 65 to 170 m below, and '
               'it sheds to the leeward side: the leeward '
               'basin (x > 3 km) holds 8.3 km3 of carried sediment, the '
               'windward one 3.8 km3, and of the fine interior 2 grains '
               '(0.05 mm, in suspension) 5.8 against 2.7 km3 (Masiero et '
               'al.: high-stand shedding of fine-grained sediment into '
               'the leeward basin). Isolated build-ups rise from the '
               'leeward hanging-wall basin (their Fig. 8 caption: '
               'isolated pinnacle reefs on the hanging-wall basin). Not '
               'reproduced: the preferential reef growth on the windward '
               'crest (reef share 0.30 windward, 0.27 leeward), which '
               'their wave-energy limits make and this run leaves out. '
               'check_examples.py prints the volumes by zone and draws '
               'horst.png. No number is tuned: rates, grains and shares '
               'are theirs (Tables 1-3), light curves and current those '
               'of the 2025 CarboCAT'),
        cellside=200.0,
        curves={'sealevel': ([[a, b] for a, b in zip(t, sea)],
                             'relative sea level (m) vs time (ka): 120 m '
                             'sawtooth of 250 ka + 0.18 t')},
        maps={'bathymetry': ('BATHYMETRY', z),
              'fault_motion': ('TECTONICS', tect)},
        toml=toml)


@example
def backstepping_isolated_platform():
    """Our own backstepping case: a round isolated platform under a fast
    relative rise, three light factories after Wang, Burgess and Rankey
    (2026) and the 2025 CarboCAT parameter file, half of what each makes
    carried off by a current (platform_trajectory)"""
    # 300 steps of 10 ka (the step of the 2025 CarboCAT parameter file)
    dt, n = 10.0, 300
    # round platform 15 m deep at the centre to 100 m at the edge (Wang
    # et al. Methods); ours a quartic bell of radius 3.35 km
    nx = ny = 100
    c = (np.arange(nx) + 0.5) * 100.0 - 5000.0
    r = np.hypot(c[:, None], c[None, :])
    z = -(100.0 - 85.0 * np.exp(-(r / 3350.0) ** 4))
    fac = ('[[carbonatePlatform.factory]]\nname = "{n}"\nsediment = {s}\n'
           'transported_sediment = {ts}\n'
           'max_rate = {g:g}  # m/ka (2025 CarboCAT parameter file)\n'
           'extinction = {k:g}  # 1/m (Wang et al. 2026, Table 1)\n'
           'saturation = {sat:g}  # W/m2 ({why})\nmax_depth = "light"\n'
           'transport_fraction = 0.5  # 2025 CarboCAT parameter file\n'
           'grain_size = 0.00002  # m (idem)\n'
           'repose_angle = {a:g}  # degrees\n'
           'neighbour_production = [4, 7, 10]  # 4 to 10 like '
           'neighbours, best halfway (Burgess 2013 rules)\n')
    toml = (_sed([0.02] * 6, [0] * 6)
            + _time(dt, n, 0, 'sealevel')
            + '[carbonatePlatform]\ninsolation = 2250  # W/m2 (Wang et '
            'al. 2026, Table 1)\nedges = "mirror"\nrandom_seed = 1\n'
            'colonise_by = "production"  # open floor goes to the '
            'producer best suited to its depth\n'
            'covered_nodes = "recolonise"  # a producer buried by carried '
            'sediment must re-establish\n'
            'on_exposure = "empty"  # exposure kills marine producers\n'
            'exposure_at = "end"  # producers respond to the flooded '
            'floor\n'
            'platform_trajectory = true\n'
            'platform_top_rate = 0.1  # m/ka\n'
            'cross_platform_transport = true\n'
            'flow_stress = 20  # Pa at the surface\n'
            'flow_stress_depth = 1000  # m\n'
            'current_depth_limit = 10  # m (Wang et al. 2026, Table 1)\n'
            'current_azimuth = 0  # to +y: north\n'
            'current_azimuth_spread = 22.5  # degrees\n'
            + fac.format(n='factory1', s=1, ts=4, g=0.7, k=0.16, sat=400,
                         why='Wang et al. 2026, Table 1', a=20)
            + fac.format(n='factory2', s=2, ts=5, g=0.45, k=0.1, sat=60,
                         why='Wang et al. 2026, Table 1', a=20)
            + fac.format(n='factory3', s=3, ts=6, g=0.25, k=0.06,
                         sat=78.75,
                         why='their 70 under 2000 W/m2, as 78.75 under '
                             '2250', a=5)
            + '\n[[tectonics]]\nfactor = -0.04  # m/ka: 40 m/My of '
            'subsidence (2025 CarboCAT parameter file)\n'
            'map = "{D}/maps/subsidence.grid"\n')
    return dict(
        title='Backstepping isolated platform',
        process='a round isolated platform (15 m deep at the centre to '
                '100 m at the edge; 100 x 100 cells of 100 m) under a '
                'eustatic rise of 300 m and 40 m/My of subsidence in '
                '3000 ka (140 m/My relative), in steps of 10 ka; three '
                'light factories (0.70, 0.45 and 0.25 m/ka, the light '
                'curves of Wang, Burgess and Rankey 2026, Table 1) whose '
                'production scales with their like neighbours (4 to 10, '
                'best at 7); half of what each makes is carried by a '
                'current to the north (spread 22.5 degrees, none deeper '
                'than 10 m; cross_platform_transport = true) and what '
                'it carries is laid on the slope, none deleted; open floor '
                'goes to the factory that makes most at its depth, a '
                'producer buried by carried sediment must meet the '
                'colonise rule again, exposure empties a node; the '
                'platform top (water under 70 m, where the third factory '
                'makes 0.1 m/ka) and its backstep are tracked each step '
                '(platform_trajectory = true, our backstepping distance: '
                'the net move of the top when it moves in one direction). '
                'Our choices: the quartic bell of the initial floor, the '
                'third factory\'s light as an equal saturation under the '
                'one insolation, repose angles of 20, 20 and 5 degrees',
        analog='drowning of isolated carbonate platforms by backstepping '
               'under a fast relative rise with sediment exported from '
               'the platform top (Wang, Burgess and Rankey 2026, '
               'Communications Earth & Environment 7, 516; their forcing '
               'and factories, our physics and our backstepping metric)',
        check='one platform top of 35.8 km2 at 10 ka shrinks to 19.1 km2 '
              'at 500 ka, 14.4 at 1000 ka and 8.0 km2 at 3000 ka, its loss '
              'fastest at 750 ka (BsT 45 km2/My); the upcurrent (south) '
              'margin breaks into pinnacles (most areas 25 at 1640 ka, 9 '
              'at the end) while the top moves 1.66 km north, downcurrent '
              '(BsD 16.6 cells, BsM 0.075); 2.14 km3 is entrained, 0.28 '
              'km3 laid by gravity flows and none carried off the grid; '
              'the north flank is an apron of carried sediment of the '
              'first factory; a top survives at 3000 ka: the platform '
              'backsteps but does not drown in 3 My',
        cellside=100.0,
        curves={'sealevel': ([[0, 0], [3000, 300]],
                             'eustatic sea level (m) vs time (ka): a '
                             'steady rise of 300 m in 3000 ka')},
        maps={'bathymetry': ('BATHYMETRY', z),
              'subsidence': ('TECTONICS', np.ones_like(z))},
        toml=toml)


@example
def reef_rubble_ramp():
    """Our own set-up: the ramp of example 94 with a reef factory whose
    framework breaks down to rubble, tidal reworking above sea level and
    reef communities that are abandoned when they cannot keep growing"""
    t = np.arange(0, 1001, 1.0)
    sea = 4 * np.sin(2 * np.pi * t / 200) + 0.05 * t
    x = (np.arange(100) + 0.5) * 150.0
    z = np.repeat((-x / 300.0)[:, None], 50, axis=1)
    fac = ('[[carbonatePlatform.factory]]\nname = "{n}"\nsediment = {s}\n'
           'max_rate = {g:g}  # m/ka\nextinction = {k:g}  # 1/m\n'
           'saturation = 60\nslope_transport = {d:g}  # m/ka ({y:g} m/yr)\n')
    return dict(
        title='Reef and rubble ramp',
        process='the ramp, sea level and factories of example 94 (0.5, 0.4 '
                'and 0.1 m/ka, k 0.8, 0.1 and 0.005 1/m; 0.05 m/ka of the '
                'deposit broken down, half-life 0.1 ka) with three changes: '
                'what breaks down from the reef (euphotic) deposit joins a '
                'fourth factory, rubble, that makes nothing and moves at 5 '
                'm/yr per unit slope (breaks_down_to); breakdown and the '
                'active layer reach 1 m above sea level, the high-water '
                'line of a 2 m tidal range (reworked_above_sea); a reef node '
                'that makes less than 0.05 m/ka in a step is abandoned '
                '(abandon_below). Our choices: the tidal range, the rubble '
                'speed (a tenth of the reef sand), the abandonment rate (a '
                'tenth of the reef\'s peak rate)',
        analog='reef-derived rubble and sand aprons on the leeward side '
               'of reefs and in their back-reef (CarboKitten, Hidding et '
               'al. 2026: intertidal zone, disintegration transfer and '
               'automaton feedback; our own forms)',
        check=("The log lists the four factories (the reef with 'a wet node whose community would make under 0.05 m/ka empties' and 'breaks down to rubble', the rubble not cellular), the active layer reaching 1 m above sea level, and ends with what each made (reef 1.090, oligophotic 3.299, aphotic 1.493, rubble 0 km3), the active-layer totals (4.537 km3 taken back, 10.417 settled, 0.003 loose at the end), the settled volume of each factory (reef 1.089, oligophotic 5.520, aphotic 3.277, rubble 0.531 km3) and 2839 held nodes emptied. check_examples.py closes the mass of the active layer (made 5.883 + taken back 4.537 = 10.420 km3 = settled 10.417 + loose 0.003, difference 4e-5), compares the loose layer with (r + P) t / ln 2 (both 16.9 mm on the wet nodes in the second half) and draws ramp.png. What the reef breaks down becomes rubble: 0.531 km3 settles as rubble, 0.211 km3 of it is left in the deposit (the rest breaks down again), and the reef keeps 0.877 km3 of the 1.090 it made. Abandonment empties reef nodes deeper than about 5 m, where the reef's rate falls below a tenth of its peak; the oligophotic factory takes them (3.299 km3 against 2.453 without abandonment, same run with abandon_below = 0), the reef itself makes slightly more (1.090 against 1.026). With CarboKitten's rule (judging what was laid, capped by the room to grow) the same run left the reef 0.05 km3 at any threshold from 0.01 to 0.05 m/ka. The platform builds a flank dipping 3.1 degrees at x = 9.9 km with 0.9 m of water on its top at the end. No number was tuned; the tidal range, the rubble speed and the abandonment rate are our choices."),
        cellside=150.0,
        curves={'sealevel': ([[a, b] for a, b in zip(t, sea)],
                             'relative sea level (m) vs time (ka): '
                             '4 sin(2 pi t / 200) + 0.05 t')},
        maps={'bathymetry': ('BATHYMETRY', z)},
        toml=_sed([0.5, 0.25, 0.1, 2.0], [0, 0, 0, 0])
        + _time(1, 1000, 0, 'sealevel')
        + '[carbonatePlatform]\ninsolation = 400\n'
        'edges = ["mirror", "wrap"]  # x, y: a strip of coast\n'
        'random_seed = 1\nsettling_half_life = 0.1  # ka (100 yr)\n'
        'breakdown_rate = 0.05  # m/ka (50 m/Myr)\n'
        'reworked_above_sea = 1  # m: high water of a 2 m tidal range\n'
        + fac.format(n='reef', s=1, g=0.5, k=0.8, d=50000, y=50)
        + 'breaks_down_to = "rubble"  # framework to rubble\n'
        'abandon_below = 0.05  # m/ka: a tenth of its peak rate\n'
        + fac.format(n='oligophotic', s=2, g=0.4, k=0.1, d=25000, y=25)
        + fac.format(n='aphotic', s=3, g=0.1, k=0.005, d=12500, y=12.5)
        + fac.format(n='rubble', s=4, g=0, k=0.8, d=5000, y=5)
        + 'cellular = false  # made only by breakdown of the reef\n')


@example
def solver_wave_ramp():
    """Our own set-up: the ramp of example 94 with the options that follow
    CarboKitten v0.7-0.8: the Runge-Kutta active layer, production that
    sees the water above the loose layer, a tabulated depth profile, a
    production window in time and two wave fields"""
    t = np.arange(0, 1001, 1.0)
    sea = 4 * np.sin(2 * np.pi * t / 200) + 0.05 * t
    x = (np.arange(100) + 0.5) * 150.0
    z = np.repeat((-x / 300.0)[:, None], 50, axis=1)
    fac = ('[[carbonatePlatform.factory]]\nname = "{n}"\nsediment = {s}\n'
           'max_rate = {g:g}  # m/ka\nextinction = {k:g}  # 1/m\n'
           'saturation = 60\nslope_transport = {d:g}  # m/ka ({y:g} m/yr)\n')
    # the euphotic light curve tanh(400 e^(-0.8 w) / 60) at 9 depths
    knots = [0, 1, 2, 3, 4, 6, 8, 10, 15]
    table = ', '.join(
        f'[{w}, {math.tanh(400 * math.exp(-0.8 * w) / 60):.3f}]'
        for w in knots)
    waves = ('drift_fields = [[270, {a:.1f}, 0.0361], [0, {b:.1f}, '
             '0.0361]]  # onshore swell, longshore\n')
    peak = math.exp(-0.7218) * math.tanh(0.7218)
    return dict(
        title='Runge-Kutta ramp with two wave fields',
        process='the ramp, sea level and three factories of example 94 '
                '(0.5, 0.4 and 0.1 m/ka; breakdown 0.05 m/ka, half-life '
                '0.1 ka) with five options: the active layer stepped by '
                'fourth-order Runge-Kutta (transport_solver = "rk4"); the '
                'factories see the water above the loose layer '
                '(loose_in_depth); the euphotic factory reads its depth '
                'profile from a table of 9 depths (its light curve '
                'sampled at 0, 1, 2, 3, 4, 6, 8, 10 and 15 m); the '
                'oligophotic factory makes half as much from 400 to 500 ka '
                '(its own production_curve); and the euphotic and '
                'oligophotic sediment drift with two wave fields, a swell '
                'onshore (to 270 deg, at most 2 and 1 m/yr) and a '
                'longshore field (to 0 deg, at most 1 and 0.5 m/yr), '
                'fastest at 20 m of water. Our choices: the table depths, '
                'the window and the wave speeds',
        analog='our own set-up, not a published run; the options follow '
               'CarboKitten v0.7-0.8 (Hidding et al. 2026; its Runge-Kutta '
               'transport, interpolated production, production windows, '
               'several wave fields and the active layer counted in the '
               'water depth); wave speeds of the size of its Table 4',
        check=("The log names the solver (fourth-order Runge-Kutta), says the factories see the water above the loose layer, lists the euphotic depth table, the oligophotic production curve and the two wave fields of each, and ends with what each factory made (euphotic 1.030, oligophotic 2.286, aphotic 1.522 km3), the active-layer totals (4.445 km3 taken back, 9.280 settled, 0.002 loose at the end, at most 67 transport sub-steps in a step) and the least loose value, 0 m: with the sub-steps the Courant limit asks, Runge-Kutta never drove the layer negative. check_examples.py closes the mass of the active layer (made 4.838 + taken back 4.445 = 9.283 km3 = settled 9.281 + loose 0.002, difference 4e-6), compares the loose layer with (r + P) t / ln 2 (both 14.4 mm on the wet nodes in the second half) and draws ramp.png. Against example 94 (same ramp, exact solver, light curve, no window, no waves): the table of 9 depths makes the euphotic volume almost the same (1.030 against 1.034 km3), the window takes 0.172 km3 off the oligophotic factory (2.286 against 2.458), and the onshore swell holds sediment on the platform: the margin stands at x = 7.7 km instead of 8.0 with a flank of 3.3 degrees instead of 2.5, and 1.2 m of water on the top at the end (1.4 in 94). No number was tuned; the table depths, the window and the wave speeds are our choices."),
        cellside=150.0,
        curves={'sealevel': ([[a, b] for a, b in zip(t, sea)],
                             'relative sea level (m) vs time (ka): '
                             '4 sin(2 pi t / 200) + 0.05 t')},
        maps={'bathymetry': ('BATHYMETRY', z)},
        toml=_sed([0.5, 0.25, 0.1], [0, 0, 0])
        + _time(1, 1000, 0, 'sealevel')
        + '[carbonatePlatform]\ninsolation = 400\n'
        'edges = ["mirror", "wrap"]  # x, y: a strip of coast\n'
        'random_seed = 1\nsettling_half_life = 0.1  # ka (100 yr)\n'
        'breakdown_rate = 0.05  # m/ka (50 m/Myr)\n'
        'transport_solver = "rk4"  # fourth-order Runge-Kutta\n'
        'loose_in_depth = true  # production sees the water above the '
        'loose layer\n'
        + fac.format(n='euphotic', s=1, g=0.5, k=0.8, d=50000, y=50)
        + 'profile = "table"\n'
        f'depth_table = [{table}]  # [m, factor]\n'
        + waves.format(a=2000 / peak, b=1000 / peak)
        + fac.format(n='oligophotic', s=2, g=0.4, k=0.1, d=25000, y=25)
        + 'production_curve = [[0, 1], [399.999, 1], [400, 0.5], '
        '[500, 0.5], [500.001, 1], [1000, 1]]  # [ka, factor]\n'
        + waves.format(a=1000 / peak, b=500 / peak)
        + fac.format(n='aphotic', s=3, g=0.1, k=0.005, d=12500, y=12.5))


@example
def fault_block_couplings():
    """Our own set-up: the factories of example 94 on a sea floor cut by
    an active normal fault, with compaction and flexural isostasy; the
    variants leave out each coupling in turn and all three"""
    t = np.arange(0, 1001, 1.0)
    sea = 4 * np.sin(2 * np.pi * t / 200) + 0.05 * t
    z = np.full((100, 50), -10.0)
    fac = ('[[carbonatePlatform.factory]]\nname = "{n}"\nsediment = {s}\n'
           'max_rate = {g:g}  # m/ka\nextinction = {k:g}  # 1/m\n'
           'saturation = 60\nslope_transport = {d:g}  # m/ka ({y:g} m/yr)\n')
    return dict(
        title='Carbonate platform on an active fault block',
        process='a sea floor 10 m deep (100 x 50 cells of 150 m) cut by a '
                'normal fault striking north at x = 6 km, 15 km long '
                '(elliptical taper, the grid in its middle 7.5 km), dipping '
                '60 degrees east to 10 km depth and slipping 0.3 m/ka in an '
                'elastic crust (Okada 1992): the footwall to the west rises '
                'and tilts west, the hanging wall to the east subsides and '
                'tilts toward the fault; the sea level of example 94 (4 m '
                'over 200 ka on 0.05 m/ka), 1000 steps of 1 ka; the three '
                'factories of example 94 with the active layer; the deposit '
                'compacts as chalk (porosity 0.70 at the surface, falling '
                'to 1/e in 1408 m; Sclater and Christie 1980) and loads a '
                'plate of elastic thickness 3 km (a rift; Weissel and Karner '
                '1989) with water and sediment. Four variants leave out the '
                'fault, the compaction, the flexure and all three. Our '
                'choices: the slip rate (within the tenths of mm/yr to about '
                '1 mm/yr of active normal faults), the chalk compaction (an '
                'upper bound for platform carbonate) and the elastic '
                'thickness',
        analog='our own set-up, not a published run: carbonate platforms '
               'on the footwall crests and hanging-wall dip slopes of '
               'tilted fault blocks in rifts (Bosence 2005, Sedimentary '
               'Geology 175, 49-72); the couplings are SedArch\'s own '
               'processes, no new physics: the result is the difference '
               'between the runs',
        check=("The log lists the fault, the compaction, the flexure and the three factories, and ends with what each made (euphotic 0.494, oligophotic 1.855, aphotic 1.395 km3). run_examples.py also runs the four variants into output/<variant>. check_examples.py gives the fault subsidence (at most 0.19 m/ka on the grid, 31 km2 over 0.1 m/ka), the flexural deflection at the end (4.96 to 7.47 m), the lowering of the horizons by compaction (at most 2.15 m), and for each run what was made, the deposit and, on the footwall and the hanging wall, the mean water depth and the share kept up (under 10 m of water), drowned (over 30 m) and euphotic, and draws coupling.png (the section through the middle): "
               "all on 0.494/1.855/1.395 km3 made, deposit 3.635 km3, footwall -1.3 m of water, kept up 1.00, euphotic 0.30, hanging wall 132.4 m, drowned 1.00; no fault 2.650/3.848/1.180, 7.289 km3, footwall 1.3 m, hanging wall 1.6 m, kept up 0.98; no compaction 0.475/1.848/1.391, 3.714 km3, hanging wall 131.3 m; no flexure 0.386/1.853/1.359, 3.498 km3, footwall -2.5 m, hanging wall 124.2 m; none 2.370/3.228/1.053, 6.647 km3, 0.9 m on both blocks. "
               "The fault decides the platform: the hanging wall subsides about 190 m in 1000 ka, faster than its factories can follow once it is deeper than the euphotic zone, and drowns, while the footwall keeps up and its crest is lifted above sea level near the fault (up to 10.7 m dry; 15.8 m without flexure); without the fault the whole floor keeps up. Flexure adds 5 to 7.5 m of subsidence under the load: without it the hanging wall ends 8 m shallower and the footwall crest higher. Compaction is the smallest coupling (the horizons lowered at most 2.15 m): it makes a little more room, so a little more is laid. The couplings add: fault and flexure together give the deepest hanging wall; without the fault, flexure and compaction make room for 0.64 km3 more deposit than with none. Our choices: the slip rate, the chalk compaction and the elastic thickness; no number was tuned."),
        cellside=150.0,
        curves={'sealevel': ([[a, b] for a, b in zip(t, sea)],
                             'relative sea level (m) vs time (ka): '
                             '4 sin(2 pi t / 200) + 0.05 t')},
        maps={'bathymetry': ('BATHYMETRY', z)},
        variants={'no_fault': (['[[fault]]'], 'the run without the fault'),
                  'no_compaction': (['[compaction]'],
                                    'the run without compaction'),
                  'no_flexure': (['[flexure]'], 'the run without flexure'),
                  'none': (['[[fault]]', '[compaction]', '[flexure]'],
                           'the run without fault, compaction and flexure')},
        toml=_sed([0.5, 0.25, 0.1], [0, 0, 0])
        + _time(1, 1000, 0, 'sealevel')
        + '[[fault]]  # the block-bounding fault\nfactor = 0.3  # m/ka\n'
        'type = "normal"\ndip = 60\nhw_side = 1  # hanging wall east of '
        'the trace\ntaper = "elliptical"\nprofile = "elastic"\n'
        'bottom_depth = 10000  # m: lower edge of the fault\n'
        'trace = [\n  [6000, -3750],\n  [6000, 11250],\n]\n'
        '[compaction]  # chalk (Sclater and Christie 1980)\n'
        'porosity = [0.7, 0.7, 0.7]  # at the surface, per sediment\n'
        'decay_length = [1408, 1408, 1408]  # m\n'
        '[flexure]\nelastic_thickness = 3000  # m: a rift plate\n'
        'mantle_density = 3300  # kg/m3\nsediment_density = 2300\n'
        'water_density = 1030\n'
        '[carbonatePlatform]\ninsolation = 400\nedges = "mirror"\n'
        'random_seed = 1\nsettling_half_life = 0.1  # ka (100 yr)\n'
        'breakdown_rate = 0.05  # m/ka (50 m/Myr)\n'
        + fac.format(n='euphotic', s=1, g=0.5, k=0.8, d=50000, y=50)
        + fac.format(n='oligophotic', s=2, g=0.4, k=0.1, d=25000, y=25)
        + fac.format(n='aphotic', s=3, g=0.1, k=0.005, d=12500, y=12.5))


@example
def bahama_bank_supply():
    """Measured inputs only: carbonate mud on the Great Bahama Bank west
    of Andros, limited by the carbonate the bank water brings from the
    open sea (Broecker and Takahashi 1966)"""
    nx, ny = 92, 5
    z = np.full((nx, ny), -4.5)
    z[:2] = -60.0             # the Straits of Florida
    z[89:] = 2.0              # Andros Island
    e, w = 5.4e-5, 4.5
    T = 80.0 / math.log(2) / 365.25        # yr: half-time 80 days
    p0 = e * w / T * 1000.0                # m/ka at full supply
    k = {a: 67e3 * (2 * 87e3 - 67e3) / (2 * a * 86400.0)
         for a in (100, 200, 400)}         # m2/s for the water age at 67 km

    def mix(a):
        return (f'supply_mixing = {k[a]:.0f}  # m2/s: water {a} days old '
                '67 km in')
    return dict(
        title='Great Bahama Bank mud limited by the supply',
        process='a strip of the Great Bahama Bank west of Andros (92 x 5 '
                'cells of 1 km): open sea 60 m deep for 2 km, the bank top '
                f'4.5 m deep for 87 km, Andros beyond; the sea level stays '
                'for 5 ka (the bank flooded about 5000 years ago), steps '
                'of 0.1 ka; one factory, the bank mud, makes '
                f'{p0:.3f} m/ka down to 10 m of water (a depth table) '
                'where the water is fully supplied; the carbonate supply '
                f'is 5.4e-5 m of mud per m of open-sea water and the mixing '
                f'{k[200]:.0f} m2/s (water 200 days old 67 km in). All '
                'values from Broecker and Takahashi (1966): the depth, '
                'the largest CaCO3 loss of the water (54e-5 mol/l) as mud '
                'of 1 g CaCO3 per cm3, the half-time of precipitation (80 '
                'days: the full-supply rate e w / T) and the residence '
                'times (150 to 250 days in the lee of Andros; the bank '
                'width and the distance measured on their Fig. 3). Three '
                f'variants: mixing {k[400]:.0f} and {k[100]:.0f} m2/s (the '
                'ages x 2 and / 2, their stated uncertainty) and the yield '
                '3.5e-5 (from their mean rate and half-time)',
        analog='the Great Bahama Bank west of Andros (Broecker and '
               'Takahashi 1966, J. Geophys. Res. 71, 1575-1602): mean '
               'CaCO3 precipitation 50 mg cm-2 yr-1, soft mud 1.5 m thick '
               'on average laid since the bank flooded (30 mg cm-2 yr-1), '
               'the water losing most of its excess carbonate by the lee '
               'of Andros; whitings rare within 15 km of the western '
               'margin (Purkis et al. 2017, Geology 45, 939-942)',
        check=("The log lists the carbonate supply (mixing 207 m2/s, yield 5.4e-05 m per m of water, open sea from 50 m) and the bank mud's depth table, and ends with what it made (0.707 km3) and what it could not make for want of supply (0.966 km3, the lowest share of the open sea left 0.136). run_examples.py also runs the three variants into output/<variant>. check_examples.py gives, for each run, the mean mud on the bank (m, and mg cm-2 yr-1 at 1 g CaCO3 per cm3), the mud and the supply share at 10, 25, 50, 67 and 85 km from the western edge, and draws bahama.png: base 1.62 m (32 mg cm-2 yr-1), 2.89, 1.97, 1.18, 0.94, 0.84 m, share 0.61, 0.36, 0.20, 0.15, 0.14; mixing for water twice as old 1.19 m (24), share 0.07 at 67 km; half as old 2.13 m (43), share 0.26; yield 3.5e-5 1.34 m (27), share 0.10. "
               "With every value measured and none tuned, the bank lays 1.62 m in 5 ka against the 1.5 m of soft mud Broecker and Takahashi (1966) found laid since the bank flooded (30 mg cm-2 yr-1), and the variants for their stated uncertainty bracket it (1.19-2.13 m). The water keeps about a seventh of its carbonate by the lee of Andros (their water there had lost most of its excess); the mud thins from about 3 m near the margin to under 1 m inboard. Not modelled: the currents that sweep the outer 15-25 km (Purkis et al. 2017), so the model lays its thickest mud where whitings are rare; the mud is laid where it forms."),
        cellside=1000.0,
        curves={},
        maps={'bathymetry': ('BATHYMETRY', z)},
        variants={
            'mixing_low': ([], 'mixing for water twice as old',
                           {mix(200): mix(400)}),
            'mixing_high': ([], 'mixing for water half as old',
                            {mix(200): mix(100)}),
            'yield_low': ([], 'the yield from the mean rate and half-time',
                          {'supply_yield = 5.4e-05  # m of mud per m of '
                           'open-sea water':
                           'supply_yield = 3.5e-05  # m of mud per m of '
                           'open-sea water: from the mean rate and '
                           'half-time'})},
        toml=_sed([0.01], [0])
        + _time(0.1, 50, 0)
        + '[carbonatePlatform]\ninsolation = 400\nedges = "mirror"\n'
        'random_seed = 1\n'
        + mix(200) + '\n'
        'supply_yield = 5.4e-05  # m of mud per m of open-sea water\n'
        'open_sea_depth = 50  # m\n'
        '[[carbonatePlatform.factory]]\nname = "bank_mud"\nsediment = 1\n'
        f'max_rate = {p0:.3f}  # m/ka at full supply: e w / T\n'
        'extinction = 0.005\nsaturation = 60\ncellular = false\n'
        'profile = "table"\n'
        'depth_table = [[0, 1], [10, 1], [10.1, 0]]  # the bank top only\n')


@example
def luconia_measured_inputs():
    """Real rock: the platform of example 97 (Henglai et al. 2024) with
    measured and Luconia inputs only: the production and subsidence Kosa
    et al. (2015) set for Central Luconia, the sea level of Morley et al.
    (2021) as Henglai et al. show it for the Sarawak Basin"""
    import tomllib
    dt, n = 5.0, 700                         # 3500 ka: 15.5 to 12 Ma
    with open(os.path.join(HERE, '..', 'input', 'curves',
                           'haq_sealevel_curve_ka.toml'), 'rb') as fh:
        haq = np.array(tomllib.load(fh)['curve'])
    t = np.arange(0, dt * n + 1, 5.0)
    h = np.interp(t - 15500.0, haq[:, 0], haq[:, 1])
    haq_sea = h - h[0]                       # relative to 15.5 Ma
    age = np.array([a for a, _ in MORLEY_2021])
    lev = np.array([b for _, b in MORLEY_2021])
    o = np.argsort(age)
    m = np.interp(15.5 - t / 1000.0, age[o], lev[o])
    sea = m - m[0]                           # relative to 15.5 Ma
    # an elliptical Cycle III high (Henglai et al. 2024: the platform grew
    # on the older Cycle III platform of a faulted high; about 30 km2;
    # elongated NNE in their Fig. 4): semi-axes 2.5 and 4 km, long axis
    # 20 degrees east of north; 20 m of relief (Kosa et al. 2015's model
    # high), its top 5 m deep
    nx = 80
    c = (np.arange(nx) + 0.5) * 200.0 - 8000.0
    X, Y = np.meshgrid(c, c, indexing='ij')
    a = math.radians(20.0)
    u = X * math.cos(a) - Y * math.sin(a)    # across the long axis
    v = X * math.sin(a) + Y * math.cos(a)    # along it
    r = np.hypot(u / 2500.0, v / 4000.0)
    z = -(25.0 - 20.0 * np.exp(-r ** 4))

    def table(scale):
        # Kosa et al. (2015, Table 1): the most between 0 and 5 m, then
        # e^(-(w - 5) / scale)
        k = [0, 5, 10, 15, 20, 30, 40, 60, 80, 100, 120]
        return ', '.join(
            f'[{d}, {1.0 if d <= 5 else math.exp(-(d - 5) / scale):.3f}]'
            for d in k) + ', [121, 0]'
    toml = (_sed([0.5, 0.25, 0.1, 0.004], [0, 0, 0, 0])
            + _time(dt, n, 0, 'sealevel')
            + '[pelagic]  # background clastics: 5 m/My (Kosa et al. '
            '2015, Table 1)\nrate = 0.005  # m/ka\n'
            'composition = [0, 0, 0, 1]\nhemipelagic = 0\n'
            'hemipelagic_composition = [0, 0, 0, 1]\nshore_length = 2000\n'
            'min_depth = 0\nfull_depth = 1  # m\n'
            '[carbonatePlatform]\ninsolation = 2000\nedges = "mirror"\n'
            'random_seed = 1\n'
            '[[carbonatePlatform.factory]]\nname = "platform"\nsediment = 1\n'
            'max_rate = 0.45  # m/ka (Kosa et al. 2015, Table 1)\n'
            'extinction = 0.05\nsaturation = 60\n'
            'cellular = false  # makes wherever the water allows\n'
            'profile = "table"\n'
            f'depth_table = [{table(12.0)}]  # Kosa et al. 2015: 1 to 5 m, '
            'then e^(-(w - 5) / 12)\n'
            '\n[[tectonics]]\nfactor = -0.2  # m/ka: 200 m/My (Kosa et '
            'al. 2015)\nmap = "{D}/maps/subsidence.grid"\n')
    return dict(
        title='Central Luconia platform from measured inputs',
        process='a Middle Miocene platform of Central Luconia, offshore '
                'Sarawak, from 15.5 Ma (the start of Cycle IV carbonates; '
                'Mathew et al. 2020 in Henglai et al. 2024) to 12 Ma (the '
                'age of its top, Sr isotopes): 700 steps of 5 ka on 80 x 80 '
                'cells of 200 m; the start an elliptical Cycle III high '
                '(semi-axes 2.5 and 4 km, long axis N20E, 20 m of relief, '
                'top 5 m deep; our shape for the 30 km2 NNE-elongated high '
                'of their Fig. 4); the inputs Kosa et al. (2015, Table 1) '
                'set for Central Luconia: production 450 m/My between 0 '
                'and 5 m, falling as e^(-(w - 5) / 12) deeper, 200 m/My of '
                'subsidence, 5 m/My of background clastics; the sea level of '
                'Morley et al. (2021) as in example 97, from 15.5 to 12 Ma; the '
                'platform makes wherever the water allows (no automaton) '
                'and lays it where it is made (no transport). Three variants: the '
                'eustasy of Haq et al. (1987) instead, no sea-level change, '
                'and production that falls with a 15 m scale '
                '(Kosa et al. 2015, Fig. 14H). Our choices: the shape and '
                'depth of the start; nothing is carried, so the flanks '
                'are set by production alone',
        analog='the platform of Henglai, Fongngern and Saller (2024, Mar. '
               'Petrol. Geol. 163, 106763): about 30 km2, at least 650 m of '
               'carbonate from 15.5 Ma to its top at 12 Ma, backstepping '
               'alternating with aggradation, exposure at the top of Zone '
               '2, a pinnacle in Zone 1 and drowning in its last 70-80 m; '
               'the province (Zampetti et al. 2004, Mar. Petrol. Geol. 21, '
               '517-534; Kosa et al. 2015, AAPG Bull. 99, 2043-2075): '
               'relief growing from about 50 to 450 m, flanks of 12-17 '
               'degrees, slides at 27-28 degrees',
        check=("The log lists the platform factory with its depth table, the subsidence and the background mud, and ends with what the platform made (18.17 km3). run_examples.py also runs the three variants into output/<variant>. check_examples.py gives, for each run, the carbonate laid at the centre (and the most anywhere), the platform top (water under 20 m) at 15, 14, 13, 12.5 and 12 Ma, how often the centre is exposed, when the centre was last within 20 m of sea level and its water at 12 Ma, the relief of the platform over the floor at the edges, the median and steepest dip of the flanks, and the data, and draws luconia_measured.png: "
               "Morley (base) 680 m at the centre (689 at most), top 24.4 km2 throughout, the centre exposed 11 times, within 20 m of sea level to 12 Ma (1 m of water then), relief 676 m, flanks median 2.8 and at most 66.6 degrees; Haq eustasy 74 m (88), drowned at 14.86 Ma (577 m of water at 12 Ma); no eustasy 704 m, 27.3 km2, never exposed; production scale 15 m 680 m, 29.1 km2, as the base. "
               "Against the data, with measured and Luconia inputs only and nothing tuned: the thickness fits (680 m against at least 650 m in well D; Henglai et al. 2024), the top stays within 20 m of sea level as the Luconia platform tops were laid (Kosa et al. 2015), and the falls of the Morley curve expose the top 11 times (Henglai: exposure at the top of Zone 2 and probably deeper). It misses three things: the platform neither backsteps nor drowns (its top keeps its 24 km2 and its 1 m of water at 12 Ma, where Henglai's backsteps to a pinnacle and drowns about 12 Ma in its last 70-80 m), its relief is 676 m against about 450 m on the platform of Zampetti et al. (2004, a different platform), and its flanks are walls (up to 67 degrees over one or two cells) against 12-17 degrees, since nothing is carried off the top. The production of Kosa et al. outpaces 200 m/My of subsidence plus the Morley rises, so drowning needs what the inputs leave out: the higher subsidence Henglai et al. infer for this platform (not measured), or reduced production; the slopes need transport, for which there is no measured Luconia value. The Haq (1987) eustasy is inconsistent with the platform: its rise of about 80 m from 15.0 to 14.8 Ma drowns the platform with 74 m laid, where at least 650 m were. Porosity is not modelled. Our choices: the shape and depth of the start (its top area sets the 24 km2)."),
        cellside=200.0,
        curves={'sealevel': ([[a, b] for a, b in zip(t, sea)],
                             'sea level (m) vs time (ka) from 15.5 Ma: '
                             'Morley et al. (2021), relative to 15.5 Ma'),
                'haq': ([[a, b] for a, b in zip(t[::5], haq_sea[::5])],
                        'eustasy (m) vs time (ka) from 15.5 Ma: Haq et al. '
                        '(1987), relative to 15.5 Ma'),
                'flat': ([[0, 0], [dt * n, 0]], 'no eustasy')},
        maps={'bathymetry': ('BATHYMETRY', z),
              'subsidence': ('TECTONICS', np.ones_like(z))},
        variants={
            'haq_eustasy': ([], 'the eustasy of Haq et al. (1987)',
                            {'curves/sealevel.toml': 'curves/haq.toml'}),
            'no_eustasy': ([], 'the run without eustasy',
                           {'curves/sealevel.toml': 'curves/flat.toml'}),
            'deep_production': ([], 'production falling with a 15 m scale',
                                {table(12.0): table(15.0),
                                 'then e^(-(w - 5) / 12)':
                                 'then e^(-(w - 5) / 15)'})},
        toml=toml)


@example
def luconia_fitted_drowning():
    """Real rock: example 108 with the observed start (Base Carbonate),
    slope failure, the late subsidence pulse and one tuned value, the
    onset of the clay rise, fitted to the observed argillaceous top"""
    dt, n = 2.5, 1600                        # 4000 ka: 15.5 to 11.5 Ma
    t = np.arange(0, dt * n + 1, 5.0)
    age = np.array([a for a, _ in MORLEY_2021])
    lev = np.array([b for _, b in MORLEY_2021])
    o = np.argsort(age)
    m = np.interp(15.5 - t / 1000.0, age[o], lev[o])
    sea = m - m[0]                           # relative to 15.5 Ma
    # the Base Carbonate high of Henglai et al. (2024, Fig. 4B): about
    # 5 km wide (semi-axis 2.6 km; its width across the line is not
    # seen, so round), 50 m of relief (Zampetti et al. 2003: 50-80 m),
    # its top 5 m deep
    nx = 80
    c = (np.arange(nx) + 0.5) * 200.0 - 8000.0
    X, Y = np.meshgrid(c, c, indexing='ij')
    r = np.hypot(X, Y) / 2600.0
    z = -(55.0 - 50.0 * np.exp(-r ** 4))
    table = ', '.join(
        f'[{d}, {1.0 if d <= 5 else math.exp(-(d - 5) / 12.0):.3f}]'
        for d in (0, 5, 10, 15, 20, 30, 40, 60, 80, 100, 120)) + ', [121, 0]'
    rise = ('time_curve = [[0, 1], [3159.5, 1], [3160, 15], [4000, 15]]  '
            '# clay supply rises from 12.34 Ma (onset fitted to the '
            'argillaceous top)\n')
    toml = (_sed([0.5, 0.25, 0.1, 0.004], [0, 0, 0, 0])
            + _time(dt, n, 0, 'sealevel')
            + '[pelagic]  # background clastics: 5 m/My (Kosa et al. '
            '2015, Table 1)\nrate = 0.005  # m/ka\n' + rise +
            'composition = [0, 0, 0, 1]\nhemipelagic = 0\n'
            'hemipelagic_composition = [0, 0, 0, 1]\nshore_length = 2000\n'
            'min_depth = 0\nfull_depth = 0  # mud settles at any depth of water\n'
            '[slope_failure]  # Zampetti et al. 2004 scars 27-28 deg; fine '
            '20 deg (Kenter 1990)\ncritical_angle = [28, 28, 28, 20]\n'
            '[carbonatePlatform]\ninsolation = 2000\nedges = "mirror"\n'
            'random_seed = 1\n'
            '[[carbonatePlatform.factory]]\nname = "platform"\nsediment = 1\n'
            'max_rate = 0.45  # m/ka (Kosa et al. 2015, Table 1)\n'
            'extinction = 0.05\nsaturation = 60\n'
            'cellular = false  # makes wherever the water allows\n'
            'profile = "table"\n'
            f'depth_table = [{table}]  # Kosa et al. 2015: 1 to 5 m, '
            'then e^(-(w - 5) / 12)\n'
            '\n[[tectonics]]\nfactor = -0.2  # m/ka: 200 m/My (Kosa et '
            'al. 2015, measured)\nmap = "{D}/maps/subsidence.grid"\n'
            '[[tectonics]]  # late subsidence pulse from 12.5 Ma (Henglai '
            'et al. 2024: more subsidence under this platform)\n'
            'factor = -0.2\nmap = "{D}/maps/subsidence.grid"\n'
            'time_curve = [[0, 0], [2999.5, 0], [3000, 1], [4000, 1]]\n')
    return dict(
        title='Central Luconia platform fitted to its drowning',
        process='example 108 taken to 11.5 Ma (1600 steps of 2.5 ka on 80 x 80 '
                'cells of 200 m) with what the wells and seismic show: the '
                'start is the Base Carbonate high of Henglai et al. (2024, '
                'Fig. 4B), about 5 km wide, round (its width across the '
                'seismic line is not seen), 50 m of relief (Zampetti et al. '
                '2003: 50-80 m), top 5 m deep; slope failure at the 27-28 '
                'degree scars of Zampetti et al. (2004) and 20 degrees for '
                'the clay (Kenter 1990); the measured inputs of Kosa et al. '
                '(2015, Table 1) and the Morley et al. (2021) sea level as '
                'in 108; a second 200 m/My of subsidence from 12.5 Ma (the '
                'higher subsidence Henglai et al. infer under this '
                'platform); and one tuned value: the background clay '
                'supply rises 15-fold from 12.34 Ma, an onset fitted to the '
                'middle of the observed 50-70 m argillaceous top. Two '
                'variants: one without the clay rise, and one with a N-S '
                'normal fault beside the well in place of the late '
                'subsidence pulse. Our choices: the round shape of the start '
                'and the 15-fold rise',
        analog='the platform of Henglai, Fongngern and Saller (2024, Mar. '
               'Petrol. Geol. 163, 106763): about 30 km2, at least 650 m of '
               'carbonate from 15.5 Ma to its top at 12 Ma, backstepping, '
               'exposure at the top of Zone 2, an upper Zone 1 of '
               'interbedded shale and carbonate 50-70 m thick (the 70-80 m '
               "drowning phase is the authors' reading), under shale. "
               'Another platform of the province (Zampetti et al. 2003, '
               'Bull. Geol. Soc. Malaysia 47; 2004, Mar. Petrol. Geol. 21, '
               '517-534), about 1.7 km deep against about 3.7 km here: '
               'relief growing from about 50 m, flanks of 12-17 degrees, '
               'slides at 27-28 degrees reaching about 1.5 km',
check=("The log lists the platform factory with its depth table, the two subsidence entries, the clay supply curve and slope failure. run_examples.py also runs the two variants into output/no_clay_rise and output/fault_for_pulse. check_examples.py scores each run at the centre (well D) on eight measures of this platform the onset was fitted on and one held out, reports three measures of Zampetti's platform apart (not scored), prints the values and the limits, and draws luconia_fitted.png (the section through the well coloured by clay share, and the column at the well). "
               "Fitted run: 703 m laid at the well, top 12.18 Ma, drowned under 38 m of shale, an argillaceous top of 62 m, 3 % clay below it, 10 exposures, platform area 8.3 km2: 7 of 8; held out: last exposure 310 ka before the top (Zone 2 exposure), passed: 1 of 1. Against Zampetti's platform: flanks 17.4 degrees (12-17), within the limits; carbonate shed only 0.6 km (slides about 1.5 km) and 162 m of relief at 15 Ma (about 50 m), off: 1 of 3. Without the clay rise: 680 m, top 12.21 Ma, no argillaceous top, 2 m of cover: 6 of 8 and 1 of 1. With a fault in place of the pulse (fault_for_pulse: N-S normal fault 100 m east of the well, dipping 55 degrees west, 100 m of throw in steady slip over the 4 My, the clay-rise onset refitted to 12.69 Ma): 675 m, top 12.26 Ma, 40 m of cover, an argillaceous top of 62 m, 10 exposures, 8.2 km2: 7 of 8 and 1 of 1; carbonate shed 1.4 km (within the slides of about 1.5 km): 2 of 3. In earlier runs with 5 ka steps: without the pulse and the fault the platform keeps up and does not drown by 11.5 Ma; a throw of 25 or 50 m does not drown it either, 200 m drowns it at 12.85 Ma with only 620 m laid. No throw is measured on any platform of the province (Jamaludin et al. 2014: displacements small, to seismic scale; Vahrenkamp et al. 2004: none given), and the faults are seen to stop before the top (Zampetti et al. 2004; Jamaludin et al. 2014), so the steady slip is an upper bound. "
               "So the late subsidence pulse, or a fault of 100 m throw beside the well, drowns this platform on time, and the clay rise, the one tuned value, makes the argillaceous top and the shale cover. The fit holds for 200 m cells and 2.5 ka steps: on 400 m cells the pulse run gives an argillaceous top of 159 m (6 of 8, 0 of 1), the fault run 66 m (7 of 8 and 1 of 1). Turbid water cannot replace the rise: the clay laid implies at most about 0.4 mg/L in the water, far below the 10 mg/L that stresses corals (Rogers 1990). What none of the runs gets: the platform area (8 km2 against about 30; the observed patches coalesce into a larger top); nor the 1.5 km slides and the low early relief of Zampetti's platform, which are not measured on this one. Our choices: the round start (its width across the seismic line is not seen) and the 15-fold rise."),
        cellside=200.0,
        curves={'sealevel': ([[a, b] for a, b in zip(t, sea)],
                             'sea level (m) vs time (ka) from 15.5 Ma: '
                             'Morley et al. (2021), relative to 15.5 Ma, '
                             'to 11.5 Ma')},
        maps={'bathymetry': ('BATHYMETRY', z),
              'subsidence': ('TECTONICS', np.ones_like(z))},
        variants={
            'no_clay_rise': ([], 'the run without the clay rise',
                             {rise: ''}),
            'fault_for_pulse': (
                ['[[tectonics]]  # late subsidence pulse'],
                'a N-S normal fault beside the well in place of the late '
                'subsidence pulse, with the clay-rise onset refitted',
                {rise: rise.replace('[3159.5, 1], [3160, 15]',
                                    '[2809.5, 1], [2810, 15]').replace(
                     '12.34 Ma (onset fitted', '12.69 Ma (onset refitted'),
                 'maps/subsidence.grid"\n':
                 'maps/subsidence.grid"\n'
                 '[[fault]]  # N-S normal fault beside the well, dipping '
                 'west (Zampetti et al. 2004; Jamaludin et al. 2014: '
                 '40-70 deg); 100 m throw over 4 My (no throw measured: '
                 'faults of seismic scale), steady slip\n'
                 'factor = 0.0305194  # m/ka on the plane: 100 m / 4000 ka '
                 '/ sin(55 deg)\n'
                 'trace = [[8100, -16000], [8100, 32000]]\n'
                 'type = "normal"\ndip = 55\n'
                 'hw_side = -1  # the hanging wall (west) holds the well\n'})},
        toml=toml)


@example
def seaway_current_platform():
    """An isolated platform in a seaway: the current of
    [paleoEnvironment.water] (far-field current through the open edges)
    entrains and carries its grains (current_field, Shields threshold,
    settling by grain size)"""
    dt, n = 2.0, 300                         # 600 ka
    t = np.arange(0, dt * n + 1, 2.0)
    # 10 m eustasy of period 100 ka on 0.1 m/ka of subsidence (our choice)
    sea = 5.0 * np.sin(2.0 * np.pi * t / 100.0) + 0.1 * t
    # a seaway 400 m deep (below the deepest factory, 288 m), 18 km long (x, the current) and 12 km wide,
    # with a round high (semi-axis 2 km, top 8 m deep) 3 km upstream of
    # the centre; 90 x 60 cells of 200 m
    nx, ny = 90, 60
    X = (np.arange(nx) + 0.5)[:, None] * 200.0 - 9000.0
    Y = (np.arange(ny) + 0.5)[None, :] * 200.0 - 6000.0
    r = np.hypot(X + 3000.0, Y) / 2000.0
    z = -(400.0 - 392.0 * np.exp(-r ** 4))
    fac = ('[[carbonatePlatform.factory]]\nname = "{n}"\nsediment = {s}\n'
           'transported_sediment = {ts}\n'
           'max_rate = {g:g}  # m/ka (Masiero et al. 2020, Table 2)\n'
           'extinction = {k:g}  # 1/m (2025 CarboCAT parameter file)\n'
           'saturation = {sat:g}  # W/m2 (idem)\nmax_depth = "light"\n'
           'transport_fraction = {tf:g}  # Masiero et al., Table 2 (run 1)\n'
           'grain_size = {D:g}  # m (Table 2)\n'
           'repose_angle = {a:g}  # degrees (2025 CarboCAT)\n')
    speed = 'far_field_speed = 0.3  # m/s, depth-averaged (our choice)\n'
    toml = (_sed([0.5, 0.1, 0.05, 0.5, 0.1, 0.05], [0] * 6)
            + _time(dt, n, 0, 'sealevel')
            + '[paleoEnvironment.water]\nopen_edges = ["west", "east"]\n'
            + speed +
            'far_field_azimuth = 90  # to +x\n'
            'min_depth = 1  # m (Bitzer and Salas 2002)\n'
            '[carbonatePlatform]\ninsolation = 2250  # W/m2 (2025 CarboCAT)\n'
            'random_seed = 1\nstatistics = true\n'
            'cross_platform_transport = true\n'
            'current_field = true  # the flow of [paleoEnvironment.water]\n'
            'drag_coefficient = 0.0025  # Green and McCave 1995\n'
            'shields_threshold = 0.022  # carbonate sand, Prager et al. 1996\n'
            'settling_from_grain_size = true  # Ferguson and Church 2004\n'
            + fac.format(n='reef', s=1, ts=4, g=4.5, k=0.16, sat=400,
                         tf=0.4, D=0.0005, a=20)
            + fac.format(n='interior1', s=2, ts=5, g=2.5, k=0.1, sat=60,
                         tf=0.85, D=0.0001, a=20)
            + fac.format(n='interior2', s=3, ts=6, g=2.5, k=0.06, sat=70,
                         tf=0.85, D=0.00005, a=5))
    return dict(
        title='Platform in a seaway current',
        process='a round high (semi-axis 2 km, top 8 m deep) in a seaway '
                '400 m deep (below the 288 m of the deepest factory), 18 km long and 12 km wide (90 x 60 cells of '
                '200 m), open to the sea at its west and east ends, under '
                '0.1 m/ka of subsidence and a 10 m eustasy of period '
                '100 ka, 600 ka in steps of 2 ka; a far-field current of '
                '0.3 m/s runs east through the open ends '
                '([paleoEnvironment.water], far_field_speed) and flows '
                'round and over the platform as a potential flow; the '
                'three factories of Masiero et al. (2020, example 101: '
                'reef, interior 1 and 2, grains 0.5, 0.1 and 0.05 mm) make '
                'sediment, and what is free to move goes with that flow '
                '(current_field): bed stress by quadratic drag (0.0025, '
                'Green and McCave 1995), the Shields threshold of carbonate '
                'sand (0.022, Prager et al. 1996), suspension where the '
                'shear velocity beats the settling speed (Ferguson and '
                'Church 2004; Bagnold 1966). One variant without the '
                'current. Our choices: the shape, the sea level and the '
                'current speed',
        analog='isolated platforms in seaways and straits swept by '
               'currents, which winnow their tops, build their downstream '
               'margins and feed drifts in the lee (e.g. the Bahamas '
               'banks and the Maldives; Betzler et al. 2009, 2016; Eberli '
               'and Betzler 2019)',
        check=('The log lists the far-field current (0.3 m/s to 90 deg through the west and east ends) and the cross-platform transport on the flow of [paleoEnvironment.water] with the Shields threshold and settling by grain size. run_examples.py also runs the variant into output/no_current. check_examples.py prints the flow of the first step, where the made and the carried sediment lie (upstream, platform, lee), the platform top and the middle row of both runs, and draws seaway.png. The flow: 0.27 m/s in the far field (the platform narrows the seaway), 0.78 m/s on average over the platform top, where the water is shallow, at most 1.0 m/s, 0.45 m/s beside it. With the current, 1.30 km3 of the 1.68 km3 made is entrained and 1.28 km3 leaves the seaway downstream: even the far-field current puts 0.19 Pa on the floor, above the critical stress of the 0.05 and 0.1 mm grains (0.018 and 0.036 Pa), so they cannot settle anywhere in the seaway (and at 2.0 and 7.2 mm/s they would need 54 and 15 km of still 400 m water); nothing goes upstream (0.000 km3 against 0.093 km3 without the current), the lee keeps 0.004 km3. The platform keeps 0.40 km3 against 0.87 km3 without the current, and its top ends 15 m lower (under 46 m of water against 32 m), where the deeper interior 2 factory makes most of it (82 % of the top deposit is 0.05 mm grains against 42 %): exporting what it makes keeps the platform deeper. Without the current the entrained sediment goes down the flanks as gravity flows, on both sides. Not seen here: a drift in the lee or a downstream margin, which need shallower water or coarser grains than this seaway holds. Our choices: the shape, the sea level and the 0.3 m/s current; rates, grains and shares are those of example 101 (Masiero et al. 2020); nothing is tuned.'),
        cellside=200.0,
        curves={'sealevel': ([[a, b] for a, b in zip(t, sea)],
                             'relative sea level (m) vs time (ka): '
                             '5 sin(2 pi t / 100) + 0.1 t')},
        maps={'bathymetry': ('BATHYMETRY', z)},
        variants={
            'no_current': ([], 'the run without the current',
                           {speed: 'far_field_speed = 0  # no current\n'})},
        toml=toml)


@example
def turbid_bay_coral_limit():
    """The bay of example 79 with two carbonate factories instead of its
    producers: the coral factory makes less in turbid water
    (suspended_sediment_response on ENV_SUSPENDED of [paleoEnvironment])"""
    d = ((NX - 1 - X / CS) / (NX - 1) + (NY - 1 - Y / CS) / (NY - 1)) / 2
    depth = 3 + 57 * d
    horst = (YK < 2) & (XK > 7.2)
    depth = np.where(horst, np.minimum(depth, 8.0), depth)
    z = -depth + noise(0.2, 79, 6)
    z[X[:, 0] / CS > 6 / 19 * (NX - 1) + 0.01, 0] = 2.0
    z[0, Y[0] / CS > 12 / 17 * (NY - 1) + 0.01] = 2.0
    resp = ('suspended_sediment_response = [[0, 1], [10, 1], [100, 0]]  '
            '# mg/L: over 10 harms corals (Rogers 1990); 0 at 100 (our '
            'choice)\n')
    fac = ('[[carbonatePlatform.factory]]\nname = "{n}"\nsediment = {s}\n'
           'max_rate = {g:g}  # m/ka (Masiero et al. 2020, Table 2)\n'
           'extinction = {k:g}  # 1/m (2025 CarboCAT parameter file)\n'
           'saturation = {sat:g}  # W/m2 (idem)\ncellular = false\n'
           'max_depth = "light"\n')
    toml = (_sed(BAY, [1, 0, 0, 0, 0, 0]) + _time(1, 20, 0) +
            '[paleoEnvironment.salinity]\nopen_sea = 35\n'
            '[paleoEnvironment.water]\nopen_edges = ["west", "south"]\n'
            'mixing = 10.09  # m2/a at the surface (Kaufman et al. 1991)\n'
            'mixing_decay = 0.1  # 1/m\ndispersivity = 950  # m\n'
            '[paleoEnvironment.suspension]\n'
            'settling_velocity = [0.026, 0.049, 0.067, 0, 0, 0.03]  # m/day\n'
            'critical_velocity = [8.25, 20.35, 70.5, 0, 0, 25.25]  # m/day\n'
            'dry_density = 1590  # kg/m3: 2650 kg/m3 grains, porosity 0.4\n'
            + _bay_inflows() +
            '[carbonatePlatform]\ninsolation = 2250  # W/m2 (2025 CarboCAT)\n'
            + fac.format(n='coral', s=5, g=4.5, k=0.16, sat=400) + resp
            + fac.format(n='ramp', s=4, g=2.5, k=0.06, sat=70))
    return dict(
        title='Turbid bay: corals limited by suspended sediment',
        process='the bay, rivers and suspended load of example 79 '
                '(Gratacos et al. 2009) for 20 ka in 1 ka steps at a '
                'constant sea level, with two light-driven factories of '
                '[carbonatePlatform] instead of its producers: a coral '
                'factory (the reef of Masiero et al. 2020) and a ramp '
                'factory (their interior 2). The coral factory makes less '
                'in turbid water: its production is scaled by a table of '
                'the suspended load of [paleoEnvironment] (ENV_SUSPENDED), '
                '1 up to 10 mg/L, the level above which suspended sediment '
                'harms corals (Rogers 1990), falling to 0 at 100 mg/L (our '
                'choice); the ramp factory has no such limit. One variant '
                'without the table',
        analog='reefs kept away from river plumes and confined to clear '
               'water (Rogers 1990; Woolfe and Larcombe 1999), as on the '
               'Garraf horst of the Langhian Valles-Penedes Basin '
               '(Gratacos et al. 2009)',
        check=('The log lists the coral factory with its suspended_sediment '
               'response and ends with its lowest factor (0, at 100.5 mg/L). '
               'run_examples.py also runs the variant into '
               'output/no_water_quality. check_examples.py prints the coral '
               'and ramp made by the suspended load (mean over the run) and '
               'draws turbid.png. The plume runs from the mouths to the open '
               'south-west: median 37 mg/L, 35 % of the bay under 10 mg/L. '
               'With the table the coral factory makes 4.85 km3 against '
               '9.67 km3 without it: 9.7 m in water under 10 mg/L (9.8 m '
               'without), 5.6 m at 10-30 mg/L, 2.7 m at 30-100 and 0.8 m '
               'above 100 (9.3-9.9 m without); the ramp takes the room left '
               '(19.91 against 15.79 km3). The horst in clear water keeps '
               'its corals, as on the Garraf horst. Our choices: the factor '
               '0 at 100 mg/L and the two factories (rates of Masiero et al. '
               '2020); nothing is tuned.'),
        cellside=BAY_CS,
        maps={'bathymetry': ('BATHYMETRY', z)},
        curves={},
        variants={
            'no_water_quality': ([], 'the run without the water-quality '
                                 'table', {resp: ''})},
        toml=toml)


@example
def mixed_shelf_lagoon():
    """Our own set-up: a shelf lagoon behind a carbonate margin, with mud
    from the coast, the carbonate supply of the water and soil on exposed
    tops"""
    t = np.arange(0, 501, 1.0)
    sea = 4 * np.sin(2 * np.pi * t / 200) + 0.02 * t
    x = (np.arange(100) + 0.5) * 150.0
    z = np.where(x < 3300.0, 8.0 - x / 300.0, -3.0)
    z = np.where(x > 10500.0, np.maximum(-3.0 - (x - 10500.0) / 30.0,
                                         -150.0), z)
    z = np.repeat(z[:, None], 50, axis=1)
    fac = ('[[carbonatePlatform.factory]]\nname = "{n}"\nsediment = {s}\n'
           'max_rate = {g:g}  # m/ka\nextinction = {k:g}  # 1/m\n'
           'saturation = 60\nclastic_tolerance = {g:g}  # m/ka of mud\n')
    return dict(
        title='Mixed shelf lagoon',
        process='a coastal plain falling 1 m in 300 m to a shelf 3 m deep '
                'and 7 km wide whose edge drops at 1 in 30 to 150 m (100 x '
                '50 cells of 150 m); the sea level swings 4 m over 200 ka and '
                'rises 0.02 m/ka, 500 steps of 1 ka. The three factories of '
                'example 94 (0.5, 0.4 and 0.1 m/ka) grow where they can: '
                'mud rains from the coast (hemipelagic 0.1 m/ka at the shore, '
                'the low end of 0.05 to 0.5 m/ka, falling off over 2 km), and a factory stops where the mud '
                'builds up at its own peak rate (clastic_tolerance); the '
                'water on the shelf brings carbonate from the open sea (30 m '
                'and deeper) by mixing of 10 m2/s and gives 1.5e-5 m of '
                'sediment a metre (supply_mixing, supply_yield); exposed '
                'platform sediment is altered to soil at 0.02 m/ka down to 1 '
                'm. Our choices: the tolerances, the mixing (within the 1 to '
                '100 m2/s of shallow banks), the soil rate and depth',
        analog='mixed carbonate-siliciclastic shelves where reefs and '
               'carbonate sand keep away from muddy coasts and the inner '
               'lagoon makes less as the water loses its carbonate on the '
               'way from the margin (e.g. the Great Barrier Reef shelf and '
               'the Great Bahama Bank; Broecker and Takahashi 1966)',
        check=("The log lists the carbonate supply (mixing 10 m2/s, yield 1.5e-05 m per m of water, open sea from 30 m), the soil (sediment 5 at 0.02 m/ka down to 1 m) and each factory's clastic tolerance, and ends with the pelagic rain (0.724 km3 of mud), what each factory made (euphotic 0.319, oligophotic 0.531, aphotic 0.276 km3), the highest clastic accumulation at a node (0.094 m/ka), 1.510 km3 not made for want of carbonate supply (the lowest share left 0) and 0.111 km3 altered to soil. check_examples.py gives what is laid in four zones across the shelf with the clastic share, the mean supply share on wet nodes and the soil (CARB_SOIL), and draws shelf.png: coastal plain 0-3.3 km carbonate 0.139 km3, clastic share 0.36, supply 0.22, soil 0.030 km3; inner lagoon 3.3-6.9 km carbonate 0.257, clastic 0.35, supply 0.27, soil 0.019; outer lagoon 6.9-10.5 km carbonate 0.355, clastic 0.15, supply 0.46, soil 0.047; margin and slope carbonate 0.376, clastic 0.54, supply 0.99, soil 0.016 km3. The shelf makes less the farther its water is from the open sea: the supply share falls from about 1 at the margin to under 0.3 in the inner lagoon, and the supply, not the light, limits the platform (1.5 km3 not made against 1.1 made). The mud keeps the carbonate thin near the coast and builds the slope wedge once the coast reaches the margin late in the run. The platform keeps up with the highstands (top near 13 m) and is exposed at the end; each exposure alters its top to soil, up to 3.5 m in a column over all exposures, and the volume of the deposit does not change. Our choices: the tolerances, the mixing, the soil rate and depth, the mud rate (the low end of 0.05 to 0.5 m/ka); no number was tuned."),
        cellside=150.0,
        curves={'sealevel': ([[a, b] for a, b in zip(t, sea)],
                             'relative sea level (m) vs time (ka): '
                             '4 sin(2 pi t / 200) + 0.02 t')},
        maps={'bathymetry': ('BATHYMETRY', z)},
        toml=_sed([0.5, 0.25, 0.1, 0.004, 0.5], [0, 0, 0, 0, 0])
        + _time(1, 500, 0, 'sealevel')
        + '[pelagic]\nrate = 0.001  # m/ka of mud far from the coast\n'
        'composition = [0, 0, 0, 1, 0]\nhemipelagic = 0.1  # m/ka at the '
        'shore\nhemipelagic_composition = [0, 0, 0, 1, 0]\n'
        'shore_length = 2000  # m\nmin_depth = 0\nfull_depth = 1  # m\n'
        '[carbonatePlatform]\ninsolation = 400\n'
        'edges = ["mirror", "wrap"]  # x, y: a strip of coast\n'
        'random_seed = 1\n'
        'supply_mixing = 10  # m2/s\nsupply_yield = 1.5e-5\n'
        'open_sea_depth = 30  # m\n'
        'soil_sediment = 5\nsoil_rate = 0.02  # m/ka\nsoil_depth = 1  # m\n'
        + fac.format(n='euphotic', s=1, g=0.5, k=0.8)
        + fac.format(n='oligophotic', s=2, g=0.4, k=0.1)
        + fac.format(n='aphotic', s=3, g=0.1, k=0.005))

ORDER = ['scree_apron', 'braided_gravel_sheet', 'sinuous_floodbelt',
         'birdsfoot_lobes', 'cuspate_wavefront', 'tidal_funnel',
         'strandplain_drift', 'ooid_ramp', 'windward_rim', 'lagoon_ring',
         'reef_versus_river', 'pinnacle_field', 'basin_floor_lobes',
         'gullied_slope', 'halfgraben_lake', 'thrustfront_wedge',
         'releasing_bend_trough', 'falling_stage_wedge',
         'drowning_shoreline', 'cyclothem_stack', 'incised_valley_fill',
         'longshore_spit', 'sheetflood_fan_delta',
         'reef_gap_fans', 'compacting_mud_delta',
         'relay_ramp_rift', 'flexural_sag_delta', 'offset_fan_belt',
         'listric_rollover_delta', 'blind_thrust_fold',
         'footwall_uplift_gulf', 'fault_bend_piggyback',
         'detachment_fold_growth', 'thrust_range_foreland',
         'thrust_load_foredeep', 'orographic_range_rain',
         'critical_taper_wedge', 'trishear_folded_layers',
         'thrust_stack_repeat', 'fan_delta_collapse',
         'karst_cycle_platform', 'macrotidal_estuary',
         'pelagic_drape_ccd', 'silled_basin_source_rock',
         'salt_withdrawal_minibasins', 'backstripped_shelf_margin',
         'cuesta_scarp_retreat', 'carbonate_factory_ramp',
         'cemented_platform_top', 'delta_supply_ensemble',
         'delta_calibration', 'synthetic_seismic_margin',
         'rift_provenance_fans', 'shoreface_facies_cycles',
         'gulf_rift_checkpoints', 'ria_stability_control',
         'deltaic_reservoir_export', 'shelf_sediment_budget',
         'imported_fault_interpretation', 'shelf_systems_tracts',
         'upland_river_margin', 'tsunami_sand_sheet',
         'outburst_flood_fan', 'storm_washover_reworking',
         'tsunami_sensitivity_ensemble', 'kalpakkam_tsunami_sheet',
         'orographic_rain_shadow', 'law_detachment_block',
         'law_capacity_block', 'law_linear_decline_block',
         'law_parabolic_block', 'law_abrasion_block', 'law_cover_block',
         'law_saltation_block', 'law_rock_units_block',
         'nonlinear_creep_ridge', 'canyon_fed_slope_apron',
         'producer_community_ramp', 'river_fed_carbonate_bay',
         'deflation_plain_lake', 'half_graben_fan_delta_reef',
         'half_graben_no_clastics', 'classed_community_ramp',
         'beach_fed_dune_field', 'sand_sea_damp_sheets',
         'outwash_loess_blanket', 'strike_slip_offset_drainage',
         'migrating_flexural_foredeep', 'margin_trajectories_wheeler',
         'wave_fronts_shoal_breakwater', 'fuzzy_carbonate_platform',
         'light_factory_mosaic', 'exposed_factory_cycles',
         'active_layer_ramp', 'trade_wind_atoll',
         'keep_up_factory_statistics', 'central_luconia_platform',
         'onshore_island_progradation', 'luconia_platform_seismic',
         'downslope_carried_facies', 'current_swept_horst',
         'backstepping_isolated_platform', 'reef_rubble_ramp',
         'mixed_shelf_lagoon', 'solver_wave_ramp',
         'fault_block_couplings', 'bahama_bank_supply',
         'luconia_measured_inputs', 'luconia_fitted_drowning',
         'seaway_current_platform', 'turbid_bay_coral_limit']


def folder(i, name):
    return f'{i + 1:02d}_{name}'


def build(i, name):
    e = EX[name]()
    fname = folder(i, name)
    d = os.path.join(HERE, fname)
    os.makedirs(os.path.join(d, 'maps'), exist_ok=True)
    os.makedirs(os.path.join(d, 'curves'), exist_ok=True)
    for f, (key, arr) in e['maps'].items():
        write_grid(os.path.join(d, 'maps', f + '.grid'), key, arr,
                   e.get('cellside'))
    for f, (rows, comment) in e['curves'].items():
        write_curve(os.path.join(d, 'curves', f + '.toml'), rows, comment)
    for f, text in e.get('files', {}).items():  # e.g. interpretation files
        os.makedirs(os.path.dirname(os.path.join(d, f)), exist_ok=True)
        with open(os.path.join(d, f), 'w') as out:
            out.write(text)
    D = f'examples/{fname}'
    body = e['toml'].replace('{D}', D)
    head = (f'# {e["title"]}\n# Analog: {e["analog"]}\n'
            f'# Run from the SedArch_Python_GUI_v2 folder:\n'
            f'#   python -m sedarch {D}/run.toml\n\n'
            f'title = "{e["title"]}"\n'
            f'output = "{D}/output/result.gridb"\n'
            + e.get('top', '').replace('{D}', D) + '\n' +
            f'[grid]\ncellside = {e.get("cellside", CS):g}  # m\n' +
            e.get('grid', '') + '\n'
            f'[bathymetry]\nfile = "{D}/maps/bathymetry.grid"\n\n')
    body = body.replace('\n[', '\n\n[')
    text = head + body
    if '[[channel]]' in text:
        text = _mean_rates(text)[0]
    with open(os.path.join(d, 'run.toml'), 'w') as f:
        f.write(text)
    # variants: the run with some tables left out or values changed, each
    # to output/<name>
    for v, spec in e.get('variants', {}).items():
        drop, note = spec[0], spec[1]
        swap = spec[2] if len(spec) > 2 else {}
        os.makedirs(os.path.join(d, 'variants'), exist_ok=True)
        vh = head.replace(f'{D}/run.toml',
                          f'{D}/variants/{v}.toml').replace(
            f'output = "{D}/output/result.gridb"',
            f'output = "{D}/output/{v}/result.gridb"').replace(
            f'# Analog: {e["analog"]}\n', f'# Variant: {note}\n')
        with open(os.path.join(d, 'variants', v + '.toml'), 'w') as f:
            vb = _drop_tables(body, drop)
            for old, new in swap.items():  # values changed in the variant
                assert vb.count(old) == 1, (v, old)
                vb = vb.replace(old, new)
            f.write(vh + vb)
    run = f'python -m sedarch {D}/run.toml'
    if 'ensemble' in e:
        with open(os.path.join(d, 'ensemble.toml'), 'w') as f:
            f.write(_mean_rate_ensemble(e['ensemble'].replace('{D}', D),
                                        text)[0])
        run = f'python -m sedarch --ensemble {D}/ensemble.toml'
    with open(os.path.join(d, 'NOTE.md'), 'w') as f:
        f.write(f'# {e["title"]}\n\n'
                f'**Setting.** {e["process"][0].upper()}{e["process"][1:]}.'
                f'\n\n**Nearest analog.** {e["analog"]}.\n\n'
                f'**What to check.** {e["check"]}\n\n'
                f'Run (from `SedArch_Python_GUI_v2`):\n\n'
                f'```bash\n{run}\n```\n\n'
                + (f'The members are written to `{D}/output/ensemble/` '
                   '(`members.csv`, `sensitivity.csv`). '
                   if 'ensemble' in e else
                   f'The result is written to `{D}/output/result.gridb`; '
                   'open it in the GUI viewer. ') +
                '`python examples/check_examples.py '
                f'{fname}` prints the measures to compare with the analog.\n')
    return fname


def truth(program=None):
    """Twin experiment of delta_calibration: run the truth (TRUTH_51) and
    write the observed maps (maps/observed_isopach.grid, the deposit
    thickness, and maps/observed_top.grid, the surface at the end) and
    the observed measures (put into the targets of ensemble.toml)"""
    import subprocess
    import tempfile
    from check_examples import Result
    program = program or [sys.executable, '-m', 'sedarch']
    name = 'delta_calibration'
    fname = folder(ORDER.index(name), name)
    d = os.path.join(HERE, fname)
    maps = {'observed_isopach': 'ISOPACH', 'observed_top': 'HORIZON'}
    for f, key in maps.items():                # Placeholders first
        path = os.path.join(d, 'maps', f + '.grid')
        if not os.path.exists(path):
            write_grid(path, key, np.zeros((NX, NY)))
    root = os.path.dirname(HERE)
    with tempfile.TemporaryDirectory() as tmp:
        out = os.path.join(tmp, 'truth.gridb')
        args = list(program) + [f'examples/{fname}/run.toml']
        for s in TRUTH_51 + [f"output='{out}'"]:
            args += ['--set', s]
        mfile = os.path.join(tmp, 'measures.toml')
        with open(mfile, 'w') as f:                # The [[measure]] tables
            f.write(ENSEMBLE_51.split('# Observations')[0].replace(
                '{D}', f'examples/{fname}'))
        args += ['--measures', mfile]
        subprocess.run(args, cwd=root, check=True, capture_output=True)
        r = Result(out)
        write_grid(os.path.join(d, 'maps', 'observed_isopach.grid'),
                   'ISOPACH', r.surf[-1] - r.surf[0])
        write_grid(os.path.join(d, 'maps', 'observed_top.grid'), 'HORIZON',
                   r.abs_top[-1])
        with open(os.path.join(tmp, 'measures.csv')) as f:
            print(f.read(), end='')


def main(argv):
    if argv[:1] == ['--truth']:
        truth(argv[1:] or None)
        return
    names = argv or ORDER
    for n in names:
        if n[:2].isdigit() and n[2:3] == '_':  # a folder name: 05_cuspate_...
            n = n[3:]
        if n not in EX:
            sys.exit(f'unknown example {n}; choose from {", ".join(ORDER)}')
        print(build(ORDER.index(n), n))


if __name__ == '__main__':
    main(sys.argv[1:])
