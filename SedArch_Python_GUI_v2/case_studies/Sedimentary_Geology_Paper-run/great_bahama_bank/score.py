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
"""Score the Great Bahama Bank runs on the seven measures of the paper (its Table 2).

Run from the SedArch_Python_GUI_v2 folder:
    python case_studies/Sedimentary_Geology_Paper-run/great_bahama_bank/score.py                 # all stored results, writes scores.csv
    python case_studies/Sedimentary_Geology_Paper-run/great_bahama_bank/score.py s60_m3_flat_H2  # cases run again, in cases/<case>/output
"""
import csv, glob, os, re, sys, tempfile, zipfile
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', '..', '..'))
import sedarch_check as c
T0, XM0, X_EDGE = 10700.0, 97.0, 70.0   # ka; margin at 10.7 Ma and modern edge, km from the west end
SITES = {'1005': 1.15, '1004': 2.80, '1003': 4.30, '1007': 12.06, '1006': 20.0}   # km from the modern edge

def score(path, rate):
    """The seven measures of one result: {name: (value, passed)}, and the water depth on the slope.
    rate: subsidence in m/ka, negative downwards"""
    r = c.Result(path); t = np.asarray(r.time); sea = np.asarray(r.sea)
    s = r.surf[:, :, 1] - rate * (t[-1] - t)[:, None]     # paleo frame: undo the subsidence still to come
    x = np.arange(s.shape[1]) * r.cellside / 1000
    def k(age): return int(np.argmin(np.abs(t - (T0 - age))))
    def edge(kk, w=30.0):   # westernmost node shallower than w m whose east side is all shallow (bank)
        d = sea[kk] - s[kk]; shallow = d < w
        i = len(x) - 1
        while i > 0 and shallow[i - 1]: i -= 1
        return x[i]
    def dip(kk, a, b):      # max dip (deg) between a and b km west of the edge
        e = edge(kk); m = (x <= e - a) & (x >= e - b)
        g = np.abs(np.diff(s[kk])) / (r.cellside); gm = np.r_[g, 0][m]
        return np.degrees(np.arctan(gm.max())) if gm.size else 0.0
    def mean_dip(kk, a, b):
        e = edge(kk); m = (x <= e - a) & (x >= e - b)
        i = np.where(m)[0]
        return np.degrees(np.arctan(abs(s[kk][i[-1]] - s[kk][i[0]]) / ((i[-1] - i[0]) * r.cellside))) if i.size > 1 else 0.0
    def top(kk, a1, a2):    # bank-top rise 5-10 km behind the edge at the earlier time
        e = edge(k(a1)); m = (x >= e + 5) & (x <= e + 10)
        if not m.any(): return float('nan')
        sf = r.surf[:, :, 1]
        return (sf[k(a2)][m] - sf[k(a1)][m]).mean()   # thickness laid (final frame)
    E = {a: edge(k(a)) for a in [10700, 8700, 5400, 3600, 3100, 2000, 1700, 600, 0]}
    res = {}
    res['1 progradation > 25 km'] = (XM0 - E[0], XM0 - E[0] > 25)
    res['2 ~10 km in last 2 My'] = (E[2000] - E[0], 7.5 <= E[2000] - E[0] <= 12.5)
    dc0, dc1 = dip(k(1700), 0, 3), dip(k(600), 0, 3)
    res['3 seq c > 4 km and steepens'] = ((E[1700] - E[600], dc0, dc1), E[1700] - E[600] > 4 and dc1 > dc0)
    ds = [dip(k(a), 0, 3) for a in (8700, 5400, 3100, 1700, 0)]
    res['4 foresets steepen upward'] = (ds, all(b >= a - 0.5 for a, b in zip(ds, ds[1:])) and ds[-1] > ds[0] + 2)
    md = mean_dip(k(0), 3, 12)
    res['5 mid-lower slope < 4 deg'] = (md, md < 4)
    fg = top(None, 8700, 3600); ea = top(None, 3600, 3100); ep = E[3600] - E[3100]   # sequences g-f and e
    res['6 f-g no aggradation; e aggrades, little progradation'] = ((fg, ea, ep), fg < 5 and ea > 20 and ep < 1)
    th = r.surf[-1, :, 1] - r.surf[0, :, 1]; e0 = E[0]; m = x < e0 - 3
    xmax = e0 - x[m][np.argmax(th[m])] if m.any() else float("nan")
    res['7 drift thickest ~20 km out'] = (xmax, 15 <= xmax <= 25)
    depth = {n: float(sea[-1] - np.interp(E[0] - a, x, r.surf[-1, :, 1])) for n, a in SITES.items()}
    return res, depth

def flat(v):
    return [flat(a) for a in v] if isinstance(v, (list, tuple)) else round(float(v), 2)

def rate_of(case):
    return float(re.search(r'factor = (\S+)', open(os.path.join(HERE, 'cases', case, 'run.toml')).read()).group(1))

def row(case, path):
    res, depth = score(path, rate_of(case))
    drowned = res['1 progradation > 25 km'][0] < -50   # no bank left, so no edge and no score
    q = re.match(r'(?:([\d.]+)ka_)?s(\d+)_m(\d+)_(flat|rising)_H([\d.]+)$', case)
    out = dict(case=case, step_ka=q[1] or 10, subsidence_m_per_My=q[2], margin_m_per_ka=q[3], floor=q[4],
               flow_thickness_m=q[5], bank='drowned' if drowned else 'kept')
    out['measures_passed'] = '' if drowned else sum(bool(v[1]) for v in res.values())
    for name, v in res.items():
        out[name] = '' if drowned else str(flat(v[0])); out['pass ' + name[0]] = '' if drowned else int(bool(v[1]))
    for n, d in depth.items(): out[f'water_depth_{n}_m'] = '' if drowned else round(d, 1)
    return out

if __name__ == '__main__':
    if sys.argv[1:]:
        for case in sys.argv[1:]:
            for k, v in row(case, os.path.join(HERE, 'cases', case, 'output', 'result.gridb')).items(): print(f'{k:56s} {v}')
        sys.exit()
    rows = []
    for z in sorted(glob.glob(os.path.join(HERE, 'results', '*'))):   # zip archives without an extension
        if not zipfile.is_zipfile(z): continue
        case = os.path.basename(z)
        with tempfile.TemporaryDirectory() as tmp:
            rows.append(row(case, zipfile.ZipFile(z).extract(case + '.gridb', tmp)))
        print(case, rows[-1]['bank'], rows[-1]['measures_passed'], flush=True)
    with open(os.path.join(HERE, 'scores.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, rows[0]); w.writeheader(); w.writerows(rows)
