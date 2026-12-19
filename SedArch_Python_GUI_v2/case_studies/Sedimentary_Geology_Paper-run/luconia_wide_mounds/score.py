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
"""Score the wide-mound runs of Central Luconia on the measures of example 109.

Run from the SedArch_Python_GUI_v2 folder:
    python case_studies/Sedimentary_Geology_Paper-run/luconia_wide_mounds/score.py      # all stored results, writes scores.csv
    python case_studies/Sedimentary_Geology_Paper-run/luconia_wide_mounds/score.py 7    # cases run again, in cases/<case>/output
"""
import csv, os, sys, tempfile, zipfile
HERE = os.path.dirname(os.path.abspath(__file__)); GUI = os.path.join(HERE, '..', '..', '..')
sys.path[:0] = [os.path.join(GUI, 'examples'), GUI]
import check_examples, sedarch_check
CASES = ['5x10', '7', '8', '10', '9_p300']

def row(case, path):
    v, fit, held = check_examples._luconia_score(sedarch_check.Result(path))[:3]
    return dict(case=case, fitted_passed=sum(map(bool, fit.values())), held_out_passed=sum(map(bool, held.values())),
                missed=' '.join(k for k in fit if not fit[k]), **{k: round(float(x), 2) for k, x in v.items()})

if __name__ == '__main__':
    if sys.argv[1:]:
        for case in sys.argv[1:]: print(row(case, os.path.join(HERE, 'cases', case, 'output', 'result.gridb')))
        sys.exit()
    rows = []
    for case in CASES:
        with tempfile.TemporaryDirectory() as tmp:
            rows.append(row(case, zipfile.ZipFile(os.path.join(HERE, 'results', case)).extract(case + '.gridb', tmp)))
        print(rows[-1], flush=True)
    with open(os.path.join(HERE, 'scores.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, rows[0]); w.writeheader(); w.writerows(rows)
