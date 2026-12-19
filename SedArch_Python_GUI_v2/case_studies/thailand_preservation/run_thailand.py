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
"""2004 Indian Ocean tsunami, Andaman Sea coast of Thailand: forward sand
sheets for the three run-up groups of Szczucinski (2012) and what of them
survives soil mixing, with the SedArch v2 high-energy event module and its
preservation tool (sedarch.highEnergyEvents.preservation).

Published (Szczucinski 2012, Nat Hazards 60:115-133, doi:10.1007/s11069-011-
9956-8)
  Fig. 5: sheet thickness against distance inland for run-up < 3 m, 3-6 m and
    > 6 m (read from the figure): thickest 52 cm (run-up > 6 m, about 80 m
    inland); with run-up < 3 m no sheet reaches 10 cm (at most about 7 cm);
    sheets of 10 cm or more end about 580 m inland (run-up > 6 m) and about
    410 m (3-6 m); the furthest deposits lie about 920 m (< 3 m), 1000 m
    (3-6 m) and 1170 m (> 6 m) inland.
  Text: new soil mixes the top 10 cm (pre-tsunami topsoil about 10 cm);
    deposits of 1-2 cm were unrecognisable after one year; sheets thinner
    than 10 cm will not be kept, so run-up < 3 m leaves no record and for
    larger tsunamis only about 50 % of the inundation (about 550 m) is
    recorded; within about 50 m of the shore the flow eroded or bypassed.
  Run-up heights at the inundation limit from < 3 m to almost 10 m.
Assumed (no transect profile is published): run-up height 2.5, 4.5 and 8 m
  with inundation 920, 1000 and 1170 m (the furthest deposits of each group);
  a plain of uniform slope run-up / inundation; shoreface 1:60, source to
  30 m deep, grain mix, Froude 0.9 and three waves as in examples 62 and 66;
  water level at the shore 1.31 x run-up height (the ratio fitted at
  Kalpakkam, example 66: 5.5 m for 4.2 m).
Calibrated: source thickness of each group, so that its thickest sheet is
  the thickest measured (7, 42 and 52 cm); one common source puts a sheet of
  about 1 m on the < 3 m transect, so the source has to grow with the wave.
  The 10 cm limits and the preserved fractions are predictions.
Run: python case_studies/thailand_preservation/run_thailand.py
     (writes runs/, not kept)
"""
import csv
import math
import os
import subprocess
import sys
from pathlib import Path

import numpy as np

SEDARCH = Path(os.environ.get(
    "SEDARCH", Path(__file__).resolve().parents[2]))
sys.path.insert(0, str(SEDARCH))
from sedarch.highEnergyEvents import preservation as P  # noqa: E402

HERE = Path(__file__).resolve().parent
RUNS = HERE / "runs"
RUNS.mkdir(exist_ok=True)

# group: run-up height (m), inundation (m), measured: thickest (cm),
# furthest sheet >= 10 cm (m; None = no sheet reaches 10 cm)
GROUPS = {
    "runup_below_3m": (2.5, 920, 7, None),
    "runup_3_to_6m": (4.5, 1000, 42, 410),
    "runup_above_6m": (8.0, 1170, 52, 580),
}
CS = 5.0
OFF = 1800.0           # m of shoreface in the grid (down to 30 m)
RATIO = 5.5 / 4.2      # shore water level / run-up height (example 66)
FR = 0.9
DIAM = [1, 0.5, 0.25, 0.125]
FRAC = [0.15, 0.4, 0.3, 0.15]
MIXING = [0.02, 0.05, 0.10]


def build(name, hr, R, thick, ratio=RATIO):
    nx = int((OFF + R + 300) / CS)
    x = (np.arange(nx) + 0.5) * CS - OFF
    z = np.where(x < 0, x / 60.0, x * hr / R)
    z = np.repeat(z[:, None], 3, axis=1)
    g = RUNS / f"{name}.grid"
    with open(g, "w") as f:
        f.write(f"NX = {nx}\nNY = 3\nCELLSIDE = {CS:g}\nBATHYMETRY =\n")
        for iy in range(3):
            f.write(" ".join(f"{v:.3f}" for v in z[:, iy]) + "\n")
    t = RUNS / f"{name}.toml"
    t.write_text(f'''title = "Thailand {name}"
output = "{RUNS / (name + '.gridb')}"
[grid]
cellside = {CS:g}
[bathymetry]
file = "{g}"
[sediments]
diameters = [{", ".join(f"{d:g}" for d in DIAM)}]
base_fractions = [{", ".join(f"{f:g}" for f in FRAC)}]
[time]
start = 0
step_duration = 1
step_count = 3
sealevel = 0
sealevel_curve = [[0, 0]]
[highEnergyEvents]
event_times = [0.5, 1.5, 2.5]
shore_flow_depth = {ratio * hr:.4f}
froude_number = {FR:g}
inundation_distance = {R:g}
runup_height = {hr:g}
source_depth = 30
source_thickness = {thick:.6f}
settling = "dietrich"
''')
    return t


def run(name, hr, R, thick, ratio=RATIO):
    t = build(name, hr, R, thick, ratio)
    p = subprocess.run([sys.executable, "-m", "sedarch", str(t)], cwd=SEDARCH,
                       capture_output=True, text=True)
    if p.returncode:
        raise SystemExit(p.stdout + p.stderr)
    (RUNS / f"{name}.log").write_text(p.stdout)
    sheet, dist, reach, _ = P.sheet_and_distance(str(t))
    return sheet[:, 1], np.where(np.isfinite(dist[:, 1]), dist[:, 1], 0), reach


def calibrate(group):
    hr, R, top, _ = GROUPS[group]
    lo, hi = 1e-4, 0.5
    for _ in range(22):
        mid = math.sqrt(lo * hi)
        th, _, _ = run("calibrate", hr, R, mid)
        if th.max() < top / 100:
            lo = mid
        else:
            hi = mid
    return math.sqrt(lo * hi)


def main():
    rows, src = [], {}
    for name, (hr, R, top, lim10) in GROUPS.items():
        thick = src[name] = calibrate(name)
        th, d, reach = run(name, hr, R, thick)
        cover = th > P.COVER
        print(f"{name}: run-up {hr:g} m, inundation {R} m, shore level "
              f"{RATIO * hr:.2f} m, source {1000 * thick:.2f} mm per wave; sheet thickest {100 * th.max():.1f} cm "
              f"(measured {top}), reaches {d[cover].max():.0f} m")
        for x in (50, 100, 200, 300, 400, 500, 600, 800, 1000):
            if x < R:
                i = int(np.argmin(abs(d - x) + 1e9 * (d == 0)))
                print(f"   {x:5d} m: {100 * th[i]:5.1f} cm")
        res = P.preserved(th[:, None], d[:, None], reach, MIXING)
        for m, lim, lp, ar, vo in res:
            meas = ("" if m != 0.10 else
                    "  (measured: no sheet reaches 10 cm)" if lim10 is None
                    else f"  (measured about {lim10} m, "
                         f"{100 * lim10 / R:.0f}%)")
            print(f"   kept under {100 * m:g} cm mixing: to {lim:.0f} m "
                  f"({lp:.0f}% of inundation), {ar:.0f}% of the sheet "
                  f"area{meas}")
        rows.append([name, f"{1000 * thick:.3f}", hr, R, top, lim10 if lim10 else "",
                     f"{100 * th.max():.1f}", f"{d[cover].max():.0f}"]
                    + [f"{lp:.0f}" for _, _, lp, _, _ in res])
    # sensitivity on the > 6 m transect: shore level and source
    hr, R, _, _ = GROUPS["runup_above_6m"]
    thick = src["runup_above_6m"]
    for ratio, k in ((1.0, 1), (1.6, 1), (RATIO, 0.5), (RATIO, 2)):
        th, d, reach = run("sens", hr, R, thick * k, ratio)
        lim = P.preserved(th[:, None], d[:, None], reach, [0.10])[0]
        print(f"> 6 m, shore level {ratio:.2f} x run-up, source x{k}: "
              f"thickest {100 * th.max():.1f} cm, >= 10 cm to {lim[1]:.0f} m "
              f"({lim[2]:.0f}%)")
    with open(HERE / "thailand_results.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["group", "source_mm_per_wave", "runup_m", "inundation_m", "thickest_measured_cm",
                    "limit_10cm_measured_m", "thickest_model_cm",
                    "sheet_reach_model_m"]
                   + [f"kept_{100 * m:g}cm_percent_of_inundation"
                      for m in MIXING])
        w.writerows(rows)


if __name__ == "__main__":
    main()
