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
"""2011 Tohoku-oki tsunami, Sendai Plain: forward sand sheets on six
shore-normal transects with the SedArch v2 high-energy event module.

Published inputs
  Abe et al. 2012 (doi:10.1016/j.sedgeo.2012.05.004), Table 1: inundation
    distance R and ground elevation at the inundation limit Hr (T.P.) for
    transects A, B, E, I (long, low-lying) and F, S (short); measured limit
    of the sand (>0 cm) and of the >=0.5 cm sand.
  Naruse and Abe 2017 (doi:10.1002/2017JF004226), transect B: water level
    6.5 m T.P. at the coastal forest (used as the shore water level of all
    transects, since the wave was alike along the plain, Abe et al. 2012);
    grain classes 406, 268, 177, 117 um; their inverted suspended load
    (0.36, 0.65, 0.13, 0.03 %) used as the composition of the source; beach
    and dunes eroded to 2 m.
  Froude number 0.6: upper end of 0.48-0.60 modelled at the end of the
    thick sand (Horikawa et al. 2012, quoted by Abe et al. 2012).
Assumed: plain of uniform slope Hr / R (no dune or seawall), shoreface 1:60.
Calibrated: source thickness, so that the thickest sand on transect B is
  34 cm (measured maximum, Abe et al. 2012); all other transects use the same
  value, and the sand limits are predictions.
Run: python case_studies/sendai_plain/run_sendai.py
  The calibration and sensitivity runs go to runs/ (not kept). The final
  runs of the six transects are kept in output/ (<name>.toml, .grid,
  .gridb), with output/profiles.csv (sheet along each transect) and
  output/preservation_B.csv (preservation tool on transect B).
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
from sedarch.io.result_file import read_result  # noqa: E402

HERE = Path(__file__).resolve().parent
RUNS = HERE / "runs"
RUNS.mkdir(exist_ok=True)
OUT = HERE / "output"


def _rel(p):
    """path written in the inputs: relative to the SedArch folder"""
    try:
        return p.relative_to(SEDARCH).as_posix()
    except ValueError:
        return str(p)

# transect: R (m), Hr (m), measured sand limit (m), measured >=0.5 cm limit (m)
TRANSECTS = {
    "A": (4050, 2.6, 3950, 2320),
    "B": (4010, 3.1, 3910, 2990),
    "E": (2710, 1.3, 2680, 2070),
    "I": (3650, 1.8, 3630, 2490),
    "F": (600, 5.2, 590, 590),
    "S": (1000, 4.0, 970, 970),
}
CS = 10.0
OFF = 300.0          # m of shoreface in the grid
H0 = 6.5             # m T.P. at the shore
FR = 0.6
DIAM = [0.406, 0.268, 0.177, 0.117]
FRAC = [0.36, 0.65, 0.13, 0.03]
FRAC = [f / sum(FRAC) for f in FRAC]


def build(name, R, Hr, thick, h0=H0, fr=FR, where=RUNS):
    nx = int((OFF + R + 400) / CS)
    x = (np.arange(nx) + 0.5) * CS - OFF          # distance from the shore
    z = np.where(x < 0, x / 60.0, x * Hr / R)
    z = np.repeat(z[:, None], 3, axis=1)
    g = where / f"{name}.grid"
    with open(g, "w") as f:
        f.write(f"NX = {nx}\nNY = 3\nCELLSIDE = {CS:g}\nBATHYMETRY =\n")
        for iy in range(3):
            f.write(" ".join(f"{v:.3f}" for v in z[:, iy]) + "\n")
    t = where / f"{name}.toml"
    t.write_text(f'''title = "Sendai transect {name}"
output = "{_rel(where / (name + '.gridb'))}"
[grid]
cellside = {CS:g}
[bathymetry]
file = "{_rel(g)}"
[sediments]
diameters = [{", ".join(f"{d:g}" for d in DIAM)}]
base_fractions = [{", ".join(f"{f:.4f}" for f in FRAC)}]
[time]
start = 0
step_duration = 1
step_count = 1
sealevel = 0
sealevel_curve = [[0, 0]]
[highEnergyEvents]
event_times = [0.5]
shore_flow_depth = {h0:g}
froude_number = {fr:g}
inundation_distance = {R:g}
runup_height = {Hr:g}
source_depth = 2
source_thickness = {thick:.5f}
settling = "dietrich"
''')
    return t, x


def run(name, R, Hr, thick, h0=H0, fr=FR, where=RUNS):
    where.mkdir(exist_ok=True)
    t, x = build(name, R, Hr, thick, h0, fr, where)
    p = subprocess.run([sys.executable, "-m", "sedarch", str(t)], cwd=SEDARCH,
                       capture_output=True, text=True)
    if p.returncode:
        raise SystemExit(p.stdout + p.stderr)
    if where is RUNS:
        (RUNS / f"{name}.log").write_text(p.stdout)
    r = read_result(str(where / f"{name}.gridb"))
    top, base = r.layers[-1], r.layers[0]
    th = np.maximum(np.array(top.surface)[:, 1] - np.array(base.surface)[:, 1], 0)
    frac = np.array(top.sed)[:, :, 1]             # class fractions, middle row
    mean = np.where(th > 0, (frac * np.array(DIAM)[:, None]).sum(axis=0)
                    / frac.sum(axis=0), np.nan)
    return x, th, mean


def limit(x, th, v):
    land = (x > 0) & (th >= v)
    return float(x[land].max()) if land.any() else 0.0


def calibrate():
    lo, hi = 0.01, 5.0
    for _ in range(25):
        mid = math.sqrt(lo * hi)
        x, th, _ = run("B", *TRANSECTS["B"][:2], mid)
        if th[x > 0].max() < 0.34:
            lo = mid
        else:
            hi = mid
    return math.sqrt(lo * hi)


def flow(x, R, Hr, h0=H0):
    eta = h0 + (Hr - h0) * x / R
    h = np.maximum(eta - x * Hr / R, 0)
    return h, FR * np.sqrt(9.81 * h)


def main():
    thick = calibrate()
    print(f"calibrated source thickness {thick:.4f} m")
    rows, prof = [], []
    for name, (R, Hr, sand, half) in TRANSECTS.items():
        x, th, mean = run(name, R, Hr, thick, where=OUT)
        prof += [[name, f"{xi:g}", f"{ti:.6f}",
                  f"{1000 * mi:.1f}" if ti > 0 else ""]
                 for xi, ti, mi in zip(x, th, mean) if xi > 0]
        s0, s5 = limit(x, th, 1e-4), limit(x, th, 0.005)
        print(f"{name}: R {R} m; sand (>0.1 mm) to {s0:.0f} m "
              f"({100*s0/R:.0f}%, measured {sand}); >=0.5 cm to {s5:.0f} m "
              f"({100*s5/R:.0f}%, measured {half}, {100*half/R:.0f}%)")
        rows.append([name, R, Hr, sand, half, round(s0), round(s5)])
        if name == "B":
            h, u = flow(x, R, Hr)
            for d in (200, 500, 1000, 1200, 1600, 1800, 2000, 2500, 3000, 3500):
                i = int(np.argmin(abs(x - d)))
                print(f"   B {d:5d} m: depth {h[i]:.2f} m, speed {u[i]:.2f} m/s, "
                      f"sand {100*th[i]:.2f} cm, mean {1000*mean[i]:.0f} um")
            for lo_, hi_ in ((100, 1200), (1200, 3000), (3000, 4000)):
                m = (x >= lo_) & (x <= hi_)
                print(f"   B {lo_}-{hi_} m: sand {100*th[m].min():.2f}-"
                      f"{100*th[m].max():.2f} cm")
    # sensitivity: lower shore water level on B
    for h0, fr, k in ((4.0, FR, 1), (8.0, FR, 1), (H0, 0.48, 1), (H0, FR, 0.5),
                      (H0, FR, 2)):
        x, th, _ = run("B_sens", *TRANSECTS["B"][:2], thick * k, h0, fr)
        print(f"B shore level {h0} m, Froude {fr}, source x{k}: >=0.5 cm to "
              f"{limit(x, th, 0.005):.0f} m, sand to {limit(x, th, 1e-4):.0f} m, "
              f"max {100*th[x > 0].max():.1f} cm")
    with open(HERE / "sendai_results.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["transect", "R_m", "Hr_m", "sand_limit_measured_m",
                    "half_cm_limit_measured_m", "sand_limit_model_m",
                    "half_cm_limit_model_m"])
        w.writerows(rows)
    with open(OUT / "profiles.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow([f"# calibrated source thickness {thick:.4f} m"])
        w.writerow(["transect", "x_m", "thickness_m", "mean_diameter_um"])
        w.writerows(prof)
    p = subprocess.run([sys.executable, "-m", "sedarch.highEnergyEvents."
                        "preservation", _rel(OUT / "B.toml"), "--csv",
                        str(OUT / "preservation_B.csv")], cwd=SEDARCH,
                       capture_output=True, text=True)
    if p.returncode:
        raise SystemExit(p.stdout + p.stderr)
    print("preservation, transect B:\n" + p.stdout)


if __name__ == "__main__":
    main()
