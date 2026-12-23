"""Build the synthetic passive-margin example in examples/margin.

A margin rifted at 120 Ma (beta rising seaward) is filled by five intervals
that prograde seaward, with Airy isostasy and compaction, and an extra
regional tilt (subsidence) since 23 Ma that the backstrip does not know about (as dynamic
topography or a tectonic event would be). The script writes the present-day
horizon maps the backstrip starts from, the true paleo water depths to
compare with, well observations sampled from the truth and a facies map.

Run from the repository root:  python tools/make_example.py
"""

from pathlib import Path

import numpy as np

from paleobathy import core as pb
from paleobathy.core import write_grid_file

OUT = Path("examples/margin")
NX, NY, CS = 60, 40, 2000.0
RIFT = 120.0
# youngest first: name, age (Ma), sea level vs present (m, illustrative)
HORIZONS = [("seabed", 0.0, 0.0), ("pliocene", 5.3, 25.0), ("miocene", 23.0, 50.0),
            ("oligocene", 34.0, 70.0), ("paleocene", 66.0, 120.0), ("prerift", 120.0, 0.0)]


def main():
    x = np.arange(NX)[:, None] * CS + np.zeros((1, NY))
    y = np.zeros((NX, 1)) + np.arange(NY)[None, :] * CS
    sig = lambda v: 1.0 / (1.0 + np.exp(-v))
    beta = 1.05 + 1.6 * sig((x - 55e3 - 10e3 * np.sin(y / 25e3)) / 12e3)
    setup = pb.Setup("margin", CS, [], {n: pb.Lithology(n, *v) for n, v in
                                       pb.BUILTIN_LITHOLOGIES.items()}, isostasy="airy")
    liths = [setup.lithologies["sandstone"], setup.lithologies["shale"]]
    nh = len(HORIZONS)
    # extra subsidence since 23 Ma, unknown to the backstrip: 0 m at y = 0,
    # 60 m at the far side, growing steadily to the present
    tilt = 60.0 * y / y.max()

    def tect(age):  # water-loaded tectonic subsidence at a given age
        if age >= RIFT:
            return np.zeros_like(x)
        y_now = pb.mckenzie_total(beta, RIFT)
        y_then = y_now - pb.mckenzie_subsidence(beta, RIFT, age)
        return y_then + tilt * max(0.0, (23.0 - age) / 23.0)

    # Intervals from oldest (below 'paleocene') to youngest (below 'seabed').
    solids = []            # each (nsub, 2, nx, ny)
    fracs = []
    nsub = 20
    truth = np.zeros((nh, NX, NY))
    truth[-1] = 0.0 - HORIZONS[-1][2]   # pre-rift surface at its sea level
    for k in range(nh - 2, -1, -1):     # deposit the interval below horizon k
        age, sl = HORIZONS[k][1], HORIZONS[k][2]
        front = 30e3 + (nh - 2 - k) * 14e3          # progradation front moves seaward
        sand = 0.15 + 0.6 * (1 - sig((x - front) / 8e3))
        fr = [sand, 1 - sand]
        amp = 900.0 * (1 - sig((x - front - 15e3) / 9e3)) + 60.0

        def water(scale):
            new = np.empty((nsub, 2, NX, NY))
            for s_ in range(nsub):
                new[s_, 0] = amp * scale * fr[0] / nsub
                new[s_, 1] = amp * scale * fr[1] / nsub
            stack = np.concatenate([new] + solids[::-1], axis=0) if solids else new
            bulk = pb.stack_bulk(stack, liths)
            load = sum(stack[:, a].sum(0) * (l.grain_density - 1030.0) for a, l in enumerate(liths)) / 2300.0
            term = tect(age) - bulk.sum(0) + load + pb._sea_term(sl, setup)
            return pb._water_from_term(term, setup), new
        # deposit at most up to 8 m below sea level (bisection on the amount)
        lo, hi = np.zeros((NX, NY)), np.ones((NX, NY))
        for _ in range(30):
            mid = 0.5 * (lo + hi)
            w, _ = water(mid)
            ok = w >= 8.0
            lo, hi = np.where(ok, mid, lo), np.where(ok, hi, mid)
        w, new = water(lo)
        solids.append(new)
        fracs.append(fr)
        truth[k] = w
    # present-day depths: seabed then cumulative bulk downwards
    stack = np.concatenate(solids[::-1], axis=0)
    bulk = pb.stack_bulk(stack, liths)
    cum = np.cumsum(bulk, axis=0)[nsub - 1::nsub]
    depth = [truth[0]] + [truth[0] + c for c in cum]
    (OUT / "maps").mkdir(parents=True, exist_ok=True)
    for k, (name, age, sl) in enumerate(HORIZONS):
        write_grid_file(OUT / "maps" / f"{name}_depth.txt", depth[k], "%.2f")
        write_grid_file(OUT / "truth" / f"{name}_water_depth.txt", truth[k], "%.2f")
        if k < nh - 1:
            write_grid_file(OUT / "maps" / f"{name}_sand.txt", fracs[nh - 2 - k][0], "%.3f")
    write_grid_file(OUT / "truth" / "beta.txt", beta, "%.4f")
    # facies on the pliocene horizon, from the true depth
    w = truth[1]
    codes = np.where(w < 150, 1, np.where(w < 500, 2, 3))
    write_grid_file(OUT / "maps" / "pliocene_facies.txt", codes, "%d")
    # wells: a value with error on the miocene and oligocene, a biofacies range elsewhere
    rng = np.random.default_rng(7)
    lines = []
    for name, (i, j) in {"W1": (12, 30), "W2": (25, 10), "W3": (35, 33), "W4": (47, 20)}.items():
        for hk in (2, 3):
            v = truth[hk][i, j] + rng.normal(0, 10)
            lines.append(f'[[controls]]\nname = "{name}"\nhorizon = "{HORIZONS[hk][0]}"\n'
                         f'x = {i * CS:.0f}\ny = {j * CS:.0f}\nvalue = {v:.0f}\nsd = 15\n')
    print("\n".join(lines))
    print("max true water depth per horizon:", [round(float(t.max())) for t in truth])


if __name__ == "__main__":
    main()
