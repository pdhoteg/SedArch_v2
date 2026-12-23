"""make_inputs.py - builds the sample inputs of SedArchPostPro (../input) from
the example results in Example_output.

Usage (from SedArchPostPro_v1):  python sedarchpostpro/docs_src/make_inputs.py

For every example model <m> it writes
  <m>.gridb                     the example result (copied)
  <m>_present_top.grid          a present-day top surface: a plane dipping
                                east, 40 m to 175 m below sea level
  <m>_present_isopach.grid      a present-day isopach: the mean thickness of
                                the deposits, rounded to 5 m (at least 5 m)
  <m>_fitdepth_parm.toml        fitdepth parameters (the two surfaces, an
                                overburden of 100 m)
  <m>_wells_parm.toml           two virtual wells inside the model
and, once,
  rockprops_parm.toml           rock properties of 4 sediment types
  rockprops_3sed_parm.toml      the same for models with 3 sediment types
  regrid_parm.toml              regrid parameters (SED2, 10 m cells)
  dispersion_run2.gridb         a second run of the dispersion model for
                                mcstats: surfaces and sediment fractions
                                changed by smooth random fields (fixed seed)
  relay_ramp_rift.gridb         the relay ramp rift result (copied), for
                                wheeler and sedfault
  relay_ramp_rift_faults.txt    its two fault traces, for sedfault
  thrust_stack.gridb            the thrust stack result (copied), with
                                folded layers and the EROSION, EXHUMATION
                                and FAULT_BURIED maps, for structure
The files are the same on every run.
"""
from __future__ import annotations

import os
import shutil
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.dirname(HERE)
ROOT = os.path.dirname(PKG)
sys.path.insert(0, ROOT)
from sedarchpostpro.core.gridfile import (read_result, write_records,  # noqa: E402
                                          write_result)

EXAMPLES = os.path.join(ROOT, "Example_output")
INPUT = os.path.join(PKG, "input")
REL = "sedarchpostpro/input"

# short name -> example result
MODELS = {
    "aggradation": "Aggradation_No Fluctuating_Sealevel",
    "atoll": "Atoll_With_Rising_Sealevel",
    "carbonate_mound": "CarbonateGrowth_Topography_With_Mound",
    "dispersion": "Dispersion_Two_Cycle_Sealevel_Fluctuation",
    "turbidite_fan": "Example_Turbite_Fan_&_Channels",
    "vertical_tectonics": "Example_Verticle_Tectonics_out",
    "fluvial_channels": "Fluvial_Channel_Development",
}

SEDIMENTS = [  # porosity at 0 and 1000 m, permeability (mD) at 0 and 1000 m, h/v ratio
    (0.40, 0.35, 1000, 900, 1),
    (0.30, 0.25, 500, 100, 2),
    (0.20, 0.10, 200, 32, 10),
    (0.40, 0.04, 200, 10, 100),
]


def fmt(v: float) -> str:
    return "%.6g" % v


def rockprops_text(nsed: int) -> str:
    s = ("# Porosity and permeability of each pure sediment type, used by rockprops.\n"
         "# One [[sediment]] table per sediment type, in SED1, SED2, ... order.\n"
         "# The number of tables must equal the number of sediments in the model.\n")
    for k, (p0, p1, k0, k1, r) in enumerate(SEDIMENTS[:nsed]):
        s += (f"\n[[sediment]]  # SED{k + 1}\n"
              f"porosity_0 = {p0:.2f}  # porosity (fraction) at deposition\n"
              f"porosity_1000 = {p1:.2f}  # porosity (fraction) at 1000 m\n"
              f"perm_0 = {k0}  # horiz. permeability (mD) at deposition\n"
              f"perm_1000 = {k1}  # horiz. permeability (mD) at 1000 m\n"
              f"perm_ratio = {r}  # permeability ratio (hor/vert) after burial\n")
    return s


FAULTS = """# Fault traces of the relay_ramp_rift model: x y (m from the grid origin),
# one fault per block of rows
5000 500
5000 6500

7000 4000
7000 9500
"""

REGRID = """# Parameters of regrid
property = "SED2"  # name of the property to regularize
multiplicity = 1  # old cell side / new cell side (integer)
horizontalize = false  # horizontalize the base
cell_thickness = 10  # m
empty_value = -1
headers = "gslib"  # plain (grid only), grid or gslib (SGeMS)
"""


def write(path: str, text: str) -> None:
    with open(path, "w", encoding="latin-1", newline="\n") as f:
        f.write(text)


def model_files(short: str, example: str) -> None:
    src = os.path.join(EXAMPLES, example + ".gridb")
    shutil.copyfile(src, os.path.join(INPUT, short + ".gridb"))
    r = read_result(src)
    nx, ny, g = r.grid.nx, r.grid.ny, r.grid
    # present-day top: a plane, 40 m below sea level in the west, 175 m in the
    # east, 16 m shallower in the north
    ix = np.arange(nx) / max(nx - 1, 1)
    iy = np.arange(ny) / max(ny - 1, 1)
    top = -40.0 - 135.0 * ix[None, :] + 16.0 * iy[:, None]
    write_records(os.path.join(INPUT, f"{short}_present_top.grid"),
                  [("PRESENT_TOP", top.T)])
    # present-day isopach: the mean thickness of the deposits (final top
    # minus the eroded base, the lowest surface at each node)
    thick = float(np.nanmean(r.surface[-1] - r.surface.min(axis=0)))
    iso = max(5.0, 5.0 * round(thick / 5.0))
    write_records(os.path.join(INPUT, f"{short}_present_isopach.grid"),
                  [("PRESENT_ISOPACH", np.full((nx, ny), iso))])
    write(os.path.join(INPUT, f"{short}_fitdepth_parm.toml"),
          "# Parameters of fitdepth: present-day surfaces (.grid files) and overburden\n"
          f'present_top = "{REL}/{short}_present_top.grid"\n'
          f'present_isopach = "{REL}/{short}_present_isopach.grid"\n'
          "overburden_top = 100\n")
    # two wells, at fixed fractions of the grid, in world coordinates
    wells = []
    for fx, fy in ((0.52, 0.62), (0.82, 0.38)):
        x, y = g.to_world(fx * (nx - 1), fy * (ny - 1))
        wells.append((round(float(x)), round(float(y))))
    write(os.path.join(INPUT, f"{short}_wells_parm.toml"),
          "# Virtual wells for wells: X and Y world coordinates (m)\n"
          "wells = [\n" + "".join(f"  [{x}, {y}],\n" for x, y in wells) + "]\n")
    print(f"{short:20s} {nx} x {ny} nodes, {r.nsteps} steps, "
          f"{r.nsed} sediments, isopach {iso:g} m, wells {wells}")


def smooth_field(rng, ny: int, nx: int, n: int = 6) -> np.ndarray:
    """A smooth random field, mean 0, sd about 1: random values on an n x n
    grid, bilinear between them."""
    coarse = rng.standard_normal((n, n))
    y = np.linspace(0, n - 1, ny)
    x = np.linspace(0, n - 1, nx)
    y0 = np.minimum(np.floor(y).astype(int), n - 2)
    x0 = np.minimum(np.floor(x).astype(int), n - 2)
    fy, fx = (y - y0)[:, None], (x - x0)[None, :]
    a = coarse[y0][:, x0]
    b = coarse[y0][:, x0 + 1]
    c = coarse[y0 + 1][:, x0]
    d = coarse[y0 + 1][:, x0 + 1]
    return (a * (1 - fx) * (1 - fy) + b * fx * (1 - fy)
            + c * (1 - fx) * fy + d * fx * fy)


def second_run(short: str) -> None:
    """A second realization: the thickness above the bathymetry scaled by a
    smooth factor (0.85 ... 1.15) and every sediment fraction by its own
    smooth factor, then the fractions scaled back to the same sum."""
    r = read_result(os.path.join(INPUT, short + ".gridb"))
    nx, ny = r.grid.nx, r.grid.ny
    rng = np.random.default_rng(2026)
    factor = np.clip(1.0 + 0.06 * smooth_field(rng, ny, nx), 0.85, 1.15).T
    sed_f = [np.clip(1.0 + 0.15 * smooth_field(rng, ny, nx), 0.6, 1.4).T
             for _ in range(8)]
    base = r.surface[0]
    r.surface[1:] = base + (r.surface[1:] - base) * factor
    f = r.fractions()
    new = np.stack([f[i] * sed_f[i] for i in range(r.nsed)])
    with np.errstate(invalid="ignore", divide="ignore"):
        scale = np.where(new.sum(axis=0) > 0, f.sum(axis=0) / new.sum(axis=0), 1.0)
    for i, name in enumerate(r.sed_names):
        known = ~np.isnan(r.maps[name])
        r.maps[name] = np.where(known, new[i] * scale, np.nan)
    write_result(r, os.path.join(INPUT, short + "_run2.gridb"))
    print(f"{short}_run2.gridb written")


def main() -> None:
    os.makedirs(INPUT, exist_ok=True)
    for short, example in MODELS.items():
        model_files(short, example)
    write(os.path.join(INPUT, "rockprops_parm.toml"), rockprops_text(4))
    write(os.path.join(INPUT, "rockprops_3sed_parm.toml"), rockprops_text(3))
    write(os.path.join(INPUT, "regrid_parm.toml"), REGRID)
    second_run("dispersion")
    shutil.copyfile(os.path.join(EXAMPLES, "Relay_Ramp_Rift.gridb"),
                    os.path.join(INPUT, "relay_ramp_rift.gridb"))
    write(os.path.join(INPUT, "relay_ramp_rift_faults.txt"), FAULTS)
    shutil.copyfile(os.path.join(EXAMPLES, "Thrust_Stack.gridb"),
                    os.path.join(INPUT, "thrust_stack.gridb"))


if __name__ == "__main__":
    main()
