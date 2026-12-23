"""Paleobathymetry: restore present-day horizons to the water depth they formed in.

A forward model such as SedArch_v1 starts from a surface (its BATHYMETRY)
and, in a calibration, is compared with surfaces at later times. Both are paleobathymetry maps. This
module builds them from present-day data by 3D backstripping, then ties them
to paleo-water-depth (PWD) observations.

Inputs (one TOML file, see ``docs/METHOD.md``):

* depth maps of present-day horizons, youngest (the seabed) first, each with
  an age, the eustatic sea level at that age and the lithology of the interval
  below it;
* optionally, the tectonic subsidence since each age (a map), or a thermal
  model that gives it (McKenzie rift, or oceanic age-depth);
* optionally, PWD observations: well values with an error, depth ranges from
  biofacies, the planktonic percentage of foraminifera, and facies maps with a
  depth range per facies.

Method, for the horizon of age t, in every column:

1. Remove the sediment above the horizon and decompact the sediment below it
   (Athy porosity law per lithology, solved in sublayers).
2. Keep the water-loaded tectonic subsidence ``Y`` of the basement, less the
   tectonic subsidence since t (Steckler & Watts 1978)::

       Y = W + S - L(S) - dSL * (1 + rho_w / (rho_m - rho_w))

   ``W`` water depth, ``S`` sediment thickness, ``dSL`` sea level relative to
   present and ``L`` the isostatic sinking under the sediment load: none,
   local (Airy) or regional (thin elastic plate, solved with an FFT). Where
   the surface is above sea level there is no water load and ``W`` is scaled
   by ``(rho_m - rho_w) / rho_m``.
3. Solve for ``W`` at time t, then correct it with the PWD observations: the
   misfit at the observations is spread over the map by simple kriging, and
   facies ranges clip the result.

Monte Carlo over the uncertain inputs (porosity, decay length, sea level,
subsidence, elastic thickness, horizon depth, observations) gives P10, P50 and
P90 maps.

Sign conventions: depths and water depths are positive down, elevations
positive up, all relative to present sea level. A restored elevation map is
written as a SedArch_v1 ``BATHYMETRY`` (.grid, or .xyz points to regrid) for a
run whose sea level starts at the horizon's ``sea_level``.
"""

from __future__ import annotations

import json
import math
import tomllib
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Dict, List, Optional, Union

import numpy as np

from . import maps as pm


class ConfigError(ValueError):
    """Raised for an invalid setup."""


def write_grid_file(path: Path, arr: np.ndarray, fmt: str = "%.6g") -> None:
    """Write an (nx, ny) array as a text grid: one line per y row, south first."""
    arr = np.asarray(arr, dtype=np.float64)
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    np.savetxt(path, arr.T, fmt=fmt)

G = 9.81

# Sclater & Christie (1980) North Sea values, plus a gravel and a
# non-compacting salt. Porosity is a fraction, decay length in m, grain
# density in kg/m3. Check them against local data where you can.
BUILTIN_LITHOLOGIES = {
    "shale": (0.63, 1960.0, 2720.0),
    "sandstone": (0.49, 3700.0, 2650.0),
    "shaly_sandstone": (0.56, 2560.0, 2680.0),
    "chalk": (0.70, 1400.0, 2710.0),
    "gravel": (0.40, 4000.0, 2650.0),
    "salt": (0.0, 1e9, 2160.0),
    # short names, the same trends as shale and sandstone
    "mud": (0.63, 1960.0, 2720.0),
    "sand": (0.49, 3700.0, 2650.0),
    # More published trends, as collected in the BasinVis 2.0 trend library
    # (Lee et al. 2020). Grain densities are typical values, not from the
    # sources.
    "limestone": (0.5134, 1929.0, 2710.0),   # Schmoker & Halley (1982)
    "dolomite": (0.3036, 4618.0, 2870.0),    # Schmoker & Halley (1982)
    "carbonate": (0.4173, 2498.0, 2710.0),   # Schmoker & Halley (1982)
    "clay": (0.775, 1251.0, 2700.0),         # Kominz et al. (2011), deep marine
    "silt": (0.755, 1091.0, 2680.0),         # Kominz et al. (2011), deep marine
    "siltstone": (0.457, 864.0, 2680.0),     # Gallagher & Lambeck (1989)
}

# Depth ranges (m) for environment names usable in facies tables. Benthic
# foraminiferal zones as in the USGS southern California scheme; deeper zones
# are common textbook values. Ranges differ between basins: calibrate them.
ENVIRONMENTS = {
    "emergent": (-50.0, 0.0),
    "coastal": (-5.0, 5.0),
    "shoreface": (0.0, 20.0),
    "inner_neritic": (0.0, 50.0),
    "outer_neritic": (50.0, 150.0),
    "shelf": (0.0, 150.0),
    "upper_bathyal": (150.0, 500.0),
    "middle_bathyal": (500.0, 1500.0),
    "lower_bathyal": (1500.0, 3500.0),
    "abyssal": (3500.0, 6000.0),
}


@dataclass
class Lithology:
    name: str
    surface_porosity: float
    decay_length: float
    grain_density: float


@dataclass
class Horizon:
    name: str
    depth: np.ndarray                      # present depth below sea level, m
    age: float = 0.0                       # Ma
    sea_level: Union[float, np.ndarray] = 0.0   # level then, m vs present (number or map)
    lithology: Dict[str, np.ndarray] = field(default_factory=dict)  # interval below
    subsidence: Optional[np.ndarray] = None  # tectonic subsidence since age, m
    shelf_edge_depth: Optional[float] = None  # pin the paleo-shelf edge here, m
    # Mantle-supported (not isostatic) surface change, then minus now, water
    # loaded, m; positive = the surface stood higher then (shallower water).
    dynamic_topography: Optional[np.ndarray] = None


@dataclass
class Control:
    """A paleo-water-depth observation on one horizon."""
    horizon: str
    x: float
    y: float
    value: Optional[float] = None
    sd: float = 10.0
    min: Optional[float] = None
    max: Optional[float] = None
    name: str = ""


@dataclass
class Facies:
    horizon: str
    codes: np.ndarray                      # integer map
    ranges: Dict[int, tuple]               # code -> (min, max) water depth


@dataclass
class Thermal:
    """Tectonic subsidence for horizons that have no ``subsidence`` map.

    ``mckenzie``: instantaneous rifting that ended at ``rift_age`` (Ma). With
    ``beta`` given (number or map) the thermal subsidence since each age
    follows. With ``beta = None`` ("auto") beta is found in every column from
    the backstripped tectonic subsidence of the base horizon, taken as the
    pre-rift surface at sea level: syn-rift plus thermal subsidence to date.
    ``gdh1``: oceanic crust, from its present age map ``crust_age``.
    """
    model: str = "mckenzie"
    beta: Optional[np.ndarray] = None
    rift_age: float = 0.0
    crust_age: Optional[np.ndarray] = None
    e0: float = 3200.0
    tau: float = 62.8
    synrift: float = 4300.0     # syn-rift subsidence (m) per unit (1 - 1/beta)


@dataclass
class Uncertainty:
    realizations: int = 0
    seed: int = 1
    sea_level_sd: float = 0.0              # m
    porosity_sd: float = 0.0               # relative
    decay_sd: float = 0.0                  # relative (log-normal)
    subsidence_sd: float = 0.0             # relative
    elastic_thickness_sd: float = 0.0      # relative (log-normal)
    depth_sd: float = 0.0                  # m, a shift per horizon


@dataclass
class Setup:
    title: str
    cellside: float
    horizons: List[Horizon]
    lithologies: Dict[str, Lithology]
    isostasy: str = "airy"                 # none | airy | flexural
    mantle_density: float = 3330.0
    water_density: float = 1030.0
    elastic_thickness: Union[float, np.ndarray] = 10000.0   # m, number or map
    youngs_modulus: float = 7e10
    poisson: float = 0.25
    rigid_base: bool = True                # last horizon is basement (no interval below)
    sublayers: int = 20
    controls: List[Control] = field(default_factory=list)
    facies: List[Facies] = field(default_factory=list)
    kriging_range: float = 5000.0          # m
    model_error: float = 50.0              # m, prior sd of the backstrip result
    uncertainty: Uncertainty = field(default_factory=Uncertainty)
    thermal: Optional[Thermal] = None
    subsidence_scale: float = 1.0          # multiplies every tectonic subsidence
    shelf_slope: float = 1.0               # degrees: slope that starts at the shelf edge
    output: Path = Path("paleobathy")
    x_origin: float = 0.0
    y_origin: float = 0.0
    path: Optional[Path] = None

    @property
    def shape(self):
        return self.horizons[0].depth.shape

    def horizon_index(self, name: str) -> int:
        for k, h in enumerate(self.horizons):
            if h.name == name:
                return k
        raise ConfigError(f"no horizon named '{name}'")


# ---------------------------------------------------------------------------
# Physics
# ---------------------------------------------------------------------------

def fit_compaction(depth, porosity):
    """Fit porosity-depth data (porosity as a fraction, or percent if any
    value exceeds 1) with the trends BasinVis 2.0 offers: ``exponential``
    phi0 exp(-z/c), ``linear`` phi0 - z/c and ``two_term``
    phi1 exp(-z/c1) + phi2 exp(-z/c2). Least squares in porosity, with R2.
    Only the exponential one is usable as a lithology here."""
    z = np.asarray(depth, float)
    phi = np.asarray(porosity, float)
    if phi.max() > 1.0:
        phi = phi / 100.0
    if z.size < 3:
        raise ValueError("need at least three porosity-depth points")
    ss_tot = float(((phi - phi.mean()) ** 2).sum()) or 1.0

    def lsq(cols):
        a = np.stack(cols, axis=1)
        coef, *_ = np.linalg.lstsq(a, phi, rcond=None)
        res = phi - a @ coef
        return coef, float((res ** 2).sum())

    out = {}
    (p0, slope), sse = lsq([np.ones_like(z), -z])
    out["linear"] = {"phi0": float(p0), "c": float(1 / slope) if slope else math.inf,
                     "r2": 1 - sse / ss_tot}
    zmax = max(float(z.max()), 1.0)
    cs = np.geomspace(zmax / 100, zmax * 100, 400)

    def best_c(c):   # refine around the best grid value by golden section
        lo, hi = c / 1.2, c * 1.2
        f = lambda cc: lsq([np.exp(-z / cc)])[1]
        g = (math.sqrt(5) - 1) / 2
        a, b = lo + (1 - g) * (hi - lo), lo + g * (hi - lo)
        for _ in range(60):
            if f(a) < f(b):
                hi = b
            else:
                lo = a
            a, b = lo + (1 - g) * (hi - lo), lo + g * (hi - lo)
        return 0.5 * (lo + hi)

    c = best_c(min(cs, key=lambda cc: lsq([np.exp(-z / cc)])[1]))
    (p0,), sse = lsq([np.exp(-z / c)])
    out["exponential"] = {"phi0": float(p0), "c": float(c), "r2": 1 - sse / ss_tot}
    grid = np.sort(np.append(np.geomspace(zmax / 100, zmax * 100, 60), c))   # c: never worse
    best = None
    for i, c1 in enumerate(grid):
        for c2 in grid[i + 1:]:
            coef, sse = lsq([np.exp(-z / c1), np.exp(-z / c2)])
            if best is None or sse < best[0]:
                best = (sse, c1, c2, coef)
    sse, c1, c2, coef = best
    out["two_term"] = {"phi1": float(coef[0]), "c1": float(c1), "phi2": float(coef[1]),
                       "c2": float(c2), "r2": 1 - sse / ss_tot}
    return out


def read_porosity_data(path):
    """Depth (m) and porosity columns from a text file (# comments, commas in .csv)."""
    path = Path(path)
    a = np.loadtxt(path, comments="#", delimiter="," if path.suffix == ".csv" else None,
                   ndmin=2)
    return a[:, 0], a[:, 1]


def _porosity(lith: Lithology, z):
    return lith.surface_porosity * np.exp(-z / lith.decay_length)


def interval_solids(top, base, fractions, liths, nsub):
    """Solid thickness per sublayer and lithology of an interval.

    ``top`` and ``base`` are burial depths below the sediment surface. The
    interval is cut into ``nsub`` equal sublayers; the porosity of each
    lithology is read at the sublayer middle. ``fractions`` are solid
    fractions per lithology (maps summing to 1). Returns an array
    (nsub, nlith, nx, ny).
    """
    dz = np.maximum(base - top, 0.0) / nsub
    out = np.empty((nsub, len(liths)) + top.shape)
    for s in range(nsub):
        zm = top + (s + 0.5) * dz
        # bulk per unit solid of the mix
        per = sum(f / (1.0 - _porosity(l, zm)) for f, l in zip(fractions, liths))
        solid = dz / per
        for a, f in enumerate(fractions):
            out[s, a] = solid * f
    return out


def stack_bulk(solids, liths, iterations=6):
    """Bulk thickness of each sublayer of a stack whose top is at burial 0.

    ``solids`` is (nlayer, nlith, nx, ny), youngest (top) first. Returns
    (nlayer, nx, ny). Each sublayer's porosity is read at its middle, found
    by a few fixed-point passes.
    """
    n = solids.shape[0]
    bulk = np.empty((n,) + solids.shape[2:])
    z = np.zeros(solids.shape[2:])
    for s in range(n):
        st = solids[s].sum(axis=0)
        b = st.copy()
        for _ in range(iterations):
            zm = z + 0.5 * b
            b = sum(solids[s, a] / (1.0 - _porosity(l, zm)) for a, l in enumerate(liths))
        bulk[s] = b
        z = z + b
    return bulk


def flexural_filter(load, cellside, te, setup: Setup):
    """Deflection of a thin elastic plate under a load given as its local
    (Airy) deflection. Mirror-padded FFT, so edges see no wrap-around."""
    if te <= 0:
        return load
    nx, ny = load.shape
    pad = np.concatenate([load, load[::-1]], axis=0)
    pad = np.concatenate([pad, pad[:, ::-1]], axis=1)
    kx = 2 * np.pi * np.fft.fftfreq(2 * nx, cellside)
    ky = 2 * np.pi * np.fft.fftfreq(2 * ny, cellside)
    k = np.hypot(kx[:, None], ky[None, :])
    d = setup.youngs_modulus * te ** 3 / (12.0 * (1.0 - setup.poisson ** 2))
    drho = setup.mantle_density - setup.water_density
    phi = 1.0 / (1.0 + d * k ** 4 / (drho * G))
    out = np.real(np.fft.ifft2(np.fft.fft2(pad) * phi))
    return out[:nx, :ny]


def _mirror(a):
    a = np.concatenate([a, a[::-1]], axis=0)
    return np.concatenate([a, a[:, ::-1]], axis=1)


def flexure_variable(load, cellside, te, setup: Setup, tol=1e-9, max_iter=2000):
    """Deflection under a local (Airy) load for an elastic thickness map.

    Solves D lap^2 w with D varying in space, in the energy form
    lap(D lap w) - (1-nu)[dxx(D dyy w) + dyy(D dxx w) - 2 dxy(D dxy w)]
    + (rho_m - rho_w) g w = (rho_m - rho_w) g load, by finite differences on
    the mirrored grid (the same edges as the FFT solution) and conjugate
    gradients, preconditioned by the FFT solution for a uniform plate scaled
    by sqrt(D_ref / D) on both sides. The twisting term vanishes for a
    uniform plate, as it should."""
    nx, ny = load.shape
    h2 = cellside ** 2
    nu = setup.poisson
    drg = (setup.mantle_density - setup.water_density) * G
    d = _mirror(setup.youngs_modulus * np.asarray(te, float) ** 3 / (12.0 * (1.0 - nu ** 2)))
    dq = 0.25 * (d + np.roll(d, -1, 0) + np.roll(d, -1, 1) + np.roll(d, (-1, -1), (0, 1)))
    rhs = drg * _mirror(load)

    def dxx(w):
        return (np.roll(w, 1, 0) + np.roll(w, -1, 0) - 2 * w) / h2

    def dyy(w):
        return (np.roll(w, 1, 1) + np.roll(w, -1, 1) - 2 * w) / h2

    def q(w):    # w_xy at cell corners
        return (np.roll(w, (-1, -1), (0, 1)) - np.roll(w, -1, 0) - np.roll(w, -1, 1) + w) / h2

    def qt(v):   # its adjoint
        return (np.roll(v, (1, 1), (0, 1)) - np.roll(v, 1, 0) - np.roll(v, 1, 1) + v) / h2

    def apply(w):
        wxx, wyy = dxx(w), dyy(w)
        lw = wxx + wyy
        return (dxx(d * lw) + dyy(d * lw)
                - (1 - nu) * (dxx(d * wyy) + dyy(d * wxx))
                + 2 * (1 - nu) * qt(dq * q(w)) + drg * w)

    kx = 2 * np.pi * np.fft.fftfreq(2 * nx)
    ky = 2 * np.pi * np.fft.fftfreq(2 * ny)
    lam = ((2 - 2 * np.cos(kx))[:, None] + (2 - 2 * np.cos(ky))[None, :]) / h2
    dpos = np.maximum(d, 1e-6 * d.max())
    dref = np.exp(np.mean(np.log(dpos)))
    sc = np.sqrt(dref / dpos)
    sym = dref * lam ** 2 + drg

    def precond(r):
        return sc * np.real(np.fft.ifft2(np.fft.fft2(sc * r) / sym))

    def dot(a, b):   # plain sums: BLAS threads gain nothing at these sizes
        return float((a * b).sum())

    w = precond(rhs)
    r = rhs - apply(w)
    z = precond(r)
    p_ = z.copy()
    rz = dot(r, z)
    norm = math.sqrt(dot(rhs, rhs)) or 1.0
    for _ in range(max_iter):
        if math.sqrt(dot(r, r)) <= tol * norm:
            break
        ap = apply(p_)
        alpha = rz / dot(p_, ap)
        w += alpha * p_
        r -= alpha * ap
        z = precond(r)
        rz_new = dot(r, z)
        p_ = z + (rz_new / rz) * p_
        rz = rz_new
    else:
        raise RuntimeError("flexure with an elastic thickness map did not converge")
    return w[:nx, :ny]


def _load(solids, liths, setup: Setup, te):
    """Isostatic sinking under a sediment column that replaced water."""
    if setup.isostasy == "none":
        return np.zeros(solids.shape[2:])
    rw, rm = setup.water_density, setup.mantle_density
    local = sum(solids[:, a].sum(axis=0) * (l.grain_density - rw)
                for a, l in enumerate(liths)) / (rm - rw)
    if setup.isostasy == "flexural":
        te = np.asarray(te, dtype=float)
        if te.ndim and np.ptp(te) > 0:
            return flexure_variable(local, setup.cellside, np.maximum(te, 0.0), setup)
        return flexural_filter(local, setup.cellside, float(te.flat[0]), setup)
    return local


def _water_term(w, setup: Setup):
    """Water depth as it enters Y: emergent cells carry no water load."""
    if setup.isostasy == "none":
        return w
    f = setup.mantle_density / (setup.mantle_density - setup.water_density)
    return np.where(w >= 0, w, w * f)


def _water_from_term(y, setup: Setup):
    if setup.isostasy == "none":
        return y
    f = (setup.mantle_density - setup.water_density) / setup.mantle_density
    return np.where(y >= 0, y, y * f)


def _sea_term(dsl, setup: Setup):
    if setup.isostasy == "none":
        return dsl
    rw, rm = setup.water_density, setup.mantle_density
    return dsl * rm / (rm - rw)


@dataclass
class Restoration:
    """Backstripped (not yet conditioned) result for every horizon."""
    water_depth: np.ndarray        # (nh, nx, ny)
    elevation: np.ndarray          # (nh, nx, ny), vs present sea level
    sections: List[np.ndarray]     # per horizon k: (nh - k, nx, ny) elevations then
    thickness_now: np.ndarray      # (nh - 1, nx, ny) present bulk thickness
    tectonic: np.ndarray           # water-loaded tectonic subsidence of the base now
    subsidence: np.ndarray         # (nh, nx, ny) tectonic subsidence since each age
    beta: Optional[np.ndarray] = None
    # per horizon k: (nh - 1 - k, nx, ny) mean porosity (fraction) and
    # water-saturated bulk density (kg/m3) of each interval below, at age k
    porosity: List[np.ndarray] = field(default_factory=list)
    density: List[np.ndarray] = field(default_factory=list)


def sedimentation_rate(setup: Setup, rest: Restoration, k: int) -> np.ndarray:
    """Decompacted thickness of the interval below horizon k, as it stood when
    horizon k was the surface, over the interval's duration (m/Ma)."""
    hs = setup.horizons
    dt = hs[k + 1].age - hs[k].age
    thick = rest.sections[k][0] - rest.sections[k][1]
    return thick / dt if dt > 0 else np.full(thick.shape, np.nan)


def backstrip(setup: Setup, liths=None, sea_shift=None, sub_scale=1.0,
              te=None, depth_shift=None) -> Restoration:
    """Restore every horizon. Keyword arguments perturb the inputs (Monte Carlo)."""
    sub_scale = sub_scale * setup.subsidence_scale
    hs = setup.horizons
    nh = len(hs)
    liths = liths or setup.lithologies
    te = setup.elastic_thickness if te is None else te
    depth = [h.depth + (0.0 if depth_shift is None else depth_shift[k])
             for k, h in enumerate(hs)]
    # Keep horizons in order (no negative thickness).
    for k in range(1, nh):
        depth[k] = np.maximum(depth[k], depth[k - 1])
    seabed = depth[0]
    names = sorted({n for h in hs[:-1] for n in h.lithology})
    lith_objs = [liths[n] for n in names]

    def fractions(h):
        fr = [np.broadcast_to(h.lithology.get(n, 0.0), seabed.shape) for n in names]
        tot = sum(fr)
        tot = np.where(tot > 0, tot, 1.0)
        return [f / tot for f in fr]

    nsub = setup.sublayers
    # Solids of every interval, from present burial depths.
    solids = []
    for k in range(nh - 1):
        solids.append(interval_solids(depth[k] - seabed, depth[k + 1] - seabed,
                                      fractions(hs[k]), lith_objs, nsub))
    thickness_now = np.array([depth[k + 1] - depth[k] for k in range(nh - 1)])
    s0 = depth[-1] - seabed
    all_solids = np.concatenate(solids, axis=0) if solids else np.zeros((0, 0) + seabed.shape)
    y0 = _water_term(seabed, setup) + s0 - (_load(all_solids, lith_objs, setup, te) if solids else 0.0)

    wd = np.empty((nh,) + seabed.shape)
    el = np.empty_like(wd)
    subs = np.zeros_like(wd)
    beta = None
    sections, porosity, density = [], [], []
    grain = np.array([l.grain_density for l in lith_objs])
    for k in range(nh):
        h = hs[k]
        dsl = h.sea_level + (0.0 if sea_shift is None else sea_shift[k])
        if k == 0:
            dy = 0.0
        elif h.subsidence is not None:
            dy = h.subsidence * sub_scale
        elif setup.thermal is not None:
            # the base horizon is the pre-rift surface, at its paleo sea level
            base_sl = hs[-1].sea_level + (0.0 if sea_shift is None else sea_shift[-1])
            dy, b = thermal_subsidence(setup.thermal, h.age, y0 + _sea_term(base_sl, setup))
            th = setup.thermal
            if not (th.model == "mckenzie" and th.beta is None and h.age >= th.rift_age):
                dy = dy * sub_scale   # an inverted pre-rift base stays at sea level
            beta = b if b is not None else beta
        else:
            dy = 0.0
        subs[k] = dy
        below = all_solids[k * nsub:] if k < nh - 1 else None
        if below is not None and below.shape[0]:
            bulk = stack_bulk(below, lith_objs)
            s_t = bulk.sum(axis=0)
            load = _load(below, lith_objs, setup, te)
            cum = np.cumsum(bulk, axis=0)[nsub - 1::nsub]   # down to each deeper horizon
            shp = (-1, nsub) + seabed.shape
            b_int = bulk.reshape(shp).sum(axis=1)
            sol_int = below.sum(axis=1).reshape(shp).sum(axis=1)
            mass = np.tensordot(grain, below, axes=(0, 1)).reshape(shp).sum(axis=1)
            with np.errstate(invalid="ignore", divide="ignore"):
                ok = b_int > 1e-9
                porosity.append(np.where(ok, 1.0 - sol_int / np.where(ok, b_int, 1.0), np.nan))
                density.append(np.where(ok, (mass + (b_int - sol_int) * setup.water_density)
                                        / np.where(ok, b_int, 1.0), np.nan))
        else:
            s_t, load, cum = 0.0, 0.0, np.zeros((0,) + seabed.shape)
            porosity.append(np.zeros((0,) + seabed.shape))
            density.append(np.zeros((0,) + seabed.shape))
        term = y0 - dy - s_t + load + _sea_term(dsl, setup)
        if k and h.dynamic_topography is not None:
            term = term - h.dynamic_topography
        w = _water_from_term(term, setup)
        wd[k] = w
        el[k] = dsl - w
        sections.append(np.concatenate([el[k][None], el[k][None] - cum], axis=0))
    return Restoration(wd, el, sections, thickness_now, y0, subs, beta, porosity, density)


# ---------------------------------------------------------------------------
# Shelf edge and quick approximations
# ---------------------------------------------------------------------------

def shelf_edge(wd, cellside, slope_deg=1.0, max_depth=500.0):
    """Cells on the paleo-shelf edge: gentler than ``slope_deg`` themselves,
    with a steeper, deeper neighbour, and shallower than ``max_depth`` (a
    break deeper than that is the foot of the slope, not the shelf edge). The
    edge may be above sea level: then sea level, subsidence or the elastic
    thickness is likely off. Returns a boolean map."""
    gx, gy = np.gradient(wd, cellside)
    steep = np.degrees(np.arctan(np.hypot(gx, gy))) > slope_deg
    edge = np.zeros_like(steep)
    for ax in (0, 1):
        for sh in (1, -1):
            nb_steep = np.roll(steep, sh, axis=ax)
            nb_deep = np.roll(wd, sh, axis=ax) > wd
            m = ~steep & nb_steep & nb_deep & (wd < max_depth)
            # no wrap-around at the grid edges
            if sh == 1:
                idx = [slice(None)] * 2
                idx[ax] = 0
                m[tuple(idx)] = False
            else:
                idx = [slice(None)] * 2
                idx[ax] = -1
                m[tuple(idx)] = False
            edge |= m
    return edge


def quick_scaled_present(setup: Setup, fraction):
    """Trick 1: present seabed depth times a fraction."""
    return setup.horizons[0].depth * fraction


def quick_structure(setup: Setup, k, scale=1.0):
    """Trick 2: the horizon's present structure, shifted so its shelf edge is
    at sea level and scaled. Ignores subsidence and loading."""
    d = setup.horizons[k].depth
    edge = shelf_edge(d, setup.cellside, setup.shelf_slope)
    ref = np.median(d[edge]) if edge.any() else d.min()
    return (d - ref) * scale


def quick_isopach(setup: Setup, k, max_depth):
    """Trick 3: thickness of the interval above the horizon as a proxy,
    thin = shallow, thick = ``max_depth``."""
    if k == 0:
        return setup.horizons[0].depth.copy()
    iso = setup.horizons[k].depth - setup.horizons[k - 1].depth
    lo, hi = iso.min(), iso.max()
    return max_depth * (iso - lo) / (hi - lo if hi > lo else 1.0)


# ---------------------------------------------------------------------------
# Thermal subsidence
# ---------------------------------------------------------------------------

def mckenzie_parameters(lithosphere=125e3, crust=35e3, alpha=3.28e-5,
                        mantle_temperature=1333.0, diffusivity=8.04e-7,
                        mantle_density=3330.0, crust_density=2800.0,
                        water_density=1030.0):
    """E0 (m), tau (Ma) and syn-rift subsidence per unit (1 - 1/beta) (m)
    of McKenzie (1978) from lithosphere properties (thicknesses in m)."""
    a, tl, tc = alpha * mantle_temperature, lithosphere, crust
    rm, rc, rw = mantle_density, crust_density, water_density
    e0 = 4 * tl * rm * a / (math.pi ** 2 * (rm - rw))
    tau = tl ** 2 / (math.pi ** 2 * diffusivity) / (1e6 * 365.25 * 86400)
    synrift = (tl * ((rm - rc) * tc / tl * (1 - a * tc / (2 * tl)) - a * rm / 2)
               / (rm * (1 - a) - rw))
    return e0, tau, synrift


def mckenzie_subsidence(beta, rift_age, age, e0=3200.0, tau=62.8):
    """Water-loaded thermal subsidence (m) between ``age`` and present after
    instantaneous rifting that ended at ``rift_age`` (Ma), McKenzie (1978)."""
    beta = np.asarray(beta, dtype=float)
    amp = e0 * beta / np.pi * np.sin(np.pi / beta)

    def s(t):  # subsidence from rift end to t Ma after it
        return amp * (1.0 - np.exp(-np.maximum(t, 0.0) / tau))
    return s(rift_age) - s(rift_age - age)


def mckenzie_total(beta, rift_age, synrift=4300.0, e0=3200.0, tau=62.8):
    """Water-loaded tectonic subsidence (m) at present: syn-rift plus thermal."""
    beta = np.asarray(beta, dtype=float)
    return (synrift * (1.0 - 1.0 / beta)
            + e0 * beta / np.pi * np.sin(np.pi / beta) * (1.0 - math.exp(-rift_age / tau)))


def invert_beta(tect, rift_age, synrift=4300.0, e0=3200.0, tau=62.8, beta_max=50.0):
    """Beta that gives the present tectonic subsidence ``tect`` (bisection)."""
    tect = np.asarray(tect, dtype=float)
    lo = np.ones_like(tect)
    hi = np.full_like(tect, beta_max)
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        low = mckenzie_total(mid, rift_age, synrift, e0, tau) < tect
        lo = np.where(low, mid, lo)
        hi = np.where(low, hi, mid)
    return np.where(tect <= 0, 1.0, 0.5 * (lo + hi))


def thermal_subsidence(th: "Thermal", age, y0):
    """Tectonic subsidence since ``age`` and the beta map used."""
    if th.model == "gdh1":
        return gdh1_subsidence(th.crust_age, age), None
    beta = invert_beta(y0, th.rift_age, th.synrift, th.e0, th.tau) if th.beta is None else th.beta
    if age >= th.rift_age:   # pre- or syn-rift: undo all of it
        return mckenzie_total(beta, th.rift_age, th.synrift, th.e0, th.tau), beta
    return mckenzie_subsidence(beta, th.rift_age, age, th.e0, th.tau), beta


def gdh1_depth(age):
    """Oceanic basement depth (m) from crustal age (Ma), Stein & Stein (1992)."""
    a = np.asarray(age, dtype=float)
    return np.where(a < 20, 2600.0 + 365.0 * np.sqrt(np.maximum(a, 0)),
                    5651.0 - 2473.0 * np.exp(-0.0278 * a))


def gdh1_subsidence(crust_age, age):
    """Oceanic thermal subsidence since ``age`` for crust now ``crust_age`` old."""
    return gdh1_depth(crust_age) - gdh1_depth(np.maximum(crust_age - age, 0.0))


def planktonic_depth(percent):
    """Water depth (m) from the planktonic share of foraminifera (%),
    Van der Zwaan et al. (1990)."""
    return math.exp(3.58718 + 0.03534 * percent)


# ---------------------------------------------------------------------------
# Conditioning to observations
# ---------------------------------------------------------------------------

def _cell(setup: Setup, x, y):
    i = int(round((x - setup.x_origin) / setup.cellside))
    j = int(round((y - setup.y_origin) / setup.cellside))
    nx, ny = setup.shape
    if not (0 <= i < nx and 0 <= j < ny):
        raise ConfigError(f"control at ({x}, {y}) is outside the grid")
    return i, j


def condition(setup: Setup, k: int, wd: np.ndarray, rng=None):
    """Tie the water depth of horizon k to its observations.

    Returns (corrected water depth, kriging sd map, table of control misfits).
    With ``rng``, observation values are drawn from their errors (Monte Carlo).
    """
    name = setup.horizons[k].name
    ctrl = [c for c in setup.controls if c.horizon == name]
    nx, ny = wd.shape
    sd_map = np.full(wd.shape, setup.model_error)
    rows = []
    out = wd.copy()
    if ctrl:
        pts, res, noise = [], [], []
        for c in ctrl:
            i, j = _cell(setup, c.x, c.y)
            pred = wd[i, j]
            if c.value is not None:
                obs = c.value if rng is None else rng.normal(c.value, c.sd)
                sd = c.sd
            else:
                lo = -np.inf if c.min is None else c.min
                hi = np.inf if c.max is None else c.max
                if rng is not None and np.isfinite(lo) and np.isfinite(hi):
                    lo = hi = rng.uniform(lo, hi) if not (lo <= pred <= hi) else pred
                obs = float(np.clip(pred, lo, hi))
                sd = 1.0
            pts.append((i, j))
            res.append(obs - pred)
            noise.append((sd / setup.model_error) ** 2)
            rows.append({"name": c.name or f"{c.x:g},{c.y:g}", "x": c.x, "y": c.y,
                         "i": i, "j": j, "backstrip": float(pred),
                         "observed": c.value, "min": c.min, "max": c.max,
                         "target": float(obs)})
        p = np.array(pts, dtype=float) * setup.cellside
        r = np.array(res)
        cmat = np.exp(-np.hypot(*(p[:, None, :] - p[None, :, :]).transpose(2, 0, 1))
                      / setup.kriging_range) + np.diag(noise)
        gx, gy = np.meshgrid(np.arange(nx) * setup.cellside,
                             np.arange(ny) * setup.cellside, indexing="ij")
        dist = np.hypot(gx[..., None] - p[:, 0], gy[..., None] - p[:, 1])
        cov = np.exp(-dist / setup.kriging_range)                # (nx, ny, n)
        wts = np.linalg.solve(cmat, cov.reshape(-1, len(pts)).T).T.reshape(cov.shape)
        out = wd + (wts * r).sum(axis=-1)
        var = 1.0 - (wts * cov).sum(axis=-1)
        sd_map = setup.model_error * np.sqrt(np.clip(var, 0.0, 1.0))
    target = setup.horizons[k].shelf_edge_depth
    if target is not None:
        edge = shelf_edge(out, setup.cellside, setup.shelf_slope)
        if edge.any():
            out = out + (target - np.median(out[edge]))
    for f in setup.facies:
        if f.horizon != name:
            continue
        for code, (lo, hi) in f.ranges.items():
            m = f.codes == code
            out[m] = np.clip(out[m], lo, hi)
            sd_map[m] = np.minimum(sd_map[m], (hi - lo) / np.sqrt(12.0))
    for row in rows:
        row["final"] = float(out[row["i"], row["j"]])
    return out, sd_map, rows


# ---------------------------------------------------------------------------
# Whole run
# ---------------------------------------------------------------------------

@dataclass
class Result:
    setup: Setup
    restoration: Restoration
    water_depth: np.ndarray        # conditioned, (nh, nx, ny)
    elevation: np.ndarray
    sd: np.ndarray                 # total sd of water depth (Monte Carlo + kriging)
    p10: Optional[np.ndarray] = None   # shallow side, result - 1.28 sd
    p90: Optional[np.ndarray] = None   # deep side, result + 1.28 sd
    realizations: Optional[np.ndarray] = None  # (n, nh, nx, ny) water depth
    controls: List[list] = field(default_factory=list)


def compute(setup: Setup) -> Result:
    rest = backstrip(setup)
    nh = len(setup.horizons)
    wd = np.empty_like(rest.water_depth)
    ksd = np.empty_like(wd)
    tables = []
    for k in range(nh):
        wd[k], ksd[k], rows = condition(setup, k, rest.water_depth[k])
        tables.append(rows)
    ksd[0] = 0.0   # the present seabed is data
    el = np.stack([np.broadcast_to(h.sea_level, setup.shape) for h in setup.horizons]) - wd
    res = Result(setup, rest, wd, el, ksd, controls=tables)
    u = setup.uncertainty
    if u.realizations > 0:
        rng = np.random.default_rng(u.seed)
        reals = np.empty((u.realizations,) + wd.shape)
        for r in range(u.realizations):
            liths = {}
            for n, l in setup.lithologies.items():
                liths[n] = replace(
                    l,
                    surface_porosity=float(np.clip(
                        l.surface_porosity * (1 + rng.normal(0, u.porosity_sd)), 0, 0.95)),
                    decay_length=l.decay_length * math.exp(rng.normal(0, u.decay_sd)))
            rr = backstrip(
                setup, liths=liths,
                sea_shift=rng.normal(0, u.sea_level_sd, nh),
                sub_scale=max(0.0, 1 + rng.normal(0, u.subsidence_sd)),
                te=setup.elastic_thickness * math.exp(rng.normal(0, u.elastic_thickness_sd)),
                depth_shift=rng.normal(0, u.depth_sd, nh))
            for k in range(nh):
                reals[r, k] = condition(setup, k, rr.water_depth[k], rng)[0]
            reals[r, 0] = wd[0]
        # The central map stays the deterministic result; the runs give the spread.
        mc_var = reals.var(axis=0)
        res.realizations = reals
        res.sd = np.sqrt(mc_var + ksd ** 2)
        res.p10 = wd - 1.2816 * res.sd
        res.p90 = wd + 1.2816 * res.sd
    return res


def _edge_depth(wd, setup):
    e = shelf_edge(wd, setup.cellside, setup.shelf_slope)
    return float(np.median(wd[e])) if e.any() else None


# ---------------------------------------------------------------------------
# Input
# ---------------------------------------------------------------------------

def _grid(value, base: Path, geo: "pm.Geometry", what=""):
    """A map entry on the model grid: a number, inline rows or
    { file = ..., format = ..., z_factor = ... } (see maps.py)."""
    if isinstance(value, (int, float)):
        if geo.shape is None:
            raise ConfigError(f"{what}: a constant needs the grid size first "
                              "(give nx and ny in [project], or a map first)")
        return np.full(geo.shape, float(value))
    if isinstance(value, dict):
        _check(value, {"file", "format", "z_factor"}, what)
        if "file" not in value:
            raise ConfigError(f"{what}: expected {{ file = ... }}")
        try:
            return pm.read_map((base / value["file"]).resolve(), geo, value.get("format"),
                               float(value.get("z_factor", 1.0)))
        except (OSError, ValueError, KeyError, IndexError) as e:
            raise ConfigError(f"{what}: {value['file']}: {e}")
    arr = np.ascontiguousarray(np.asarray(value, dtype=float).T)
    if geo.shape is None:
        geo.nx, geo.ny = arr.shape
    if arr.shape != geo.shape:
        raise ConfigError(f"{what}: grid is {arr.shape}, expected {geo.shape}")
    return arr


def _number_or_grid(value, base, geo, what):
    """A number stays a number; a grid ({ file = ... } or array) is read."""
    if isinstance(value, (int, float)):
        return float(value)
    return _grid(value, base, geo, what)


def mean_sea_level(h: Horizon) -> float:
    return float(np.mean(h.sea_level))


def _sea_level_curve(path):
    """(ages, levels) from a text file of 'age_Ma level_m' rows (# comments)."""
    try:
        a = np.loadtxt(path, comments="#", delimiter=None if path.suffix != ".csv" else ",",
                       ndmin=2)
    except (OSError, ValueError) as e:
        raise ConfigError(f"sea_level.curve: cannot read {path}: {e}")
    if a.shape[1] < 2:
        raise ConfigError("sea_level.curve: need two columns, age (Ma) and level (m)")
    o = np.argsort(a[:, 0])
    return a[o, 0], a[o, 1]


def _check(table, allowed, what):
    bad = set(table) - set(allowed)
    if bad:
        raise ConfigError(f"{what}: unknown keys {sorted(bad)}")


def load_setup(path) -> Setup:
    path = Path(path)
    with open(path, "rb") as fh:
        doc = tomllib.load(fh)
    return setup_from_doc(doc, path.parent, path)


def setup_from_doc(doc: dict, base: Path, path: Optional[Path] = None) -> Setup:
    """A setup from a parsed TOML document; relative files are under base."""
    base = Path(base)
    path = Path(path) if path is not None else base / "paleobathymetry.toml"
    _check(doc, {"project", "isostasy", "lithologies", "horizons", "thermal",
                 "sea_level", "controls", "facies", "conditioning", "uncertainty"},
           "top level")
    pr = doc.get("project", {})
    _check(pr, {"title", "cellside", "output", "x_origin", "y_origin", "nx", "ny",
                "rigid_base", "sublayers"}, "project")
    if "cellside" not in pr:
        raise ConfigError("project.cellside is required")
    opt = lambda k, t: None if pr.get(k) in (None, "") else t(pr[k])
    geo = pm.Geometry(float(pr["cellside"]), opt("x_origin", float), opt("y_origin", float),
                      opt("nx", int), opt("ny", int))

    liths = {n: Lithology(n, *v) for n, v in BUILTIN_LITHOLOGIES.items()}
    for l in doc.get("lithologies", []):
        _check(l, {"name", "surface_porosity", "decay_length", "grain_density",
                   "porosity_data"}, "lithologies")
        old = liths.get(l["name"], Lithology(l["name"], 0.5, 2500.0, 2650.0))
        if "porosity_data" in l:
            # fit phi0 and c to measured porosity unless given outright
            try:
                fit = fit_compaction(*read_porosity_data(base / l["porosity_data"]))["exponential"]
            except (OSError, ValueError) as e:
                raise ConfigError(f"lithologies.{l['name']}.porosity_data: {e}")
            l = {"surface_porosity": fit["phi0"], "decay_length": fit["c"], **l}
        liths[l["name"]] = Lithology(
            l["name"], float(l.get("surface_porosity", old.surface_porosity)),
            float(l.get("decay_length", old.decay_length)),
            float(l.get("grain_density", old.grain_density)))

    hz = doc.get("horizons", [])
    if len(hz) < 2:
        raise ConfigError("give at least two [[horizons]]: the seabed and one below")
    horizons = []
    no_sea = []
    for i, h in enumerate(hz):
        _check(h, {"name", "depth", "elevation", "age", "sea_level", "lithology",
                   "subsidence", "shelf_edge_depth", "dynamic_topography"},
               f"horizons[{i}]")
        what = f"horizons[{i}]"
        if ("depth" in h) == ("elevation" in h):
            raise ConfigError(f"{what}: give depth or elevation")
        d = _grid(h.get("depth", h.get("elevation")), base, geo, what)
        if "elevation" in h:
            d = -d
        lith = {}
        for n, v in h.get("lithology", {}).items():
            if n not in liths:
                raise ConfigError(f"{what}: unknown lithology '{n}'")
            lith[n] = _grid(v, base, geo, f"{what}.lithology.{n}")
        if i < len(hz) - 1 and not lith:
            raise ConfigError(f"{what}: give the lithology of the interval below it")
        sub = h.get("subsidence")
        horizons.append(Horizon(
            h.get("name", f"h{i}"), d, float(h.get("age", 0.0)),
            _number_or_grid(h.get("sea_level", 0.0), base, geo, f"{what}.sea_level"), lith,
            None if sub is None else _grid(sub, base, geo, f"{what}.subsidence"),
            None if "shelf_edge_depth" not in h else float(h["shelf_edge_depth"]),
            None if "dynamic_topography" not in h else
            _grid(h["dynamic_topography"], base, geo, f"{what}.dynamic_topography")))
        if "sea_level" not in h:
            no_sea.append(len(horizons) - 1)
    ages = [h.age for h in horizons]
    if any(b < a for a, b in zip(ages, ages[1:])):
        raise ConfigError("horizons must go from youngest (seabed) to oldest")
    sl = doc.get("sea_level")
    if sl:
        _check(sl, {"curve"}, "sea_level")
        curve = _sea_level_curve((base / sl["curve"]).resolve())
        for i in no_sea:   # horizons without their own sea_level
            horizons[i].sea_level = float(np.interp(horizons[i].age, *curve))

    th = doc.get("thermal")
    thermal = None
    if th:
        lith_keys = {"lithosphere", "crust", "alpha", "mantle_temperature",
                     "diffusivity", "crust_density"}
        _check(th, {"model", "beta", "rift_age", "crust_age", "e0", "tau", "synrift"}
               | lith_keys, "thermal")
        if lith_keys & set(th):
            # E0, tau and syn-rift from the lithosphere unless given outright
            iso0 = doc.get("isostasy", {})
            e0, tau, syn = mckenzie_parameters(
                float(th.get("lithosphere", 125e3)), float(th.get("crust", 35e3)),
                float(th.get("alpha", 3.28e-5)), float(th.get("mantle_temperature", 1333.0)),
                float(th.get("diffusivity", 8.04e-7)),
                float(iso0.get("mantle_density", 3330.0)),
                float(th.get("crust_density", 2800.0)),
                float(iso0.get("water_density", 1030.0)))
            th = {"e0": e0, "tau": tau, "synrift": syn, **th}
        kind = th.get("model", "mckenzie")
        if kind == "mckenzie":
            if "rift_age" not in th:
                raise ConfigError("thermal.rift_age is required for mckenzie")
            b = th.get("beta", "auto")
            thermal = Thermal("mckenzie",
                              None if b == "auto" else _grid(b, base, geo, "thermal.beta"),
                              float(th["rift_age"]), None, float(th.get("e0", 3200.0)),
                              float(th.get("tau", 62.8)), float(th.get("synrift", 4300.0)))
        elif kind == "gdh1":
            thermal = Thermal("gdh1", crust_age=_grid(th["crust_age"], base, geo,
                                                      "thermal.crust_age"))
        else:
            raise ConfigError("thermal.model must be 'mckenzie' or 'gdh1'")

    iso = doc.get("isostasy", {})
    _check(iso, {"mode", "mantle_density", "water_density", "elastic_thickness",
                 "youngs_modulus", "poisson"}, "isostasy")
    mode = iso.get("mode", "airy")
    if mode not in ("none", "airy", "flexural"):
        raise ConfigError("isostasy.mode must be none, airy or flexural")

    controls = []
    for i, c in enumerate(doc.get("controls", [])):
        _check(c, {"name", "horizon", "x", "y", "value", "sd", "min", "max",
                   "environment", "planktonic_percent"}, f"controls[{i}]")
        value, lo, hi = c.get("value"), c.get("min"), c.get("max")
        sd = c.get("sd")
        if "environment" in c:
            lo, hi = ENVIRONMENTS[c["environment"]]
        if "planktonic_percent" in c:
            value = planktonic_depth(float(c["planktonic_percent"]))
            sd = sd if sd is not None else 0.3 * value
        if value is None and lo is None and hi is None:
            raise ConfigError(f"controls[{i}]: give value, min/max, environment "
                              "or planktonic_percent")
        controls.append(Control(c["horizon"], float(c["x"]), float(c["y"]),
                                None if value is None else float(value),
                                float(sd if sd is not None else 10.0),
                                None if lo is None else float(lo),
                                None if hi is None else float(hi),
                                c.get("name", f"control {i + 1}")))

    facies = []
    for i, f in enumerate(doc.get("facies", [])):
        _check(f, {"horizon", "map", "classes"}, f"facies[{i}]")
        codes = np.rint(_grid(f["map"], base, geo, f"facies[{i}].map")).astype(int)
        ranges = {}
        for code, v in f["classes"].items():
            ranges[int(code)] = tuple(ENVIRONMENTS[v]) if isinstance(v, str) else (
                float(v[0]), float(v[1]))
        facies.append(Facies(f["horizon"], codes, ranges))

    cond = doc.get("conditioning", {})
    _check(cond, {"range", "model_error", "shelf_slope"}, "conditioning")
    un = doc.get("uncertainty", {})
    _check(un, set(Uncertainty.__dataclass_fields__), "uncertainty")

    setup = Setup(
        title=pr.get("title", path.stem), cellside=float(pr["cellside"]),
        horizons=horizons, lithologies=liths, isostasy=mode,
        mantle_density=float(iso.get("mantle_density", 3330.0)),
        water_density=float(iso.get("water_density", 1030.0)),
        elastic_thickness=_number_or_grid(iso.get("elastic_thickness", 10000.0), base,
                                          geo, "isostasy.elastic_thickness"),
        youngs_modulus=float(iso.get("youngs_modulus", 7e10)),
        poisson=float(iso.get("poisson", 0.25)),
        rigid_base=bool(pr.get("rigid_base", True)),
        sublayers=int(pr.get("sublayers", 20)),
        controls=controls, facies=facies,
        kriging_range=float(cond.get("range", 5000.0)),
        model_error=float(cond.get("model_error", 50.0)),
        uncertainty=Uncertainty(**un), thermal=thermal,
        shelf_slope=float(cond.get("shelf_slope", 1.0)),
        output=(base / pr.get("output", path.stem + "_out")).resolve(),
        x_origin=geo.x0 or 0.0, y_origin=geo.y0 or 0.0,
        path=path)
    for c in controls:
        setup.horizon_index(c.horizon)
        _cell(setup, c.x, c.y)
    for f in facies:
        setup.horizon_index(f.horizon)
    return setup


# ---------------------------------------------------------------------------
# Output
# ---------------------------------------------------------------------------

def write_sedarch_grid(path, surface, setup, keyword="BATHYMETRY"):
    """One map as a SedArch_v1 .grid file: NX, NY, CELLSIDE and origin
    header, then the keyword and NY rows of NX values, south row first."""
    a = np.asarray(surface, dtype=float)
    nx, ny = a.shape
    head = [f"NX = {nx}", f"NY = {ny}", f"CELLSIDE = {setup.cellside:g}",
            f"XORIGIN = {setup.x_origin:g}", f"YORIGIN = {setup.y_origin:g}",
            f"{keyword} ="]
    rows = [" ".join(f"{v:.3f}" for v in a[:, j]) for j in range(ny)]
    Path(path).write_text("\n".join(head + rows) + "\n", encoding="latin-1")
    return Path(path)


def write_xyz(path, surface, setup, label="elevation"):
    """One map as X Y Z points in world coordinates, one per grid node.
    SedArch_v1 triangulates such points and resamples them on its own grid,
    so its model need not share this grid's cell size or origin."""
    a = np.asarray(surface, dtype=float)
    nx, ny = a.shape
    x = setup.x_origin + np.arange(nx)[:, None] * setup.cellside + 0 * a
    y = setup.y_origin + np.arange(ny)[None, :] * setup.cellside + 0 * a
    pts = np.column_stack([x.T.ravel(), y.T.ravel(), a.T.ravel()])
    np.savetxt(path, pts, fmt=["%.2f", "%.2f", "%.3f"], header=f"x y {label}")
    return Path(path)


OUTPUT_GROUPS = {
    "v1_grid": "SedArch_v1 start surfaces, .grid (this grid)",
    "v1_xyz": "SedArch_v1 start surfaces, .xyz points (to regrid)",
    "maps": "Water depth, elevation and backstrip maps (.txt)",
    "uncertainty": "Uncertainty: sd, P10, P90, Monte Carlo runs",
    "rock": "Porosity, density, sedimentation rate, decompacted columns",
    "tectonics": "Tectonic subsidence, beta, Te map",
    "summary": "summary.json",
    "report": "report.html (read-only app page)",
}


def write(result: Result, folder: Optional[Path] = None, include=None) -> List[Path]:
    """Write the outputs; include is a set of OUTPUT_GROUPS keys (None: all)."""
    s = result.setup
    out = Path(folder or s.output)
    out.mkdir(parents=True, exist_ok=True)
    want = lambda g: include is None or g in include
    paths = []
    rs = result.restoration
    for k, h in enumerate(s.horizons):
        if k < len(s.horizons) - 1 and want("rock"):
            # the interval below: its rate and its state at this horizon's age
            below = {"sedimentation_rate": sedimentation_rate(s, rs, k),
                     "porosity": rs.porosity[k][0], "density": rs.density[k][0]}
            for key, arr in below.items():
                p = out / f"{h.name}_{key}.txt"
                write_grid_file(p, arr, "%.4f")
                paths.append(p)
            p = out / f"{h.name}_column.npz"
            np.savez_compressed(p, elevation=rs.sections[k].astype(np.float32),
                                porosity=rs.porosity[k].astype(np.float32),
                                density=rs.density[k].astype(np.float32))
            paths.append(p)
        if k == 0:
            continue
        maps = {}
        if want("maps"):
            maps = {"water_depth": result.water_depth[k], "elevation": result.elevation[k],
                    "backstrip": result.restoration.water_depth[k]}
        if want("uncertainty"):
            maps["sd"] = result.sd[k]
            if result.p10 is not None:
                maps["p10"], maps["p90"] = result.p10[k], result.p90[k]
        for key, arr in maps.items():
            p = out / f"{h.name}_{key}.txt"
            write_grid_file(p, arr, "%.3f")
            paths.append(p)
        if result.realizations is not None and want("uncertainty"):
            p = out / f"{h.name}_realizations.npy"
            np.save(p, result.realizations[:, k].astype(np.float32))
            paths.append(p)
    extra = {"tectonic_subsidence": rs.tectonic}
    if rs.beta is not None:
        extra["beta"] = rs.beta
    if np.ndim(s.elastic_thickness):
        extra["elastic_thickness"] = s.elastic_thickness
    for key, arr in (extra.items() if want("tectonics") else ()):
        p = out / f"{key}.txt"
        write_grid_file(p, np.broadcast_to(arr, s.shape), "%.4f")
        paths.append(p)
    summary = {"title": s.title, "isostasy": s.isostasy, "horizons": [
        {"name": h.name, "age_Ma": h.age, "sea_level": mean_sea_level(h),
         "sea_level_map": bool(np.ndim(h.sea_level)),
         "water_depth_min": float(result.water_depth[k].min()),
         "water_depth_max": float(result.water_depth[k].max()),
         "shelf_edge_depth": _edge_depth(result.water_depth[k], s),
         "controls": result.controls[k]}
        for k, h in enumerate(s.horizons)]}
    if want("summary"):
        p = out / "summary.json"
        p.write_text(json.dumps(summary, indent=2))
        paths.append(p)
    # SedArch_v1 start surfaces: every restored horizon as a .grid map (this
    # grid) and as .xyz points (SedArch_v1 regrids them on its own grid). The
    # snippet starts on the oldest horizon that is not the base; the others
    # are listed so one line swaps them in.
    pick = max(1, len(s.horizons) - 2)
    bathy = ["# Paleobathymetry as the start surface of a SedArch_v1 run.",
             "# BATHYMETRY is elevation vs present sea level, so the run's sea level",
             "# starts at the horizon's eustatic level; time is in ka.", "",
             "[grid]", f"cellside = {s.cellside:g}", "",
             "# On another grid (cellside, xorigin, yorigin, rotation, nx, ny in [grid]),",
             "# give the .xyz of the same name instead: SedArch_v1 regrids the points.",
             "[bathymetry]"]
    times = ["", "[time]"]
    for k in range(len(s.horizons) - 1, 0, -1):
        h = s.horizons[k]
        mark = "" if k == pick else "# "
        surface = result.elevation[k]
        if np.ndim(h.sea_level):
            # one run sea level: keep the water depths under the map's mean level
            surface = mean_sea_level(h) - result.water_depth[k]
        p = out / f"{h.name}_bathymetry.grid"
        if want("v1_grid"):
            paths.append(write_sedarch_grid(p, surface, s))
        if want("v1_xyz"):
            paths.append(write_xyz(p.with_suffix(".xyz"), surface, s))
        if not want("v1_grid"):
            p = p.with_suffix(".xyz")
        bathy.append(f'{mark}file = "{p.name}"   # {h.name}, {h.age:g} Ma, '
                     f"sea level {mean_sea_level(h):g} m")
        times.append(f"{mark}start = {-h.age * 1000:g}   # ka, {h.name}")
    hp = s.horizons[pick]
    times.append(f"sealevel = {mean_sea_level(hp):g}   # m at the start, {hp.name}; "
                 "change it with the start")
    if want("v1_grid") or want("v1_xyz"):
        p = out / "sedarch_v1_snippet.toml"
        p.write_text("\n".join(bathy + times) + "\n")
        paths.append(p)
    if want("report"):
        from .app import write_report
        paths.append(write_report(result, out / "report.html"))
    return paths
