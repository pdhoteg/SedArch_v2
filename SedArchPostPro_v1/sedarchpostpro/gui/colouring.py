"""
colouring.py  –  What a surface is coloured by, shared by the 3-D view and
the sections.

Colour modes (ColorSpec.mode):
  "lithcolor"     mix of the sediment colours by fraction (the default when
                  the model has sediments)
  "z"             the surface value: elevation, or the imported property
  "thickness"     layer thickness: surface minus the surface below it
  "SED<k>"        fraction of one sediment (0 – 1)
  "prop:<NAME>"   another map of the time step (ERG_MAP, TECTONICS, HDF5
                  properties such as DEPODEPTH, ...)
Values are mapped on a colour map over their range in all time steps (or
the range the user set).
"""

from __future__ import annotations

import numpy as np

from ..model.data_model import GridModel, SED_COLORS

# Colour maps: control points (position 0–1, r, g, b)
COLORMAPS: dict[str, list[tuple]] = {
    "Viridis": [(0.0, .267, .005, .329), (.25, .229, .322, .546),
                (.5, .128, .567, .551), (.75, .369, .789, .383),
                (1.0, .993, .906, .144)],
    "Turbo": [(0.0, .190, .072, .232), (.15, .275, .410, .859),
              (.3, .110, .725, .835), (.45, .275, .965, .494),
              (.6, .741, .965, .200), (.75, .988, .725, .200),
              (.9, .898, .333, .051), (1.0, .480, .016, .011)],
    "Terrain": [(0.0, .10, .20, .55), (.30, .25, .60, .90),
                (.45, .70, .90, .95), (.50, .20, .60, .30),
                (.65, .55, .75, .35), (.80, .70, .55, .35),
                (.92, .55, .40, .30), (1.0, .97, .97, .97)],
    "Bathymetry": [(0.0, .03, .05, .30), (.35, .10, .30, .65),
                   (.70, .35, .65, .85), (1.0, .85, .95, .98)],
    "Rainbow": [(0.0, .40, .0, .60), (.2, .0, .0, 1.0), (.4, .0, .8, 1.0),
                (.6, .0, .8, .0), (.8, 1.0, .85, .0), (1.0, .9, .0, .0)],
    "Cool–warm": [(0.0, .230, .299, .754), (.5, .865, .865, .865),
                  (1.0, .706, .016, .150)],
    "Grey": [(0.0, .08, .08, .08), (1.0, .95, .95, .95)],
}

DEFAULT_CMAP = "Viridis"


class ColorSpec:
    """What to colour by and how."""

    def __init__(self, mode: str = "lithcolor", cmap: str = DEFAULT_CMAP,
                 reverse: bool = False, vmin: float | None = None,
                 vmax: float | None = None):
        self.mode = mode
        self.cmap = cmap
        self.reverse = reverse
        self.vmin = vmin        # None: the range of the data
        self.vmax = vmax

    @property
    def is_lith(self) -> bool:
        return self.mode == "lithcolor"

    def copy(self) -> "ColorSpec":
        return ColorSpec(self.mode, self.cmap, self.reverse, self.vmin,
                         self.vmax)


# ── modes of a model ──────────────────────────────────────────────────────────

def available_modes(model: GridModel) -> list[tuple[str, str]]:
    """(mode, label) pairs the model can be coloured by."""
    out = []
    if model.nsed:
        out.append(("lithcolor", "Lithology (sediment mix)"))
    out.append(("z", model.z_name or "Elevation (m)"))
    if model.nsteps > 1:
        out.append(("thickness", "Layer thickness (m)"))
    for i in range(model.nsed):
        d = (f"  {model.sed_diameters[i]:g} mm"
             if i < len(model.sed_diameters) else "")
        out.append((f"SED{i + 1}", f"SED{i + 1} fraction{d}"))
    seen = []
    for ts in model.time_steps:
        for k in ts.props:
            if k not in seen:
                seen.append(k)
    out.extend((f"prop:{k}", k) for k in seen if k != model.z_prop)
    return out


def default_mode(model: GridModel) -> str:
    if model.default_color:
        return model.default_color
    return "lithcolor" if model.nsed else "z"


def mode_label(model: GridModel, mode: str) -> str:
    return dict(available_modes(model)).get(mode, mode)


def mode_values(model: GridModel, ts_idx: int, mode: str):
    """Values of a mode at the nodes of a time step, or None."""
    ts = model.time_steps[ts_idx]
    if mode == "z":
        return ts.props.get(model.z_prop) if model.z_prop else ts.top
    if mode == "thickness":
        if ts_idx == 0:
            return np.zeros_like(ts.top)
        if model.result is not None:  # the surfaces as written: no uplift
            d = model.result.surface[ts_idx] - model.result.surface[ts_idx - 1]
            return np.asarray(d.T, np.float32)
        return ts.top - model.time_steps[ts_idx - 1].top
    if mode.startswith("SED") and mode[3:].isdigit():
        k = int(mode[3:]) - 1
        if k < len(ts.seds) and ts.seds[k] is not None:
            return ts.seds[k]
        return None
    if mode.startswith("prop:"):
        return ts.props.get(mode[5:])
    return None


def value_range(model: GridModel, mode: str) -> tuple[float, float]:
    """Range of a mode over all time steps (cached per model)."""
    cache = model.color_ranges
    if mode in cache:
        return cache[mode]
    lo, hi = np.inf, -np.inf
    if mode.startswith("SED"):
        lo, hi = 0.0, 1.0
    else:
        for i in range(model.nsteps):
            v = mode_values(model, i, mode)
            if v is None:
                continue
            v = v[np.isfinite(v)]
            if v.size:
                lo, hi = min(lo, float(v.min())), max(hi, float(v.max()))
        if not np.isfinite(lo):
            lo, hi = 0.0, 1.0
    if hi <= lo:
        hi = lo + 1.0
    cache[mode] = (lo, hi)
    return lo, hi


def spec_range(model: GridModel, spec: ColorSpec) -> tuple[float, float]:
    lo, hi = value_range(model, spec.mode)
    if spec.vmin is not None:
        lo = spec.vmin
    if spec.vmax is not None:
        hi = spec.vmax
    if hi <= lo:
        hi = lo + 1e-9
    return lo, hi


# ── colours ───────────────────────────────────────────────────────────────────

def cmap_rgb(t: np.ndarray, cmap: str, reverse: bool = False) -> np.ndarray:
    """Colours (…, 3) float32 of positions t in 0–1 (NaN: grey)."""
    pts = COLORMAPS.get(cmap, COLORMAPS[DEFAULT_CMAP])
    pos = np.array([p[0] for p in pts])
    t = np.asarray(t, dtype=np.float64)
    bad = ~np.isfinite(t)
    t = np.clip(np.where(bad, 0.0, t), 0.0, 1.0)
    if reverse:
        t = 1.0 - t
    out = np.empty(t.shape + (3,), dtype=np.float32)
    for c in range(3):
        out[..., c] = np.interp(t, pos, [p[c + 1] for p in pts])
    out[bad] = 0.5
    return out


def lith_rgb(seds, shape, sed_colors=None) -> np.ndarray:
    """(ny, nx, 3) float32 mix of sediment colours by fraction."""
    if not seds:
        return np.full(shape + (3,), 0.6, dtype=np.float32)
    fr = np.stack([np.maximum(np.asarray(s, np.float32), 0.0)
                   if s is not None else np.zeros(shape, np.float32)
                   for s in seds])
    tot = fr.sum(axis=0, keepdims=True)
    fr /= np.where(tot < 1e-9, 1.0, tot)
    pal = sed_colors or SED_COLORS
    rgb = np.zeros(shape + (3,), dtype=np.float32)
    for i, f in enumerate(fr):
        sc = pal[i] if i < len(pal) else (0.5, 0.5, 0.5)
        rgb += f[..., None] * np.asarray(sc, np.float32)
    return np.clip(rgb, 0.0, 1.0)


def node_rgb(model: GridModel, ts_idx: int, spec: ColorSpec | None,
             sed_colors=None) -> np.ndarray:
    """(ny, nx, 3) float32 colours (0–1) of a time step's nodes."""
    ts = model.time_steps[ts_idx]
    shape = ts.top.shape
    if spec is None or spec.is_lith:
        return lith_rgb(ts.seds, shape, sed_colors)
    v = mode_values(model, ts_idx, spec.mode)
    if v is None:
        return np.full(shape + (3,), 0.6, dtype=np.float32)
    lo, hi = spec_range(model, spec)
    return cmap_rgb((v - lo) / (hi - lo), spec.cmap, spec.reverse)
