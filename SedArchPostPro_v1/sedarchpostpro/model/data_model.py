"""
data_model.py  –  Core data structures for SedArchPostPro.

GridModel holds all time steps read from a SedArch file (.grid, .gridb, .toml),
or one surface imported from another program (surface_import.py).
Each TimeStep stores the surface elevation grid (BATHYMETRY or
SURFACE_<time>) and SED fraction grids.
"""

import math

import numpy as np

# ── Sediment colour end-members ──────────────────────────────────────────────
# Index 0 = SED1 → orange
# Index 1 = SED2 → yellow
# Index 2 = SED3 → brown
# Index 3 = SED4 → grey
# Index 4 = SED5 → sky blue
# Index 5 = SED6 → pink
SED_COLORS: list[tuple] = [
    (1.00, 0.55, 0.00),   # SED1 – orange
    (1.00, 0.90, 0.00),   # SED2 – yellow
    (0.55, 0.27, 0.07),   # SED3 – brown
    (0.60, 0.60, 0.60),   # SED4 – grey
    (0.53, 0.81, 0.98),   # SED5 – sky blue
    (1.00, 0.68, 0.79),   # SED6 – pink
]

# Colour used when no SED data is available
FALLBACK_COLORS: list[tuple] = [
    (0.92, 0.75, 0.10, 1.0),  # even index → yellow
    (0.15, 0.45, 0.85, 1.0),  # odd  index → blue
]


class TimeStep:
    """Geological state at one simulation time."""

    __slots__ = ("time", "sea_level", "top", "seds", "props")

    def __init__(self,
                 time: float,
                 sea_level: float,
                 top: np.ndarray,
                 seds: list[np.ndarray],
                 props: dict | None = None):
        self.time = float(time)
        self.sea_level = float(sea_level)
        self.top = top        # shape (ny+1, nx+1), elevation in metres at each node
        self.seds = seds      # list of (ny+1, nx+1) fraction arrays at nodes, sum ≈ 1
        self.props = props if props is not None else {}  # other maps, name -> (ny+1, nx+1)


class GridModel:
    """Complete geological model: all time steps of a SedArch file."""

    def __init__(self):
        self.title: str = "Untitled"
        self.sed_diameters: list[float] = []   # grain sizes in mm
        self.cell_side: float = 100.0           # metres per cell
        self.grid_orig_x: float = 0.0
        self.grid_orig_y: float = 0.0
        self.grid_rotation: float = 0.0
        self.nx: int = 0
        self.ny: int = 0
        self.time_steps: list[TimeStep] = []
        self.filename: str = ""
        self.color_property: str = "lithcolor"
        self.sea_level_prop: str = "SEALEVEL"
        self.source_info: str = ""              # how an imported surface was read
        self.z_name: str = ""                   # label of the surface value ("" = elevation)
        self.z_prop: str = ""                   # colour "z" from this prop instead of top
        self.default_color: str = ""            # colour mode to start with ("" = automatic)
        self.color_ranges: dict = {}            # colour mode -> (min, max), cached
        self.has_sea: bool = True               # False: no sea level (imported surfaces)
        # One surface of values (imported grids): its values as read and how
        # the 3-D view shows them, see surface_import.set_display
        self.surface_values = None              # (ny+1, nx+1) array or None
        self.z_display: str = "elevation"       # "elevation" | "depth" | "flat"
        # Nodes of a map that had no value in the file (filled for display):
        # (step index, prop name) -> bool mask; exports write them as null
        self.prop_nulls: dict = {}
        # The result read (core.result.Result; None: not a SedArch result)
        self.result = None
        self._horizons: dict = {}

    # ── Surfaces ──────────────────────────────────────────────────────────────

    def horizons(self, last: int) -> list:
        """Surfaces 0..last (ny, nx) as they lie at the end of step last:
        of a SedArch result as its own exports give them (Result.horizons),
        else each eroded by the later ones"""
        if self.result is None:
            z = [None] * (last + 1)
            z[last] = np.asarray(self.time_steps[last].top, np.float64)
            for k in range(last - 1, -1, -1):
                z[k] = np.minimum(self.time_steps[k].top, z[k + 1])
            return z
        if last not in self._horizons:
            self._horizons[last] = [np.ascontiguousarray(z.T, np.float32)
                                    for z in self.result.horizons(last)]
        return self._horizons[last]

    @property
    def moved(self) -> bool:
        """True if surfaces move after they are made: tectonics, compaction
        or lateral motion"""
        r = self.result
        return r is not None and ('TECTONICS' in r.maps or
                                  'HORIZON_SHIFT' in r.volumes)

    def view_surfaces(self, step: int) -> list:
        """Surfaces 0..step to draw at step"""
        if self.result is None:
            return [ts.top for ts in self.time_steps[:step + 1]]
        return self.horizons(step)

    # ── Derived properties ────────────────────────────────────────────────────

    @property
    def nsteps(self) -> int:
        return len(self.time_steps)

    @property
    def nsed(self) -> int:
        if self.time_steps and self.time_steps[0].seds:
            return len(self.time_steps[0].seds)
        return len(self.sed_diameters)

    @property
    def available_properties(self) -> list[str]:
        props = ["lithcolor"]
        for i in range(self.nsed):
            props.append(f"SED{i + 1}")
        return props

    # ── North ─────────────────────────────────────────────────────────────────

    def north_xy(self) -> tuple[float, float]:
        """Unit vector of north in model x (columns) / y (rows): the grid is
        turned grid_rotation degrees clockwise from north."""
        r = math.radians(self.grid_rotation)
        return -math.sin(r), math.cos(r)

    def z_label(self, z: float) -> float:
        """A z of the scene as the axes show it: depths are positive down."""
        return -z if self.z_display == "depth" else z

    @property
    def z_axis_name(self) -> str:
        return "Depth" if self.z_display == "depth" else "Z"

    # ── Spatial extent ────────────────────────────────────────────────────────

    def get_extent(self) -> tuple[float, float, float, float]:
        """Return (total_x_m, total_y_m, z_min, z_max)."""
        tx = self.nx * self.cell_side
        ty = self.ny * self.cell_side
        if not self.time_steps:
            return tx, ty, 0.0, 200.0
        all_tops = [ts.top for ts in self.time_steps if ts.top is not None]
        if self.moved:
            all_tops += self.horizons(self.nsteps - 1)
        if not all_tops:
            return tx, ty, 0.0, 200.0
        z_min = float(min(np.min(t) for t in all_tops))
        z_max = float(max(np.max(t) for t in all_tops))
        return tx, ty, z_min, z_max

    # ── Cell colour ───────────────────────────────────────────────────────────

    def get_cell_color_rgba(self,
                             ts_idx: int,
                             y: int,
                             x: int,
                             mode: str = "lithcolor") -> tuple[float, float, float, float]:
        """Return RGBA colour (0–1 each) for a cell in a given time step."""
        if not self.time_steps or ts_idx >= len(self.time_steps):
            return FALLBACK_COLORS[ts_idx % 2]

        ts = self.time_steps[ts_idx]

        if mode == "lithcolor" and ts.seds:
            # Weighted mix of sediment end-member colours
            n = len(ts.seds)
            fracs: list[float] = []
            for i in range(n):
                v = float(ts.seds[i][y, x]) if ts.seds[i] is not None else 0.0
                fracs.append(max(0.0, v))
            total = sum(fracs) or 1.0
            fracs = [f / total for f in fracs]

            r = g = b = 0.0
            for i, frac in enumerate(fracs):
                sc = SED_COLORS[i] if i < len(SED_COLORS) else (0.5, 0.5, 0.5)
                r += frac * sc[0]
                g += frac * sc[1]
                b += frac * sc[2]
            return (r, g, b, 1.0)

        # Fallback: alternate yellow / blue by time-step index
        return FALLBACK_COLORS[ts_idx % 2]

