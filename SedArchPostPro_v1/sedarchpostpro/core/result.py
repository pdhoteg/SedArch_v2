"""The result of a SedArch run, as all tools see it.

A result is a series of time steps k = 0 .. n-1. Step 0 is the initial
state (the bathymetry and the base fractions); step k > 0 holds the
surface at the end of step k and the maps written with it (sediment
fractions SED1, SED2, ... of the layer deposited in the step, TECTONICS,
and any other map). Every array is float64 and indexed [k, ix, iy], with
ix west to east and iy south to north.
"""
from __future__ import annotations

import copy
import math
import re
from dataclasses import dataclass, field

import numpy as np

SED_RE = re.compile(r'SED(\d+)$')


class ToolError(Exception):
    """An error that stops a tool; the message is shown to the user."""


@dataclass
class Grid:
    """Position of the grid nodes: node (ix, iy) lies at
    (ix * cellside, iy * cellside) in model coordinates, turned clockwise
    by rotation (degrees) about the origin (xorigin, yorigin)."""
    nx: int
    ny: int
    cellside: float = 100.0
    xorigin: float = 0.0
    yorigin: float = 0.0
    rotation: float = 0.0

    def _cos_sin(self):
        a = math.radians(self.rotation)
        return math.cos(a), math.sin(a)

    def to_world(self, ix, iy):
        """World coordinates of (fractional) node positions"""
        c, s = self._cos_sin()
        mx = np.asarray(ix, float) * self.cellside
        my = np.asarray(iy, float) * self.cellside
        return (self.xorigin + mx * c + my * s,
                self.yorigin - mx * s + my * c)

    def to_node(self, x, y):
        """(Fractional) node positions of world coordinates"""
        c, s = self._cos_sin()
        dx = np.asarray(x, float) - self.xorigin
        dy = np.asarray(y, float) - self.yorigin
        return ((dx * c - dy * s) / self.cellside,
                (dx * s + dy * c) / self.cellside)

    def sample(self, grid, fx, fy):
        """Bilinear value of a grid (nx, ny) at fractional node positions;
        positions outside the grid take the value at the nearest edge"""
        fx = np.clip(np.asarray(fx, float), 0, self.nx - 1)
        fy = np.clip(np.asarray(fy, float), 0, self.ny - 1)
        i0 = np.minimum(np.floor(fx).astype(int), max(self.nx - 2, 0))
        j0 = np.minimum(np.floor(fy).astype(int), max(self.ny - 2, 0))
        i1 = np.minimum(i0 + 1, self.nx - 1)
        j1 = np.minimum(j0 + 1, self.ny - 1)
        u, v = fx - i0, fy - j0
        return ((grid[i0, j0] * (1 - u) + grid[i1, j0] * u) * (1 - v) +
                (grid[i0, j1] * (1 - u) + grid[i1, j1] * u) * v)


@dataclass
class Result:
    grid: Grid
    time: np.ndarray                      # (n,) ka
    sealevel: np.ndarray                  # (n,) m
    surface: np.ndarray                   # (n, nx, ny) elevation, m
    maps: dict = field(default_factory=dict)      # name -> (n, nx, ny)
    title: str = ''
    diameters: np.ndarray = field(default_factory=lambda: np.zeros(0))
    header: dict = field(default_factory=dict)    # other values before the steps
    step_values: dict = field(default_factory=dict)  # name -> (n,)
    volumes: dict = field(default_factory=dict)   # name -> (nz, nx, ny), after the steps

    # ----------------------------------------------------------- shape
    @property
    def nsteps(self) -> int:
        return len(self.time)

    @property
    def sed_names(self) -> list:
        """SED1, SED2, ... held by the result, in order"""
        found = sorted((int(m.group(1)), name) for name in self.maps
                       if (m := SED_RE.match(name)))
        names = []
        for i, (k, name) in enumerate(found):
            if k != i + 1:
                break
            names.append(name)
        return names

    @property
    def nsed(self) -> int:
        return len(self.sed_names)

    def fractions(self) -> np.ndarray:
        """Sediment fractions (nsed, n, nx, ny), 0 where not given"""
        names = self.sed_names
        if not names:
            return np.zeros((0,) + self.surface.shape)
        return np.nan_to_num(np.stack([self.maps[n] for n in names]))

    def step_maps(self) -> list:
        """Names of the maps other than the sediment fractions"""
        seds = set(self.sed_names)
        return [n for n in self.maps if n not in seds]

    # ----------------------------------------------------------- geometry
    def with_tectonics(self) -> np.ndarray:
        """Surfaces as they lie at the end of the run: the surfaces plus
        the TECTONICS of the last step, if the result holds it"""
        tect = self.maps.get('TECTONICS')
        if tect is None:
            return self.surface.copy()
        return self.surface + np.nan_to_num(tect[-1])

    def horizons(self, last: int | None = None) -> np.ndarray:
        """Surfaces 0..last as they lie at the end of step last (None: the
        end of the run), as SedArch's own exports give them: lowered by
        compaction and moved with the columns (HORIZON_SHIFT, HORIZON_DX),
        eroded by the later ones, and with the TECTONICS of step last"""
        n = self.nsteps
        last = n - 1 if last is None else last
        z = self.surface[:last + 1].astype(float)
        shift = self.volumes.get('HORIZON_SHIFT')
        if shift is not None and len(shift) > last:
            dx = self.volumes.get('HORIZON_DX')
            lateral = dx is not None and len(dx) > last
            d = shift[:last + 1] - shift[last]
            # before the end of the run the lowering after step last is
            # estimated: compaction alone never raises a horizon
            if not lateral and last < n - 1 and not (shift < 0).any():
                d = np.clip(d, 0.0, None)
            z = z - d
        z = self.eroded(z)
        tect = self.maps.get('TECTONICS')
        if tect is not None:
            z = z + np.nan_to_num(tect[last])
        return z

    def topography(self) -> np.ndarray:
        """Surface of each step as it lay at the end of that step: with the
        TECTONICS of the step"""
        tect = self.maps.get('TECTONICS')
        if tect is None:
            return self.surface.copy()
        return self.surface + np.nan_to_num(tect)

    @staticmethod
    def eroded(surfaces: np.ndarray) -> np.ndarray:
        """Surfaces cut by every later surface: what is preserved"""
        return np.minimum.accumulate(surfaces[::-1], axis=0)[::-1]

    @staticmethod
    def layer_thickness(surfaces: np.ndarray) -> np.ndarray:
        """Preserved thickness of the layer of each step (n, nx, ny);
        step 0 (the base) has none"""
        e = Result.eroded(surfaces)
        t = np.zeros_like(e)
        t[1:] = e[1:] - e[:-1]
        return t

    # ----------------------------------------------------------- editing
    def copy(self) -> 'Result':
        return copy.deepcopy(self)

    def subset(self, steps=None, ix=None, iy=None) -> 'Result':
        """A copy restricted to some steps (index array or slice) and a
        window of nodes (slices)"""
        st = slice(None) if steps is None else steps
        sx = slice(None) if ix is None else ix
        sy = slice(None) if iy is None else iy
        r = self.copy()
        r.time = r.time[st]
        r.sealevel = r.sealevel[st]
        r.surface = r.surface[st][:, sx, sy]
        r.maps = {k: v[st][:, sx, sy] for k, v in r.maps.items()}
        r.step_values = {k: v[st] for k, v in r.step_values.items()}
        # HORIZON_SHIFT, _DX, _DY have one slice per step
        r.volumes = {k: (v[st] if k.startswith('HORIZON_') and
                         len(v) == self.nsteps else v)[:, sx, sy]
                     for k, v in r.volumes.items()}
        nx, ny = r.surface.shape[1:]
        x0 = 0 if ix is None else (ix.start or 0)
        y0 = 0 if iy is None else (iy.start or 0)
        wx, wy = self.grid.to_world(x0, y0)
        r.grid = Grid(nx, ny, self.grid.cellside, float(wx), float(wy),
                      self.grid.rotation)
        return r

    def check(self) -> None:
        """ToolError if the arrays do not fit together"""
        n = self.nsteps
        if n == 0:
            raise ToolError('the result has no time steps')
        shape = (n, self.grid.nx, self.grid.ny)
        if self.surface.shape != shape:
            raise ToolError('the surfaces do not all have the size of the '
                            'grid')
        for name, a in self.maps.items():
            if a.shape != shape:
                raise ToolError(f'map {name} does not have the size of the '
                                'surfaces')
