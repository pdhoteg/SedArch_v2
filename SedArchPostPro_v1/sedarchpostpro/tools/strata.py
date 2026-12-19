"""A result as the strat_analysis Model of wheeler, sedfault and
structure."""
from __future__ import annotations

import numpy as np

from ..core.gridfile import read_result
from .strat_analysis import Model


def load_model(path):
    """(Model, Result) of a result file"""
    r = read_result(path)
    shape = r.surface.shape

    def stack(name):
        a = r.volumes.get(name, r.maps.get(name))
        return np.nan_to_num(a) if a is not None and a.shape == shape \
            else None

    frac = np.moveaxis(r.fractions(), 0, 1) if r.nsed else None
    dx, dy = stack('HORIZON_DX'), stack('HORIZON_DY')
    if frac is not None and dx is not None and dy is not None:
        # lateral fault motion: the deposit now at a node came from the node
        # HORIZON_DX, HORIZON_DY (m) behind it
        g = r.grid
        ix, iy = np.meshgrid(np.arange(g.nx), np.arange(g.ny), indexing='ij')
        for k in range(r.nsteps):
            sx = np.clip(ix - np.floor(dx[k] / g.cellside + 0.5).astype(int), 0,
                         g.nx - 1)
            sy = np.clip(iy - np.floor(dy[k] / g.cellside + 0.5).astype(int), 0,
                         g.ny - 1)
            frac[k] = frac[k][:, sx, sy]
    m = Model(r.grid.cellside, r.time, r.sealevel, r.surface,
              tect=stack('TECTONICS'), throw=stack('FAULT_THROW'), frac=frac,
              shift=stack('HORIZON_SHIFT'),
              diameters=r.diameters[:r.nsed])
    return m, r
