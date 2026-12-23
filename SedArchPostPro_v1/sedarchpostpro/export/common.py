"""Shared pieces of the exports: node coordinates, cell means, files"""
from __future__ import annotations

import os

import numpy as np

from ..core.result import ToolError


def node_xy(r):
    """World x, y of the nodes as (ny, nx) arrays"""
    iy, ix = np.mgrid[0:r.grid.ny, 0:r.grid.nx]
    return r.grid.to_world(ix, iy)


def cell_means(g):
    """Mean of the finite corner values of each cell (cx, cy); NaN where
    no corner has a value. A grid one node wide gives one cell."""
    a = np.asarray(g, float)
    if a.shape[0] > 1:
        a = np.stack([a[:-1], a[1:]])
    else:
        a = a[None]
    if a.shape[2] > 1:
        a = np.concatenate([a[:, :, :-1], a[:, :, 1:]])
    with np.errstate(invalid='ignore'):
        return np.nanmean(a, axis=0) if np.isfinite(a).any() else \
            np.full(a.shape[1:], np.nan)


def save(path, data: bytes):
    folder = os.path.dirname(str(path))
    if folder:
        os.makedirs(folder, exist_ok=True)
    try:
        with open(path, 'wb') as f:
            f.write(data)
    except OSError as e:
        raise ToolError(f"cannot write '{path}': {e.strerror}")
