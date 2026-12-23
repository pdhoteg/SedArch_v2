"""What the Tools tab shows of a file: grid files (.grid, .gridb) and the
well tables (.xyz) of the wells tool.

A grid file is read with the reader of the tools (core.gridfile.records),
so the GUI and the tools see the same values. A :class:`GridFile` holds
the records before the first TIME (the header: TITLE, CELLSIDE, ...; and
maps such as the averages of avgmaps) and one :class:`Step` per TIME.
The maps are given as images, (ny, nx) with row 0 the south row.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Tuple, Union

import numpy as np

from ..core.gridfile import records
from ..core.result import Grid

_SED = re.compile(r'SED\d+$')


def _image(val):
    """A grid (nx, ny) of the reader as an image (ny, nx); other values
    unchanged"""
    if isinstance(val, np.ndarray) and val.ndim == 2:
        return np.ascontiguousarray(val.T)
    return val


@dataclass
class Step:
    """The records of one time step"""
    time: float
    values: Dict[str, object] = field(default_factory=dict)

    @property
    def maps(self) -> Dict[str, np.ndarray]:
        return {k: v for k, v in self.values.items()
                if isinstance(v, np.ndarray) and v.ndim == 2}

    @property
    def sealevel(self) -> Optional[float]:
        v = self.values.get('SEALEVEL')
        return float(v) if isinstance(v, float) else None


@dataclass
class GridFile:
    path: Path
    header: Dict[str, object] = field(default_factory=dict)
    steps: List[Step] = field(default_factory=list)

    @property
    def header_maps(self) -> Dict[str, np.ndarray]:
        return {k: v for k, v in self.header.items()
                if isinstance(v, np.ndarray) and v.ndim == 2}

    def _all_maps(self):
        yield from self.header_maps.items()
        for s in self.steps:
            yield from s.maps.items()

    @property
    def shape(self) -> Optional[Tuple[int, int]]:
        """(ny, nx) of the first map"""
        return next((m.shape for _, m in self._all_maps()), None)

    @property
    def num_sediments(self) -> int:
        d = self.header.get('SED_DIAMETERS')
        if d is not None and not isinstance(d, str):
            return int(np.size(d))
        return len({k for k, _ in self._all_maps() if _SED.match(k)})

    def map_names(self) -> List[str]:
        """Names of the maps, in the order they first appear"""
        return list(dict.fromkeys(k for k, _ in self._all_maps()))

    def step_map(self, istep: int, name: str) -> Optional[np.ndarray]:
        if istep < 0 or not self.steps:
            return self.header_maps.get(name)
        return self.steps[istep].maps.get(name)

    def float_header(self, key: str, default: float = 0.0) -> float:
        v = self.header.get(key)
        if v is None or isinstance(v, str) or np.size(v) != 1:
            return default
        return float(np.ravel(v)[0])

    @property
    def grid(self) -> Grid:
        """Node positions (geometry of the header, cell side 1 if none)"""
        ny, nx = self.shape or (0, 0)
        return Grid(nx, ny, self.float_header('CELLSIDE', 1.0),
                    self.float_header('XORIGIN'),
                    self.float_header('YORIGIN'),
                    self.float_header('ROTATION'))




def read_result(path: Union[str, Path]) -> GridFile:
    """Every record of a .grid or .gridb file"""
    out = GridFile(Path(path))
    for key, val in records(str(path)):
        if key == 'TIME' and not isinstance(val, str):
            out.steps.append(Step(float(np.ravel(val)[0])))
        else:
            (out.steps[-1].values if out.steps else out.header)[key] = \
                _image(val)
    return out


def node_xy(res: GridFile, ny: int, nx: int) -> Tuple[np.ndarray, np.ndarray]:
    """World x, y of every node, as images (ny, nx)"""
    iy, ix = np.mgrid[0:ny, 0:nx].astype(float)
    return res.grid.to_world(ix, iy)


# ---------------------------------------------------------------- wells

@dataclass
class WellData:
    fields: List[str]        # column names: well x y step time z maps...
    wells: List[np.ndarray]  # one array (rows x fields) per well

    @property
    def maps(self) -> List[str]:
        return self.fields[self.fields.index('z') + 1:] \
            if 'z' in self.fields else self.fields


def read_xyz(path: Union[str, Path]) -> WellData:
    """The table of the wells tool: a '#' line naming the columns, then
    one well after the other, a row per step"""
    fields: List[str] = []
    rows: List[List[float]] = []
    with open(path, 'r', encoding='utf-8', errors='replace') as f:
        for line in f:
            s = line.strip()
            if s.startswith('#'):
                fields = fields or s[1:].split()
                continue
            try:
                nums = [float(w) for w in s.split()]
            except ValueError:
                continue
            if nums:
                rows.append(nums)
    n = len(fields)
    a = np.array([r for r in rows if len(r) == n]) if n else np.zeros((0, 0))
    if not len(a):
        return WellData(fields, [])
    cuts = np.flatnonzero(np.diff(a[:, 0])) + 1
    return WellData(fields, np.split(a, cuts))
