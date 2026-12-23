"""Parameter files of the tools (TOML).

A parameter file is a TOML table. `include = "other.toml"` (or a list of
names) adds the keys of other files that the file does not set itself.
Relative paths inside a file (includes, maps) are taken from the folder
the tool runs in, then from the folder of the parameter file.
"""
from __future__ import annotations

import os

try:
    import tomllib
except ImportError:  # Python < 3.11
    import tomli as tomllib

import numpy as np

from .gridfile import read_map
from .result import ToolError


class Params:
    """The keys of a parameter file, read with checks"""

    def __init__(self, path):
        self.path = str(path)
        if not self.path.lower().endswith('.toml'):
            raise ToolError(f"parameter file '{path}' is not a .toml file")
        self.folder = os.path.dirname(os.path.abspath(self.path))
        self.data = self._load(self.path, set())
        self.used = set()

    def _load(self, path, seen):
        if not os.path.isfile(path):
            raise ToolError(f"parameter file not found: '{path}'")
        real = os.path.realpath(path)
        if real in seen:
            raise ToolError(f"'{path}' includes itself")
        try:
            with open(path, 'rb') as f:
                data = tomllib.load(f)
        except tomllib.TOMLDecodeError as e:
            raise ToolError(f"{path}: {e}")
        inc = data.pop('include', [])
        for name in [inc] if isinstance(inc, str) else inc:
            if not isinstance(name, str):
                raise ToolError(f'{path}: include must list file names')
            for k, v in self._load(self.locate(name, path),
                                   seen | {real}).items():
                data.setdefault(k, v)
        return data

    def locate(self, name, near=None):
        """A file named in the parameters"""
        if os.path.isabs(name) or os.path.exists(name):
            return name
        folder = os.path.dirname(os.path.abspath(near or self.path))
        alt = os.path.join(folder, name)
        return alt if os.path.exists(alt) else name

    def where(self, key):
        return f"{self.path}: {key}"

    # ------------------------------------------------------------ values
    def has(self, key) -> bool:
        return key in self.data

    def number(self, key, default=None, minimum=None):
        self.used.add(key)
        v = self.data.get(key, default)
        if v is None:
            raise ToolError(f'{self.where(key)} is required')
        if isinstance(v, bool) or not isinstance(v, (int, float)):
            raise ToolError(f'{self.where(key)} must be a number')
        if minimum is not None and v < minimum:
            raise ToolError(f'{self.where(key)} must be at least {minimum}')
        return float(v)

    def integer(self, key, default=None, minimum=None) -> int:
        v = self.number(key, default, minimum)
        if v != int(v):
            raise ToolError(f'{self.where(key)} must be a whole number')
        return int(v)

    def flag(self, key, default=False) -> bool:
        self.used.add(key)
        v = self.data.get(key, default)
        if isinstance(v, bool):
            return v
        if isinstance(v, (int, float)) and v in (0, 1):
            return bool(v)
        raise ToolError(f'{self.where(key)} must be true or false')

    def text(self, key, default=None, choices=None) -> str:
        self.used.add(key)
        v = self.data.get(key, default)
        if not isinstance(v, str):
            raise ToolError(f'{self.where(key)} must be a string' if key in
                            self.data else f'{self.where(key)} is required')
        if choices and v.lower() not in choices:
            raise ToolError(f'{self.where(key)} must be one of: ' +
                            ', '.join(choices))
        return v.lower() if choices else v

    def points(self, key):
        """An array of [x, y] pairs, (n, 2)"""
        self.used.add(key)
        v = self.data.get(key)
        if v is None:
            raise ToolError(f'{self.where(key)} is required')
        try:
            a = np.array(v, float)
        except (TypeError, ValueError):
            a = None
        if a is None or a.ndim != 2 or a.shape[1] != 2 or len(a) == 0:
            raise ToolError(f'{self.where(key)} must be a list of [x, y] '
                            'pairs, e.g. [[1000, 2000], [3000, 2500]]')
        return a

    def grid(self, key, nx, ny):
        """A map (nx, ny): a .grid/.gridb file name or
        { values = [[...], ...] }, rows from south to north"""
        self.used.add(key)
        v = self.data.get(key)
        if isinstance(v, str):
            if not v.lower().endswith(('.grid', '.gridb')):
                raise ToolError(f'{self.where(key)}: maps are .grid or '
                                '.gridb files')
            return read_map(self.locate(v), nx, ny)
        if isinstance(v, dict) and set(v) == {'values'}:
            try:
                a = np.array(v['values'], float).T
            except (TypeError, ValueError):
                a = None
            if a is None or a.shape != (nx, ny):
                raise ToolError(f'{self.where(key)}: values must be {ny} rows '
                                f'of {nx} numbers')
            return a
        raise ToolError(f'{self.where(key)} must be a .grid file name or '
                        '{ values = [[...], ...] }')

    def tables(self, key):
        """An array of tables ([[key]] blocks)"""
        self.used.add(key)
        v = self.data.get(key)
        if not isinstance(v, list) or not v or \
                not all(isinstance(t, dict) for t in v):
            raise ToolError(f'{self.where(key)}: give one [[{key}]] table or '
                            'more')
        return v

    def check_unknown(self, known=()) -> None:
        extra = sorted(set(self.data) - self.used - set(known))
        if extra:
            raise ToolError(f"{self.path}: unknown key '{extra[0]}'")
