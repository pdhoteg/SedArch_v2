# SedArch - stratigraphic forward modelling
# Copyright (C) 2026 Prashant Dhote (pdhoteg@gmail.com)
#
# This program is free software: you can redistribute it and/or modify it
# under the terms of the GNU General Public License as published by the Free
# Software Foundation, either version 3 of the License, or (at your option)
# any later version. This program is distributed in the hope that it will be
# useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General
# Public License for more details. You should have received a copy of the
# GNU General Public License along with this program (the LICENSE file);
# if not, see <https://www.gnu.org/licenses/>.
"""Compilation of the loop kernels.

`njit` compiles a function with numba when numba is installed; without it
the function runs as plain Python (slower, same results). Kernels written
for it keep every float in the engine's type: numerics.REAL(...) around
literals and integers, as numba turns int * float32 into float64.

Numba keeps the compiled code on disk. By itself it compiles a function again
only when the file of that function changes, not when a function or constant
it takes from another file does. Here it does so when any source file of
sedarch changes. Single and double precision have files of their own.

Numba's files are also not safe when two runs compile at the same time: they
share an index, and one run can take the code of the other. Here every set of
argument types has a file of its own, whose name holds the types and the
state of the source, and which appears on disk only when it is complete.
"""

from __future__ import annotations

import glob
import hashlib
import os
import pickle
import tempfile
from pathlib import Path

try:
    import numba as _numba
except ImportError:  # pragma: no cover
    _numba = None

HAVE_NUMBA = _numba is not None


def _sources():
    """Hash of every source file of sedarch"""
    h = hashlib.sha256()
    root = Path(__file__).parent
    for p in sorted(root.rglob('*.py')):
        text = p.read_bytes()
        h.update(f'{p.relative_to(root).as_posix()} {len(text)} '.encode())
        h.update(text)
    return h.hexdigest()


if HAVE_NUMBA:
    from .numerics import SINGLE as _SINGLE

    _SOURCES = _sources()


def _digest(x):
    return hashlib.sha256(repr(x).encode()).hexdigest()[:20]


class _CodeFiles:
    """The compiled code of one function on disk, one file for each set of
    argument types. Numba calls load, save and flush."""

    def __init__(self, folder, name, stamp):
        self.folder = folder
        self.name = name
        self.stamp = (_numba.__version__, stamp)

    def _path(self, key):
        return os.path.join(self.folder, f'{self.name}.{_digest(key)}.'
                                         f'{_digest(self.stamp)}.nbc')

    def load(self, key):
        """The code for key, None if there is none that can be used"""
        try:
            with open(self._path(key), 'rb') as f:
                stamp, held, code = pickle.load(f)
            if stamp == self.stamp and held == key:
                return pickle.loads(code)
        except Exception:  # No file, or a damaged one: compile again
            pass
        return None

    def save(self, key, data):
        path = self._path(key)
        code = pickle.dumps((self.stamp, key, pickle.dumps(data, -1)), -1)
        part = None
        try:
            fd, part = tempfile.mkstemp('.tmp', self.name + '.', self.folder)
            with os.fdopen(fd, 'wb') as f:
                f.write(code)
            os.replace(part, path)
        except OSError:  # Folder not writable or disk full: not kept
            if part is not None:
                _remove(part)
            return
        # Code of an earlier state of the source
        for p in glob.glob(glob.escape(os.path.join(
                self.folder, f'{self.name}.{_digest(key)}.')) + '*.nbc'):
            if p != path:
                _remove(p)

    def flush(self):
        for p in glob.glob(glob.escape(os.path.join(
                self.folder, self.name + '.')) + '*.nbc'):
            _remove(p)


def _remove(path):
    try:
        os.remove(path)
    except OSError:
        pass


def njit(fn=None, *, parallel=False, fastmath=False):
    """fn compiled (kept on disk); with options: njit(parallel=True)(fn).
    parallel: prange runs on several threads; fastmath: sums may be
    reordered (only for numbers that are checked, not written)"""
    if fn is None:
        return lambda f: njit(f, parallel=parallel, fastmath=fastmath)
    if _numba is None:
        return fn
    opts = {'parallel': True} if parallel else {}
    if fastmath:
        opts['fastmath'] = True
    try:
        compiled = _numba.njit(cache=True, **opts)(fn)
    except RuntimeError:  # No folder that can be written: nothing is kept
        return _numba.njit(**opts)(fn)
    cache = getattr(compiled, '_cache', None)
    if cache is None:  # NUMBA_DISABLE_JIT: plain Python
        return compiled
    cache._cache_file = _CodeFiles(
        cache.cache_path,
        cache._impl.filename_base + ('.32' if _SINGLE else ''),
        (cache._impl.locator.get_source_stamp(), _SOURCES))
    return compiled
