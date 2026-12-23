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
"""Checkpoints ([checkpoint]) and restarts (python -m sedarch --restart
file.ckpt run.toml).

A checkpoint holds the full state of a run at the end of a step: the
sediment columns, the surface, the maps, the state of every process
(channel paths and held loads, fault slip and linked traces, salt
thickness, horizons, facies codes, budgets), with the length and a hash of
the result file as written so far. A restart reads the run file again,
builds the set-up as before, checks that the run file is the one that wrote
the checkpoint (only [time] step_count, [checkpoint] and output may change)
and that the result file still starts with the bytes the checkpoint saw,
cuts the result file back to them and runs on from the next step. The
result is the same, byte for byte, as that of the run without a stop.

File: 8 bytes "SEDARCKP", then little-endian: version (u32, 4), run
fingerprint (u64), steps done (i32), time at the end of the step (f32, ka),
result bytes at the checkpoint (u64) and their hash (u64), state bytes (u64)
and their hash (u64); then the state. Hashes are BLAKE2b of 8 bytes. The
state is a pickle of the run objects, read back only with sedarch, numpy
and plain Python types.
"""

from __future__ import annotations

import hashlib
import io
import os
import dataclasses
import pickle
import struct
from dataclasses import dataclass

MAGIC = b'SEDARCKP'
# 2: curves as Curve objects, the result file as a writer; 3: the sediment
# layers as Strata (core/strata.py); 4: the run loop of stage 7 (time from
# the step number, sub-steps, the balance of each process: model/loop.py)
VERSION = 4
_HEAD = struct.Struct('<8sIQifQQQQ')  # 60 bytes


class CheckpointError(Exception):
    pass


@dataclass
class CheckpointHeader:
    fingerprint: int = 0  # hash of the run file (config.run_fingerprint)
    step: int = 0  # steps done
    time: float = 0.0  # time at the end of the step (ka)
    result_size: int = 0  # bytes of the result file at the checkpoint
    result_hash: int = 0  # their hash


def _new_hash():
    return hashlib.blake2b(digest_size=8)


def hash_bytes(data) -> int:
    h = _new_hash()
    h.update(data)
    return int.from_bytes(h.digest(), 'little')


def hash_file(path: str, n: int):
    """Hash of the first n bytes of file path; None if it is shorter or
    cannot be read"""
    h = _new_hash()
    try:
        with open(path, 'rb') as f:
            left = n
            while left > 0:
                b = f.read(min(left, 1 << 22))
                if not b:
                    return None
                h.update(b)
                left -= len(b)
    except OSError:
        return None
    return int.from_bytes(h.digest(), 'little')


def write_checkpoint(path: str, h: CheckpointHeader, state: bytes):
    """Write header and state to path (by way of a temporary file). Raises
    CheckpointError."""
    tmp = path + '.tmp'
    head = _HEAD.pack(MAGIC, VERSION, h.fingerprint, h.step, h.time,
                      h.result_size, h.result_hash, len(state),
                      hash_bytes(state))
    try:
        with open(tmp, 'wb') as f:
            f.write(head)
            f.write(state)
    except OSError:
        raise CheckpointError(f"cannot write '{tmp}'")
    try:
        os.replace(tmp, path)
    except OSError as e:
        raise CheckpointError(f"cannot rename '{tmp}' to '{path}': "
                              f'{e.strerror}')


def read_checkpoint(path: str):
    """Header and state of a checkpoint file. Raises CheckpointError."""
    try:
        with open(path, 'rb') as f:
            data = f.read()
    except OSError:
        raise CheckpointError(f"checkpoint '{path}' not found")
    if data[:len(MAGIC)] != MAGIC:
        raise CheckpointError(f"'{path}' is not a SedArch checkpoint")
    if len(data) >= 12:
        version = struct.unpack_from('<I', data, 8)[0]
        if version != VERSION:
            raise CheckpointError(
                f"checkpoint '{path}' is of version {version}; this program "
                f'reads version {VERSION} only (the run loop changed in '
                'stage 7): run again from the start, or with the program '
                'that wrote it')
    damaged = f"checkpoint '{path}' is damaged (incomplete or changed)"
    if len(data) < _HEAD.size:
        raise CheckpointError(damaged)
    (_, _, fp, step, time, rsize, rhash, ssize,
     shash) = _HEAD.unpack_from(data)
    state = memoryview(data)[_HEAD.size:]
    if len(state) != ssize or hash_bytes(state) != shash:
        raise CheckpointError(damaged)
    return CheckpointHeader(fp, step, time, rsize, rhash), bytes(state)


# The state

class _Pickler(pickle.Pickler):
    """Streams the run writes to (the log) are not saved: they are the ones
    of the restart"""

    def __init__(self, f, keep):
        super().__init__(f, protocol=5)
        self.keep = keep

    def persistent_id(self, obj):
        return self.keep.get(id(obj))


_SAFE_BUILTINS = {'complex', 'set', 'frozenset', 'slice', 'range',
                  'bytearray', 'getattr', 'object', 'list', 'dict', 'tuple',
                  'int', 'float', 'bool', 'str', 'bytes'}


class _Unpickler(pickle.Unpickler):
    """Reads back only the objects of a run: sedarch classes, numpy arrays
    and plain Python values"""

    def __init__(self, f, keep):
        super().__init__(f)
        self.keep = keep

    def persistent_load(self, pid):
        if pid not in self.keep:
            raise pickle.UnpicklingError(f'unknown stream {pid!r}')
        return self.keep[pid]

    def find_class(self, module, name):
        top = module.split('.', 1)[0]
        if top in ('sedarch', 'numpy', 'collections', 'copyreg') or (
                module == 'builtins' and name in _SAFE_BUILTINS):
            return super().find_class(module, name)
        raise pickle.UnpicklingError(f'{module}.{name} is not part of a run')


def dump_state(objects: dict, streams: dict) -> bytes:
    """objects: name -> object of the run; streams: name -> stream, saved by
    name only"""
    f = io.BytesIO()
    _Pickler(f, {id(s): n for n, s in streams.items()}).dump(objects)
    return f.getvalue()


def _fill_new_fields(obj, seen):
    """Give the dataclass objects read from an older checkpoint the default
    of every field added since (new options stay off)"""
    if id(obj) in seen:
        return
    seen.add(id(obj))
    if dataclasses.is_dataclass(obj) and not isinstance(obj, type):
        for f in dataclasses.fields(obj):
            if not hasattr(obj, f.name):
                if f.default is not dataclasses.MISSING:
                    setattr(obj, f.name, f.default)
                elif f.default_factory is not dataclasses.MISSING:
                    setattr(obj, f.name, f.default_factory())
            else:
                _fill_new_fields(getattr(obj, f.name), seen)
    elif isinstance(obj, dict):
        for v in obj.values():
            _fill_new_fields(v, seen)
    elif isinstance(obj, (list, tuple)):
        for v in obj:
            _fill_new_fields(v, seen)


def load_state(data: bytes, streams: dict) -> dict:
    """The objects saved by dump_state. Raises CheckpointError."""
    try:
        objects = _Unpickler(io.BytesIO(data), streams).load()
        _fill_new_fields(objects, set())
        return objects
    except CheckpointError:
        raise
    except Exception as e:  # noqa: BLE001 (any damage of the state)
        raise CheckpointError(f'the state cannot be read ({e})')
