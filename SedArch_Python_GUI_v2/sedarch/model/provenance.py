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
"""Provenance tracking ([provenance]): sediment tagged by where it came from.

Every place sediment enters the model is a source with a name: the basement
(and what is eroded from it), each channel source, each growth group, the
pelagic rain and each bedrock unit with its own fractions. Sources with the
same name are one source. Each grain class is carried as one copy per source
(SedColumn groups: type k g + t is class k from source t), so a source's
sediment keeps its name through every process; the copies of a class move
together and are split in proportion. The result keeps the classes (SED1,
... summed over the sources) and adds, with every step, PROV_<NAME>: the part
of the top layer that came from each source.

setup_provenance (after the run file is read, before the columns are made)
names the sources; expand_provenance turns every per-sediment setting into
per-copy settings (values repeated, sediment numbers to all copies, source
compositions into their own copy).
"""

from __future__ import annotations

import numpy as np

from ..core.sediment_column import SedColumn
from ..errors import InputError
from ..io.numbers import format_g
from ..numerics import REAL
from ..processes.pelagic import pelagic_on

_NAME_MSG = "' is not a name (letters, digits and _, at most 24)"


def _valid_name(s: str) -> bool:
    if not s or len(s) > 24:
        return False
    return all((c.isascii() and c.isalnum()) or c == '_' for c in s)


def _names_of(given, n, default, numbered, what):
    """Names of n things from a list of none (default name, numbered when
    numbered), one (for all) or n"""
    if len(given) > 1 and len(given) != n:
        thing = {'channel': 'channel source',
                 'growth': '[[growth]] group'}.get(what, '[[bedrock_unit]]')
        raise InputError(f'[provenance] {what} needs one name, or one per '
                         f'{thing} ({n})')
    out = []
    for i in range(n):
        if not given:
            out.append(f'{default}{i + 1}' if numbered else default)
        else:
            out.append(given[0] if len(given) == 1 else given[i])
    for s in out:
        if not _valid_name(s):
            raise InputError(f"[provenance] {what}: '{s}{_NAME_MSG}")
    return out


def _source_index(sources, s) -> int:
    if s in sources:
        return sources.index(s)
    sources.append(s)
    return len(sources) - 1


def _repeat(v, nclass, g, what):
    """Values per class to values per copy (repeated); empty and one value
    stay"""
    v = np.asarray(v, REAL)
    if v.size <= 1:
        return v
    if v.size != nclass:
        raise InputError(f'{what} needs one value per sediment ({nclass})')
    out = np.zeros(nclass * g, REAL)
    for k in range(nclass):
        for t in range(g):
            out[k * g + t] = v[k]
    return out


def _all_copies(ids, nclass, g, what):
    """Sediment numbers (from 1) to the numbers of all their copies"""
    ids = np.asarray(ids, REAL)
    out = np.zeros(ids.size * g, REAL)
    for i in range(ids.size):
        k = int(ids[i]) - 1
        if ids[i] != REAL(int(ids[i])) or k < 0 or k >= nclass:
            raise InputError(f'{what} must list sediment numbers 1 to '
                             f'{nclass}')
        for t in range(g):
            out[i * g + t] = REAL(k * g + t + 1)
    return out


def into_source(fracs, source, g):
    """Values per grain class (fractions) spread over copies: copy t of
    class k gets fracs[k] for t == source, 0 for other copies"""
    fracs = np.asarray(fracs, REAL)
    out = np.zeros(fracs.size * g, REAL)
    for k in range(fracs.size):
        out[k * g + source] = fracs[k]
    return out


def source_keyword(name: str) -> str:
    """Keyword of the map of a source: PROV_ and the name in capitals"""
    return 'PROV_' + ''.join(c.upper() if c.isascii() else c for c in name)


def setup_provenance(cfg, nclass, log):
    """Name the sources (cfg.provenance.sources) of a run with nclass grain
    classes. Raises InputError."""
    p = cfg.provenance
    p.sources = []
    p.nclass = nclass
    if cfg.continue_from:
        raise InputError('[provenance] cannot be used with continue_from '
                         '(the result keeps no sources)')
    if not _valid_name(p.basement):
        raise InputError(f"[provenance] basement: '{p.basement}{_NAME_MSG}")
    _source_index(p.sources, p.basement)

    nsrc = sum(g.sources.shape[1] for g in cfg.channels
               if g.sources.ndim == 2)
    names = _names_of(p.channel, nsrc, 'channel', True, 'channel')
    p.channel_source = [_source_index(p.sources, s) for s in names]

    names = _names_of(p.growth, len(cfg.growth), 'growth', False, 'growth')
    p.growth_source = [_source_index(p.sources, s) for s in names]

    if not _valid_name(p.pelagic):
        raise InputError(f"[provenance] pelagic: '{p.pelagic}{_NAME_MSG}")
    p.pelagic_source = _source_index(p.sources, p.pelagic) \
        if pelagic_on(cfg.pelagic) else 0

    units = cfg.bedrock
    names = _names_of(p.bedrock_unit, len(units), p.basement, False,
                      'bedrock_unit')
    p.unit_source = []
    for u, name in enumerate(names):
        own = u < len(units) and units[u].fractions.size > 0
        if name != p.basement and not own:
            raise InputError(f"[provenance] bedrock_unit {u + 1} ('{name}') "
                             'needs its own fractions in [[bedrock_unit]]')
        p.unit_source.append(_source_index(p.sources, name))
    for i in range(len(p.sources)):
        for j in range(i):
            if source_keyword(p.sources[i]) == source_keyword(p.sources[j]):
                raise InputError(f"[provenance] sources '{p.sources[j]}' and "
                                 f"'{p.sources[i]}' differ only in capitals")
    print(f'Provenance: {len(p.sources)} source(s): ' + ' '.join(p.sources),
          file=log)
    if len(p.sources) < 2:
        print('WARNING: [provenance] with a single source tells nothing',
              file=log)


def expand_provenance(cfg, diameters):
    """Turn the per-sediment settings of a run into per-copy settings (once,
    after the result header is written with the class diameters). Returns
    the diameters of the copies. Raises InputError."""
    p = cfg.provenance
    nclass = p.nclass
    g = len(p.sources)
    p.diameters = np.array(diameters[:nclass], REAL)
    diam = _repeat(p.diameters, nclass, g, '[sediments] diameters')
    if nclass == 1:  # _repeat leaves one value
        diam = np.full(g, p.diameters[0], REAL)

    # Channel sources: each source's sediment into its own copy
    isrc = 0
    for grp in cfg.channels:
        tab = grp.sources
        if tab.ndim != 2 or tab.shape[1] == 0:
            continue
        nrows, ncols = tab.shape
        out = np.zeros((3 + nclass * g, ncols), REAL)
        for j in range(ncols):
            for r in range(min(3, nrows)):
                out[r, j] = tab[r, j]
            t = p.channel_source[isrc]
            for k in range(nclass):
                if 3 + k >= nrows:
                    break
                out[3 + k * g + t, j] = tab[3 + k, j]
            isrc += 1
        grp.sources = out

    # Growth: the copy of its source
    for i, grp in enumerate(cfg.growth):
        k = int(REAL(grp.sed_id) + REAL(0.5)) - 1
        if k < 0 or k >= nclass:
            raise InputError(f'[[growth]] group {i + 1}: sed_id '
                             f'({format_g(grp.sed_id)}) must be a sediment, '
                             f'1 to {nclass}')
        grp.sed_id = REAL(k * g + p.growth_source[i] + 1)

    # Pelagic rain: its own copy; the carbonate of every source dissolves
    pe = cfg.pelagic
    for key in ('composition', 'hemipelagic_composition'):
        v = getattr(pe, key)
        if v.size:
            if v.size != nclass:
                raise InputError('[pelagic] composition needs one value per '
                                 f'sediment ({nclass})')
            setattr(pe, key, into_source(v, p.pelagic_source, g))
    pe.carbonate = _all_copies(pe.carbonate, nclass, g, '[pelagic] carbonate')
    cfg.karst.soluble = _all_copies(cfg.karst.soluble, nclass, g,
                                    '[karst] soluble')

    # Cementation: each copy into the same copy of its cemented class
    ce = cfg.cementation
    if ce.from_.size != ce.to.size:
        raise InputError('[cementation] needs one to for each from')
    fr = np.zeros(ce.from_.size * g, REAL)
    to = np.zeros(ce.to.size * g, REAL)
    for i in range(ce.from_.size):
        a = int(ce.from_[i]) - 1
        b = int(ce.to[i]) - 1
        if a < 0 or a >= nclass or b < 0 or b >= nclass:
            raise InputError('[cementation] from and to must be sediment '
                             f'numbers 1 to {nclass}')
        for t in range(g):
            fr[i * g + t] = REAL(a * g + t + 1)
            to[i * g + t] = REAL(b * g + t + 1)
    ce.from_ = fr
    ce.to = to

    # Values per sediment
    for obj, key, what in (
            (cfg.compaction, 'porosity', '[compaction] porosity'),
            (cfg.compaction, 'decay', '[compaction] decay_length'),
            (cfg.backstrip, 'grain_density', '[backstrip] grain_density'),
            (cfg.synthetic, 'matrix_velocity',
             '[synthetic] matrix_velocity'),
            (cfg.synthetic, 'grain_density', '[synthetic] grain_density'),
            (cfg.synthetic, 'porosity', '[synthetic] porosity'),
            (cfg.synthetic, 'decay', '[synthetic] decay_length'),
            (cfg.slope_failure, 'critical_angle',
             '[slope_failure] critical_angle'),
            (cfg.tide, 'critical_velocity', '[tide] critical_velocity')):
        setattr(obj, key, _repeat(getattr(obj, key), nclass, g, what))

    # Bedrock units with their own fractions: into the unit's copy
    for u, unit in enumerate(cfg.bedrock):
        f = unit.fractions
        if not f.size:
            continue
        if f.size != nclass:
            raise InputError(f'[[bedrock_unit]] {u + 1}: fractions needs '
                             f'{nclass} values')
        unit.fractions = into_source(f, p.unit_source[u], g)
    return diam


def expand_measures(p, measures):
    """Turn the sediments and sources of measures into copies. Raises
    InputError on an unknown source."""
    g = len(p.sources)
    for m in measures:
        src = [not m.sources] * g
        for s in m.sources:
            if s not in p.sources:
                raise InputError(f"measure '{m.name}': '{s}' is not a source "
                                 'of [provenance]')
            src[p.sources.index(s)] = True
        ids = []
        for k in range(p.nclass):
            if m.sediments and (k + 1) not in m.sediments:
                continue
            for t in range(g):
                if src[t]:
                    ids.append(k * g + t + 1)
        m.sediments = ids or [p.nclass * g + 1]  # none: a number no
        m.sources = []                             # sediment has


def source_fraction(columns, t):
    """Part of the top layer (the topmost with sediment) that came from
    source t, at every node"""
    nx, ny = columns.nx, columns.ny
    g = SedColumn.ngroup
    nclass = SedColumn.num_classes()
    frac = np.zeros((nx, ny), REAL)
    for iy in range(ny):
        for ix in range(nx):
            col = columns(ix, iy)
            for layer in range(len(col.layers) - 1, -1, -1):
                thick = col.thick_at(layer)
                if not thick > 0:
                    continue
                sed = col.layers[layer]
                s = REAL(0.0)
                for k in range(nclass):
                    s = s + sed[k * g + t]
                frac[ix, iy] = s / thick
                break
    return frac


def source_volumes(columns):
    """Volume (thickness summed, m) of each source in the deposit (above the
    basement) of every column"""
    g = SedColumn.ngroup
    nsed = SedColumn.nsed
    v = [0.0] * g
    for iy in range(columns.ny):
        for ix in range(columns.nx):
            col = columns(ix, iy)
            for layer in range(1, len(col.layers)):
                sed = col.layers[layer]
                for is_ in range(nsed):
                    v[is_ % g] += float(sed[is_])
    return v
