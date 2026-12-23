"""verify: run every tool on the sample inputs (input/) and compare the
results byte for byte with the reference outputs (output/).

    python -m sedarchpostpro.verify [--update] [work_dir]

The sample inputs are the seven example models (see input/readme.txt); every
tool runs on each of them, mcstats on the two runs of the dispersion model,
wheeler and sedfault on the relay ramp rift model too and structure on the
thrust stack model (their tables are compared, not their figures). The tools run from the folder that holds the
sedarchpostpro package, as in the examples of input/readme.txt; results go
to work_dir (default: a temporary folder). Exit code 0 when every result is
identical. --update copies the results into output/ as the new references.
"""
from __future__ import annotations

import contextlib
import filecmp
import io
import os
import shutil
import sys
import tempfile

from .tools.cli import main as run_tool

PKG = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(PKG)
I = 'sedarchpostpro/input'

# sample model: nodes in x and y, time steps, sediment types
MODELS = [
    ('aggradation', 10, 10, 11, 3),
    ('atoll', 61, 41, 31, 4),
    ('carbonate_mound', 61, 41, 21, 3),
    ('dispersion', 61, 41, 101, 4),
    ('turbidite_fan', 61, 41, 41, 4),
    ('vertical_tectonics', 61, 41, 101, 3),
    ('fluvial_channels', 160, 100, 48, 4),
]


def commands(w):
    """(tool arguments, output files compared with output/)"""
    o = lambda n: os.path.join(w, n)  # noqa: E731
    cmds = []
    for m, nx, ny, nt, nsed in MODELS:
        inp = f'{I}/{m}.gridb'
        rp = f'{I}/rockprops_parm.toml' if nsed == 4 else \
            f'{I}/rockprops_3sed_parm.toml'
        crop = [str(v) for v in (nx // 6, nx // 2, ny // 4, 3 * ny // 4)]
        avg = [str(max(1, nt // 5)), str(max(1, 4 * nt // 5))]
        cmds += [
            (['crop', inp, o(f'{m}_crop.gridb')] + crop, [f'{m}_crop.gridb']),
            (['avgmaps', inp, o(f'{m}_avgmaps.gridb')] + avg,
             [f'{m}_avgmaps.gridb']),
            (['rockprops', inp, rp, o(f'{m}_rockprops.gridb')],
             [f'{m}_rockprops.gridb']),
            (['fitdepth', inp, f'{I}/{m}_fitdepth_parm.toml',
              o(f'{m}_fitdepth.gridb')], [f'{m}_fitdepth.gridb']),
            (['wells', o(f'{m}_fitdepth.gridb'), f'{I}/{m}_wells_parm.toml',
              o(f'{m}_wells.xyz')], [f'{m}_wells.xyz']),
            (['regrid', inp, f'{I}/regrid_parm.toml', o(f'{m}_regrid.gslib')],
             [f'{m}_regrid.gslib']),
            (['modelexport', o(f'{m}_rockprops.gridb'),
              o(f'{m}_modelexport.vts'), o(f'{m}_modelexport.nc')],
             [f'{m}_modelexport.vts', f'{m}_modelexport.nc']),
            (['gpmexport', inp, o(f'{m}_gpmexport.hdf5')],
             [f'{m}_gpmexport.hdf5']),
        ]
    for m in [mm[0] for mm in MODELS] + ['relay_ramp_rift']:
        cmds.append((['wheeler', f'{I}/{m}.gridb', o(f'{m}_wheeler'),
                      '--no-figure'],
                     [f'{m}_wheeler_tracts.csv', f'{m}_wheeler_cells.csv']))
    cmds.append((['sedfault', f'{I}/relay_ramp_rift.gridb',
                  f'{I}/relay_ramp_rift_faults.txt', o('relay_ramp_rift_sedfault'),
                  '--no-figure'],
                 ['relay_ramp_rift_sedfault_summary.csv',
                  'relay_ramp_rift_sedfault_profiles.csv']))
    cmds.append((['structure', f'{I}/thrust_stack.gridb',
                  o('thrust_stack_structure'), '--x', '5000', '10000',
                  '--no-figure'],
                 ['thrust_stack_structure_horizons.csv',
                  'thrust_stack_structure_row.csv',
                  'thrust_stack_structure_throw.csv']))
    cmds.append((['mcstats', o('dispersion_mcstats.gridb'),
                  f'{I}/dispersion.gridb', f'{I}/dispersion_run2.gridb'],
                 ['dispersion_mcstats.gridb']))
    return cmds


def main(argv=None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    update = '--update' in argv
    argv = [a for a in argv if a != '--update']
    work = os.path.abspath(argv[0]) if argv else \
        tempfile.mkdtemp(prefix='sedarchpostpro_verify_')
    os.makedirs(work, exist_ok=True)
    stale = os.path.join(work, 'dispersion_mcstats.gridb')
    if os.path.exists(stale):  # mcstats adds to an existing file
        os.remove(stale)
    ref = os.path.join(PKG, 'output')
    os.environ['SOURCE_DATE_EPOCH'] = '0'  # fixed date in the GPM HISTORY
    cwd = os.getcwd()
    os.chdir(ROOT)
    nsame = ntotal = 0
    try:
        for args, outs in commands(work):
            log = io.StringIO()
            with contextlib.redirect_stdout(log), \
                    contextlib.redirect_stderr(log):
                rc = run_tool(args)
            for name in outs:
                ntotal += 1
                got = os.path.join(work, name)
                if rc != 0 or not os.path.exists(got):
                    status = f'FAILED (exit code {rc})'
                elif update:
                    os.makedirs(ref, exist_ok=True)
                    shutil.copyfile(got, os.path.join(ref, name))
                    status = 'written to output/'
                    nsame += 1
                elif not os.path.exists(os.path.join(ref, name)):
                    status = 'MISSING in output/'
                elif filecmp.cmp(got, os.path.join(ref, name), shallow=False):
                    status = 'identical'
                    nsame += 1
                else:
                    status = 'DIFFERENT'
                print(f'{args[0]:12s} {name:40s} {status}', flush=True)
    finally:
        os.chdir(cwd)
    what = 'written to output/' if update else 'identical to output/'
    print(f'\n{nsame} of {ntotal} results {what} (results in {work})')
    if not argv and nsame == ntotal:
        shutil.rmtree(work, ignore_errors=True)
    return 0 if nsame == ntotal else 1


if __name__ == '__main__':
    sys.exit(main())
