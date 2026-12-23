"""Command line of the tools: sedarchpostpro <tool> [arguments]"""
from __future__ import annotations

import argparse
import importlib
import sys

from .. import __version__
from ..core.result import ToolError

NAMES = ('avgmaps', 'crop', 'fitdepth', 'gpmexport', 'mcstats',
         'modelexport', 'regrid', 'rockprops', 'sedfault', 'structure',
         'wells', 'wheeler')


def tool(name):
    return importlib.import_module(f'{__package__}.{name}')


def parser():
    p = argparse.ArgumentParser(
        prog='sedarchpostpro',
        description='Post-processing tools for SedArch results',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="'sedarchpostpro <tool> --help' describes a tool")
    p.add_argument('--version', action='version',
                   version=f'SedArchPostPro {__version__}')
    sub = p.add_subparsers(dest='tool', metavar='<tool>', title='tools')
    for name in NAMES:
        mod = tool(name)
        doc = (mod.__doc__ or '').strip()
        example = getattr(mod, 'EXAMPLE', '')
        sp = sub.add_parser(name, help=mod.SUMMARY, description=doc,
                            epilog=example,
                            formatter_class=argparse.RawDescriptionHelpFormatter)
        mod.arguments(sp)
    return p


def main(argv=None) -> int:
    argv = sys.argv[1:] if argv is None else list(argv)
    p = parser()
    if not argv:
        p.print_help()
        return 2
    try:
        args = p.parse_args(argv)
    except SystemExit as e:
        return e.code if isinstance(e.code, int) else 2
    if args.tool is None:
        p.print_help()
        return 2
    try:
        tool(args.tool).run(args)
    except ToolError as e:
        sys.stdout.flush()
        print(f'{args.tool} error: {e}', file=sys.stderr)
        return 1
    except KeyboardInterrupt:
        return 130
    finally:
        sys.stdout.flush()
    return 0
