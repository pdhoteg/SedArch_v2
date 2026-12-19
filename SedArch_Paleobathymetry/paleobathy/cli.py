"""Command line: ``python -m paleobathy [setup.toml] [--app] [-o folder]``."""

from __future__ import annotations

import argparse
from pathlib import Path


def main(argv=None) -> int:
    p = argparse.ArgumentParser(
        prog="paleobathy",
        description="Restore horizons to paleo water depth: maps, SedArch_v1 start "
                    "surfaces, report, and a GUI.")
    p.add_argument("setup", type=Path, nargs="?",
                   help="setup TOML (optional with --app: the GUI opens on a blank setup)")
    p.add_argument("-o", "--output", type=Path, help="output folder")
    p.add_argument("--app", action="store_true", help="open the GUI in the browser")
    p.add_argument("--fit-compaction", action="store_true",
                   help="the argument is a depth-porosity file: fit compaction trends")
    p.add_argument("--port", type=int, default=8765, help="GUI port (default 8765)")
    p.add_argument("--no-browser", action="store_true", help="do not open a browser")
    a = p.parse_args(argv)

    from . import core as pb
    if a.setup is None:
        if not a.app:
            p.error("give a setup file, or --app to open the GUI")
        from .app import serve
        serve(None, a.port, not a.no_browser)
        return 0
    if a.fit_compaction:
        fits = pb.fit_compaction(*pb.read_porosity_data(a.setup))
        e, l, t = fits["exponential"], fits["linear"], fits["two_term"]
        print(f"exponential  phi = {e['phi0']:.3f} exp(-z / {e['c']:.0f})   R2 {e['r2']:.3f}")
        print(f"linear       phi = {l['phi0']:.3f} - z / {l['c']:.0f}   R2 {l['r2']:.3f}")
        print(f"two-term     phi = {t['phi1']:.3f} exp(-z / {t['c1']:.0f}) + "
              f"{t['phi2']:.3f} exp(-z / {t['c2']:.0f})   R2 {t['r2']:.3f}")
        print(f"\nAs a lithology:  surface_porosity = {e['phi0']:.3f}, "
              f"decay_length = {e['c']:.0f}")
        return 0
    if a.app:
        from .app import serve
        serve(a.setup, a.port, not a.no_browser)
        return 0
    setup = pb.load_setup(a.setup)
    for path in pb.write(pb.compute(setup), a.output):
        print(f"Wrote {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
