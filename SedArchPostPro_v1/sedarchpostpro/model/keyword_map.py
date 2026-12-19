"""
keyword_map.py  –  Which keyword of a keyword file is which, for SedArchPostPro.

A keyword file is text of `KEYWORD = value` records (a `!` starts a
comment); a value may be one number, a quoted text, a row of numbers or a
grid (rows of numbers on the lines after the keyword, south row first).
SedArch's .grid and files of other programs in an unknown keyword format
are all of this kind; they differ in their keywords.

A KeywordMap names the keyword of each role:

  surface      the surface of a time step: one keyword, or a pattern with *
               (SURFACE_* matches SURFACE_P3, SURFACE_6, ...); several
               patterns can be given, separated by commas
  time         starts a time step (none: each surface is one step)
  sealevel     sea level of the step
  sed          prefix of the sediment fractions: SED gives SED1, SED2, ...
  title, diameters, cellside, xorigin, yorigin, rotation   the header
  props        other grids of a step are kept as maps to colour by

scan_keywords() lists the keywords of a file (streaming, so big files are
read quickly), guess_map() finds the roles from the usual names.
"""

from __future__ import annotations

import fnmatch
import re
from dataclasses import dataclass, field, asdict
from pathlib import Path

ROLES = (
    # (attribute, label, kind of value expected)
    ("surface",   "Surface of a time step", "grid"),
    ("time",      "Time (starts a time step)", "number"),
    ("sealevel",  "Sea level", "number"),
    ("sed",       "Sediment fractions (prefix)", "grid"),
    ("title",     "Title", "text"),
    ("diameters", "Sediment diameters", "numbers"),
    ("cellside",  "Cell side", "number"),
    ("xorigin",   "X origin", "number"),
    ("yorigin",   "Y origin", "number"),
    ("rotation",  "Rotation (degrees clockwise)", "number"),
)

# Usual names of each role, in order of preference
CANDIDATES = {
    "surface":   ["BATHYMETRY,SURFACE,SURFACE_*", "TOP", "SURFACE*", "TOPO*",
                  "ELEVATION", "ELEV", "DEPTH", "HORIZON*", "Z"],
    "time":      ["TIME", "AGE", "T", "STEP"],
    "sealevel":  ["SEALEVEL", "SEA_LEVEL", "SL", "EUSTASY"],
    "sed":       ["SED", "FRAC", "FRACTION", "LITH"],
    "title":     ["TITLE", "NAME"],
    "diameters": ["SED_DIAMETERS", "DIAMETERS", "GRAIN_SIZES", "GRAIN*"],
    "cellside":  ["CELLSIDE", "CELLSIZE", "CELL_SIDE", "DX", "SPACING"],
    "xorigin":   ["XORIGIN", "X0", "XORIG", "XLL", "XLLCORNER"],
    "yorigin":   ["YORIGIN", "Y0", "YORIG", "YLL", "YLLCORNER"],
    "rotation":  ["ROTATION", "ROT", "ANGLE"],
}


@dataclass
class KeywordMap:
    surface: str = "BATHYMETRY,SURFACE,SURFACE_*"
    time: str = "TIME"
    sealevel: str = "SEALEVEL"
    sed: str = "SED"
    title: str = "TITLE"
    diameters: str = "SED_DIAMETERS"
    cellside: str = "CELLSIDE"
    xorigin: str = "XORIGIN"
    yorigin: str = "YORIGIN"
    rotation: str = "ROTATION"
    props: bool = True
    _pats: list = field(default=None, repr=False, compare=False)

    # ── matching ──────────────────────────────────────────────────────────
    def is_surface(self, key: str) -> bool:
        if self._pats is None:
            self._pats = [p.strip() for p in self.surface.split(",")
                          if p.strip()]
        if key.endswith("_STDV"):          # standard deviations of a surface
            return False
        return any(fnmatch.fnmatchcase(key, p) for p in self._pats)

    def sed_index(self, key: str) -> int:
        """k (1, 2, ...) of a sediment fraction keyword, else 0."""
        p = self.sed
        if p and key.startswith(p) and key[len(p):].isdigit():
            return int(key[len(p):])
        return 0

    def header_key(self, key: str) -> str:
        """CELLSIDE / XORIGIN / YORIGIN / ROTATION for a header keyword."""
        for role, std in (("cellside", "CELLSIDE"), ("xorigin", "XORIGIN"),
                          ("yorigin", "YORIGIN"), ("rotation", "ROTATION")):
            if getattr(self, role) and key == getattr(self, role):
                return std
        return ""

    # ── settings ──────────────────────────────────────────────────────────
    def to_dict(self) -> dict:
        d = asdict(self)
        d.pop("_pats", None)
        return d

    @classmethod
    def from_dict(cls, d: dict) -> "KeywordMap":
        km = cls()
        for k, v in (d or {}).items():
            if k in km.to_dict():
                setattr(km, k, bool(v) if k == "props" else str(v))
        km._pats = None
        return km


SEDARCH = KeywordMap()


# ── what a file holds ─────────────────────────────────────────────────────────

_KEY_LINE = re.compile(rb'^[ \t]*([A-Za-z_][A-Za-z0-9_#]*)[ \t]*=[ \t]*(.*)$')
_NUM = re.compile(rb'^[ \t]*[-+]?(\d|\.\d)')


@dataclass
class KeyInfo:
    name: str
    count: int = 0
    kind: str = ""          # number, numbers, text, grid, empty
    rows: int = 0           # grid: rows x columns
    cols: int = 0
    example: str = ""


@dataclass
class Scan:
    path: Path
    keys: dict              # name -> KeyInfo, in file order
    complete: bool          # False: only the start of a big file was read

    def names(self, kind: str | None = None) -> list[str]:
        return [k for k, v in self.keys.items()
                if kind is None or v.kind == kind]


def scan_keywords(path, max_bytes: int = 64 << 20) -> Scan:
    """Keywords of a keyword text file (the first max_bytes of it)."""
    path = Path(path)
    keys: dict[str, KeyInfo] = {}
    cur: KeyInfo | None = None
    first = b""
    nrows = ncols = 0
    nread = 0
    complete = True

    def close():
        if cur is None:
            return
        if nrows >= 2 or (nrows == 1 and not first.strip()):
            kind = "grid" if nrows >= 2 else "numbers"
        elif first.startswith(b'"') or (first and not _NUM.match(first)):
            kind = "text"
        elif len(first.split()) > 1:
            kind = "numbers"
        elif first.strip():
            kind = "number"
        else:
            kind = "empty"
        if not cur.kind or cur.kind == "empty":
            cur.kind = kind
            if kind == "grid":
                cur.rows, cur.cols = nrows, ncols
            ex = first.decode("utf-8", "replace").strip()
            cur.example = (f"{nrows} x {ncols} grid" if kind == "grid"
                           else ex[:40])

    with open(path, "rb") as f:
        for line in f:
            nread += len(line)
            if nread > max_bytes:
                complete = False
                break
            line = line.split(b"!", 1)[0]
            m = _KEY_LINE.match(line)
            if m:
                close()
                name = m.group(1).decode("ascii", "replace")
                cur = keys.setdefault(name, KeyInfo(name))
                cur.count += 1
                first = m.group(2).strip()
                nrows = ncols = 0
                continue
            if cur is None or not line.strip():
                continue
            if _NUM.match(line):
                nrows += 1
                ncols = max(ncols, len(line.split()))
                if nrows == 1 and not first:
                    first = line.strip()[:60]
    close()
    return Scan(path, keys, complete)


def is_keyword_text(path, probe: int = 1 << 16) -> bool:
    """True when the start of a file has `KEYWORD = value` lines."""
    try:
        with open(path, "rb") as f:
            head = f.read(probe)
    except OSError:
        return False
    if b"\0" in head:
        return False
    return sum(1 for ln in head.splitlines()[:400]
               if _KEY_LINE.match(ln.split(b"!", 1)[0])) >= 2


def _find(scan: Scan, cands: list[str], kinds: tuple) -> str:
    for c in cands:
        pats = [p.strip() for p in c.split(",")]
        for name, info in scan.keys.items():
            if info.kind in kinds and any(
                    fnmatch.fnmatchcase(name.upper(), p) for p in pats):
                return c if ("*" in c or "," in c) else name
    return ""


def guess_map(scan: Scan) -> KeywordMap:
    """The roles found from the usual keyword names ("" where none)."""
    km = KeywordMap()
    km.surface = _find(scan, CANDIDATES["surface"], ("grid",))
    km.time = _find(scan, CANDIDATES["time"], ("number",))
    km.sealevel = _find(scan, CANDIDATES["sealevel"], ("number",))
    km.title = _find(scan, CANDIDATES["title"], ("text", "number"))
    km.diameters = _find(scan, CANDIDATES["diameters"],
                         ("numbers", "number", "grid"))
    for r in ("cellside", "xorigin", "yorigin", "rotation"):
        setattr(km, r, _find(scan, CANDIDATES[r], ("number",)))
    km.sed = ""
    for p in CANDIDATES["sed"]:
        if any(n.startswith(p) and n[len(p):].isdigit()
               for n in scan.names("grid")):
            km.sed = p
            break
    km._pats = None
    return km


def sed_prefixes(scan: Scan) -> list[str]:
    """Prefixes P of grids named P1, P2, ... in the file."""
    out = []
    for n in scan.names("grid"):
        m = re.match(r"^(.*?[A-Za-z_])(\d+)$", n)
        if m and m.group(1) not in out:
            out.append(m.group(1))
    return out


def map_finds_surface(km: KeywordMap, scan: Scan) -> bool:
    return bool(km.surface) and any(km.is_surface(n)
                                    for n in scan.names("grid"))
