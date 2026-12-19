"""The paleobathymetry setup as an editable form, and back to TOML.

The app's Input tab edits a plain dict with the same layout as the TOML
file (``project``, ``horizons``, ...). In the form every file is an absolute
path; :func:`to_toml` writes them relative to the TOML file's folder, and
:func:`read_toml` makes them absolute again.
"""

from __future__ import annotations

import json
import os
import re
import tomllib
from pathlib import Path

ORDER = ["project", "isostasy", "thermal", "sea_level", "lithologies", "horizons",
         "facies", "controls", "conditioning", "uncertainty"]

_BARE = re.compile(r"^[A-Za-z0-9_-]+$")


def blank() -> dict:
    """A new setup: the fields filled with the usual defaults, two horizons."""
    return {
        "project": {"title": "New paleobathymetry", "cellside": 1000.0},
        "isostasy": {"mode": "airy", "mantle_density": 3330.0, "water_density": 1030.0,
                     "elastic_thickness": 10000.0},
        "horizons": [
            {"name": "seabed", "age": 0.0, "lithology": {"shale": 0.5, "sandstone": 0.5}},
            {"name": "base", "age": 10.0},
        ],
        "conditioning": {"range": 5000.0, "model_error": 50.0, "shelf_slope": 1.0},
        "uncertainty": {"realizations": 0, "seed": 1},
    }


def clean(v):
    """Drop what the form leaves empty: None, "", empty tables and lists of them."""
    if isinstance(v, dict):
        out = {}
        for k, x in v.items():
            x = clean(x)
            if x is None or x == "" or (isinstance(x, dict) and not x and k != "lithology"):
                continue
            out[k] = x
        return out
    if isinstance(v, list):
        return [clean(x) for x in v if x is not None and x != ""]
    return v


# ---------------------------------------------------------------------------
# Paths: absolute in the form, relative in the file
# ---------------------------------------------------------------------------

def _map_paths(doc: dict, fn) -> dict:
    """Apply fn to every file path in the document (a copy)."""
    doc = json.loads(json.dumps(doc))

    def walk(v):
        if isinstance(v, dict):
            for k, x in list(v.items()):
                if k == "file" and isinstance(x, str):
                    v[k] = fn(x)
                else:
                    walk(x)
        elif isinstance(v, list):
            for x in v:
                walk(x)

    walk(doc)
    if isinstance(doc.get("sea_level"), dict) and isinstance(doc["sea_level"].get("curve"), str):
        doc["sea_level"]["curve"] = fn(doc["sea_level"]["curve"])
    for l in doc.get("lithologies", []):
        if isinstance(l.get("porosity_data"), str):
            l["porosity_data"] = fn(l["porosity_data"])
    if isinstance(doc.get("project", {}).get("output"), str):
        doc["project"]["output"] = fn(doc["project"]["output"])
    return doc


def absolute(doc: dict, base: Path) -> dict:
    return _map_paths(doc, lambda p: str((Path(base) / p).resolve()) if p else p)


def relative(doc: dict, base: Path) -> dict:
    def rel(p):
        if not p:
            return p
        try:
            return Path(os.path.relpath(p, base)).as_posix()
        except ValueError:   # another drive on Windows
            return p
    return _map_paths(doc, rel)


def read_toml(path) -> dict:
    path = Path(path)
    with open(path, "rb") as fh:
        doc = tomllib.load(fh)
    return absolute(doc, path.parent)


# ---------------------------------------------------------------------------
# TOML writing
# ---------------------------------------------------------------------------

def _key(k) -> str:
    k = str(k)
    return k if _BARE.match(k) else json.dumps(k)


def _value(v) -> str:
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, int):
        return str(v)
    if isinstance(v, float):
        r = repr(v)
        return r if ("." in r or "e" in r or "n" in r) else r + ".0"
    if isinstance(v, str):
        return json.dumps(v)
    if isinstance(v, list):
        return "[" + ", ".join(_value(x) for x in v) + "]"
    if isinstance(v, dict):
        return "{ " + ", ".join(f"{_key(k)} = {_value(x)}" for k, x in v.items()) + " }"
    raise TypeError(f"cannot write {type(v).__name__} to TOML")


def to_toml(form: dict, toml_path) -> str:
    """The form as TOML, with files relative to the TOML file's folder."""
    doc = relative(clean(form), Path(toml_path).parent)
    out = ["# Paleobathymetry setup, written by the paleobathymetry app.",
           "# Lengths in m, ages in Ma; depths positive down from present sea level.", ""]
    keys = [k for k in ORDER if k in doc] + [k for k in doc if k not in ORDER]
    for k in keys:
        v = doc[k]
        if isinstance(v, list):
            for item in v:
                out.append(f"[[{k}]]")
                out += [f"{_key(a)} = {_value(b)}" for a, b in item.items()]
                out.append("")
        elif isinstance(v, dict):
            out.append(f"[{k}]")
            out += [f"{_key(a)} = {_value(b)}" for a, b in v.items()]
            out.append("")
        else:
            out.insert(3, f"{_key(k)} = {_value(v)}")
    return "\n".join(out).rstrip() + "\n"
