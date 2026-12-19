"""Paleobathymetry app: a local web page to build and check paleobathymetry.

``python -m paleobathy setup.toml --app`` starts a small web server on this
machine (standard library only) and opens the page. Every change of a
setting recomputes the maps. ``Save`` writes the output folder.

The same page, with the data built in and the settings read-only, is the
static ``report.html`` written next to the maps.
"""

from __future__ import annotations

import base64
import copy
import json
import threading
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

import numpy as np

from . import core as pb
from . import form as pf
from . import maps as pm

MAX_CELLS = 250   # display grids are thinned to at most this many cells a side


def _enc(arr, stride):
    a = np.asarray(arr, dtype=np.float32)
    if a.ndim == 2:
        a = a[::stride, ::stride]
    else:
        a = a[:, ::stride, ::stride]
    a = np.ascontiguousarray(np.nan_to_num(a, nan=np.float32(np.nan)))
    return base64.b64encode(a.tobytes()).decode("ascii")


def payload(result: pb.Result, live: bool) -> dict:
    s = result.setup
    nx, ny = s.shape
    stride = max(1, -(-max(nx, ny) // MAX_CELLS))
    sx, sy = len(range(0, nx, stride)), len(range(0, ny, stride))
    rs = result.restoration
    hz = []
    for k, h in enumerate(s.horizons):
        wd = result.water_depth[k]
        edge = pb.shelf_edge(wd, s.cellside, s.shelf_slope)
        maps = {
            "water_depth": wd, "elevation": result.elevation[k],
            "backstrip": rs.water_depth[k], "correction": wd - rs.water_depth[k],
            "sd": result.sd[k], "present_depth": h.depth,
            "subsidence": np.broadcast_to(rs.subsidence[k], s.shape),
            "edge": edge.astype(float),
            "quick_scaled": pb.quick_scaled_present(s, _quick(s)["fraction"]),
            "quick_structure": pb.quick_structure(s, k, _quick(s)["structure_scale"]),
            "quick_isopach": pb.quick_isopach(s, k, _quick(s)["isopach_max"]),
        }
        if result.p10 is not None:
            maps["p10"], maps["p90"] = result.p10[k], result.p90[k]
        last = k == len(s.horizons) - 1
        if not last:
            maps["porosity"] = rs.porosity[k][0]
            maps["density"] = rs.density[k][0]
            maps["sed_rate"] = pb.sedimentation_rate(s, rs, k)
        hz.append({
            "name": h.name, "age": h.age, "sea_level": pb.mean_sea_level(h),
            "sea_level_map": bool(np.ndim(h.sea_level)),
            "porosity_section": None if last else _enc(rs.porosity[k], stride),
            "shelf_edge_depth": h.shelf_edge_depth,
            "edge_depth": float(np.median(wd[edge])) if edge.any() else None,
            "maps": {key: _enc(v, stride) for key, v in maps.items()},
            "section": _enc(rs.sections[k], stride),
            "section_count": int(rs.sections[k].shape[0]),
            "controls": result.controls[k],
        })
    glob = {"tectonic": np.broadcast_to(rs.tectonic, s.shape)}
    if rs.beta is not None:
        glob["beta"] = np.broadcast_to(rs.beta, s.shape)
    if np.ndim(s.elastic_thickness):
        glob["te"] = s.elastic_thickness
    th = s.thermal
    return {
        "live": live, "title": s.title, "nx": sx, "ny": sy,
        "cellside": s.cellside * stride, "stride": stride,
        "x_origin": s.x_origin, "y_origin": s.y_origin,
        "horizons": hz, "global": {k: _enc(v, stride) for k, v in glob.items()},
        "realizations": 0 if result.realizations is None else len(result.realizations),
        "settings": {
            "isostasy": s.isostasy,
            "elastic_thickness_km": float(np.mean(s.elastic_thickness)) / 1000.0,
            "te_map": bool(np.ndim(s.elastic_thickness)),
            "mantle_density": s.mantle_density, "water_density": s.water_density,
            "kriging_range": s.kriging_range, "model_error": s.model_error,
            "subsidence_scale": s.subsidence_scale, "shelf_slope": s.shelf_slope,
            "thermal": None if th is None else {
                "model": th.model, "rift_age": th.rift_age,
                "beta": "auto" if th.beta is None else
                (float(np.mean(th.beta)) if th.model == "mckenzie" else None)},
            "quick": _quick(s),
            "output": str(s.output) if live else Path(s.output).name,
        },
    }


def _quick(s):
    q = getattr(s, "_quick", None)
    return q or {"fraction": 0.5, "structure_scale": 1.0, "isopach_max": 200.0}


def apply_settings(base: pb.Setup, st: dict) -> pb.Setup:
    s = copy.deepcopy(base)
    if "isostasy" in st:
        if st["isostasy"] not in ("none", "airy", "flexural"):
            raise ValueError("bad isostasy mode")
        s.isostasy = st["isostasy"]
    if st.get("elastic_thickness_km") is not None:
        te = float(st["elastic_thickness_km"]) * 1000.0
        if np.ndim(s.elastic_thickness):   # a map: scale it to the new mean
            m = float(np.mean(s.elastic_thickness))
            s.elastic_thickness = s.elastic_thickness * (te / m if m > 0 else 0.0)
        else:
            s.elastic_thickness = te
    for key, attr, scale in (("mantle_density", "mantle_density", 1.0),
                             ("water_density", "water_density", 1.0),
                             ("kriging_range", "kriging_range", 1.0),
                             ("model_error", "model_error", 1.0),
                             ("subsidence_scale", "subsidence_scale", 1.0),
                             ("shelf_slope", "shelf_slope", 1.0)):
        if st.get(key) is not None:
            setattr(s, attr, float(st[key]) * scale)
    for h, hs in zip(s.horizons, st.get("horizons", [])):
        if hs.get("sea_level") is not None:
            v = float(hs["sea_level"])
            if np.ndim(h.sea_level):   # a map: shift it to the new mean
                shift = v - pb.mean_sea_level(h)
                if abs(shift) > 1e-6:
                    h.sea_level = h.sea_level + shift
            else:
                h.sea_level = v
        h.shelf_edge_depth = (None if hs.get("shelf_edge_depth") in (None, "")
                              else float(hs["shelf_edge_depth"]))
    th = st.get("thermal")
    if th and s.thermal is not None:
        if th.get("rift_age") is not None:
            s.thermal.rift_age = float(th["rift_age"])
        if s.thermal.model == "mckenzie" and "beta" in th:
            b = th["beta"]
            s.thermal.beta = None if b in (None, "", "auto") else np.full(s.shape, float(b))
    if "quick" in st:
        s._quick = {k: float(v) for k, v in st["quick"].items()}
    if not st.get("uncertainty"):
        s.uncertainty = copy.copy(s.uncertainty)
        s.uncertainty.realizations = 0
    return s


def write_report(result: pb.Result, path: Path) -> Path:
    data = json.dumps(payload(result, live=False))
    html = PAGE.replace("/*DATA*/null", data)
    Path(path).write_text(html, encoding="utf-8")
    return Path(path)


def _thumb(z, n=120):
    z = np.asarray(z, dtype=float)
    st = max(1, -(-max(z.shape) // n))
    t = z[::st, ::st]
    return {"nx": t.shape[0], "ny": t.shape[1], "data": _enc(t, 1)}


def _finite(v):
    v = float(v)
    return v if np.isfinite(v) else None


def preview_map(spec: dict, project: dict) -> dict:
    """What a map file holds and how it lands on the model grid."""
    path = Path(spec["file"]).expanduser()
    info = pm.describe(path, spec.get("format") or None)
    zf = float(spec.get("z_factor", 1.0) or 1.0)
    out = {k: info[k] for k in ("format", "label", "kind")}
    if info["kind"] == "grid":
        z = info["z"] * zf
        out.update(nx=info["nx"], ny=info["ny"], thumb=_thumb(z))
    else:
        p = info["points"]
        z = p.z * zf
        keep = np.linspace(0, p.x.size - 1, min(p.x.size, 3000)).astype(int)
        out.update(count=info["count"],
                   points=np.column_stack([p.x[keep], p.y[keep], z[keep]]).round(3).tolist())
    out["min"], out["max"] = _finite(np.nanmin(z)), _finite(np.nanmax(z))
    for k in ("x", "y", "dx", "dy"):
        if k in info:
            out[k] = [float(v) for v in info[k]] if isinstance(info[k], list) else float(info[k])
    try:
        opt = lambda k, t: None if project.get(k) in (None, "") else t(project[k])
        geo = pm.Geometry(float(project.get("cellside") or 1000.0), opt("x_origin", float),
                          opt("y_origin", float), opt("nx", int), opt("ny", int))
        pm.read_map(path, geo, spec.get("format") or None, zf)
        out["model"] = {"nx": geo.nx, "ny": geo.ny, "x0": geo.x0, "y0": geo.y0}
    except Exception as e:   # shown next to the preview
        out["model_error"] = str(e)
    return out


def browse(folder: str, start: Path) -> dict:
    d = Path(folder).expanduser() if folder else start
    if d.is_file():
        d = d.parent
    d = d.resolve()
    if not d.is_dir():
        raise ValueError(f"not a folder: {d}")
    dirs, files = [], []
    for e in sorted(d.iterdir(), key=lambda e: e.name.lower()):
        if e.name.startswith("."):
            continue
        try:
            if e.is_dir():
                dirs.append(e.name)
            else:
                files.append({"name": e.name, "size": e.stat().st_size})
        except OSError:
            continue
    return {"dir": str(d), "parent": str(d.parent), "dirs": dirs, "files": files}


def make_server(setup_path=None, port=8765) -> ThreadingHTTPServer:
    """The app's HTTP server on 127.0.0.1 (port 0 picks a free one)."""
    cwd = Path.cwd()
    state = {"setup": None, "toml": None, "report": None}
    if setup_path is not None:
        setup_path = Path(setup_path).resolve()
        state["toml"] = setup_path
        state["form"] = pf.read_toml(setup_path)
    else:
        state["form"] = pf.blank()
    lock = threading.Lock()

    def setup_of(form, toml):
        toml = Path(toml) if toml else cwd / "paleobathymetry.toml"
        return pb.setup_from_doc(pf.clean(form), toml.parent, toml)

    class Handler(BaseHTTPRequestHandler):
        def log_message(self, *a):
            pass

        def _send(self, code, body, ctype="application/json"):
            b = body.encode("utf-8") if isinstance(body, str) else body
            self.send_response(code)
            self.send_header("Content-Type", ctype)
            self.send_header("Content-Length", str(len(b)))
            self.send_header("Cache-Control", "no-store")
            self.end_headers()
            self.wfile.write(b)

        def _json(self, obj, code=200):
            self._send(code, json.dumps(obj))

        def do_GET(self):
            if self.path in ("/", "/index.html"):
                self._send(200, PAGE, "text/html; charset=utf-8")
            elif self.path == "/api/state":
                self._json({
                    "form": state["form"], "toml": str(state["toml"] or ""),
                    "cwd": str(cwd), "formats": pm.FORMATS, "groups": pb.OUTPUT_GROUPS,
                    "lithologies": {k: list(v) for k, v in pb.BUILTIN_LITHOLOGIES.items()},
                    "environments": {k: list(v) for k, v in pb.ENVIRONMENTS.items()},
                    "has_result": state["setup"] is not None, "blank": pf.blank()})
            elif self.path.startswith("/report"):
                r = state["report"]
                if r and Path(r).exists():
                    self._send(200, Path(r).read_text(encoding="utf-8"), "text/html; charset=utf-8")
                else:
                    self._send(404, "No report written yet", "text/plain")
            else:
                self._send(404, '{"error": "not found"}')

        def do_POST(self):
            n = int(self.headers.get("Content-Length", 0))
            try:
                body = json.loads(self.rfile.read(n) or b"{}")
            except json.JSONDecodeError:
                return self._send(400, '{"error": "bad JSON"}')
            route = {
                "/api/compute": self._compute, "/api/run": self._run,
                "/api/check": self._check, "/api/save": self._save,
                "/api/form/load": self._load, "/api/form/save": self._save_toml,
                "/api/form/toml": self._toml_text, "/api/browse": self._browse,
                "/api/map/preview": self._preview, "/api/fit": self._fit,
            }.get(self.path)
            if route is None:
                return self._send(404, '{"error": "not found"}')
            try:
                route(body)
            except Exception as e:   # every error goes back to the page
                self._json({"error": str(e)}, 400 if isinstance(e, (ValueError, KeyError)) else 500)

        # --- input -------------------------------------------------------
        def _load(self, b):
            path = Path(b["path"]).expanduser().resolve()
            form = pf.read_toml(path)
            state.update(form=form, toml=path)
            self._json({"form": form, "toml": str(path)})

        def _save_toml(self, b):
            path = Path(b["path"]).expanduser().resolve()
            if path.suffix.lower() != ".toml":
                path = path.with_suffix(".toml")
            text = pf.to_toml(b["form"], path)
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(text, encoding="utf-8")
            state.update(form=b["form"], toml=path)
            self._json({"toml": str(path), "text": text})

        def _toml_text(self, b):
            path = Path(b.get("path") or cwd / "paleobathymetry.toml")
            self._json({"text": pf.to_toml(b["form"], path)})

        def _browse(self, b):
            start = state["toml"].parent if state["toml"] else cwd
            self._json(browse(b.get("dir", ""), start))

        def _preview(self, b):
            self._json(preview_map(b["spec"], b.get("project", {})))

        def _fit(self, b):
            z, phi = pb.read_porosity_data(Path(b["path"]).expanduser())
            fits = pb.fit_compaction(z, phi)
            phi = phi / 100.0 if phi.max() > 1 else phi
            self._json({"fits": fits, "depth": z.tolist(), "porosity": phi.tolist()})

        def _check(self, b):
            s = setup_of(b["form"], b.get("toml"))
            self._json({"nx": s.shape[0], "ny": s.shape[1], "x_origin": s.x_origin,
                        "y_origin": s.y_origin, "cellside": s.cellside,
                        "horizons": [h.name for h in s.horizons], "output": str(s.output)})

        # --- processing -------------------------------------------------
        def _run(self, b):
            with lock:
                s = setup_of(b["form"], b.get("toml"))
                state.update(setup=s, form=b["form"])
                res = pb.compute(apply_settings(s, {}))
            self._json(payload(res, live=True))

        def _compute(self, st):
            if state["setup"] is None:
                raise ValueError("run the inputs first")
            with lock:
                res = pb.compute(apply_settings(state["setup"], st))
            self._json(payload(res, live=True))

        # --- output -----------------------------------------------------
        def _save(self, b):
            if state["setup"] is None:
                raise ValueError("run the inputs first")
            folder = Path(b.get("folder") or state["setup"].output).expanduser().resolve()
            include = set(b["include"]) if b.get("include") is not None else None
            with lock:
                s = apply_settings(state["setup"], {**b.get("settings", {}),
                                                    "uncertainty": bool(b.get("uncertainty"))})
                s.output = folder
                paths = pb.write(pb.compute(s), folder, include)
            snip = folder / "sedarch_v1_snippet.toml"
            rep = folder / "report.html"
            state["report"] = rep if rep in paths else state["report"]
            self._json({"folder": str(folder), "written": [p.name for p in paths],
                        "snippet": snip.read_text() if snip in paths else "",
                        "report": rep in paths})

    return ThreadingHTTPServer(("127.0.0.1", port), Handler)


def serve(setup_path=None, port=8765, open_browser=True):
    """Start the app. With a setup file it is loaded and run; without one the
    page opens on a blank Input tab."""
    srv = make_server(setup_path, port)
    url = f"http://127.0.0.1:{srv.server_address[1]}/"
    print(f"Paleobathymetry app at {url}  (Ctrl+C to stop)")
    if open_browser:
        threading.Timer(0.5, lambda: webbrowser.open(url)).start()
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        srv.server_close()


def main(argv=None):
    """``python -m paleobathy.app [setup.toml]``: the app alone."""
    import argparse
    a = argparse.ArgumentParser(description="Paleobathymetry app")
    a.add_argument("setup", nargs="?", type=Path, help="setup TOML to open (optional)")
    a.add_argument("--port", type=int, default=8765)
    a.add_argument("--no-browser", action="store_true")
    o = a.parse_args(argv)
    serve(o.setup, o.port, not o.no_browser)


PAGE = r"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Paleobathymetry</title>
<style>
:root{--bg:#f6f7f9;--panel:#fff;--ink:#1d2433;--muted:#667085;--line:#d9dee7;--accent:#1f6feb}
*{box-sizing:border-box}
body{margin:0;font:13px/1.4 -apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,sans-serif;color:var(--ink);background:var(--bg)}
header{display:flex;align-items:center;gap:12px;padding:10px 16px;background:var(--panel);border-bottom:1px solid var(--line)}
header h1{font-size:16px;margin:0}
.badge{font-size:11px;padding:2px 8px;border-radius:10px;background:#eef2ff;color:#3538cd}
#status{margin-left:auto;color:var(--muted)}
main{display:grid;grid-template-columns:270px minmax(0,1fr) 300px;gap:12px;padding:12px}
@media (max-width:1150px){main{grid-template-columns:250px minmax(0,1fr)}main>section:last-child{grid-column:1/-1;display:grid;grid-template-columns:minmax(0,1fr) minmax(0,1fr);gap:12px}main>section:last-child .card{margin-top:0!important}}
@media (max-width:820px){main{grid-template-columns:minmax(0,1fr)}main>section:last-child{grid-template-columns:minmax(0,1fr)}}
.card{background:var(--panel);border:1px solid var(--line);border-radius:8px;padding:12px}
.card h2{font-size:12px;text-transform:uppercase;letter-spacing:.04em;color:var(--muted);margin:0 0 8px}
label{display:flex;justify-content:space-between;align-items:center;gap:8px;margin:6px 0}
label span{color:var(--muted)}
input[type=number]{width:90px}
input,select,button{font:inherit}
select{max-width:150px}
button{border:1px solid var(--line);background:#fff;border-radius:6px;padding:5px 10px;cursor:pointer}
button.primary{background:var(--accent);color:#fff;border-color:var(--accent)}
#hlist div{padding:5px 8px;border-radius:6px;cursor:pointer;display:flex;justify-content:space-between}
#hlist div.on{background:#e8f0fe;font-weight:600}
#hlist small{color:var(--muted)}
.mapwrap{position:relative}
canvas{display:block;max-width:100%}
#tip{position:absolute;pointer-events:none;background:rgba(20,24,33,.85);color:#fff;padding:3px 6px;border-radius:4px;font-size:12px;display:none;white-space:nowrap}
#legend{display:flex;align-items:center;gap:8px;margin-top:6px;color:var(--muted)}
#legend canvas{border:1px solid var(--line)}
table{border-collapse:collapse;width:100%;font-size:12px}
th,td{padding:3px 4px;border-bottom:1px solid var(--line);text-align:right}
th:first-child,td:first-child{text-align:left}
.stat{display:flex;justify-content:space-between;margin:3px 0}
.stat b{font-variant-numeric:tabular-nums}
.row{display:flex;gap:6px;flex-wrap:wrap;margin-top:8px}
.ro input,.ro select{pointer-events:none;opacity:.7}
.note{color:var(--muted);font-size:12px;margin-top:6px}
#tabs{display:flex;gap:4px;margin-left:12px}
#tabs button{border:none;background:none;padding:6px 12px;border-radius:6px;color:var(--muted);font-weight:600}
#tabs button.on{background:#e8f0fe;color:var(--accent)}
.static #tabs{display:none}
.tab{display:none}.tab.on{display:block}
.toolbar{display:flex;gap:6px;align-items:center;flex-wrap:wrap;padding:12px 12px 0}
.ingrid{display:grid;grid-template-columns:180px minmax(0,1fr) minmax(280px,380px);gap:12px;padding:12px;align-items:start}
@media (max-width:1150px){.ingrid{grid-template-columns:160px minmax(0,1fr)}.tomlcard{grid-column:1/-1}}
#secnav{background:var(--panel);border:1px solid var(--line);border-radius:8px;padding:6px}
#secnav button{display:flex;justify-content:space-between;width:100%;text-align:left;border:none;background:none;padding:7px 10px;border-radius:6px}
#secnav button.on{background:#e8f0fe;font-weight:600}
#secnav .cnt{color:var(--muted);font-weight:400}
#secbody h3{font-size:15px;margin:0 0 4px}
.help{color:var(--muted);font-size:12px;margin:0 0 10px}
.f{display:grid;grid-template-columns:minmax(120px,200px) minmax(0,1fr);gap:8px;align-items:center;margin:6px 0}
.f>span{color:var(--muted)}
.f input[type=text]{width:100%}
.ctl{display:flex;gap:6px;flex-wrap:wrap;align-items:center;min-width:0}
.ctl .path{flex:1 1 140px;min-width:0;width:auto!important}
.ctl>.ctl{flex:1 1 220px;min-width:0;flex-wrap:nowrap}
.ingrid>*{min-width:0}
.ctl select{max-width:260px}
.zf{width:58px!important}
.pv{display:flex;gap:10px;align-items:flex-start;font-size:12px;color:var(--muted)}
.stack{display:flex;flex-direction:column;gap:4px;min-width:0}
.f input[type=number]{width:130px}
.pv:empty{display:none}
.pv canvas{border:1px solid var(--line);image-rendering:pixelated;flex:none}
.split{display:grid;grid-template-columns:170px minmax(0,1fr);gap:14px}
.hl div{padding:5px 8px;border-radius:6px;cursor:pointer;display:flex;justify-content:space-between}
.hl div.on{background:#e8f0fe;font-weight:600}
.hl small{color:var(--muted)}
.sub{border:1px solid var(--line);border-radius:6px;padding:8px 10px;margin:10px 0}
.sub h4{margin:0 0 6px;font-size:11px;color:var(--muted);text-transform:uppercase;letter-spacing:.04em;display:flex;justify-content:space-between;align-items:center}
.lithrow{display:grid;grid-template-columns:minmax(0,1fr) auto;gap:6px;align-items:start}
.tt input[type=number]{width:84px}.tt input[type=text]{width:90px}.tt select{max-width:130px}
.tt td{text-align:left}
pre{background:#0f172a;color:#e2e8f0;padding:10px;border-radius:6px;font-size:11.5px;overflow:auto;max-height:72vh;white-space:pre;margin:0}
.msg{padding:6px 12px 0;color:var(--muted);min-height:1em}.msg.err{color:#b42318}.msg.ok{color:#067647}
.modal{position:fixed;inset:0;background:rgba(15,23,42,.35);display:none;align-items:center;justify-content:center;z-index:10}
.modal.on{display:flex}
.modal .box{background:#fff;border-radius:10px;width:min(680px,94vw);padding:14px;max-height:86vh;display:flex;flex-direction:column;gap:8px}
.modal h3{margin:0;font-size:15px}
#mlist{overflow:auto;border:1px solid var(--line);border-radius:6px;flex:1;min-height:240px}
#mlist div{padding:4px 8px;cursor:pointer;display:flex;justify-content:space-between}
#mlist div:hover{background:#f2f4f7}#mlist div.sel{background:#e8f0fe}
.ghost{color:var(--muted)}
button.del{color:#b42318}
.outgrid{display:grid;grid-template-columns:minmax(0,1fr) minmax(0,1fr);gap:12px;padding:12px;align-items:start}
@media(max-width:900px){.outgrid{grid-template-columns:minmax(0,1fr)}}
.chk{justify-content:flex-start}
#noresult{margin:12px;max-width:560px}
details summary{cursor:pointer;color:var(--muted);margin:8px 0}
</style></head><body>
<header><h1 id="title">Paleobathymetry</h1><span class="badge" id="mode"></span><nav id="tabs"><button data-tab="input">1 · Input</button><button data-tab="proc">2 · Processing</button><button data-tab="output">3 · Output</button></nav><span id="status">Loading…</span></header>
<div class="tab" id="tab-input">
 <div class="toolbar">
  <button id="bnew">New</button><button id="bopen">Open .toml…</button><button id="bsave">Save .toml</button><button id="bsaveas">Save as…</button>
  <span class="note" id="tomlpath" style="margin:0"></span><span id="dirty" style="color:#b54708"></span>
  <span style="margin-left:auto"></span>
  <button id="bcheck">Check inputs</button><button class="primary" id="brun">Run backstrip ▶</button>
 </div>
 <div class="msg" id="inmsg"></div>
 <div class="ingrid">
  <nav id="secnav"></nav>
  <div class="card" id="secbody"></div>
  <div class="card tomlcard"><h2>Setup file (.toml), live</h2><pre id="tomltext"></pre></div>
 </div>
</div>
<div class="tab" id="tab-proc">
<div class="card" id="noresult"><h2>No result yet</h2><p>Fill in the inputs, then press <b>Run backstrip ▶</b>.</p><button class="primary" id="gotoinput">Go to Input</button></div>
<main id="procmain" style="display:none">
<section>
 <div class="card"><h2>Horizons (young → old)</h2><div id="hlist"></div></div>
 <div class="card" style="margin-top:12px" id="settings"><h2>Backstrip</h2>
  <label><span>Isostasy</span><select id="isostasy"><option>none</option><option>airy</option><option>flexural</option></select></label>
  <label><span id="telabel">Elastic thickness, km</span><input type="number" id="te" step="1" min="0"></label>
  <label><span>Mantle density</span><input type="number" id="rhom" step="10"></label>
  <label><span>Water density</span><input type="number" id="rhow" step="5"></label>
  <label><span>Subsidence × </span><input type="number" id="subscale" step="0.05" min="0"></label>
  <div id="thermalbox"><label><span>Rift end, Ma</span><input type="number" id="rift" step="1"></label>
  <label><span>Beta (auto or number)</span><input type="text" id="beta" size="6"></label></div>
  <h2 style="margin-top:12px">Selected horizon</h2>
  <label><span id="sllabel">Sea level then, m</span><input type="number" id="sl" step="1"></label>
  <label><span>Pin shelf edge at, m</span><input type="number" id="pin" step="5" placeholder="off"></label>
  <h2 style="margin-top:12px">Ties to observations</h2>
  <label><span>Kriging range, m</span><input type="number" id="range" step="500" min="1"></label>
  <label><span>Backstrip error sd, m</span><input type="number" id="merr" step="5" min="1"></label>
  <label><span>Shelf-edge slope, °</span><input type="number" id="slope" step="0.1" min="0.05"></label>
  <h2 style="margin-top:12px">Quick looks</h2>
  <label><span>Scaled present ×</span><input type="number" id="qf" step="0.05"></label>
  <label><span>Structure scale</span><input type="number" id="qs" step="0.05"></label>
  <label><span>Isopach max depth, m</span><input type="number" id="qi" step="10"></label>
  <div class="row" id="actions"><button id="unc">Run uncertainty</button><button id="tosetup" title="Copy these settings into the Input tab">Keep in the setup</button><button class="primary" id="save">Outputs →</button></div>
  <div class="note" id="savemsg"></div>
 </div>
</section>
<section>
 <div class="card">
  <div style="display:flex;flex-wrap:wrap;gap:8px;align-items:center;margin-bottom:8px">
   <select id="layer"></select>
   <label style="margin:0"><input type="checkbox" id="showedge" checked> shelf edge</label>
   <label style="margin:0"><input type="checkbox" id="showctl" checked> controls</label>
   <span class="note" style="margin:0 0 0 auto">Click the map to move the section</span>
  </div>
  <div class="mapwrap"><canvas id="map"></canvas><div id="tip"></div></div>
  <div id="legend"><span id="lmin"></span><canvas id="lbar" width="240" height="12"></canvas><span id="lmax"></span><span id="lunit"></span></div>
 </div>
 <div class="card" style="margin-top:12px">
  <div style="display:flex;flex-wrap:wrap;gap:8px;align-items:center;margin-bottom:6px">
   <h2 style="margin:0">Decompacted section at the time of the horizon</h2>
   <select id="dir"><option value="x">along x</option><option value="y">along y</option></select>
   <select id="flat" title="Flatten the section on a horizon"><option value="-1">not flattened</option></select>
   <select id="seccol" title="Colour of the intervals"><option value="units">colour: units</option><option value="porosity">colour: porosity</option></select>
   <button id="play">▶ Play through time</button>
   <span class="note" id="secinfo" style="margin:0 0 0 auto"></span>
  </div>
  <canvas id="sec" height="260"></canvas>
 </div>
</section>
<section>
 <div class="card"><h2>Horizon summary</h2><div id="stats"></div></div>
 <div class="card" style="margin-top:12px"><h2>Column history at the clicked cell</h2><canvas id="hist" height="230"></canvas>
  <div class="note"><span style="color:#1565c0">●</span> paleo water depth (bars: P10–P90) &nbsp; <span style="color:#c62828">●</span> tectonic subsidence of the base</div></div>
 <div class="card" style="margin-top:12px"><h2>Observations (water depth, m)</h2><div id="ctl"></div>
  <div class="note">Backstrip: before ties. Target: value, or range limit. Final: after ties and facies.</div></div>
</section>
</main>
</div>
<div class="tab" id="tab-output">
 <div class="outgrid">
  <div class="card"><h2>Write outputs</h2>
   <div class="f"><span>Output folder</span><span class="ctl"><input type="text" class="path" id="ofolder"><button id="obrowse">Browse…</button></span></div>
   <div id="ogroups"></div>
   <label class="chk"><input type="checkbox" id="ounc"> <span id="ounclabel">Monte Carlo uncertainty (P10/P90)</span></label>
   <div class="row"><button class="primary" id="owrite">Write outputs</button></div>
   <div class="msg" id="omsg" style="padding-left:0"></div>
   <div id="ofiles" class="note"></div>
  </div>
  <div class="card"><h2>SedArch_v1 run snippet</h2>
   <pre id="osnip">Write the outputs to see the [grid], [bathymetry] and [time] lines for a SedArch_v1 run.</pre>
   <div class="row"><a id="oreport" href="/report" target="_blank" style="display:none">Open report.html ↗</a></div>
  </div>
 </div>
</div>
<div class="modal" id="modal"><div class="box">
 <h3 id="mtitle">Choose a file</h3>
 <div class="ctl"><button id="mup">↑ Up</button><input type="text" class="path" id="mpath"><button id="mgo">Go</button></div>
 <div id="mlist"></div>
 <div class="ctl" id="msave"><span class="ghost">File name</span><input type="text" class="path" id="mname"></div>
 <div class="ctl" style="justify-content:flex-end"><button id="mcancel">Cancel</button><button class="primary" id="mok">Select</button></div>
</div></div>
<script>
const EMBED = /*DATA*/null;
let D = null, H = 0, first = true, line = null, playing = null, busy = false, pending = null;
const LAYERS = [
 ["water_depth","Paleo water depth","m","depth"],["elevation","Paleo elevation (start surface)","m","elev"],
 ["backstrip","Backstrip only (before ties)","m","depth"],["correction","Tie correction","m","div"],
 ["sd","Uncertainty (sd)","m","seq"],["p10","P10 (shallow)","m","depth"],["p90","P90 (deep)","m","depth"],
 ["present_depth","Present-day depth","m","depth"],["subsidence","Tectonic subsidence since age","m","seq"],
 ["g:tectonic","Tectonic subsidence of base now","m","seq"],["g:beta","Beta factor","","seq"],
 ["porosity","Porosity of the interval below","","seq"],["density","Bulk density of the interval below","kg/m³","seq"],
 ["sed_rate","Sedimentation rate below (decompacted)","m/Ma","seq"],["g:te","Elastic thickness map","m","seq"],
 ["quick_scaled","Quick: scaled present seabed","m","depth"],["quick_structure","Quick: structure surface","m","depth"],
 ["quick_isopach","Quick: isopach","m","depth"]];
const $ = id => document.getElementById(id);
function dec(b64){const s=atob(b64),u=new Uint8Array(s.length);for(let i=0;i<s.length;i++)u[i]=s.charCodeAt(i);return new Float32Array(u.buffer)}
function grid(name){ if(name.startsWith("g:")){const g=D.global[name.slice(2)];return g?dec(g):null}
  const m=D.horizons[H].maps[name]; return m?dec(m):null }
const idx=(i,j)=>i*D.ny+j;
const PAL={depth:[[0,"#d9f0f6"],[.25,"#8ccbe0"],[.5,"#3f97c4"],[.75,"#1d5d99"],[1,"#0b2b5c"]],
 land:[[0,"#e9e3b0"],[.5,"#a7bf6b"],[1,"#5d7b3a"]],
 seq:[[0,"#fcfdbf"],[.25,"#fc8961"],[.5,"#b73779"],[.75,"#51127c"],[1,"#000004"]],
 div:[[0,"#b2182b"],[.5,"#f7f7f7"],[1,"#2166ac"]]};
function ramp(p,t){t=Math.max(0,Math.min(1,t));for(let k=1;k<p.length;k++)if(t<=p[k][0]){const a=p[k-1],b=p[k],f=(t-a[0])/(b[0]-a[0]||1);return mix(a[1],b[1],f)}return hex(p[p.length-1][1])}
function hex(h){return[parseInt(h.slice(1,3),16),parseInt(h.slice(3,5),16),parseInt(h.slice(5,7),16)]}
function mix(a,b,f){a=hex(a);b=hex(b);return a.map((v,i)=>Math.round(v+(b[i]-v)*f))}
function range(a){let lo=Infinity,hi=-Infinity;for(const v of a)if(isFinite(v)){if(v<lo)lo=v;if(v>hi)hi=v}return[lo,hi]}
function color(kind,v,lo,hi){
 if(!isFinite(v))return[220,220,220];
 if(kind==="depth"){ if(v<0)return ramp(PAL.land,Math.min(1,-v/Math.max(1,-lo))); return ramp(PAL.depth,v/Math.max(1,hi)) }
 if(kind==="elev"){ if(v>=0)return ramp(PAL.land,v/Math.max(1,hi)); return ramp(PAL.depth,-v/Math.max(1,-lo)) }
 if(kind==="div"){const m=Math.max(Math.abs(lo),Math.abs(hi),1e-9);return ramp(PAL.div,.5+v/(2*m))}
 return ramp(PAL.seq,(v-lo)/((hi-lo)||1));
}
function drawMap(){
 const sel=$("layer").value, L=LAYERS.find(l=>l[0]===sel), a=grid(sel), c=$("map");
 if(!a){c.width=10;c.height=10;return}
 const sc=Math.max(1,Math.floor(Math.min(640/D.nx,520/D.ny)));
 c.width=D.nx*sc;c.height=D.ny*sc;const ctx=c.getContext("2d");
 const img=ctx.createImageData(D.nx,D.ny);const [lo,hi]=range(a);
 for(let i=0;i<D.nx;i++)for(let j=0;j<D.ny;j++){const p=((D.ny-1-j)*D.nx+i)*4,col=color(L[3],a[idx(i,j)],lo,hi);img.data[p]=col[0];img.data[p+1]=col[1];img.data[p+2]=col[2];img.data[p+3]=255}
 const off=document.createElement("canvas");off.width=D.nx;off.height=D.ny;off.getContext("2d").putImageData(img,0,0);
 ctx.imageSmoothingEnabled=false;ctx.drawImage(off,0,0,c.width,c.height);
 // shoreline: cells whose water depth changes sign
 const wd=grid("water_depth");ctx.fillStyle="rgba(0,0,0,.75)";
 for(let i=0;i<D.nx-1;i++)for(let j=0;j<D.ny-1;j++){const v=wd[idx(i,j)],a1=wd[idx(i+1,j)],a2=wd[idx(i,j+1)];if(Math.abs(v)+Math.abs(a1)+Math.abs(a2)>1&&((v>0)!==(a1>0)||(v>0)!==(a2>0)))ctx.fillRect(i*sc+sc/2-1,(D.ny-1-j)*sc+sc/2-1,2,2)}
 if($("showedge").checked){const e=grid("edge");ctx.fillStyle="#ff9800";for(let i=0;i<D.nx;i++)for(let j=0;j<D.ny;j++)if(e[idx(i,j)]>0)ctx.fillRect(i*sc,(D.ny-1-j)*sc,Math.max(2,sc),Math.max(2,sc))}
 if($("showctl").checked)for(const r of D.horizons[H].controls){const i=r.i/D.stride,j=r.j/D.stride,x=i*sc+sc/2,y=(D.ny-1-j)*sc+sc/2,m=Math.abs(r.final-r.target);
  ctx.beginPath();ctx.arc(x,y,6,0,7);ctx.fillStyle=m<5?"#2e7d32":m<25?"#f9a825":"#c62828";ctx.fill();ctx.lineWidth=1.5;ctx.strokeStyle="#fff";ctx.stroke()}
 if(line){ctx.strokeStyle="#e53935";ctx.setLineDash([6,4]);ctx.lineWidth=1.5;ctx.beginPath();
  if(line.dir==="x"){const y=(D.ny-1-line.j)*sc+sc/2;ctx.moveTo(0,y);ctx.lineTo(c.width,y)}else{const x=line.i*sc+sc/2;ctx.moveTo(x,0);ctx.lineTo(x,c.height)}ctx.stroke();ctx.setLineDash([])}
 $("lmin").textContent=fmt(lo);$("lmax").textContent=fmt(hi);$("lunit").textContent=L[2];
 const lb=$("lbar").getContext("2d");for(let x=0;x<240;x++){const col=color(L[3],lo+(hi-lo)*x/239,lo,hi);lb.fillStyle=`rgb(${col})`;lb.fillRect(x,0,1,12)}
 c.onmousemove=ev=>{const r=c.getBoundingClientRect(),i=Math.floor((ev.clientX-r.left)*c.width/r.width/sc),j=D.ny-1-Math.floor((ev.clientY-r.top)*c.height/r.height/sc);
  if(i<0||j<0||i>=D.nx||j>=D.ny)return;const t=$("tip");t.style.display="block";t.style.left=(ev.clientX-r.left+12)+"px";t.style.top=(ev.clientY-r.top+12)+"px";
  t.textContent=`x ${fmt(D.x_origin+i*D.cellside)}  y ${fmt(D.y_origin+j*D.cellside)}  ${L[1]}: ${fmt(a[idx(i,j)])} ${L[2]}`};
 c.onmouseleave=()=>$("tip").style.display="none";
 c.onclick=ev=>{const r=c.getBoundingClientRect();line={dir:$("dir").value,i:Math.min(D.nx-1,Math.floor((ev.clientX-r.left)*c.width/r.width/sc)),j:Math.min(D.ny-1,D.ny-1-Math.floor((ev.clientY-r.top)*c.height/r.height/sc))};drawMap();drawSection();drawHistory()};
}
const fmt=v=>v==null||!isFinite(v)?"–":Math.abs(v)>=1000?v.toFixed(0):Math.abs(v)>=10?v.toFixed(1):v.toFixed(2);
const BANDS=["#f4d35e","#ee964b","#a7c957","#6a994e","#83c5be","#5e60ce","#c77dff","#e07a5f","#81b29a","#f2cc8f"];
function drawSection(){
 const c=$("sec");c.width=c.parentElement.clientWidth-24;const ctx=c.getContext("2d");ctx.clearRect(0,0,c.width,c.height);
 if(!line)line={dir:$("dir").value,i:Math.floor(D.nx/2),j:Math.floor(D.ny/2)};
 const h=D.horizons[H],n=h.section_count,sec=dec(h.section),N=line.dir==="x"?D.nx:D.ny,cells=D.nx*D.ny;
 const raw=(s,p)=>sec[s*cells+(line.dir==="x"?idx(p,line.j):idx(line.i,p))];
 const fi=+$("flat").value-H, flat=fi>=0&&fi<n, val=(s,p)=>raw(s,p)-(flat?raw(fi,p):0);
 // vertical range fixed over all horizons so playback does not jump
 let lo=Infinity,hi=-Infinity;if(flat){for(let s=0;s<n;s++)for(let p=0;p<N;p++){const v=val(s,p);if(v<lo)lo=v;if(v>hi)hi=v}}else for(const hh of D.horizons){const s2=dec(hh.section);for(let s=0;s<hh.section_count;s++)for(let p=0;p<N;p++){const v=s2[s*cells+(line.dir==="x"?idx(p,line.j):idx(line.i,p))];if(v<lo)lo=v;if(v>hi)hi=v}hi=Math.max(hi,hh.sea_level)}
 hi+=0.05*(hi-lo||1);lo-=0.1*(hi-lo||1);const W=c.width-50,Ht=c.height-25,X=p=>45+p*W/Math.max(1,N-1),Y=v=>5+(hi-v)*Ht/(hi-lo);
 const sl=flat?NaN:h.sea_level;ctx.fillStyle="#cfe8f3";if(!flat){ctx.beginPath();ctx.moveTo(X(0),Y(sl));for(let p=0;p<N;p++)ctx.lineTo(X(p),Y(Math.min(sl,val(0,p))));ctx.lineTo(X(N-1),Y(sl));ctx.fill()}
 const por=$("seccol").value==="porosity"&&h.porosity_section?dec(h.porosity_section):null;
 if(por){ctx.fillStyle="#bdbdbd";ctx.beginPath();for(let p=0;p<N;p++)ctx.lineTo(X(p),Y(val(n-1,p)));ctx.lineTo(X(N-1),Y(lo));ctx.lineTo(X(0),Y(lo));ctx.closePath();ctx.fill();
  for(let s=0;s<n-1;s++)for(let p=0;p<N-1;p++){const v=por[s*cells+(line.dir==="x"?idx(p,line.j):idx(line.i,p))];ctx.fillStyle=`rgb(${color("seq",0.7-(isFinite(v)?v:NaN),0,0.7)})`;
   ctx.beginPath();ctx.moveTo(X(p),Y(val(s,p)));ctx.lineTo(X(p+1),Y(val(s,p+1)));ctx.lineTo(X(p+1),Y(val(s+1,p+1)));ctx.lineTo(X(p),Y(val(s+1,p)));ctx.closePath();ctx.fill()}}
 else for(let s=0;s<n;s++){ctx.fillStyle=s===n-1?"#bdbdbd":BANDS[(H+s)%BANDS.length];ctx.beginPath();for(let p=0;p<N;p++)ctx.lineTo(X(p),Y(val(s,p)));
  if(s<n-1){for(let p=N-1;p>=0;p--)ctx.lineTo(X(p),Y(val(s+1,p)))}else{ctx.lineTo(X(N-1),Y(lo));ctx.lineTo(X(0),Y(lo))}ctx.closePath();ctx.fill()}
 ctx.strokeStyle="rgba(0,0,0,.45)";ctx.lineWidth=1;for(let s=0;s<n;s++){ctx.beginPath();for(let p=0;p<N;p++)ctx.lineTo(X(p),Y(val(s,p)));ctx.stroke()}
 if(!flat){ctx.strokeStyle="#1565c0";ctx.setLineDash([5,4]);ctx.beginPath();ctx.moveTo(X(0),Y(sl));ctx.lineTo(X(N-1),Y(sl));ctx.stroke();ctx.setLineDash([])}
 ctx.fillStyle="#555";ctx.font="11px sans-serif";for(let t=0;t<=4;t++){const v=lo+(hi-lo)*t/4;ctx.fillText(fmt(v),2,Y(v)+4)}
 ctx.fillText(`${line.dir==="x"?"x":"y"} →`,X(N-1)-30,c.height-4);
 $("secinfo").textContent=`${h.name}, ${fmt(h.age)} Ma${por?" · porosity: light 0.7, dark 0":""}${flat?" · flattened on "+D.horizons[+$("flat").value].name:""} · ${line.dir==="x"?"row y = "+fmt(D.y_origin+line.j*D.cellside):"column x = "+fmt(D.x_origin+line.i*D.cellside)} m`;
}
function drawHistory(){
 const c=$("hist");c.width=c.parentElement.clientWidth-24;const ctx=c.getContext("2d");ctx.clearRect(0,0,c.width,c.height);
 if(!line)return;const at=idx(line.i,line.j),tect=D.global.tectonic?dec(D.global.tectonic)[at]:null,pts=[];
 D.horizons.forEach(h=>{const g=k=>h.maps[k]?dec(h.maps[k])[at]:null;pts.push({age:h.age,wd:g("water_depth"),p10:g("p10"),p90:g("p90"),ts:tect==null?null:tect-g("subsidence")})});
 const vals=pts.flatMap(p=>[p.wd,p.p10,p.p90,p.ts]).filter(v=>v!=null&&isFinite(v));let lo=Math.min(0,...vals),hi=Math.max(...vals);hi+=0.05*(hi-lo||1);
 const amax=Math.max(...pts.map(p=>p.age))||1,W=c.width-60,Ht=c.height-30,X=a=>50+(amax-a)*W/amax,Y=v=>8+(v-lo)*Ht/(hi-lo||1);
 ctx.strokeStyle="#ddd";ctx.fillStyle="#555";ctx.font="11px sans-serif";for(let t=0;t<=4;t++){const v=lo+(hi-lo)*t/4;ctx.beginPath();ctx.moveTo(50,Y(v));ctx.lineTo(c.width-10,Y(v));ctx.stroke();ctx.fillText(fmt(v),2,Y(v)+4)}
 for(const p of pts)ctx.fillText(fmt(p.age),X(p.age)-8,c.height-4);
 ctx.fillText("depth, m ↓",54,18);
 const series=(key,col)=>{ctx.strokeStyle=col;ctx.fillStyle=col;ctx.lineWidth=1.5;ctx.beginPath();pts.forEach((p,k)=>{if(p[key]==null)return;k?ctx.lineTo(X(p.age),Y(p[key])):ctx.moveTo(X(p.age),Y(p[key]))});ctx.stroke();
  pts.forEach(p=>{if(p[key]==null)return;ctx.beginPath();ctx.arc(X(p.age),Y(p[key]),3,0,7);ctx.fill()})};
 ctx.strokeStyle="#1565c0";pts.forEach(p=>{if(p.p10==null)return;ctx.beginPath();ctx.moveTo(X(p.age),Y(p.p10));ctx.lineTo(X(p.age),Y(p.p90));ctx.stroke()});
 series("ts","#c62828");series("wd","#1565c0");
 ctx.fillStyle="#555";ctx.fillText("Ma →",c.width-34,c.height-16);
}
function drawHorizons(){
 $("hlist").innerHTML="";D.horizons.forEach((h,k)=>{const d=document.createElement("div");d.className=k===H?"on":"";d.innerHTML=`<span>${h.name}</span><small>${fmt(h.age)} Ma</small>`;d.onclick=()=>{H=k;refresh()};$("hlist").appendChild(d)});
}
function drawStats(){
 const h=D.horizons[H],wd=grid("water_depth"),[lo,hi]=range(wd),sd=grid("sd");let ms=0;for(const v of sd)ms+=v;ms/=sd.length;
 const st=[["Age",fmt(h.age)+" Ma"],["Sea level vs present",fmt(h.sea_level)+" m"],["Water depth min",fmt(lo)+" m"],["Water depth max",fmt(hi)+" m"],["Shelf-edge depth (median)",h.edge_depth==null?"none found":fmt(h.edge_depth)+" m"],["Mean uncertainty (sd)",fmt(ms)+" m"],["Monte Carlo runs",D.realizations||"off"]];
 $("stats").innerHTML=st.map(s=>`<div class="stat"><span>${s[0]}</span><b>${s[1]}</b></div>`).join("")+
  (h.edge_depth!=null&&h.edge_depth<-5?`<div class="note">The shelf edge is above sea level: elastic thickness may be too large, or sea level or subsidence off.</div>`:"");
 const rows=h.controls;$("ctl").innerHTML=rows.length?`<table><tr><th>Name</th><th>Backstrip</th><th>Target</th><th>Final</th></tr>${rows.map(r=>`<tr><td>${r.name}</td><td>${fmt(r.backstrip)}</td><td>${r.observed!=null?fmt(r.observed):`${fmt(r.min)}–${fmt(r.max)}`}</td><td>${fmt(r.final)}</td></tr>`).join("")}</table>`:`<div class="note">No observations on this horizon.</div>`;
}
function fillSettings(){
 const s=D.settings;$("isostasy").value=s.isostasy;$("te").value=+s.elastic_thickness_km.toFixed(3);$("telabel").textContent=s.te_map?"Te map mean, km":"Elastic thickness, km";$("rhom").value=s.mantle_density;$("rhow").value=s.water_density;
 $("subscale").value=s.subsidence_scale;$("range").value=s.kriging_range;$("merr").value=s.model_error;$("slope").value=s.shelf_slope;
 $("qf").value=s.quick.fraction;$("qs").value=s.quick.structure_scale;$("qi").value=s.quick.isopach_max;
 $("thermalbox").style.display=s.thermal&&s.thermal.model==="mckenzie"?"":"none";
 if(s.thermal){$("rift").value=s.thermal.rift_age;$("beta").value=s.thermal.beta??"auto"}
 const h=D.horizons[H];$("sl").value=h.sea_level;$("sllabel").textContent=h.sea_level_map?"Sea level then (map mean), m":"Sea level then, m";$("pin").value=h.shelf_edge_depth??"";
}
function refresh(){drawHorizons();fillSettings();drawMap();drawSection();drawStats();drawHistory()}
function load(d){D=d;if(H>=D.horizons.length)H=D.horizons.length-1;$("title").textContent=D.title;$("mode").textContent=D.live?"live app":"report";
 const fv=$("flat").value;$("flat").innerHTML=`<option value="-1">not flattened</option>`+D.horizons.map((h,k)=>`<option value="${k}">flatten on ${h.name}</option>`).join("");$("flat").value=fv||"-1";
 $("layer").innerHTML=LAYERS.filter(l=>l[0].startsWith("g:")?D.global[l[0].slice(2)]:D.horizons[0].maps[l[0]]).map(l=>`<option value="${l[0]}">${l[1]}</option>`).join("");
 if(first){H=Math.max(1,D.horizons.length-2);first=false}refresh();$("status").textContent=D.live?"Ready":"Read-only report"}
function current(){
 const hs=D.horizons.map(h=>({sea_level:h.sea_level,shelf_edge_depth:h.shelf_edge_depth}));
 return{isostasy:$("isostasy").value,elastic_thickness_km:+$("te").value,mantle_density:+$("rhom").value,water_density:+$("rhow").value,
  subsidence_scale:+$("subscale").value,kriging_range:+$("range").value,model_error:+$("merr").value,shelf_slope:+$("slope").value,
  thermal:D.settings.thermal?{rift_age:+$("rift").value,beta:$("beta").value}:null,
  quick:{fraction:+$("qf").value,structure_scale:+$("qs").value,isopach_max:+$("qi").value},horizons:hs}
}
async function post(url,body){const r=await fetch(url,{method:"POST",headers:{"Content-Type":"application/json"},body:JSON.stringify(body)});const j=await r.json();if(!r.ok)throw new Error(j.error||r.status);return j}
async function recompute(extra){
 if(!D.live)return;const body={...current(),...(extra||{})};if(busy){pending=body;return}
 busy=true;$("status").textContent="Computing…";const t0=performance.now();
 try{const res=await post("/api/compute",body),layer=$("layer").value;load(res);if([...$("layer").options].some(o=>o.value===layer))$("layer").value=layer;drawMap();$("status").textContent=`Updated in ${((performance.now()-t0)/1000).toFixed(1)} s`}
 catch(e){$("status").textContent="Error: "+e.message}
 busy=false;if(pending){const p=pending;pending=null;recompute(p)}
}
function wire(){
 for(const id of ["isostasy","te","rhom","rhow","subscale","range","merr","slope","rift","beta","qf","qs","qi"])$(id).addEventListener("change",()=>recompute());
 $("sl").addEventListener("change",()=>{D.horizons[H].sea_level=+$("sl").value;recompute()});
 $("pin").addEventListener("change",()=>{const v=$("pin").value;D.horizons[H].shelf_edge_depth=v===""?null:+v;recompute()});
 $("layer").onchange=drawMap;$("showedge").onchange=drawMap;$("showctl").onchange=drawMap;
 $("flat").onchange=drawSection;$("seccol").onchange=drawSection;
 $("dir").onchange=()=>{line.dir=$("dir").value;drawMap();drawSection()};
 $("play").onclick=()=>{if(playing){clearInterval(playing);playing=null;$("play").textContent="▶ Play through time";return}
  H=D.horizons.length-1;$("play").textContent="■ Stop";refresh();playing=setInterval(()=>{if(H===0){clearInterval(playing);playing=null;$("play").textContent="▶ Play through time";return}H--;refresh()},900)};
 $("unc").onclick=()=>recompute({uncertainty:true});
 $("save").onclick=()=>showTab("output");
 $("tosetup").onclick=()=>{syncForm();$("savemsg").textContent="Copied to the setup: save the .toml on the Input tab to keep it."};
 window.addEventListener("resize",()=>{drawSection();drawHistory()});
}
// ---------------------------------------------------------------- GUI: tabs, input, output
let F=null,TOML="",META=null,SEC="project",HSEL=0,dirty=false,tomlTimer=null,lastDir="",MB=null;
const KIND=new WeakMap();
const BS=String.fromCharCode(92);
function el(t,p,...k){const e=document.createElement(t);if(p)for(const[a,v]of Object.entries(p)){if(v==null)continue;if(a==="class")e.className=v;else if(a==="text")e.textContent=v;else if(a==="html")e.innerHTML=v;else if(a.startsWith("on"))e.addEventListener(a.slice(2),v);else if(a==="style")e.style.cssText=v;else e.setAttribute(a,v)}for(const c of k.flat())if(c!=null&&c!==false)e.append(c.nodeType?c:document.createTextNode(String(c)));return e}
const esc=s=>String(s).replace(/[&<>"]/g,c=>({"&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;"}[c]));
const dirOf=p=>{const i=Math.max(p.lastIndexOf("/"),p.lastIndexOf(BS));return i>0?p.slice(0,i):p};
const sep=p=>p.indexOf("/")<0&&p.indexOf(BS)>=0?BS:"/";
const size=n=>n>1e6?(n/1e6).toFixed(1)+" MB":n>1e3?(n/1e3).toFixed(0)+" kB":n+" B";
function setMsg(id,t,cls){const m=$(id);m.textContent=t||"";m.className="msg"+(cls?" "+cls:"")}
function changed(){dirty=true;$("dirty").textContent="● unsaved";clearTimeout(tomlTimer);tomlTimer=setTimeout(showToml,250);navCounts()}
function setPath(){$("tomlpath").textContent=TOML?TOML:"(not saved yet)";$("dirty").textContent=dirty?"● unsaved":""}
async function showToml(){try{const r=await post("/api/form/toml",{form:F,path:TOML});$("tomltext").textContent=r.text}catch(e){$("tomltext").textContent="⚠ "+e.message}}
function showTab(t){for(const b of document.querySelectorAll("#tabs button"))b.classList.toggle("on",b.dataset.tab===t);
 for(const id of ["input","proc","output"])$("tab-"+id).classList.toggle("on",id===t);
 if(t==="proc"&&D)refresh();if(t==="output")fillOutput()}

// ---- fields
function row(label,ctl,help){return el("div",{class:"f",title:help||null},el("span",{text:label}),ctl)}
function numIn(obj,key,o={}){const i=el("input",{type:"number",step:o.step||"any",placeholder:o.ph??""});if(typeof obj[key]==="number")i.value=obj[key];
 i.onchange=()=>{if(i.value==="")delete obj[key];else obj[key]=o.int?parseInt(i.value):parseFloat(i.value);changed();o.after&&o.after()};return i}
function txtIn(obj,key,o={}){const i=el("input",{type:"text",placeholder:o.ph??""});i.value=obj[key]??"";
 i.oninput=()=>{if(i.value==="")delete obj[key];else obj[key]=i.value;changed();o.after&&o.after()};return i}
function selIn(obj,key,opts,o={}){const s=el("select");for(const[v,l]of opts)s.append(el("option",{value:v,text:l}));s.value=obj[key]??(o.def??"");
 s.onchange=()=>{if(s.value==="")delete obj[key];else obj[key]=s.value;changed();o.after&&o.after()};return s}
const num=(obj,key,label,o={})=>row(label,numIn(obj,key,o),o.help);
function pathIn(obj,key,mode,o={}){const i=el("input",{type:"text",class:"path",placeholder:o.ph||"path to the file"});i.value=obj[key]||"";
 const set=p=>{i.value=p;if(p)obj[key]=p;else delete obj[key];changed();o.after&&o.after()};
 i.onchange=()=>set(i.value);
 return el("span",{class:"ctl",style:"flex:1"},i,el("button",{text:"Browse…",onclick:()=>openBrowser({mode,start:i.value,title:o.title,ext:o.ext},set)}))}

// A map entry: not set / constant / a file in one of the common map formats
function mapField(obj,key,label,o={}){
 const wrap=el("div",{class:"mapf"});
 const draw=()=>{wrap.innerHTML="";const v=obj[key];
  const extra=o.extra||[];
  const kind=v===undefined?"":typeof v==="number"?"const":typeof v==="string"?v:(v.format||"file");
  const opts=[];if(!o.required)opts.push(["",o.unset||"Not set"]);for(const e of extra)opts.push(e);
  if(o.constant!==false)opts.push(["const","Constant value"]);opts.push(["file","Map file, detect the format"]);
  for(const[f,l]of Object.entries(META.formats))opts.push([f,"Map file: "+l]);
  const s=el("select");for(const[a,b]of opts)s.append(el("option",{value:a,text:b}));s.value=kind;
  s.onchange=()=>{const k=s.value,prev=obj[key];
   if(k==="")delete obj[key];
   else if(k==="const")obj[key]=typeof prev==="number"?prev:(o.def??0);
   else if(extra.some(e=>e[0]===k))obj[key]=k;
   else{const f=prev&&typeof prev==="object"?prev.file:"";obj[key]={file:f||""};if(k!=="file")obj[key].format=k;if(prev&&prev.z_factor)obj[key].z_factor=prev.z_factor}
   changed();draw()};
  const ctl=el("div",{class:"ctl"},s);
  if(kind==="const"){ctl.append(numIn(obj,key,{}),el("span",{class:"ghost",text:o.unit||""}));wrap.append(row(label,ctl,o.help));return}
  if(v&&typeof v==="object"){
   const pv=el("div",{class:"pv"});
   const zf=el("input",{type:"number",class:"zf",step:"any",title:"Multiply the values: −1 turns depths into elevations and back"});zf.value=v.z_factor??1;
   zf.onchange=()=>{const x=parseFloat(zf.value);if(!x||x===1)delete v.z_factor;else v.z_factor=x;changed()};
   const fl=el("div",{class:"ctl"},pathIn(v,"file","file",{title:label}),el("span",{class:"ghost",text:"×",title:zf.title}),zf,el("button",{text:"Preview",onclick:()=>previewMap(v,pv)}));
   wrap.append(row(label,el("div",{class:"stack"},ctl,fl,pv),o.help));return}
  wrap.append(row(label,ctl,o.help))};
 draw();return wrap}

async function previewMap(spec,box){
 if(!spec.file){box.textContent="Choose a file first.";return}
 box.textContent="Reading…";
 try{const r=await post("/api/map/preview",{spec,project:F.project||{}});box.innerHTML="";const c=el("canvas");box.append(c);
  if(r.thumb){const t=r.thumb,a=dec(t.data),sc=Math.max(1,Math.floor(150/Math.max(t.nx,t.ny)));c.width=t.nx*sc;c.height=t.ny*sc;
   const ctx=c.getContext("2d"),img=ctx.createImageData(t.nx,t.ny),[lo,hi]=range(a);
   for(let i=0;i<t.nx;i++)for(let j=0;j<t.ny;j++){const p=((t.ny-1-j)*t.nx+i)*4,col=color("seq",a[i*t.ny+j],lo,hi);img.data[p]=col[0];img.data[p+1]=col[1];img.data[p+2]=col[2];img.data[p+3]=255}
   const off=el("canvas");off.width=t.nx;off.height=t.ny;off.getContext("2d").putImageData(img,0,0);ctx.imageSmoothingEnabled=false;ctx.drawImage(off,0,0,c.width,c.height)}
  else{c.width=150;c.height=150;const ctx=c.getContext("2d"),P=r.points,xs=P.map(p=>p[0]),ys=P.map(p=>p[1]),[lo,hi]=range(P.map(p=>p[2]));
   const x0=Math.min(...xs),y0=Math.min(...ys),s=146/Math.max(Math.max(...xs)-x0,Math.max(...ys)-y0,1e-9);
   for(const p of P){ctx.fillStyle=`rgb(${color("seq",p[2],lo,hi)})`;ctx.fillRect(2+(p[0]-x0)*s,148-(p[1]-y0)*s,2,2)}}
  const L=[r.label,r.kind==="grid"?`${r.nx} × ${r.ny} nodes`:`${r.count} points`,`values ${fmt(r.min)} to ${fmt(r.max)}`];
  if(r.x)L.push(`x ${fmt(r.x[0])} to ${fmt(r.x[1])}, y ${fmt(r.y[0])} to ${fmt(r.y[1])}`);
  L.push(r.model?`On the model grid: ${r.model.nx} × ${r.model.ny} nodes from (${fmt(r.model.x0)}, ${fmt(r.model.y0)})`:`⚠ ${r.model_error}`);
  box.append(el("div",{html:L.map(esc).join("<br>")}))}
 catch(e){box.textContent="⚠ "+e.message}}

// ---- sections
const SECTIONS=[["project","Project & grid"],["horizons","Horizons"],["lithologies","Lithologies"],["sea","Sea level"],["isostasy","Isostasy"],["thermal","Tectonic subsidence"],["controls","Observations"],["facies","Facies maps"],["ties","Ties & uncertainty"]];
function navCounts(){const c={horizons:(F.horizons||[]).length,lithologies:(F.lithologies||[]).length||"",controls:(F.controls||[]).length||"",facies:(F.facies||[]).length||""};
 for(const[k]of SECTIONS){const e=$("cnt-"+k);if(e)e.textContent=c[k]??""}}
function renderNav(){const n=$("secnav");n.innerHTML="";for(const[k,l]of SECTIONS)n.append(el("button",{class:k===SEC?"on":"",onclick:()=>{SEC=k;renderNav();renderSection()}},el("span",{text:l}),el("span",{class:"cnt",id:"cnt-"+k})));navCounts()}
function renderSection(){const b=$("secbody");b.innerHTML="";({project:secProject,horizons:secHorizons,lithologies:secLith,sea:secSea,isostasy:secIso,thermal:secThermal,controls:secControls,facies:secFacies,ties:secTies})[SEC](b)}
const head=(b,t,h)=>b.append(el("h3",{text:t}),el("p",{class:"help",text:h}));
const lithNames=()=>[...new Set([...Object.keys(META.lithologies),...(F.lithologies||[]).map(l=>l.name).filter(Boolean)])];
const horizonNames=()=>(F.horizons||[]).map((h,k)=>h.name||`horizon ${k+1}`);

function secProject(b){const p=F.project=F.project||{};
 head(b,"Project and model grid","The grid every map is put on. Leave the origin and size blank to take them from the first horizon's map. Maps with coordinates (SedArch_v1 .grid, ESRI, Surfer, ZMAP+, IRAP, X Y Z points) are resampled onto this grid; plain text and NumPy grids must already have its size.");
 b.append(row("Title",txtIn(p,"title")),num(p,"cellside","Cell size, m",{help:"Required"}),
  num(p,"x_origin","X of node (0, 0), m",{ph:"from the first map"}),num(p,"y_origin","Y of node (0, 0), m",{ph:"from the first map"}),
  num(p,"nx","Nodes along x",{int:true,ph:"from the first map"}),num(p,"ny","Nodes along y",{int:true,ph:"from the first map"}),
  num(p,"sublayers","Decompaction sublayers per interval",{int:true,ph:"20"}),
  row("Output folder",pathIn(p,"output","dir",{ph:"default: <setup name>_out next to the .toml",title:"Output folder"})))}

function secHorizons(b){const HZ=F.horizons=F.horizons||[];if(HSEL>=HZ.length)HSEL=HZ.length-1;if(HSEL<0)HSEL=0;
 head(b,"Horizons","Youngest (the present seabed) first, oldest (the base, e.g. top basement) last. Each horizon except the base carries the lithology of the interval below it.");
 const list=el("div",{class:"hl"});HZ.forEach((h,k)=>list.append(el("div",{class:k===HSEL?"on":"",onclick:()=>{HSEL=k;renderSection()}},el("span",{text:h.name||`horizon ${k+1}`}),el("small",{text:h.age!=null?fmt(h.age)+" Ma":""}))));
 const mv=d=>{const j=HSEL+d;if(j<0||j>=HZ.length)return;[HZ[HSEL],HZ[j]]=[HZ[j],HZ[HSEL]];HSEL=j;changed();renderSection()};
 const btns=el("div",{class:"row"},
  el("button",{text:"+ Add below",onclick:()=>{const a=HZ[HSEL]?.age??0;HZ.splice(HSEL+1,0,{name:"horizon"+(HZ.length+1),age:a+1,lithology:{shale:1}});HSEL++;changed();renderSection()}}),
  el("button",{text:"↑",title:"Move up",onclick:()=>mv(-1)}),el("button",{text:"↓",title:"Move down",onclick:()=>mv(1)}),
  el("button",{class:"del",text:"Delete",onclick:()=>{if(HZ.length<=2)return alert("Keep at least two horizons: the seabed and one below.");HZ.splice(HSEL,1);HSEL=Math.max(0,HSEL-1);changed();renderSection()}}));
 const ed=el("div"),h=HZ[HSEL];
 if(h){const base=HSEL===HZ.length-1,sk=("elevation" in h)?"elevation":"depth";
  const ss=el("select");ss.append(el("option",{value:"depth",text:"Depth, m, positive down"}),el("option",{value:"elevation",text:"Elevation, m, positive up"}));ss.value=sk;
  ss.onchange=()=>{const v=h[sk];delete h[sk];if(v!==undefined)h[ss.value]=v;changed();renderSection()};
  ed.append(row("Name",txtIn(h,"name",{after:()=>{list.children[HSEL].firstChild.textContent=h.name||""}})),
   num(h,"age","Age, Ma",{after:()=>{list.children[HSEL].lastChild.textContent=h.age!=null?fmt(h.age)+" Ma":""}}),
   row("Present-day surface given as",ss),
   mapField(h,sk,"Present-day surface map",{required:!!h[sk],constant:false,unset:"Choose a map"}),
   mapField(h,"sea_level","Sea level then, m above present",{unset:"From the sea-level curve, or 0",unit:"m"}));
  if(!base){const L=h.lithology=h.lithology||{};const sub=el("div",{class:"sub"},el("h4",{text:"Lithology of the interval below: solid fractions (normalised)"}));
   for(const n of Object.keys(L))sub.append(el("div",{class:"lithrow"},mapField(L,n,n,{required:true,def:0.5}),el("button",{class:"del",text:"×",title:"Remove",onclick:()=>{delete L[n];changed();renderSection()}})));
   const free=lithNames().filter(n=>!(n in L));
   if(free.length){const s=el("select");for(const n of free)s.append(el("option",{value:n,text:n}));
    sub.append(el("div",{class:"ctl"},s,el("button",{text:"+ Add lithology",onclick:()=>{L[s.value]=0.5;changed();renderSection()}})))}
   ed.append(sub)}
  else ed.append(el("p",{class:"help",text:"The base: there is no interval below it, so no lithology."}));
  ed.append(el("div",{class:"sub"},el("h4",{text:"Optional"}),
   mapField(h,"subsidence","Tectonic subsidence since this age, m",{unit:"m",help:"Overrides the thermal model for this horizon"}),
   mapField(h,"dynamic_topography","Dynamic topography then − now, m",{unit:"m",help:"Positive: the surface stood higher, so the water was shallower"}),
   num(h,"shelf_edge_depth","Pin the shelf edge at water depth, m",{ph:"off"})))}
 b.append(el("div",{class:"split"},el("div",{},list,btns),ed))}

function secLith(b){const L=F.lithologies=F.lithologies||[];
 head(b,"Lithologies","Compaction follows Athy's law, φ = φ0 · exp(−z / c). The built-in lithologies are below; add your own, or override a built-in by giving its name. A porosity–depth file from wells (depth, porosity per line) can be fitted.");
 const t=el("table",{class:"tt"},el("tr",{},el("th",{text:"Built in"}),el("th",{text:"φ0"}),el("th",{text:"c, m"}),el("th",{text:"Grain kg/m³"})));
 for(const[n,v]of Object.entries(META.lithologies))t.append(el("tr",{},el("td",{text:n}),el("td",{text:v[0].toFixed(3)}),el("td",{text:v[0]?v[1].toFixed(0):"–"}),el("td",{text:v[2].toFixed(0)})));
 b.append(el("details",{},el("summary",{text:`Built-in lithologies (${Object.keys(META.lithologies).length})`}),t));
 L.forEach((l,k)=>{const fit=el("div",{class:"note"});
  b.append(el("div",{class:"sub"},el("h4",{},el("span",{text:l.name||"lithology"}),el("button",{class:"del",text:"Delete",onclick:()=>{L.splice(k,1);changed();renderSection()}})),
   row("Name",txtIn(l,"name")),num(l,"surface_porosity","Surface porosity φ0, fraction"),num(l,"decay_length","Decay length c, m"),num(l,"grain_density","Grain density, kg/m³"),
   row("Porosity–depth data (optional)",el("span",{class:"ctl",style:"flex:1"},pathIn(l,"porosity_data","file",{title:"Porosity–depth data"}),
    el("button",{text:"Fit",onclick:async()=>{if(!l.porosity_data)return fit.textContent="Choose a file first.";fit.textContent="Fitting…";
     try{const r=await post("/api/fit",{path:l.porosity_data}),e=r.fits.exponential,li=r.fits.linear,t2=r.fits.two_term;
      fit.innerHTML=`Exponential: φ = ${e.phi0.toFixed(3)} exp(−z / ${e.c.toFixed(0)}), R² ${e.r2.toFixed(3)}<br>Linear: φ = ${li.phi0.toFixed(3)} − z / ${li.c.toFixed(0)}, R² ${li.r2.toFixed(3)}<br>Two-term: R² ${t2.r2.toFixed(3)}  (${r.depth.length} points)`;
      fit.append(el("div",{class:"row"},el("button",{text:"Use the exponential fit",onclick:()=>{l.surface_porosity=+e.phi0.toFixed(4);l.decay_length=Math.round(e.c);changed();renderSection()}})))}
     catch(err){fit.textContent="⚠ "+err.message}}}))),fit))});
 b.append(el("div",{class:"row"},el("button",{text:"+ Add lithology",onclick:()=>{L.push({name:"rock"+(L.length+1),surface_porosity:0.5,decay_length:2000,grain_density:2650});changed();renderSection()}})))}

function secSea(b){const S=F.sea_level=F.sea_level||{};
 head(b,"Sea level","Each horizon can have its own sea level (number or map, under Horizons). Horizons without one take it from this curve at their age: a text file of 'age_Ma level_m' lines, any published eustatic curve or a regional one.");
 b.append(row("Sea-level curve file",pathIn(S,"curve","file",{title:"Sea-level curve"})));
 const t=el("table",{class:"tt"},el("tr",{},el("th",{text:"Horizon"}),el("th",{text:"Age, Ma"}),el("th",{text:"Own sea level"})));
 (F.horizons||[]).forEach(h=>t.append(el("tr",{},el("td",{text:h.name||""}),el("td",{text:h.age??""}),el("td",{text:h.sea_level===undefined?"from curve":typeof h.sea_level==="number"?h.sea_level+" m":"map"}))));
 b.append(t)}

function secIso(b){const I=F.isostasy=F.isostasy||{};
 head(b,"Isostasy","How the crust responds to the sediment and water load. Airy is local; flexural spreads the load through an elastic plate of thickness Te, which can be a map.");
 b.append(row("Mode",selIn(I,"mode",[["airy","Airy (local)"],["flexural","Flexural (elastic plate)"],["none","None"]],{def:"airy"})),
  num(I,"mantle_density","Mantle density, kg/m³",{ph:"3330"}),num(I,"water_density","Water density, kg/m³",{ph:"1030"}),
  mapField(I,"elastic_thickness","Elastic thickness Te, m",{unset:"10000 m",def:10000,unit:"m"}),
  el("details",{},el("summary",{text:"Plate constants"}),num(I,"youngs_modulus","Young's modulus, Pa",{ph:"7e10"}),num(I,"poisson","Poisson's ratio",{ph:"0.25"})))}

function secThermal(b){
 head(b,"Tectonic subsidence","The tectonic subsidence since each horizon's age. Use a rift model, oceanic age–depth, or give subsidence maps on the horizons.");
 const T=F.thermal,m=T?T.model||"mckenzie":"";
 const s=el("select");for(const[v,l]of [["","None (or subsidence maps on the horizons)"],["mckenzie","McKenzie rift: stretching factor β"],["gdh1","Oceanic crust: GDH1 age–depth"]])s.append(el("option",{value:v,text:l}));s.value=m;
 s.onchange=()=>{if(!s.value)delete F.thermal;else F.thermal=s.value==="mckenzie"?{model:"mckenzie",rift_age:100,beta:"auto"}:{model:"gdh1"};changed();renderSection()};
 b.append(row("Model",s));
 if(m==="mckenzie")b.append(num(T,"rift_age","End of rifting, Ma"),
  mapField(T,"beta","Stretching factor β",{required:true,extra:[["auto","Auto: find β in each column"]],def:1.5}),
  el("details",{},el("summary",{text:"Thermal constants (blank = default)"}),
   el("p",{class:"help",text:"Give E0, τ and the syn-rift factor outright, or the lithosphere they come from."}),
   num(T,"e0","E0, m",{ph:"3200"}),num(T,"tau","τ, Myr",{ph:"62.8"}),num(T,"synrift","Syn-rift factor, m",{ph:"4300"}),
   num(T,"lithosphere","Lithosphere thickness, m",{ph:"125000"}),num(T,"crust","Crust thickness, m",{ph:"35000"}),num(T,"alpha","Thermal expansion, 1/K",{ph:"3.28e-5"}),
   num(T,"mantle_temperature","Mantle temperature, °C",{ph:"1333"}),num(T,"diffusivity","Thermal diffusivity, m²/s",{ph:"8.04e-7"}),num(T,"crust_density","Crust density, kg/m³",{ph:"2800"})));
 if(m==="gdh1")b.append(mapField(T,"crust_age","Present age of the oceanic crust, Ma",{required:true}))}

function ctlKind(c){if(KIND.has(c))return KIND.get(c);return c.environment?"env":c.planktonic_percent!=null?"plank":(c.min!=null||c.max!=null)?"range":"value"}
function secControls(b){const C=F.controls=F.controls||[],hn=horizonNames();
 head(b,"Observations of paleo water depth","Wells, clinoforms or biofacies at a point. The backstrip is pulled to them, within their error or range. X and Y are in the grid's coordinates, m.");
 const env=Object.entries(META.environments).map(([k,v])=>[k,`${k.replace(/_/g," ")} (${v[0]} to ${v[1]} m)`]);
 const t=el("table",{class:"tt"},el("tr",{},...["Name","Horizon","X","Y","Kind","Value or range","",""].map(x=>el("th",{text:x}))));
 C.forEach((c,k)=>{const kind=ctlKind(c);
  const ks=el("select");for(const[v,l]of [["value","Depth ± sd"],["range","Depth range"],["env","Environment"],["plank","Planktonic %"]])ks.append(el("option",{value:v,text:l}));ks.value=kind;
  ks.onchange=()=>{for(const q of ["value","sd","min","max","environment","planktonic_percent"])delete c[q];KIND.set(c,ks.value);if(ks.value==="env")c.environment="shelf";changed();renderSection()};
  let v1,v2;
  if(kind==="value"){v1=numIn(c,"value",{ph:"m"});v2=numIn(c,"sd",{ph:"sd, m"})}
  else if(kind==="range"){v1=numIn(c,"min",{ph:"min, m"});v2=numIn(c,"max",{ph:"max, m"})}
  else if(kind==="env"){v1=selIn(c,"environment",env);v2=""}
  else{v1=numIn(c,"planktonic_percent",{ph:"% P"});v2=numIn(c,"sd",{ph:"sd, m"})}
  t.append(el("tr",{},el("td",{},txtIn(c,"name")),el("td",{},selIn(c,"horizon",hn.map(n=>[n,n]))),el("td",{},numIn(c,"x")),el("td",{},numIn(c,"y")),el("td",{},ks),el("td",{},v1),el("td",{},v2),
   el("td",{},el("button",{class:"del",text:"×",onclick:()=>{C.splice(k,1);changed();renderSection()}}))))});
 b.append(t,el("div",{class:"row"},
  el("button",{text:"+ Add observation",onclick:()=>{C.push({name:"W"+(C.length+1),horizon:hn[Math.min(1,hn.length-1)]||"",x:0,y:0,value:0,sd:15});changed();renderSection()}}),
  el("button",{text:"Paste rows…",onclick:()=>pasteControls()})))}
function pasteControls(){const t=prompt("One observation a line: name, horizon, x, y, depth, sd (commas or tabs)");if(!t)return;
 const C=F.controls=F.controls||[];for(const ln of t.split(/\r?\n/)){const p=ln.split(/[,;\t]+/).map(s=>s.trim());if(p.length<5||isNaN(+p[2]))continue;
  C.push({name:p[0],horizon:p[1],x:+p[2],y:+p[3],value:+p[4],sd:p[5]?+p[5]:15})}changed();renderSection()}

function secFacies(b){const FA=F.facies=F.facies||[],hn=horizonNames();
 head(b,"Facies maps","A map of facies codes on a horizon, and the water-depth range of each code. The result is clipped to the range of the facies at each cell.");
 const env=Object.keys(META.environments);
 FA.forEach((f,k)=>{const cl=f.classes=f.classes||{};
  const t=el("table",{class:"tt"},el("tr",{},...["Code","Range from","Min, m","Max, m",""].map(x=>el("th",{text:x}))));
  for(const code of Object.keys(cl)){const v=cl[code],isEnv=typeof v==="string";
   const ci=el("input",{type:"number",step:"1"});ci.value=code;ci.onchange=()=>{const n=ci.value;if(!n||n in cl)return;cl[n]=cl[code];delete cl[code];changed();renderSection()};
   const ks=el("select");ks.append(el("option",{value:"r",text:"Depths"}),el("option",{value:"e",text:"Environment"}));ks.value=isEnv?"e":"r";
   ks.onchange=()=>{cl[code]=ks.value==="e"?"shelf":[0,150];changed();renderSection()};
   let a,bb;if(isEnv){a=el("select");for(const e of env)a.append(el("option",{value:e,text:e.replace(/_/g," ")}));a.value=v;a.onchange=()=>{cl[code]=a.value;changed()};bb=""}
   else{a=el("input",{type:"number",step:"any"});a.value=v[0];a.onchange=()=>{v[0]=+a.value;changed()};bb=el("input",{type:"number",step:"any"});bb.value=v[1];bb.onchange=()=>{v[1]=+bb.value;changed()}}
   t.append(el("tr",{},el("td",{},ci),el("td",{},ks),el("td",{},a),el("td",{},bb),el("td",{},el("button",{class:"del",text:"×",onclick:()=>{delete cl[code];changed();renderSection()}}))))}
  b.append(el("div",{class:"sub"},el("h4",{},el("span",{text:`Facies map ${k+1}`}),el("button",{class:"del",text:"Delete",onclick:()=>{FA.splice(k,1);changed();renderSection()}})),
   row("Horizon",selIn(f,"horizon",hn.map(n=>[n,n]))),mapField(f,"map","Facies code map",{required:!!f.map,constant:false,unset:"Choose a map"}),t,
   el("div",{class:"row"},el("button",{text:"+ Add code",onclick:()=>{let n=1;while(n in cl)n++;cl[n]=[0,150];changed();renderSection()}}))))});
 b.append(el("div",{class:"row"},el("button",{text:"+ Add facies map",onclick:()=>{FA.push({horizon:hn[Math.min(1,hn.length-1)]||"",classes:{1:[0,150]}});changed();renderSection()}})))}

function secTies(b){const C=F.conditioning=F.conditioning||{},U=F.uncertainty=F.uncertainty||{};
 head(b,"Ties to observations and uncertainty","How far an observation's correction reaches, how much the backstrip itself is trusted, and the Monte Carlo spread of the inputs.");
 b.append(el("div",{class:"sub"},el("h4",{text:"Ties"}),num(C,"range","Kriging range, m",{ph:"5000"}),num(C,"model_error","Backstrip error sd, m",{ph:"50"}),num(C,"shelf_slope","Shelf-edge slope, °",{ph:"1"})),
  el("div",{class:"sub"},el("h4",{text:"Monte Carlo"}),num(U,"realizations","Runs (0 = off)",{int:true,ph:"0"}),num(U,"seed","Random seed",{int:true,ph:"1"}),
   num(U,"sea_level_sd","Sea level sd, m",{ph:"0"}),num(U,"porosity_sd","Surface porosity sd, relative",{ph:"0"}),num(U,"decay_sd","Decay length sd, relative",{ph:"0"}),
   num(U,"subsidence_sd","Subsidence sd, relative",{ph:"0"}),num(U,"elastic_thickness_sd","Te sd, relative",{ph:"0"}),num(U,"depth_sd","Horizon depth sd, m",{ph:"0"})))}

// ---- file browser
function openBrowser(o,cb){MB={...o,cb,sel:null};
 $("mtitle").textContent=o.title?(o.mode==="dir"?"Folder: ":o.mode==="save"?"Save: ":"File: ")+o.title:(o.mode==="dir"?"Choose a folder":o.mode==="save"?"Save the setup as":"Choose a file");
 $("msave").style.display=o.mode==="save"?"":"none";if(o.mode==="save")$("mname").value=o.name||"paleobathymetry.toml";
 $("mok").textContent=o.mode==="dir"?"Use this folder":o.mode==="save"?"Save":"Select";
 $("modal").classList.add("on");go(o.start?(o.mode==="dir"?o.start:dirOf(o.start)):(lastDir||(TOML?dirOf(TOML):META.cwd)),true)}
async function go(d,retry){try{const r=await post("/api/browse",{dir:d});MB.dir=r.dir;MB.parent=r.parent;lastDir=r.dir;$("mpath").value=r.dir;
 const L=$("mlist"),S=sep(r.dir),j=n=>r.dir.endsWith(S)?r.dir+n:r.dir+S+n;L.innerHTML="";
 for(const n of r.dirs)L.append(el("div",{onclick:()=>go(j(n))},el("span",{text:"📁 "+n})));
 if(MB.mode!=="dir")for(const f of r.files){if(MB.ext&&!MB.ext.some(x=>f.name.toLowerCase().endsWith(x)))continue;
  const it=el("div",{onclick:()=>{for(const c of L.children)c.classList.remove("sel");it.classList.add("sel");MB.sel=j(f.name);if(MB.mode==="save")$("mname").value=f.name},ondblclick:()=>finish(j(f.name))},el("span",{text:"📄 "+f.name}),el("small",{class:"ghost",text:size(f.size)}));L.append(it)}
 if(!L.children.length)L.append(el("div",{class:"ghost",text:"(empty)"}))}
 catch(e){if(retry)go(META.cwd,false);else alert(e.message)}}
function finish(p){$("modal").classList.remove("on");const cb=MB.cb;MB=null;cb(p)}
function okBrowser(){if(MB.mode==="dir")return finish(MB.dir);if(MB.mode==="save"){const n=$("mname").value.trim();if(!n)return;const S=sep(MB.dir);return finish(MB.dir.endsWith(S)?MB.dir+n:MB.dir+S+n)}if(MB.sel)finish(MB.sel)}

// ---- toolbar
async function loadToml(p){try{const r=await post("/api/form/load",{path:p});F=r.form;TOML=r.toml;dirty=false;HSEL=0;setPath();renderNav();renderSection();showToml();setMsg("inmsg","Opened "+TOML,"ok")}catch(e){setMsg("inmsg","⚠ "+e.message,"err")}}
async function saveToml(p){try{const r=await post("/api/form/save",{path:p,form:F});TOML=r.toml;dirty=false;setPath();setMsg("inmsg","Saved "+TOML,"ok")}catch(e){setMsg("inmsg","⚠ "+e.message,"err")}}
const saveAs=()=>openBrowser({mode:"save",ext:[".toml"],name:TOML?TOML.slice(dirOf(TOML).length+1):"paleobathymetry.toml"},saveToml);
async function checkForm(){try{const r=await post("/api/check",{form:F,toml:TOML});
 setMsg("inmsg",`✓ Inputs read: grid ${r.nx} × ${r.ny} nodes of ${fmt(r.cellside)} m from (${fmt(r.x_origin)}, ${fmt(r.y_origin)}), ${r.horizons.length} horizons (${r.horizons.join(", ")}). Output: ${r.output}`,"ok");return true}
 catch(e){setMsg("inmsg","⚠ "+e.message,"err");return false}}
async function runForm(){$("status").textContent="Running…";setMsg("inmsg","Running the backstrip…");
 try{const t0=performance.now(),r=await post("/api/run",{form:F,toml:TOML});
  $("noresult").style.display="none";$("procmain").style.display="";showTab("proc");first=true;line=null;load(r);
  $("status").textContent=`Ran in ${((performance.now()-t0)/1000).toFixed(1)} s`;setMsg("inmsg","")}
 catch(e){setMsg("inmsg","⚠ "+e.message,"err");$("status").textContent="Input error";showTab("input")}}

// ---- output
function fillOutput(){
 if(!$("ogroups").children.length)for(const[k,l]of Object.entries(META.groups))$("ogroups").append(el("label",{class:"chk"},el("input",{type:"checkbox",value:k,checked:""}),el("span",{text:l})));
 if(D&&!$("ofolder").value)$("ofolder").value=D.settings.output;
 const n=(F.uncertainty||{}).realizations||0;$("ounc").disabled=!n;if(!n)$("ounc").checked=false;else if(!$("ounc").dataset.touched)$("ounc").checked=true;
 $("ounclabel").textContent=n?`Monte Carlo uncertainty, ${n} runs (P10/P90; slower)`:"Monte Carlo uncertainty: set the runs under Input → Ties & uncertainty";
 $("owrite").disabled=!D;if(!D)setMsg("omsg","Run the backstrip first (Input tab).")}
async function writeOutputs(){const include=[...$("ogroups").querySelectorAll("input:checked")].map(i=>i.value);
 setMsg("omsg","Writing…");$("ofiles").textContent="";
 try{const r=await post("/api/save",{settings:current(),folder:$("ofolder").value,include,uncertainty:$("ounc").checked});
  setMsg("omsg",`Wrote ${r.written.length} files to ${r.folder}`,"ok");$("ofolder").value=r.folder;
  $("ofiles").textContent=r.written.join("  ·  ");$("osnip").textContent=r.snippet||"(no SedArch_v1 surfaces selected)";
  $("oreport").style.display=r.report?"":"none";$("oreport").href="/report?"+Date.now()}
 catch(e){setMsg("omsg","⚠ "+e.message,"err")}}

function wireGui(){
 for(const b of document.querySelectorAll("#tabs button"))b.onclick=()=>showTab(b.dataset.tab);
 $("bnew").onclick=()=>{if(dirty&&!confirm("Discard the unsaved changes?"))return;F=JSON.parse(JSON.stringify(META.blank));TOML="";dirty=false;HSEL=0;setPath();renderNav();renderSection();showToml();setMsg("inmsg","New setup")};
 $("bopen").onclick=()=>{if(dirty&&!confirm("Discard the unsaved changes?"))return;openBrowser({mode:"file",ext:[".toml"],title:"open a setup (.toml)"},loadToml)};
 $("bsave").onclick=()=>TOML?saveToml(TOML):saveAs();$("bsaveas").onclick=saveAs;
 $("bcheck").onclick=checkForm;$("brun").onclick=runForm;$("gotoinput").onclick=()=>showTab("input");
 $("mcancel").onclick=()=>{$("modal").classList.remove("on");MB=null};$("mok").onclick=okBrowser;
 $("mup").onclick=()=>go(MB.parent);$("mgo").onclick=()=>go($("mpath").value);$("mpath").onkeydown=e=>{if(e.key==="Enter")go($("mpath").value)};
 $("obrowse").onclick=()=>openBrowser({mode:"dir",start:$("ofolder").value,title:"outputs"},p=>$("ofolder").value=p);
 $("owrite").onclick=writeOutputs;$("ounc").onchange=()=>$("ounc").dataset.touched="1";
 window.addEventListener("beforeunload",e=>{if(dirty){e.preventDefault();e.returnValue=""}});
}
// processing edits go back into the setup
function syncForm(){if(!F||!D)return;const b=current(),I=F.isostasy=F.isostasy||{};
 I.mode=b.isostasy;I.mantle_density=b.mantle_density;I.water_density=b.water_density;
 if(typeof I.elastic_thickness!=="object")I.elastic_thickness=b.elastic_thickness_km*1000;
 const C=F.conditioning=F.conditioning||{};C.range=b.kriging_range;C.model_error=b.model_error;C.shelf_slope=b.shelf_slope;
 if(F.thermal&&b.thermal){F.thermal.rift_age=b.thermal.rift_age;if(F.thermal.model==="mckenzie"&&typeof F.thermal.beta!=="object"){const v=String(b.thermal.beta).trim();F.thermal.beta=(v===""||v==="auto")?"auto":+v}}
 changed();if($("tab-input").classList.contains("on"))renderSection()}
async function init(){
 if(EMBED){document.body.classList.add("static");showTab("proc");$("noresult").style.display="none";$("procmain").style.display="";$("settings").classList.add("ro");$("actions").style.display="none";load(EMBED);return}
 wireGui();
 try{META=await (await fetch("/api/state")).json()}catch(e){$("status").textContent="Error: "+e.message;return}
 F=META.form;TOML=META.toml;setPath();renderNav();renderSection();showToml();
 if(TOML)await runForm();else{showTab("input");$("status").textContent="New setup: fill in the inputs, then Run"}}

wire();
init();
</script></body></html>
"""


if __name__ == "__main__":
    main()
