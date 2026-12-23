"""Map formats, the setup form and the app's server for the paleobathymetry GUI."""
import json
import threading
import tomllib
import urllib.request
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from paleobathy import app
from paleobathy import core as pb
from paleobathy import form as pf
from paleobathy import maps as pm

EXAMPLE = Path(__file__).resolve().parents[1] / "examples" / "margin" / "margin.toml"

# The model grid of the format tests and a plane on it: bilinear and
# triangulated interpolation both give a plane back exactly.
GEO = dict(cellside=100.0, x0=1000.0, y0=2000.0, nx=6, ny=5)


def plane(x, y):
    return 0.02 * x - 0.01 * y + 500.0


def model_grid():
    g = pm.Geometry(GEO["cellside"], GEO["x0"], GEO["y0"], GEO["nx"], GEO["ny"])
    x, y = g.nodes()
    return g, plane(x[:, None], y[None, :])


def source(dx=50.0, nx=17, ny=14, x0=950.0, y0=1950.0):
    """A finer grid around the model grid, indexed [i (x), j (y)]."""
    x = x0 + dx * np.arange(nx)
    y = y0 + dx * np.arange(ny)
    return x, y, plane(x[:, None], y[None, :])


def write_esri(path, x, y, z):
    rows = [" ".join(f"{v:.6f}" for v in z[:, j]) for j in range(z.shape[1])][::-1]
    path.write_text(f"ncols {len(x)}\nnrows {len(y)}\nxllcenter {x[0]}\nyllcenter {y[0]}\n"
                    f"cellsize {x[1] - x[0]}\nNODATA_value -9999\n" + "\n".join(rows) + "\n")


def write_surfer(path, x, y, z):
    rows = [" ".join(f"{v:.6f}" for v in z[:, j]) for j in range(z.shape[1])]
    path.write_text(f"DSAA\n{len(x)} {len(y)}\n{x[0]} {x[-1]}\n{y[0]} {y[-1]}\n"
                    f"{z.min()} {z.max()}\n" + "\n".join(rows) + "\n")


def write_zmap(path, x, y, z):
    vals = [f"{v:.6f}" for i in range(len(x)) for v in z[i, ::-1]]
    body = "\n".join(" ".join(vals[k:k + 5]) for k in range(0, len(vals), 5))
    path.write_text(f"! a comment\n@TEST HEADER, GRID, 5\n15, 1E+30, , 7, 1\n"
                    f"{len(y)}, {len(x)}, {x[0]}, {x[-1]}, {y[0]}, {y[-1]}\n"
                    f"0.0, 0.0, 0.0\n@\n{body}\n")


def write_irap(path, x, y, z):
    dx = x[1] - x[0]
    vals = [f"{v:.6f}" for j in range(len(y)) for v in z[:, j]]
    body = "\n".join(" ".join(vals[k:k + 6]) for k in range(0, len(vals), 6))
    path.write_text(f"-996 {len(y)} {dx} {dx}\n{x[0]} {x[-1]} {y[0]} {y[-1]}\n"
                    f"{len(x)} 0 {x[0]} {y[0]}\n0 0 0 0 0 0 0\n{body}\n")


@pytest.mark.parametrize("fmt,writer,name", [
    ("esri", write_esri, "m.asc"), ("surfer", write_surfer, "m.grd"),
    ("zmap", write_zmap, "m.dat"), ("irap", write_irap, "m.irap")])
def test_gridded_formats_resample_onto_the_model_grid(tmp_path, fmt, writer, name):
    path = tmp_path / name
    writer(path, *source())
    assert pm.detect_format(path) == fmt
    geo, truth = model_grid()
    z = pm.read_map(path, geo)
    assert z.shape == (6, 5)
    np.testing.assert_allclose(z, truth, atol=1e-4)
    np.testing.assert_allclose(pm.read_map(path, geo, fmt, z_factor=-1.0), -truth, atol=1e-4)


def test_sedarch_grid_and_xyz_round_trip(tmp_path):
    geo, truth = model_grid()
    s = SimpleNamespace(cellside=geo.cellside, x_origin=geo.x0, y_origin=geo.y0)
    pb.write_sedarch_grid(tmp_path / "a.grid", truth, s)
    pb.write_xyz(tmp_path / "a.xyz", truth, s)
    assert pm.detect_format(tmp_path / "a.grid") == "sedarch_grid"
    assert pm.detect_format(tmp_path / "a.xyz") == "xyz"
    np.testing.assert_allclose(pm.read_map(tmp_path / "a.grid", geo), truth, atol=1e-3)
    np.testing.assert_allclose(pm.read_map(tmp_path / "a.xyz", geo), truth, atol=1e-3)


def test_scattered_points_are_regridded(tmp_path):
    rng = np.random.default_rng(3)
    x = rng.uniform(800, 1800, 400)
    y = rng.uniform(1800, 2600, 400)
    np.savetxt(tmp_path / "p.xyz", np.column_stack([x, y, plane(x, y)]),
               header="x y z", comments="")
    geo, truth = model_grid()
    np.testing.assert_allclose(pm.read_map(tmp_path / "p.xyz", geo), truth, atol=1e-6)


def test_geometry_comes_from_the_first_map(tmp_path):
    x, y, z = source(dx=100.0, nx=6, ny=5, x0=1000.0, y0=2000.0)
    write_esri(tmp_path / "m.asc", x, y, z)
    geo = pm.Geometry(100.0, None, None, None, None)
    out = pm.read_map(tmp_path / "m.asc", geo)
    assert (geo.nx, geo.ny, geo.x0, geo.y0) == (6, 5, 1000.0, 2000.0)
    np.testing.assert_allclose(out, z)
    info = pm.describe(tmp_path / "m.asc")
    assert info["kind"] == "grid" and (info["nx"], info["ny"]) == (6, 5)


def test_nodata_is_filled_from_neighbours(tmp_path):
    x, y, z = source(dx=100.0, nx=6, ny=5, x0=1000.0, y0=2000.0)
    z[2, 2] = -9999
    write_esri(tmp_path / "m.asc", x, y, z)
    out = pm.read_map(tmp_path / "m.asc", pm.Geometry(100.0, None, None, None, None))
    assert np.isfinite(out).all() and abs(out[2, 2] - plane(1200, 2200)) < 5


def test_form_round_trip_matches_the_example(tmp_path):
    form = pf.read_toml(EXAMPLE)
    assert Path(form["horizons"][0]["depth"]["file"]).is_absolute()
    text = pf.to_toml(form, EXAMPLE)
    assert tomllib.loads(text) == tomllib.loads(EXAMPLE.read_text())
    # The same form saved elsewhere points back at the example's maps
    other = tmp_path / "copy.toml"
    other.write_text(pf.to_toml(form, other))
    a = pb.load_setup(EXAMPLE)
    b = pb.load_setup(other)
    np.testing.assert_array_equal(a.horizons[2].depth, b.horizons[2].depth)


def test_setup_from_a_form_with_map_formats(tmp_path):
    x, y, z = source(dx=100.0, nx=6, ny=5, x0=1000.0, y0=2000.0)
    write_esri(tmp_path / "top.asc", x, y, z)
    write_surfer(tmp_path / "base.grd", x, y, z + 800.0)
    form = pf.blank()
    form["project"]["cellside"] = 100.0
    form["horizons"][0]["depth"] = {"file": str(tmp_path / "top.asc")}
    form["horizons"][1]["elevation"] = {"file": str(tmp_path / "base.grd"), "z_factor": -1.0}
    form["horizons"][0]["sea_level"] = ""   # empty fields are dropped
    s = pb.setup_from_doc(pf.clean(form), tmp_path, tmp_path / "x.toml")
    assert s.shape == (6, 5) and (s.x_origin, s.y_origin) == (1000.0, 2000.0)
    np.testing.assert_allclose(s.horizons[1].depth - s.horizons[0].depth, 800.0)


def test_write_include_groups(tmp_path):
    s = pb.load_setup(EXAMPLE)
    s.uncertainty.realizations = 0
    paths = pb.write(pb.compute(s), tmp_path, {"v1_xyz", "summary"})
    names = {p.name for p in paths}
    assert "summary.json" in names and "paleocene_bathymetry.xyz" in names
    assert not any(n.endswith(".grid") or n.endswith("_water_depth.txt") for n in names)
    assert 'file = "paleocene_bathymetry.xyz"' in (tmp_path / "sedarch_v1_snippet.toml").read_text()


@pytest.fixture
def server():
    srv = app.make_server(EXAMPLE, 0)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    url = f"http://127.0.0.1:{srv.server_address[1]}"

    def call(path, body=None):
        data = None if body is None else json.dumps(body).encode()
        req = urllib.request.Request(url + path, data, {"Content-Type": "application/json"})
        try:
            with urllib.request.urlopen(req, timeout=60) as r:
                return r.status, r.read().decode()
        except urllib.error.HTTPError as e:
            return e.code, e.read().decode()
    yield call
    srv.shutdown()
    srv.server_close()


def test_app_server_input_to_output(server, tmp_path):
    code, page = server("/")
    assert code == 200 and "1 · Input" in page and "3 · Output" in page
    st = json.loads(server("/api/state")[1])
    assert st["form"]["project"]["cellside"] == 2000.0 and "esri" in st["formats"]
    form = st["form"]

    toml = json.loads(server("/api/form/toml", {"form": form, "path": str(EXAMPLE)})[1])["text"]
    assert tomllib.loads(toml) == tomllib.loads(EXAMPLE.read_text())
    saved = json.loads(server("/api/form/save", {"form": form, "path": str(tmp_path / "s")})[1])
    assert saved["toml"].endswith("s.toml") and (tmp_path / "s.toml").exists()

    chk = json.loads(server("/api/check", {"form": form, "toml": str(EXAMPLE)})[1])
    assert (chk["nx"], chk["ny"]) == (60, 40)
    pv = json.loads(server("/api/map/preview", {"spec": form["horizons"][1]["depth"],
                                                "project": form["project"]})[1])
    assert pv["kind"] == "grid" and pv["model"]["nx"] == 60
    br = json.loads(server("/api/browse", {"dir": str(EXAMPLE.parent / "maps")})[1])
    assert any(f["name"] == "pliocene_depth.txt" for f in br["files"])

    res = json.loads(server("/api/run", {"form": form, "toml": str(EXAMPLE)})[1])
    assert res["live"] and len(res["horizons"]) == 6
    out = tmp_path / "out"
    w = json.loads(server("/api/save", {"settings": {}, "folder": str(out),
                                        "include": ["v1_grid", "report"]})[1])
    assert "paleocene_bathymetry.grid" in w["written"] and w["report"]
    assert "[bathymetry]" in w["snippet"]
    code, rep = server("/report")
    assert code == 200 and "EMBED" in rep

    bad = dict(form, horizons=[{"name": "a", "age": 0}])
    code, err = server("/api/run", {"form": bad, "toml": str(EXAMPLE)})
    assert code == 400 and "error" in json.loads(err)


def test_app_starts_without_a_setup():
    srv = app.make_server(None, 0)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    try:
        url = f"http://127.0.0.1:{srv.server_address[1]}/api/state"
        st = json.loads(urllib.request.urlopen(url, timeout=10).read())
        assert st["toml"] == "" and not st["has_result"] and len(st["form"]["horizons"]) == 2
    finally:
        srv.shutdown()
        srv.server_close()
