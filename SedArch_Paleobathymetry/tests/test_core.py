"""Checks of the paleobathymetry backstrip against hand results."""

from pathlib import Path

import numpy as np
import pytest

from paleobathy import core as pb


def read_grid_file(path):
    return np.loadtxt(path, ndmin=2).T

ROOT = Path(__file__).resolve().parents[1]


def column_setup(w0, s0, iso="airy", lith=(0.0, 1e9, 2500.0), shape=(1, 1), **kw):
    liths = {"rock": pb.Lithology("rock", *lith)}
    hs = [pb.Horizon("top", np.full(shape, float(w0)), 0.0, 0.0, {"rock": np.ones(shape)}),
          pb.Horizon("base", np.full(shape, float(w0 + s0)), 10.0, kw.pop("sea_level", 0.0))]
    return pb.Setup("t", 1000.0, hs, liths, isostasy=iso, **kw)


def test_airy_unloading_matches_hand_result():
    # remove 2000 m of non-porous 2500 kg/m3 rock under 1000 m of water
    r = pb.backstrip(column_setup(1000, 2000))
    expect = 1000 + 2000 * (3330 - 2500) / (3330 - 1030)
    assert r.water_depth[1, 0, 0] == pytest.approx(expect, abs=1e-6)


def test_no_isostasy_gives_basement_depth():
    r = pb.backstrip(column_setup(1000, 2000, iso="none"))
    assert r.water_depth[1, 0, 0] == pytest.approx(3000.0)


def test_sea_level_loading():
    # 50 m higher sea level, no sediment change: water deepens by 50 * rho_m / (rho_m - rho_w)
    s = column_setup(1000, 0.0, sea_level=50.0)
    r = pb.backstrip(s)
    assert r.water_depth[1, 0, 0] == pytest.approx(1000 + 50 * 3330 / 2300)
    assert r.elevation[1, 0, 0] == pytest.approx(50 - r.water_depth[1, 0, 0])


def test_emergent_surface_round_trip():
    # land at 200 m with no change stays at 200 m
    r = pb.backstrip(column_setup(-200, 0.0))
    assert r.water_depth[1, 0, 0] == pytest.approx(-200.0)


def test_decompaction_matches_exponential_integral():
    # shale from 2000 to 3000 m restored to the surface: solids are conserved
    phi0, c = 0.63, 1960.0
    s = column_setup(0.0, 0.0, iso="none", lith=(phi0, c, 2720.0), sublayers=400)
    s.horizons.insert(1, pb.Horizon("mid", np.full((1, 1), 2000.0), 5.0, 0.0,
                                    {"rock": np.ones((1, 1))}))
    s.horizons[0].lithology = {"rock": np.ones((1, 1))}
    s.horizons[2].depth[:] = 3000.0
    r = pb.backstrip(s)
    t_new = r.sections[1][0, 0, 0] - r.sections[1][1, 0, 0]

    def solids(z1, z2):
        return (z2 - z1) - phi0 * c * (np.exp(-z1 / c) - np.exp(-z2 / c))
    target = solids(2000, 3000)
    assert solids(0.0, t_new) == pytest.approx(target, rel=1e-4)
    assert t_new > 1000.0


def test_flexure_limits():
    rng = np.random.default_rng(0)
    load = rng.uniform(100, 200, (32, 24))
    s = column_setup(0, 0, shape=(32, 24))
    # no rigidity is Airy
    assert np.allclose(pb.flexural_filter(load, 1000.0, 0.0, s), load)
    # a uniform load is Airy whatever the rigidity
    u = np.full((32, 24), 150.0)
    assert np.allclose(pb.flexural_filter(u, 1000.0, 30e3, s), u)
    # a very stiff plate only feels the mean
    stiff = pb.flexural_filter(load, 1000.0, 1e6, s)
    assert np.ptp(stiff) < 0.01 * np.ptp(load)
    assert stiff.mean() == pytest.approx(load.mean(), rel=1e-9)


def test_beta_inversion_round_trip():
    beta = np.array([1.0, 1.2, 1.8, 3.0, 6.0])
    tect = pb.mckenzie_total(beta, 100.0)
    assert np.allclose(pb.invert_beta(tect, 100.0), beta, atol=1e-6)


def test_gdh1_and_planktonic():
    assert pb.gdh1_depth(0.0) == pytest.approx(2600.0)
    assert pb.gdh1_subsidence(np.array(50.0), 50.0) == pytest.approx(pb.gdh1_depth(50.0) - 2600)
    assert pb.planktonic_depth(50) == pytest.approx(np.exp(3.58718 + 0.03534 * 50))


def test_shelf_edge_found_on_ramp():
    x = np.arange(40)[:, None] * 1000.0 + np.zeros((1, 10))
    wd = np.where(x < 20000, 10 + 0.0005 * x, 20 + 0.05 * (x - 20000))
    edge = pb.shelf_edge(wd, 1000.0, 1.0)
    assert edge[19:21].all(axis=1).any()
    assert edge.sum() == 10


def test_conditioning_honours_wells():
    s = column_setup(1000, 0.0, shape=(20, 20))
    s.controls = [pb.Control("base", 5000, 5000, value=1300.0, sd=1.0),
                  pb.Control("base", 15000, 15000, min=0, max=900)]
    s.kriging_range = 4000
    res = pb.compute(s)
    assert res.water_depth[1, 5, 5] == pytest.approx(1300, abs=5)
    assert res.water_depth[1, 15, 15] == pytest.approx(900, abs=5)
    assert res.water_depth[1, 0, 19] == pytest.approx(1000, abs=60)


def test_margin_example_against_truth():
    s = pb.load_setup(ROOT / "examples/margin/margin.toml")
    s.uncertainty.realizations = 0
    res = pb.compute(s)
    beta = read_grid_file(ROOT / "examples/margin/truth/beta.txt")
    assert np.abs(res.restoration.beta - beta).max() < 0.1
    for k, h in enumerate(s.horizons):
        t = read_grid_file(ROOT / f"examples/margin/truth/{h.name}_water_depth.txt")
        assert np.sqrt(np.mean((res.water_depth[k] - t) ** 2)) < 40.0


def test_dynamic_topography_shifts_water_depth():
    s = column_setup(1000, 2000)
    s.horizons[1].dynamic_topography = np.full((1, 1), 120.0)   # stood 120 m higher
    r = pb.backstrip(s)
    expect = 1000 + 2000 * (3330 - 2500) / (3330 - 1030) - 120
    assert r.water_depth[1, 0, 0] == pytest.approx(expect)


def test_mckenzie_parameters_reproduce_defaults():
    e0, tau, syn = pb.mckenzie_parameters()
    assert e0 == pytest.approx(3200, rel=0.01)
    assert tau == pytest.approx(62.8, rel=0.01)
    assert syn == pytest.approx(4300, rel=0.01)


def test_sea_level_curve_and_lithosphere_keys(tmp_path):
    (tmp_path / "sl.txt").write_text("# age level\n0 0\n10 40\n20 100\n")
    (tmp_path / "s.toml").write_text(
        '[project]\ncellside = 1000.0\n[sea_level]\ncurve = "sl.txt"\n'
        '[thermal]\nrift_age = 50.0\nbeta = 2.0\nlithosphere = 125000.0\ncrust = 31000.0\n'
        '[[horizons]]\nname = "top"\ndepth = [[100.0]]\nlithology = { shale = 1.0 }\n'
        '[[horizons]]\nname = "mid"\nage = 15.0\ndepth = 600.0\nlithology = { shale = 1.0 }\n'
        '[[horizons]]\nname = "base"\nage = 30.0\nsea_level = 5.0\ndepth = 900.0\n'
        'dynamic_topography = 20.0\n')
    s = pb.load_setup(tmp_path / "s.toml")
    # the curve fills only horizons without their own sea_level
    assert [h.sea_level for h in s.horizons] == pytest.approx([0.0, 70.0, 5.0])
    assert s.thermal.synrift == pytest.approx(pb.mckenzie_parameters(crust=31e3)[2])
    assert s.horizons[2].dynamic_topography[0, 0] == 20.0


def test_flexure_with_te_map():
    s = column_setup(0, 0, shape=(40, 30))
    load = np.zeros((40, 30))
    load[12:20, 8:18] = 1000.0
    # a uniform map matches the FFT solution
    for te in (5e3, 20e3):
        fft = pb.flexural_filter(load, 2000.0, te, s)
        fd = pb.flexure_variable(load, 2000.0, np.full(load.shape, te), s)
        assert np.abs(fd - fft).max() < 0.01 * fft.max()
    # a varying plate conserves the load and bends less where it is stiff
    te = np.where(np.arange(40)[:, None] < 16, 2e3, 40e3) * np.ones((1, 30))
    w = pb.flexure_variable(load, 2000.0, te, s)
    assert w.sum() == pytest.approx(load.sum(), rel=1e-6)
    assert w[14, 12] > pb.flexural_filter(load, 2000.0, 40e3, s)[14, 12]
    # backstrip takes the map, and a map that does not vary is the number
    s.isostasy = "flexural"
    s.horizons[1].depth[:] = 1000 + load
    s.elastic_thickness = np.full(load.shape, 10e3)
    a = pb.backstrip(s).water_depth
    s.elastic_thickness = 10e3
    assert np.allclose(a, pb.backstrip(s).water_depth)


def test_sea_level_map_acts_per_column():
    s = column_setup(1000, 500, shape=(4, 3))
    sl = np.linspace(0, 60, 12).reshape(4, 3)
    s.horizons[1].sea_level = sl
    r = pb.backstrip(s)
    for v in (0.0, 60.0):
        one = column_setup(1000, 500, sea_level=v)
        w = pb.backstrip(one).water_depth[1, 0, 0]
        i, j = np.argwhere(np.isclose(sl, v))[0]
        assert r.water_depth[1, i, j] == pytest.approx(w)
    res = pb.compute(s)
    assert np.allclose(res.elevation[1], sl - res.water_depth[1])


def test_porosity_density_and_rate_at_surface():
    phi0, c, rho_g = 0.6, 2000.0, 2700.0
    s = column_setup(100.0, 3000.0, lith=(phi0, c, rho_g), sublayers=200)
    r = pb.backstrip(s)
    t = r.thickness_now[0, 0, 0]            # the interval is at the surface today
    solids = t - phi0 * c * (1 - np.exp(-t / c))
    assert r.porosity[0][0, 0, 0] == pytest.approx(1 - solids / t, rel=1e-3)
    phi = r.porosity[0][0, 0, 0]
    assert r.density[0][0, 0, 0] == pytest.approx(phi * 1030 + (1 - phi) * rho_g)
    assert pb.sedimentation_rate(s, r, 0)[0, 0] == pytest.approx(t / 10.0)


def test_fit_compaction_recovers_trend(tmp_path):
    z = np.linspace(100, 4000, 50)
    phi = 0.62 * np.exp(-z / 1500)
    f = pb.fit_compaction(z, 100 * phi)     # percent is read as percent
    assert f["exponential"]["phi0"] == pytest.approx(0.62, rel=1e-3)
    assert f["exponential"]["c"] == pytest.approx(1500, rel=1e-3)
    assert f["exponential"]["r2"] > 0.9999
    assert f["two_term"]["r2"] >= f["exponential"]["r2"] - 1e-9
    (tmp_path / "phi.txt").write_text("\n".join(f"{a} {b}" for a, b in zip(z, phi)))
    (tmp_path / "s.toml").write_text(
        '[project]\ncellside = 1000.0\n'
        '[[lithologies]]\nname = "local"\nporosity_data = "phi.txt"\ngrain_density = 2700.0\n'
        '[[horizons]]\nname = "top"\ndepth = [[100.0]]\nlithology = { local = 1.0 }\n'
        '[[horizons]]\nname = "base"\nage = 10.0\ndepth = 900.0\n')
    lith = pb.load_setup(tmp_path / "s.toml").lithologies["local"]
    assert lith.decay_length == pytest.approx(1500, rel=1e-3)


def test_outputs_and_app_settings_with_maps(tmp_path):
    from paleobathy import app
    s = column_setup(1000, 500, shape=(6, 5), iso="flexural")
    s.elastic_thickness = np.linspace(5e3, 15e3, 30).reshape(6, 5)
    s.horizons[1].sea_level = np.full((6, 5), 30.0)
    paths = {p.name for p in pb.write(pb.compute(s), tmp_path)}
    for name in ("top_porosity.txt", "top_density.txt", "top_sedimentation_rate.txt",
                 "top_column.npz", "base_bathymetry.grid", "elastic_thickness.txt"):
        assert name in paths
    snippet = (tmp_path / "sedarch_v1_snippet.toml").read_text()
    assert "sealevel = 30" in snippet
    s2 = app.apply_settings(s, {"elastic_thickness_km": 20.0,
                                "horizons": [{}, {"sea_level": 40.0}]})
    assert float(np.mean(s2.elastic_thickness)) == pytest.approx(20e3)
    assert np.allclose(s2.horizons[1].sea_level, 40.0)
    d = app.payload(pb.compute(s2), live=True)
    assert d["settings"]["te_map"] and d["horizons"][1]["sea_level_map"]


def test_sedarch_v1_grid_export(tmp_path):
    s = column_setup(1000, 500, shape=(5, 3))
    s.x_origin, s.y_origin = 1500.0, -200.0
    surface = np.arange(15.0).reshape(5, 3) - 7.25
    p = pb.write_sedarch_grid(tmp_path / "top.grid", surface, s)
    lines = p.read_text().splitlines()
    assert lines[:6] == ["NX = 5", "NY = 3", "CELLSIDE = 1000", "XORIGIN = 1500",
                         "YORIGIN = -200", "BATHYMETRY ="]
    assert lines[6].split() == [f"{v:.3f}" for v in surface[:, 0]]   # south row first
    rows = np.array([[float(v) for v in ln.split()] for ln in lines[6:]]).T
    assert np.allclose(rows, surface, atol=5e-4)
    xyz = np.loadtxt(pb.write_xyz(tmp_path / "top.xyz", surface, s))
    assert np.allclose(xyz[1], [2500.0, -200.0, surface[1, 0]])     # world x, y of node (1, 0)
    assert len(xyz) == 15
    paths = {q.name for q in pb.write(pb.compute(s), tmp_path / "out")}
    assert {"base_bathymetry.grid", "base_bathymetry.xyz", "sedarch_v1_snippet.toml"} <= paths
    assert "model_snippet.toml" not in paths
    snip = (tmp_path / "out" / "sedarch_v1_snippet.toml").read_text()
    assert 'file = "base_bathymetry.grid"' in snip and "start = -10000" in snip
