import numpy as np
import pytest

from etvtools import cli
from etvtools.oc import OCData, read_oc_csv, write_oc_csv
from etvtools.physics import a12_sini, kepler, ltte, mass_function, min_third_mass
from etvtools.survey import binned_shifts, normalise_groups, read_asassn, season_of
from etvtools.template import fold, make_template

from conftest import P0, T0, eb_flux


def test_kepler_solves_equation():
    M = np.linspace(0, 2 * np.pi, 50)
    E = kepler(M, 0.7)
    assert np.allclose(E - 0.7 * np.sin(E), M, atol=1e-10)


def test_circular_ltte_is_sinusoid():
    t = np.linspace(0, 2000, 100)
    d = ltte(t, 0.002, 3.0, 0.0, 0.0, 0.0)
    assert np.allclose(d, 0.002 * np.sin(2 * np.pi * t / (3 * 365.25)), atol=1e-12)


def test_min_third_mass_inverts_mass_function():
    m12, m3 = 1.8, 0.45
    f = m3 ** 3 / (m12 + m3) ** 2
    assert min_third_mass(f, m12) == pytest.approx(m3, rel=1e-8)
    # 1 au orbit, 1 yr -> f = 1 Msun
    assert mass_function(a12_sini(149597870.7 / 299792.458 / 86400, 0.0, 0.0), 1.0) == pytest.approx(1.0)


def test_binned_shifts_recovers_shift():
    rng = np.random.default_rng(5)
    tt = np.arange(T0, T0 + 10, 120 / 86400)
    xc, tm = make_template(fold(tt, P0, T0), eb_flux(tt))
    shift = 4.0 / 1440
    t = np.sort(rng.uniform(T0 - 2000, T0 - 1700, 120))  # one season, sparse
    f = eb_flux(t, dt_p=shift, dt_s=shift) + rng.normal(0, 0.01, len(t))
    tab = binned_shifts(t, f, xc, tm, P0, T0, bins=1000.0, n_boot=30)
    assert len(tab) == 1
    assert abs(tab["shift_d"][0] - shift) < 4 * tab["err_d"][0] + 1e-4


def test_read_asassn_records():
    recs = [{"hjd": 2457000.0 + i, "flux": 10.0 + (i % 3), "camera": "bf" if i % 2 else "bg"} for i in range(10)]
    recs.append({"hjd": 2457020.0, "flux": None, "camera": "bf"})
    t, f, cam = read_asassn(recs)
    assert len(t) == 10 and np.allclose(t[0], 2457000.00077)
    assert np.median(f[cam == "bf"]) == pytest.approx(1.0)


def test_season_and_normalise():
    assert season_of(np.array([2458850.5]))[0] == 2019  # 2020-01-01 belongs to the 2019 season
    f = normalise_groups([2.0, 4.0, 6.0, 1.0], ["a", "a", "a", "b"])
    assert np.allclose(f, [0.5, 1.0, 1.5, 1.0])


def test_oc_csv_roundtrip_and_floors(tmp_path):
    d = OCData([3.0, 1.0, 2.0], [0.1, 0.2, 0.3], [1e-4, 1e-2, 1e-4], ["TESS", "ASAS-SN", "SuperWASP"], 0.5, {"star": "X"})
    p = tmp_path / "oc.csv"
    write_oc_csv(p, d)
    r = read_oc_csv(p)
    assert r.period == 0.5 and r.meta["star"] == "X" and list(r.source) == ["ASAS-SN", "SuperWASP", "TESS"]
    fl = r.with_floors()
    assert len(fl) == 2  # noisy ASAS-SN point dropped
    assert fl.err[0] == pytest.approx(np.hypot(1e-4, 0.0007))


def test_cli_mass_and_fit(tmp_path, capsys):
    cli.main(["mass", "--A", "4.3", "--P3", "2.75", "--e", "0.6", "--w", "105", "--m12", "1.6"])
    assert "m3,min" in capsys.readouterr().out
    rng = np.random.default_rng(1)
    t = np.linspace(T0 - 2000, T0 + 1000, 25)
    oc = 1e-5 * ((t - T0) / P0) ** 2 * 1e-4 + rng.normal(0, 1e-4, 25)
    p = tmp_path / "oc.csv"
    write_oc_csv(p, OCData(t, oc, np.full(25, 1e-4), ["TESS"] * 25, P0))
    cli.main(["fit", str(p), "--json", str(tmp_path / "f.json")])
    out = capsys.readouterr().out
    assert "preferred by BIC" in out and (tmp_path / "f.json").exists()
    cli.main(["plot", str(p), "--model", "quad", "-o", str(tmp_path / "oc.png")])
    assert (tmp_path / "oc.png").exists()


def test_cli_tess(tmp_path, synthetic_tess):
    t, f, s, ex, _ = synthetic_tess
    lc = tmp_path / "lc.npz"
    np.savez(lc, t=t - 2457000, f=f, sec=s, exp=ex)
    cli.main(["tess", str(lc), "--period", str(P0), "--t0", str(T0), "-o", str(tmp_path / "s.csv")])
    assert (tmp_path / "s.csv").read_text().startswith("sector,texp")
