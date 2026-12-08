import numpy as np
import pytest

from etvtools.models import best_model, fit_all, fit_ltte, fit_polynomial, model_curve, profile_p3
from etvtools.oc import OCData

from conftest import LTTE_PAR, P0, T0, injected_delay


@pytest.fixture(scope="module")
def ltte_oc():
    rng = np.random.default_rng(7)
    t = np.sort(T0 + rng.uniform(-3000, 2000, 45))
    err = np.full(len(t), 15 / 86400)
    oc = 0.0004 + injected_delay(t) + rng.normal(0, 1, len(t)) * err
    return OCData(t, oc, err, ["TESS"] * len(t), P0)


def test_polynomial_recovers_period_change():
    t = np.linspace(T0 - 3000, T0 + 2000, 30)
    data0 = OCData(t, np.zeros_like(t), np.full(30, 1e-4), ["x"] * 30, P0)
    E = data0.cycles()
    Q = 2e-10
    data = OCData(t, 1e-3 + 2e-7 * E + Q * E ** 2, data0.err, data0.source, P0)
    fit = fit_polynomial(data, 2)
    assert fit["Q"] == pytest.approx(Q, rel=1e-6)
    assert fit["dPdt_s_yr"] == pytest.approx(2 * Q / P0 * 365.25 * 86400, rel=1e-6)
    assert fit["chi2"] < 1e-6


def test_ltte_fit_recovers_injected_orbit(ltte_oc):
    fit = fit_ltte(ltte_oc)
    assert fit["P3_yr"] == pytest.approx(LTTE_PAR["P3"], rel=0.03)
    assert fit["A_min"] == pytest.approx(3.0, rel=0.1)
    e_true = LTTE_PAR["sqrt_e_cosw"] ** 2 + LTTE_PAR["sqrt_e_sinw"] ** 2
    assert fit["e"] == pytest.approx(e_true, abs=0.1)
    assert fit["chi2"] < 2 * len(ltte_oc)
    m, lin = model_curve(fit, ltte_oc, ltte_oc.t)
    assert np.std((ltte_oc.oc - m) / ltte_oc.err) < 1.5


def test_bic_prefers_ltte(ltte_oc):
    fits = fit_all(ltte_oc)
    b, d = best_model(fits)
    assert b in ("ltte", "ltte_quad")
    assert d["quad"] > 50


def test_profile_p3_minimum_near_truth(ltte_oc):
    tab = profile_p3(ltte_oc, 1.5, 3.5, 9, quad=False, eccs=(0.25,))
    assert tab["P3_yr"][np.argmin(tab["chi2"])] == pytest.approx(LTTE_PAR["P3"], rel=0.12)
