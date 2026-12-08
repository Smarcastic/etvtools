"""Regression test against the bundled V2904 Cyg data set and the fit produced by the original
research scripts (Damugatla 2026, OEJV submission)."""
import json
from importlib.resources import files

import pytest

from etvtools import fit_ltte, fit_polynomial, load_example, min_third_mass


@pytest.fixture(scope="module")
def data():
    return load_example().with_floors()


@pytest.fixture(scope="module")
def ref():
    return json.loads((files("etvtools") / "data" / "v2904cyg_reference_fit.json").read_text())


def test_example_loads(data, ref):
    assert len(data) == ref["N"] == 21
    assert set(data.source) == {"TESS", "ASAS-SN", "SuperWASP"}


def test_polynomial_chi2_matches_reference(data, ref):
    assert fit_polynomial(data, 1)["chi2"] == pytest.approx(ref["lin"]["chi2"], rel=1e-6)
    assert fit_polynomial(data, 2)["chi2"] == pytest.approx(ref["quad"]["chi2"], rel=1e-6)


def test_ltte_quad_matches_reference(data, ref):
    fit = fit_ltte(data, quad=True)
    r = ref["ltte_quad"]
    assert fit["chi2"] == pytest.approx(r["chi2"], rel=0.02)
    assert fit["P3_yr"] == pytest.approx(r["P3_yr"], abs=0.02)
    assert fit["A_min"] == pytest.approx(r["A_min"], rel=0.03)
    assert fit["e"] == pytest.approx(r["e"], abs=0.03)
    assert fit["f_m_Msun"] == pytest.approx(r["f_m_Msun"], rel=0.1)
    # minimum third-body mass of about 0.4 Msun for a ~1.6 Msun binary
    assert 0.3 < min_third_mass(fit["f_m_Msun"], 1.6) < 0.5
