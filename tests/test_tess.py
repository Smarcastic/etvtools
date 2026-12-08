import numpy as np

from etvtools.template import fold, make_template, template_flux
from etvtools.tess import ps_correlation, sector_timings

from conftest import P0, T0, eb_flux


def test_template_recovers_shape():
    t = np.arange(T0, T0 + 10, 120 / 86400)
    f = eb_flux(t)
    xc, tm = make_template(fold(t, P0, T0), f, nbins=400)
    model = template_flux(t, 0.0, xc, tm, P0, T0)
    assert np.max(np.abs(model - f)) < 0.01
    assert abs(xc[np.argmin(tm)]) < 0.01 or abs(xc[np.argmin(tm)] - 1) < 0.01


def test_sector_timings_recover_injected_ltte(synthetic_tess):
    t, f, s, ex, truth = synthetic_tess
    tab = sector_timings(t, f, s, ex, P0, T0)
    assert len(tab) == 6
    # shifts are defined up to a common offset (the template absorbs the mean)
    got = tab["shift_d"] - np.mean(tab["shift_d"])
    want = truth - np.mean(truth)
    assert np.max(np.abs(got - want)) * 86400 < 4.0  # seconds (errors are ~1-4 s)
    assert np.all(tab["err_d"] > 0)
    # primary and secondary move together for an LTTE
    r, n = ps_correlation(tab["shiftP_d"], tab["shiftS_d"])
    assert n == 6 and r > 0.9


def test_spot_like_anticorrelation():
    """Opposite shifts of the two minima (starspot signature) give r(P,S) < 0."""
    rng = np.random.default_rng(3)
    t, f, s, ex = [], [], [], []
    for k, d in enumerate(np.array([1.0, -0.8, 0.5, -1.2, 0.9, -0.3]) * 40 / 86400):
        tt = np.arange(T0 + 100 * k, T0 + 100 * k + 5, 120 / 86400)
        t.append(tt); s.append(np.full(len(tt), k)); ex.append(np.full(len(tt), 120.0))
        f.append(eb_flux(tt, dt_p=d, dt_s=-d) + rng.normal(0, 0.001, len(tt)))
    tab = sector_timings(np.concatenate(t), np.concatenate(f), np.concatenate(s), np.concatenate(ex), P0, T0)
    r, n = ps_correlation(tab["shiftP_d"], tab["shiftS_d"])
    assert r < -0.8


def test_ps_correlation_handles_nan():
    r, n = ps_correlation([1, 2, np.nan, 4, 5], [1, 2, 3, np.nan, 5.5])
    assert n == 3 and r > 0.9
    r, n = ps_correlation([1, np.nan], [1, 2])
    assert np.isnan(r)
