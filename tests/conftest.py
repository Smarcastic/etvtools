import numpy as np
import pytest

from etvtools.physics import ltte

P0 = 0.7513217  # d (not commensurate with the cadence)
T0 = 2459000.0


def eb_flux(t, period=P0, t0=T0, dt_p=0.0, dt_s=0.0, d1=0.30, d2=0.18, width=0.035):
    """Toy eclipsing-binary light curve: Gaussian primary (phase 0) and secondary (phase 0.5) minima
    with optional separate time shifts, plus a weak ellipsoidal term."""
    ph_p = ((t - t0 - dt_p) / period + 0.5) % 1.0 - 0.5
    ph_s = ((t - t0 - dt_s) / period) % 1.0 - 0.5
    ph = ((t - t0 - 0.5 * (dt_p + dt_s)) / period) % 1.0
    return (1 - d1 * np.exp(-0.5 * (ph_p / width) ** 2) - d2 * np.exp(-0.5 * (ph_s / width) ** 2)
            - 0.02 * np.cos(4 * np.pi * ph))


#: injected LTTE: A = 3 min, P3 = 2.3 yr, eccentric
LTTE_PAR = dict(A=3.0 / 1440, P3=2.3, Tp=T0 + 200, sqrt_e_cosw=0.4, sqrt_e_sinw=0.3)


def injected_delay(t):
    return ltte(t, LTTE_PAR["A"], LTTE_PAR["P3"], LTTE_PAR["Tp"], LTTE_PAR["sqrt_e_cosw"], LTTE_PAR["sqrt_e_sinw"])


@pytest.fixture
def synthetic_tess():
    """Six 6-day 'sectors' over ~3 yr, 2-min cadence (two 10-min FFI sectors), with injected LTTE."""
    rng = np.random.default_rng(42)
    starts = T0 + np.array([0, 180, 400, 610, 820, 1050])
    t, f, s, ex, truth = [], [], [], [], []
    for k, a in enumerate(starts):
        texp = 600.0 if k in (1, 4) else 120.0
        tt = np.arange(a, a + 6, texp / 86400)
        d = injected_delay(np.median(tt))
        if texp > 300:  # integrate over the exposure
            sub = np.linspace(-0.5, 0.5, 15) * texp / 86400
            ff = np.mean([eb_flux(tt + u, dt_p=d, dt_s=d) for u in sub], axis=0)
        else:
            ff = eb_flux(tt, dt_p=d, dt_s=d)
        ff = 1000 * (ff + rng.normal(0, 0.002, len(tt)))
        t.append(tt); f.append(ff); s.append(np.full(len(tt), k + 1)); ex.append(np.full(len(tt), texp)); truth.append(d)
    return np.concatenate(t), np.concatenate(f), np.concatenate(s), np.concatenate(ex), np.array(truth)
