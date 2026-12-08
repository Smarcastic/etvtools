"""Light-travel-time orbit, mass function and minimum third-body mass."""
from __future__ import annotations

import numpy as np
from scipy.optimize import brentq

__all__ = ["AU_DAY", "kepler", "ltte", "a12_sini", "mass_function", "min_third_mass", "k12"]

AU_DAY = 149597870.7 / 299792.458 / 86400.0  #: light travel time of 1 au, in days
_AU_KM = 149597870.7
_YR_S = 365.25 * 86400.0


def kepler(M, e, n_iter=50):
    """Eccentric anomaly from mean anomaly ``M`` (Newton iteration)."""
    M = np.asarray(M, float)
    E = M.copy()
    for _ in range(n_iter):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return E


def ltte(t, A, P3, Tp, sqrt_e_cosw, sqrt_e_sinw):
    """Light-travel-time delay (Irwin 1952), in the same unit as ``A``.

    Parameters
    ----------
    t : times (days)
    A : semi-amplitude parameter (days), A = a12 sin i / c * sqrt(1 - e^2 cos^2 w)
    P3 : outer period (years)
    Tp : time of periastron (days)
    sqrt_e_cosw, sqrt_e_sinw : sqrt(e) cos(w), sqrt(e) sin(w); e is capped at 0.95
    """
    e = min(sqrt_e_cosw ** 2 + sqrt_e_sinw ** 2, 0.95)
    w = np.arctan2(sqrt_e_sinw, sqrt_e_cosw)
    M = 2 * np.pi * (np.asarray(t, float) - Tp) / (P3 * 365.25)
    E = kepler(M, e)
    v = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))
    return A * ((1 - e * e) / (1 + e * np.cos(v)) * np.sin(v + w) + e * np.sin(w))


def a12_sini(A_days, e, w_deg):
    """Projected semi-major axis of the binary's orbit (au) from the LTTE amplitude parameter."""
    return A_days / AU_DAY / np.sqrt(1 - e ** 2 * np.cos(np.radians(w_deg)) ** 2)


def mass_function(a12sini_au, P3_yr):
    """Mass function f(m3) = (m3 sin i)^3 / (m12 + m3)^2 in solar masses."""
    return a12sini_au ** 3 / P3_yr ** 2


def min_third_mass(f_m, m12):
    """Minimum third-body mass (i = 90 deg) for mass function ``f_m`` and binary mass ``m12`` (Msun)."""
    if f_m <= 0:
        return 0.0
    g = lambda m3: m3 ** 3 / (m12 + m3) ** 2 - f_m
    hi = 1.0
    while g(hi) < 0:
        hi *= 2
    return brentq(g, 0.0, hi)


def k12(a12sini_au, P3_yr, e):
    """Semi-amplitude (km/s) of the binary's systemic-velocity variation."""
    return 2 * np.pi * a12sini_au * _AU_KM / (P3_yr * _YR_S * np.sqrt(1 - e ** 2))
