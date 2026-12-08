"""O-C model fitting: linear, quadratic, LTTE and LTTE + quadratic, with BIC comparison,
and the profile chi^2 scan over the outer period."""
from __future__ import annotations

import numpy as np
from scipy.optimize import least_squares

from .oc import OCData
from .physics import a12_sini, ltte, mass_function

__all__ = ["fit_polynomial", "fit_ltte", "fit_all", "best_model", "profile_p3", "model_curve"]

_DAY_S_YR = 365.25 * 86400


def _wlstsq(X, y, e):
    c, *_ = np.linalg.lstsq(X / e[:, None], y / e, rcond=None)
    chi2 = float(np.sum(((y - X @ c) / e) ** 2))
    return c, chi2


def fit_polynomial(data: OCData, degree=2):
    """Weighted least-squares polynomial ephemeris in cycle number (degree 1 = linear, 2 = quadratic).

    For degree 2 the result includes the period change rate dP/dt in s/yr.
    """
    E = data.cycles()
    X = np.vstack([E ** k for k in range(degree + 1)]).T
    c, chi2 = _wlstsq(X, data.oc, data.err)
    N, k = len(data), degree + 1
    out = {"model": "linear" if degree == 1 else "quad", "chi2": chi2, "k": k, "N": N,
           "bic": chi2 + k * np.log(N), "coef": [float(x) for x in c]}
    if degree == 2:
        Xw = X / data.err[:, None]
        cov = np.linalg.inv(Xw.T @ Xw)
        out["Q"] = float(c[2])
        out["dPdt_s_yr"] = float(2 * c[2] / data.period * _DAY_S_YR)
        out["e_dPdt_s_yr"] = float(2 * np.sqrt(cov[2, 2]) / data.period * _DAY_S_YR)
    return out


def _ltte_starts(P3, amp, tc, quad, eccs=(0.05, 0.3, 0.6), tps=(0.0, 0.33, 0.67)):
    for ec in eccs:
        for w in np.radians([0, 90, 180, 270]):
            for tp in tps:
                yield ([0.0, 0.0, amp, P3, tc + tp * P3 * 365.25, np.sqrt(ec) * np.cos(w), np.sqrt(ec) * np.sin(w)]
                       + ([0.0] if quad else []))


def _ltte_residual(data, quad, fixed_P3=None):
    t, y, e = data.t, data.oc, data.err
    E = data.cycles()

    def res(p):
        if fixed_P3 is None:
            P3, rest = p[3], p[4:7]
            q = p[7] if quad else 0.0
        else:
            P3, rest = fixed_P3, p[3:6]
            q = p[6] if quad else 0.0
        m = p[0] + p[1] * E + q * E ** 2 + ltte(t, p[2], P3, *rest)
        return (y - m) / e
    return res


def fit_ltte(data: OCData, quad=False, p3_min=0.8, p3_max=None, n_grid=400, n_peaks=4):
    """Fit an LTTE orbit (plus linear or quadratic ephemeris) to O-C data.

    Starting values come from a circular-orbit periodogram (linear least
    squares on a geometric grid of outer periods). The best ``n_peaks`` local
    minima are each refined with a grid of eccentricities, arguments of
    periastron and periastron times.

    Returns a dict with chi2, BIC, best parameters and derived quantities:
    ``P3_yr``, ``A_min``, ``e``, ``w_deg``, ``Tp``, ``a12sini_au`` and ``f_m_Msun``.
    """
    t, y, e = data.t, data.oc, data.err
    tc = data.tc
    E = data.cycles()
    N = len(data)
    span = data.span_yr
    p3_max = 3 * span if p3_max is None else p3_max
    grid = np.geomspace(p3_min, p3_max, n_grid)
    chis = []
    for P3 in grid:
        ph = 2 * np.pi * (t - tc) / (P3 * 365.25)
        cols = [np.ones_like(E), E] + ([E ** 2] if quad else []) + [np.sin(ph), np.cos(ph)]
        chis.append(_wlstsq(np.vstack(cols).T, y, e)[1])
    chis = np.array(chis)
    loc = [i for i in range(1, len(grid) - 1) if chis[i] <= chis[i - 1] and chis[i] <= chis[i + 1]]
    loc = sorted(loc, key=lambda i: chis[i])[:n_peaks] or [int(np.argmin(chis))]

    res = _ltte_residual(data, quad)
    lo = [-1, -1, 0, 0.5, tc - 40 * 365.25, -0.97, -0.97] + ([-1] if quad else [])
    hi = [1, 1, 1, 80, tc + 40 * 365.25, 0.97, 0.97] + ([1] if quad else [])
    xs = [1e-3, 1e-6, 1e-3, 1, 100, 0.1, 0.1] + ([1e-10] if quad else [])
    best = None
    for i in loc:
        for p0 in _ltte_starts(grid[i], 0.5 * np.ptp(y), tc, quad):
            try:
                sol = least_squares(res, p0, bounds=(lo, hi), x_scale=xs)
            except Exception:  # pragma: no cover - defensive
                continue
            if best is None or sol.cost < best.cost:
                best = sol
    J = best.jac
    try:
        err = np.sqrt(np.diag(np.linalg.inv(J.T @ J)))
    except np.linalg.LinAlgError:
        err = np.full(len(best.x), np.nan)
    p = best.x
    chi2 = 2 * best.cost
    k = len(p)
    ecc = p[5] ** 2 + p[6] ** 2
    w = np.degrees(np.arctan2(p[6], p[5])) % 360
    a12 = a12_sini(p[2], ecc, w)
    out = {"model": "ltte_quad" if quad else "ltte", "chi2": float(chi2), "k": k, "N": N,
           "bic": float(chi2 + k * np.log(N)), "p": [float(x) for x in p], "err": [float(x) for x in err],
           "pgram_P3": [float(x) for x in grid[loc]], "tc": tc,
           "A_min": float(p[2] * 1440), "eA_min": float(err[2] * 1440), "P3_yr": float(p[3]), "eP3_yr": float(err[3]),
           "e": float(ecc), "w_deg": float(w), "Tp": float(p[4]), "eTp": float(err[4]),
           "a12sini_au": float(a12), "f_m_Msun": float(mass_function(a12, p[3]))}
    if quad:
        out["dPdt_s_yr"] = float(2 * p[7] / data.period * _DAY_S_YR)
    return out


def fit_all(data: OCData, **kw):
    """Fit linear, quadratic, LTTE and LTTE + quadratic models. Returns a dict keyed by model name."""
    out = {"linear": fit_polynomial(data, 1), "quad": fit_polynomial(data, 2),
           "ltte": fit_ltte(data, quad=False, **kw), "ltte_quad": fit_ltte(data, quad=True, **kw)}
    out["tc"] = data.tc
    out["N"] = len(data)
    out["span_yr"] = data.span_yr
    return out


def best_model(fits):
    """Name of the model with the lowest BIC, and the BIC differences to it."""
    names = [k for k in ("linear", "quad", "ltte", "ltte_quad") if k in fits]
    bics = {k: fits[k]["bic"] for k in names}
    b = min(bics, key=bics.get)
    return b, {k: v - bics[b] for k, v in bics.items()}


def model_curve(fit, data: OCData, t):
    """Evaluate a fitted model at times ``t``. Returns (model, linear_part) in days."""
    t = np.asarray(t, float)
    E = (t - data.tc) / data.period
    if fit["model"] in ("linear", "quad"):
        c = fit["coef"]
        lin = c[0] + c[1] * E
        return lin + (c[2] * E ** 2 if len(c) > 2 else 0.0), lin
    p = fit["p"]
    lin = p[0] + p[1] * E
    q = p[7] if fit["model"] == "ltte_quad" else 0.0
    return lin + q * E ** 2 + ltte(t, *p[2:7]), lin


def profile_p3(data: OCData, p3_min=0.8, p3_max=12.0, n=160, quad=True, eccs=(0.05, 0.4, 0.7), progress=None):
    """Profile chi^2 versus fixed outer period P3 (all other LTTE parameters re-fitted).

    Used to check whether the best period is unique or has aliases.

    Returns a structured array with fields ``P3_yr, chi2, A_min, e``.
    """
    tc = data.tc
    y = data.oc
    rows = []
    for P3 in np.geomspace(p3_min, p3_max, n):
        res = _ltte_residual(data, quad, fixed_P3=P3)
        lo = [-1, -1, 0, tc - 40 * 365.25, -0.95, -0.95] + ([-1] if quad else [])
        hi = [1, 1, 1, tc + 40 * 365.25, 0.95, 0.95] + ([1] if quad else [])
        xs = [1e-3, 1e-6, 1e-3, 100, 0.1, 0.1] + ([1e-10] if quad else [])
        best = None
        for p0 in _ltte_starts(P3, 0.5 * np.ptp(y), tc, quad, eccs=eccs):
            p0 = p0[:3] + p0[4:]
            s = least_squares(res, p0, bounds=(lo, hi), x_scale=xs)
            if best is None or s.cost < best.cost:
                best = s
        p = best.x
        rows.append((P3, 2 * best.cost, p[2] * 1440, p[4] ** 2 + p[5] ** 2))
        if progress:
            progress(rows[-1])
    return np.array(rows, dtype=[("P3_yr", float), ("chi2", float), ("A_min", float), ("e", float)])
