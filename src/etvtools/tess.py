"""Per-sector eclipse timing of TESS light curves against an empirical template.

For each sector the whole light curve is fitted with the phase template, with a
time shift, flux scale, offset and linear trend as free parameters. The shift
is the O-C of that sector relative to the linear ephemeris ``(t0, period)``.

Errors: the sector is cut into chunks of length ``max(2P, 1.5 d)``. Each chunk
gets its own shift, and the error is the robust scatter of the chunk shifts
divided by sqrt(n_chunks), never smaller than the formal error. This captures
red noise from spots and systematics.

Primary-only and secondary-only shifts are measured in phase windows of
+-``window`` around each minimum.
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import least_squares

from .template import fold, make_template, template_flux

__all__ = ["fit_shift", "sector_timings", "ps_correlation", "SECTOR_COLUMNS"]

SECTOR_COLUMNS = ("sector", "texp", "t_mid", "shift_d", "err_d", "err_formal_d", "n_chunks", "rms", "n",
                  "shiftP_d", "errP_d", "shiftS_d", "errS_d")


def fit_shift(t, flux, xc, tm, period, t0, exptime=120.0, shift0=0.0, trend=True, f_scale=0.01):
    """Fit one stretch of light curve with the template.

    Model: ``scale * (template(t - shift) - 1) + 1 + offset + slope * (t - median(t))``.

    Returns
    -------
    params : array (shift, scale, offset, slope)
    err : formal 1-sigma error of the shift (days)
    rms : rms of the residuals
    """
    t = np.asarray(t, float)
    flux = np.asarray(flux, float)
    tmid = np.median(t)

    def res(p):
        m = p[1] * (template_flux(t, p[0], xc, tm, period, t0, exptime) - 1) + 1 + p[2]
        if trend:
            m = m + p[3] * (t - tmid)
        return m - flux

    sol = least_squares(res, [shift0, 1.0, 0.0, 0.0], x_scale=[1e-3, 0.01, 0.01, 0.001],
                        loss="soft_l1", f_scale=f_scale)
    J = sol.jac if trend else sol.jac[:, :3]
    npar = J.shape[1]
    try:
        cov = np.linalg.inv(J.T @ J) * np.sum(sol.fun ** 2) / max(len(t) - npar, 1)
        err = float(np.sqrt(cov[0, 0]))
    except np.linalg.LinAlgError:
        err = np.nan
    return sol.x, err, float(np.std(sol.fun))


def _chunk_error(t, flux, xc, tm, period, t0, exptime, shift):
    L = max(2 * period, 1.5)
    edges = np.arange(t.min(), t.max() + L, L)
    cs = []
    for a, b in zip(edges[:-1], edges[1:]):
        m = (t >= a) & (t < b)
        if m.sum() < 20 or (t[m].max() - t[m].min()) < 0.8 * L:
            continue
        pc, ec, _ = fit_shift(t[m], flux[m], xc, tm, period, t0, exptime, shift)
        if np.isfinite(ec):
            cs.append(pc[0])
    cs = np.array(cs)
    if len(cs) >= 3:
        sd = 1.4826 * np.median(np.abs(cs - np.median(cs)))
        return sd / np.sqrt(len(cs)), len(cs)
    return np.nan, len(cs)


def sector_timings(t, flux, sector, exptime, period, t0, n_iter=3, nbins=600, window=0.12,
                   ref_max_exptime=200.0, split=True):
    """Measure one eclipse-timing shift per TESS sector.

    Parameters
    ----------
    t : array, BJD_TDB (days)
    flux : array, flux (any normalisation; each sector is divided by its median)
    sector : array of sector numbers
    exptime : array of exposure times (s), per point
    period, t0 : linear ephemeris
    n_iter : template iterations (template rebuilt from data aligned with current shifts)
    ref_max_exptime : only cadences <= this (s) build the template; all data if none are
    window : half-width in phase of the primary/secondary windows
    split : also measure primary-only and secondary-only shifts

    Returns
    -------
    numpy structured array with fields ``SECTOR_COLUMNS`` (times/shifts in days).
    """
    t = np.asarray(t, float)
    flux = np.asarray(flux, float)
    sector = np.asarray(sector)
    exptime = np.asarray(exptime, float) * np.ones_like(t)
    good = np.isfinite(t) & np.isfinite(flux)
    t, flux, sector, exptime = t[good], flux[good], sector[good], exptime[good]
    secs = np.unique(sector)
    fn = np.empty_like(flux)
    for k in secs:
        m = sector == k
        fn[m] = flux[m] / np.median(flux[m])
    ref = exptime <= ref_max_exptime
    if not ref.any():
        ref = np.ones_like(ref)
    shifts = {k: 0.0 for k in secs}
    rows = []
    for it in range(n_iter):
        use = [k for k in secs if ((sector == k) & ref).any()]
        ph = np.concatenate([fold(t[(sector == k) & ref], period, t0, shifts[k]) for k in use])
        ff = np.concatenate([fn[(sector == k) & ref] for k in use])
        xc, tm = make_template(ph, ff, nbins)
        last = it == n_iter - 1
        for k in secs:
            m = sector == k
            tt, ff_ = t[m], fn[m]
            te = float(np.median(exptime[m]))
            p, e, rms = fit_shift(tt, ff_, xc, tm, period, t0, te, shifts[k])
            shifts[k] = p[0]
            if not last:
                continue
            ech, nch = _chunk_error(tt, ff_, xc, tm, period, t0, te, p[0])
            err = np.nanmax([e, ech]) if np.isfinite(ech) else 3 * e
            ps = [np.nan] * 4
            if split:
                phk = fold(tt, period, t0, p[0])
                for j, c in enumerate((0.0, 0.5)):
                    w = np.abs(((phk - c + 0.5) % 1.0) - 0.5) < window
                    if w.sum() < 30:
                        continue
                    pw, ew, _ = fit_shift(tt[w], ff_[w], xc, tm, period, t0, te, p[0])
                    ps[2 * j] = pw[0]
                    ps[2 * j + 1] = ew * err / e if e > 0 else np.nan
            rows.append((int(k), te, float(np.median(tt)), p[0], err, e, nch, rms, int(m.sum()), *ps))
    dtype = [(c, int if c in ("sector", "n_chunks", "n") else float) for c in SECTOR_COLUMNS]
    return np.array(rows, dtype=dtype)


def ps_correlation(shift_primary, shift_secondary):
    """Pearson correlation r(P, S) of primary-only and secondary-only shifts.

    Starspots shift the two minima in opposite directions (r < 0 or ~0); a
    light-travel-time effect or a genuine period change moves both together
    (r close to +1, given enough signal).

    Returns
    -------
    r, n : correlation coefficient and number of sectors used.
    """
    p = np.asarray(shift_primary, float)
    s = np.asarray(shift_secondary, float)
    ok = np.isfinite(p) & np.isfinite(s)
    if ok.sum() < 3:
        return np.nan, int(ok.sum())
    return float(np.corrcoef(p[ok], s[ok])[0, 1]), int(ok.sum())
