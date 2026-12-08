"""Empirical phase templates and exposure-averaged template models."""
from __future__ import annotations

import numpy as np

__all__ = ["fold", "make_template", "template_flux"]


def fold(t, period, t0, shift=0.0):
    """Phase in [0, 1) of times ``t`` for ephemeris ``t0 + E * period`` shifted by ``shift`` (days)."""
    return ((np.asarray(t, float) - t0 - shift) / period) % 1.0


def make_template(phase, flux, nbins=600, smooth=True):
    """Median phase-binned template.

    Empty bins are filled by periodic linear interpolation, and an optional
    (1, 2, 1)/4 periodic smoothing is applied.

    Returns
    -------
    xc, tm : arrays of bin centres and template flux.
    """
    phase = np.asarray(phase, float) % 1.0
    flux = np.asarray(flux, float)
    idx = np.floor(phase * nbins).astype(int) % nbins
    order = np.argsort(idx, kind="stable")
    idx_s, flux_s = idx[order], flux[order]
    bounds = np.searchsorted(idx_s, np.arange(nbins + 1))
    tm = np.full(nbins, np.nan)
    for i in range(nbins):
        a, b = bounds[i], bounds[i + 1]
        if b > a:
            tm[i] = np.median(flux_s[a:b])
    ok = np.isfinite(tm)
    if ok.sum() < 2:
        raise ValueError("too few filled phase bins to build a template")
    xc = (np.arange(nbins) + 0.5) / nbins
    tm = np.interp(xc, xc[ok], tm[ok], period=1.0)
    if smooth:
        tm = (np.roll(tm, 1) + 2 * tm + np.roll(tm, -1)) / 4
    return xc, tm


def template_flux(t, shift, xc, tm, period, t0, exptime=0.0, nsub=15, exp_threshold=300.0):
    """Template evaluated at times ``t`` (days) for a time shift ``shift`` (days).

    For exposures longer than ``exp_threshold`` seconds the template is averaged
    over ``nsub`` sub-samples across the exposure (finite-integration smearing).
    """
    t = np.asarray(t, float)
    if exptime > exp_threshold:
        sub = np.linspace(-0.5, 0.5, nsub) * exptime / 86400.0
        return np.mean([np.interp(fold(t + u, period, t0, shift), xc, tm, period=1.0) for u in sub], axis=0)
    return np.interp(fold(t, period, t0, shift), xc, tm, period=1.0)
