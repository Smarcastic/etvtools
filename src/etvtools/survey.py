"""Ground-based survey photometry (ASAS-SN, SuperWASP): download, read and time against a TESS template.

Both surveys have sparse, noisy photometry, so a TESS template is slid over
binned data (calendar-year seasons for ASAS-SN, 60-day bins for SuperWASP) and
one time shift per bin is fitted. Errors come from bootstrap resampling.
"""
from __future__ import annotations

import html
import json
import re
import urllib.parse
import urllib.request

import numpy as np
from scipy.optimize import least_squares

from .template import template_flux

__all__ = ["fetch_asassn", "read_asassn", "fetch_superwasp", "read_superwasp", "season_of", "normalise_groups",
           "binned_shifts", "ASASSN_HJD_TO_BJD", "WASP_HJD_TO_BJD"]

#: approximate HJD(UTC) -> BJD(TDB) offsets (days), sufficient at survey precision
ASASSN_HJD_TO_BJD = 0.00077  # 2014-2018
WASP_HJD_TO_BJD = 0.00075  # 2004-2008
_UA = {"User-Agent": "etvtools (https://github.com/Smarcastic/etvtools)"}


def _get(url, timeout=90):
    req = urllib.request.Request(url, headers=_UA)
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read()


def fetch_asassn(ra, dec, radius=0.5, timeout=90):
    """Download the ASAS-SN Variable Stars Database V-band light curve nearest to (ra, dec) in degrees.

    Returns
    -------
    name, records : the ASAS-SN designation (or None) and the list of photometry records
        (dicts with ``hjd``, ``flux``, ``camera``, ...). ``records`` is None if nothing was found.
    """
    q = urllib.parse.urlencode({"ra": ra, "dec": dec, "radius": radius})
    page = _get("https://asas-sn.osu.edu/variables?" + q, timeout).decode("utf-8", "replace")
    ids = re.findall(r'href="/variables/([0-9a-f-]{36})"', page)
    if not ids:
        return None, None
    p = _get("https://asas-sn.osu.edu/variables/" + ids[0], timeout).decode("utf-8", "replace")
    nm = re.search(r"(ASASSN-V J[^\n<]+)", p)
    m = re.search(r"__lightCurveData = '(.*?)';", p, re.S)
    if not m:
        return (nm.group(1).strip() if nm else None), None
    return (nm.group(1).strip() if nm else None), json.loads(html.unescape(m.group(1)))


def read_asassn(records):
    """Convert ASAS-SN records (list of dicts, or path to a JSON file) to arrays.

    Returns ``t`` (BJD_TDB), ``flux`` (normalised per camera) and ``camera``.
    """
    if isinstance(records, (str, bytes)) or hasattr(records, "__fspath__"):
        with open(records) as fh:
            records = json.load(fh)
    t = np.array([x["hjd"] for x in records], float) + ASASSN_HJD_TO_BJD
    f = np.array([x["flux"] if x["flux"] is not None else np.nan for x in records], float)
    cam = np.array([str(x.get("camera", "")) for x in records])
    ok = np.isfinite(f) & (f > 0) & np.isfinite(t)
    t, f, cam = t[ok], f[ok], cam[ok]
    return t, normalise_groups(f, cam), cam


def fetch_superwasp(ra, dec, path, radius_arcmin=1.0, timeout=300):
    """Download the SuperWASP light curve (FITS) of the nearest 1SWASP object from wasp.cerit-sc.cz.

    Returns the 1SWASP name, or None if no object was found.
    """
    q = urllib.parse.urlencode({"objid": "", "ra": ra, "dec": dec, "radius": radius_arcmin,
                                "radiusUnit": "arcmin", "limit": 5})
    pg = _get("https://wasp.cerit-sc.cz/search?" + q, 90).decode("utf-8", "replace")
    ids = re.findall(r"1SWASP J[0-9.]+[+-][0-9.]+", re.sub("<[^>]*>", " ", pg))
    if not ids:
        return None
    data = _get("https://wasp.cerit-sc.cz/download?" + urllib.parse.urlencode({"object": ids[0]}), timeout)
    with open(path, "wb") as fh:
        fh.write(data)
    return ids[0]


def read_superwasp(path):
    """Read a SuperWASP FITS light curve.

    Returns ``t`` (BJD_TDB), ``flux`` (TAMFLUX2, normalised per camera and season),
    ``err`` and ``camera``.
    """
    from astropy.io import fits

    with fits.open(path) as hd:
        w = hd[1].data
        tw = w["TMID"] / 86400.0 + 2453005.5 + WASP_HJD_TO_BJD
        fw = np.array(w["TAMFLUX2"], float)
        ew = np.array(w["TAMFLUX2_ERR"], float)
        ids = w["IMAGEID"]
        cam = np.array([str(x)[:3] for x in ids]) if ids.dtype.kind in "SU" else np.zeros(len(w)).astype(str)
    ok = np.isfinite(fw) & (fw > 0) & np.isfinite(ew)
    tw, fw, ew, cam = tw[ok], fw[ok], ew[ok], cam[ok]
    yr = season_of(tw)
    keys = np.char.add(np.char.add(cam.astype(str), "_"), yr.astype(str))
    return tw, normalise_groups(fw, keys), ew, cam


def season_of(t):
    """Observing-season year of BJD ``t`` (calendar year, boundary shifted ~18 days into January)."""
    return np.floor(2000 + (np.asarray(t, float) - 2451544.5) / 365.25 - 0.05).astype(int)


def normalise_groups(flux, keys):
    """Divide ``flux`` by its median within each group given by ``keys``."""
    flux = np.array(flux, float)
    keys = np.asarray(keys)
    for k in np.unique(keys):
        m = keys == k
        flux[m] /= np.median(flux[m])
    return flux


def _fit_bin(t, f, xc, tm, period, t0, f_scale, x0=None, n_starts=23):
    def res(p):
        return p[1] * (template_flux(t, p[0], xc, tm, period, t0) - 1) + 1 + p[2] - f

    starts = [x0] if x0 is not None else np.linspace(-0.22, 0.22, n_starts) * period
    best = None
    for s0 in starts:
        sol = least_squares(res, [s0, 1.0, 0.0], loss="soft_l1", f_scale=f_scale,
                            bounds=([-0.25 * period, 0.3, -1], [0.25 * period, 3, 1]))
        if best is None or sol.cost < best.cost:
            best = sol
    return best


def binned_shifts(t, flux, xc, tm, period, t0, bins="season", min_points=25, n_boot=300, f_scale=0.05, seed=1):
    """Time shift of survey photometry relative to a template, one per bin.

    Parameters
    ----------
    t, flux : BJD_TDB and normalised flux
    xc, tm : template from :func:`etvtools.template.make_template`
    bins : ``"season"`` (calendar-year seasons), a bin width in days (float), or an integer label array
    min_points : skip bins with fewer points
    n_boot : bootstrap resamples for the error
    f_scale : soft-L1 loss scale (relative flux)

    Returns
    -------
    Structured array with ``t_mid, shift_d, err_d, scale, n, rms, bin``.
    """
    t = np.asarray(t, float)
    flux = np.asarray(flux, float)
    if isinstance(bins, str) and bins == "season":
        lab = season_of(t)
    elif np.isscalar(bins):
        lab = np.floor((t - t.min()) / float(bins)).astype(int)
    else:
        lab = np.asarray(bins)
    rng = np.random.default_rng(seed)
    rows = []
    for b in np.unique(lab):
        m = lab == b
        n = int(m.sum())
        if n < min_points:
            continue
        tt, ff = t[m], flux[m]
        best = _fit_bin(tt, ff, xc, tm, period, t0, f_scale)
        bs = []
        for _ in range(n_boot):
            i = rng.integers(0, n, n)
            bs.append(_fit_bin(tt[i], ff[i], xc, tm, period, t0, f_scale, x0=best.x[0]).x[0])
        bs = np.array(bs)
        e = 1.4826 * np.median(np.abs(bs - np.median(bs))) if n_boot > 0 else np.nan
        rows.append((float(np.median(tt)), best.x[0], e, best.x[1], n, float(np.std(best.fun)), int(b)))
    return np.array(rows, dtype=[("t_mid", float), ("shift_d", float), ("err_d", float), ("scale", float),
                                 ("n", int), ("rms", float), ("bin", int)])
