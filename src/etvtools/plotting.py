"""O-C and primary-vs-secondary plots (matplotlib)."""
from __future__ import annotations

import numpy as np

from .models import model_curve
from .oc import OCData
from .tess import ps_correlation

__all__ = ["bjd_to_year", "plot_oc", "plot_primary_secondary"]

_STYLE = {"TESS": ("o", "C0"), "ASAS-SN": ("s", "0.5"), "SuperWASP": ("^", "C2")}


def bjd_to_year(t):
    return 2000 + (np.asarray(t, float) - 2451544.5) / 365.25


def plot_oc(data: OCData, fit=None, ax=None, title=None):
    """O-C diagram in minutes against year.

    If ``fit`` (one model dict from :func:`etvtools.models.fit_all`) is given, its
    linear part is removed from data and model, and the model is drawn.
    """
    import matplotlib.pyplot as plt

    if ax is None:
        _, ax = plt.subplots(figsize=(6, 3))
    tt = np.linspace(data.t.min() - 100, data.t.max() + 100, 2000)
    if fit is not None:
        _, lin = model_curve(fit, data, data.t)
        mm, mlin = model_curve(fit, data, tt)
    else:
        lin = 0.0
    for s in np.unique(data.source):
        m = data.source == s
        mk, col = _STYLE.get(s, ("D", None))
        ax.errorbar(bjd_to_year(data.t[m]), (data.oc[m] - (lin[m] if fit is not None else 0)) * 1440,
                    data.err[m] * 1440, fmt=mk, ms=3, lw=0.8, color=col, label=s)
    if fit is not None:
        ax.plot(bjd_to_year(tt), (mm - mlin) * 1440, "r-", lw=1, label=fit["model"])
    ax.set_xlabel("Year")
    ax.set_ylabel("O-C (min)")
    if title:
        ax.set_title(title)
    ax.legend(fontsize=7)
    return ax


def plot_primary_secondary(table, ax=None, title=None):
    """Primary-only and secondary-only TESS shifts per sector, with r(P,S) in the title."""
    import matplotlib.pyplot as plt

    if ax is None:
        _, ax = plt.subplots(figsize=(6, 3))
    yr = bjd_to_year(table["t_mid"])
    ax.errorbar(yr, table["shiftP_d"] * 1440, table["errP_d"] * 1440, fmt="o", ms=3, label="primary")
    ax.errorbar(yr + 0.02, table["shiftS_d"] * 1440, table["errS_d"] * 1440, fmt="^", ms=3, label="secondary")
    r, n = ps_correlation(table["shiftP_d"], table["shiftS_d"])
    ax.set_title(("%s   " % title if title else "") + "r(P,S) = %+.2f (n=%d)" % (r, n))
    ax.set_xlabel("Year")
    ax.set_ylabel("O-C (min)")
    ax.legend(fontsize=7)
    return ax
