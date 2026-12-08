"""O-C data container and CSV input/output."""
from __future__ import annotations

import csv
from dataclasses import dataclass, field

import numpy as np

__all__ = ["OCData", "DEFAULT_FLOORS", "DEFAULT_MAX_ERR", "read_oc_csv", "write_oc_csv", "write_table", "read_table",
           "from_sources", "example_path", "load_example"]


def example_path():
    """Path of the bundled example O-C table (V2904 Cyg = TIC 233760714)."""
    from importlib.resources import files

    return str(files("etvtools") / "data" / "v2904cyg_oc.csv")


def load_example():
    """Bundled V2904 Cyg O-C data (TESS + ASAS-SN + SuperWASP), raw errors (no floors applied)."""
    return read_oc_csv(example_path())

#: error floors (days) added in quadrature, per source
DEFAULT_FLOORS = {"TESS": 0.00020, "ASAS-SN": 0.00150, "SuperWASP": 0.00070}
#: points with raw errors above these (days) are dropped
DEFAULT_MAX_ERR = {"ASAS-SN": 0.006, "SuperWASP": 0.003}


@dataclass
class OCData:
    """O-C timing data relative to a linear ephemeris.

    Attributes
    ----------
    t : BJD_TDB of each point (days)
    oc : O-C (days)
    err : 1-sigma errors (days)
    source : label per point (e.g. "TESS", "ASAS-SN", "SuperWASP")
    period : reference period P0 (days), used for the cycle number
    meta : free-form metadata
    """

    t: np.ndarray
    oc: np.ndarray
    err: np.ndarray
    source: np.ndarray
    period: float
    meta: dict = field(default_factory=dict)

    def __post_init__(self):
        self.t = np.asarray(self.t, float)
        self.oc = np.asarray(self.oc, float)
        self.err = np.asarray(self.err, float)
        self.source = np.asarray(self.source, dtype=object)
        o = np.argsort(self.t)
        self.t, self.oc, self.err, self.source = self.t[o], self.oc[o], self.err[o], self.source[o]

    def __len__(self):
        return len(self.t)

    @property
    def tc(self):
        """Reference epoch: the median time of the data."""
        return float(np.median(self.t))

    def cycles(self, t=None):
        """Cycle number (continuous) relative to ``tc``."""
        t = self.t if t is None else np.asarray(t, float)
        return (t - self.tc) / self.period

    @property
    def span_yr(self):
        return float(np.ptp(self.t) / 365.25)

    def with_floors(self, floors=None, max_err=None):
        """Copy with error floors added in quadrature and noisy points removed."""
        floors = DEFAULT_FLOORS if floors is None else floors
        max_err = DEFAULT_MAX_ERR if max_err is None else max_err
        keep = np.ones(len(self), bool)
        err = self.err.copy()
        for i, s in enumerate(self.source):
            if s in max_err and err[i] >= max_err[s]:
                keep[i] = False
            err[i] = np.hypot(err[i], floors.get(s, 0.0))
        return OCData(self.t[keep], self.oc[keep], err[keep], self.source[keep], self.period, dict(self.meta))


def read_oc_csv(path, period=None):
    """Read an O-C table with columns ``bjd, oc_d, err_d[, source]``.

    Comment lines starting with ``#`` may carry ``# key: value`` metadata; a
    ``period`` entry is used if ``period`` is not given.
    """
    meta = {}
    rows = []
    with open(path, newline="") as fh:
        lines = []
        for line in fh:
            if line.startswith("#"):
                if ":" in line:
                    k, v = line[1:].split(":", 1)
                    meta[k.strip()] = v.strip()
                continue
            lines.append(line)
    for r in csv.DictReader(lines):
        rows.append(r)
    if period is None:
        if "period" not in meta:
            raise ValueError("period not given and not found in file header")
        period = float(meta["period"])
    t = [float(r["bjd"]) for r in rows]
    oc = [float(r["oc_d"]) for r in rows]
    err = [float(r["err_d"]) for r in rows]
    src = [r.get("source") or "data" for r in rows]
    return OCData(t, oc, err, src, float(period), meta)


def write_oc_csv(path, data: OCData):
    """Write an :class:`OCData` to CSV (inverse of :func:`read_oc_csv`)."""
    with open(path, "w", newline="") as fh:
        fh.write("# period: %.10f\n" % data.period)
        for k, v in data.meta.items():
            if k != "period":
                fh.write("# %s: %s\n" % (k, v))
        fh.write("bjd,oc_d,err_d,source\n")
        for a, b, c, d in zip(data.t, data.oc, data.err, data.source):
            fh.write("%.6f,%.7f,%.7f,%s\n" % (a, b, c, d))


def write_table(path, table):
    """Write a structured array (e.g. from :func:`etvtools.tess.sector_timings`) to CSV."""
    names = table.dtype.names
    with open(path, "w", newline="") as fh:
        fh.write(",".join(names) + "\n")
        for row in table:
            fh.write(",".join(("%d" % v) if table.dtype[n].kind in "iu" else ("%.7f" % v)
                              for n, v in zip(names, row)) + "\n")


def read_table(path):
    """Read a CSV table written by :func:`write_table` into a structured array."""
    return np.atleast_1d(np.genfromtxt(path, delimiter=",", names=True))


def from_sources(period, **tables):
    """Combine timing tables (structured arrays with ``t_mid, shift_d, err_d``) keyed by source name.

    Example: ``from_sources(P, TESS=sectors, **{"ASAS-SN": seasons})``.
    """
    t, y, e, s = [], [], [], []
    for name, tab in tables.items():
        if tab is None or len(tab) == 0:
            continue
        tab = np.atleast_1d(tab)
        t += list(tab["t_mid"])
        y += list(tab["shift_d"])
        e += list(tab["err_d"])
        s += [name] * len(tab)
    return OCData(t, y, e, s, period)
