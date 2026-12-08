"""Command-line interface: ``etvtools {tess,fit,scan,plot,mass,example}``."""
from __future__ import annotations

import argparse
import json
import sys

import numpy as np

from . import __version__
from .models import best_model, fit_all, profile_p3
from .oc import example_path, read_oc_csv, write_table
from .physics import min_third_mass


def _load_lc(path):
    """TESS light curve from .npz (keys t, f, sec, exp) or CSV (columns time, flux, sector, exptime)."""
    if path.endswith(".npz"):
        d = np.load(path)
        t = d["t"]
        if np.nanmedian(t) < 2400000:  # BTJD -> BJD
            t = t + 2457000.0
        return t, d["f"], d["sec"], d["exp"]
    d = np.genfromtxt(path, delimiter=",", names=True)
    t = d["time"]
    if np.nanmedian(t) < 2400000:
        t = t + 2457000.0
    return t, d["flux"], d["sector"], d["exptime"]


def _oc(args):
    from .oc import DEFAULT_FLOORS

    data = read_oc_csv(args.oc, period=args.period)
    if args.no_floors:
        return data
    return data.with_floors(DEFAULT_FLOORS)


def cmd_tess(args):
    from .tess import ps_correlation, sector_timings

    t, f, s, ex = _load_lc(args.lightcurve)
    tab = sector_timings(t, f, s, ex, args.period, args.t0, window=args.window)
    write_table(args.output, tab)
    for r in tab:
        print("S%3d %5.0fs  O-C %+8.2f +- %5.2f min   P %+8.2f   S %+8.2f" %
              (r["sector"], r["texp"], r["shift_d"] * 1440, r["err_d"] * 1440, r["shiftP_d"] * 1440, r["shiftS_d"] * 1440))
    r, n = ps_correlation(tab["shiftP_d"], tab["shiftS_d"])
    print("r(P,S) = %+.2f from %d sectors  ->  wrote %s" % (r, n, args.output))


def cmd_fit(args):
    data = _oc(args)
    fits = fit_all(data, p3_max=args.p3_max)
    b, dbic = best_model(fits)
    print("N = %d points, span %.1f yr" % (len(data), data.span_yr))
    for k in ("linear", "quad", "ltte", "ltte_quad"):
        x = fits[k]
        extra = ""
        if k == "quad":
            extra = "dP/dt = %+.4f +- %.4f s/yr" % (x["dPdt_s_yr"], x["e_dPdt_s_yr"])
        elif k.startswith("ltte"):
            extra = "P3 = %.3f +- %.3f yr  A = %.2f min  e = %.2f  f(m) = %.4f Msun" % (
                x["P3_yr"], x["eP3_yr"], x["A_min"], x["e"], x["f_m_Msun"])
            if args.m12:
                extra += "  m3,min = %.2f Msun" % min_third_mass(x["f_m_Msun"], args.m12)
        print("%-10s chi2 %9.1f  k %d  dBIC %7.1f  %s" % (k, x["chi2"], x["k"], dbic[k], extra))
    print("preferred by BIC:", b)
    if args.json:
        with open(args.json, "w") as fh:
            json.dump(fits, fh, indent=1, default=float)


def cmd_scan(args):
    data = _oc(args)
    tab = profile_p3(data, args.pmin, args.pmax, args.n, quad=not args.no_quad,
                     progress=lambda r: print("P3 %7.3f yr  chi2 %9.1f  A %6.2f min  e %.2f" % r, flush=True))
    if args.output:
        write_table(args.output, tab)
    i = int(np.argmin(tab["chi2"]))
    print("minimum chi2 %.1f at P3 = %.3f yr" % (tab["chi2"][i], tab["P3_yr"][i]))


def cmd_plot(args):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from .models import fit_ltte, fit_polynomial
    from .plotting import plot_oc

    data = _oc(args)
    fit = None
    if args.model == "quad":
        fit = fit_polynomial(data, 2)
    elif args.model == "linear":
        fit = fit_polynomial(data, 1)
    elif args.model in ("ltte", "ltte_quad"):
        fit = fit_ltte(data, quad=args.model == "ltte_quad")
    ax = plot_oc(data, fit, title=args.title)
    plt.tight_layout()
    ax.figure.savefig(args.output, dpi=200)
    print("wrote", args.output)


def cmd_mass(args):
    from .physics import a12_sini, k12, mass_function

    a = a12_sini(args.A / 1440.0, args.e, args.w)
    f = mass_function(a, args.P3)
    print("a12 sin i = %.4f au   f(m3) = %.5f Msun   K12 = %.2f km/s   m3,min = %.3f Msun (m12 = %.2f)" %
          (a, f, k12(a, args.P3, args.e), min_third_mass(f, args.m12), args.m12))


def main(argv=None):
    p = argparse.ArgumentParser(prog="etvtools", description="Eclipse timing variations of eclipsing binaries.")
    p.add_argument("--version", action="version", version="etvtools " + __version__)
    sub = p.add_subparsers(dest="cmd", required=True)

    s = sub.add_parser("tess", help="per-sector TESS O-C from a light curve (.npz or .csv)")
    s.add_argument("lightcurve")
    s.add_argument("--period", type=float, required=True, help="period P0 (d)")
    s.add_argument("--t0", type=float, required=True, help="reference primary minimum T0 (BJD_TDB)")
    s.add_argument("--window", type=float, default=0.12, help="half-width (phase) of primary/secondary windows")
    s.add_argument("-o", "--output", default="sectors.csv")
    s.set_defaults(func=cmd_tess)

    def oc_args(s):
        s.add_argument("oc", help="O-C CSV with columns bjd,oc_d,err_d,source (or 'example')")
        s.add_argument("--period", type=float, default=None, help="P0 (d); default from file header")
        s.add_argument("--no-floors", action="store_true", help="do not add per-source error floors")

    s = sub.add_parser("fit", help="fit linear / quadratic / LTTE / LTTE+quadratic models, compare BIC")
    oc_args(s)
    s.add_argument("--m12", type=float, default=None, help="binary mass (Msun) for the minimum third-body mass")
    s.add_argument("--p3-max", type=float, default=None, help="longest outer period searched (yr)")
    s.add_argument("--json", default=None, help="write all fits to this JSON file")
    s.set_defaults(func=cmd_fit)

    s = sub.add_parser("scan", help="profile chi^2 over the outer period P3")
    oc_args(s)
    s.add_argument("--pmin", type=float, default=0.8)
    s.add_argument("--pmax", type=float, default=12.0)
    s.add_argument("-n", type=int, default=60)
    s.add_argument("--no-quad", action="store_true", help="LTTE + linear instead of LTTE + quadratic")
    s.add_argument("-o", "--output", default=None)
    s.set_defaults(func=cmd_scan)

    s = sub.add_parser("plot", help="O-C diagram with a fitted model")
    oc_args(s)
    s.add_argument("--model", default="ltte_quad", choices=["none", "linear", "quad", "ltte", "ltte_quad"])
    s.add_argument("--title", default=None)
    s.add_argument("-o", "--output", default="oc.png")
    s.set_defaults(func=cmd_plot)

    s = sub.add_parser("mass", help="mass function and minimum third-body mass from LTTE parameters")
    s.add_argument("--A", type=float, required=True, help="LTTE amplitude parameter (min)")
    s.add_argument("--P3", type=float, required=True, help="outer period (yr)")
    s.add_argument("--e", type=float, default=0.0)
    s.add_argument("--w", type=float, default=90.0, help="argument of periastron (deg)")
    s.add_argument("--m12", type=float, required=True, help="binary mass (Msun)")
    s.set_defaults(func=cmd_mass)

    args = p.parse_args(argv)
    if getattr(args, "oc", None) == "example":
        args.oc = example_path()
    args.func(args)
    return 0


if __name__ == "__main__":  # pragma: no cover
    sys.exit(main())
