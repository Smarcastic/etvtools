# etvtools

`etvtools` measures eclipse timing variations (ETVs) of eclipsing binaries and interprets them. It covers four kinds of signal:

- a **third body**, through the light-travel-time effect (LTTE);
- **secular period change**, which gives a parabolic O−C;
- **starspots**, which shift the primary and secondary minima in opposite directions;
- **long baselines**, built by timing ASAS-SN and SuperWASP photometry against a TESS template.

## Installation

```bash
pip install git+https://github.com/Smarcastic/etvtools
```

## Typical workflow

1. **TESS timings.** Run `sector_timings(t, flux, sector, exptime, P0, T0)`. It returns one O−C per sector, the primary-only and secondary-only O−C, and realistic errors.
2. **Starspot check.** Run `ps_correlation(tab["shiftP_d"], tab["shiftS_d"])`. A strongly positive r(P,S) with a clear signal means a real timing change. A value near zero or negative points to spots.
3. **Older data.**
   - Use `fetch_asassn(ra, dec)` with `read_asassn`, or `fetch_superwasp(ra, dec, path)` with `read_superwasp`.
   - Then run `binned_shifts(t, flux, xc, tm, P0, T0, bins="season")` for ASAS-SN or `bins=60.0` for SuperWASP.
   - The template `(xc, tm)` is built with `make_template(fold(t_tess, P0, T0, shift), flux_tess)` from TESS data aligned with the sector shifts.
4. **Combine.** `from_sources(P0, TESS=tab, **{"ASAS-SN": a, "SuperWASP": w}).with_floors()`.
5. **Fit.** `fit_all(data)` fits linear, quadratic, LTTE and LTTE+quadratic models. Then `best_model(fits)` picks the lowest BIC.
6. **Check aliases.** `profile_p3(data, 0.8, 12, 160)`.
7. **Physics.** `min_third_mass(fit["f_m_Msun"], m12)`.
8. **Plot.** `plot_oc(data, fits["ltte_quad"])` and `plot_primary_secondary(tab)`.

## Command line

```text
etvtools tess  LC.npz --period P0 --t0 T0 -o sectors.csv
etvtools fit   OC.csv [--m12 M] [--json fits.json]
etvtools scan  OC.csv --pmin 0.8 --pmax 12 -n 60 [-o scan.csv]
etvtools plot  OC.csv --model ltte_quad -o oc.png
etvtools mass  --A 4.3 --P3 2.75 --e 0.62 --w 105 --m12 1.6
```

Use `example` in place of `OC.csv` to run on the bundled V2904 Cyg data.

## File formats

- **O−C CSV.** Optional header lines `# key: value`. `# period:` is used when `--period` is not given. The columns are `bjd,oc_d,err_d,source`. Times are BJD_TDB in days and O−C values are in days.
- **Light curve.** Either a `.npz` with `t, f, sec, exp`, or a CSV with `time, flux, sector, exptime`. Times below 2,400,000 are taken as BTJD and have 2,457,000 added.

See [Method](method.md) for the algorithms and [API](api.md) for every function.
