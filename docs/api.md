# API reference

All times are in days (BJD_TDB), O−C values in days, outer periods in years, and masses in M☉. Every function has a numpy-style docstring, which you can read with `help(etvtools.<name>)`.

## `etvtools.template`

| Function | Purpose |
|---|---|
| `fold(t, period, t0, shift=0)` | Phase in [0, 1) |
| `make_template(phase, flux, nbins=600, smooth=True)` | Median phase-binned template `(xc, tm)` |
| `template_flux(t, shift, xc, tm, period, t0, exptime=0)` | Template model, averaged over the exposure if needed |

## `etvtools.tess`

| Function | Purpose |
|---|---|
| `sector_timings(t, flux, sector, exptime, period, t0, n_iter=3, nbins=600, window=0.12)` | Structured array with `sector, texp, t_mid, shift_d, err_d, err_formal_d, n_chunks, rms, n, shiftP_d, errP_d, shiftS_d, errS_d` |
| `fit_shift(t, flux, xc, tm, period, t0, exptime, shift0)` | Fit a single stretch of light curve |
| `ps_correlation(shiftP, shiftS)` | `(r, n)` |

## `etvtools.survey`

| Function | Purpose |
|---|---|
| `fetch_asassn(ra, dec, radius=0.5)` | `(name, records)` from the ASAS-SN Variable Stars Database |
| `read_asassn(records_or_path)` | `(t_bjd, flux_norm, camera)` |
| `fetch_superwasp(ra, dec, path)` | Download the FITS file and return the 1SWASP name |
| `read_superwasp(path)` | `(t_bjd, flux_norm, err, camera)` |
| `binned_shifts(t, flux, xc, tm, period, t0, bins="season", min_points=25, n_boot=300)` | Structured array with `t_mid, shift_d, err_d, scale, n, rms, bin` |
| `season_of(t)`, `normalise_groups(flux, keys)` | Helpers |

## `etvtools.oc`

| Name | Purpose |
|---|---|
| `OCData(t, oc, err, source, period, meta)` | Container. Has `.cycles()`, `.tc`, `.span_yr` and `.with_floors(floors, max_err)` |
| `read_oc_csv(path, period=None)` / `write_oc_csv(path, data)` | O−C CSV input and output |
| `from_sources(period, TESS=tab, **{"ASAS-SN": a})` | Combine timing tables |
| `write_table`, `read_table` | Structured array to CSV and back |
| `load_example()` | Bundled V2904 Cyg data |

## `etvtools.models`

| Function | Purpose |
|---|---|
| `fit_polynomial(data, degree)` | Linear or quadratic fit. Returns `chi2, bic, coef`, and also `dPdt_s_yr` for degree 2 |
| `fit_ltte(data, quad=False, p3_min=0.8, p3_max=None)` | LTTE fit. Returns `P3_yr, A_min, e, w_deg, Tp, a12sini_au, f_m_Msun, chi2, bic, p, err` |
| `fit_all(data)` | All four models |
| `best_model(fits)` | `(name, ΔBIC dict)` |
| `model_curve(fit, data, t)` | `(model, linear_part)` |
| `profile_p3(data, p3_min, p3_max, n, quad=True)` | Structured array with `P3_yr, chi2, A_min, e` |

## `etvtools.physics`

`ltte`, `kepler`, `a12_sini(A_days, e, w_deg)`, `mass_function(a12sini_au, P3_yr)`, `min_third_mass(f_m, m12)`, `k12(a12sini_au, P3_yr, e)` and `AU_DAY`.

## `etvtools.plotting`

`plot_oc(data, fit=None, ax=None)`, `plot_primary_secondary(table, ax=None)` and `bjd_to_year(t)`.
