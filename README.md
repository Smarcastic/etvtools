# etvtools

[![tests](https://github.com/Smarcastic/etvtools/actions/workflows/tests.yml/badge.svg)](https://github.com/Smarcastic/etvtools/actions/workflows/tests.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24981818.svg)](https://doi.org/10.5281/zenodo.24981818)

**Eclipse timing variations (ETVs) of eclipsing binaries from TESS, ASAS-SN and SuperWASP.**

`etvtools` measures how early or late the eclipses of a binary star arrive (the O−C diagram). It then tests whether the drift comes from a third star (light-travel-time effect, LTTE), from a period change, or from starspots. The package grew out of a 15-binary survey (Damugatla 2026, submitted to OEJV).

What it does:

- **TESS per-sector template timing.** Builds a median phase-binned template from the short-cadence data. Each sector is then fitted with a time shift, flux scale, offset and linear trend. The model is averaged over the exposure for the 600 s and 1800 s full-frame-image cadences. Errors come from the scatter of chunk-by-chunk shifts, so red noise from spots and systematics is included.
- **Starspot test r(P,S).** Primary-only and secondary-only shifts are measured in each sector. Spots move the two minima in opposite directions, while a third body moves them together, so the correlation r(P,S) tells the two cases apart.
- **Ground-based surveys.** Downloads and reads ASAS-SN (2014–2018) and SuperWASP (2004–2008) photometry, then slides the TESS template over seasonal bins with bootstrap errors. This extends the baseline to about 20 years.
- **Model fitting.** Fits linear, quadratic, LTTE (Irwin 1952) and LTTE + quadratic models with BIC comparison. Starting values come from a circular-orbit periodogram.
- **Outer-period profile χ² scan** to look for aliases.
- **Mass function**, a₁₂ sin i, K₁₂ and the **minimum third-body mass**.
- **O−C plots** and a small **command-line interface**.

## Install

```bash
pip install git+https://github.com/Smarcastic/etvtools
```

For development:

```bash
git clone https://github.com/Smarcastic/etvtools
cd etvtools
pip install -e ".[test]"
pytest
```

Python ≥ 3.10 with numpy, scipy, matplotlib and astropy.

## Quick start

The package ships the O−C data of V2904 Cyg (TIC 233760714): 11 TESS sectors, 4 ASAS-SN seasons and 6 SuperWASP bins.

```bash
etvtools fit example --m12 1.6        # compare models; prints P3, A, e, f(m), m3,min
etvtools scan example --pmin 1 --pmax 8 -n 40 -o scan.csv   # profile chi^2 over P3
etvtools plot example --model ltte_quad -o v2904cyg.png
etvtools mass --A 4.3 --P3 2.75 --e 0.62 --w 105 --m12 1.6
```

`etvtools fit example` gives P₃ = 2.750 ± 0.020 yr, A = 4.30 min, e = 0.62 (LTTE + quadratic, preferred by BIC).

The same steps in Python:

```python
import etvtools as et

data = et.load_example().with_floors()          # add per-source error floors
fits = et.fit_all(data)
best, dbic = et.best_model(fits)
f = fits["ltte_quad"]
print(best, f["P3_yr"], f["A_min"], et.min_third_mass(f["f_m_Msun"], m12=1.6))
```

TESS timing from your own light curve (arrays of BJD_TDB, flux, sector number and exposure time in seconds):

```python
tab = et.sector_timings(t, flux, sector, exptime, period=P0, t0=T0)
r, n = et.ps_correlation(tab["shiftP_d"], tab["shiftS_d"])   # starspot test
```

Command line: `etvtools tess lc.npz --period P0 --t0 T0 -o sectors.csv`. The `.npz` holds arrays `t` (BTJD or BJD), `f`, `sec` and `exp`. A `.csv` with columns `time, flux, sector, exptime` also works.

The O−C input format is a CSV with columns `bjd, oc_d, err_d, source` (days), plus an optional `# period: P0` header line.

See [`docs/`](docs/index.md) for the full guide and API.

## Citing

If you use `etvtools`, please cite the software: Damugatla, S. R. 2026, etvtools v0.1.0, Zenodo, [doi:10.5281/zenodo.24981818](https://doi.org/10.5281/zenodo.24981818) (see [`CITATION.cff`](CITATION.cff)). For the method, please also cite the survey paper (Damugatla 2026, submitted to OEJV).

## AI assistance

The code, tests and documentation of `etvtools` were written with the help of Claude (Anthropic), an AI assistant. They were refactored from research scripts that were also developed with Claude. The author checked the results against the original analysis: the bundled regression test reproduces the published V2904 Cyg fit, and the synthetic tests recover injected signals. Please report any problems in the [issue tracker](https://github.com/Smarcastic/etvtools/issues).

## License

MIT. See [LICENSE](LICENSE).

The bundled V2904 Cyg timings are derived from TESS (MAST), ASAS-SN and SuperWASP public data. Please acknowledge those surveys when you use them.
