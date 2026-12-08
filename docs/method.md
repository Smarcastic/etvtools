# Method

## TESS template timing (`etvtools.tess.sector_timings`)

1. Each sector is divided by its median flux.
2. **Template.** Short-cadence data (≤ 200 s) are folded on the linear ephemeris, shifted by each sector's current shift. The template is the median in 600 phase bins, with empty bins interpolated periodically and a (1, 2, 1)/4 smoothing applied. It is rebuilt three times as the shifts converge.
3. **Sector fit.** Each sector is fitted with `scale·(template(t − Δt) − 1) + 1 + offset + slope·(t − t_mid)`. This uses a soft-L1 loss, which is robust to flares and outliers. For exposures longer than 300 s the template is averaged over 15 sub-samples across the exposure.
4. **Errors.** The sector is cut into chunks of length max(2P, 1.5 d), and each chunk gets its own shift. The error is 1.4826 × MAD(chunk shifts) / √n_chunks, and never less than the formal least-squares error. With fewer than three chunks it is three times the formal error.
5. **Primary/secondary split.** The same fit is applied only to data within ±0.12 in phase of each minimum. The formal errors are scaled by the ratio of chunk error to formal error.

The shift Δt is the O−C of the sector, in days, relative to `T0 + E·P0`. Shifts share an arbitrary common offset, set by the alignment of the template.

## Starspot test (`ps_correlation`)

A dark spot that migrates in longitude distorts the two minima in opposite senses, so the primary and secondary O−C are anticorrelated (Tran et al. 2013). An LTTE or a real period change moves both minima by the same amount. r(P,S) is the Pearson correlation of the primary-only and secondary-only shifts across sectors. It is only meaningful when the timing signal is larger than the per-sector errors.

## Survey photometry (`etvtools.survey`)

- **ASAS-SN.** V-band data from the Variable Stars Database. Each camera is normalised separately, the data are binned into calendar-year seasons (≥ 25 points per season), and HJD is converted to BJD with +0.00077 d.
- **SuperWASP.** TAMFLUX2 from the DR1 archive mirror at wasp.cerit-sc.cz. Data are normalised per camera and season and grouped into 60-day bins (≥ 150 points per bin). HJD is converted to BJD with +0.00075 d.
- **Fit.** The TESS template is fitted with a shift, scale and offset, using a soft-L1 loss and 23 starting shifts across ±0.22 P. Errors come from bootstrap resampling.

## Error floors

When surveys are combined, `OCData.with_floors()` adds floors in quadrature: 0.0002 d for TESS, 0.0015 d for ASAS-SN and 0.0007 d for SuperWASP. It drops ASAS-SN seasons with errors ≥ 0.006 d and SuperWASP bins with errors ≥ 0.003 d. These are the values used in the survey paper. Pass your own dictionaries to change them.

## Models (`etvtools.models`)

- **Polynomial:** linear or quadratic ephemeris in cycle number E = (t − t_c)/P0, where t_c is the median time of the data. For the quadratic model, dP/dt = 2Q/P0, reported in s/yr.
- **LTTE** (Irwin 1952): Δt = A [(1 − e²)/(1 + e cos ν) · sin(ν + ω) + e sin ω]. The fitted parameters are A, P3, T_p, √e cos ω and √e sin ω, plus the ephemeris terms.
- **Starting values.** A circular-orbit periodogram is computed on 400 geometric P3 steps from 0.8 yr to three times the baseline. The four deepest minima are each refined from 36 starting points (three eccentricities × four values of ω × three periastron times).
- **Model selection.** BIC = χ² + k ln N.
- **Derived quantities:** a₁₂ sin i = A·c / √(1 − e² cos² ω), f(m₃) = (a₁₂ sin i)³ / P3² (in au, yr and M☉), K₁₂, and m₃,min for i = 90°.

## Profile χ² (`profile_p3`)

At each fixed P3 on a geometric grid, all other parameters are re-fitted from several starting points. A single sharp minimum means the period is well determined. A flat profile means it is not. For example, V0423 Dra in the survey paper fits any period from 9 to 50 yr.

## Limitations

- The template assumes that the light-curve shape is stable. Strong spot evolution or changing eclipse depths bias the shifts. Use the primary/secondary split to check.
- Survey timings depend on a well-sampled TESS template, and their errors are much larger than those of TESS.
- The minimum mass depends on the binary mass you supply.

## References

- Irwin, J. B. 1952, ApJ, 116, 211. The determination of a light-time orbit (ADS: 1952ApJ...116..211I).
- Tran, K., Levine, A., Rappaport, S., et al. 2013, ApJ, 774, 81. The anticorrelated nature of the primary and secondary eclipse timing variations for the Kepler contact binaries (ADS: 2013ApJ...774...81T).
