# A 103.32" optical ridge southeast of MLCG 0978, possibly tidal

Subaru HSC-SSP and DECam Legacy DR10 resolve the same curved ridge. Both show excess light in all 11 usable sectors, even when the background apertures move farther out. The choice of background changes whether the ridge clears the adopted brightness threshold.

| R1 grade | What the evidence supports |
|---|---|
| **A · E2 · [OBJ]** | The two-camera optical geometry and local contrast on this source-masked track. |
| **B · E1 · [OBJ]** | Possible tidal debris associated with MLCG 0978 (group z = 0.0414). If associated, the track would span **84.24 kpc** in projection using the southern galaxy's redshift as the distance proxy. |

**The diffuse light has no direct spectroscopic redshift.** Its distance, parent galaxy and tidal origin remain open. This private v2 package documents the 17 December 2026 UTC measurement for review.

[Finders and profiles](replay/arc.png) | [Checks](replay/checks.png) | [Priority record](V0.md) | [Numerical summary](replay/summary.json)

## Where to look

[![HSC and DECam (g+r)/2 images show a faint curve between cyan ticks southeast of the fibre. The unwrapped HSC strip has masked gaps. The two r profiles peak near +2 arcsec and differ in width. Group membership is uncertain.](replay/arc.png)](replay/arc.png)

The origin is the southern SDSS fibre at ICRS (197.884610, -0.620382) deg. In arcsec east and south of it the curve is `E = 158 - 148 cos(a)`, `S = -69 + 148 sin(a)`, with angle `a` from 30 to 70 degrees. The start, midpoint and end are (197.892896, -0.621771), (197.902074, -0.632708) and (197.914440, -0.639847) deg. The 103.32" length follows the template across masked gaps. It measures neither the full extent nor an orbit.

**Display only.** Both finder panels and the lower-left unwrapped strip use mask-normalized Gaussian smoothing with sigma **1.21"** on the 0.262"/pixel grid. The display divides the smoothed weighted `(g+r)/2` image by the smoothed weights. The finders give masked pixels one quarter weight to retain the galaxies for orientation. The strip gives them zero weight and shows the gaps in gray. Each camera uses its off-mask median as display zero. The finders share an asinh stretch and saturate bright cores. The strip is linear. The dashed lines enclose the ±4" core. The photometry and r profiles use unsmoothed samples.

| Observed quantity at the sealed ±14" setting | HSC-SSP PDR3 | DECam Legacy DR10 |
|---|---:|---:|
| g, r, z surface brightness (AB mag/arcsec²) | 28.345, 27.431, 26.777 | 27.962, 27.150, 26.255 |
| g-r from band medians (mag) | 0.914 | 0.812 |
| Median sector (g+r)/2 (nMgy/arcsec²) | 0.007616 | 0.009938 |
| r crest offset (arcsec) | +2.24 | +2.19 |
| Observed r FWHM (arcsec) | 4.49 | 6.48 |
| Fitted r peak (nMgy/arcsec²) | 0.0221 | 0.0255 |

The cameras differ by **0.38 / 0.28 / 0.52 mag** in g, r, z surface brightness. The r crests differ by 0.051", below a grid pixel. Treat that difference as descriptive. Keep the two observed widths separate. The robust Gaussian fits use a tilted baseline on the full masked transverse median. They include seeing, sampling and reduction effects. The photometry includes foreground reddening.

## Apertures and the background test

The initial screen used 53 SDSS DR17 spectra, 22 selected positions and 15 with dual coverage. The southern fibre is row 15, counting from zero in [the selection](input/selection.csv). The absorption and emission indices guided selection. Both images and the curve were seen before testing. The [requests](input/sources.json) and `input/g_*.csv` record the selection.

1. The original viewer-resampled [HSC](input/hsc.fits) and [Legacy](input/legacy.fits) coadds contain only `grz` on a common TAN grid. No galaxy model is subtracted. Thirteen [reference stars](replay/calibration.csv) transfer HSC counts to Legacy nanomaggies. The robust relative scatter is 3.1%, 7.2% and 2.8% in g, r and z. The median r registration vector has length 0.045". The cameras share the sky, grid, calibration transfer and mask.
2. Mask Legacy sources with r flux above 0.6 nMgy using size and flux dependent radii. Combine that mask with dilated compact peaks in the three HSC planes. Sample 12 equal angular sectors, 24 angular samples per sector and radial steps of 0.5". Use bilinear intensity and nearest-neighbour mask sampling.
3. For each sector and band, subtract the mean of the two flank medians from the core median. All three zones are 8" wide, including both edges. The core runs from -4" to +4". At the sealed setting the flanks run from -18" to -10" and +10" to +18". Each zone must retain at least 28% coverage. Sector 9 retains 28.92% of its core. Sector 10 retains 0.245% and is excluded. Band estimates are medians over retained sectors.
4. Calculate `(g+r)/2` in linear contrast units within each sector and camera. The **score** is the smaller of the two camera medians of this quantity. Require at least eight usable sectors, at least 75% positive in both cameras, positive medians separately in g and r in each camera, and a score strictly above `10^(-2.2)` nMgy/arcsec² (28.0 AB mag/arcsec²). Apply the same rule to every eligible displaced and rotated path, screening coverage anew at each flank distance.

| Flank centres | Paired positive | Score, lower (g+r)/2 median | Above 0.006310 | Passing controls | Largest control score |
|---|---:|---:|---|---:|---:|
| ±10" | 11/11 | 0.007820 | Yes | 0/134 | 0.001117 |
| **±14" sealed** | **11/11** | **0.007616** | **Yes** | **0/132** | **0.001616** |
| ±18" | 11/11 | 0.005638 | No | 0/126 | 0.001317 |
| ±19" | 11/11 | 0.005233 | No | 0/126 | 0.001249 |

Scores and floor are in nMgy/arcsec². At **±18"** the score falls below the nominal **0.006310** floor for the first time among the tested settings. At both ±18" and ±19", 11/11 sectors remain positive in both cameras and 0/126 controls pass. **The excess survives. The threshold decision depends on the background.** Only ±14" defines the original test. [Full sensitivity table](replay/flank_sensitivity.csv)

[![Sector (g+r)/2 contrasts are positive in both cameras outside shaded sector 10. The sealed score exceeds all controls. Band medians differ. The SDSS spectrum samples a galaxy and leaves the ridge distance unknown.](replay/checks.png)](replay/checks.png)

The 132 sealed [controls](replay/nulls.csv) overlap at 23 distinct midpoints. Bars show 1.4826 times the median absolute deviation across those paths. The controls measure local variation at a chosen geometry. They supply no global false-alarm probability. The sole injection used the first eligible geometry, a tapered radial Gaussian of sigma 2.45" before seeing, a fixed source catalogue and a fresh peak mask. It passed with 10/11 paired positives and score 0.009714. The recovered r peaks were 0.0204 and 0.0213 against 0.0220 inserted. This measures local recovery in one case.

## Foreground cirrus remains unresolved

**AllWISE W3.** The [W3 image](input/w3.fits.gz) gives **-0.038 DN** on the template versus a **-0.042 DN** control median. **65/132** controls equal or exceed the target. Use the SIN projection, all 12 sectors, no optical source mask and 8" zones centred at +2", -12" and +16". The sector and control scaled MADs are 0.401 and 0.260 DN. There is **no calibrated optical-to-W3 cirrus veto**. The [IRSA query](input/dust2.xml) gives E(B-V) = 0.0236 mag at the cutout centre.

**External colour check.** The [additional Legacy DR10 i image](input/external_legacy_i.fits) is external to the original `grz` seal. It enters only this diagnostic, after the mask and score are fixed. The [public cutout](https://www.legacysurvey.org/viewer/fits-cutout?layer=ls-dr10&ra=197.9026656&dec=-0.6276046&pixscale=0.262&size=1360&bands=i) has SHA-256 `1233056599cf31056aaf0714ce7352c57d13653947be337d81cf83cb09ba104d`. On the same grid and sealed apertures, i contrast is 0.017961 nMgy/arcsec². **Legacy r-i = 0.285 mag**, effectively on the [Román et al. (2019 preprint)](https://arxiv.org/abs/1907.00978) divider `0.43(g-r) - 0.06 = 0.289` mag.

The 16th to 84th percentile bootstrap range is **[0.059, 0.342]** mag in r-i and [-0.333, +0.100] mag relative to the line. The verifier draws 16,000 samples with seed 0, resampling adjacent pairs circularly in retained-sector order, skipping the gap and truncating each draw to 11 sectors. It recomputes all three band medians together. This sensitivity check omits calibration errors. The bands, seeing and estimators differ from the original SDSS cloud analysis. [Smirnov et al.](https://arxiv.org/abs/2301.12410) describe the effect of image processing on cirrus colours. These data neither confirm nor exclude cirrus.

No Gaia DR4 source with G < 20.7 falls within 6" of the finite template. The closest G < 17 star to the curvature centre is 41.9" away. Residual blends, scattered light, sky subtraction and unrelated projected structure remain possible.

## Independent imaging checks reported by R1

These fixed-aperture checks are external to the offline replay. The [provenance record](input/r1_context.json) identifies the referee report and records fresh v2 retrieval URLs, UTC times, headers and SHA-256 values for the three PS1 cutouts and nine SDSS frames. The performance numbers below come from R1 section 3. The external pixels are not bundled. R1 reprojected intensities bilinearly, used the shared optical mask and retained controls with at least eight usable sectors.

- [Pan-STARRS1](https://ps1images.stsci.edu/cgi-bin/ps1filenames.py?ra=197.902074&dec=-0.632708&filters=gri&type=stack), [skycell 1281.080](input/external_ps1_stacks.txt), 1152-pixel g, r, i stacks. R1 measured **4.17 local control SDs in i**, with **0/113** as high. The g and r ratios were 0.71 and 1.59.
- [SDSS DR17 imaging](https://www.sdss4.org/dr17/imaging/images/), rerun 301, camcol 2, run/field 745/261, 752/363 and 756/548 from 20 to 22 March 1999. R1 averaged available frame pixels. The **(g+r)/2 of band medians** reached **3.31 local control SDs**, with **0/132** as high. This differs from the two-camera median of sector averages. The last field alone covered seven usable sectors.

These tests support an optical feature. They share the chosen path and are unsuitable for combining discovery significances.

## Prior records and conditional distance

Priority is limited to this **specific masked 103.32" southeast optical track**. We claim **no first evidence of interaction in the group**. The [Siena Galaxy Atlas](input/viz_J_ApJS_269_3.tsv) links southern **PGC1138789 / SGA 1428122** with PGC045785 and PGC1139156 in `PGC1139156_GROUP`. The [Legacy DR5 gallery](https://www.legacysurvey.org/dr5/gallery/) already shows [pgc1138789-pgc045785-pgc1139156.png](input/pgc1138789-pgc045785-pgc1139156.png). Its caption identifies only the galaxies and its field cuts off the outer track. [Weston et al. (2017, MNRAS 464, 3882, Table 2)](input/viz_J_MNRAS_464_3882_table2.tsv) classified the northern pair **nyu78074 / nyu78075** as a **Type I interacting pair**.

The [priority record](V0.md) separates three kinds of evidence.

- **Outside coverage.** The Desmons 2024/2025/2026 samples, GALAXY CRUISE and EGIS/EGIPS lack nearby targets (46.14, 5.40 and about 0.827 deg, respectively). Kado-Fong requires z > 0.05. The SAGA, Martínez-Delgado and STRRINGS selections concern nearer hosts.
- **Unavailable tables.** The failed VizieR requests listed in V0 contribute no negative searches.
- **Completed searches.** R1 found no matching track in SIMBAD, NED, Atkinson, Nair & Abraham, Arp, Ren, MATLAS, First Light, SkyDex main and open PRs, arXiv or Zenodo. These bounded results cannot establish absolute priority.

The [SkyDex hunt](https://skydex.org/hunts/extragalactic-tidal-features) at R1 included [hsc-ls-twelve-etg-tidal-features](https://skydex.org/hsc-ls-twelve-etg-tidal-features), [euclid-dr1-four-etg-tidal-shells](https://skydex.org/euclid-dr1-four-etg-tidal-shells), [euclid-dr1-seven-extragalactic-tidal-features](https://skydex.org/euclid-dr1-seven-extragalactic-tidal-features) and [roman-nearby-galaxy-tidal-features-limits](https://skydex.org/roman-nearby-galaxy-tidal-features-limits). The historical CSV comparison retains the separate Euclid ring and shell catalogue in place of the Roman null result.

[Sohn et al.](input/viz_J_ApJS_225_23.tsv) list three members at group z = 0.0414. The [southern SDSS spectrum](input/field_sdss_spec.fits) gives catalogue z = 0.0412761 and a tied H alpha and [N II] fit of 0.041122. DESI DR1 gives 0.041235 for that galaxy and 0.041857 for a northern member, a difference of 179 km/s. DESI 39627769927175975 at z = 1.292607 lies beyond the endpoint. No fibre gives a redshift for the diffuse light.

If the ridge belongs to the group, the southern galaxy's catalogue redshift gives 0.81535 proper kpc/arcsec in flat LCDM with H0 = 70 km/s/Mpc and Omega_m = 0.3. The implied **84.24 kpc** follows the template. Stellar absorption at a group-compatible velocity along several clean sectors could test the tidal association. A narrow, coincident dust tracer could favour a foreground filament.

## Offline replay

From the repository root in PowerShell, use the project environment.

```powershell
$py = (Resolve-Path .venv\Scripts\python.exe).Path
$env:OPENBLAS_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$env:PYTHONHASHSEED = '0'
Push-Location results\wave6_codex_dark_fronts\f2_dark_binary\p2_mlcg0978_arc_v2
try { & $py -B -W error::RuntimeWarning verify_offline.py } finally { Pop-Location }
```

Only [verify_offline.py](verify_offline.py) and [input/](input/) are needed. The verifier checks the [input manifest](input/hashes.json), source sizes and digests, parses strict JSON, and regenerates nine files. The [cold replay record](COLD_REPLAY.json) compares both independent runs with the submitted outputs. [SHA256SUMS.txt](SHA256SUMS.txt) covers every file except itself. The live priority searches are dated evidence outside the replay.

In [sectors.csv](replay/sectors.csv), [profile.csv](replay/profile.csv) and [band_summary.csv](replay/band_summary.csv), H and L denote HSC and Legacy. Optical contrasts and profile heights are nMgy/arcsec². `Li_external` is the supplemental i plane. `score` in the control and sensitivity tables denotes the lower camera median of `(g+r)/2`. `WISE_W3_DN` uses instrumental DN. Calibration aperture sums use HSC grid units and Legacy nMgy. The final four band-summary columns describe the injection. SDSS spectral flux density is in units of 10^-17 erg/s/cm²/Angstrom.
