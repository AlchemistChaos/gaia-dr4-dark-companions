---
id: gaia-dr4-hip18880-wide-bh-candidate
name: "HIP 18880 (HD 25140 / Gaia DR4 470429112263179520): Bright (V = 8.14) Yellow Giant with a Massive Unseen Companion in a ~36 yr Eccentric Orbit"
short_description: "V=8.14 giant HIP 18880 shows 83-sigma 26.7-yr PMa & P=35.9 yr eccentric orbit: M2=5.76-6.11 Msun (Delta-chi2=9 floors 4.33-4.71)"
claim: "Combining Hipparcos (Brandt 2021 HGCA block-diagonal 2x2 pm_HG and 2x2 pm_Hip covariance; verifying pmRAhipcross/pmDEhipcross are cross-calibration offsets in mas/yr rather than correlations) with Gaia DR4 (J2017.5 reference epoch, 26.7-yr baseline, 83-sigma proper-motion anomaly, 25.5-sigma nss_acceleration_astro, 72 AGIS-clean EpochAstrometryGoldenSample AL transits, and 39 RvsEpochParametersSingle velocities with CCF_max = 0.9807 and 0 SB2 epochs) provides dynamical evidence for a massive unseen companion orbiting the bright northern yellow giant HIP 18880 (HD 25140, TIC 356034417, BD+58 687, SAO 24363, Gaia DR4 470429112263179520, G = 7.67, V = 8.14, d_ZP = 1,087 +/- 17 pc), with no prior interpretation as a massive dark-companion candidate in literature and catalogs searched through 2026 December 21 (PASS_WITH_CAVEATS). Independent zero-cross-block joint fitting yields P = 35.90 yr, e = 0.778, i = 128.5 deg, and M2 = 5.76 Msun at M1 = 5.10 Msun (5.94-6.11 Msun for M1 = 5.43-5.75 Msun; chi2 = 98.80, rchi2 = 0.96, AL RMS = 52.5 uas, true DR4 K35 k=3,5 p = 0.702, Tycho-2 chi2 = 2.98), with continuous conditional Delta-chi2 = 9 dark lower limits of 4.33 Msun (M1 = 5.10), 4.47 Msun (M1 = 5.43), and 4.71 Msun (M1 = 6.00 Msun). Direct reconstruction of raw Gaia DR4 XpContinuousMeanSpectrum exposes severe bright-star ringing (29/276 negative flux samples over 400-950 nm, bp_rchi2 = 356.8, 279x DR3 XP 1.28, vs 0/19 comparison giants) that corrupted ap_xp to M1 = 1.71 Msun (while DR4 GSPC absence reflects the standard G > 10 bright-star cutoff). Official 2MASS Ks = 4.905 +/- 0.024, 17-sigma DR3 DIB 8621 A = 119 +/- 7 mA, and an angularly complete 0.5-deg StarHorse sightline (N = 694 at 0.90-1.25 kpc, median A_V = 1.63 [1.23-2.04]) with V/Ks bolometric consistency (A_V = 1.23-1.61 across Teff = 5033-5372 K) yield L_bol = 1,990-2,580 Lsun and M1 ~ 5.1-5.7 Msun on MIST v1.2 tracks; TESS SPOC S59+S86 show low-frequency giant variability (650-804 ppm RMS, no significant oscillation envelope Delta-BIC = +1.6, no periodic 3-hr eclipses > 1,000 ppm over P = 1.2-8.8 d). Two undated archival OHP CORAVEL velocities (de Medeiros & Mayor 1999: RV = -47.12 km/s, Disp = 2.42 km/s, Delta_t = 314 d, |dRV/dt| = 3.98 +/- 0.75 km/s/yr, flagged SB; exact JDs and ordering unknown) penalize the P = 68 yr branch (Delta-chi2 = 39-52, or ~27 with inflated errors) while joint 1986-1989 refits span 2027.0 RVs of -30 to -41 km/s (-55 km/s at P = 68 yr) and 11-26 mas separations. Single >= 4 Msun B-stars are strongly disfavored on direct DR3 XP_SAMPLED (336-700 nm) and an N = 154 pure-IR locus; however, coeval (~80 Myr) near-ZAMS late-B twins (2 x 2.5-2.75 Msun, 0.75-0.85 mag fainter optically than field-average dwarfs) remain viable in full luminous orbit refits plus direct DR3 XP (Delta-chi2 = 2.2-7.2, 1.5-2.7 sigma), consistent with blind negative control HIP 97446 (G8Ib+B6/9V, M2 = 6.43 Msun, l_G = 1.62%, 0/111 SB2, zero optical blue excess). High-resolution optical spectroscopy (3-5 min RV/parameters; 15-20 min blue 395-420 nm), Swift/UVOT UVM2 (1.5 ks, mode 0x015a subject to MOC clearance), interferometry (11-26 mas), and archival Geneva CORAVEL JDs can definitively decide between a dormant black hole and a compact inner binary."
claim_type: new discovery
kind: dormant-black-hole-candidate
uat:
  - Stellar mass black holes
  - Astrometric binary stars
  - Giant stars
moving: false
discoverer: "River Baig (@AlchemistChaos)"
discovered_date: "2026-12-21"
viewer: figure
images:
  cutout: null
  fov_arcsec: 60
  survey: auto
  figure: findings/assets/gaia-dr4-hip18880-wide-bh-candidate/figure.webp
  figure_caption: "Independent audit dossier for HIP 18880 (HD 25140 / Gaia DR4 470429112263179520): (a) zero-cross-block RV trajectories (M1 = 5.10 Msun) fitting 39 DR4 RVS epochs alongside the undated de Medeiros & Mayor (1999) CORAVEL velocity band (exact JDs and ordering unknown), spanning -30 to -41 km/s (-55 km/s at P = 68 yr) in 2027.0; (b) conditional profile-likelihood Delta-chi2(M2) with continuous Delta-chi2 = 9 dark floors 4.33-4.71 Msun for M1 = 5.1-6.0 Msun; (c) direct Gaia DR3 XP_SAMPLED (336-700 nm) ratio against 15 matched singles showing single B7V exclusion alongside viable coeval 80 Myr near-ZAMS late-B twins (2 x 2.75 Msun, Delta-chi2 = 2.2-6.2); (d) official MIST v1.2 HRD showing the V/Ks-consistent primary locus (M1 ~ 5.1-5.7 Msun) and corrupted DR4 ap_xp ringing (29/276 negative flux samples)."
coords:
  ra_deg: 60.720210
  dec_deg: 58.924479
  epoch_mjd: null
identifiers:
  - "Gaia DR4 470429112263179520"
  - "HIP 18880"
  - "HD 25140"
  - "TIC 356034417"
  - "BD+58 687"
  - "SAO 24363"
  - "2MASS J04025284+5855281"
summary_rows:
  - label: 26.7-yr orbit & mass
    value: "P = 35.90 yr, e = 0.778, M2 = 5.76 Msun (M1=5.10; 5.94-6.11 at M1=5.43-5.75)"
    dim: "Zero-cross-block HGCA + 72 raw AL transits (RMS 52.5 uas, K35 k=3,5 p = 0.702) + 39 RVS (CCF = 0.981, 0 SB2); chi2 = 98.80; continuous Delta-chi2=9 floors 4.33-4.71 Msun"
  - label: Primary star & DR4 XP bug
    value: "M1 ~ 5.1-5.7 Msun (V/Ks-consistent L_bol = 1,990-2,580 Lsun, Av = 1.23-1.61)"
    dim: "2MASS Ks = 4.905, 17s DR3 DIB 8621 = 119 mA, complete 0.5-deg StarHorse Av = 1.63 [1.23-2.04]; DR4 XP has 29/276 negative fluxes (bp_rchi2 = 356.8, 279x DR3); TESS Delta-BIC = +1.6 (variability only)"
  - label: Archival CORAVEL & 2027 RV
    value: "de Medeiros & Mayor (1999): -47.12 +/- 2.42 km/s, |dRV/dt| = 3.98 km/s/yr (undated)"
    dim: "Exact JDs & sign unknown; joint 1986-1989 refits span 2027.0 RV = -30 to -41 km/s (-55 km/s at P = 68 yr, disfavored Delta-chi2 = 27-52) and 11-26 mas separation"
  - label: Luminous companions & control
    value: "Single B (>=4 Msun) disfavored; coeval ~80 Myr twins viable (Delta-chi2 = 2.2-7.2)"
    dim: "Coeval MIST ZAMS 2.5-2.75 Msun dwarfs are 0.75-0.85 mag fainter optically; blind control HIP 97446 (G8Ib+B6/9V, M2=6.43, l_G=1.62%) also has 0/111 SB2 and zero optical blue excess"
  - label: Decisive 2027 follow-up
    value: "R>=15k optical spectrum (RV -30 to -55 km/s + blue) + 1.5 ks Swift UVM2 + CORAVEL JDs"
    dim: "V = 8.14 (Dec +58.9 deg); HERMES 3-5 min RV/params & 15-20 min 395-420 nm; Swift Cycle 23 Fill-In UVM2 (0x015a boresight, MOC-vetted for HIP 18871) separates coeval twins by 2.9-3.6 mag"
reproduce:
  command: null
  files: []
  repo: "https://github.com/AlchemistChaos/gaia-dr4-dark-companions/tree/v1.3.1"
  data_inputs: "Public ESA Gaia DR4 (gaia_source, nss_acceleration_astro, all_source_astrometry, all_source_rvs, ap_rvs, ap_xp, EpochAstrometryGoldenSample, RvsEpochParametersSingle, RvsEpochParametersDouble, XpContinuousMeanSpectrum), Gaia DR3 (XP_SAMPLED, astrophysical_parameters DIB 8621, synthetic_photometry_gspc), Brandt HGCA-EDR3 (J/ApJS/254/42), StarHorse EDR3 (I/354/starhorse2021), Tycho-2, 2MASS, TESS SPOC S59/S86, de Medeiros & Mayor (1999) CORAVEL, MIST v1.2, SVO Swift/UVOT.UVM2."
credit:
  observed_by: "ESA Hipparcos & Gaia (DPAC); OHP CORAVEL; TESS; 2MASS"
  measured_by: "River Baig (with Google Antigravity)"
  found_by: "Calibrated 115,167-star Hipparcos-Gaia DR4 proper-motion-anomaly search, independent 26.7-yr raw-epoch joint orbital modeling, DR4 XP ringing diagnosis, blind control audit on HIP 97446, and adversarial verification by River Baig."
data:
  survey: "Hipparcos + Gaia DR4 + Gaia DR3 + TESS + CORAVEL"
  release: "Gaia DR4 (Dec 2026)"
  usage_rules: "Public ESA Hipparcos/Gaia, MAST TESS, 2MASS, and VizieR archival data."
known_check:
  date: "2026-12-21"
  sources:
    - "All 19 CfA Sesame historical aliases (33 variants: HIP 18880, HD 25140, BD+58 687, SAO 24363, NSV 1435, TIC 356034417, 470429112263179520) across public Oct-Dec 2026 Zenodo DR4 records (incl. Zenodo 25122768) — 0 hits for massive dark-companion interpretation"
    - "Live skydex.org/llms.txt, GitHub macrogrants/skydex, live tap.gams-triage.org, arXiv API, NASA ADS (0 hits; Zhou & Gu 2612.21716 supplementary CSVs not publicly posted as of 2026-12-22)"
    - "Composite-binary & multiplicity catalogs: Ginestet & Carquillat, Parsons & Ake, WDS, INT4 speckle, SB9, Hipparcos-1 MultFlag (0 hits); de Medeiros & Mayor (1999) previously flagged HD 25140 as SB"
---

## Plain-language summary

HIP 18880 (HD 25140) is an 8th-magnitude northern yellow giant whose position and motion between the Hipparcos and Gaia DR4 space missions reveal an 83-sigma astrometric tug from an unseen companion. Independent joint orbital fitting of Hipparcos proper motions, 72 raw Gaia DR4 astrometric transits, and 39 Gaia radial velocities points to an eccentric ~36-year orbit around a 5.8-6.1 solar-mass companion (conditional 3-sigma dark lower limits >= 4.33-4.71 solar masses for primary masses 5.1-6.0 solar masses). Direct Gaia DR3 spectra strongly disfavor a single bright B-type companion, but because a ~5.5 solar-mass giant is only ~80 Myr old, a compact pair of young, faint near-ZAMS late-B dwarfs (2 x 2.5-2.75 solar masses) remains viable alongside a dormant black hole — as confirmed by running our exact pipeline blindly on the known giant+B binary HIP 97446. One high-resolution optical spectrum in early 2027, a 1.5 ks Swift/UVOT ultraviolet snapshot, and retrieving the original 1980s CORAVEL observation dates can decisively resolve the companion's nature.

## Introduction

Gaia DR4's 5.5-year astrometric baseline (`nss_two_body_orbit`) loses sensitivity to massive dark companions with orbital periods `P > 10-15 yr`. Bridging Hipparcos (`HGCA-EDR3`, Brandt 2021) and Gaia DR4 (`26.7 yr` baseline, backfilling `nss_acceleration_astro` and `all_source_astrometry` where `gaia_source` astrometry is NULL per ESA DR4 Known Issues, and removing a `55 uas/yr` DR4-EDR3 bright-star frame spin) opens sensitivity to decades-long eccentric orbits. Here we present the bright northern yellow giant `HIP 18880` (`HD 25140`, `Gaia DR4 470429112263179520`), together with every methodological refinement and astrophysical caveat verified by an independent adversarial audit (`rt7_verify_codex_hip18880.json`). While `de Medeiros & Mayor (1999)` previously flagged `HD 25140` as a spectroscopic binary, we found no prior interpretation of `HIP 18880` as a massive dark-companion candidate in the literature and catalogs searched through 2026 December 21.

## Methods

We constructed an independent 26.7-year joint astrometric + radial-velocity likelihood with exact linear parallax profiling combining: (1) Brandt (2021) HGCA long-baseline (`pm_HG4` directly recomputed to `J2017.5`) and Hipparcos proper motions using **block-diagonal `2x2` `pm_HG4` and `2x2` `pm_Hip` covariance blocks** — zeroing the cross-block after verifying from verbatim CDS `J/ApJS/254/42` metadata that `pmRAhipcross` and `pmDEhipcross` are cross-calibration proper-motion offsets in `mas/yr` (`49` and `9` rows outside `+/-1`), not correlation coefficients — modeling Hipparcos over its nominal `3.2 yr` window; (2) `72` AGIS-clean raw Gaia DR4 `EpochAstrometryGoldenSample` along-scan (`AL`) transits (`0` multipeak/blended, `40 uas` error floor) at exact `J2017.5` with `plx_corr = 0.920 +/- 0.014 mas`; (3) `39` raw `RvsEpochParametersSingle` velocities (`CCF_max = 0.9807`, `0` SB2 epochs, `0.30 km/s` RV floor); and (4) two undated archival OHP CORAVEL observations (`de Medeiros & Mayor 1999`, recno 285). We solved continuous conditional `Delta-chi2 = 9` dark mass floors via root-finding, ran full luminous orbit refits (diluting only astrometry while retaining true `M2` in RV) for coeval `~80 Myr` MIST v1.2 near-ZAMS twins, analyzed TESS `SPOC S59+S86` with a proper Harvey granulation + Gaussian oscillation Whittle likelihood (`Delta-BIC`) and eclipse injection-recovery, rebuilt the `0.5 deg` 3D sightline extinction from an angularly complete StarHorse cone (`N = 9,634` rows), and ran our screening diagnostics blindly on the cataloged `G8Ib+B6/9V` composite control `HIP 97446` (`Gaia DR4 2020885024507500544`).

## Results

1. **Zero-Cross-Block Orbit & Continuous Conditional Dark Mass Floors:** Removing the invalid cross-block preserves the orbit almost unchanged: `P = 35.90 yr`, `e = 0.778`, `i = 128.5 deg`, `M2 = 5.76 Msun` at `M1 = 5.10 Msun` (`5.94-6.11 Msun` for `M1 = 5.43-5.75 Msun`; `chi2 = 98.80`, `rchi2 = 0.96`, `AL RMS = 52.5 uas`, AL-residual `FAP = 0.931`, Tycho-2 `chi2 = 2.98`). Testing the true DR4 `K35` scan-angle harmonics (`k = 3, 5`) gives `p = 0.702` (`PASS`). Continuous root-finding gives conditional `Delta-chi2 = 9` dark lower bounds of **`4.33 Msun` (`M1 = 5.10`)**, **`4.47 Msun` (`M1 = 5.43`)**, and **`4.71 Msun` (`M1 = 6.00 Msun`)**, conditional on `M1`, error floors, parallax bias, and a two-body dark model (raw Hipparcos intermediate astrometry remains desirable near eccentric periastron).
2. **Primary Star, Unbiased Sightline Extinction, TESS & DR4 XP Ringing:** Direct reconstruction of raw Gaia DR4 `XpContinuousMeanSpectrum` using the official DR4 calibration bases reveals severe bright-star ringing: **`29 / 276` negative calibrated flux samples (`400-950 nm`)** and `bp_rchi2 = 356.8` (`279x` DR3 XP `1.28`), versus `0 / 19` comparison stars, explaining the corrupted `gaiadr4.ap_xp` mass `1.71 Msun`. By contrast, `HIP 18880`'s omission from `gaiadr4.synthetic_photometry_gspc` reflects DR4 GSPC's standard `G > 10` bright-star cutoff (`0 / 37` comparison giants with `G < 9.97` appear). Official 2MASS `Ks = 4.905 +/- 0.024`, `17-sigma` DR3 `DIB 8621 A = 119 +/- 7 mA`, and an angularly complete `0.5 deg` StarHorse sightline (`N = 694` at `0.90-1.25 kpc`, median `A_V = 1.63 [1.23-2.04]`, showing a NE-SW gradient `1.46-1.81` that biased an earlier `TOP 300` query to the SW edge) support high foreground dust. Requiring `V-Ks` bolometric consistency (avoiding a `58%` `L_V/L_Ks` mismatch at `5033 K, A_V = 1.79`) gives `A_V = 1.23-1.61` and `L_bol = 1,990-2,580 Lsun` over `Teff = 5033-5372 K`, placing `M1 ~ 5.1-5.7 Msun` on MIST v1.2 tracks pending high-resolution spectroscopy. TESS `SPOC S59 + S86` show low-frequency giant variability (`650-804 ppm` RMS) with **no statistically significant oscillation envelope** above a Harvey granulation background (`Delta-BIC = +1.6`) and no periodic `3-hr` eclipses deeper than `~1,000 ppm` (`P = 1.2-8.8 d` injection-recovery `100%` at `1,000 ppm`, `50%` at `500 ppm`, `0%` at `250 ppm`).
3. **Undated CORAVEL Constraint & True 2027.0 RV Spread (`-30` to `-55 km/s`):** Archival OHP CORAVEL observations (`de Medeiros & Mayor 1999`: `RV = -47.12 km/s`, `Disp = 2.42 km/s`, `Nobs = 2`, `Delta_t = 314 d`, `|dRV/dt| = 3.98 +/- 0.75 km/s/yr`, `Rem = SB`) lack published Julian Dates and velocity ordering. Holding the Gaia+Hipparcos orbit fixed incurs `Delta-chi2 >= 29`, whereas joint 1986-1989 refits yield acceptable solutions (`Delta-chi2 = +0.4 to +2.4`) on both rising (`P = 35.6-38.9 yr`, `RV_2027.0 ~ -41 km/s`) and falling (`P = 32.4-35.7 yr`, `RV_2027.0 ~ -30 to -32 km/s`) branches, strongly penalizing the `P = 68 yr` tail (`-54.7 km/s`; `Delta-chi2 = 39-52`, or `~27` under inflated `0.5/1.0 km/s` jitter/ZP). Acceptable orbits therefore span **`RV_2027.0 = -30 to -55 km/s`** and projected separations of **`11-26 mas`**.
4. **Coeval Near-ZAMS Twin Loophole & Blind Negative Control `HIP 97446`:** Direct DR3 `XP_SAMPLED` (`336-700 nm`) and the `N = 154` pure-IR locus strongly disfavor a single `>= 4 Msun` B-star companion, and an evolved giant companion would cause severe photocenter cancellation. However, a `~5.5 Msun` core-He-burning giant is only `~80 Myr` old: coeval MIST v1.2 near-ZAMS `2.50-2.75 Msun` dwarfs (`M_V = +1.08` to `+0.82`) are **`0.75-0.85 mag` fainter optically** than field-average dwarfs. In full luminous orbit refits + direct DR3 XP without a `Teff` prior, coeval `2 x 2.75 Msun` and `2 x 2.50 Msun` late-B twins survive at **`Delta-chi2 = 2.2-7.2` (`1.5-2.7 sigma`)**, alongside compact triples/quadruples. Running our pipeline blindly on the cataloged `G8Ib+B6/9V` composite **`HIP 97446`** (`HD 187299`, `Gaia DR4 2020885024507500544`, `M2 = 6.43 Msun`, `l_G = 1.62%`) confirms `0 / 111` Gaia DR4 SB2 detections (part of `27 / 28` cached F/G/K giant+B composites with `>= 20` RVs) and **zero optical blue excess (`-0.3s` to `+3.3s` red)** on our pure-IR locus — demonstrating that absent space-UV (`< 330 nm`) or blue high-resolution spectroscopy, both a dormant black hole and a compact young late-B inner binary remain viable.

## Discussion

`HIP 18880` is a high-priority bright (`V = 8.14`, `Dec = +58.9 deg`) observational target whose dynamical evidence for a `~5.8-6.1 Msun` unseen companion is robust, while its dark-remnant versus compact-late-B-binary classification remains open pending targeted 2027 observations:
1. **High-Resolution Optical Spectroscopy (`R >= 15,000`, e.g., Mercator/HERMES — Highest Priority):** A `3-5 min` spectrum measures a calibrated barycentric RV across the `-30 to -55 km/s` branch spread and pins down `Teff`, `log g`, `[Fe/H]`, and `A_V`; `15-20 min` builds blue `395-420 nm` S/N to search for `H-delta`, `H-gamma`, and `Ca II H&K` veiling (evaluated via broadened secondary injection tests), ideally followed by a second epoch.
2. **Space-UV Photometry (NASA *Swift*/UVOT Cycle 23 Fill-In Proposal, Due Jan 28, 2027):** A `1.5 ks` `UVM2`-only snapshot (`mode 0x015a`, boresight pointing subject to Swift MOC roll/safety clearance for nearby reddened B3V star `HIP 18871` at `1.90 arcmin`, `PA = 321.7 deg`) separates coeval `~80 Myr` `2 x 2.5-2.75 Msun` twins (`UVM2 = 14.1-15.6 mag`, primary flux included, SVO photon-weighted) from the single giant photosphere (`17.7-18.5 mag`) by `2.9-3.6 mag` (`1.5-2.2 mag` above an active-giant ceiling), with simultaneous `XRT PC` (`Grade 0 > 0.5-1.0 keV` pending XRT optical-loading check) constraining wind accretion.
3. **Optical Long-Baseline Interferometry & Archival Geneva CORAVEL Epochs:** Predicted 2027 separations of `11-26 mas` warrant interferometric contrast assessment, and retrieving the exact two OHP CORAVEL Julian Dates from the Geneva archive will immediately break the orbital period and ordering degeneracy.
