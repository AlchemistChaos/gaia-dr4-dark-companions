---
id: gaia-dr4-hip18880-wide-bh-candidate
name: "HIP 18880 (HD 25140 / Gaia DR4 470429112263179520): Unscooped V = 8.14 Wide-Orbit (P = 35.8 yr, M2 = 5.75 Msun) Dormant Black-Hole Candidate"
short_description: "V=8.14 giant HIP 18880 shows 83-sigma 26.7-yr PMa & P=35.8 yr orbit: M2=5.75 Msun (3s>=4.37-4.76) BH candidate"
claim: "Combining Hipparcos (exact EpochRAhip = 1990.8, 4x4 Brandt HGCA covariance) with Gaia DR4 (2017.5, 26.7-yr baseline, 83-sigma proper-motion anomaly, 25.5-sigma nss_acceleration_astro, 72 AGIS-clean EpochAstrometryGoldenSample AL transits, and 39 RvsEpochParametersSingle velocities with CCF_max = 0.9807 and 0 SB2 epochs) identifies the bright isolated northern yellow giant HIP 18880 (HD 25140, TIC 356034417, BD+58 687, SAO 24363, Gaia DR4 470429112263179520, G = 7.67, V = 8.14, d_ZP = 1,087 +/- 17 pc) as an unscooped wide-orbit dormant stellar-mass black-hole candidate (PASS_WITH_CAVEATS). Independent joint fitting yields P = 35.82 yr, e = 0.781, M2 = 5.75 Msun (rchi2 = 0.960, K35 p = 0.188, Tycho-2 chi2 = 2.98), with prior-free 3-sigma dark companion mass floors of 4.37 Msun (M1 = 5.10), 4.47 Msun (M1 = 5.43), and 4.76 Msun (M1 = 6.00 Msun). Official MIST v1.2 tracks anchored to 2MASS Ks = 4.789, 17-sigma DIB 8621 A = 119 +/- 7 mA, 3D sightline A_V = 1.79 [1.64-1.91], and TESS S59+S86 oscillations (nu_max = 2.4-4.0 uHz) lock M1 = 5.23-5.98 Msun while proving Gaia DR4's bright-star XP spectrum suffered 279x ringing corruption (bp_chi2 = 663,249 vs pristine DR3 2,659) that crashed gaiadr4.ap_xp to M1 = 1.71 Msun. Archival OHP CORAVEL velocities (de Medeiros & Mayor 1999: RV = -47.12 km/s, Delta_t = 314 d, |dRV/dt| = 3.98 +/- 0.75 km/s/yr, 5.3-sigma) exclude the P = 68 yr MCMC branch at 6.0-7.9 sigma. Single B-star (>=17 sigma), evolved giant (0 SB2), and WD+MS (>=7.8 sigma) companions are excluded on direct DR3 XP_SAMPLED (336-1020 nm) and a matched-reddening N = 154 single-giant locus; however, a compact B9.5V+B9.5V twin (5.0 Msun) remains at 3.8-5.5 sigma (2.9-3.3 sigma on raw DR3 XP without a Teff prior) and a 3x1.75 Msun quadruple at 1.0-1.9 sigma, requiring one 500 s Swift/UVOT UVM2 exposure, one 5-min 2027 optical spectrum (19.0 km/s RV split), and verification of the 2 CORAVEL JDs for definitive confirmation."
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
  figure_caption: "Red-Team-verified forensic dossier for HIP 18880 (HD 25140 / Gaia DR4 470429112263179520): (a) 45-yr RV trajectory combining 39 DR4 RVS epochs with archival OHP CORAVEL (de Medeiros & Mayor 1999, 5.3-sigma acceleration), killing the P = 68 yr branch (>6 sigma) and predicting a 19.0 km/s 2027.0 optical RV split; (b) independent prior-free profile-likelihood Delta chi2(M2) across exact 4x4 HGCA + AL + RVS showing 3-sigma dark floors >= 4.37-4.76 Msun; (c) direct Gaia DR3 XP_SAMPLED (336-700 nm) ratio against 15 matched-reddening single giants killing single B7V (>=17 sigma) while preserving the honest compact-twin caveat; (d) official MIST v1.2 HRD locking M1 = 5.5-5.8 Msun and exposing Gaia DR4's 279x bright-star XP ringing crash."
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
    value: "P = 35.82 yr, e = 0.781, M2 = 5.75 Msun (rchi2 = 0.960)"
    dim: "Exact 4x4 Brandt HGCA + 72 raw AL transits (RMS 50.5 uas, K35 p = 0.188) + 39 RVS (CCF = 0.981, 0 SB2); 3-sigma dark floors 4.37-4.76 Msun"
  - label: Primary mass & DR4 XP fix
    value: "M1 = 5.23-5.98 Msun (MIST CHeB 5.5-5.8 Msun, L ~ 2,276 Lsun)"
    dim: "2MASS Ks = 4.789, 17-sigma DIB 8621 = 119 mA, TESS S59+S86 nu_max = 2.4-4.0 uHz; DR4 XP bp_chi2 = 663k (279x DR3) caused false ap_xp M1 = 1.71"
  - label: CORAVEL 1980s RV proof
    value: "de Medeiros & Mayor (1999): |dRV/dt| = 3.98 +/- 0.75 km/s/yr (5.3s)"
    dim: "N = 2 OHP CORAVEL epochs (Delta_t = 314 d, RV = -47.12, Rem = SB) kill P = 68 yr at 6.0-7.9 sigma; matches P = 35.8 yr periastron if 1985-1990"
  - label: Luminous-companion audit
    value: "Single B (>=17s), giant (0 SB2), WD+MS (>=7.8s) killed; twin 3.8-5.5s"
    dim: "Direct DR3 XP_SAMPLED (336-700 nm, bp_rchi2 = 1.28) + N = 154 matched-reddening IR locus; compact B9.5V+B9.5V twin (2.9-3.3s raw XP) & 3x1.75 quad open"
  - label: Decisive 2027 follow-up
    value: "500 s Swift/UVOT UVM2 + 5-min optical RV (-35.5 vs -54.5 km/s)"
    dim: "V = 8.14 northern winter target (Dec +58.9 deg); twins glow 3.3-4.3 mag brighter in UVM2 (>30 sigma); also verify exact 2 Geneva CORAVEL JDs"
reproduce:
  command: null
  files: []
  repo: "https://github.com/AlchemistChaos/gaia-dr4-dark-companions/tree/v1.3.0"
  data_inputs: "Public ESA Gaia DR4 (gaia_source, nss_acceleration_astro, all_source_astrometry, all_source_rvs, ap_rvs, ap_xp, spurious_signal, EpochAstrometryGoldenSample, RvsEpochParametersSingle, RvsEpochParametersDouble, XpContinuousMeanSpectrum), Gaia DR3 (XP_SAMPLED, synthetic_photometry_gspc), Brandt HGCA-EDR3, Hipparcos-1/2, Tycho-2, 2MASS, TESS SPOC S59/S86 & QLP S19, de Medeiros & Mayor (1999) CORAVEL, MIST v1.2."
credit:
  observed_by: "ESA Hipparcos & Gaia (DPAC); OHP CORAVEL; TESS; 2MASS"
  measured_by: "River Baig (with Google Antigravity)"
  found_by: "Calibrated 115,167-star Hipparcos-Gaia DR4 (HGCA-DR4) proper-motion-anomaly hunt, independent 26.7-yr raw-epoch joint orbital modeling, DR4 XP ringing diagnosis, CORAVEL archival recovery, and hostile Red-Team audit by River Baig."
data:
  survey: "Hipparcos + Gaia DR4 + Gaia DR3 + TESS + CORAVEL"
  release: "Gaia DR4 (Dec 2026)"
  usage_rules: "Public ESA Hipparcos/Gaia, MAST TESS, 2MASS, and VizieR archival data."
known_check:
  date: "2026-12-21"
  sources:
    - "All 19 CfA Sesame historical aliases (33 variants: HIP 18880, HD 25140, BD+58 687, SAO 24363, NSV 1435, TIC 356034417, 470429112263179520) across 112 Oct-Dec 2026 Zenodo DR4 records / 146 unpacked files (0 hits; positive control 3409965993053229952 verified)"
    - "Live skydex.org/llms.txt (608 KB), GitHub macrogrants/skydex (50 PRs), live tap.gams-triage.org, arXiv API, NASA ADS (0 hits)"
    - "Composite-binary & multiplicity catalogs: Ginestet & Carquillat, Parsons & Ake, WDS, INT4 speckle, SB9, Hipparcos-1 MultFlag (0 hits)"
---

## Plain-language summary

HIP 18880 (HD 25140) is an 8th-magnitude northern yellow giant bright enough to see in binoculars, yet over 26.7 years between the Hipparcos and Gaia DR4 space missions its position and motion have been pulled off course at 83 sigma by an unseen companion. Independent joint orbital fitting of Hipparcos, raw Gaia DR4 astrometry, Gaia radial velocities, and 1980s CORAVEL velocities points to a 35.8-year orbit around a ~5.75-solar-mass dark object (prior-free 3-sigma floor >= 4.37-4.76 solar masses). Direct Gaia DR3 spectra rule out a single bright B-type star at >= 17 sigma, but because no space-UV data exist yet, a compact equal-mass twin B9.5V+B9.5V inner binary remains at 3.8-5.5 sigma (and a hierarchical quadruple at 1-2 sigma) until one 8-minute Swift/UVOT ultraviolet snapshot and one 5-minute 2027 optical spectrum decide its nature.

## Introduction

Gaia DR4's 5.5-year astrometric baseline (`nss_two_body_orbit`) loses direct orbital sensitivity for dormant black-hole binaries with periods `P > 10-15 yr`. Extending the baseline to 26.7 years by calibrating Hipparcos (`HGCA-EDR3`, Brandt 2021) against Gaia DR4 (`HGCA-DR4`, 115,167 matched stars, backfilling the `8,075 / 8,077` Hipparcos `nss_acceleration_astro` stars whose `gaia_source` astrometry is intentionally NULL per ESA DR4 Known Issues) opens sensitivity to `P = 15-100 yr` dark companions. Here we report our highest-significance unscooped candidate from that search, `HIP 18880` (`HD 25140`, `Gaia DR4 470429112263179520`), together with every caveat surfaced by an independent hostile Red-Team audit.

## Methods

We constructed an independent from-scratch 26.7-year joint astrometric + radial-velocity likelihood combining: (1) Brandt HGCA Hipparcos astrometry with exact `EpochRAhip = 1990.8` and the full `4x4` (`pm_HG`, `pm_Hip`) covariance matrix (direct spherical DR4-Hipparcos difference calibrated against a local `15 deg` frame-spin sample of `N = 571` quiet stars); (2) `72` AGIS-clean raw Gaia DR4 `EpochAstrometryGoldenSample` along-scan (`AL`) transits (`0` multipeak/blended) with exact `J2017.5` (`JD 2457936.875`) periastron epoch and `plx_corr = plx_raw - tentative_parallax_bias = 0.9198 +/- 0.014 mas`; (3) `39` raw `RvsEpochParametersSingle` velocities (`CCF_max = 0.9807`, `0` SB2 epochs in `RvsEpochParametersDouble`, rock-constant `vbroad = 16.30 +/- 0.34 km/s`); and (4) archival OHP CORAVEL velocities (`de Medeiros & Mayor 1999`, `J/A+AS/139/433`, recno 285). We computed prior-free profile-likelihood `M2` lower floors across `M1 = 2.5-6.0 Msun`, constrained `M1` using official MIST v1.2 evolutionary tracks + 2MASS `Ks` + `DIB 8621 A` + TESS `S19/S59/S86` power spectra, and tested luminous companions on both direct Gaia DR3 `XP_SAMPLED` (`336-1020 nm`, `N = 15` matched-reddening singles + `HIP 39076` composite control) and a zero-extrapolation `N = 154` DR4-clean pure-IR `(U-B, B-V)` locus.

## Results

1. **Dynamical Orbit & Prior-Free Mass Floors:** The independent Gaia-only joint fit yields `P = 35.82 yr`, `e = 0.781`, `M2 = 5.75 Msun` (`rchi2 = 0.960`, AL RMS `50.5 uas`, `K35 p = 0.188 PASS`, AL residual Lomb-Scargle `FAP = 0.931`, Tycho-2 `chi2 = 2.98`). Prior-free `3-sigma` (`Delta chi2 = 9`) dark companion mass floors are `4.37 Msun` (`M1 = 5.10`), `4.47 Msun` (`M1 = 5.43`), and `4.76 Msun` (`M1 = 6.00 Msun`), placing `M2` strictly above the neutron-star limit regardless of orbital priors.
2. **Primary Mass Locked & DR4 Bright-Star `XP` Ringing Diagnosed:** Direct inspection of raw Gaia DR4 `XpContinuousMeanSpectrum` reveals severe bright-star ringing (`bp_chi2 = 663,249 / 1,859`, `279x` worse `rchi2` than pristine DR3 `XP` `bp_chi2 = 2,659 / 2,080`), which caused ESA to omit `HIP 18880` from `gaiadr4.synthetic_photometry_gspc` and crashed `gaiadr4.ap_xp` to an unphysical `M1 = 1.71 Msun, [M/H] = -1.53`. Anchoring `L_bol = 2,200-2,875 Lsun` via extinction-insensitive 2MASS `Ks = 4.789`, `17-sigma` `DIB 8621 A = 119 +/- 7 mA`, and 3D sightline `A_V = 1.79 [1.64-1.91]` locks `HIP 18880` onto the `M1 = 5.23-5.98 Msun` (`5.5-5.8 Msun` best-fit) core-He-burning blue loop on official MIST v1.2 `[Fe/H] = 0.00` tracks — matching TESS `SPOC S59 + S86` granulation/oscillation power at `nu_max = 2.4-4.0 uHz` (and solving the apparent `S19` QLP vs `S59` SPOC jump as `QLP KSPSAP 108 ppm` over-detrending vs `SAP 1,305 ppm`).
3. **CORAVEL 1980s Acceleration Kills `P = 68 yr`:** Tracing Pulkovo `-46.6 +/- 2.4 km/s` to its exact original source (`de Medeiros & Mayor 1999`, OHP CORAVEL) recovers `RV = -47.12 km/s`, `Disp = 2.42 km/s`, `Nobs = 2`, `Delta_t = 314 d`, `Pr(cst) = 0.000`, `v sin i = 11.1 +/- 1.0 km/s`, `Rem = SB` -> `|dRV/dt| = 3.98 +/- 0.75 km/s/yr` (`5.3 sigma`). This excludes the longer `P = 68 yr` MCMC branch at `6.0-7.9 sigma` (`Delta chi2 = +35.5 to +63.1`) across `1982-1996` and matches our Gaia-only `P = 35.8 yr` periastron (`1986.28`) to `Delta chi2 = +0.41 to +1.16` if observed in `1985-1990`.
4. **Luminous-Companion Limits & Honest Caveats:** On direct DR3 `XP_SAMPLED` (`336-700 nm`) and our `N = 154` matched-reddening pure-IR locus (`g-z = 1.78-2.22`), single B-star companions (`>= 4.0 Msun`, `>= 17 sigma`), evolved giants (photocenter cancellation `M2 >= 15 Msun` + `0` SB2), and `WD+MS` (`>= 7.8 sigma`) are excluded. However, compact equal-mass `B9.5V+B9.5V` (`5.0 Msun`) and `B9V+B9V` (`5.5 Msun`) twins sit at `3.8-5.5 sigma` (`2.9-3.3 sigma` on direct `XP_SAMPLED` without a `Teff` prior at `A_V = 1.85, R_V = 2.8`), and a `3 x 1.75 Msun` hierarchical quadruple survives at `1.0-1.9 sigma`.

## Discussion

`HIP 18880` is a textbook `PASS_WITH_CAVEATS` wide dormant black-hole candidate because no archival UV (`< 330 nm`) or high-resolution blue optical spectroscopy exists (`0` hits in IUE, TD-1, ANS, GALEX, Swift/UVOT, XMM-OM, LAMOST, APOGEE, ELODIE, ESO, CADC). Three small, decisive checks will confirm or refute it cleanly: (1) one `500 s` NASA *Swift*/UVOT `UVM2/UVW1` snapshot (any `B9.5V+B9.5V` or `B9V+B9V` twin glows `3.3-4.3 mag` brighter in `UVM2`, a `> 30 sigma` discriminant); (2) one `5-min` `V = 8.14` 2027 optical spectrum (`R >= 15,000`) testing the `19.0 km/s` RV prediction (`-35.5 km/s` for `P = 35.8 yr` vs `-54.5 km/s` for `P = 68 yr`) and blue metallic/Balmer lines; and (3) retrieving the exact 2 observation JDs of `HD 25140` from the Geneva OHP CORAVEL archive to verify `1985-1990` vs `1992-1996` (if observed in `1992-1996`, both `P = 36` and `68 yr` two-body branches fail at `Delta chi2 = +11.5 to +61`).
