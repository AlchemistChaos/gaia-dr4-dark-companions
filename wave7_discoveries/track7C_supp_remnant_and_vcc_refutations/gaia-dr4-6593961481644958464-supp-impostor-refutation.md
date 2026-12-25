---
id: gaia-dr4-6593961481644958464-supp-impostor-refutation
name: "Refutation of Spurious Gaia DR4 nss_two_body_orbit_supp 2.39 Msun Candidate 6593961481644958464"
short_description: "Spurious 26.98 d, M2 = 2.39 Msun _supp orbit destroyed by 51/51 flat DR4 RVs (rchi2 = 0.65) and JerkColour root cause"
claim: "The bright Gaia DR4 nss_two_body_orbit_supp astrometric orbit Gaia DR4 6593961481644958464 (TIC 152936464, G = 11.57, d_ZP = 289.6 pc, P = 26.98 d, e = 0.754, implied dark companion M2_ast = 2.39 Msun, predicted K1 = 121.4 km/s) is decisively refuted as a spurious orbital fit. All 51/51 valid raw Gaia DR4 RvsEpochParametersSingle radial velocities are dead flat (chi2_flat = 32.54, rchi2 = 0.65, fitted K1 = 1.03 +/- 0.61 km/s -> M2_dyn ~ 0.009 Msun across both J2017.5 and J2010.0), raw AL astrometry fails at rchi2_AL = 17.88 (max|z| = 11.48 sigma), and live ESA DR4 nss_acceleration_astro identifies the true physical signal as a long-period JerkColour acceleration (significance = 11.11, acc = [-0.046, -0.112] mas/yr^2)."
claim_type: refutation
kind: spurious-orbit-refutation
uat:
  - Astrometric binary stars
  - Radial velocity
  - Compact objects
moving: false
discoverer: "River Tamoor Baig (@AlchemistChaos)"
discovered_date: "2026-12-20"
viewer: figure
images:
  cutout: null
  fov_arcsec: 60
  survey: auto
  figure: findings/assets/gaia-dr4-6593961481644958464-supp-impostor-refutation/figure.webp
  figure_caption: "Refutation of spurious Gaia DR4 nss_two_body_orbit_supp 2.39 Msun candidate 6593961481644958464: (a) 51/51 flat valid DR4 RVS epochs (rchi2 = 0.65, K1 = 1.03 km/s) completely obliterating the predicted K1 = 121.4 km/s Keplerian curve at P = 26.98 d, e = 0.754 (raw AL rchi2 = 17.88; root cause in nss_acceleration_astro JerkColour, sig = 11.11); (b) three clean TESS-SPOC sectors (S01, S28, S68) confirming photometric quiescence (MAD = 0.33-1.01 ppt)."
coords:
  ra_deg: 338.601903
  dec_deg: -39.088179
  epoch_mjd: null
identifiers:
  - "Gaia DR4 6593961481644958464"
  - "TIC 152936464"
  - "2MASS J22342442-3905176"
summary_rows:
  - label: Spurious _supp orbit
    value: "P = 26.98 d, e = 0.754, M2_ast = 2.39 Msun (pred K1 = 121.4 km/s)"
    dim: "nss_two_body_orbit_supp Orbital solution masquerading as a high-mass lower-mass-gap / BH candidate at G = 11.57"
  - label: Raw DR4 RVS kill
    value: "51/51 valid RVs dead flat: rchi2 = 0.65, K1 = 1.03 +/- 0.61 km/s"
    dim: "chi2_flat = 32.54 across 51 epochs; rules out predicted 121.4 km/s curve under both J2017.5 and J2010.0 origins (M2_dyn ~ 0.009 Msun)"
  - label: Raw AL & K35 failure
    value: "Raw AL rchi2 = 17.88 (max|z| = 11.48 sigma), post-K35 = 136.9"
    dim: "Keplerian fit fails to explain the raw along-scan astrometry at 26.98 d"
  - label: True physical root cause
    value: "gaiadr4.nss_acceleration_astro JerkColour (sig = 11.11)"
    dim: "gof = 24.68, acc = (-0.046, -0.112) mas/yr^2 — long-period non-linear drift misfit as a short eccentric orbit"
  - label: TESS photometry
    value: "TESS-SPOC S01, S28, S68 dead flat (MAD = 0.33-1.01 ppt)"
    dim: "Proves the S95 QLP ~14.1 d modulation is a 13.7-day TESS lunar-orbit scattered-light artifact, not starspots"
reproduce:
  command: null
  files: []
  repo: "https://github.com/AlchemistChaos/gaia-dr4-dark-companions/tree/v1.2.0"
  data_inputs: "Public ESA Gaia DR4 (nss_two_body_orbit_supp, nss_acceleration_astro, EpochAstrometryGoldenSample, RvsEpochParametersSingle) and MAST TESS-SPOC Sectors 01, 28, and 68."
credit:
  observed_by: "ESA Gaia (DPAC); TESS"
  measured_by: "River Tamoor Baig (with Google Antigravity)"
  found_by: "Raw-epoch RV/AL refutation, JerkColour root-cause identification, and multi-sector TESS-SPOC verification by River Tamoor Baig."
data:
  survey: "Gaia DR4 + TESS"
  release: "Gaia DR4 (Dec 2026)"
  usage_rules: "Public ESA Gaia DR4 and MAST TESS data."
known_check:
  date: "2026-12-20"
  sources:
    - "File-level grep of 896 attached files across 373 Nov-Dec 2026 Gaia DR4 Zenodo records (0 hits)"
    - "Live GAMS DR4 TAP, Skydex upstream/main, llms.txt, OURANOS v8.1, CfA Sesame, arXiv API (0 hits)"
---

## Plain-language summary

A bright star in Gaia DR4's supplemental orbital catalog (`Gaia DR4 6593961481644958464`) appears at first glance to be a 27-day orbit around an unseen 2.39-solar-mass dark remnant. Checking Gaia's own raw radial velocities destroys that orbit completely: 51 velocity measurements are dead flat, and Gaia's acceleration catalog reveals the true cause is a slow, long-period astrometric drift (`JerkColour`) that was misfit as a 27-day eccentric orbit.

## Introduction

Supplemental Gaia DR4 astrometric orbits in `nss_two_body_orbit_supp` (`37,603` rows) are attractive hunting grounds for compact-object binaries missed by main-table cuts, but they also contain false-positive orbital misfits triggered by long-period acceleration or scan-law leakage. `Gaia DR4 6593961481644958464` (`G = 11.57`, `d_ZP = 289.6 pc`) stands out as an apparent `P = 26.98 d`, `e = 0.754`, `M2_ast = 2.39 Msun` lower-mass-gap candidate if taken at catalog face value.

## Methods

We downloaded all raw `RvsEpochParametersSingle` radial velocities (`51` valid epochs), raw `EpochAstrometryGoldenSample` along-scan (`AL`) transits, live ESA `gaiadr4.nss_acceleration_astro` records, and four sectors of TESS photometry (`TESS-SPOC` S01, S28, S68 plus `QLP` S95). We evaluated the published `_supp` orbit against the raw RVs under both `J2017.5` (`JD 2457936.875`) and `J2010.0` (`JD 2455197.5`) epoch origins and compared against a constant-velocity model.

## Results

All `51/51` valid DR4 RVS epochs are consistent with a completely flat radial velocity (`chi2_flat = 32.54`, `rchi2 = 0.65`, fitted semi-amplitude `K1 = 1.03 +/- 0.61 km/s`, corresponding to `M2_dyn ~ 0.009 Msun`) rather than the `K1 = 121.4 km/s` signal demanded by the `_supp` `2.39 Msun` orbit. Independently, the `26.98 d` Keplerian model fails raw AL astrometry (`rchi2_AL = 17.88`, `max|z| = 11.48 sigma`, post-Kepler `K35 = 136.9`). Live ESA DR4 TAP reveals the physical root cause: `gaiadr4.nss_acceleration_astro` reports a `JerkColour` solution (`significance = 11.11`, `gof = 24.68`, acceleration `(-0.046, -0.112) mas/yr^2`). Three clean `TESS-SPOC` sectors (S01, S28, S68) are quiescent (`MAD = 0.33-1.01 ppt`), demonstrating that a ~14 d wave seen only in `QLP` S95 is a 13.7-day TESS lunar-orbit scattered-light artifact.

## Discussion

This case provides a clean cautionary benchmark for automated `nss_two_body_orbit_supp` compact-object pipelines: high-eccentricity, short-period `_supp` astrometric orbits must be cross-checked directly against raw `RvsEpochParametersSingle` velocities and `nss_acceleration_astro` before claiming massive dark companions.
