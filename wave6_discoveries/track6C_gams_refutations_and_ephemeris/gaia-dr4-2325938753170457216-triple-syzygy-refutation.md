---
id: gaia-dr4-2325938753170457216-triple-syzygy-refutation
name: "Refutation of GAMS DR4 Candidate Gaia DR4 2325938753170457216 (TIC 77020410): TESS Double-Eclipse Triple Syzygy"
short_description: "Live GAMS DR4 dark-companion candidate refuted by TESS S69 double-eclipse hierarchical triple syzygy (<0.31\" centroid)"
claim: "The edge-on Gaia DR4 AstroSpectroSB1 system Gaia DR4 2325938753170457216 (TIC 77020410, TYC 7514-638-1, G = 11.65, P = 230.762 d, i = 90.51 deg, M2 = 1.38 Msun, fluxratio = 0.026) — listed as a high-quality dark-companion candidate in Shahaf et al. (2026) GAMS DR4 (q_nss41_orbit_cuts = True, AMRF = 0.628, q_min = 0.996) — is directly refuted as a compact object by TESS Sector 69 SPOC photometry. Exactly at the J2017.5 superior conjunction (nu + omega_1 = 90 deg, BTJD 3192.73 +/- 2.15 d), TESS captures TWO deep flat-bottomed eclipses spaced by +3.78 d (-2.51%, 18.9 hr at BTJD 3192.16, O-C = -0.25 sigma; -3.19%, 14.4 hr at BTJD 3195.94 on dead-flat SAP_BKG) with detrended centroid shifts <= 0.20 mpx (<0.31\" localization) and zero bright neighbors <25\" (P_BEB < 10^-6), unmasking an inner ~0.69+0.69 Msun K+K binary transiting the 3.76 Rsun subgiant."
claim_type: refutation
kind: hierarchical-triple-refutation
hunt: self-lensing-bh-tess
uat:
  - Eclipsing binary stars
  - Trinary stars
  - Astrometric binary stars
moving: false
discoverer: "River Tamoor Baig (@AlchemistChaos)"
discovered_date: "2026-12-19"
viewer: figure
images:
  cutout: null
  fov_arcsec: 60
  survey: auto
  figure: findings/assets/gaia-dr4-2325938753170457216-triple-syzygy-refutation/figure.webp
  figure_caption: "TESS Sector 69 SPOC refutation of GAMS DR4 dark-companion candidate Gaia DR4 2325938753170457216 (TIC 77020410): (a) full 24-day light curve showing zero other dips besides two deep eclipses straddling the J2017.5 nu + omega_1 = 90 deg conjunction, (b) zoomed double-eclipse syzygy (-2.51% / 18.9 hr and -3.19% / 14.4 hr spaced by 3.78 d) with dead-flat SAP_BKG on Eclipse 2, and (c) split-orbit locally detrended SPOC centroids confirming <0.31\" on-target localization (P_BEB < 10^-6)."
coords:
  ra_deg: 353.620690
  dec_deg: -31.183282
  epoch_mjd: null
identifiers:
  - "Gaia DR4 2325938753170457216"
  - "TIC 77020410"
  - "TYC 7514-638-1"
  - "2MASS J23342895-3110598"
summary_rows:
  - label: Refuted candidate
    value: "Live GAMS DR4 q_nss41=True (AMRF = 0.628, q_min = 0.996)"
    dim: "AstroSpectroSB1 P = 230.762 d, e = 0.198, i = 90.51 +/- 0.59 deg, M2 = 1.38 Msun, fluxratio = 0.026; 48/48 RVs RMS = 1.23 km/s"
  - label: Eclipse 1 (syzygy)
    value: "BTJD 3192.1612 (O - C = -0.54 d = -0.25 sigma), -2.51%, 18.9 hr"
    dim: "predicted J2017.5 nu + omega_1 = 90 deg at BTJD 3192.73 +/- 2.15 d; detrended |Delta c| <= 0.20 mpx"
  - label: Eclipse 2 (+3.78 d)
    value: "BTJD 3195.9413, -3.19%, 14.4 hr on dead-flat SAP_BKG = 1227"
    dim: "detrended Delta cx = +0.03 +/- 0.10 mpx, Delta cy = +0.06 +/- 0.09 mpx -> <0.31\" on-target localization"
  - label: BEB probability
    value: "P_BEB < 10^-6 (0 Gaia neighbors <25\" brighter than G = 17.15)"
    dim: "nearest bright star at 40.58\" (G = 13.67) would induce a 52 mpx centroid step (>130x above 3 sigma upper bound)"
  - label: Physical nature
    value: "Double-eclipse hierarchical triple (~0.69+0.69 Msun K+K + subgiant)"
    dim: "uncatalogued in VSX; inner K+K flux ratio 3.5% matches DR4 2.6%, eclipse depths ~3.0%, & 18.9/14.4 hr duration asymmetry tracks inner orbit"
reproduce:
  command: null
  files: []
  repo: "https://github.com/AlchemistChaos/gaia-dr4-dark-companions/tree/v1.0.1"
  data_inputs: "Public ESA Gaia DR4 (nss_two_body_orbit, nss_masses, RvsEpochParametersSingle), live Shahaf et al. (2026) GAMS DR4 TAP (gams_dr4.catalog_best), NASA TESS-SPOC Sectors 69 & 106 (MAST), VizieR Gaia DR3 60\" cone, AAVSO VSX."
credit:
  observed_by: "ESA Gaia (DPAC); NASA TESS (SPOC)"
  measured_by: "River Tamoor Baig (with Google Antigravity / Gemini 4 Neon)"
  found_by: "Gaia DR4 AstroSpectroSB1 orbit by ESA DPAC and dark-companion listing in GAMS DR4 (Shahaf et al. 2026); J2017.5 conjunction eclipse detection, SPOC centroid localization, and hierarchical-triple refutation by River Tamoor Baig."
data:
  survey: "Gaia DR4 + NASA TESS"
  release: "Gaia DR4 (Dec 2026) & TESS Sector 69 SPOC"
  usage_rules: "Public ESA Gaia DR4 and NASA MAST TESS archival data."
known_check:
  date: "2026-12-19"
  sources:
    - "Live Shahaf et al. (2026) GAMS DR4 TAP (confirmed HIT: q_nss41_orbit_cuts = True)"
    - "AAVSO VSX (not listed as eclipsing), SIMBAD TAP (TYC 7514-638-1, SB*, 1 ref)"
    - "Live Skydex llms.txt, all 6 prior Skydex self-lensing submissions, 300 GitHub PRs, Zenodo REST API, arXiv API"
  result: "Listed in live GAMS DR4 as a dark-companion candidate; zero prior eclipse detections or triple-syzygy refutations in VSX, Skydex, Zenodo, or arXiv."
reported_to: "Submitted to Skydex (2026-12-19) under hunt self-lensing-bh-tess"
---

## Plain-language summary
While auditing edge-on Gaia DR4 dark-companion candidates in TESS for gravitational self-lensing, we caught a live Shahaf et al. (2026) GAMS DR4 candidate (`Gaia DR4 2325938753170457216`, `TIC 77020410`, `M2 = 1.38 Msun`) red-handed in a rare double-eclipse triple syzygy. Instead of a compact remnant or self-lensing flare, TESS Sector 69 reveals two deep flat-bottomed eclipses spaced by 3.78 days right at predicted conjunction — unmasking a hidden pair of K-dwarf stars orbiting each other as they pass in front of the primary subgiant.

## Introduction
Edge-on (`i ~ 90 deg`) astrometric+spectroscopic binaries with `M2 ~ 1.4 Msun` and low Gaia `fluxratio` are prime targets for both neutron-star/white-dwarf searches and TESS self-lensing hunts, yet tight equal-mass inner main-sequence binaries can mimic dark companions astrometrically and photometrically. `Gaia DR4 2325938753170457216` (`TYC 7514-638-1`, `G = 11.65`, `AstroSpectroSB1`, `P = 230.762 d`, `e = 0.198`, `i = 90.51 +/- 0.59 deg`, `M1 = 1.29 Msun`, `M2 = 1.38 Msun`, `fluxratio = 0.026`) passes Shahaf et al.'s (2026) strict live GAMS DR4 selection (`q_nss41_orbit_cuts = True`, `amrf = 0.628`, `q_min = 0.996`) and is uncatalogued as an eclipser in VSX.

## Methods
We first calibrated Gaia DR4's exact `arg_periastron` (`omega_1`) sign convention on positive self-lensing control `SLB6` (`4763604543604790272`, `+140 ppm` self-lensing at `nu + omega_1 = +90 deg`, `-81 ppm` WD occultation at `270 deg`) and all `48` raw DR4 RVs of `2325938753170457216` (`RMS = 1.23 km/s` for `+K1*(cos(nu+omega)+e cos omega)`), confirming that `nu + omega_1 = +90 deg` under exact `J2017.5` (`BTJD 936.875`) places the unseen companion directly in front of the primary. We then extracted TESS-SPOC Sectors 69 and 106, tested split-orbit quadratic out-of-eclipse centroid detrending across both eclipses, verified `SAP_BKG`, and audited all Gaia DR3 neighbors within `60"` via VizieR.

## Results
| Event / Audit Check | Measured Value | Significance / Verification |
| :--- | :--- | :--- |
| Predicted `J2017.5` `nu + omega_1 = 90 deg` | `BTJD 3192.73 +/- 2.15 d` | `0` other eclipses in S69 (`21.8 d`) or S106 (`27.5 d`, out of conjunction) |
| **Eclipse 1** (`BTJD 3192.1612`) | Depth **`-2.51%`**, `T14 = 18.9 hr` (`O - C = -0.54 d = -0.25 sigma`) | Detrended `Delta cx = +0.20 +/- 0.11 mpx`, `Delta cy = +0.06 +/- 0.12 mpx`; full egress precedes `SAP_BKG` peak |
| **Eclipse 2** (`BTJD 3195.9413`, `+3.78 d`) | Depth **`-3.19%`**, `T14 = 14.4 hr` | Dead-flat `SAP_BKG = 1227.5 +/- 5.9 e-/s` (`+0.4 sigma`); `Delta cx = +0.03 +/- 0.10`, `Delta cy = +0.06 +/- 0.09 mpx` |
| Crowding & BEB Localization | `0` Gaia neighbors `< 25"` brighter than `G = 17.15` | `3 sigma |Delta c| < 0.4 mpx` -> **`< 0.31"` on-target** (`40.58"` star needs `52 mpx`!); **`P_BEB < 10^-6`** |

Both eclipses independently match a textbook hierarchical triple syzygy (`KOI-126` / `TIC 278825952` analog): an unresolved inner pair of `~0.69+0.69 Msun` K-dwarfs (`R ~ 0.65 Rsun`, `L ~ 0.14 Lsun` each) contributes `2 * 0.14 / 8.1 = 3.5%` of the `3.76 Rsun` subgiant's optical flux (matching Gaia DR4's `fluxratio = 0.026`), each dwarf blocks `(0.65 / 3.76)^2 = 3.0%` of the subgiant disk (matching `-2.51%` and `-3.19%`), and the `+3.78 d` separation (`~16.3 Rsun` sky-plane projection, `P_in ~ 8-15 d`) plus the `18.9 hr` vs `14.4 hr` retrograde/prograde duration asymmetry directly trace the inner binary's orbital motion across the subgiant face.

## Discussion
This clean refutation removes `Gaia DR4 2325938753170457216` from the GAMS DR4 compact-object candidate pool while establishing a bright (`G = 11.65`) benchmark triple-eclipse syzygy system. Because the outer period is only `230.762 d`, future photometric monitoring across upcoming `nu + omega_1 = 90 deg` conjunctions (and high-resolution optical/NIR spectroscopy to detect the faint K-dwarf inner pair) will measure the inner binary's exact period and dynamical 3-body masses.
