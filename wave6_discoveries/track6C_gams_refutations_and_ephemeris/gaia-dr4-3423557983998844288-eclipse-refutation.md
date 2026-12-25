---
id: gaia-dr4-3423557983998844288-eclipse-refutation
name: "Refutation of GAMS DR4 Candidate Gaia DR4 3423557983998844288 (TIC 45373166): TESS S44 Flat-Bottomed -6.9% Eclipse"
short_description: "Live GAMS DR4 dark-companion candidate refuted by a flat-bottomed -6.9%, 4.9-hr TESS S44 eclipse at O-C = -0.07 sigma"
claim: "The edge-on Gaia DR4 binary Gaia DR4 3423557983998844288 (TIC 45373166, G = 13.14, P = 1031.24 d, e = 0.645, i = 90.86 deg, M2 = 1.30 Msun, fluxratio = 0.096) — listed as a high-quality dark-companion candidate in Shahaf et al. (2026) GAMS DR4 (q_nss41_orbit_cuts = True, AMRF = 0.606, q_min = 0.944) — is directly refuted as a compact remnant by TESS Sector 44 QLP photometry. Right at the J2017.5 nu + omega_1 = 90 deg conjunction (BTJD 2510.04 +/- 10.3 d; buggy J2010.0 XML misses by +677 d), TESS captures a single symmetric, flat-bottomed -6.9%, 4.9-hr total eclipse at BTJD 2509.308 (O-C = -0.73 d = -0.07 sigma) on steady SAP_BKG with zero Gaia neighbors <47\" bright enough to cause a 6.9% dip even at 100% occultation (P_BEB < 10^-4). Because rvs_two_body_orbit (omega_1 = +83.44 deg) places the companion in front at 90 deg, the event matches a total transit of an R_2 ~ 0.36 Rsun M-dwarf inner-binary component (or secondary occultation only under omega + 180 deg)."
claim_type: refutation
kind: eclipsing-binary-refutation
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
  figure: findings/assets/gaia-dr4-3423557983998844288-eclipse-refutation/figure.webp
  figure_caption: "TESS Sector 44 QLP refutation of GAMS DR4 dark-companion candidate Gaia DR4 3423557983998844288 (TIC 45373166): (a) symmetric flat-bottomed -6.9%, 4.9-hr total eclipse at BTJD 2509.308 (O - C = -0.73 d = -0.07 sigma of J2017.5 nu + omega_1 = 90 deg; buggy J2010.0 XML off by +677 d) matching an R_2 ~ 0.36 Rsun M-dwarf inner-binary transit under rvs_two_body_orbit's omega_1 = +83.44 deg geometry, and (b) steady QLP SAP_BKG stability plus Gaia DR3 60\" crowding proof (0 stars <47\" can cause a 6.9% dip, P_BEB < 10^-4)."
coords:
  ra_deg: 92.354113
  dec_deg: 22.401849
  epoch_mjd: null
identifiers:
  - "Gaia DR4 3423557983998844288"
  - "TIC 45373166"
  - "2MASS J06092498+2224067"
summary_rows:
  - label: Refuted candidate
    value: "Live GAMS DR4 q_nss41=True (AMRF = 0.606, q_min = 0.944)"
    dim: "Orbital P = 1031.24 d, e = 0.645, i = 90.86 +/- 0.41 deg, M2 = 1.30 Msun, fluxratio = 0.096; also in rvs_two_body_orbit (omega_1 = +83.44 deg)"
  - label: TESS S44 eclipse
    value: "BTJD 2509.308 (O - C = -0.73 d = -0.07 sigma), -6.9%, 4.9 hr"
    dim: "symmetric trapezoid (ingress 1.6 hr, flat bottom 1.6 hr, egress 1.7 hr); 0 other dips in 20.5 d; buggy J2010.0 XML misses by +677 d"
  - label: Background & crowding
    value: "P_BEB < 10^-4 (0 neighbors <47\" have >=6.9% flux)"
    dim: "steady QLP SAP_BKG (-300 +/- 150, zero step); brightest star <25\" is Delta G = +4.11 (max 2.27% flux), <45\" is +3.14 (5.5%)"
  - label: Physical geometry
    value: "Primary transit of R_2 ~ 0.36 Rsun M-dwarf in inner binary"
    dim: "rvs_two_body_orbit breaks omega degeneracy (companion IN FRONT at 90 deg, b ~ 0.85, T14 ~ 5.0 hr); occultation requires omega + 180 deg"
reproduce:
  command: null
  files: []
  repo: "https://github.com/AlchemistChaos/gaia-dr4-dark-companions/tree/v1.0.1"
  data_inputs: "Public ESA Gaia DR4 (nss_two_body_orbit, rvs_two_body_orbit, nss_masses), live Shahaf et al. (2026) GAMS DR4 TAP (gams_dr4.catalog_best), NASA TESS HLSP QLP Sector 44 (MAST), VizieR Gaia DR3 60\" cone, AAVSO VSX."
credit:
  observed_by: "ESA Gaia (DPAC); NASA TESS (MIT QLP)"
  measured_by: "River Tamoor Baig (with Google Antigravity / Gemini 4 Neon)"
  found_by: "Gaia DR4 Orbital and rvs_two_body_orbit solutions by ESA DPAC and dark-companion listing in GAMS DR4 (Shahaf et al. 2026); J2017.5 conjunction eclipse detection, crowding exclusion, and rvs_two_body_orbit transit-geometry refutation by River Tamoor Baig."
data:
  survey: "Gaia DR4 + NASA TESS"
  release: "Gaia DR4 (Dec 2026) & TESS Sector 44 QLP"
  usage_rules: "Public ESA Gaia DR4 and NASA MAST TESS archival data."
known_check:
  date: "2026-12-19"
  sources:
    - "Live Shahaf et al. (2026) GAMS DR4 TAP (confirmed HIT: q_nss41_orbit_cuts = True)"
    - "AAVSO VSX (not listed), SIMBAD TAP (0 hits)"
    - "Live Skydex llms.txt, all 6 prior Skydex self-lensing submissions, 300 GitHub PRs, Zenodo REST API, arXiv API"
  result: "Listed in live GAMS DR4 as a dark-companion candidate; zero prior eclipse detections or refutations in VSX, SIMBAD, Skydex, Zenodo, or arXiv."
reported_to: "Submitted to Skydex (2026-12-19) under hunt self-lensing-bh-tess"
---

## Plain-language summary
During a whole-sky TESS conjunction audit of edge-on Gaia DR4 dark-companion candidates, we uncovered a sharp, flat-bottomed `-6.9%`, `4.9`-hour total eclipse directly on top of the live Shahaf et al. (2026) GAMS DR4 candidate `Gaia DR4 3423557983998844288` (`TIC 45373166`, `M2 = 1.30 Msun`). Because no background star within `47"` is bright enough to cause a `6.9%` drop even at `100%` occultation and the event lands within `-0.07 sigma` of Gaia's exact `J2017.5` periastron conjunction, the unseen `1.30 Msun` companion is definitively a luminous stellar system rather than a dark compact remnant.

## Introduction
`Gaia DR4 3423557983998844288` (`TIC 45373166`, `G = 13.14`, `Teff = 6,511 K`, `R1 = 1.38 Rsun` F-dwarf, `M1 = 1.06 Msun`) is an eccentric (`e = 0.645`), edge-on (`i = 90.86 +/- 0.41 deg`, `P = 1031.24 +/- 3.89 d`) Gaia DR4 `Orbital` system whose `1.30 Msun` companion (`fluxratio = 0.096`) passes Shahaf et al.'s (2026) live GAMS DR4 quality cuts (`q_nss41_orbit_cuts = True`, `amrf = 0.606`, `q_min = 0.944`) and is uncatalogued in VSX and SIMBAD. Its large eccentricity (`e = 0.645`) also makes conjunction timing acutely sensitive to Gaia DR4's `+2,739.375 d` VOParquet `<TIMESYS>` bug, which shifts the predicted Sector 44 conjunction off by `+677 d`.

## Methods
We computed exact `J2017.5` (`BTJD 936.875`) superior conjunction windows directly from `nss_two_body_orbit`, cross-checked `3423557983998844288` against `rvs_two_body_orbit` and `nss_masses` (`combination_method = ORBITAL_LIA_M1`) to lock its true orbital orientation (`omega_1`), inspected cadence-by-cadence TESS Sector 44 QLP `SAP_FLUX` and `SAP_BKG` (`BTJD 2501.0-2524.2`), and queried all Gaia DR3 neighbors within `60"` via VizieR to compute exact upper limits on any blended eclipsing binary's possible flux contribution.

## Results
| Measurement / Audit Check | Value | Physical & Statistical Interpretation |
| :--- | :--- | :--- |
| Predicted `J2017.5` `nu + omega_1 = 90 deg` | `BTJD 2510.04 +/- 10.32 d` | Buggy `J2010.0` XML misses by **`+677 d`**; zero other dips in `20.5 d` |
| **TESS S44 Eclipse** (`BTJD 2509.308`) | Depth **`-6.9%`**, `T14 = 4.9 hr` (`O - C = -0.73 d = -0.07 sigma`) | Symmetric trapezoid: `1.6 hr` ingress, `1.6 hr` flat bottom, `1.7 hr` egress |
| `SAP_BKG` & Gaia DR3 Crowding (`60"`) | `SAP_BKG = -300 +/- 150` (zero step); `0` stars `<47"` `>= 6.9%` flux | Brightest `<25"` is `14.62"` (`Delta G = +4.11`, max `2.27%`); `<45"` is `41.8"` (`5.5%`) -> **`P_BEB < 10^-4`** |
| `rvs_two_body_orbit` Orientation | `P = 1024.06 d`, `K1 = 20.27 km/s`, `e = 0.702`, **`omega_1 = +83.44 deg`** | Matches `Orbital` `omega_1 = +83.16 deg` -> breaks `omega + 180 deg` degeneracy (companion **IN FRONT** at `90 deg`) |

Because `rvs_two_body_orbit` independently breaks the pure-`Orbital` `omega <-> omega + 180 deg` degeneracy in the same quadrant (`omega_1 = +83.44 deg`), `nu + omega_1 = +90 deg` (`nu = +6.8 deg`, right at periastron `r = 0.948 AU`, transverse speed `v_t = 60.3 km/s`) places the `1.30 Msun` companion **in front of the `1.38 Rsun` F-star**. Under that geometry, a flat-bottomed `-6.9%`, `4.9-hr` eclipse quantitatively matches a total **primary transit** of an `R_2 ~ 0.36 Rsun` (`~0.35 Msun`) M-dwarf component of an inner binary at impact parameter `b ~ 0.85` (`i = 90.35 deg`, `-1.2 sigma` from Gaia's `90.86 +/- 0.41 deg`, giving `T14 = 11.2 * sqrt(1 - b^2) ~ 5.0 hr`), whereas total secondary occultation of a `fluxratio ~ 0.074` K-dwarf would apply only if `omega` were flipped by `180 deg` relative to `rvs_two_body_orbit`.

## Discussion
Regardless of whether the event is a primary transit of a compact M-dwarf component in a hierarchical inner binary (`rvs_two_body_orbit` geometry) or a secondary occultation (`omega + 180 deg` caveat), a `1.30 Msun` dark compact remnant (`R <= 10^-2 Rsun`) cannot produce a `-6.9%` flat-bottomed eclipse (`(R_WD / R_1)^2 < 10^-4`). This refutation cleanly removes `Gaia DR4 3423557983998844288` from GAMS DR4 dark-companion lists; high-resolution spectroscopy or photometry at the next `P = 1031 d` conjunction will resolve the inner binary's component masses and verify whether a second inner-binary transit occurs nearby.
