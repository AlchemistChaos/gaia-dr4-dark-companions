---
id: gaia-dr4-self-lensing-2027-2029-ephemeris-catalog
name: "Cleaned 2027-2029 Edge-On Gaia DR4 Self-Lensing Ephemeris Catalog (32 Targets, 206 Dual-Branch Windows)"
short_description: "32 clean edge-on DR4 dark companions (206 J2017.5 dual-branch 90/270 deg windows in 2027-2029) & J2017.5 audit"
claim: "Auditing all 6 prior Skydex Gaia DR4 self-lensing submissions confirms 0/6 fell victim to ESA's +2,739.375-day VOParquet <TIMESYS> bug (all used true J2017.5), while identifying a 50/50 geometric blind spot in pure-Orbital single-branch (90 deg only) searches caused by Thiele-Innes (omega, Omega) <-> (omega+180 deg, Omega+180 deg) invariance. Sweeping 5.94M Gaia DR4 orbits yields a calibrated null across non-eclipsing TESS-covered targets (validated by SLB6 at +7.6 sigma and SLB5 at +4.1 sigma) plus a cleaned 32-target, 206-window (111 at 90 deg, 95 at 270 deg) 2027-2029 exact-J2017.5 ephemeris catalog untouched by prior Skydex self-lensing audits (explicitly removing El-Badry+2026 refuted 6490750737462184064 and tagging the 10 Shahaf+2026 GAMS DR4 overlaps)."
claim_type: null-result
kind: self-lensing-ephemeris-catalog
hunt: self-lensing-bh-tess
batch_count: 32
uat:
  - Gravitational microlensing
  - Astrometric binary stars
  - Compact objects
moving: false
discoverer: "River Tamoor Baig (@AlchemistChaos)"
discovered_date: "2026-12-19"
viewer: figure
images:
  cutout: null
  fov_arcsec: 60
  survey: auto
  figure: findings/assets/gaia-dr4-self-lensing-2027-2029-ephemeris-catalog/figure.webp
  figure_caption: "Cleaned 32-target 2027-2029 Gaia DR4 edge-on self-lensing ephemeris catalog: (a) effective geometric lensing probability P_lens versus central self-lensing amplitude h_SL colored by Gaia G, distinguishing 22 non-GAMS targets (circles) from 10 Shahaf et al. (2026) GAMS DR4 overlaps (red-bordered diamonds), and (b) |J2010.0 XML timing error| versus orbital period across 22 pure-Orbital dual-branch (90/270 deg) and 10 AstroSpectroSB1 single-branch (90 deg) targets."
coords: null
identifiers:
  - "Gaia DR4 4082508840278345344"
  - "Gaia DR4 2184414186297010176"
  - "Gaia DR4 2042771658131836928"
  - "Gaia DR4 4189770460160908544"
  - "Gaia DR4 6214889493464322816"
  - "Gaia DR4 2368073069539461632"
summary_rows:
  - label: Prior Skydex J2017.5 check
    value: "6/6 prior Skydex SL audits verified CLEAN on J2017.5"
    dim: "0/6 hit by ESA's +2,739.375 d XML bug; pure-Orbital searches need BOTH 90 deg and 270 deg branches"
  - label: Positive controls & null
    value: "SLB6 +7.61 sigma (+298 ppm), SLB5 +4.06 sigma (+301 ppm); 0 new SL BHs"
    dim: "confirms TESS photometric wall beyond G ~ 13 (4.7-11.6 ppt 6 sigma floors); 2 eclipsers refuted separately"
  - label: 2027-2029 Ephemeris
    value: "32 clean targets -> 206 exact J2017.5 windows (111 at 90 deg, 95 at 270 deg)"
    dim: "22 non-GAMS + 10 explicitly tagged GAMS DR4 overlaps; refuted 6490750737462184064 (El-Badry+26) removed"
  - label: Top bright targets
    value: "4082508840278345344 (G=9.19, P_lens=0.976), 2368073069539461632 (G=10.43, 1516 ppm)"
    dim: "full 32-target CSV attached in findings/code/ with exact BTJD, UTC, and xml_bug_day_err columns"
reproduce:
  command: null
  files:
    - path: findings/code/gaia-dr4-self-lensing-2027-2029-ephemeris-catalog/untouched_32_self_lensing_2027_2029_ephemeris.csv
      label: Cleaned 32-target 2027-2029 dual-branch J2017.5 self-lensing ephemeris catalog (206 windows)
  repo: "https://github.com/AlchemistChaos/gaia-dr4-dark-companions/tree/v1.0.1"
  data_inputs: "Public ESA Gaia DR4 (nss_two_body_orbit [5.90M rows], nss_two_body_orbit_supp [37.6k rows], bh_two_body_orbit [126 rows], nss_masses), NASA MAST TESS (SLB5, SLB6, and untouched finalists), VizieR Gaia DR3 radii, Shahaf et al. (2026) GAMS DR4, and El-Badry et al. (2026, arXiv:2608.06453) exclusions."
credit:
  observed_by: "ESA Gaia (DPAC); NASA TESS"
  measured_by: "River Tamoor Baig (with Google Antigravity / Gemini 4 Neon)"
  found_by: "Whole-sky Gaia DR4 edge-on dark-companion sweep, prior-audit J2017.5 verification, dual-branch Orbital geometry analysis, and cleaned 2027-2029 ephemeris catalog by River Tamoor Baig."
data:
  survey: "Gaia DR4 + NASA TESS"
  release: "Gaia DR4 (Dec 2026)"
  usage_rules: "Public ESA Gaia DR4 and NASA MAST TESS archival data."
known_check:
  date: "2026-12-19"
  sources:
    - "All 6 prior Skydex self-lensing-bh-tess submissions (422 targets excluded)"
    - "El-Badry et al. (2026, arXiv:2608.06453; refuted target 6490750737462184064 removed)"
    - "Shahaf et al. (2026) GAMS DR4 (10 overlaps explicitly tagged in CSV column in_gams_dr4_shahaf26)"
  result: "0/32 targets appear in any of the 6 prior Skydex self-lensing submissions; 10 GAMS DR4 overlaps explicitly tagged and 1 El-Badry+2026 refuted system removed."
reported_to: "Submitted to Skydex (2026-12-19) under hunt self-lensing-bh-tess"
---

## Plain-language summary
We verified that all six prior Skydex Gaia DR4 self-lensing searches correctly avoided ESA's `+2,739.375`-day VOParquet XML epoch bug, while uncovering a `50/50` geometric blind spot where pure astrometric `Orbital` searches checking only `nu + omega = 90 deg` miss half of superior conjunctions. Across `5.94 million` Gaia DR4 orbits, we report a calibrated TESS null on non-eclipsing untouched targets (alongside two eclipsing GAMS DR4 refutations published separately) and release a cleaned, ready-to-observe `32`-target, `206`-window `2027-2029` self-lensing ephemeris catalog.

## Introduction
Gravitational self-lensing in edge-on (`i ~ 90 deg`) Gaia DR4 compact-object binaries produces periodic pulse brightenings during superior conjunction, but timing errors of even a few days miss narrow windows completely. Following our discovery of ESA Gaia DR4's `+2,739.375`-day VOParquet `<TIMESYS>` bug, we audited all six prior Skydex self-lensing submissions (`gaia-bh4-self-lensing-times`, `gaia-dr4-tess-self-lensing-bh-null`, `cross-dataset-self-lensing-bh-null`, `gaia-dr4-tess-whole-sky-self-lensing-bh-null`, `gaia-dr4-tess-cycles57-competing-model-slb-audit`, and `tess-gaia-dr4-double-self-lensing-candidates`) and swept all remaining untouched edge-on dark-companion candidates for missed conjunctions and future `2027-2029` windows.

## Methods
We checked every prior Skydex self-lensing CSV against exact `J2017.5` (`BTJD 936.875`) versus buggy `J2010.0` ephemerides, verified Gaia's `nu + omega_1 = +90 deg` companion-in-front sign convention directly on positive controls `SLB6` (`4763604543604790272`) and `SLB5` (`5213080743808714112`), and filtered `5,938,840` DR4 orbits (`|cos i| < 0.06`, `P > 20 d`, `M2 >= 1.3 Msun`, `q >= 1.0`, `M1 <= 2.5 Msun`, `fluxratio < 0.10`, `sig >= 10`, `GoF < 10`, `plx/err >= 5`, `Teff <= 8500 K`, `G < 14.8`, `h_SL >= 200 ppm`) strictly excluding all `422` targets from prior Skydex self-lensing submissions, the `2` eclipsing refutations (`2325938753170457216` & `3423557983998844288`), and `6490750737462184064` (refuted by ground RVs in El-Badry et al. 2026, `arXiv:2608.06453`). For all `22` pure-`Orbital` systems, we compute both `90 deg` and `270 deg` conjunctions due to exact Thiele-Innes `(omega, Omega) <-> (omega + 180 deg, Omega + 180 deg)` invariance.

## Results
| Priority Target (`source_id`) | Solution | `G` | `P` (d) | `M2` ($M_\odot$) | `P_lens` | `h_SL` (ppm) | 2027-29 (`90/270`) | Next Window (UTC, `J2017.5`) | GAMS DR4? |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | :---: | :--- | :---: |
| `4082508840278345344` | `Orbital` | 9.19 | 1143.51 | 1.61 | `0.976` | 218 | `1 / 1` | `2028-05-15 13:03` | Yes |
| `2184414186297010176` | `Orbital` | 12.44 | 1434.38 | 1.81 | `0.783` | 256 | `1 / 0` | `2027-10-29 01:35` | No |
| `2042771658131836928` | `Orbital` | 11.78 | 2203.60 | 1.66 | `0.585` | 455 | `1 / 0` | `2028-11-19 15:06` | Yes |
| `4189770460160908544` | `AstroSpectroSB1` | 11.26 | 2135.81 | 1.40 | `0.566` | 273 | `1 / 0` | `2028-02-18 15:03` | No |
| `6214889493464322816` | `Orbital` | 13.92 | 74.68 | 1.85 | `0.251` | `5,444` | `14 / 15` | `2027-01-29 15:05` | Yes |
| `2368073069539461632` | `Orbital` | 10.43 | 862.86 | 1.38 | `0.230` | `1,516` | `1 / 1` | `2027-11-21 02:09` | No |

All `6/6` prior Skydex self-lensing submissions match exact `J2017.5` to `0.08 s - 17.5 min` (zero `J2010.0` victims). Our pipeline blindly recovers `SLB6` at `+297.9 +/- 39.1 ppm` (`+7.61 sigma`, secondary WD eclipse `-3.93 sigma`) and `SLB5` at `+301.2 +/- 74.1 ppm` (`+4.06 sigma`), and finds `0` new self-lensing detections among TESS-covered non-eclipsing untouched finalists (`6214889493464322816`, `2395608860787830912`, `4057717464410594048`). The attached cleaned CSV delivers `32` targets and `206` exact `J2017.5` windows in `2027-2029` (`111` at `90 deg`, `95` at `270 deg`), independently recomputed to `< 42 s` precision.

## Discussion
Ten of the `32` catalog targets appear in Shahaf et al. (2026) GAMS DR4 (explicitly flagged in `in_gams_dr4_shahaf26`), while `22` are outside both GAMS DR4 and all `6` prior Skydex self-lensing audits; radial-velocity vetting of pure-`Orbital` entries is recommended ahead of photometric campaigns both to eliminate inner-binary triples (as demonstrated by our separate refutations of `2325938753170457216` and `3423557983998844288`) and to break the `90/270 deg` branch degeneracy before TESS Cycle 9+, PLATO, or targeted ground photometry.
