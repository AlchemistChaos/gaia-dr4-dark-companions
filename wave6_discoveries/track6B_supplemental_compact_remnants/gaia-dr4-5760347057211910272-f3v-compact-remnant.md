---
id: gaia-dr4-5760347057211910272-f3v-compact-remnant
name: "Gaia DR4 5760347057211910272 (TIC 62529283): 653 pc F3V Dwarf on an e=0.855 Orbit Around a 1.22 Msun Dark Remnant"
short_description: "Isolated 653 pc F3V dwarf on an e=0.855 orbit around an unseen 1.21-1.28 Msun remnant; MS+MS dilution impossible"
claim: "The isolated 653 pc metal-poor F3V dwarf Gaia DR4 5760347057211910272 (TIC 62529283, G = 12.80, LAMOST Teff = 6708 K, [Fe/H] = -0.29, M1 = 1.13 +/- 0.06 Msun) orbits an unseen 1.215 [1.152-1.280] Msun compact remnant on an ultra-eccentric, nearly face-on orbit (P = 2696 +/- 70 d, e = 0.855, i = 163-167 deg, r_p = 0.75 AU) relegated to nss_two_body_orbit_supp solely for low partial-arc efficiency (flags = 0, efficiency = 0.0425). Continuous period profiling across 92 raw AL transits (rchi2 = 1.07, RMS = 29.9 uas, K35 p = 0.25) establishes a U-shaped global mass floor M2 >= 1.213 Msun, 33 clean DR4 RVs and 2 LAMOST spectra exclude short-period SB1/SB2 impostors, and 2D photocenter dilution mathematically rules out all MS+MS inner binaries (max fm_pred = 0.248 vs 0.326 Msun at [Fe/H] = -0.29), leaving an ultra-massive WD, close DWD, or 0.70-0.85 WD + M-dwarf."
claim_type: new discovery
kind: compact-remnant-binary
uat:
  - White dwarf stars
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
  figure: findings/assets/gaia-dr4-5760347057211910272-f3v-compact-remnant/figure.webp
  figure_caption: "Four-panel forensic dossier for Gaia DR4 5760347057211910272: (a) raw 92-transit sky-plane orbit capturing the sharp 2018-07 e = 0.855 periastron passage (rchi2 = 1.07, RMS = 29.9 uas), (b) continuous period-profile chi2_AL and U-shaped M2_dark(P) >= 1.213 Msun global minimum across P = 2100-3300 d, (c) 2D MS+MS photocenter-dilution cap failing across all metallicities (0.248 vs 0.326 Msun at LAMOST [Fe/H] = -0.29), and (d) 33 clean DR4 RVS + 2 archival 2013 LAMOST LRS velocities showing RV consistency with the astrometry-driven orbit."
coords:
  ra_deg: 132.427547
  dec_deg: -5.832813
  epoch_mjd: null
identifiers:
  - "Gaia DR4 5760347057211910272"
  - "TIC 62529283"
  - "2MASS J08494261-0549580"
summary_rows:
  - label: Orbit & _supp status
    value: "P = 2696 +/- 70 d (7.38 yr), e = 0.855, i = 163-167 deg"
    dim: "92 AL transits (chi2 73,665 -> 85.8, rchi2 = 1.07, RMS = 29.9 uas); flags = 0, efficiency = 0.0425 in _supp; K35 p = 0.25"
  - label: Companion mass floor
    value: "M2 = 1.215 [1.152-1.280] Msun (global U-min >= 1.213 Msun)"
    dim: "653.2 pc isolated F3V host (G = 12.80, M1 = 1.13 +/- 0.06 Msun, 2 LAMOST spectra [Fe/H] = -0.29); r_p = 0.75 AU"
  - label: MS+MS impostor kill
    value: "ALL single MS & MS+MS inner binaries impossible (0.248 vs 0.326 Msun)"
    dim: "2D MS+MS max fm_pred = 0.248 Msun at [Fe/H]=-0.29 (0.270 solar, 0.294 at +0.3); clean GALEX NUV (-0.040) & WISE W1 (+0.016)"
  - label: RV & photometry checks
    value: "Astrometry-driven + RV-consistent (33 DR4 RVs, Delta chi2 = +3.31)"
    dim: "0 SB2 flags; 2 LAMOST 2013 RVs match flat branch; TESS S08 flatline 1.08 ppt; 0 neighbors < 25\" brighter than G = 18.3; 0 X-ray"
  - label: Decisive tests
    value: "HST FUV + NIR AO/interferometry (14.4 mas apastron) + 2033 periastron"
    dim: "surviving channels: single ~1.22 Msun WD, close DWD, or 0.70-0.85 WD + 0.55-0.37 M-dwarf"
reproduce:
  command: null
  files: []
  repo: "https://github.com/AlchemistChaos/gaia-dr4-dark-companions/tree/v1.0.1"
  data_inputs: "Public ESA Gaia DR4 (nss_two_body_orbit_supp, nss_masses_supp, EpochAstrometryGoldenSample, RvsEpochParametersSingle, EpochPhotometry, SpuriousSignal), LAMOST DR12 LRS (ObsIDs 125307081 & 125407081), NASA TESS-SPOC S08, GALEX, Pan-STARRS1, 2MASS, AllWISE, eRASS1/2RXS."
credit:
  observed_by: "ESA Gaia (DPAC); LAMOST; NASA TESS; GALEX; 2MASS; AllWISE"
  measured_by: "River Tamoor Baig (with Google Antigravity / Gemini 4 Neon)"
  found_by: "Supplemental Gaia DR4 orbit catalogued in nss_two_body_orbit_supp by ESA DPAC; raw-epoch continuous period-profile verification, K35 clearance, 2D metallicity-matched MS+MS dilution kill, and compact-remnant characterization by River Tamoor Baig."
data:
  survey: "Gaia DR4"
  release: "Gaia DR4 (Dec 2026)"
  usage_rules: "Public ESA Gaia DR4, LAMOST DR12, and NASA TESS archival data."
known_check:
  date: "2026-12-19"
  sources:
    - "ESA Gaia DR4 nss_two_body_orbit (absent; in _supp only) & BhTwoBodyOrbit"
    - "Live Shahaf et al. (2026) GAMS DR4 TAP (tap.gams-triage.org)"
    - "Live Skydex llms.txt, 300 GitHub PRs incl. OURANOS v8.1 (1,702 IDs), Zenodo REST API, arXiv API, SIMBAD TAP"
  result: "Zero hits across main NSS, GAMS DR4, Skydex, OURANOS v8.1, Zenodo, arXiv, and SIMBAD; prior Gaia DR4 _supp catalog entry credited."
reported_to: "Submitted to Skydex (2026-12-19)"
---

## Plain-language summary
Located 653 parsecs away, an isolated F3V star (`Gaia DR4 5760347057211910272`, `TIC 62529283`) swings around an unseen `1.22` solar-mass companion on a highly elongated `e = 0.855` orbit every `7.4` years, reaching a tight `0.75 AU` periastron far smaller than an asymptotic giant branch envelope. Because Gaia's astrometric wobble rules out every single main-sequence star and every main-sequence binary pair across all realistic metallicities, the unseen companion must contain at least one compact stellar remnant — forming a close structural twin to our previously published `e = 0.847` system `Gaia DR4 5788346533133183744`.

## Introduction
`Gaia DR4 5760347057211910272` (`G = 12.80`) is completely absent from main `nss_two_body_orbit` and Shahaf et al. (2026, GAMS DR4), having been routed to `nss_two_body_orbit_supp` with `flags = 0` solely because its `P ~ 2,700 d` orbit exceeds the `1,865 d` Gaia DR4 astrometric baseline (`efficiency = 0.0425`). Two archival LAMOST DR12 spectra (`2013-02-21`) confirm an unblended, moderately metal-poor main-sequence F3V primary (`Teff = 6708 +/- 41 K`, `log g = 4.21 +/- 0.06`, `[Fe/H] = -0.29 +/- 0.04`, `M1 = 1.13 +/- 0.06 Msun`, `M_G0 = +3.666`), and live VizieR checks confirm zero Gaia neighbors brighter than `G = 18.3` within `25"`.

## Methods
We extracted all `92` strict-AGIS along-scan (`AL`) transits (`2014-10-28` to `2019-12-06`) from `EpochAstrometryGoldenSample` and `33` strict DR4 radial velocities (`med_err = 7.20 km/s`) from `RvsEpochParametersSingle`. To stress-test the partial-arc period degeneracy honestly, we ran a multi-start continuous profile-likelihood optimization freeing `(e, t_p, A, B, F, G, b5)` at fixed periods from `2,100` to `3,300 d`, paired with a 300-trial post-Keplerian K35 orbital-leakage test, 17-band `GALEX`–`WISE` SED modeling, TESS-SPOC Sector 8 & 99-transit Gaia `EpochPhotometry` checks, and a full 2D `(m_a, m_b)` equal- and unequal-mass MS+MS photocenter-dilution sweep at `[Fe/H] = -0.29`, `0.0`, and `+0.3`.

## Results
| Quantity / Stress Test | Measured Value | Independent Audit / Significance |
| :--- | :--- | :--- |
| Continuous Profile Period $P$ | `2696 +/- 70 d` (`e = 0.855`, `i = 163-167 deg`) | `chi2_AL = 284.9, 96.3, 85.8, 100.2, 128.2` across `P = 2100..3300 d` (`rchi2 = 1.07`, `RMS = 29.9 uas`) |
| Companion Mass $M_2$ (`l = 0`) | **`1.215 [1.152-1.280] Msun`** (`AMRF = 0.660`) | **U-shaped global minimum `M2_dark >= 1.213 Msun`** at `P = 2700 d` (both shorter & longer $P$ raise $M_2$) |
| 2D MS+MS Photocenter Kill | `max fm_pred = 0.248 Msun` (`[Fe/H]=-0.29`) vs `0.326 Msun` | **IMPOSSIBLE** (`0.270` at `[Fe/H]=0`, `0.294` even at `[Fe/H]=+0.3`); clean `NUV = -0.040`, `W1 = +0.016` |
| K35, Photometry & X-Rays | K35 `p = 0.25`; TESS S08 `RMS = 1.08 ppt` | Gaia EP `MAD = 1.16 mmag` (`99` transits), `0` eclipses, `0` X-rays (eRASS1/2RXS/2SXPS/4XMM) |
| 33 DR4 RVs + 2 LAMOST LRS | `RV RMS = 5.81 km/s`, `Delta chi2 = +3.31` (`1.8 sigma`) | Astrometry-driven + RV-consistent (`0` SB2 flags); rules out short-period inner-binary RVs |

Because Gaia DR4 captured the sharp `2018-07-26` periastron turn (`e = 0.855`), continuous period profiling cleanly locks `P = 2696 +/- 70 d` (`Delta chi2 = +10.5` at `2500 d`, `+14.4` at `3000 d`) while proving `M2_dark(P)` sits at a global minimum (`>= 1.213 Msun`) rather than dropping at longer periods. No single main-sequence star (`~12.7 sigma` rescaled SED rejection; `~2.7 sigma` for `0.65+0.65` twin after `rchi2 = 4.74` rescaling) and no equal- or unequal-mass MS+MS inner binary can reproduce `fm_ast = 0.326 Msun` at the star's measured LAMOST metallicity `[Fe/H] = -0.29`.

## Discussion
We note three explicit caveats: (1) because the orbit is nearly face-on (`K1_pred ~ 4.5-5.8 km/s` vs `med_err = 7.20 km/s`), the `33` DR4 RVs improve on a constant velocity by only `Delta chi2 = +3.31` (`1.8 sigma`), making the orbit strictly **astrometry-driven and RV-consistent** (with the 2013 LAMOST RVs `-11.07/-9.91 km/s` consistent within LAMOST's `~4-5 km/s` zero-point offset); (2) unlike MS+MS triples, a mixed **`0.70-0.85 Msun` WD + `0.55-0.37 Msun` M-dwarf** inner binary (`l_G = 0.15-1.08%`, `l_Ks = 2.3-6.6%`) reaches `fm_pred = 0.324-0.326 Msun` and survives alongside a single `~1.22 Msun` ultra-massive WD or close double WD; and (3) a `0.75 AU` periastron at `e = 0.855` mirrors `5788346533133183744` (`r_p = 0.725 AU`, `e = 0.847`), pointing to eccentric remnant formation via triple dynamics or kicks. High-precision ground RVs near `2026-2033` (next periastron `~2033-08`), deep HST FUV imaging (testing a cooling WD), or NIR interferometry near `14.4 mas` apastron will distinguish a single WD/DWD from a `WD + M-dwarf` triple.
