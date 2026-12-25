---
id: gaia-dr4-914338240273555072-sb1-alias-and-remnant
name: "Gaia DR4 914338240273555072 (TIC 307792664): Refutation of Main-Table 21.70 d SB1 Alias & 46.6-Cycle 1.07 Msun Dark Remnant Candidate"
short_description: "Main-table 21.70 d SB1 alias refuted (Delta chi2_AL = +1988); true 40.27 d _supp orbit implies 1.07 Msun dark remnant"
claim: "The bright isolated solar-type star Gaia DR4 914338240273555072 (TIC 307792664, G = 12.90, d_ZP = 468.7 pc, Teff = 5959 K, mass_flame = 1.023 Msun) has an erroneous P = 21.703 d SB1 period alias in Gaia DR4's main nss_two_body_orbit table that is mechanistically refuted by both 71 raw along-scan astrometric transits (Delta chi2_AL = +1,988.3: chi2 = 71.1 at 40.27 d vs 2,059.4 at 21.70 d) and 35 valid raw DR4 RVS epochs (global #1 Lomb-Scargle peak at P = 40.2674 d, FAP = 8.81e-8, K1 = 13.45 km/s). Relegated to nss_two_body_orbit_supp (flags = 0x0, efficiency = 0.266), the true 46.6-cycle P = 40.2706 d face-on orbit (i = 18.8 deg, e = 0.032-0.052, K35 p = 0.073) yields M2 = 1.07 [1.01-1.12] Msun (AMRF = 0.6474 +/- 0.0190), clearing every 2D equal- and unequal-mass MS+MS inner binary by 2.98-3.55 sigma under empirical Pecaut & Mamajek (2022) magnitudes across 2,258 flat 7.5-yr ZTF and TESS S47 epochs, leaving a massive white dwarf, double WD, or compact WD+M triple testable at 2027 RV quadratures."
claim_type: new discovery
kind: compact-remnant-binary
uat:
  - White dwarf stars
  - Astrometric binary stars
  - Spectroscopic binary stars
moving: false
discoverer: "River Tamoor Baig (@AlchemistChaos)"
discovered_date: "2026-12-20"
viewer: figure
images:
  cutout: null
  fov_arcsec: 60
  survey: auto
  figure: findings/assets/gaia-dr4-914338240273555072-sb1-alias-and-remnant/figure.webp
  figure_caption: "Red-Team-verified forensic dossier for Gaia DR4 914338240273555072 (TIC 307792664): (a) raw 71-transit AL chi2(P) and 35-RV Lomb-Scargle periodogram proving P = 40.27 d crushes Gaia's main-table 21.703 d SB1 alias by Delta chi2_AL = +1,988.3; (b) 46.6-cycle phase-folded DR4 RVS velocity curve (K1 = 13.45 km/s, FAP = 8.81e-8) with exact 2027 RV quadrature ephemeris (RV_max = 2027-02-04 +/- 0.95 d); (c) real Pecaut & Mamajek (2022) 2D MS+MS AMRF clearance (+2.98 sigma at [Fe/H] = -0.04, +3.55 sigma at -0.32); (d) dead-flat 7.5-yr IRSA ZTF (2,258 epochs) and TESS S47 light curves."
coords:
  ra_deg: 126.554411
  dec_deg: 39.599028
  epoch_mjd: null
identifiers:
  - "Gaia DR4 914338240273555072"
  - "TIC 307792664"
  - "2MASS J08261305+3935570"
summary_rows:
  - label: Main-table SB1 refutation
    value: "Main SB1 P = 21.703 d alias refuted by Delta chi2_AL = +1,988.3"
    dim: "71 raw AL transits give chi2 = 71.06 at 40.27 d vs 2,059.35 at 21.70 d; 35/35 valid RVs globally peak at 40.2674 d (FAP = 8.81e-8)"
  - label: True 46.6-cycle orbit
    value: "P = 40.2706 d, e = 0.032-0.052, i = 18.8 deg, a0 = 0.318-0.320 mas"
    dim: "nss_two_body_orbit_supp Orbital (flags = 0x0, eff = 0.2657, sig = 34.6); AL RMS = 31.9 uas, K35 post = 11.94 (p = 0.073 PASS)"
  - label: Companion mass & AMRF
    value: "M2 = 1.07 [1.01-1.12] Msun (AMRF = 0.6474 +/- 0.0190)"
    dim: "Gaia DR4 mass_flame = 1.023 +/- 0.050 Msun (Teff = 5959 K, M_G0 = +4.39, d_ZP = 468.7 pc); clears real Mamajek 2D MS+MS (0.580-0.591) by 2.98-3.55 sigma"
  - label: Variability & crowding
    value: "7.5-yr ZTF (2,258 epochs) & TESS S47 dead flat; 0 nbrs <15 arcsec"
    dim: "ZTF zg/zr MAD = 11.4/13.1 mmag (zero power at 40.27/20.14/21.70 d); TESS S47 MAD = 1.89 ppt; 0 SB2 epochs; 0 X-ray detections"
  - label: Caveats & 2027 ephemeris
    value: "RV_max = 2027-02-04, Mar 16, Apr 25 (+/- 0.95 d); K1 = 13.45 km/s"
    dim: "Face-on i = 18.8 deg removes coupled dynamical light kill (Delta chi2 = +1.96 at l = 1); empirical SED kills 1MS (+397) but not K/M twins; compact WD+M triple (P_in <= 8.5 d) allowed"
reproduce:
  command: null
  files: []
  repo: "https://github.com/AlchemistChaos/gaia-dr4-dark-companions/tree/v1.2.0"
  data_inputs: "Public ESA Gaia DR4 (nss_two_body_orbit, nss_two_body_orbit_supp, nss_masses_supp, EpochAstrometryGoldenSample, RvsEpochParametersSingle, RvsEpochParametersDouble, ap_xp, ap_rvs, all_source_rvs), TESS Sector 47 TESS-SPOC, IRSA ZTF DR (2,258 epochs), SDSS DR16, 2MASS, AllWISE, GALEX."
credit:
  observed_by: "ESA Gaia (DPAC); TESS; ZTF; SDSS; 2MASS; AllWISE"
  measured_by: "River Tamoor Baig (with Google Antigravity)"
  found_by: "Supplemental astrometric orbit published in nss_two_body_orbit_supp by ESA DPAC; mechanistic refutation of the main-table 21.703 d SB1 alias, raw-epoch joint verification, real Mamajek 2D AMRF analysis, 7.5-yr ZTF audit, and 2027 quadrature ephemeris by River Tamoor Baig."
data:
  survey: "Gaia DR4 + ZTF + TESS"
  release: "Gaia DR4 (Dec 2026)"
  usage_rules: "Public ESA Gaia DR4, MAST TESS, and IRSA ZTF data."
known_check:
  date: "2026-12-20"
  sources:
    - "File-level grep of 896 attached files across 373 Nov-Dec 2026 Gaia DR4 Zenodo records (0 hits)"
    - "Live GAMS DR4 TAP (tap.gams-triage.org; 0 hits)"
    - "Live Skydex upstream/main, llms.txt, and OURANOS v8.1 PR #2320 (0 hits)"
    - "Live arXiv API, CfA Sesame, VizieR (APOGEE/LAMOST/GALAH/RAVE/VSX/WDS/eRASS1/4XMM/2SXPS), known_compact_objects.csv (0 hits)"
---

## Plain-language summary

Gaia DR4's main orbital catalog misidentified the bright, nearby Sun-like star Gaia DR4 914338240273555072 as a 21.70-day spectroscopic binary with a low-mass companion, causing main-table compact-object searches to miss it completely. Combining Gaia's raw single-transit astrometry and radial velocities proves the true period is 40.27 days (46.6 full cycles) around an unseen ~1.07-solar-mass companion — most likely a massive white dwarf, double white dwarf, or compact WD+M triple.

## Introduction

Searches for dormant compact remnants in Gaia DR4 predominantly filter the main `nss_two_body_orbit` table (e.g., Shahaf et al. 2026, GAMS DR4). When Gaia's spectroscopic `SB1` solver locks onto a secondary sampling alias while the astrometric `Orbital` solver recovers the true period, the astrometric solution is relegated to `nss_two_body_orbit_supp` and dropped from main-table selection pipelines. Here we identify Gaia DR4 914338240273555072 (`TIC 307792664`, `G = 12.90`, `d_ZP = 468.7 pc`) as a clean case of this failure mode.

## Methods

We extracted 71 AGIS-validated raw along-scan (`AL`) astrometric transits (`1,877.7 d`, `46.63` cycles) and 36 raw `RvsEpochParametersSingle` radial velocities (`35` `rv_validity_flag = True`) directly from ESA Gaia DR4 CDN77 shards, enforcing the exact `J2017.5` (`JD 2457936.875`) origin for `t_periastron` and `J2010.0` (`JD 2455197.5`) for epoch telemetry. We ran independent AL `chi2(P)` scans, RV Lomb-Scargle periodograms, 300-trial `K35` scan-angle leakage simulations, coupled joint AL+RV light-ratio profile likelihoods, empirical Pecaut & Mamajek (2022) 2D MS+MS astrometric mass-ratio function (AMRF) and 10-band SED tests, plus multi-archive variability checks using TESS Sector 47 (`TESS-SPOC`) and 2,258 clean 7.5-year IRSA ZTF epochs (`zg`, `zr`, `zi`).

## Results

1. **Mechanistic Refutation of Main-Table `SB1` (`P = 21.703 d`):** On the 71 raw AL transits (5-parameter null `chi2 = 3,701.5`), `P = 40.270 d` yields `chi2_AL = 71.06` (`RMS = 31.9 uas`, `max|z| = 2.65 sigma`, `K35` post-Kepler `11.94`, `p = 0.073` PASS), whereas the main-table `21.703 d` alias fails catastrophically at `chi2_AL = 2,059.35` (`Delta chi2_AL = +1,988.3`; `P/2 = 20.14 d` fails at `2,364.8`, `2P = 80.55 d` at `2,051.2`). Independently, `P = 40.2674 d` is the #1 global Lomb-Scargle peak across all 35 valid RVs (`FAP = 8.81e-8`, `K1 = 13.45 km/s`, `gamma = -35.85 km/s`) and all 36 raw RVs (`FAP = 8.15e-8`), beating `21.703 d` in every cut.
2. **Dark Companion Mass & Real-Mamajek AMRF Clearance:** Using Gaia DR4 `ap_xp` `mass_flame = 1.023 +/- 0.050 Msun` (`Teff = 5959 K`, `log g = 4.33`, `M_G0 = +4.392`) and exact astrometric invariant `C = (a0 / plx_zp) * (P/yr)^(-2/3) = 0.65229 +/- 0.01917 Msun^(1/3)` yields `M2 = 1.066 [1.013, 1.121] Msun` (`95% CI: [0.962, 1.176] Msun`) and `AMRF_obs = 0.6474 +/- 0.0190`. With self-consistent Pecaut & Mamajek (2022) photocenter dilution (`l = x/(1-x)`), `AMRF_obs` exceeds the maximum possible 2D MS+MS inner binary (`max_2D = 0.5908` at `[Fe/H] = -0.04` and `0.5799` at `gspspec_calib [Fe/H] = -0.32`) by **`+2.98 sigma` to `+3.55 sigma`** (`+2.71 sigma` at `mass_gspphot = 1.001 Msun`).
3. **Photometric & Spectroscopic Vetting:** Both 7.5-yr ZTF (`2,258` clean epochs; `zg` MAD `11.4 mmag`, `zr` MAD `13.1 mmag`, zero power at `40.27/20.14/21.70 d`) and TESS S47 (`MAD = 1.89 ppt`) are dead flat; zero Gaia neighbors lie within `15"`; zero `RvsEpochParametersDouble` SB2 epochs or X-ray detections exist (`vbroad = None` solely because `G_RVS = 12.215 > 12.0`).

## Discussion

Two honest caveats apply and are directly testable in 2027. First, because the orbit is nearly face-on (`i = 18.8 deg`), coupled AL+RV dynamical light-ratio constraints have minimal stand-alone power (`Delta chi2 = +1.96` even at `l = 1.0`), and an empirical Mamajek 10-band SED decisively excludes a single `1.1 Msun` MS companion (`Delta chi2 = +397`) but cannot independently distinguish a `0.55+0.55` K/M twin (`Delta chi2_resc = +0.8 to +1.2`) — meaning darkness rests on the `2.98-3.55 sigma` astrometric AMRF gap, while a compact `WD + M-dwarf` inner binary (`P_in <= 8.5 d`) remains allowed. Second, because `e = 0.032 +/- 0.054` is nearly circular, periastron epoch carries `+/- 5-10 d` phase uncertainty, whereas RV quadratures are locked to **`+/- 0.95 d`**: **`RV_max = 2027-02-04, Mar 16, Apr 25`** and **`RV_min = 2027-02-24, Apr 05, May 15`** (`2*K1 = 26.9 km/s`), enabling decisive high-resolution blue/UV spectroscopy (`R >= 30,000`, `G = 12.90`) to confirm the single-lined orbit and rule out any low-mass M-dwarf companion.
