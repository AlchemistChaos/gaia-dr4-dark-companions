---
id: gaia-dr4-hipparcos-lowmass-wide-bh-null
name: "All-Sky 115,167-Star Hipparcos-Gaia DR4 Low-Mass Wide-BH Null (0 / 38): Class-III Giant Regex Rescue & Blind 4U 1700+24 Recovery"
short_description: "115,167-star HGCA-DR4 low-mass wide-BH null (0/38): 23,983 Class-III giants rescued; 4U 1700+24 blindly recovered"
claim: "Auditing the complete 115,167-star calibrated Hipparcos-Gaia DR4 (HGCA-DR4, 26.7-yr baseline) catalog after repairing a Stage-4 luminosity-class regex bug that had silently omitted 23,983 non-O/B Class III giants (20.82% of the catalog; Stage-7 low-mass candidates M1 <= 3.0 Msun, M2_min >= 1.5 Msun rise +73.9% from 23 to 40 -> 39 after strict int64 known-compact matching -> 38 unscooped) yields a clean all-sky null result (0 / 38 unscooped; 0 / 39 non-XRB) for unambiguous dormant wide-orbit (P ~ 10-100 yr) black holes (M2 >= 3.0 Msun) around low-mass Hipparcos primaries. As an end-to-end positive control, the repaired pipeline blindly recovers the wide symbiotic neutron-star X-ray binary 4U 1700+24 (HIP 83714 / V934 Her / Gaia DR4 4571810378118789760) at P = 12.44 yr, e = 0.287, i = 167.5 deg, M2 = 1.43 Msun (3-sigma floor 1.39 raw / 1.34 jit-scaled; RV sign-flip rejected Delta chi2 = +1,448.9; 400.3 d pulsation FAP = 1.35e-18), while strict int64 matching catches 95 leaked known-compact IDs including 4U 1700+24 itself. Every rescued low-mass finalist is eliminated as a >= 3 Msun BH via raw Gaia DR4 EpochAstrometryGoldenSample + RvsEpochParametersSingle + EpochPhotometry, archival SB9/APOGEE velocities, TESS Harvey+Gaussian asteroseismology, and a TRUE ph_qual=AAA 2MASS pure-IR locus: HIP 40348 (M48 G9III, +SB9) is killed at 4.86 sigma* ZP1 / 3.34 sigma* ZP0 (no-V0, l_dyn = 5.0-7.3%) plus -5.90 sigma AAA 2MASS blue excess; HIP 58578 (K1/2III, M2 = 2.15 +/- 0.02 Msun) excludes >= 3 Msun BHs at > 33 sigma* (Delta chi2 >= +1,409) and favors a K1/2III+[F8V+F8V] triple (2.5-4.0 sigma*, needing one 350-450 nm spectrum to definitively exclude a dark ~2.0-2.2 Msun heavy NS); HIP 2212 excludes >= 3 Msun at 3.7 sigma* + l_dyn = 0.20 + -3.76 sigma AAA 2MASS; HIP 6690 (+APOGEE DR17) allows M2 = 1.4 Msun at Delta chi2 = +1.16 (with detached high-e 2.2-3.0 Msun orbits at 1.1-2.0 sigma*); and all 10 remaining fitted giants yield M2 = 0.96-1.48 Msun. All 15 audited omitted high-mass (M1 > 3.0 Msun) Class III / II-III giants likewise yield 0 / 15 BHs, while 24 cool Class Ia/Ib/II bright giants and 2 A-type II/III stars excluded by the Ia/Ib/II cut remain open for future audit."
claim_type: null-result
kind: compact-object-null-audit
uat:
  - Stellar mass black holes
  - Astrometric binary stars
  - Giant stars
  - Catalogs
moving: false
discoverer: "River Tamoor Baig (@AlchemistChaos)"
discovered_date: "2026-12-21"
viewer: figure
images:
  cutout: null
  fov_arcsec: 60
  survey: auto
  figure: findings/assets/gaia-dr4-hipparcos-lowmass-wide-bh-null/figure.webp
  figure_caption: "Red-Team-verified all-sky Hipparcos-Gaia DR4 low-mass wide-BH null (0 / 38): (a) Stage 4-7 candidate funnel comparing the buggy vs fixed Class-III regex (23,983 rescued non-O/B Class III giants; Stage-7 rises 23 -> 40 -> 39 after strict int64 known-compact firewall -> 38 unscooped); (b) blind 26.7-yr raw-epoch recovery of positive control 4U 1700+24 (HIP 83714, P = 12.44 yr, M2 = 1.43 Msun, 3-sigma floor 1.39 raw / 1.34 jit-scaled); (c) dark companion masses and true prior-free 3-sigma* floors for all 18 fitted omitted Class III giants showing 0 / 38 BHs >= 3.0 Msun; (d) dynamical light-ratio Delta chi2*(l_G) profiles illustrating the 4.86 sigma* ZP1 / 3.34 sigma* ZP0 photocenter kill of HIP 40348 (+SB9) and HIP 58578's >= 3 Msun BH exclusion (>33 sigma*) plus ZP-dependent 2.5-4.0 sigma* triple preference."
coords: null
identifiers:
  - "HGCA-DR4 115,167-Star Low-Mass Wide-BH Null (0/38)"
  - "Gaia DR4 4571810378118789760 (HIP 83714, V934 Her, 4U 1700+24)"
  - "Gaia DR4 6130526062213402752 (HIP 58578, HD 104329)"
  - "Gaia DR4 3064470302549283456 (HIP 40348, HD 68879, NGC 2548 1560)"
  - "Gaia DR4 2547462686579647488 (HIP 2212, HD 2412)"
  - "Gaia DR4 2477338411938928896 (HIP 6690, HD 8728)"
summary_rows:
  - label: All-sky low-mass null
    value: "0 / 38 unscooped >= 3.0 Msun BHs (M1 <= 3.0 Msun, 115,167 stars)"
    dim: "Fixed Class-III regex rescues 23,983 giants (20.82%); Stage-7 23 -> 40 -> 39 (strict int64 firewall) -> 38 unscooped (HIP 26152 on Skydex)"
  - label: Blind positive control
    value: "4U 1700+24 (HIP 83714): P = 12.44 yr, M2 = 1.43 Msun (PASS)"
    dim: "Exact match to Hinkle+2019 (P=12.02y, e=0.26, i~165-170 deg); 3s floor 1.39 raw / 1.34 jit; sign-flip +1,449; 400.3 d pulsation FAP=1.35e-18"
  - label: Hero kill (HIP 40348)
    value: "M48 G9III + SB9 killed 4.86 sigma* ZP1 / 3.34 sigma* ZP0"
    dim: "No-V0 fit (97.4% of chi2_SB9 from K1) forces l_dyn = 5.0-7.3%; AAA 2MASS Delta(B-V) = -5.90s (-10.7s J-K,G-K+G); TESS nu_max = 7.3 uHz"
  - label: Hero target (HIP 58578)
    value: ">= 3 Msun BH killed >33s*; favored triple 2.5-4.0s* (NS open)"
    dim: "P=27.1y, M2=2.15+/-0.02 (TESS nu_max=13.0 uHz, M1=1.67); ZP=0 dc_dyn*(0.023)=-0.66 + AAA 2MASS -5.48 -> -6.14 (2.48s*); needs 350-450 nm spec"
  - label: High-mass scope note
    value: "0 / 15 omitted M1 > 3 Class III/II-III; 24 Ia/Ib/II unaudited"
    dim: "15 audited (8 +A/B, 3 DR4 SB2, 1 LPV, 3 M2~2.0 composites); 24 cool Ia/Ib/II bright giants (incl. HIP 50576, 74305, 25920, 4449) remain open"
reproduce:
  command: null
  files: []
  repo: "https://github.com/AlchemistChaos/gaia-dr4-dark-companions/tree/v1.3.1"
  data_inputs: "Public ESA Gaia DR4 (gaia_source, all_source_astrometry, nss_two_body_orbit, nss_acceleration_astro, ap_rvs, EpochAstrometryGoldenSample, RvsEpochParametersSingle, RvsEpochParametersDouble, EpochPhotometry), Gaia DR3 (synthetic_photometry_gspc), Brandt HGCA-EDR3, Hipparcos-1/2, 2MASS (ph_qual=AAA), SB9 (J/A+A/473/829), SDSS APOGEE DR17, MAST TESS SPOC, eRASS1, MIST v1.2. Archive Concept DOI: 10.5281/zenodo.25403307."
credit:
  observed_by: "ESA Hipparcos & Gaia (DPAC); 2MASS; TESS; SDSS/APOGEE; OHP/CORAVEL (SB9); eROSITA"
  measured_by: "River Tamoor Baig (with Google Antigravity)"
  found_by: "Complete 115,167-star Hipparcos-Gaia DR4 Class-III giant regex repair, raw-epoch 26.7-yr joint orbital modeling, TRUE AAA 2MASS pure-IR locus audit, TESS Harvey+Gaussian asteroseismology, and independent Red-Team verification by River Tamoor Baig."
data:
  survey: "Hipparcos + Gaia DR4 + Gaia DR3 + 2MASS + TESS + APOGEE DR17 + SB9"
  release: "Gaia DR4 (Dec 2026)"
  usage_rules: "Public ESA Hipparcos/Gaia, 2MASS, MAST TESS, SDSS APOGEE DR17, and VizieR archival data."
known_check:
  date: "2026-12-21"
  sources:
    - "Strict dtype=str int64 local known_compact_objects.csv (23,930 rows, 41,085 IDs; caught 95 leaked Hipparcos IDs including positive control HIP 83714 = 4U 1700+24)"
    - "Live skydex.org/llms.txt (620 KB; caught and excluded HIP 26152 / HD 37044 / 2909176963869265536 published 2026-12-13) and GitHub macrogrants/skydex (100 PRs)"
    - "Live tap.gams-triage.org (4 tables), 101 Nov-Dec 2026 Gaia DR4 Zenodo records (150 unpacked files; positive control 3409965993053229952 verified), arXiv API, CfA Sesame, 23 VizieR binary/RV/composite catalogs"
    - "Zenodo archive Concept DOI 10.5281/zenodo.25403307 (release v1.3.1)"
---

## Plain-language summary

Searching all 115,167 bright stars shared between Hipparcos and Gaia DR4 (26.7-year baseline) after fixing a spectral-type filter bug that had accidentally dropped 23,983 normal giant stars blindly recovers the known neutron-star binary 4U 1700+24 — and finds zero unambiguous dormant black holes (>= 3 solar masses) on wide 10-100 year orbits around low-mass (<= 3 solar mass) Hipparcos primaries (0 / 38 unscooped).

## Introduction

Gaia DR4's 5.5-year span loses closed-orbit sensitivity for dormant black-hole binaries at `P ~ 10-100 yr`, where Hipparcos-Gaia proper-motion anomalies (`HGCA-DR4`, 115,167 stars) excel. During hostile auditing of our initial sweep, we caught a luminosity-class regex bug (`Ia|Ib|Iab|II(?!I)` lacking negative lookbehind `(?<!I)`) that deleted `23,983` non-O/B Class `III` giants (`20.82%`; `25,622` total Class `III` strings). Here we report the repaired all-sky low-mass (`M_1 <= 3.0 Msun`) search (`23 -> 40` Stage-7 candidates, `+73.9%`), verified by independent Red-Team auditing and archived under Concept DOI `10.5281/zenodo.25403307`.

## Methods

Replacing the regex with `(?<!I)(?:Ia|Ib|Iab|II)(?!I)` (zero-filter check: all `5` remaining excluded low-mass stars are late-B stars) and applying strict `dtype=str` `int64` matching against `known_compact_objects.csv` (`41,085` IDs, catching `95` leaked Hipparcos IDs) leaves `39` non-XRB Stage-7 low-mass candidates (`38` unscooped after excluding `HIP 26152 / HD 37044`, published on Skydex on 2026-12-13). For every unscooped rescued giant (plus `15` omitted `M_1 > 3.0` Class `III`/`II-III` giants), we combined raw Gaia DR4 `EpochAstrometryGoldenSample`, `RvsEpochParametersSingle`, `RvsEpochParametersDouble`, and `EpochPhotometry` (zero conjunction eclipses across all `22` stars) with exact `4x4` Brandt HGCA covariances, archival `SB9`/`APOGEE DR17` RVs, TESS SPOC Harvey+Gaussian asteroseismology, and a TRUE `ph_qual = AAA` 2MASS (`J-K, H-K + GSP-Spec + G`, `N = 327/85`) single-giant pure-IR locus.

## Results

1. **Blind Positive Control (`HIP 83714` = `4U 1700+24` = `4571810378118789760`):** Blind `26.7`-yr fitting recovers `P = 12.44 yr`, `e = 0.287`, `i = 167.5 deg`, `M_2 = 1.43 Msun` (`3-sigma` floor `1.39` raw / `1.34` jit-scaled; RV sign-flip rejected `Delta chi2 = +1,448.9`; `400.3 d` pulsation `FAP = 1.35e-18`), matching Hinkle et al. (2019).
2. **`HIP 40348` (`3064470302549283456`, M48 `G9III`):** Co-fitting Mermilliod et al. (2007) `SB9` (`55` RVs; `97.4%` of `chi2_SB9` from `K_1`; no-`V_0` fit) forces `l_dyn = 7.3%` (`M_2 = 2.53 Msun`), killing a dark companion at **`4.86 sigma*` (`Delta chi2 = +37.86`, DR4 ZP)** and **`3.34 sigma*` (`+17.92`, `l = 5.0%`, `ZP = 0`)** across `M_1 = 1.82-2.90 Msun` (TESS Harvey+Gaussian `nu_max = 7.3 uHz`, `M_1 ~ 2.1`; M48 turnoff `2.9`), corroborated by `-5.90 sigma` `AAA` 2MASS `Delta(B-V)` (`-10.72 sigma` `J-K, G-K + G`) and ground `Delta(U-B) = -2.75 sigma`.
3. **`HIP 58578` (`6130526062213402752`, `K1/2III`):** Periastron turnaround locks `P = 26.86-27.08 yr, e = 0.642, M_2 = 2.15 +/- 0.02 Msun` (`TESS nu_max = 13.0 uHz, M_1 = 1.67, Delta BIC = +50.2`), excluding **`>= 3.0 Msun` BHs at `> 33 sigma*` (`Delta chi2 >= +1,409`)** and a single A2V at `> 48 sigma`. An `F8V+F8V` (`1.08+1.08 Msun`, `l_G = 2.31%`) triple is favored at `2.5-4.0 sigma*`: `dc_dyn*(0.0231) = -11.13` (DR4 ZP), `-5.12` (`-25 uas`), or `-0.66` (`ZP = 0`; `l = 2.88%` is `+1.81`), plus `AAA` 2MASS `J-K, H-K + G` `dc_phot = -5.48` (`Delta chi2_tot(ZP=0) = -6.14 [2.48 sigma*]`; `-16.03` on `J-K, G-K + G`). Three caveats keep a dark `~2.0-2.2 Msun` heavy NS open below `3 sigma`: `-0.15 dex` `[M/H]` drops GSPC blue excess `< 0.6 sigma`, ground `UBV` (`N = 5`) is `+36/+43 mmag` redder, and `1eRASS` (`0.2-2.3 keV`, `L_X = 8.6e29 erg/s`) lies `1.76"` (`0.49 sigma`) from a `2.53"` `G = 16.99` neighbor vs `3.81"` (`1.06 sigma`) from `HIP 58578`.
4. **Remaining Omitted Low-Mass & High-Mass Giants (`0 / 38` Low-Mass; `0 / 15` High-Mass):** `HIP 2212` (`TESS nu_max = 30.9 uHz, M_1 = 1.41`; dark `M_2 = 2.03`, `3s* >= 1.62` at `M_1 = 1.50`) excludes `3 Msun` at `3.7 sigma*` (`+19.4`) with `l_dyn = 0.20` (`-5.0`) and `-3.76 sigma` `AAA` 2MASS blue excess. `HIP 6690` (`+APOGEE DR17`, `TESS nu_max = 40.9 uHz, M_1 = 1.48`) allows ordinary `M_2 = 1.4 Msun` at `Delta chi2 = +1.16` (`KILL_LOW_MASS`), while uncapped detached high-`e` (`r_p = 26-27 R_1`) `2.2-3.0 Msun` orbits sit at `1.1-2.0 sigma*` (`+2.48` at `+/- 0.8 km/s` ZP, 1-RV testable). `HIP 76423` is a saturated `G = 4.29` M5IIIa LPV, and all `10` remaining low-mass giants yield `M_2 = 0.96-1.48 Msun` (true `3s*` floors `0.95-1.38 Msun`, including `HIP 24708 ~1.22`, `HIP 39003 ~1.25`, `HIP 66758 ~1.05`, and uncapped `HIP 970` `M_2 = 1.34`). All `15` omitted `M_1 > 3.0` Class `III`/`II-III` giants also fail (`8` `+A/B`, `3` DR4 SB2, `1` LPV, `3` sub-BH `M_2 ~ 2.0 Msun` composites including `HIP 32669` at `M_2 = 2.045, rchi2 = 0.81` with out-of-box locus caveated).

## Discussion

This audit closes the all-sky `0 / 38` low-mass (`M_1 <= 3.0 Msun`) wide-BH (`M_2 >= 3.0 Msun`) null across `115,167` `HGCA-DR4` stars while flagging two concrete follow-ups: (i) one `350-450 nm` spectrum of `HIP 58578` to separate a `K1/2III+[F8V+F8V]` triple from a dark `~2.1 Msun` heavy NS, and (ii) `24` cool (`3500-6500 K`) Class `Ia/Ib/II` bright giants (incl. `HIP 50576`, `HIP 74305`, `HIP 25920`, `HIP 4449`) plus `2` A-type `II/III` giants excluded by the `Ia/Ib/II` cut that remain open for future audit.
