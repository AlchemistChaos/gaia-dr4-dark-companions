---
id: gaia-dr4-vari-compact-companion-three-refutations
name: "Gaia DR4 VariCompactCompanion (N = 6,224) Audit: Bessel Flux-Fix Collapse, Honest Null, & Three Ironclad Refutations"
short_description: "58.7% of DR4 VariCompactCompanion are NSS EBs; 0 new BH/NS survive; 3 top false positives refuted via RVs/TESS"
claim: "Auditing all 6,224 rows of ESA Gaia DR4's vari_compact_companion table reveals that 58.7% (3,652) are already cataloged NSS EclipsingBinaries, all 25 VCC x SB1 matches already reside in known_compact_objects.csv, correcting the magnitude-to-flux ellipsoidal bias via exact Bessel 2*I1/I0 cuts q_3sigma > 1.0 candidates by -59.8% (366 -> 147), and zero unpublished ellipsoidal BH/NS/WD discoveries survive vetting. We present three ironclad multi-archive refutations of non-EB VariCompactCompanion candidates: 4056463535868914304 (4XMM X-ray RS CVn with 152 deg TESS S39/91/92 spot phase flips and RV failure at rchi2 = 14.2), 4090625190283788160 (DR4 RVs fail P_VCC = 47.08 d at rchi2 = 46.2; true P_RV = 5.459 d, TESS 11.8-14.4 d), and 1270141233816466176 (UV CrB, G = 6.91, sole period-matched VCC x Orbital: 68/68 RVs give M2_min = 0.38 Msun, TESS S78 collapses 32x, Swift 2SXPS X-ray, vbroad = 36.8 km/s)."
claim_type: refutation
kind: compact-object-refutation
uat:
  - Ellipsoidal variable stars
  - RS Canum Venaticorum variable stars
  - Compact objects
moving: false
discoverer: "River Tamoor Baig (@AlchemistChaos)"
discovered_date: "2026-12-20"
viewer: figure
images:
  cutout: null
  fov_arcsec: 60
  survey: auto
  figure: findings/assets/gaia-dr4-vari-compact-companion-three-refutations/figure.webp
  figure_caption: "Forensic audit of Gaia DR4 vari_compact_companion (N = 6,224): (a) population breakdown showing 58.7% NSS EBs, -59.8% Bessel 2*I1/I0 flux-fix drop (366 -> 147), and 0 unpublished ellipsoidal BH/NS discoveries; (b) 4056463535868914304 refuted via 152 deg TESS S39/91/92 spot flips, 4XMM X-rays, and RV failure; (c) 4090625190283788160 refuted as DR4 RVs fail P_VCC = 47.08 d (rchi2 = 46.2; true P_RV = 5.46 d); (d) 1270141233816466176 (UV CrB, G = 6.91) refuted via 32x TESS S78 amplitude collapse, Swift 2SXPS X-rays, and 68/68 RVs locking M2_min = 0.38 Msun."
coords: null
identifiers:
  - "Gaia DR4 4056463535868914304 (OGLE-BLG-ELL-007730, TIC 129073741)"
  - "Gaia DR4 4090625190283788160 (TIC 244510012)"
  - "Gaia DR4 1270141233816466176 (UV CrB, TIC 282851301)"
summary_rows:
  - label: Population audit (N = 6,224)
    value: "58.7% NSS EBs; Bessel 2*I1/I0 drops q3s > 1 by -59.8% (366 -> 147)"
    dim: "All 25 VCC x SB1 are already in known_compact_objects.csv; 0 unpublished ellipsoidal BH/NS/WD discoveries survive"
  - label: Refuted 4056463535868914304
    value: "4XMM X-ray RS CVn; TESS S39/91/92 152 deg spot phase flip"
    dim: "4XMM J175030.1-294232 (4.38e-14); +/-200 ppt swings, Delta(BP-RP) = 98 mmag, RVs fail P_VCC = 24.57 d (rchi2 = 14.2, FAP = 1.0)"
  - label: Refuted 4090625190283788160
    value: "DR4 RVs fail P_VCC = 47.08 d (rchi2 = 46.16, FAP = 1.0)"
    dim: "True RV period P_RV = 5.459 d (FAP = 7.2e-6); TESS S91/92 dominated by 11.8-14.4 d drifting spots; vbroad = 39.4 km/s"
  - label: Refuted 1270141233816466176
    value: "UV CrB (G = 6.91): 68/68 RVs -> M2_min = 0.38 Msun; 32x TESS drop"
    dim: "Sole period-matched VCC x Orbital (P = 18.66 d); Gaia EP 74.9 ppt -> TESS S78 2.30 ppt; Swift 2SXPS X-ray (0.038 cts/s); vbroad = 36.8 km/s"
  - label: Controls preserved
    value: "6438289399868305664 & 4262419694582401920 NOT falsely refuted"
    dim: "4-sector TESS + 56 RVs verify 6438289399868305664; 1,647-epoch 7.5-yr ZTF confirms clean A2 = 83 ppt (phi2 = +178.2 deg) on 4262419694582401920"
reproduce:
  command: null
  files: []
  repo: "https://github.com/AlchemistChaos/gaia-dr4-dark-companions/tree/v1.2.0"
  data_inputs: "Public ESA Gaia DR4 (vari_compact_companion, nss_two_body_orbit, EpochPhotometry, RvsEpochParametersSingle, all_source_rvs), MAST TESS (S39, S78, S91, S92), IRSA ZTF, 4XMM-DR14, Swift 2SXPS, VSX."
credit:
  observed_by: "ESA Gaia (DPAC); TESS; ZTF; XMM-Newton; Swift"
  measured_by: "River Tamoor Baig (with Google Antigravity)"
  found_by: "Full 6,224-row VariCompactCompanion Bessel flux audit, multi-archive RV/TESS/X-ray refutations, and ZTF false-refutation control check by River Tamoor Baig."
data:
  survey: "Gaia DR4 + TESS + ZTF + XMM/Swift"
  release: "Gaia DR4 (Dec 2026)"
  usage_rules: "Public ESA Gaia DR4, MAST TESS, IRSA ZTF, and HEASARC/VizieR X-ray catalogs."
known_check:
  date: "2026-12-20"
  sources:
    - "File-level grep of 896 attached files across 373 Nov-Dec 2026 Gaia DR4 Zenodo records"
    - "Live GAMS DR4 TAP, Skydex upstream/main (noting 4090625190283788160 appears only in an unvetted null-control table in gaia-dr4-5931796001411431808-stripped-giant-dark-companion), OURANOS v8.1"
    - "Live VizieR (VSX, 4XMM, 2SXPS, APOGEE, ASAS-SN), CfA Sesame, known_compact_objects.csv"
---

## Plain-language summary

We audited all 6,224 ellipsoidal compact-companion candidates in ESA Gaia DR4's `vari_compact_companion` table and found zero new unpublished black holes, neutron stars, or white dwarfs. More than half are already known eclipsing binaries, exact magnitude-to-flux conversion cuts extreme mass-ratio candidates by 60%, and three prominent non-eclipsing candidates are definitively refuted as spotted, X-ray-active stars or misidentified periods.

## Introduction

Gaia DR4's `vari_compact_companion` table (`6,224` rows) flags candidate ellipsoidal variables whose photometric `A2` harmonic amplitudes imply high companion mass ratios (`q_3sigma`). Because starspots on rotating active giants (RS CVn stars) can mimic double-peaked ellipsoidal curves over sparse Gaia sampling, raw `RvsEpochParametersSingle` velocities, multi-sector TESS photometry, and X-ray catalogs are essential to separate true compact companions from spotted impostors.

## Methods

We cross-matched all `6,224` rows against `nss_two_body_orbit` (`5.90M`), `nss_two_body_orbit_supp` (`37.6k`), `rvs_two_body_orbit` (`639k`), `known_compact_objects.csv` (`23,495`), live GAMS DR4, and Skydex/Zenodo. We applied the exact magnitude-to-flux Bessel correction `A_2,flux = 2 * I_1(c * a_2) / I_0(c * a_2)` (`c = 0.4 * ln 10`) to remove the positive bias in large-amplitude magnitude harmonics, verified that `vari_compact_companion.t0_g` uses `J2010.0` (`JD 2455197.5`), and audited all top non-eclipsing survivors using raw DR4 RVs, TESS (`QLP`/`TESS-SPOC`), IRSA ZTF, and X-ray archives (`4XMM`, `2SXPS`, `eRASS1`).

## Results

Across the full catalog, `3,652 / 6,224` (`58.7%`) are already classified as NSS `EclipsingBinary`, `0` appear in `nss_two_body_orbit_supp`, all `25` `VCC x SB1` overlaps are already in `known_compact_objects.csv`, and exact Bessel flux conversion drops `q_3sigma > 1.0` from `366` to `147` (`-59.8%`). Three top non-EB false positives are refuted conclusively:
1. **`4056463535868914304` (`OGLE-BLG-ELL-007730`, `RA = 267.6258°, Dec = -29.7094°`, `G = 14.74`):** Counterpart to X-ray source `4XMM J175030.1-294232` (`4.38e-14 erg/cm^2/s`), exhibits `+/- 200 ppt` non-repeatable spot swings across TESS S39/S91/S92 (`phi_2 = -164 deg -> +44 deg -> -172 deg`, `152 deg` jump), `Delta(BP-RP) = 98 mmag`, `nss_multiplicity = 23`, and DR4 RVs fail `P_VCC = 24.57 d` (`rchi2 = 14.2`, `FAP = 1.0`).
2. **`4090625190283788160` (`TIC 244510012`, `RA = 274.3782°, Dec = -22.0449°`, `G = 13.05`):** Unlisted in VSX; `16/23` valid DR4 RVs span `103 km/s` and fail `P_VCC = 47.078 d` at `rchi2 = 46.16` (`FAP = 1.0`), revealing a true RV period `P_RV = 5.459 d` (`FAP = 7.2e-6`), while TESS S91/S92 show drifting `11.8-14.4 d` spots and `vbroad = 39.4 km/s`.
3. **`1270141233816466176` (`UV CrB`, `TIC 282851301`, `RA = 230.6056°, Dec = +25.6241°`, `G = 6.91`):** Sole period-matched `VCC x Orbital` match (`P = 18.660 d`). `68/68` DR4 RVs lock `P = 18.660 d` to `+0.3 deg` (`FAP = 6.3e-68`, `K1 = 21.93 km/s`, `f(M) = 0.0204 Msun -> M2_min = 0.38 Msun`, `0.43 Msun` at `i = 116 deg`, refuting Gaia's `e = 0.404` `Orbital` fit at `rchi2 = 541`), TESS S78 (`TESS-SPOC`) collapses `32x` (`2.30 ppt` vs `74.9 ppt` Gaia EP), `Swift 2SXPS J152225.2+253727` detects X-rays (`0.0381 cts/s`), and DR4 measures rapid rotation `vbroad = 36.76 +/- 0.19 km/s`.

## Discussion

Two controls validate our methodology against over-refutation: known compact-object candidate `6438289399868305664` passes 4-sector TESS pure-`A2` phase-locking (`-179.8 deg` to `+171.7 deg`) and 56 RVs (`f(M) = 0.6405 Msun`), and Pawlak et al. (2026) #3 (`4262419694582401920`) is **explicitly NOT refuted** after 1,647-epoch 7.5-yr IRSA ZTF photometry confirmed a clean, phase-locked `A2 = 81.5-83.1 ppt` (`phi_2 = +178.2 deg`) signal masked by Earthshine in TESS Sector 54. Separately, `#3` bright non-EB VCC row `3795442709482393344` (`ASAS J114259-0041.5`) is confirmed as a known W UMa contact binary (`APOGEE Vsini = 76-90 km/s`, `VSX = EW`).
