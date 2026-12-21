---
id: gaia-dr4-spectro-bh-null-and-refutations
name: "Gaia DR4 1.29M-Orbit Spectroscopic BH Audit: RvsTwoBodyOrbit Triple-Aliasing Bug & Five Raw-Epoch Astrometric/Eclipse Refutations"
short_description: "1.29M DR4 RV orbits: 0 new BHs; RvsTwoBody triple aliasing bug + 5 raw-AL/conjunction-eclipse impostor kills"
claim: "A systematic audit of all 1,286,295 spectroscopic orbit rows (1,041,779 unique stars) across five ESA Gaia DR4 tables blindly recovers 10/10 confirmed CL = 1 Gaia black holes with RV orbits (including BH1, BH8, BH16, and BH18 exclusively in RvsTwoBodyOrbit), establishes an honest null for unscooped spectroscopic BHs after raw-epoch vetting, and documents two high-impact methodological discoveries verified by an independent hostile Red-Team. First, we expose an RvsTwoBodyOrbit hierarchical-triple cross-period aliasing bug in which outer astrometric periods (235-2,767 d) are forced onto short-period inner binaries (2.6-5.2 d), fabricating f(M) = 2.6-15.7 Msun fake black holes directly refuted by raw RvsEpochParametersSingle (1761873173406177792: true P_in = 3.4645 d wins by Delta chi2 = -11,822.3; 4098266319366970496: true P_in = 5.1502 d wins by Delta chi2 = -565.9). Second, we present five textbook refutations of high-f(M) (1.10-1.65 Msun) giant BH impostors that pass optical SED checks: three killed by raw EpochAstrometryGoldenSample photocenter dilution (5547862999184659584: l_dyn = +0.370, 8.50 sigma ZP / 3.59 sigma ZP=0; 2028355656277126784: l_dyn = +0.441, 6.16 sigma* ZP / 4.84 sigma* ZP=0; 3101343215267885056: l_dyn = +0.219, 10.0 sigma raw AL matching nss_two_body_orbit_supp 12.74 sigma) and two killed by newly uncovered conjunction-exact secondary eclipses in raw Gaia DR4 EpochPhotometry missed by TESS/ZTF gaps (5335816203220025216: >150 sigma flat +70 mmag total eclipse across 3 transits at u = 269.4 deg, l_G = 0.0663; 514726752123834240: >55 sigma +33.4 -> +56.0 mmag ingress at periastron conjunction u = 268.5 deg, l_G >= 0.0529)."
claim_type: refutation
kind: compact-object-refutation
uat:
  - Spectroscopic binary stars
  - Eclipsing binary stars
  - Stellar mass black holes
moving: false
discoverer: "River Baig (@AlchemistChaos)"
discovered_date: "2026-12-21"
viewer: figure
images:
  cutout: null
  fov_arcsec: 60
  survey: auto
  figure: findings/assets/gaia-dr4-spectro-bh-null-and-refutations/figure.webp
  figure_caption: "Red-Team-verified forensic refutations across 1.29M Gaia DR4 spectroscopic orbits: (a, b) raw EpochAstrometryGoldenSample AL displacements vs dark-BH predictions proving severe photocenter dilution in 5547862999184659584 (8.5 sigma, l_dyn = +0.37) and 2028355656277126784 (6.2 sigma*, l_dyn = +0.44); (c) conjunction-exact secondary eclipses in raw DR4 EpochPhotometry killing 5335816203220025216 (>150 sigma total eclipse at u = 269.4 deg) and 514726752123834240 (>55 sigma periastron eclipse at u = 268.5 deg); (d) raw DR4 RV verification of the RvsTwoBodyOrbit cross-period aliasing bug on 1761873173406177792 (true inner P = 3.4645 d beats catalog 2,767 d by Delta chi2 = -11,822)."
coords: null
identifiers:
  - "Gaia DR4 5547862999184659584"
  - "Gaia DR4 2028355656277126784 (2MASS J19551294+2757461)"
  - "Gaia DR4 5335816203220025216"
  - "Gaia DR4 514726752123834240"
  - "Gaia DR4 3101343215267885056 (TYC 4822-440-1)"
  - "Gaia DR4 1761873173406177792"
  - "Gaia DR4 4098266319366970496"
summary_rows:
  - label: Sweep & benchmark
    value: "1,286,295 orbits (1,041,779 stars); 10/10 CL=1 BHs recovered"
    dim: "4 CL=1 BHs (BH1, BH8, BH16, BH18) appear only in RvsTwoBodyOrbit; 0 unscooped spectroscopic BHs survive raw-epoch vetting"
  - label: RvsTwoBody aliasing bug
    value: "Outer P_out forced on inner P_in -> fake f(M) = 2.6-15.7 Msun"
    dim: "1761873173406177792: P_in = 3.4645 d wins Delta chi2 = -11,822.3 vs 2,767 d; 4098266319366970496: P_in = 5.1502 d wins -565.9 vs 1,222 d"
  - label: Raw-AL photocenter kills
    value: "554786 (8.5s), 202835 (6.2s*), 310134 (10.0s AL / 12.7s _supp)"
    dim: "Raw EpochAstrometry reveals l_dyn = +0.370, +0.441, and +0.219 (matching ESA _supp 0.226) on optical-SED-clean luminous giant triples"
  - label: Conjunction eclipse kills
    value: "533581 (>150s, +70 mmag, u=269.4d) & 514726 (>55s, +56 mmag, u=268.5d)"
    dim: "54/55 Gaia DR4 visits flat; 1/55 visit eclipses dead on superior conjunction (l_G = 6.6% & >=5.3%, matching AL+RV l_dyn), missed by TESS/ZTF"
  - label: Low-CCF & SB2 kills
    value: "CCF < 0.15 noise cliff (fM up to 434.5) & vbroad-splitting SB2s"
    dim: "6649242903366012032 collapses 36.87 -> 0.02 Msun; sparse-epoch G/F dwarfs (e.g. 5971389616856324992) jump vbroad = 0 -> 238 km/s"
reproduce:
  command: null
  files: []
  repo: "https://github.com/AlchemistChaos/gaia-dr4-dark-companions/tree/v1.3.0"
  data_inputs: "Public ESA Gaia DR4 (rvs_two_body_orbit, nss_two_body_orbit, nss_two_body_orbit_supp, nss_masses, nss_masses_supp, nss_multiple_orbits, EpochAstrometryGoldenSample, RvsEpochParametersSingle, RvsEpochParametersDouble, EpochPhotometry, ap_rvs, ap_xp, spurious_signal), APOGEE DR17, TESS, ZTF, 2MASS, AllWISE."
credit:
  observed_by: "ESA Gaia (DPAC); APOGEE; TESS; ZTF"
  measured_by: "River Baig (with Google Antigravity)"
  found_by: "Full 1.29M-row spectroscopic BH sweep, RvsTwoBodyOrbit triple-aliasing diagnosis, raw EpochAstrometry photocenter kills, and raw EpochPhotometry conjunction-eclipse discoveries by River Baig."
data:
  survey: "Gaia DR4 + APOGEE + TESS + ZTF"
  release: "Gaia DR4 (Dec 2026)"
  usage_rules: "Public ESA Gaia DR4, SDSS/APOGEE, MAST TESS, and IRSA ZTF data."
known_check:
  date: "2026-12-21"
  sources:
    - "File-level grep of Nov-Dec 2026 Gaia DR4 Zenodo records (positive control 3409965993053229952 verified in 10.5281/zenodo.25110127)"
    - "Live tap.gams-triage.org (caught & excluded published GAMS Class-III target 5527637826381435776 / Shahaf et al. 2026 arXiv:2612.15890), skydex.org/llms.txt, macrogrants/skydex, arXiv Dec 2026"
    - "Live CfA Sesame, VizieR, and strict dtype=str local known_compact_objects.csv audit"
---

## Plain-language summary

Searching all 1.29 million spectroscopic binary orbits in Gaia DR4 blindly recovers 10/10 known Gaia black holes with radial-velocity orbits, but zero new unscooped black holes survive raw-epoch vetting. Along the way, we uncovered an `RvsTwoBodyOrbit` pipeline bug that fabricates fake 3-16 solar-mass black holes from hierarchical triples, and refuted five deceptive giant-star BH impostors using raw Gaia astrometry and two newly detected secondary eclipses caught right at orbital conjunction in Gaia DR4's raw epoch photometry.

## Introduction

Astrophysical searches relying solely on Gaia's astrometric `nss_two_body_orbit` table can miss distant (`d > 2 kpc`) or edge-on black-hole binaries whose astrometric wobble falls below the `Orbital` trigger threshold. Conversely, purely spectroscopic searches over `rvs_two_body_orbit` and `nss_two_body_orbit` (`SB1`) face severe contamination from low-CCF cross-correlation noise, sparse-epoch blended `SB2`s, hierarchical triples, and luminous evolved companions that hide beneath giant-star optical SEDs. Here we report the verified null result, pipeline aliasing bug, and five mechanistic refutations from a complete 1.29M-row DR4 spectroscopic sweep and its independent hostile Red-Team audit.

## Methods

We swept all `1,286,295` spectroscopic orbit rows (`1,041,779` unique `int64` `source_id`s) across `rvs_two_body_orbit`, `nss_two_body_orbit`, `nss_two_body_orbit_supp`, `nss_multiple_orbits`, and `nss_multiple_orbits_supp`. For every surviving non-massive high-`f(M)` target (`f(M) >= 1.0 Msun`), we downloaded raw Gaia DR4 `EpochAstrometryGoldenSample`, `RvsEpochParametersSingle`, `RvsEpochParametersDouble`, and `EpochPhotometry` directly from ESA CDN77, and fit exact 12-parameter joint `AL + RV` Keplerian orbits with calibrated Gaia DR4 parallax zero-points (`plx_corr = plx_raw - tentative_parallax_bias`, plus `ZP = 0` sensitivity checks) and prior-free profile-likelihood scans over companion-to-primary G-band light ratio `l_G = F2/F1`.

## Results

1. **10/10 Blind Benchmark Recovery & Honest Null:** All 10 confirmed `CL = 1` Gaia BHs carrying spectroscopic orbits (`BH1, BH2, BH3, BH4, BH8, BH12, BH15, BH16, BH18, BH26`) were blindly recovered — including four (`BH1, BH8, BH16, BH18`) present exclusively in `rvs_two_body_orbit`. After raw-epoch vetting, `0` unscooped spectroscopic BHs survive (noting we also caught and fixed a `float64` CSV-read bug that had temporarily leaked already-published GAMS Class-III target `5527637826381435776`, `Shahaf et al. 2026`, `arXiv:2612.15890`).
2. **`RvsTwoBodyOrbit` Hierarchical-Triple Cross-Period Aliasing Bug:** In hierarchical triples where an outer astrometric period `P_out` (`235-2,767 d`) is imposed on raw RVs actually modulated by a short-period inner binary (`P_in = 2.6-5.2 d`), `RvsTwoBodyOrbit` fabricates `f(M) = 2.6-15.7 Msun` fake BHs. Direct raw-RV refitting proves `1761873173406177792` collapses from `P = 2,766.9 d` (`f(M) = 2.64 Msun`, `rms = 26.8 km/s`) to `P_in = 3.4645 d` (`f(M) = 0.052 Msun`, `rms = 1.8 km/s`, `Delta chi2 = -11,822.3`), and `4098266319366970496` collapses from `1,221.6 d` (`f(M) = 13.91 Msun`) to `P_in = 5.1502 d` (`Delta chi2 = -565.9`, `vbroad <= 1,152 km/s`).
3. **Three Raw-`EpochAstrometry` Photocenter Dilution Kills:** Even when optical 11-14 band SEDs appear cleanly dark, raw `AL + RV` fitting directly measures photocenter dilution `alpha = a0 / a1_dark < 1` (calibrated on `CL = 1` Gaia BH3/12/15/26 at `0.95-1.03`):
   - `5547862999184659584` (`P = 1,740.8 d, f(M) = 1.65 Msun, M2_min = 3.40-4.82 Msun`): `89` raw AL transits (`Delta chi2_AL = +2,178`, `rchi2_AL = 0.86`) measure `a0 = 0.501` vs `a1_dark = 0.860 mas` (`alpha = 0.583, l_dyn = +0.370`), killing a dark BH at **`8.50 sigma`** (`3.59 sigma` at `ZP = 0`).
   - `2028355656277126784` (`2M19551294+2757461`, `P = 1,116.9 d, f(M) = 1.28 Msun`, APOGEE `[C/N] = -0.231`): `113` AL transits measure `a0 = 0.606` vs `1.097 mas` (`alpha = 0.548, l_dyn = +0.441`), killing dark at **`6.16 sigma*`** (`4.84 sigma*` at `ZP = 0`, jitter-calibrated).
   - `3101343215267885056` (`TYC 4822-440-1`): `nss_two_body_orbit_supp` kills dark at **`12.74 sigma`** (`fluxratio = 0.226`), independently reproduced from `103` raw AL transits at **`10.0 sigma`** (`alpha = 0.701, l_dyn = +0.219`).
4. **Two Conjunction-Exact Secondary-Eclipse Kills in Raw DR4 `EpochPhotometry`:** Missed by TESS/ZTF temporal gaps, raw 5.1-yr Gaia DR4 `EpochPhotometry` (`55` visits each, `54/55` flat) exposes smoking-gun secondary occultations dead on superior conjunction (`u = nu + omega_1 = 270 deg`):
   - `5335816203220025216` (`P = 1,831.9 d, f(M) = 1.17 Msun`): **`> 150 sigma` flat-bottomed total secondary eclipse** across 3 consecutive pristine transits over 6.0 hours (`+69.7, +70.2, +69.3 mmag`, `F/eF = 1,883-2,630`, `mp=False, bl=False`) at **`u = 269.4 deg`** (`l_G(ecl) = 0.0663`), independently confirmed by raw AL `l_dyn = +0.101` (`3.21 sigma`) — a textbook `zeta Aurigae`-type eclipsing giant binary.
   - `514726752123834240` (`P = 1,550.9 d, f(M) = 1.10 Msun, 67 RVs`, 4 flat TESS sectors): **`> 55 sigma` periastron secondary eclipse ingress** (`+33.4 -> +56.0 mmag` in `1.77 hr`, `F/eF = 1,814`) at **`u = 268.5 deg`** (`l_G(ecl) >= 0.0529`), matching `nss_masses` `fluxratio = 0.051` and raw AL `l_dyn = +0.086` (`2.10 sigma`).

## Discussion

These five refutations demonstrate two mandatory safeguards for all Gaia DR4 spectroscopic black-hole searches: (1) optical multi-band SEDs alone cannot exclude evolved companions or triples contributing `20-45%` G-band light around luminous giants — direct raw `EpochAstrometryGoldenSample` `AL + RV` photocenter fitting (`l_dyn`) is decisive even for `SB1`-only solutions with `RUWE ~ 2`; and (2) querying raw Gaia DR4 `EpochPhotometry` specifically around predicted superior conjunction (`u = 270 deg`) catches grazing and total `zeta Aurigae` eclipses that fall completely between TESS sectors and ZTF seasonal gaps.
