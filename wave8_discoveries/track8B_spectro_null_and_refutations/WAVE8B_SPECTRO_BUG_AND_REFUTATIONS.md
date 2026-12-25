---
id: gaia-dr4-spectro-bh-null-and-refutations
name: "Gaia DR4 1.29M-Orbit Spectroscopic BH Audit: Empirical Validation of RvsTwoBodyOrbit CHT Aliasing & Five Raw-Epoch Astrometric/Eclipse Refutations"
short_description: "1.29M DR4 RV orbits: selected-sample null; empirical CHT validation (176187 triple) + 5 raw-AL/eclipse kills"
claim: "A systematic audit of 1,286,295 spectroscopic orbit rows (1,041,779 unique stars) across five ESA Gaia DR4 tables blindly recovers 10/10 confirmed CL = 1 Gaia black holes carrying spectroscopic rows in those five tables (including BH1, BH8, BH16, and BH18 exclusively in RvsTwoBodyOrbit; note BH17 has an Astrometric-only row in nss_two_body_orbit and BH15 is flagged LPV), establishes a selected-sample null across all 930 eligible Tier-1 systems (f(M) >= 2.5 Msun) and 1,029/3,512 enriched Tier-2 systems (2,483 Tier-2 systems omitted from enrichment, including 2,188 with NSS astrometry), and presents two methodological results verified by raw Gaia DR4 epochs. First, we provide direct raw-RV empirical validation of the compact hierarchical triple (CHT) RvsTwoBodyOrbit (LIA) aliasing mode previously documented by DPAC (Bashi et al. 2026, arXiv:2612.02782; Gaia DR4 PVP, arXiv:2612.04293), where outer astrometric periods (235-2,767 d) absorb inner-binary RV motion (2.6-5.2 d) and yield amplitude ratios R_k = K_LIA/K_astro = 5.64-13.32 (far outside Bashi et al.'s 0.833-1.2 dark cut). For 1761873173406177792, fitting an inner Keplerian (P_in = 3.464381 d, K_in = 53.52 km/s) jointly with the final NSS outer astrometric orbit (P_out = 2,678.2 d) directly detects the outer recoil at K_out = 4.62 km/s (vs astrometric 5.10 km/s), improving chi2 from 58.19 to 11.62 (exact catalog RvsTwoBodyOrbit chi2 = 27,965.8). For 4098266319366970496 (18 RVs, catalog chi2 = 704.6), three short-period aliases (5.2158, 5.1502, 4.6635 d; chi2 = 60.3-62.3) remain degenerate. Second, we present five refutations of high-f(M) giant impostors: three via raw EpochAstrometry photocenter dilution (5547862999184659584: l_dyn = +0.370, 8.5 sigma ZP / 3.6 sigma ZP=0; 2028355656277126784: l_dyn = +0.441, 6.2 sigma* ZP / 4.8 sigma* ZP=0; 3101343215267885056: l_dyn = +0.219, 10.0 sigma AL / 12.7 sigma _supp) and two via conjunction secondary eclipses in raw EpochPhotometry (5335816203220025216: +70 mmag total eclipse at u = 269.4 deg plus a 6.12 mmag opposite-conjunction dip predicting an early-January 2027 eclipse window; 514726752123834240: +33.4 -> +56.0 mmag ingress at u = 268.5 deg)."
claim_type: refutation
kind: compact-object-refutation
uat:
  - Spectroscopic binary stars
  - Eclipsing binary stars
  - Stellar mass black holes
moving: false
discoverer: "River Tamoor Baig (@AlchemistChaos)"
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
  - label: Sweep & scope
    value: "1,286,295 orbits (1,041,779 stars); 930/930 Tier-1 & 1,029/3,512 Tier-2"
    dim: "10/10 CL=1 BHs in 5-table sweep recovered (BH17 absent from 5-table RV; BH15 flagged LPV); 2,483 Tier-2 systems omitted from enrichment"
  - label: CHT LIA validation
    value: "Empirical validation of DPAC CHT mode (R_k = 5.6-13.3)"
    dim: "1761873173406177792: P_in = 3.464381 d + NSS outer K_out = 4.62 km/s (chi2 58.19 -> 11.62); 409826: 3 aliases 5.216/5.150/4.663 d"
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
  repo: "https://github.com/AlchemistChaos/gaia-dr4-dark-companions/tree/v1.3.1"
  data_inputs: "Public ESA Gaia DR4 (rvs_two_body_orbit, nss_two_body_orbit, nss_two_body_orbit_supp, nss_masses, nss_masses_supp, nss_multiple_orbits, EpochAstrometryGoldenSample, RvsEpochParametersSingle, RvsEpochParametersDouble, EpochPhotometry, ap_rvs, ap_xp, spurious_signal), APOGEE DR17, TESS, ZTF, 2MASS, AllWISE."
credit:
  observed_by: "ESA Gaia (DPAC); APOGEE; TESS; ZTF"
  measured_by: "River Tamoor Baig (with Google Antigravity)"
  found_by: "Full 1.29M-row spectroscopic BH sweep, RvsTwoBodyOrbit triple-aliasing diagnosis, raw EpochAstrometry photocenter kills, and raw EpochPhotometry conjunction-eclipse discoveries by River Tamoor Baig."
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

Searching 1.29 million spectroscopic binary orbits in Gaia DR4 recovers all 10 confirmed Gaia black holes carrying RV orbits in those five tables, with zero unscooped black holes surviving raw-epoch vetting across all 930 eligible Tier-1 systems and the 1,029 enriched Tier-2 systems (noting 2,483 additional eligible Tier-2 systems were not enriched). We empirically validate the compact-hierarchical-triple `RvsTwoBodyOrbit` aliasing failure mode documented by DPAC (Bashi et al. 2026; Gaia DR4 PVP) — directly detecting the outer astrometric-orbit recoil in `1761873173406177792` — and refute five giant-star BH impostors using raw Gaia astrometry and conjunction secondary eclipses in raw Gaia DR4 epoch photometry.

## Introduction

Astrophysical searches relying solely on Gaia's astrometric `nss_two_body_orbit` table can miss distant (`d > 2 kpc`) or edge-on black-hole binaries whose astrometric wobble falls below the `Orbital` trigger threshold. Conversely, purely spectroscopic searches over `rvs_two_body_orbit` and `nss_two_body_orbit` (`SB1`) face severe contamination from low-CCF cross-correlation noise, sparse-epoch blended `SB2`s, hierarchical triples, and luminous evolved companions that hide beneath giant-star optical SEDs. Here we report the verified null result, pipeline aliasing bug, and five mechanistic refutations from a complete 1.29M-row DR4 spectroscopic sweep and its independent hostile Red-Team audit.

## Methods

We swept all `1,286,295` spectroscopic orbit rows (`1,041,779` unique `int64` `source_id`s) across `rvs_two_body_orbit`, `nss_two_body_orbit`, `nss_two_body_orbit_supp`, `nss_multiple_orbits`, and `nss_multiple_orbits_supp`. For every surviving non-massive high-`f(M)` target (`f(M) >= 1.0 Msun`), we downloaded raw Gaia DR4 `EpochAstrometryGoldenSample`, `RvsEpochParametersSingle`, `RvsEpochParametersDouble`, and `EpochPhotometry` directly from ESA CDN77, and fit exact 12-parameter joint `AL + RV` Keplerian orbits with calibrated Gaia DR4 parallax zero-points (`plx_corr = plx_raw - tentative_parallax_bias`, plus `ZP = 0` sensitivity checks) and prior-free profile-likelihood scans over companion-to-primary G-band light ratio `l_G = F2/F1`.

## Results

1. **Selected-Sample Null & Benchmark Scope:** All 10 confirmed `CL = 1` Gaia BHs carrying spectroscopic rows in the 5-table sweep (`BH1, BH2, BH3, BH4, BH8, BH12, BH15, BH16, BH18, BH26`) were recovered — including four (`BH1, BH8, BH16, BH18`) present exclusively in `rvs_two_body_orbit`. Note that `BH17` carries its `AstroSpectroSB1` solution only in `bh_two_body_orbit` (having an `Orbital`-only row in `nss_two_body_orbit`), and `BH15` is flagged as an `LPV`. Using the strict `dtype=str` `int64` firewall (`23,495` exact IDs in `known_compact_objects.csv`, patching the earlier `float64` read bug that leaked GAMS Class-III target `5527637826381435776`), all `930 / 930` eligible Tier-1 systems and `1,029 / 3,512` eligible Tier-2 systems entered enrichment (`2,483` Tier-2 systems, including `2,188` with NSS astrometry, were omitted). Among the enriched sample, `0` unscooped BHs survive raw-epoch vetting.
2. **Empirical Validation of DPAC's Documented `RvsTwoBodyOrbit` CHT Aliasing & Triple Orbit Recovery:** As documented by DPAC (Bashi et al. 2026, `arXiv:2612.02782`, Sect. 4–6; Gaia DR4 PVP, `arXiv:2612.04293`, Sect. 4.3), LIA fixes orbital geometry to a preliminary outer astrometric orbit (`P_out`), causing inner-binary RV motion (`P_in = 2.6-5.2 d`) in compact hierarchical triples to inflate `K_LIA` and fabricate `f(M) = 2.6-15.7 Msun` fake BHs. Our four examples have `R_k = K_LIA / K_astro = 5.64, 13.32, 7.29, 12.50` — far outside Bashi et al.'s `0.833-1.2` dark-companion interval. Direct raw-RV modeling turns `1761873173406177792` into a genuine triple detection: fitting an inner Keplerian (`P_in = 3.464381 d, K_in = 53.52 km/s`) jointly with the final NSS outer astrometric orbit (`P_out = 2,678.2 d`) directly recovers the outer spectroscopic recoil at `K_out = 4.62 km/s` (matching astrometric `5.10 km/s`) and drops `chi2` from `58.19 -> 11.62` (exact catalog `RvsTwoBodyOrbit` `chi2 = 27,965.8`; 19-group leave-one-out retains `|K_out| = 3.70-4.96 km/s`). For `4098266319366970496` (18 RVs; exact catalog `chi2 = 704.6`), three short-period aliases (`5.215806 d`, `5.150206 d`, `4.663465 d`; `chi2 = 60.33, 61.57, 62.27`) remain degenerate with a `3.1x` spread in mass function.
3. **Three Raw-`EpochAstrometry` Photocenter Dilution Kills:** Even when optical 11-14 band SEDs appear cleanly dark, raw `AL + RV` fitting directly measures photocenter dilution `alpha = a0 / a1_dark < 1` (calibrated on `CL = 1` Gaia BH3/12/15/26 at `0.95-1.03`):
   - `5547862999184659584` (`P = 1,740.8 d, f(M) = 1.65 Msun, M2_min = 3.40-4.82 Msun`): `89` raw AL transits (`Delta chi2_AL = +2,178`, `rchi2_AL = 0.86`) measure `a0 = 0.501` vs `a1_dark = 0.860 mas` (`alpha = 0.583, l_dyn = +0.370`), killing a dark BH at **`8.50 sigma`** (`3.59 sigma` at `ZP = 0`).
   - `2028355656277126784` (`2M19551294+2757461`, `P = 1,116.9 d, f(M) = 1.28 Msun`, APOGEE `[C/N] = -0.231`): `113` AL transits measure `a0 = 0.606` vs `1.097 mas` (`alpha = 0.548, l_dyn = +0.441`), killing dark at **`6.16 sigma*`** (`4.84 sigma*` at `ZP = 0`, jitter-calibrated).
   - `3101343215267885056` (`TYC 4822-440-1`): `nss_two_body_orbit_supp` kills dark at **`12.74 sigma`** (`fluxratio = 0.226`), independently reproduced from `103` raw AL transits at **`10.0 sigma`** (`alpha = 0.701, l_dyn = +0.219`).
4. **Two Conjunction-Exact Secondary-Eclipse Kills in Raw DR4 `EpochPhotometry`:** Missed by TESS/ZTF temporal gaps, raw 5.1-yr Gaia DR4 `EpochPhotometry` (`55` visits each, `54/55` flat) exposes smoking-gun secondary occultations dead on superior conjunction (`u = nu + omega_1 = 270 deg`):
   - `5335816203220025216` (`P = 1,831.9 d, f(M) = 1.17 Msun`): **`> 150 sigma` flat-bottomed total secondary eclipse** across 3 consecutive pristine transits over 6.0 hours (`+69.7, +70.2, +69.3 mmag`, `F/eF = 1,883-2,630`, `mp=False, bl=False`) at **`u = 269.4 deg`** (`l_G(ecl) = 0.0663`), independently confirmed by raw AL `l_dyn = +0.101` (`3.21 sigma`) — a textbook `zeta Aurigae`-type eclipsing giant binary.
   - `514726752123834240` (`P = 1,550.9 d, f(M) = 1.10 Msun, 67 RVs`, 4 flat TESS sectors): **`> 55 sigma` periastron secondary eclipse ingress** (`+33.4 -> +56.0 mmag` in `1.77 hr`, `F/eF = 1,814`) at **`u = 268.5 deg`** (`l_G(ecl) >= 0.0529`), matching `nss_masses` `fluxratio = 0.051` and raw AL `l_dyn = +0.086` (`2.10 sigma`).

## Discussion

These five refutations demonstrate two mandatory safeguards for all Gaia DR4 spectroscopic black-hole searches: (1) optical multi-band SEDs alone cannot exclude evolved companions or triples contributing `20-45%` G-band light around luminous giants — direct raw `EpochAstrometryGoldenSample` `AL + RV` photocenter fitting (`l_dyn`) is decisive even for `SB1`-only solutions with `RUWE ~ 2`; and (2) querying raw Gaia DR4 `EpochPhotometry` specifically around predicted superior conjunction (`u = 270 deg`) catches grazing and total `zeta Aurigae` eclipses that fall completely between TESS sectors and ZTF seasonal gaps.
