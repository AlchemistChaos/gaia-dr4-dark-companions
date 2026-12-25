---
id: gaia-dr4-acceleration-bh3-scale-null-audit
name: "All-Sky Gaia DR4 NssAccelerationAstro & NssNonLinearSpectro Audit: >5 Msun BH3-Scale Null & Prior-Free 2027 Watchlist"
short_description: "3.45M DR4 acceleration/non-linear rows audited: 0 confirmed >5 Msun BHs; 2 unscooped 2027-2028 RV follow-up targets"
claim: "A systematic all-sky audit of all 3,365,947 rows in Gaia DR4 NssAccelerationAstro, 6,888 rows in NssAccelerationAstroSupp, and 79,653 rows in NssNonLinearSpectro — combining a file-level Zenodo/arXiv/Skydex/GAMS firewall, raw EpochAstrometryGoldenSample AL + RvsEpochParametersSingle joint fits, prior-free profile-likelihood lower mass bounds, K35 scan-angle tests, and real-color UV/optical SEDs — yields an honest null result for unambiguous >5 Msun BH3-scale dormant black holes. Every extreme acceleration candidate resolves into comoving visual pairs, eccentric periastron ordinary stars, active hierarchical triples, UV/blue-excess luminous binaries, or an already-disclosed Zenodo target (3409965993053229952 in 10.5281/zenodo.25110127), leaving two unscooped, unconfirmed 2027-2028 spectroscopic follow-up targets (3263540627968122368 and 1349343072157497984) with exact prior-free 2-sigma/3-sigma lower mass bounds."
claim_type: archival audit
kind: compact-object-null-audit
uat:
  - Stellar mass black holes
  - Astrometric binary stars
  - Catalogs
moving: false
discoverer: "River Tamoor Baig (@AlchemistChaos)"
discovered_date: "2026-12-20"
viewer: figure
images:
  cutout: null
  fov_arcsec: 60
  survey: auto
  figure: findings/assets/gaia-dr4-acceleration-bh3-scale-null-audit/figure.webp
  figure_caption: "All-sky Gaia DR4 acceleration & non-linear spectroscopy BH audit: (a) deterministic cull funnel across 3,452,488 rows (3,365,947 NssAccelerationAstro + 6,888 _Supp + 79,653 NssNonLinearSpectro) yielding 0 confirmed >5 Msun BH3-scale black holes and 2 unconfirmed 2027-2028 follow-up targets; (b) Red-Team prior-free profile-likelihood Delta chi2(M2) curves for 3263540627968122368 (2 sigma >= 1.15-1.26 Msun) and 1349343072157497984 (2 sigma >= 1.48-1.68 Msun), illustrating why open-orbit MCMC medians alone cannot confirm mass-gap dark remnants."
coords: null
identifiers:
  - "ESA Gaia DR4 NssAccelerationAstro / NssAccelerationAstroSupp / NssNonLinearSpectro (>5 Msun BH Null)"
  - "Gaia DR4 3263540627968122368 (TIC 301562532, TYC 4716-874-1)"
  - "Gaia DR4 1349343072157497984 (TIC 193576480, TYC 3100-1113-1)"
summary_rows:
  - label: Archive scope audited
    value: "3,452,488 rows (3.37M Accel + 6.9k _Supp + 79.7k NonLinSpec)"
    dim: "85 high-acceleration/RV shortlist -> 36 firewall/visual-pair kills -> 12 raw-epoch MCMC & prior-free profile vetted"
  - label: Headline >5 Msun BH verdict
    value: "0 confirmed >5 Msun BH3-scale black holes (honest null)"
    dim: "All extreme-acceleration targets collapsed into visual pairs, eccentric periastron stars, active triples, or UV-excess twins"
  - label: Raw-epoch & Red-Team kills
    value: "10 impostors killed (incl. 5541065715218509952 & 244733803536590336)"
    dim: "554106...: -0.98 mag SMSS u excess + 2.86 arcsec nss_multiplicity; 244733...: -0.48 mag SDSS u matched by 1.2+1.2 twin + K35 fail (p=0.033)"
  - label: Unconfirmed watchlist #1
    value: "3263540627968122368: MAP 1.69 Msun, prior-free 2s >= 1.15-1.26 Msun"
    dim: "Single-MS dead (GALEX FUV > 22.2, 2916 s), K35 p=0.973, 476 flat ZTF epochs, 2015 LAMOST LRS; 1.15-1.35 WD & metal-poor 0.70-0.75 twin remain allowed"
  - label: Unconfirmed watchlist #2
    value: "1349343072157497984: MAP 2.15 Msun, prior-free 2s >= 1.48-1.68 Msun"
    dim: "0 nbrs <15 arcsec, K35 p=0.960, 4,389 flat ZTF epochs; face-on i=32.8 deg lets 1.0-1.2 twin beat dark dynamically (Delta chi2 < 0) & match -0.24 mag SDSS u"
reproduce:
  command: null
  files: []
  repo: "https://github.com/AlchemistChaos/gaia-dr4-dark-companions/tree/v1.2.0"
  data_inputs: "Public ESA Gaia DR4 (nss_acceleration_astro, nss_acceleration_astro_supp, nss_non_linear_spectro, EpochAstrometryGoldenSample, RvsEpochParametersSingle, ap_rvs, ap_xp, nss_multiplicity), GALEX MIS, SDSS DR16, SkyMapper DR4, LAMOST DR7, IRSA ZTF, TESS."
credit:
  observed_by: "ESA Gaia (DPAC); GALEX; SDSS; SkyMapper; LAMOST; ZTF; TESS"
  measured_by: "River Tamoor Baig (with Google Antigravity)"
  found_by: "All-sky 3.45M-row acceleration BH null audit, raw-epoch prior-free profile-likelihood analysis, and hostile Red-Team verification by River Tamoor Baig."
data:
  survey: "Gaia DR4 + GALEX + SDSS + SkyMapper + ZTF + TESS"
  release: "Gaia DR4 (Dec 2026)"
  usage_rules: "Public ESA Gaia DR4 and multi-survey archival data."
known_check:
  date: "2026-12-20"
  sources:
    - "File-level grep of 132 attached files across 81 Gaia/DR4 Zenodo records (caught positive control 3409965993053229952 in 10.5281/zenodo.25110127; 0 hits on watchlist)"
    - "Full-text e-print tarball grep of 7 Dec 2026 Gaia DR4 arXiv papers (135 files; 0 hits)"
    - "Live GAMS DR4 TAP (18 tables), Skydex upstream/main, llms.txt, OURANOS v8.1, CfA Sesame, VizieR (0 hits)"
---

## Plain-language summary

We swept all 3.45 million accelerating and non-linearly varying stars in Gaia DR4 looking for long-period (>5-year) dormant black holes like Gaia BH3 that missed the main orbital catalog. After ruthless raw-epoch, UV/optical, and prior-free profile-likelihood vetting, zero unambiguous >5-solar-mass black holes survived — demonstrating how open-orbit priors and luminous inner twins mimic mass-gap companions, while isolating two unscooped targets for 2027-2028 spectroscopic follow-up.

## Introduction

Because Gaia DR4 spans 5.5 years (`2014.6-2020.0`), dormant black holes with orbital periods `P ~ 7-25 yr` (similar to or longer than Gaia BH3 at `11.6 yr`) frequently fail closed-orbit `nss_two_body_orbit` fits and instead appear in `nss_acceleration_astro` (`3,365,947` rows), `nss_acceleration_astro_supp` (`6,888` rows), or `nss_non_linear_spectro` (`79,653` rows). We performed an all-sky search across all three tables combined with independent hostile Red-Team auditing.

## Methods

From `3,452,488` catalog rows, kinematic and acceleration cuts yielded `85` high-priority candidates. After removing `36` prior-disclosure and visual-pair matches (including positive control `3409965993053229952`, quarantined via `10.5281/zenodo.25110127`), we downloaded raw `EpochAstrometryGoldenSample` AL transits and `RvsEpochParametersSingle` velocities for the top `12` systems. Critically, in addition to joint AL+RV MCMC, we executed **continuation-seeded, prior-free profile-likelihood scans** over fixed `P` and `M_2` (both dark `l = 0` and physical `l >= 0`), exact `K35` scan-angle leakage tests, calibrated `ap_rvs` mass checks, multi-year IRSA ZTF / TESS light curves, and real-color metallicity-dependent SED + joint AL+RV twin MS+MS fits.

## Results

1. **Clean `> 5 Msun` BH3-Scale Null:** Zero unambiguous `> 5 Msun` BHs survived. Eight systems self-killed on raw epochs (including eccentric periastron ordinary stars such as `4481935090777391360`, active triples such as `4019649245103429888`, and luminous giant `1688224242443721600` with `99.0%` twin compatibility). Two further finalists were killed during hostile Red-Team auditing: `5541065715218509952` (a `1.0-1.1 Msun` twin beats a dark companion dynamically at `Delta chi2 = -0.26`, live SkyMapper shows a `-0.98 mag` `u`-band excess across all three apertures, and ESA TAP places it in `nss_multiplicity` with a `2.86"` neighbor and `31%` deblended RVS transits) and `244733803536590336` (unsaturated `SDSS u = 14.153` shows a `-0.41 to -0.65 mag` blue excess matched to `0.00 mag` by a `1.2+1.2 Msun` twin at `0.8 sigma`, alongside a failed `K35` test at `p = 0.033`).
2. **Two Unscooped, Unconfirmed 2027-2028 Follow-Up Targets (Strictly Downgraded from Discovery Claims):**
   - **`3263540627968122368` (`TIC 301562532`, `TYC 4716-874-1`, `RA = 54.9842°, Dec = -0.2817°`, `G = 11.88`, `[M/H] = -0.55`, `[alpha/Fe] = +0.18`):** `93/94` AL + `44` DR4 RVs + 2015-01-30 LAMOST DR7 LRS (`ObsID 307911001`), `K35 p = 0.973`, `476` flat ZTF epochs, flat TESS S31, and deep `2,916 s` GALEX MIS `FUV > 22.2 AB` decisively kill any single MS star (`Delta chi2_dyn = +34 to +143`). However, open-orbit phase-space volume inflated the MCMC median (`2.06 Msun`) above the prior-free dark MAP (`1.693 Msun`, `P = 8.96 yr`), and exact prior-free profile floors drop below Chandrasekhar (`2 sigma >= 1.255 / 3 sigma >= 1.106 Msun` at `M1 = 1.00`; `1.145 / 1.005 Msun` at halo `M1 = 0.82`), allowing both a `1.15-1.35 Msun` WD and a coeval metal-poor `0.70+0.70` to `0.75+0.75 Msun` twin (`Delta chi2_dyn = +1.19 to +2.43`, `FUV >= 26.1`).
   - **`1349343072157497984` (`TIC 193576480`, `TYC 3100-1113-1`, `RA = 265.6451°, Dec = +44.1710°`, `G = 11.65`):** `0` neighbors `< 15"`, `K35 p = 0.960`, `4,389` flat ZTF epochs, and higher prior-free dark floors (`2 sigma >= 1.681 / 3 sigma >= 1.540 Msun` at `M1 = 1.35`; `1.476 / 1.349` at StarHorse `1.02`), yet low inclination (`i = 32.8 deg`) allows a `1.0-1.2 Msun` twin to beat a dark remnant dynamically (`Delta chi2_dyn = -0.31 to -0.90`) while matching its `-0.24 mag` `SDSS u` excess.

## Discussion

This audit demonstrates two methodological rules essential for Gaia DR4 partial-arc (`P > 5.5 yr`) BH searches: (i) always publish prior-free profile-likelihood `2 sigma / 3 sigma` lower mass bounds alongside MCMC posteriors, and (ii) test fixed-`l_twin` joint AL+RV fits with real metallicity-dependent colors rather than Planck blackbodies. A single 2027-2028 high-resolution blue spectrum (`R >= 30,000`) plus RV epoch on `3263540627968122368` and `1349343072157497984` will cleanly separate compact remnants from inner MS+MS binaries.
