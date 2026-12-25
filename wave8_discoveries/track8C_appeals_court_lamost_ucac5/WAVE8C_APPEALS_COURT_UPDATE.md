---
id: gaia-dr4-appeals-court-326354-kill-4720-wall
name: "Multi-Decade LAMOST DR12 & UCAC5 Forensic Audit: Reassessment of 326354 & 604378 Mass-Gap/NS Hypotheses and Reinforcement of 472003196296355712"
short_description: "2021 LAMOST DR12 disfavors 326354 mass-gap BH; 1999 UCAC5 disfavors high-mass 604378 tail; 472003 strong heavy-NS candidate"
claim: "Incorporating post-DR4 LAMOST DR12 spectroscopy, locally bias-calibrated 14-26 yr Tycho-2 and UCAC5 proper-motion baselines (calibrated on 26-197 nearby single Gaia DR4 stars per field), exact linear parallax profiling (design column p_AL + o, adjusted observation y + b*o — repairing the earlier 3-step fixed-point approximation in v1.3.0), official alpha-enhanced MIST v2.5 / MIST v1.2 tracks, and raw Gaia DR4 EpochPhotometry delivers updated multi-decade rulings on five previously shortlisted Gaia DR4 compact-remnant candidates. First, a previously missed post-DR4 LAMOST DR12 spectrum of Gaia DR4 3263540627968122368 (TYC 4716-874-1; ObsID 939310148, 2021-11-09, SNR_i = 258, plate-calibrated RV = +172.1 +/- 2.1 km/s, verified via raw 1D Ca II IRT CCF r = 0.915) catches periastron +21.8 km/s off the old M2 = 2.06 Msun curve, collapsing P to 7.76 yr and strongly disfavoring a >= 2.0 Msun mass-gap BH (M2 = 1.36 [3s: 1.03-1.88] Msun at M1 = 0.85, Delta chi2(2.0) = 12.52; M2 = 1.46 [3s: 1.11-2.003 tight / 2.027 conservative] Msun at M1 = 1.00, Delta chi2(2.0) = 8.92 — withdrawing v1.3.0's universal > 3 sigma exclusion claim; both-LAMOST dark MCMC P(>2.0) = 0.3-0.4%). Second, 17.9-yr bias-calibrated 1999.56 UCAC5 astrometry on Gaia DR4 6043787441022451840 strongly disfavors the high-mass tail (M2 = 1.110 [3s: 0.922-1.357] Msun at fixed M1 = 1.038; upper 3s rises to 1.390 Msun profiling M1 = 1.038 +/- 0.08 and 1.410 Msun with 10% UCAC5 uncertainty inflation; M2 = 1.20 Msun costs only Delta chi2 = 1.44 — withdrawing v1.3.0's universal > 3 sigma NS kill since a low-mass NS remains physically allowed). Third, Gaia DR4 472003196296355712 survives exact linear parallax refitting (P = 2,533 d, i = 88.7 deg, M2 = 1.893 [3s: 1.730-2.079] Msun at M1 = 1.50 Msun; UCAC5 external check chi2_ext = 0.54 shifts M2 by only -0.0018 Msun) with a steep dynamical darkness wall against bright twins (Delta chi2 = +7.53 at l = 4%, +41.94 at 12%; self-consistent 0.934+0.934 Msun twin gives l_G = 2.81%, Delta chi2 = +4.92), while retaining the important caveat that a 1.20 Msun cool WD + 0.689 Msun dwarf (l_G = 0.24%, Delta chi2 = +0.29) or double WD remains dynamically unconstrained. Gaia DR4 5835855674761586304 exhibits six converging triple red flags including a scan-detrended 13.355 d Gaia photometric signal (FAP = 2.0e-6)."
claim_type: refutation
kind: compact-object-refutation
uat:
  - Neutron stars
  - Astrometric binary stars
  - Spectroscopic binary stars
moving: false
discoverer: "River Tamoor Baig (@AlchemistChaos)"
discovered_date: "2026-12-21"
viewer: figure
images:
  cutout: null
  fov_arcsec: 60
  survey: auto
  figure: findings/assets/gaia-dr4-appeals-court-326354-kill-4720-wall/figure.webp
  figure_caption: "Multi-decade LAMOST DR12 & Tycho-2/UCAC5 forensic kill of the mass-gap BH hypothesis for Gaia DR4 3263540627968122368 (TYC 4716-874-1): (a) post-DR4 2021-11-09 LAMOST DR12 spectrum (ObsID 939310148, SNR_i = 258, RV = +172.1 +/- 2.1 km/s) misses the old M2 = 2.06 Msun curve by +21.8 km/s and collapses the orbit to P = 7.74 yr; (b) prior-free profile-likelihood collapse ruling out M2 >= 2.0 Msun at > 3 sigma across all plausible M1; (c) 26-yr Tycho-2 + 17.5-yr calibrated UCAC5 + DR2->DR3->DR4 proper-motion loop; (d) raw 1D LAMOST DR12 Ca II IRT spectral verification (r = 0.915)."
coords: null
identifiers:
  - "Gaia DR4 3263540627968122368 (TYC 4716-874-1, TIC 301562532)"
  - "Gaia DR4 6043787441022451840 (TIC 67604637)"
  - "Gaia DR4 472003196296355712 (2MASS J04253116+6036061)"
  - "Gaia DR4 5835855674761586304 (TIC 83268868)"
  - "Gaia DR4 1349343072157497984 (TYC 3100-1113-1)"
summary_rows:
  - label: 3263540627968122368 downgraded
    value: "2021 LAMOST (+172.1 km/s) strongly disfavors >=2.0 Msun BH"
    dim: "Exact linear plx (both LAMOST): M2 = 1.36 [3s hi 1.88] (M1=0.85) / 1.46 [3s hi 2.003-2.027, dchi2(2.0)=8.92] (M1=1.00); universal >3s kill withdrawn"
  - label: 6043787441022451840 revised
    value: "1999.56 UCAC5 disfavors high-mass tail; low-mass NS open"
    dim: "M2 = 1.110 [3s hi 1.357 fixed M1 / 1.390 prof M1 / 1.410 +10% UCAC5]; M2=1.20 costs dchi2=1.44; universal >3s NS kill withdrawn"
  - label: 472003196296355712 survives
    value: "Exact linear plx: P=2,533 d, M2 = 1.893 [3s: 1.730-2.079]"
    dim: "Steep darkness wall: dchi2 = +7.53 (4%), +41.94 (12%); caveat: 1.20 WD + 0.69 dwarf (0.24% light) costs only dchi2 = +0.29"
  - label: 5835855674761586304 downgraded
    value: "6 converging triple red flags; UCAC5 prefers l = +3% (Delta chi2 = -2.5)"
    dim: "Scan-detrended 13.355 d Gaia phot signal (FAP=2.0e-6), conflicting 3.99 d DR4 SB1, live GAMS (no_m1), 3.52 arcsec G=13.65 neighbor"
  - label: 1349343072157497984 held
    value: "Tycho-2+UCAC5+2013 LAMOST give M2 = 1.94-2.17, but i = 33.6 deg"
    dim: "l = +6% beats dark (Delta chi2 = -0.29) and MIST 1.10+1.10 twin matches exact -0.24 mag SDSS u excess; requires 1 blue spectrum + HST/WFC3 UVIS space-UV photometry (Swift re-entered 2026-11-04)"
reproduce:
  command: null
  files: []
  repo: "https://github.com/AlchemistChaos/gaia-dr4-dark-companions/tree/v1.3.1"
  data_inputs: "Public ESA Gaia DR4 (EpochAstrometryGoldenSample, RvsEpochParametersSingle, EpochPhotometry, nss_two_body_orbit, nss_acceleration_astro), LAMOST DR7/DR10/DR12 raw 1D FITS, Tycho-2, UCAC5, Gaia DR1/DR2/DR3, TESS QLP S12/S39/S65, MIST v2.5 / v1.2."
credit:
  observed_by: "ESA Gaia (DPAC); LAMOST; Tycho-2; UCAC5; TESS"
  measured_by: "River Tamoor Baig (with Google Antigravity)"
  found_by: "Multi-decade LAMOST DR12 raw-spectrum cross-correlation, locally bias-calibrated Tycho-2/UCAC5 orbital anchoring, MIST v2.5 twin audit, and Gaia DR4 EpochPhotometry forensics by River Tamoor Baig."
data:
  survey: "Gaia DR4 + LAMOST DR12 + Tycho-2 + UCAC5 + TESS"
  release: "Gaia DR4 (Dec 2026)"
  usage_rules: "Public ESA Gaia DR4, LAMOST DR12, VizieR Tycho-2/UCAC5, and MAST TESS data."
known_check:
  date: "2026-12-21"
  sources:
    - "Follow-up multi-decade refinement of our own Wave 1/6/7 Gaia DR4 candidate shortlist (Zenodo Concept DOI 10.5281/zenodo.25403307)"
    - "Live LAMOST DR12 raw 1D spectra, live tap.gams-triage.org (confirming 472003196296355712 status='m1_outside_limits' and 5835855674761586304 status='no_m1'), CfA Sesame, VizieR"
---

> **Historical Record Notice (`v1.5.2`):** The Neil Gehrels *Swift* Observatory ended science operations on 2026-10-23 and re-entered Earth's atmosphere on 2026-11-04. Future space-UV follow-up notes refer to *HST*/WFC3 UVIS rather than *Swift*/UVOT.

## Plain-language summary

When a Gaia DR4 binary orbit is longer than Gaia's 5.5-year baseline, mass estimates can inflate toward the black-hole mass gap. Pulling previously unused 2021 LAMOST DR12 spectra and 14-26 year Tycho-2/UCAC5 proper motions — analyzed with exact linear parallax profiling (`v1.3.1`) — strongly disfavors massive BH/high-mass interpretations for `3263540627968122368` and `6043787441022451840` (while withdrawing `v1.3.0`'s overstated universal `> 3 sigma` kills), flags `5835855674761586304` as a likely 3.4%-light triple, and leaves `472003196296355712` (`M2 = 1.893 [3s: 1.730-2.079] Msun`) as our strongest massive unseen companion / heavy-NS candidate (with the caveat that a `1.20 WD + 0.69 dwarf` or double WD remains dynamically viable).

## Introduction

Partial-arc Gaia DR4 acceleration and long-period orbital solutions (`P > 5.5 yr`) exhibit strong period-mass-eccentricity degeneracies that can only be broken by extending the time baseline beyond Gaia's 2014.6-2020.0 window. Here we apply an independent multi-decade "Appeals Court" combining live post-DR4 LAMOST DR12 raw 1D spectroscopy and locally bias-calibrated 14-26 yr `Tycho-2` (`1991.5`) + `UCAC5` (`1998.4-2003.7`) + `DR2/DR3/DR4` trajectories to five previously flagged Gaia DR4 candidates (`3263540627968122368`, `6043787441022451840`, `472003196296355712`, `5835855674761586304`, and `1349343072157497984`).

## Methods

For every target, we calibrated external astrometric frames (`Tycho-2 -> DR4` and `UCAC5 -> DR4`) locally on `26-197` quiet single Gaia DR4 stars per field, calibrated LAMOST DR12 radial velocity zero-points plate- and spectrograph-by-spectrograph (`spid`) against `32-91` single Gaia DR4 RV stars, verified raw 1D LAMOST `Ca II` IRT spectra via direct cross-correlation, ran bug-free periodic-`phi_p` / physical-`l >= 0` prior-free profile-likelihood scans and converged `60,000`-sample MCMC chains, evaluated official alpha-enhanced MIST v2.5 and MIST v1.2 twin models against real Gaia+GALEX control stars, and analyzed raw Gaia DR4 `EpochPhotometry` and TESS QLP light curves.

## Results

1. **`3263540627968122368` (`TYC 4716-874-1`) — `>= 2.0 Msun` Mass-Gap BH Strongly Disfavored (Universal `> 3 sigma` Claim Withdrawn in `v1.3.1`):** Live LAMOST DR12 contains a previously missed post-DR4 high-SNR spectrum (`ObsID 939310148`, `2021-11-09`, `SNR_i = 258`, `spid = 10` calibrated `RV = +172.1 +/- 2.1 km/s`, verified via direct 1D `Ca II` IRT CCF `r = 0.915`), catching periastron `+27 km/s` above DR4's 2020 floor and `+21.8 km/s` off the old `M2 = 2.06 Msun` orbit. With exact linear parallax profiling and BOTH LAMOST epochs (`2015 + 2021`), `P` collapses to `7.76 yr` (`e = 0.50, i = 63.3 deg, chi2_ext = 2.70`) and `M2` drops to `1.359 [3s: 1.031-1.882] Msun` (`M1 = 0.85` halo floor, `Delta chi2(2.0) = 12.52`) or `1.460 [3s: 1.114-2.003 tight / 2.027 conservative] Msun` (`M1 = 1.00`, `Delta chi2(2.0) = 8.92`; both-LAMOST MCMC `P(>2.0) = 0.3-0.4%`), where an O-Ne WD, canonical NS, or official MIST v2.5 `0.65+0.65` to `0.70+0.70 Msun` metal-poor twin hides cleanly.
2. **`6043787441022451840` (`TIC 67604637`) — High-Mass Tail Disfavored; Low-Mass NS Still Physically Allowed (`v1.3.1` Revision):** Bias-calibrated 17.9-yr `1999.56 UCAC5` astrometry (`+/- 0.79 mas/yr`) strongly disfavors the long-period high-mass tail, shifting `P = 3,075 d` and `M2 = 1.110 [3s: 0.922-1.357] Msun` at fixed `M1 = 1.038 Msun` (dark MCMC `P(>1.4) = 0.06%`, free-`l` MCMC `P(>1.4) = 6.0%`). However, profiling over primary-mass uncertainty (`M1 = 1.038 +/- 0.08`) moves the upper `Delta chi2 = 9` crossing to `1.390 Msun`, and an illustrative `+10%` inflation of UCAC5 uncertainties moves it to `1.410 Msun`, while a `1.20 Msun` companion costs only `Delta chi2 = 1.44`. Thus high companion masses are disfavored (favoring an O-Ne WD or MIST `0.55+0.55` M0V twin at `l_G = 3.82%`), but a low-mass neutron star cannot be excluded universally at `> 3 sigma`.
3. **`472003196296355712` (`2M04253116+6036061`, `RA = 66.379889, Dec = +60.601716`) — Strong Massive Unseen Companion / Heavy-NS Candidate:** Survives exact linear parallax refitting at `P = 2,533 d (6.935 yr), i = 88.7 deg`, `M2 = 1.893 [3s: 1.730-2.079] Msun` (`M1 = 1.50`, spanning `1.740-2.037 Msun` for `M1 = 1.25-1.75`). External 13.8-yr `UCAC5` (`chi2_ext = 0.54`, shifting dark `M2` by only `-0.0018 Msun`), coherent `DR2->DR3->DR4` proper motions, LAMOST DR12 MRS, and live GAMS DR4 untriaged status (`m1_outside_limits`) serve as consistency checks. It retains a steep dynamical darkness wall against bright twins (`Delta chi2(l) = +3.03` at `2%`, `+7.53` at `4%`, `+13.60` at `6%`, `+41.94` at `12%`; self-consistent MIST `0.934+0.934` twin gives `l_G = 2.81%`, `Delta chi2 = +4.92`), with the explicit caveat that a `1.20 Msun` cool WD + `0.689 Msun` dwarf (`l_G = 0.24%`, `Delta chi2 = +0.29`) or double WD remains dynamically unconstrained.
4. **`5835855674761586304` & `1349343072157497984` — Held as Follow-Up Only:** `5835855674761586304` (true DR4 `RA = 238.254382, Dec = -57.446029`) triggers six triple red flags (`3.523 arcsec` `G = 13.65` neighbor, live GAMS `no_m1`, conflicting `3.9945 d` DR4 SB1 beating the `656 d` RV fit, `UCAC5` making `l = +3%` beat dark by `Delta chi2 = -2.53`, and a scan-detrended `13.355 d` `2.0 mmag` Gaia DR4 photometric signal at `FAP = 2.0e-6` too fast for a `10.9 R_sun, vbroad = 4.0 km/s` giant). `1349343072157497984` retains `M2 = 1.94-2.17 Msun` (`P(>2.0) = 79.3%`), but its `i = 33.6 deg` inclination allows a MIST `1.10+1.10` twin (`l_G = 8.1%`) to beat dark dynamically (`Delta chi2 = -0.18`) while matching its `-0.24 mag` SDSS `u` excess.

## Discussion

This audit underscores the power of archival post-DR4 spectroscopy (`LAMOST DR12`) and pre-Gaia astrometric anchors (`Tycho-2`, `UCAC5`) for falsifying inflated partial-arc orbits before committing telescope time — while elevating `472003196296355712` as Priority #1 for immediate optical `R >= 40,000` spectroscopy during its Dec 2026-Jan 2027 opposition.
