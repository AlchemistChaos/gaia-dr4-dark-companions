---
parent: gaia-dr4-5788346533133183744-compact-remnant-binary
id: dr4-rvs-ca-irt-activity-and-archive-audit
title: Official Gaia DR4 ap_emission (+56.6 sigma) & RVS Ca II IRT Activity Confirmation + Multi-Archive Audit
kind: follow-up
author: River Tamoor Baig (@AlchemistChaos)
date: 2026-12-19
summary: Official ESA gaiadr4.ap_emission (+0.01982 +/- 0.00035 nm, +56.6 sigma) and high-SNR RVS twins (+0.0182 nm) confirm Ca II IRT activity matching P_rot = 3.67 d, while ESO/Gemini/CADC/Keck/MAST/HEASARC/XMM queries confirm zero archival spectra, AO, UV, or X-ray data.
repo: https://github.com/AlchemistChaos/gaia-dr4-dark-companions/tree/v1.0.1
evidence:
  - label: Official ESA gaiadr4.ap_emission
    value: "activityindex = +0.019824 +/- 0.00035 nm (+56.6 sigma, EspCs; t1/t2/t3_phot = +0.0160/+0.0166/+0.0165 nm)"
  - label: Independent high-SNR RVS twin proof
    value: "alpha_Ca = +0.0182 +/- 0.0006 nm (+31.2 sigma formal; 4/4 SNR>=60 twins positive +0.0132 to +0.0248 nm; 12/15 overall)"
  - label: Multi-archive observing virginity
    value: "0 archival spectra, AO, UV, or X-ray data across ESO TAP, Gemini GOA, CADC, Keck KOA, MAST (TESS only), HEASARC, XMM XSA, and VizieR"
---

## Findings
- **Independent Chromospheric Activity Confirmation (`gaiadr4.ap_emission` & Raw DR4 RVS Ca II IRT):** Querying live ESA `gaiadr4.ap_emission` directly returns an unambiguous official ESP-CS Ca II infrared triplet chromospheric excess for `Gaia DR4 5788346533133183744` (`TYC 9420-878-1`, `G = 10.37`, `d_ZP = 138.3 pc`): **`activityindex = +0.019824 +/- 0.00035 nm` (`+56.6 sigma`; individual triplet components `t1/t2/t3_phot = +0.0160 / +0.0166 / +0.0165 nm`)**. Independent comparison of the `28`-transit (`SNR = 121.5`) Gaia DR4 RVS mean spectrum against high-SNR (`SNR >= 60`) G0V twin controls at fixed rotational kernel `extra_vsini = 10.3 km/s` (avoiding low-SNR smoothing overfitting) reproduces **`alpha_Ca = +0.0182 +/- 0.0006 nm` (`+31.2 sigma` formal; `4/4` high-SNR twins positive from `+0.0132` to `+0.0248 nm`, and `12/15` twins overall positive)** — matching ESA's official measurement to `< 10%` across all three triplet cores (`850.0 / 854.4 / 866.5 nm` vac).
- **Physical Impact on HST/COS FUV & VLT/SPHERE Follow-Up:** Strong Ca II IRT chromospheric fill-in spectroscopically corroborates the `P_rot = 3.67 d` TESS spot rotation and ZAMS host radius (`R1 = 0.95 Rsun`). Whether the rapid rotation reflects genuine youth (`~150-400 Myr`) or past binary/triple spin-up, it strengthens the priority of a single HST/COS-STIS FUV orbit (to directly detect or bound a young cooling ultra-massive white dwarf at `138.3 pc`) alongside immediate VLT/SPHERE or GRAVITY NIR AO near `56-62 mas` apastron (`2026-2027`).
- **Multi-Archive Observing Virginity Audit:** Targeted archival queries across ESO TAP (`ivoa.ObsCore`: HARPS, ESPRESSO, UVES, FEROS, SPHERE, GRAVITY, NACO, MUSE), Gemini GOA, CADC/CFHT, Keck KOA (all 10 tables), MAST (HST, GALEX, JWST, FUSE, IUE, Swift — returning TESS HLSP sectors only), HEASARC (`chanmaster`, `xmmmaster`, `swiftmastr`, NuSTAR), XMM XSA, and VizieR (`eRASS1`, `2RXS`, `GALAH`, `RAVE`, `HARPS-RVBank`, `WDS`, `INT4`) confirm **zero archival ground spectra, AO/interferometric images, UV exposures, or pointed X-ray observations** exist for `5788346533133183744`.
