# Gaia DR4 Dark Compact-Object Search, HIP 18880 Candidate, 38/38 Low-Mass Null, EB Reliability & 142-Table ESA Audit (`v1.3.1`)

[![Concept DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25403307.svg)](https://doi.org/10.5281/zenodo.25403307)
[![License: CC BY 4.0](https://img.shields.io/badge/Data%20%26%20Docs-CC%20BY%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)
[![License: MIT](https://img.shields.io/badge/Code-MIT-blue.svg)](LICENSE)

**Author:** River Baig ([ORCID: 0009-0007-9272-9577](https://orcid.org/0009-0007-9272-9577), Independent Researcher)  
**Release Version:** `v1.3.1` (`2026-12-22 UTC`; Concept DOI [`10.5281/zenodo.25403307`](https://doi.org/10.5281/zenodo.25403307); ESA Gaia Helpdesk Ticket `GAIASD-1345`)  
**Full Errata & Audit Log:** [`CORRECTION_HISTORY_v1.3.1.md`](CORRECTION_HISTORY_v1.3.1.md)  
**Interactive Explorer:** [alchemistchaos.github.io/gaia-dr4-dark-companions](https://alchemistchaos.github.io/gaia-dr4-dark-companions/) (`docs/index.html`, zero external CDN dependencies)

---

## Quick Verification (< 5 Seconds Offline / Live Against ESA CDN77)

```bash
# 100% offline verification (validates 100% of repo SHA-256 digests, 4 official ESA MD5-checked shards,
# 14-orbit Delta chi2 = +3,166,037.03 RV proof, 23,495 exact int64 firewall IDs with BOTH
# KIC 6448982 and HIP 83714 / 4U 1700+24 positive controls, and patched MCMC posteriors):
python3 verify_release_offline.py

# Fast live XML-header check against ESA Gaia DR4 CDN77 (<3 s, <1 MB):
python3 esa_bug_evidence/reproduce_dr4_tperi_bug.py --xml-only
```

---

## New & Repaired in `v1.3.1` (Post-Referee & Independent Codex 6.3 Max Audit Release)

Every numerical, methodological, and software erratum uncovered by our internal **Red-Team 8A-Rescue**, **Adversarial AAS RNAAS & NASA *Swift* SOC Referee**, and **Codex 6.3 Max Independent Scientific Review** has been independently verified, repaired, and logged transparently in [`CORRECTION_HISTORY_v1.3.1.md`](CORRECTION_HISTORY_v1.3.1.md), with all verbatim audit reports archived under [`wave8_discoveries/redteam_audit_reports/`](wave8_discoveries/redteam_audit_reports/).

### 1. `HIP 18880` (`HD 25140` / `Gaia DR4 470429112263179520`) — Verified Wide-Orbit Massive Unseen Companion (`PASS_WITH_CAVEATS`) + Submission-Ready `RNAAS` & *Swift* Packages
- **Repaired Zero-Cross-Block 26.7-yr Joint Orbit:** Verified from verbatim CDS `J/ApJS/254/42` metadata that HGCA `pmRAhipcross`/`pmDEhipcross` are cross-calibration offsets in `mas/yr` (with `49`/`9` catalog rows outside `+/-1`), not correlation coefficients. Removing the unsupported cross-block while keeping legitimate `2x2` `pm_HG4` and `2x2` `pm_Hip` covariance blocks, `72` AGIS-clean raw AL transits (`RMS = 52.5 uas`, true DR4 `K35` `k = 3,5` `p = 0.702`), `39` raw DR4 RVS velocities (`CCF = 0.9807`, `0` SB2), and exact simultaneous linear parallax profiling yields **`P = 35.90 yr`, `e = 0.778`, `i = 128.5 deg`, `M2 = 5.76 Msun`** at `M1 = 5.10 Msun` (`5.94-6.11 Msun` for `M1 = 5.43-5.75 Msun`; `chi2 = 98.80`, `rchi2 = 0.96`), with continuous conditional `Delta chi2 = 9` dark lower bounds of **`4.33 Msun` (`M1 = 5.10`)**, **`4.47 Msun` (`M1 = 5.43`)**, and **`4.71 Msun` (`M1 = 6.00 Msun`)**.
- **2MASS `K_s = 4.905` Fix, Unbiased Sightline, TESS & DR4 XP Ringing:** Patched `K_s = 4.789 -> 4.905 +/- 0.024` (`J = 5.571 +/- 0.024`), rebuilt an angularly complete `0.5 deg` StarHorse sightline (`N = 694`, median `A_V = 1.63 [1.23-2.04]`) with `V/K_s` bolometric consistency (`A_V = 1.23-1.61`, `L_bol = 1,990-2,580 Lsun`, MIST v1.2 `M1 ~ 5.1-5.7 Msun`), confirmed TESS `S59+S86` giant variability without a significant oscillation envelope (`Delta-BIC = +1.6`), and confirmed severe DR4 `XpContinuousMeanSpectrum` bright-star ringing (`29/276` negative calibrated flux samples, `bp_rchi2 = 356.8`, `279x` DR3) while correctly attributing DR4 GSPC absence to its standard `G > 10` cutoff.
- **Honest Coeval Near-ZAMS Twin Loophole & Undated CORAVEL Spread:** Undated OHP CORAVEL velocities (`de Medeiros & Mayor 1999`, `RV = -47.12 km/s`, `Disp = 2.42 km/s`, `Delta_t = 314 d`, flagged `SB`) strongly penalize `P = 68 yr` (`Delta chi2 = 39-52`), while acceptable 1986-1989 refits span `RV_2027.0 = -30 to -55 km/s` (`11-26 mas`). Direct DR3 `XP_SAMPLED` strongly disfavors single `>= 4 Msun` B-stars, but coeval `~80 Myr` near-ZAMS late-B twins (`2 x 2.5-2.75 Msun`, `0.75-0.85 mag` fainter optically) remain viable (`Delta chi2 = 2.2-7.2`), corroborated by blind negative control **`HIP 97446`** (`G8Ib+B6/9V`, `M2 = 6.43 Msun`, `l_G = 1.62%`, `0/111` SB2, zero optical blue excess).
  → [Packet #06](target_packets/PACKET_06_HIP18880_HD25140_WideBH_Candidate.md) | [HIP 18880 Reproducer & Raw Epochs](wave8_discoveries/track8A_hip18880_wide_bh/) | [AAS RNAAS Submission Bundle](manuscript_rnaas_hip18880/) | [NASA *Swift* Cycle 23 Fill-In Package](swift_hip18880/)

### 2. `Wave 8A-Rescue`: Complete `38 / 38` Orbit-Modeled Low-Mass Wide-BH Null (Skydex `#2832` MERGED — 4/4 Wave 8 Skydex Records Merged!)
- Repaired the Wave 8A Stage-4 luminosity-class regex (`r"(?<!I)(?:Ia|Ib|Iab|II)(?!I)"`), rescuing `23,983` non-O/B Class `III` giants (`20.82%` of the `115,167`-star `HGCA-DR4` catalog) and blindly recovering the known wide symbiotic neutron-star binary **`4U 1700+24` (`HIP 83714` / `V934 Her`, `P = 12.44 yr`, `M2 = 1.43 Msun`)** as an end-to-end positive control.
- Closed all **`38 / 38`** selected low-mass (`M1 <= 3.0 Msun`) systems with direct zero-cross-block, exact-linear-parallax joint orbital fits (`step9_all38_verified_ledger.json`, including all `10` previously unmodeled stars -> `0 / 10` BHs; re-optimized `HIP 84120` dark `chi2 = 101.69` and `HIP 91927` dark `chi2 = 798.50`; self-consistent tied-twin `HIP 58578` audit; explicit PMa continuous-envelope & `10-100 yr` completeness caveats).
- Repaired `verify_release_offline.py` and `step1_rescreen_fixed_regex.py` to strict `dtype=str` exact `int64` firewall matching (**`23,495 / 23,495`** exact IDs, verifying both `KIC 6448982` and `HIP 83714`).
  → [Wave 8A-Rescue Full Dossier, Ledger & Figures](wave8_discoveries/track8A_rescue_classIII_null/)

### 3. `Wave 9 Track 9C` (NEW): Gaia DR4 `EclipsingBinary` Photometric Mass-Ratio Conditional Reliability Study (`N = 100` `EB x SB2` + External SB9)
- Across **`N = 100`** tightly period-matched (`|Delta P/P| < 0.1%`, `N_RV2 >= 15`, `sigma_q/q < 5%`) Gaia DR4 `EclipsingBinary` x `SB2` systems, **`35 / 100` (`35.0%`) disagree by `> 2x`** and **`8 / 100` (`8.0%`) by `> 10x`** (up to `30.1x`), with **`33 / 35` (`94.3%`)** being one-sided photometric underestimates (e.g. `HIP 108478 / kappa^1 Ind`: `q_phot = 0.0497` vs `q_RV = 0.8855`).
- External SB9 validation confirms **`18 / 76` (`23.7%`)** `> 2x` failures for pure photometric `EclipsingBinary` versus **`0 / 40` (`0.0%`, max `1.65x`)** for joint `EclipsingSpectroSB2`.
- Identifies **Roche fill-factor inversion (`f_light > f_heavy`) + shallow eclipses (`< 0.35 mag`)** as the dominant physical diagnostic (**`21 / 22 = 95.5%`** failure rate in the danger zone vs `9.5%` in the safe zone; `f_light > f_heavy` occurs in `85.4%` of all `1,182,252` DR4 `EclipsingBinary` rows — `2.00x` the rate in `EclipsingSpectroSB2`).
  → [Wave 9 Track 9C Study, CSV Catalog, Script & Figure](wave9_eb_mass_ratio_reliability/)

### 4. Upgraded `Wave 8B`, `Wave 8C`, & `arXiv (astro-ph.IM)` 142-Table ESA DR4 Audit
- **Upgraded `arXiv (astro-ph.IM)` ESA DR4 Audit (`GAIASD-1345`):** Added exact level-0 `VariMicrolensing` identity across all `1,360 / 1,360` rows (`t_0,par - t_max,Paczynski0 = 5,197.500000 d`, max residual `2.33e-10 d`), added semantic XML UCD defect in `ApHot` (`phys.magField` on extinction/reddening across `13.0M` rows), replaced blanket clean wording with explicit check scope (`97` automated-clean / `23` defective), and added selection-reweighted DR3-DR4 shifts plus the `7.3x` ecliptic-latitude `|beta|` IPD contrast (`62.5%` vs `8.5%`, replicated on `66,689` HGCA stars).
  → [Upgraded `arXiv` Manuscript & Verification Suite](manuscript_arxiv_astro_ph_IM/)
- **Repaired `Wave 8B` (`1.29M` Spectroscopic Audit):** Reframed `RvsTwoBodyOrbit` CHT LIA aliasing as empirical validation of DPAC's documented failure mode (`arXiv:2612.02782`, `arXiv:2612.04293`; `R_k = 5.64-13.32`), recovered outer recoil on `1761873173406177792` (`K_out = 4.62` vs `5.10 km/s`, `chi2: 58.19 -> 11.62`), disclosed `2,483` omitted Tier-2 systems, and highlighted `5335816203220025216`'s `6.12 mmag` opposite-conjunction dip (early-January 2027 eclipse opportunity).
  → [Wave 8B Dossier & Figures](wave8_discoveries/track8B_spectro_null_and_refutations/)
- **Repaired `Wave 8C` (Appeals Court):** Upgraded to exact simultaneous linear parallax profiling (`p_AL + o`, `y + b*o`) and both-LAMOST inclusion on `3263540627968122368`; withdrew overstated universal `> 3 sigma` kills on `326354` (`Delta chi2(2.0) = 8.92`) and `604378` (`1.357-1.410 Msun`); preserved `472003196296355712` (`P = 2,533 d`, `M2 = 1.893 [1.730-2.079] Msun`, `Delta chi2(4%) = +7.53`) with the `1.20 WD + 0.69 dwarf` (`0.24%` light, `Delta chi2 = +0.29`) caveat.
  → [Wave 8C Dossier, Scripts & JSON Receipts](wave8_discoveries/track8C_appeals_court_lamost_ucac5/)

---

## Preserved `v1.0.1`–`v1.2.0` Core Deliverables
- Targets #01-#05 (`472003196296355712`, `5788346533133183744`, `3158024448422975104`, `5760347057211910272`, `914338240273555072`), Wave 6/7 GAMS/VCC/`_supp` refutations, cleaned 32-target 2027-2029 self-lensing ephemeris, 4 official ESA MD5-verified Parquet shards, standalone ESA CDN77 reproducer, and offline interactive HTML explorer (`docs/index.html`).

---

## Generative AI & Verification Disclosure
See [`AI_DISCLOSURE.md`](AI_DISCLOSURE.md). Research design, verification gates, retractions, and accountability are solely by River Baig; supervised multi-agent workflows powered by Google Antigravity and an independent read-only Codex 6.3 Max audit assisted with code generation, orbit fitting, adversarial verification, and drafting.
