# Gaia DR4 Dark Compact-Object Search, HIP 18880 Wide BH Candidate, Refutations & 142-Table ESA Audit (`v1.3.0`)

[![Concept DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25403307.svg)](https://doi.org/10.5281/zenodo.25403307)
[![License: CC BY 4.0](https://img.shields.io/badge/Data%20%26%20Docs-CC%20BY%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)
[![License: MIT](https://img.shields.io/badge/Code-MIT-blue.svg)](LICENSE)

**Author:** River Baig ([ORCID: 0009-0007-9272-9577](https://orcid.org/0009-0007-9272-9577), Independent Researcher)  
**Release Version:** `v1.3.0` (`2026-12-21 UTC`; Concept DOI [`10.5281/zenodo.25403307`](https://doi.org/10.5281/zenodo.25403307); ESA Gaia Helpdesk Ticket `GAIASD-1345`)  
**Interactive Explorer:** [alchemistchaos.github.io/gaia-dr4-dark-companions](https://alchemistchaos.github.io/gaia-dr4-dark-companions/) (`docs/index.html`, zero external CDN dependencies)

---

## Quick Verification (< 5 Seconds Offline / Live Against ESA CDN77)

```bash
# 100% offline verification (validates 100% of repo SHA-256 digests, 4 official ESA MD5-checked shards,
# 14-orbit Delta chi2 = +3,166,037.03 RV proof, 23,930-row firewall, and patched MCMC posteriors):
python3 verify_release_offline.py

# Fast live XML-header check against ESA Gaia DR4 CDN77 (<3 s, <1 MB):
python3 esa_bug_evidence/reproduce_dr4_tperi_bug.py --xml-only
```

---

## New in `v1.3.0` (Wave 8 Red-Team-Cleared Release — `HIP 18880` Wide BH Candidate & Multi-Survey Refutations)

### 1. Flagship Unscooped Wide-Orbit Dormant Black-Hole Candidate (`PASS_WITH_CAVEATS`)
- **Target #06 (`NEW v1.3.0`) — `HIP 18880` (`HD 25140`, `TIC 356034417`, `BD+58 687`, `SAO 24363`, `Gaia DR4 470429112263179520`, `G = 7.67`, `V = 8.14`, `d_ZP = 1,087 +/- 17 pc`):**
  - Identified via a calibrated `115,167`-star `Hipparcos (1990.8) x Gaia DR4 (2017.5)` `26.7-yr` proper-motion-anomaly (`83 sigma`) search (`25.5 sigma` DR4 acceleration).
  - Independent hostile Red-Team joint fit (`exact 4x4 Brandt HGCA covariance + 72 raw AL transits [K35 p = 0.188] + 39 raw DR4 RVS [CCF = 0.981, 0 SB2] + Tycho-2`): **`P = 35.82 yr, e = 0.781, M2 = 5.75 Msun`** (`rchi2 = 0.960`), with **prior-free `3-sigma` dark companion mass floors of `4.37-4.76 Msun`** across `M1 = 5.10-6.00 Msun`.
  - Official **MIST v1.2** tracks anchored to `2MASS Ks = 4.789`, `17-sigma` `DIB 8621 A = 119 mA`, 3D `A_V = 1.79`, and **TESS `S59+S86` oscillations (`nu_max = 2.4-4.0 uHz`)** lock `M1 = 5.23-5.98 Msun` (`5.5-5.8 Msun` CHeB blue loop) while diagnosing a **`279x` Gaia DR4 bright-star `XP` ringing defect** (`bp_chi2 = 663,249` vs pristine DR3 `2,659`) that crashed `gaiadr4.ap_xp` to `M1 = 1.71 Msun`.
  - Archival **OHP CORAVEL** (`de Medeiros & Mayor 1999`: `RV = -47.12 km/s, Delta_t = 314 d, |dRV/dt| = 3.98 +/- 0.75 km/s/yr, 5.3 sigma`) kills the `P = 68 yr` branch at `6.0-7.9 sigma` (pending verification of the exact 2 CORAVEL JDs).
  - **Honest Caveats:** Single B-stars (`>= 17 sigma`), evolved giants (`0` SB2), and `WD+MS` (`>= 7.8 sigma`) are excluded on direct DR3 `XP_SAMPLED` (`336-700 nm`) and an `N = 154` matched-reddening pure-IR locus; however, a compact `B9.5V+B9.5V` (`5.0 Msun`) twin sits at `3.8-5.5 sigma` (`2.9-3.3 sigma` raw XP) and a `3x1.75 Msun` quadruple at `1.0-1.9 sigma`. Decisive confirmation: one `500 s` Swift/UVOT `UVM2` snapshot (`Delta = 3.3-4.3 mag`) + one `5-min` 2027 optical spectrum (`19.0 km/s` RV split) + exact 2 CORAVEL JDs.  
  → [Packet #06 & Figures](wave8_discoveries/track8A_hip18880_wide_bh/PACKET_06_HIP18880_HD25140_WideBH_Candidate.md)

### 2. `1.29M`-Orbit Gaia DR4 Spectroscopic Null, `RvsTwoBodyOrbit` Aliasing Bug & 5 Refutations
- Swept `1,286,295` spectroscopic orbit rows (`1,041,779` stars), blindly recovered `10/10` confirmed `CL = 1` Gaia BHs (`BH1, BH8, BH16, BH18` exclusively in `RvsTwoBodyOrbit`), and proved `0` unscooped spectroscopic BHs survive raw-epoch vetting.
- **Verified `RvsTwoBodyOrbit` Hierarchical-Triple Cross-Period Aliasing Bug:** Outer `P_out = 235-2,767 d` forced onto inner `P_in = 2.6-5.2 d` binaries fabricates `f(M) = 2.6-15.7 Msun` fake BHs (`1761873173406177792` `Delta chi2 = -11,822.3`; `4098266319366970496` `Delta chi2 = -565.9`).
- **Five Textbook Refutations:** Three raw `EpochAstrometryGoldenSample` photocenter kills (`5547862999184659584` `8.5 sigma`, `l_dyn = +0.37`; `2028355656277126784` `6.2 sigma*`, `l_dyn = +0.44`; `3101343215267885056` `12.7 sigma` `_supp` / `10.0 sigma` raw AL) + two newly uncovered **conjunction-exact secondary eclipses in raw Gaia DR4 `EpochPhotometry`** (`5335816203220025216` `> 150 sigma` flat `+70 mmag` total eclipse at `u = 269.4 deg`; `514726752123834240` `> 55 sigma` `+33 -> +56 mmag` periastron eclipse at `u = 268.5 deg`).  
  → [Wave 8B Refutations & Figures](wave8_discoveries/track8B_spectro_null_and_refutations/WAVE8B_SPECTRO_BUG_AND_REFUTATIONS.md)

### 3. Multi-Decade LAMOST DR12 & `Tycho-2`/`UCAC5` Appeals Court
- **Refuted `3263540627968122368` (`>= 2.0 Msun` BH killed `> 3 sigma`):** Unused post-DR4 2021-11-09 LAMOST DR12 spectrum (`ObsID 939310148`, `SNR_i = 258`, `RV = +172.1 +/- 2.1 km/s`) collapses `P = 7.74 yr, M2 = 1.33-1.43 Msun` (`P(>2.0) = 0.06%`).
- **Refuted `6043787441022451840` (`>= 1.4 Msun` NS killed `> 3 sigma`):** 17.9-yr `1999.56 UCAC5` collapses `M2 = 1.12 [3s: 0.93-1.37] Msun`.
- **Reinforced Target #01 (`472003196296355712`):** 13.8-yr `UCAC5` (`chi2 = 0.55`) confirms `M2 = 1.89 [3s: 1.74-2.07] Msun` as the sole candidate with a steep dynamical darkness wall (`Delta chi2 = +7.7` at `4%`, `+44.5` at `12%`).  
  → [Wave 8C Appeals Court](wave8_discoveries/track8C_appeals_court_lamost_ucac5/WAVE8C_APPEALS_COURT_UPDATE.md)
- **Full Wave 8 Murder-Board Transparency:** Both verbatim hostile Red-Team reports (`8A` and `8B`, including our honest audit of the `Step 3` Class-III giant regex bug currently being audited for `v1.3.1`) archived under [`wave8_discoveries/redteam_audit_reports/`](wave8_discoveries/redteam_audit_reports/).

---

## Preserved `v1.0.1`–`v1.2.0` Core Deliverables
- **3-Referee-Cleared `arXiv (astro-ph.IM)` / `ApJS` Manuscript Source:** Complete LaTeX + 7.0-in vector PDF figures for the 142-table ESA Gaia DR4 audit (`GAIASD-1345`). → [`manuscript_arxiv_astro_ph_IM/`](manuscript_arxiv_astro_ph_IM/)
- **Prior Red-Team-Cleared Targets & Refutations:** Targets #01-#05 (`472003196296355712`, `5788346533133183744`, `3158024448422975104`, `5760347057211910272`, `914338240273555072`), Wave 6/7 GAMS/VCC/`_supp` refutations, and cleaned 32-target 2027-2029 self-lensing ephemeris.

---

## Generative AI & Verification Disclosure
See [`AI_DISCLOSURE.md`](AI_DISCLOSURE.md). Research design, verification gates, retractions, and accountability are solely by River Baig; supervised multi-agent workflows powered by Google Antigravity assisted with code generation, orbit fitting, adversarial verification, and drafting.
