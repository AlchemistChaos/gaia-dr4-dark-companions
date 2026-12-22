# Gaia DR4 Dark Compact-Object Search, Precessing Triple `TIC 134100174`, `HIP 18880` & `G1970`, EB Mass-Ratio Calibration & 142-Table ESA Audit (`v1.4.0`)

[![Concept DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25403307.svg)](https://doi.org/10.5281/zenodo.25403307)
[![License: CC BY 4.0](https://img.shields.io/badge/Data%20%26%20Docs-CC%20BY%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)
[![License: MIT](https://img.shields.io/badge/Code-MIT-blue.svg)](LICENSE)

**Author:** River Baig ([ORCID: 0009-0007-9272-9577](https://orcid.org/0009-0007-9272-9577), Independent Researcher)  
**Release Version:** `v1.4.0` (`2026-12-22 UTC`; Concept DOI [`10.5281/zenodo.25403307`](https://doi.org/10.5281/zenodo.25403307); ESA Gaia Helpdesk Ticket `GAIASD-1345`)  
**Full Errata & Retraction Logs:** [`CORRECTION_HISTORY_v1.4.0.md`](CORRECTION_HISTORY_v1.4.0.md) | [`CORRECTION_HISTORY_v1.3.1.md`](CORRECTION_HISTORY_v1.3.1.md)  
**Interactive Explorer:** [alchemistchaos.github.io/gaia-dr4-dark-companions](https://alchemistchaos.github.io/gaia-dr4-dark-companions/) (`docs/index.html`, zero external CDN dependencies)

---

## Quick Verification (< 5 Seconds Fail-Closed Offline / Live Against ESA CDN77)

```bash
# 100% offline, strictly FAIL-CLOSED [6/6] verification (validates 100% of repo SHA-256 digests,
# all 4 required official ESA MD5-checked shards, 14-orbit Delta chi2 = +3,166,037.03 RV proof,
# 23,495 exact int64 firewall IDs with BOTH KIC 6448982 and HIP 83714 / 4U 1700+24 positive controls,
# Wave 4 posterior tolerances, HIP 18880 stored-solution likelihood replay on raw Gaia DR4 Parquets,
# and all v1.4.0 Wave 8A-Rescue / Wave 9A / 9B / 9C / ESA 142-table receipts):
python3 verify_release_offline.py

# Fast live XML-header check against ESA Gaia DR4 CDN77 (<3 s, <1 MB):
python3 esa_bug_evidence/reproduce_dr4_tperi_bug.py --xml-only
```

---

## New & Dual-Red-Team-Verified in `v1.4.0` (Wave 9 Complete Release + Fail-Closed Verification)

Every Wave 9 discovery, retraction, and manuscript passed independent **Dual Red-Team verification (Codex 6.3 Max + AGY)** and is logged transparently in [`CORRECTION_HISTORY_v1.4.0.md`](CORRECTION_HISTORY_v1.4.0.md):

### 1. Flagship Discovery (`Wave 9B` / Option A): `TIC 134100174` (`Gaia DR4 5407740790666066816`) — Rapid Eclipse-Depth Evolution in a Compact Precessing Triple + Candidate Wide Fourth Companion
- **Gaia DR4 3D Triple Orbit:** `G = 9.685`, `d = 123.70 ± 0.12 pc`, `P_in = 40.42 d` (`0.960 + 0.809 M☉`), `P_out = 847.0 d` (`+0.503 M☉`), `i_mut = 44.42°` (`L_in/L_out = 0.350`, `119` raw AL transits at `49.8 μas` RMS, `19` SB2 RVs).
- **Exposure-Integrated TESS Evolution (`2019–2026`, `9` sectors):** Exact 9-point exposure-integrated (`1800s/600s/200s`) modeling (`χ² = 772.4` on `N = 860` pts; conditional `R_1 = 1.015, R_2 = 0.779 R☉`) traces near-central `45.1%` primary (`2019` Sec 9, `T_14 = 10.78 h`, `b = 0.063 R☉`) → narrowed partial primary (`2021` Sec 36 CCD-border rescue, `T_14 = 8.88 h`, `b = 1.018 R☉`; constant-$b$ null killed at `Δχ² = +1,491` independent of dilution) → `9.2 ppt` grazing secondary (`2023` Sec 63, `T_14 = 3.38 h`, primary undetected) → nondetections across all 7 retrospective `2025–2026` windows (`0.40–5.90 ppt` conditional). Live `TESS-SPOC` aperture-photocenter offsets (`Sec 9 < 0.34"`, `Sec 63 < 1.85"` reg / `< 2.14"` mean-diff) strongly disfavor resolved contaminants (registered diff-image PRF needed for unresolved blends).
- **Candidate Wide Fourth Star (`(2+1)+1` Quadruple):** Direct Gaia DR4 verification of `5407740756303394560` at `58.286"` (`7,210 AU`, `Δϖ_corr = +0.66σ`, `Δv_tan = 75.7 ± 16.7 m/s`, `0/2,357` local broad-box matches; RV unmeasured).
- **Active Southern Observing Alert (`Gaia DR4 5335816203220025216`):** Corrected `22.2 d` (`12.3–27.2 d`; strict 4-timestamp `~15 d`) Dec 2026 – Feb 2027 transit window.  
  → [Letter Submission Bundle (`ApJL`/arXiv)](manuscript_letter_tic134100174/) | [Wave 9B Stage 2 Rebuild, Scripts & Alert](wave9_discoveries/track9B_tic134100174_precessing_triple/)

### 2. Reworked Gaia DR4 `EclipsingBinary` Mass-Ratio Calibration (`Wave 9C` / Option C2)
- Morphology- and solver-stratified calibration of all **`1,182,252`** photometric `EclipsingBinary` rows against **`100` Gaia SB2 (`EB100`)**, **`68` strictly disjoint SB9**, and **`40` joint `EclipsingSpectroSB2`** binaries (explicitly retracting `v1.3.1`'s `85.4%` danger-zone & `f_2 > f_1` claims — see [`CORRECTION_HISTORY_v1.4.0.md`](CORRECTION_HISTORY_v1.4.0.md)):
  - **`103,099` (`8.72%`) unfitted `S1S2*` template seeds (`mass_ratio_error IS NULL`):** only `43,084` unique `q` values repeating up to `394×` (`20/67 = 29.9%` fail `> 2×` in `EB100`, supplying `7/10` worst `9×–30×` errors).
  - **Fitted detached `Mass*` (`286,034` rows):** still fail `> 2×` in **`12/27` (`44.4%`)** `EB100` and **`7/18` (`38.9%`)** disjoint `SB9` with severe formal-error undercoverage (`5.24×` median detached, `14.63×` all-morph, `61.4×` on `BG Ind / HIP 108478`).
  - **Exploratory deep contact-like (`≥ 0.35 mag`, `58.3%` archive proxy):** **`0/18` (`0.0%`, 95% CI `≤ 17.6%`)** vs `5/11` shallow (`p = 0.0039`), consistent with Terrell & Wilson (2005); joint `EclipsingSpectroSB2` achieves **`0/40` (`0.0%`)**.
  - **Out-of-sample ranking (`EB100 → disjoint SB9`):** `log10(q_phot_fold)` alone achieves `ROC AUC = 0.809` (`AP = 0.748`) while overpredicting probability (`49.4%` vs `23.5%`); `f_2 > f_1` collapses (`AUC = 0.476, p = 0.77`).  
  → [AAS `RNAAS` Calibration Bundle](manuscript_rnaas_eb_mass_ratio/) | [Reworked Calibration Script, CSV & Receipt](wave9_eb_mass_ratio_reliability/)

### 3. Overlooked High-Mass & LPV Gaia DR4 BH Leads (`Wave 9A` / Option B)
- **Leading Unresolved Candidate — `Gaia DR4 1970157234485553024` (`G1970`, Cygnus, `PASS_WITH_CAVEATS`):** Rescued from Gaia's `LPV` veto (`P = 971.61 d`, `e = 0.372`, `i = 91.41°`, `M_2 = 2.27–3.40 M☉`, `α_obs = 0.954 ± 0.028`, `Δχ² = +9.47/+31.81` at `l_G = 0.10/0.15`; direct CDN77 DR4 XP rules out single B9V/A0V by `2.2–4.8×`, while compact multiples & LPV/grazing eclipses stay open for 2027–2028 follow-up).
- **Deprioritized Southern Massive-Giant Leads:** `G5865` (`5865217647344332928`, likely hot composite: exceeds `15/15` positive controls in `405–430 nm` DR4 XP `1.635×` & `14/15` in `430–460 nm`, SkyMapper `u-v = +0.10`, `l_G = 0.085`, `Δχ² = -14.82`); `HIP 54499` (true `P = 10.74 yr` crushing `5.23 yr` alias `Δχ² = +6,310`, mild DR4-ZP luminous preference `Δχ² = -6.44` to `-7.67`); `HIP 50576` (weak orbital light constraint).  
  → [Wave 9A Full Dossier, Scripts, 2027 Follow-Up Plan & Receipts](wave9_discoveries/track9A_highmass_impostors/)

### 4. Approved `HIP 18880` `RNAAS` Draft v4 & Upgraded 142-Table ESA Gaia DR4 Archive Audit
- **`HIP 18880` (`HD 25140` / `470429112263179520`):** Approved `RNAAS` Draft v4 (`P = 35.90 yr`, `M_2 = 5.76–6.11 M☉`, continuous `Δχ² = 9` dark floors `4.33–4.71 M☉`, `26/27` giant+B zero-SB2 control calibration, offline `rt7` replay certified). Note: NASA Cycle 23 Dual-Anonymous Peer Review (DAPR) files and private correspondence are intentionally excluded from this public archive.  
  → [Approved `RNAAS` Draft v4 Bundle](manuscript_rnaas_hip18880/) | [Packet #06](target_packets/PACKET_06_HIP18880_HD25140_WideBH_Candidate.md) | [Offline `rt7` Reproducer & Raw Epochs](wave8_discoveries/track8A_hip18880_wide_bh/)
- **Upgraded `arXiv (astro-ph.IM)` 142-Table ESA DR4 Audit (`GAIASD-1345`):** Synced `97/20/16/7/2 = 142` ledger CSV + `13/13` assertions + archived live ESA TAP schema receipt (`live_esa_tap_schema_receipt.json`) + `1,360/1,360` exact `VariMicrolensing` `5,197.500000 d` (`≤ 20.12 μs`) Data Model contradiction + `RvCombinedOrbitalSolutions` `38/163` epoch-wrapping discrepancy.  
  → [Upgraded `arXiv` Bundle & Verification Suite](manuscript_arxiv_astro_ph_IM/) | [Synced 142-Table Audit Ledger](wave6_discoveries/track6D_142table_archive_audit/)

---

## Honest 3-Tier Script Reproducibility Matrix

To avoid any ambiguity about what executes out-of-the-box from this repository versus what requires live public archives or multi-GB Gaia DR4 mirrors:

| Tier | Reproducibility Scope | Scripts & Commands | Notes |
| :---: | :--- | :--- | :--- |
| **Tier 1** | **100% Offline-Executable** (zero network calls; all inputs bundled in this repo) | `verify_release_offline.py` (`[6/6]` fail-closed suite); `wave8_discoveries/track8A_hip18880_wide_bh/rt7_verify_codex_hip18880.py` (certifies identical scientific values after excluding provenance UTC timestamps); `swift_hip18880/verify_swift_uvot_safety_and_snr.py` | Tested cleanly from a fresh unzip of this release in `< 1 min`. |
| **Tier 2** | **Live Public Network Reproducers** (queries official ESA Gaia CDN77 / ESAC TAP / VizieR / MAST directly, no proprietary data) | `esa_bug_evidence/reproduce_dr4_tperi_bug.py` (`--xml-only` or full); `wave9_discoveries/track9B_tic134100174_precessing_triple/s6a_fetch_stage2_verification.py`; `swift_hip18880/verify_swift_uvot_safety_and_snr.py --live` | Re-fetches public ESA/MAST/VizieR products on demand; frozen outputs are archived alongside each script. |
| **Tier 3** | **Archival Multi-GB Mirror Provenance Scripts** (read multi-GB local Gaia DR4 Parquet tables & intermediate survey caches omitted from this 40 MB repo; all final JSON/CSV receipts & figures are bundled verbatim and verified by Tier 1) | `wave8_discoveries/track8A_rescue_classIII_null/{step1,step4,step9}*.py`; `wave8_discoveries/track8C_appeals_court_lamost_ucac5/step3{a,b}*.py`; `wave9_discoveries/track9A_highmass_impostors/step{3a..5}*.py`; `wave9_discoveries/track9B_tic134100174_precessing_triple/s6{b,c}*.py`; `wave9_eb_mass_ratio_reliability/step3_reworked_eb_calibration.py`; `manuscript_arxiv_astro_ph_IM/verify_codex_archive_upgrades.py`; figure build scripts | Retained verbatim (with local machine paths scrubbed) for full methodological transparency; reproducing from scratch requires mirroring the public ESA Gaia DR4 bulk Parquet tables (`nss_two_body_orbit`, `nss_multiple_orbits`, `rvs_two_body_orbit`, etc.). |

---

## Preserved `v1.0.1`–`v1.3.1` Deliverables
- `Wave 8A-Rescue` `38/38` orbit-modeled low-mass wide-BH null + `4U 1700+24` blind recovery (`wave8_discoveries/track8A_rescue_classIII_null/`), `Wave 8B` 1.29M-orbit spectroscopic audit, `Wave 8C` LAMOST/UCAC5 Appeals Court, Targets #01–#06, Wave 6/7 GAMS/VCC/`_supp` refutations, 32-target 2027–2029 self-lensing ephemeris, 4 official ESA MD5-verified Parquet shards, verbatim Red-Team / Referee / Codex 6.3 Max audit reports, and zero-CDN interactive HTML explorer (`docs/index.html`).

---

## Generative AI & Verification Disclosure
See [`AI_DISCLOSURE.md`](AI_DISCLOSURE.md). Research design, verification gates, retractions, and accountability are solely by River Baig; supervised multi-agent workflows powered by Google Antigravity and independent read-only Codex 6.3 Max audits assisted with code generation, orbit fitting, adversarial verification, and drafting.
