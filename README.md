# Gaia DR4 Archive Audit, Hierarchical Precessing Triples (`TIC 134100174` & `TIC 34040424`), `HIP 11526`, `HIP 18880` & Compact-Object Search (`v1.5.1`)

[![Concept DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25403307.svg)](https://doi.org/10.5281/zenodo.25403307)
[![License: CC BY 4.0](https://img.shields.io/badge/Data%20%26%20Docs-CC%20BY%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)
[![License: MIT](https://img.shields.io/badge/Code-MIT-blue.svg)](LICENSE)

**Author:** River Tamoor Baig ([ORCID: 0009-0007-9272-9577](https://orcid.org/0009-0007-9272-9577), Independent Researcher, `@AlchemistChaos`)  
**Release Version:** `v1.5.1` (`2026-12-23 UTC`; Concept DOI [`10.5281/zenodo.25403307`](https://doi.org/10.5281/zenodo.25403307))  
**Codex 6.3 Max Unconditional Final Sign-Off Verdicts (`4/4 SIGN_OFF`):** [`arXiv Pass-7 Final`](peer_review/codex63_arxiv_pass7_signoff.md) | [`arXiv Pass-3`](peer_review/codex63_arxiv_final_signoff.md) | [`Wave 10A (AAS85651 + TIC 34040424)`](peer_review/codex63_wave10A_final_signoff.md) | [`Wave 10B (HIP 11526)`](peer_review/codex63_hip11526_final_signoff.md)  
**Errata & Retraction Logs:** [`CORRECTION_HISTORY_v1.4.0.md`](CORRECTION_HISTORY_v1.4.0.md) | [`CORRECTION_HISTORY_v1.3.1.md`](CORRECTION_HISTORY_v1.3.1.md)  
**Interactive Explorer:** [alchemistchaos.github.io/gaia-dr4-dark-companions](https://alchemistchaos.github.io/gaia-dr4-dark-companions/) (`docs/index.html`, zero external CDN dependencies)

---

## Quick Verification (< 10 Seconds Fail-Closed Offline / Live Against ESA CDN77)

```bash
# 100% offline, strictly FAIL-CLOSED [7/7] verification (validates 100% of repo SHA-256 digests,
# all 4 official ESA MD5-checked shards, 14-orbit Delta chi2 = +3,166,037.03 RV proof,
# 23,495 exact int64 firewall IDs, Wave 4 posteriors, HIP 18880 likelihood replay,
# all v1.4.0 Wave 8A-Rescue / 9A / 9B / 9C receipts, dr4_client_sanitize.py across all 142/142
# raw Gaia DR4 XML headers [6,076 fields], Wave 10A AAS85651 & TIC 34040424 [14/14 PR #8 files],
# Wave 10B HIP 11526 [7/7 PR #9 files], and Codex 6.3 Max 3/3 SIGN_OFF verdicts):
python3 verify_release_offline.py

# 100% offline self-test of the fail-closed Gaia DR4 epoch sanitizer:
python3 manuscript_arxiv_astro_ph_IM/dr4_client_sanitize.py

# 100% offline regeneration of all 5 ApJS/A&A vector PDF figures for the arXiv astro-ph.IM paper
# (uses all 17/17 bundled figure inputs, including pass5_phase_cdf.json, pass5_receipts.json,
# and lossless 6-column hgca_dr4_master.parquet):
python3 outputs/publication/arxiv_gaia_dr4_audit/build_arxiv_figures.py

# Fast live XML-header check against ESA Gaia DR4 CDN77 (<3 s, <1 MB):
python3 esa_bug_evidence/reproduce_dr4_tperi_bug.py --xml-only
```

---

## New & Unconditionally Codex-Signed-Off in `v1.5.1` (Pass-7 Final Option A + Wave 10A + Wave 10B)

All four release packages achieved unconditional **`SIGN_OFF`** from independent read-only Codex 6.3 Max verification:

### 1. Pass-7 Final `arXiv (astro-ph.IM)` 142-Table ESA Gaia DR4 Archive Audit + Draft 2020-12 JSON Schema + Hardened 3-State Sanitizer + `17/17` Figure Inputs
- **27-page, 5-figure, 11-table publication-ready manuscript & preview PDF:** [`manuscript_arxiv_astro_ph_IM/Gaia_DR4_Archive_Audit_Preview.pdf`](manuscript_arxiv_astro_ph_IM/Gaia_DR4_Archive_Audit_Preview.pdf) (`SHA-256: 5dd92e2ca38c6515`) & [`arxiv_gaia_dr4_audit_submit.tar.gz`](manuscript_arxiv_astro_ph_IM/arxiv_gaia_dr4_audit_submit.tar.gz) (`SHA-256: ce160928931657be`; `main.tex` `1976a8b5ef5c20d1`, `fig1`–`fig5` incl. `fig2_bh1_and_phase_cdf.pdf` `5ff6f0c50abe4d83`).
- **Complete 142-Product Raw VOParquet XML Archive (`6,076` column declarations) & All `17/17` Figure Inputs:** All 142 raw XML headers bundled in [`code/wave6/trackD/xml_headers/`](code/wave6/trackD/xml_headers/) (`2.1 MB`), paired with all `17/17` figure inputs — including [`pass5_phase_cdf.json`](manuscript_arxiv_astro_ph_IM/pass5_phase_cdf.json) (`a91a9c9f3634652d`), [`pass5_ipd_percentiles.json`](manuscript_arxiv_astro_ph_IM/pass5_ipd_percentiles.json) (`c344d48ccce469fc`), [`pass5_receipts.json`](manuscript_arxiv_astro_ph_IM/pass5_receipts.json) (`0f2ea7c8dfed587f`), and the lossless 6-column `115,167`-row `hgca_dr4_master.parquet` projection in git (with the full 229-column `108 MB` `hgca_dr4_master_full229cols.parquet` archived on GitHub Release `v1.5.0`).
- **Draft 2020-12 JSON Schema ([`dr4_metadata_rules.schema.json`](manuscript_arxiv_astro_ph_IM/dr4_metadata_rules.schema.json), `f4d48bd3b0c3cd61`), Machine-Readable Rules ([`dr4_metadata_rules.json`](manuscript_arxiv_astro_ph_IM/dr4_metadata_rules.json), `86cf555ac32a64b9`), & Hardened 3-State Typed Sanitizer ([`dr4_client_sanitize.py`](manuscript_arxiv_astro_ph_IM/dr4_client_sanitize.py), `ab65330efc9ed073`):** Release-gated (`release="gaiadr4"`), schema-validated at load time, exact `(table, column)` allowlists with `32/32` `*_error*` fields unshifted (`6,030 UNREVIEWED, 2 OBMT_NS, 1 CANDIDATE_OBMT_UNCONFIRMED, 36 OK, 3 QUARANTINE, 4 NO_ORIGIN` across all `6,076` declarations in the 142 headers; `46/46` rules matched), `HEADER_CHANGED` guard, RV-only `0.0` sentinel masking, and site-specific Gaiacentric TCB/UTC routing.

### 2. Wave 10A — `TIC 34040424` Simultaneous 3-Body Photodynamics (Skydex PR #8) & *ApJL* Referee Defense for `TIC 134100174` (`AAS85651`)
- **`TIC 34040424` (`TYC 6988-542-1` / `Gaia DR4 2334050846881528576`, `G = 10.698`, `d = 185.5 pc`):** Eight-year TESS SPOC 2-min eclipse turnaround across Sectors 2, 29, 69, 96, 107 (`b/R_1 = 0.859 → 0.714 → 0.204 → 0.287 → 0.532`, model-free `w_40 = 3.37 → 4.79 → 6.73 → 6.57 → 5.75 h`, steady `7.053 ± 0.064 ppt` secondaries, `+1.217 d` eclipse-separation shift modulo `20.8561399 d`, `65.7-min` ETVs), pixel-level SPOC TPF localization (`r = 0.025"–0.065"` on primaries; two tested resolved neighbors disfavored by `Δχ² ≥ +147`), and hard-constrained simultaneous `DOP853` (`rtol = 1e-10`, verified at `1e-12`) 3-body photodynamical fit (`M3_pro_cross_lt90`: `χ²_data = 86.74 / 99` nominal DOF, `rχ² = 0.876`, primary RMS `0.24 min`, `i_mut = 16.20 ± 0.32°` consistent with Gaia DR4 `K2A0` row `719`, three model-inferred `90°` roots in `2024`, predicted primary eclipse turn-off after `~2028-12-10 TDB`). All 14/14 Skydex PR #8 reproduction files are bundled verbatim (huge raw MAST `.fits` TPFs are omitted from git and re-fetched on demand by `s6a_fetch_tic34040424_tpfs_and_dr4.py`).  
  → [Wave 10A Dossier](research/wave10A_tic134100174_defense_and_triples_survey.md) | [`TIC 34040424` Code, Receipts & NPZ](code/wave10/tess_precessing_triples_survey/)
- **`AAS85651` (`TIC 134100174`) *ApJL* Revision-1 Referee Defense Package:** Bryson-style empirical shifted-template TPF localization (`p2`), hard in-solve `f_3 >= 0` uniform `rtol = 1e-10` joint photodynamical refit (`p3c`: `M0 χ² = 149.571` vs hard-boundary `M2 χ² = 2,298.283`, free-jitter `Δ(-2 ln L) = +149.51 / +149.45`, `80/80` Sector 10 concealment, sampled 320-yr re-emergence forecast), and untouched submitted *ApJL* archive (`manuscript_letter_tic134100174/`).  
  → [`AAS85651` Defense Package](code/wave10/tic134100174_referee_prep/)

### 3. Wave 10B — `HIP 11526` (`HD 15305` / `Gaia DR4 131473694870545152`, Skydex PR #9) & All-Sky Short-Period NSS × HGCA Survey
- **`HIP 11526` (`135 pc`, `G = 8.463`, `F1–F2V` `γ Dor`-like pulsator — `PASS_WITH_CAVEATS`):** Coordinate-specific joint Gaia DR4 (`52` clean AL transits, `23` RVs) + Brandt HGCA multi-branch modeling (`0.8–6.0 M☉`) yields `χ²_min = 68.440` (`M_3 = 2.184 M☉, P = 52.05 yr`), `Δχ²(1.45 M☉) = +64.25` (`8.02σ`), continuous verified `3σ ≥ 1.868 M☉` (`1.858 M☉` finer DR3 epochs; `1.874 M☉ / 8.06σ` zero-RV; conditional `2.73–3.28σ` without `pm_HIP`), open upper tail to `3.0–4.2 M☉` (including a corrected short-period `37 yr, 3.0 M☉` branch at `84.8 mas, PA 173.5°`), `N = 48` variability-induced photocenter motion (`VIM`: `f_const = +0.00161 ± 0.00196`, `3σ < 0.0075`), and consistent `3.0 Gyr` MIST companion matrix distinguishing single NS/mass-gap BH, cool double WD, and hybrid `1.30 M☉ WD + 2 × 0.45 M☉` (`ΔK_s = 3.14`) architectures for 2027 all-PA speckle/AO and spectroscopic follow-up. Also catalogs 8 clean sub-Chandrasekhar hierarchical triples (`PASS_NEW_TRIPLE`) and 5 luminous/downgraded systems across the 14 elite finalists.  
  → [Wave 10B Dossier](research/wave10B_dark_outer_tertiaries.md) | [2027 Observing Brief](outputs/publication/hip11526_ao_package/HIP11526_2027_OBSERVING_BRIEF.md) | [Track 10B Scripts & Receipts](code/wave10/track10B_dark_tertiaries/) | [Red-Team 10B](code/wave10/redteam_10B/)

---

## Honest 3-Tier Script Reproducibility Matrix

| Tier | Reproducibility Scope | Scripts & Commands | Notes |
| :---: | :--- | :--- | :--- |
| **Tier 1** | **100% Offline-Executable** (zero network calls; all inputs bundled in this repo) | `verify_release_offline.py` (`[7/7]` fail-closed suite); `manuscript_arxiv_astro_ph_IM/dr4_client_sanitize.py`; `outputs/publication/arxiv_gaia_dr4_audit/build_arxiv_figures.py`; `wave8_discoveries/track8A_hip18880_wide_bh/rt7_verify_codex_hip18880.py` | Verified cleanly from a fresh unzip of this release (`v1.5.1`) with zero network access. |
| **Tier 2** | **Live Public Network Reproducers** (queries official ESA Gaia CDN77 / ESAC TAP / VizieR / MAST directly, no proprietary data) | `esa_bug_evidence/reproduce_dr4_tperi_bug.py`; `code/wave10/tess_precessing_triples_survey/s6a_fetch_tic34040424_tpfs_and_dr4.py`; `code/wave10/tic134100174_referee_prep/p1_fetch_spoc_tpfs_and_asas.py`; `code/wave10/track10B_dark_tertiaries/step6a_bd29_419_antiscoop_and_galex.py`; `wave9_discoveries/track9B_tic134100174_precessing_triple/s6a_fetch_stage2_verification.py` | Re-fetches public ESA/MAST/VizieR products (including large raw MAST SPOC `.fits` TPFs omitted from git); compact frozen receipts and light-curve Parquets are archived alongside each script. |
| **Tier 3** | **Archival Multi-GB Mirror Provenance Scripts** (read multi-GB local Gaia DR4 Parquet tables or raw SPOC `.fits` TPFs omitted from git; all final JSON/CSV/NPZ receipts & figures are bundled verbatim and verified by Tier 1) | `code/wave10/tess_precessing_triples_survey/{s6b,s6c,s6c_global_polish,s6d}*.py`; `code/wave10/tic134100174_referee_prep/{p2,p3c,p4}*.py`; `code/wave10/track10B_dark_tertiaries/{step6,step7}*.py`; `code/wave10/redteam_10B/rt10b_3_*.py`; Wave 8 / Wave 9 screening & calibration scripts | Retained verbatim (with local machine paths scrubbed to portable relative roots) for full methodological transparency. Note: NASA Cycle 23 Dual-Anonymous Peer Review (DAPR) files and private correspondence are strictly excluded from this public archive. |

---

## Preserved `v1.0.1`–`v1.4.0` Deliverables
- `Wave 9B` (`TIC 134100174` Stage 2 rebuild & submitted *ApJL* letter bundle `manuscript_letter_tic134100174/`), `Wave 9C` (reworked `1.18M` Gaia DR4 `EclipsingBinary` mass-ratio calibration + `RNAAS` bundle `manuscript_rnaas_eb_mass_ratio/`), `Wave 9A` (`G1970` survivor & `G5865`/`HIP 54499`/`HIP 50576` impostors), `HIP 18880` approved `RNAAS` Draft v4 (`manuscript_rnaas_hip18880/`), `Wave 8A-Rescue` `38/38` low-mass wide-BH null + `4U 1700+24` blind recovery, `Wave 8B`/`8C`, Targets #01–#06, Wave 6/7 refutations, 4 official ESA MD5-verified Parquet shards, and zero-CDN interactive HTML explorer (`docs/index.html`).

---

## Generative AI & Verification Disclosure
See [`AI_DISCLOSURE.md`](AI_DISCLOSURE.md). Research design, verification gates, retractions, and sole human accountability are by **River Tamoor Baig** (`ORCID: 0009-0007-9272-9577`); supervised multi-agent workflows powered by Google Antigravity and independent read-only Codex 6.3 Max audits assisted with code generation, orbit fitting, adversarial verification, and drafting.
