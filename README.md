# Gaia DR4 VOParquet/TAP Metadata Audit, Reference Sanitizer, Precessing Triples, and Dark Compact-Object Search (`v1.6.0`)

[![Concept DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25403307.svg)](https://doi.org/10.5281/zenodo.25403307)
[![License: CC BY 4.0](https://img.shields.io/badge/Data%20%26%20Docs-CC%20BY%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)
[![License: MIT](https://img.shields.io/badge/Code-MIT-blue.svg)](LICENSE)

**Author:** River Tamoor Baig ([ORCID: 0009-0007-9272-9577](https://orcid.org/0009-0007-9272-9577), Independent Researcher, `@AlchemistChaos`)  
**Release Version:** `v1.6.0` (`2026-12-27 UTC`; Zenodo Version DOI [`10.5281/zenodo.25679466`](https://doi.org/10.5281/zenodo.25679466); Concept DOI [`10.5281/zenodo.25403307`](https://doi.org/10.5281/zenodo.25403307))  
**Errata & Correction Logs:** [`CORRECTION_HISTORY_v1.4.0.md`](CORRECTION_HISTORY_v1.4.0.md) | [`CORRECTION_HISTORY_v1.3.1.md`](CORRECTION_HISTORY_v1.3.1.md)  
**Archived Technical Audit Notes (`peer_review/`, 4 files):** [`Gaia DR4 Audit (latest)`](peer_review/codex63_arxiv_pass7_signoff.md) | [`Gaia DR4 Audit (earlier)`](peer_review/codex63_arxiv_final_signoff.md) | [`TIC 134100174 & TIC 34040424`](peer_review/codex63_wave10A_final_signoff.md) | [`HIP 11526`](peer_review/codex63_hip11526_final_signoff.md)  
**Interactive Explorer:** [alchemistchaos.github.io/gaia-dr4-dark-companions](https://alchemistchaos.github.io/gaia-dr4-dark-companions/) (`docs/index.html`, zero external CDN dependencies)

This repository archives the data products, machine-readable schemas, reference code, and draft manuscripts from my independent audit of ESA Gaia Data Release 4 (DR4) VOParquet and TAP metadata. It also bundles supporting studies of Gaia DR4 eclipsing-binary mass ratios, precessing hierarchical triple stars (`TIC 134100174` and `TIC 34040424`), and candidate dark companions (`HIP 11526` and `HIP 18880`).

> **Observing Update (`v1.5.2`):** The Neil Gehrels *Swift* Observatory ended science operations on 2026-10-23 and re-entered Earth's atmosphere on 2026-11-04. I have removed all earlier recommendations for future *Swift*/UVOT observations (primarily in the `HIP 18880` follow-up documents). Current 2027 space-UV follow-up targets *HST*/WFC3 UVIS1 `F225W` (Cycle 35 deadline 2027-04-01, with spacecraft roll keeping `HIP 18871` at `114"` off-chip), paired with ground-based optical radial-velocity and blue spectroscopy. Archival *Swift* `2SXPS` upper limits and SVO filter curves remain valid historical references.

## Quick Verification (< 10 Seconds Offline)

You can verify the complete file inventory, cryptographic digests, ESA shard headers, 14-binary radial-velocity timing test, and archived receipts offline with zero network access:

```bash
# Run all 7 fail-closed offline checks (exact 729-entry bidirectional MANIFEST_SHA256.txt equality,
# 4 MD5-verified ESA shards, 14-orbit Delta chi2 = +3,166,037.03 RV test, 23,495 exact int64
# firewall IDs, 142-header / 6,076-field sanitizer audit, HIP 18880 replay, and study receipts):
python3 verify_release_offline.py

# Run the built-in self-test for the Gaia DR4 epoch sanitizer:
python3 manuscript_arxiv_astro_ph_IM/dr4_client_sanitize.py

# Regenerate all 5 Gaia DR4 audit figures into a separate folder so the extracted manifest stays intact:
python3 outputs/publication/arxiv_gaia_dr4_audit/build_arxiv_figures.py --out-dir /tmp/gaia_dr4_figures_out

# Optional live check against ESA Gaia DR4 CDN77 (<3 s, <1 MB):
python3 esa_bug_evidence/reproduce_dr4_tperi_bug.py --xml-only
```

### Tested Python Environment

I tested offline verification and figure regeneration on macOS (Apple Silicon) with zero network access under these versions:

| Package | Tested Version |
| :--- | :--- |
| Python | `3.12.13` |
| `numpy` | `2.5.5` |
| `pandas` | `3.1.2` |
| `scipy` | `1.18.1` |
| `pyarrow` | `26.0.1` |
| `astropy` | `8.0.3` |
| `matplotlib` | `3.11.2` |

*(Optional: `jsonschema >= 4.26` enables external Draft 2020-12 schema checking alongside `dr4_client_sanitize.py`'s built-in validator.)*

## Core Deliverables in `v1.6.0`

### 1. ESA Gaia DR4 VOParquet and TAP Metadata Audit (142 Products)

Across all 10 Gaia DR4 orbital products (6.6 million primary solutions), embedded VOParquet XML headers declare a `J2010.0` (`JD 2455197.5`) time origin while the DR4 Data Model and empirical orbit checks require `J2017.5` (`+2,739.375 d`). Across all 142 public DR4 bulk products (`6,076` column declarations), I also document 23 products with metadata defects absent from ESA's 2026 December 22 Known Issues list, plus bright-star (`G < 13`) DR3-to-DR4 `ipd_gof_harmonic_amplitude` migration percentiles.

- **Draft manuscript & figures (27 pages, 5 figures, 11 tables):** [`manuscript_arxiv_astro_ph_IM/Gaia_DR4_Archive_Audit_Preview.pdf`](manuscript_arxiv_astro_ph_IM/Gaia_DR4_Archive_Audit_Preview.pdf) (`99c849e9f0724034`), LaTeX/figure tarball [`arxiv_gaia_dr4_audit_submit.tar.gz`](manuscript_arxiv_astro_ph_IM/arxiv_gaia_dr4_audit_submit.tar.gz) (`f5961460643c1dfb`; `main.tex` `1a75b4dd064d2b25`), and out-of-place figure builder [`build_arxiv_figures.py`](outputs/publication/arxiv_gaia_dr4_audit/build_arxiv_figures.py) (`1f432b8c36c3e780`, supporting `--out-dir`).
- **XML archive & derived figure inputs:** All 142 representative raw XML headers live in [`code/wave6/trackD/xml_headers/`](code/wave6/trackD/xml_headers/) (`2.1 MB`). All 17 derived figure inputs are bundled, including [`pass5_phase_cdf.json`](manuscript_arxiv_astro_ph_IM/pass5_phase_cdf.json) (`a91a9c9f3634652d`), [`pass5_ipd_percentiles.json`](manuscript_arxiv_astro_ph_IM/pass5_ipd_percentiles.json) (`c344d48ccce469fc`), [`pass5_receipts.json`](manuscript_arxiv_astro_ph_IM/pass5_receipts.json) (`0f2ea7c8dfed587f`), and the lossless 6-column `115,167`-row `hgca_dr4_master.parquet` projection. (The full 229-column `108 MB` `hgca_dr4_master_full229cols.parquet` remains archived on GitHub Release `v1.5.0`.)
- **Schema, rules, & reference client sanitizer:** [`dr4_metadata_rules.schema.json`](manuscript_arxiv_astro_ph_IM/dr4_metadata_rules.schema.json) (`f4d48bd3b0c3cd61`, Draft 2020-12), [`dr4_metadata_rules.json`](manuscript_arxiv_astro_ph_IM/dr4_metadata_rules.json) (`86cf555ac32a64b9`), and [`dr4_client_sanitize.py`](manuscript_arxiv_astro_ph_IM/dr4_client_sanitize.py) (`ab65330efc9ed073`). Sweeping all `6,076` column declarations matches `46/46` explicit epoch rules and leaves `32/32` audited `*_error*` columns unshifted (`6,030 UNREVIEWED`, `36 OK`, `4 NO_ORIGIN`, `3 QUARANTINE`, `2 OBMT_NS`, `1 CANDIDATE_OBMT_UNCONFIRMED`).

### 2. Morphology-Stratified Gaia DR4 `EclipsingBinary` Mass-Ratio Calibration

Photometric mass ratios in Gaia DR4 `nss_two_body_orbit` fail by more than `2x` in `44.4%` (`12/27`) of fitted detached Gaia SB2s and `38.9%` (`7/18`) of disjoint SB9 binaries, while `103,099` unfitted `S1S2*` rows store random template seeds. After applying ESA's Known-Issues exclusions (`560` excluded and `686` component-swapped sources), the joint `EclipsingSpectroSB2` control yields `0/35` failures (`0/40` raw). An exploratory depth cut (`>= 0.35 mag`) on SB9 contact-like binaries separates `0/18` failures from `5/11` shallow systems (`p = 0.0039`; exact look-elsewhere permutation rate `1.64%`, `1,950/118,755`).

- **Draft note & figure:** [`manuscript_rnaas_eb_mass_ratio/main.tex`](manuscript_rnaas_eb_mass_ratio/main.tex) (`b52df4750fb401bd`), [`fig1_eb_mass_ratio_calibration.pdf`](manuscript_rnaas_eb_mass_ratio/fig1_eb_mass_ratio_calibration.pdf) (`0308ae9bcebddefd`), and [`rnaas_gaia_dr4_eb_mass_ratio_submit.tar.gz`](manuscript_rnaas_eb_mass_ratio/rnaas_gaia_dr4_eb_mass_ratio_submit.tar.gz) (`ac72795eaa6dc0ff`).
- **Exclusion-aware calibration code & receipt:** [`wave9_eb_mass_ratio_reliability/step4_exclusion_aware_eb_calibration.py`](wave9_eb_mass_ratio_reliability/step4_exclusion_aware_eb_calibration.py) (`8a72f8dd2831bb6f`) and [`step4_exclusion_aware_eb_calibration_receipt.json`](wave9_eb_mass_ratio_reliability/step4_exclusion_aware_eb_calibration_receipt.json) (`2d38df3a8ef8a0de`).

### 3. Precessing Hierarchical Triples (`TIC 34040424` and `TIC 134100174`)

I model two eclipsing binaries whose TESS light curves show rapid nodal precession driven by inclined third stars.

- **`TIC 34040424` (`TYC 6988-542-1`, `Gaia DR4 2334050846881528576`, Skydex PR #2974):** Unites 16 public ESO HARPS spectra (`1,067.96 d = 3.51` outer orbits, `48.47 km/s` swing, with 3 simultaneous NIRPS cross-checks), 19 years of photometry (`2007 Oct 4` SuperWASP-South graze, `2014-2026` ASAS-SN V3, and 5 TESS SPOC 2-min seasons), 12 sub-arcsecond KiDS DR5 / VISTA VIKING / Legacy Surveys DR10 cutouts, and raw Gaia DR4 astrometry/RVS on one unified `BJD_TDB` clock. Reconciled zero-prior masses give `m_1 = 1.065 +/- 0.013 Msun` (summary fit `1.0654 + 0.34865 + 0.16438 Msun`, `i_mut = 15.849 +/- 0.098 deg`, HARPS RMS `4.78 m/s`), with primary eclipses ending in late 2028 and secondaries dropping below `1 ppt` after `2031 Jan 12`. See the 18-page draft manuscript and 5 figures in [`manuscript_ojap_tic34040424/`](manuscript_ojap_tic34040424/) (`TIC34040424_OJAp_Preview.pdf` `c40500cd4aa1299e`, tarball `e452e7d012629738`, `main.tex` `bd606d6d4a828af9`), plus the `wave14_reproducibility_bundle_v1.6.0.tar.gz` release asset (`b15e2430de306b94`) and archived `v1.5.2` photodynamical baseline in [`code/wave10/tess_precessing_triples_survey/`](code/wave10/tess_precessing_triples_survey/) and [`research/wave10A_tic134100174_defense_and_triples_survey.md`](research/wave10A_tic134100174_defense_and_triples_survey.md).
- **`TIC 134100174` (`Gaia DR4 5407740790666066816`):** Includes shifted-template SPOC TPF localization (`p2`), hard `f_3 >= 0` uniform `rtol = 1e-10` joint photodynamical refits (`p3c`: `M0 chi2 = 149.571` vs. `M2 chi2 = 2,298.283`, free-jitter `Delta(-2 ln L) = +149.51 / +149.45`, `80/80` Sector 10 eclipse concealment), and the arXiv preprint bundle in [`manuscript_letter_tic134100174/`](manuscript_letter_tic134100174/) (`main.tex` `2e364b2cfc92e9da`, preview PDF `0805c9b16b8f9097`, tarball `93cb514b0568be1b`) alongside [`code/wave10/tic134100174_referee_prep/`](code/wave10/tic134100174_referee_prep/).

### 4. Joint Hipparcos and Gaia DR4 Dark-Companion Candidates (`HIP 11526` and `HIP 18880`)

Companion classifications for both systems remain conditional on the dynamical and photometric models tested.

- **`HIP 11526` (`HD 15305` / *Tian Xin*, `Gaia DR4 131473694870545152`, `134 pc`, `G = 8.463`, Skydex PR #2975):** Incorporates 6 public SDSS-IV APOGEE-2 DR17 H-band visits (`R = 22,500`, star-level `S/N = 1,238.8`) calibrating `M_1 = 1.392 Msun` (`M_2 = 2.113 Msun` short-branch optimum at `52.15 yr`, floor `>= 1.803 Msun`; Bayesian median `2.237 Msun`, 95% interval `1.957-2.878 Msun`) alongside empirical H-band injection-recovery, Gaia VIM (`Delta G >= 4.80`), and GALEX FUV (`15.676 +/- 0.029 AB`) audits. See [`manuscript_rnaas_hip11526/`](manuscript_rnaas_hip11526/) (`HIP11526_TianXin_RNAAS_Preview.pdf` `93d093feb832600f`, `main.tex` `061c94b3e8e5b54d`, tarball `8d7c76ffa6bf536e`), [`HIP11526_2027_OBSERVING_BRIEF.md`](outputs/publication/hip11526_ao_package/HIP11526_2027_OBSERVING_BRIEF.md) (`fcd8105d0c66b2e8`), [`research/wave10B_dark_outer_tertiaries.md`](research/wave10B_dark_outer_tertiaries.md), [`code/wave10/track10B_dark_tertiaries/`](code/wave10/track10B_dark_tertiaries/), and [`code/wave10/redteam_10B/`](code/wave10/redteam_10B/).
- **`HIP 18880` (`HD 25140` / `BD+58 687` / `SAO 24363` / `TYC 3730-975-1`, `Gaia DR4 470429112263179520`, `V = 8.14`):** Incorporates calibrated Gaia DR3 GSP-Spec (2026) giant provenance (`FlagLRM = 9`), raw 77-abscissa Hipparcos-1 IAD and `107.6 yr` `AC2000.2` chord checks (`M_2 = 5.76-6.11 Msun` for `M_1 = 5.10-5.75 Msun`, conditional `3 sigma` floors `4.33-4.61 Msun` on HGCA and `4.18-4.19 Msun` on direct IAD or omitting `mu_HIP`), Edenhofer+ (2024) 3D dust (`A_V = 1.54-1.75`), 4-epoch VLASS 3 GHz upper limit (`< 0.192 mJy`), archival `U`/XP blue-excess audit (`U-V = -0.173 +/- 0.057 mag`), and paired low-gravity *HST*/WFC3 UVIS1 `F225W+F275W` red-leak calculations (`4.33%` giant leak in `F275W`). See [`manuscript_rnaas_hip18880/`](manuscript_rnaas_hip18880/) (`HIP18880_RNAAS_Preview.pdf` `757f1705f90344d5`, `main.tex` `34568653396dd752`, tarball `a97e90b162b803dd`), [`target_packets/PACKET_06_HIP18880_HD25140_WideBH_Candidate.md`](target_packets/PACKET_06_HIP18880_HD25140_WideBH_Candidate.md), [`code/wave8/redteam_8A/verify_hst_wfc3_f225w_contrast.py`](code/wave8/redteam_8A/verify_hst_wfc3_f225w_contrast.py) (`bd2605cf1cc20fdd`), [`outputs/wave8/track8A_hip18880_wide_bh/hst_wfc3_f225w_contrast_verification.json`](outputs/wave8/track8A_hip18880_wide_bh/hst_wfc3_f225w_contrast_verification.json) (`38cb1500f59f4a28`), and [`wave8_discoveries/track8A_hip18880_wide_bh/`](wave8_discoveries/track8A_hip18880_wide_bh/).

## Reproducibility Scope (3 Tiers)

Some upstream scripts read multi-GB local Gaia DR4 mirrors or raw MAST `.fits` Target Pixel Files omitted from Git. All derived inputs, JSON/CSV/NPZ receipts, and verification targets are bundled verbatim:

| Tier | Scope | Scripts | Notes |
| :---: | :--- | :--- | :--- |
| **Tier 1** | **Offline-executable** (zero network calls; all inputs bundled) | `verify_release_offline.py`, `manuscript_arxiv_astro_ph_IM/dr4_client_sanitize.py`, `outputs/publication/arxiv_gaia_dr4_audit/build_arxiv_figures.py --out-dir /tmp/dr4_figs`, `wave8_discoveries/track8A_hip18880_wide_bh/rt7_verify_codex_hip18880.py` | Runs cleanly on a fresh extraction. Use `--out-dir` when rebuilding figures so manifest hashes stay valid. |
| **Tier 2** | **Public network reproducers** (queries ESA CDN77, ESAC TAP, STScI, VizieR, or MAST directly) | `esa_bug_evidence/reproduce_dr4_tperi_bug.py`, `code/wave8/redteam_8A/verify_hst_wfc3_f225w_contrast.py --fetch`, `code/wave10/tess_precessing_triples_survey/s6a_fetch_tic34040424_tpfs_and_dr4.py`, `code/wave10/tic134100174_referee_prep/p1_fetch_spoc_tpfs_and_asas.py`, `code/wave10/track10B_dark_tertiaries/step6a_bd29_419_antiscoop_and_galex.py`, `wave9_discoveries/track9B_tic134100174_precessing_triple/s6a_fetch_stage2_verification.py` | Re-fetches public archive products (including raw MAST SPOC `.fits` TPFs and STScI WFC3/CK04 reference files) using no proprietary data. |
| **Tier 3** | **Archival provenance scripts** (read local multi-GB Gaia DR4 mirrors or raw TPFs omitted from Git) | `code/wave10/tess_precessing_triples_survey/{s6b,s6c,s6c_global_polish,s6c_reconverge_rtol1e12,s6d}*.py`, `code/wave10/tic134100174_referee_prep/{p2,p3c,p4}*.py`, `code/wave10/track10B_dark_tertiaries/{step6,step7}*.py`, `code/wave10/redteam_10B/rt10b_3_*.py`, `wave9_eb_mass_ratio_reliability/step4_exclusion_aware_eb_calibration.py`, earlier screening scripts | Kept verbatim with portable relative paths; all resulting JSON, CSV, and NPZ receipts are bundled and checked by Tier 1. |

## Earlier Archived Materials (`v1.0.1` to `v1.4.0`)

Earlier deliverables remain intact for full provenance: the `G1970` survivor and impostor downgrades (`G5865`, `HIP 54499`, `HIP 50576`), the 38-star low-mass wide-BH null and `4U 1700+24` blind recovery, Targets #01 through #06, four MD5-verified official ESA Parquet shards, the zero-CDN HTML explorer (`docs/index.html`), and the historical `v1.0.1` release note ([`README_DATA_RELEASE.md`](README_DATA_RELEASE.md)).

## Licensing and AI Disclosure

- **Dual License ([`LICENSE`](LICENSE)):** Author-generated data tables, derived catalogs, JSON schemas, documentation, figures, and HTML reports use **CC BY 4.0**. Python scripts use the **MIT License**. Upstream astronomy telemetry follows each mission's public data terms.
- **Generative AI Disclosure ([`AI_DISCLOSURE.md`](AI_DISCLOSURE.md)):** I designed the research program, set all verification rules and retractions, reviewed all outputs, and hold sole authorship and accountability (`River Tamoor Baig`, ORCID `0009-0007-9272-9577`). Supervised multi-agent workflows (Google Antigravity) and read-only code/data audits (Codex 6.3 Max) assisted with scripting, orbit fitting, adversarial checking, and drafting.
