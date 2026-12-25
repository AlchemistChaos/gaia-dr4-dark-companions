> **Historical Release Note (`v1.0.1`, 2026-12-19):** This document is preserved verbatim as the original `v1.0.1` archive overview and is **superseded by [`README.md`](README.md)** for the current `v1.5.2` release (which includes 7 offline verification stages, updated manifests, and all subsequent Wave 6–10 analyses).

# Gaia DR4 Multi-Survey Dark Compact-Object Search & Upstream ESA Metadata Disclosure — Frozen Publication Data Release

- **Release Version:** `v1.0.1` (`2026-12-19 UTC`; Zenodo DOI: `doi:10.5281/zenodo.25403308`)
- **Footprint:** `~31 MB` uncompressed (`~20.5 MB` Zenodo ZIP; 100% offline-reproducible on local storage; `$0.00` commercial API spend; zero external downloads required to verify all results)
- **Integrity:** Every file is SHA-256 indexed in `MANIFEST_SHA256.txt` and verified by `verify_release_offline.py`.

---

## 1. Quick-Start Verification (100% Offline, < 5 Seconds)

Requires only standard scientific Python (`numpy`, `scipy`, `pandas`, `pyarrow`, `matplotlib`; `emcee` optional for re-running MCMC chains):

```bash
python3 verify_release_offline.py
```

`verify_release_offline.py` performs five independent offline checks with zero network calls:
1. Validates **every** SHA-256 checksum in `MANIFEST_SHA256.txt` bit-for-bit.
2. Reads `IVOA.VOTable-Parquet.content` directly from **4 untouched, ESA `_MD5SUM.txt`-verified official Gaia DR4 Parquet shards** (`esa_bug_evidence/esa_official_shards/*.parquet`), proving the `<TIMESYS timeorigin="2455197.5">` (`J2010.0`) contradiction on `t_periastron*`, the omitted `ref=` on `eclipse_time_*`, and the `unit="km.s**-1"` defect on `arg_periastron2` & `arg_periastron2_error`.
3. Re-runs a clean-room, zero-free-parameter Newton–Raphson Keplerian RV solver on **14 independent eccentric Gaia DR4 orbits (`531` clean RVs across all 5 core tables)**, verifying $\chi^2_{\rm XML} = 3,166,932.26 \to \chi^2_{\rm J2017.5} = 895.23$ ($\Delta\chi^2 = +3,166,037.03$, `14/14` unanimous).
4. Audits the unified known-compact-object exclusion firewall (`firewall/known_compact_objects.csv`, updated with Varun Mathur's Dec 13, 2026 Zenodo/Skydex disclosures including `KIC 6448982` / `2077614911039516928` as a positive control), confirming `0` firewall hits for `472003196296355712`, `5788346533133183744`, and `1398283438516900096`.
5. Summarizes the Wave 4 ZP-parallax & $A_G$-extinction patched posteriors (`posteriors_and_chains/clean_refit_summary_v2.json`).

To also verify the primary ESA VOParquet bug **live** against ESA CDN77 (~40 s):
```bash
python3 esa_bug_evidence/reproduce_dr4_tperi_bug.py
```

---

## 2. Directory Inventory

### `esa_bug_evidence/` — Tier 0 ESA Gaia DR4 Metadata Disclosure Bundle
- `ESA_DPAC_BUG_REPORT.md` — Diplomatic technical disclosure covering:
  - **Primary Defect:** `t_periastron*` bound to `<TIMESYS timeorigin="2455197.5">` (`J2010.0`) instead of true numerical `J2017.5` (`2457936.875`, exact `+2,739.375000 d` offset) across `6,595,803` primary orbital rows (`7` tables; `99.9994%` inside `[-P/2, +P/2]` on `NssTwoBodyOrbit` with `34` `VIMO` rows; `RvCombinedOrbitalSolutions` verified via XML + distribution).
  - **Bonus Bug A:** `eclipse_time_primary` / `eclipse_time_secondary` omit `ref=` (`1,188,430` populated rows in `NssTwoBodyOrbit`, `0` in `_supp`, `96.45%` positive, proven J2017.5-referenced via `median(|Δφ|) = 0.000000` across `1,143,300` near-circular EBs).
  - **Bonus Bug B (Upstream Data Model / TAP + VOParquet):** `arg_periastron2` & `arg_periastron2_error` declare `km / s` (`km.s**-1`) in BOTH upstream Gaia DR4 TAP schemas and VOParquet XML across `2,623` populated rows storing degrees (`max(err) = 572,957,786,112.0 = 10^{10}\,\mathrm{rad}\times 180/\pi`).
  - **Community Schema Advisories:** `EpochAstrometryGoldenSample` missing `<TIMESYS>`, plus a community threshold warning against porting DR3 `ipd_gof_harmonic_amplitude > 0.15` cuts directly to DR4 (following ESA's documented DR3 G-band-flux bug fix, DR4 values increase `2.10×–6.07×` across `N = 5,164` mutually clean `RUWE < 1.2` stars and `41.45×` on our `N = 345` `RUWE > 1.4` binary outlier sample).
- `esa_official_shards/` — 4 untouched official ESA CDN77 Parquet shards verified bit-for-bit against ESA `_MD5SUM.txt`: `BhTwoBodyOrbit.parquet`, `NssMultipleOrbits_000_001_001.parquet`, `NssTwoBodyOrbitSupp_000_001_001.parquet`, `RvsTwoBodyOrbit_000_001_001.parquet`.
- `raw_xml_headers/` — All 14 verbatim `.votable.xml` VOParquet headers extracted from ESA CDN77 + `archive_wide_t_periastron_stats.json`.
- `reproduce_dr4_tperi_bug.py`, `esa_voparquet_xml_extract.txt`, `repro_results.json`, `tperi_bug_proof.png`, `gate4_t_periastron_proof.png`, and offline empirical RV/AL Parquets (`raw_epoch_rv.parquet`, `targets_catalog.parquet`, `raw_epoch_astrometry.parquet`, `astrom_targets_catalog.parquet`, `gate4_empirical_results.json`).

### `raw_finalists/` — Compact Raw Inputs for All 8 Wave-2 Finalists
- `final8_gaia_source_dr4.parquet` (all 123 DR4 `GaiaSource` columns including `tentative_parallax_bias` & `ag`)
- `final8_epoch_astrometry_strict.parquet`, `final8_epoch_rv_single.parquet`
- `final8_rvs_mean.parquet` (961-bin vacuum RVS mean spectra), `final8_xp_cont.parquet` (BP/RP continuous spectra)
- `final9_apstar_visits.parquet`, `apogee_dr17_full_aspcap.parquet`, `finalists_sdss_dr19_aspcap.parquet`
- Individual raw DR4 epoch caches for `472003196296355712`, `1398283438516900096`, and `5788346533133183744` (`tbo_supp`, `masses_supp`, `epoch_astro_full`, `rvs_single`).

### `posteriors_and_chains/` — Wave 4 Patched Refits, MCMC Chains & Multi-Lane Forensic Audits
- **Wave 4 Bug-Fixed Refits (ZP-corrected parallax + $A_G$-corrected `M_{G,0}` + exact Pecaut & Mamajek knots):**
  - `refit_clean_472003_139828.py`, `clean_refit_summary_v2.json`
  - `472003196296355712_chains_v2_zp.npz` & `plots/472003196296355712_joint_mcmc_v2_zp.png` — **Target Packet #1:** Unpublished edge-on (`i = 88.6°–88.8°`), ultra-dark (`l95 = 3.1%–3.5%`) **Heavy Neutron Star Candidate** (`M_1 = 1.25–1.75 M_sun` non-ASPCAP consensus $\implies M_2 = 1.75–2.05 M_sun$; `~2.4 M_sun` lower mass gap only if high-resolution optical `Fe I/Fe II` spectroscopy proves `logg >= 2.75` despite APOGEE's `v_micro = 0.303 km/s` grid-edge failure).
  - `1398283438516900096_chains_v2_zp_pure45.npz` & `plots/1398283438516900096_joint_mcmc_v2_zp_pure45.png` — **Methodology Benchmark Only (Pure `N = 45` `37 DR4 + 8 APOGEE` fit, dropping dirty LAMOST MRS `SNR = 2.4` row):** Rescued `11.79 yr` `OrbitalPoorlyConstrained` (`OPC`) $\to$ `7.18 yr` circular orbit (`M_1 = M_2 = 0.97 ± 0.06 M_sun`); NOT a compact-object discovery claim because single Sun-like MS (`l = 1.7%`) and `0.49+0.49` M+M (`l = 0.06%`) companions remain unfalsifiable around a `~60 L_sun` giant.
  - `recompute_all8_m2_posteriors_v2.py`, `all8_m2_sensitivity_matrix_v2.{json,parquet}`.
- **451-ly Solar Twin `5788346533133183744` (`TYC 9420-878-1`):**
  - `5788346533133183744_mcmc_chains.npz`, `5788346533133183744_mcmc_summary.json`, `plots/5788346533133183744_joint_mcmc.png`, `archival_southern_rv_search.json`, `eso_raw_simbad_verified.json` — **Target Packet #2:** Unpublished `451 ly` (`138.3 pc` ZP-corrected; `454 ly` raw parallax) bright solar twin (`G = 10.37`) hosting an ultra-eccentric (`e = 0.847`, `P = 6.91–6.95 yr`, `i ~ 8°`) **Compact-Remnant Binary Candidate** (`M_2 = 1.19–1.25 M_sun` ZP-consistent under `l = 0`, `1.27` raw parallax; 10-band Gaia+2MASS+WISE SED + photocenter dilution kill all single MS & MS+MS inner triples at `6.1σ–11.8σ` SED and `12.1σ–18.0σ` dilution, leaving single `1.19–1.25` WD, `0.60+0.60` double CO WD, or `0.78–0.85 WD + 0.35–0.45 M-dwarf`; next sharp `~5.8–5.9 km/s` periastron plunge in `2029.2`).
- **Multi-Lane Spectral, Time-Domain, Lie-Detector & Novelty Audits:**
  - `xp_rvs_audit_results.{json,parquet}`, `plots/rvs_ca2_paschen_grid.png`, `plots/xp_blue_excess_grid.png` *(note: XP F-dwarf limits suffered `R² = 0.987` collinearity and are NOT cited as independent F-dwarf inner-triple exclusions)*
  - `alpha_gate1_results.json`, `alpha_gate2_summary.json`, `gate3_dr4_cdn.json`, `gate3_novelty.json`, `gate3_sed_xray_radio.json`, `gate3_timedomain.json`, `wave3_zenodo_skydex_gate.json`
  - `bonus_rescue_report.json`, `c2d_cone_rescue.parquet`, `alpha_accel_rv_audit.parquet`.

### `firewall/` — Unified Exclusion Firewall
- `known_compact_objects.csv` — Consolidated catalog of known/published Gaia DR3/DR4 compact-object & BH/NS/WD candidates (including Gaia BH1–BH4, El-Badry+24, Shahaf+24/26, GAMS DR4, Askully `ASK-2612.00018`, and Varun Mathur's Dec 13, 2026 Zenodo/Skydex disclosures `KIC 6448982` / `2077614911039516928` & `TYC 3236-180-1`).

---

## 3. Data Provenance & Licensing
All raw astronomy observations are derived exclusively from public ESA Gaia DR4, SDSS/APOGEE DR17/DR19, LAMOST DR11/DR12, GALAH DR3/DR4, DESI DR1, 2MASS, AllWISE, SkyMapper, TESS, and ESO public archives. Analysis code and derived products in this bundle are provided for open scientific verification and reproducibility.
