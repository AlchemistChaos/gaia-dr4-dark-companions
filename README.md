# Gaia DR4 Dark Compact-Object Search & Archive-Wide ESA Metadata Disclosure (`v1.1.0`)

[![Concept DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25403307.svg)](https://doi.org/10.5281/zenodo.25403307)
[![License: CC BY 4.0](https://img.shields.io/badge/Data%20%26%20Docs-CC%20BY%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)
[![License: MIT](https://img.shields.io/badge/Code-MIT-blue.svg)](LICENSE)

**Author:** River Baig ([ORCID: 0009-0007-9272-9577](https://orcid.org/0009-0007-9272-9577), Independent Researcher)  
**Release Version:** `v1.1.0` (`2026-12-19 UTC`; Concept DOI [`10.5281/zenodo.25403307`](https://doi.org/10.5281/zenodo.25403307); ESA Gaia Helpdesk Ticket `GAIASD-1345`)  
**Interactive Offline/Live Explorer:** [alchemistchaos.github.io/gaia-dr4-dark-companions](https://alchemistchaos.github.io/gaia-dr4-dark-companions/) (`docs/index.html`, zero external CDN dependencies)

---

## Quick Verification (< 5 Seconds Offline / Live Against ESA CDN77)

```bash
# 100% offline verification (validates 100% of repo SHA-256 digests, 4 official ESA MD5-checked shards,
# 14-orbit Δχ² = +3,166,037.03 RV proof, 23,930-row firewall, and patched MCMC posteriors):
python3 verify_release_offline.py

# Fast live XML-header check against ESA Gaia DR4 CDN77 (<3 s, <1 MB; writes to ./repro_live_output/):
python3 esa_bug_evidence/reproduce_dr4_tperi_bug.py --xml-only

# Full live 8-orbit RV + XML check against ESA Gaia DR4 CDN77 (~40 s on broadband; writes to ./repro_live_output/):
python3 esa_bug_evidence/reproduce_dr4_tperi_bug.py

# Re-run cold-clone M2 sensitivity matrix (writes to ./repro_m2_output/):
python3 posteriors_and_chains/recompute_all8_m2_posteriors_v2.py
```

---

## Summary of Red-Team-Verified Results (`v1.0.1` + `v1.1.0` Wave 6 Expansion)

### 1. Complete 142-Table ESA Gaia DR4 Archive Metadata Audit (`GAIASD-1345`)
Full reports: [`esa_bug_evidence/ESA_DPAC_BUG_REPORT.md`](esa_bug_evidence/ESA_DPAC_BUG_REPORT.md) · [`wave6_discoveries/track6D_142table_archive_audit/WAVE6_TRACK6D_142TABLE_AUDIT.md`](wave6_discoveries/track6D_142table_archive_audit/WAVE6_TRACK6D_142TABLE_AUDIT.md) · [142-Table CSV](wave6_discoveries/track6D_142table_archive_audit/archive_142_tables_audit.csv)

Auditing **142 / 142 public ESA Gaia DR4 VOParquet product tables (`6,076` columns)** against live ESA TAP schemas and ESA's live Gaia DR4 Known Issues page (`2026-12-19 UTC`) verifies **103 tables clean** while uncovering **21 defective orbital/archive tables** (`7` Wave 4 orbital tables + **`14` newly discovered Wave 6 tables across `NEW-01`–`NEW-07`**):

- **Orbital `<TIMESYS>` Defect Expanded to `10 / 10` Orbital Tables (`6,596,994` primary orbits):** `t_periastron*` is bound to `J2010.0` (`2455197.5`) in XML while storing `J2017.5` (`2457936.875`, `+2,739.375 d`; `Δχ²_RV = +3,166,037.03` across 14 orbits, Gaia BH1 AL RMS `1.586 → 0.036 mas`, and `ResolvedPairOrbit` sky residual `159.49 → 20.25 mas`).
- **`NEW-01` — 3 Malformed XML Headers Crashing `astropy.io.votable` & `ElementTree` (`7,956,211` rows):** Unescaped `<Fg>` in `NssAccelerationAstro` & `NssAccelerationAstroSupp` (`L353:10`) and unescaped `&` in `GravLensInputList` (`2021A&A`, `L82:78`).
- **`NEW-02` / `NEW-05` / `NEW-06` — Upstream TAP + XML Unit Typos:** `ApEmission.activityindex_t2_{spec,phot,espcs}_uncertainty` (`32,708,467` values) declares `unit="mm"` (`10^6×` typo) while storing `nm`; `AllSourceRvs.scan_angle_signal_significance` (`38,692,178` rows) declares `km.s**-1` on dimensionless `stat.snr`; `VariAgn` slopes (`1,966,371` rows) declare `unit="mag"` missing `/d`; `NssMultipleOrbits*.arg_periastron2*` (`2,623` rows) declares `km/s` on degrees.
- **`NEW-03` / `NEW-04b` / `NEW-07` — Additional `<TIMESYS>` & VOUnit Bugs:** `VariMicrolensing` (`1,360 / 1,360` rows: Einstein duration `te` bound to `2455197.5`, `tmax` unbound, `t0_parallax` stores undocumented `JD - 2,450,000.0` = `+5,197.500 d`); `+6,722 yr` full-JD double-offset (`RvConstrained*`, `GbotObservation`, `6,725` rows) + `"?ISOTime'"` VOUnit crash + `9` negative `m2_lower` (`-9.21e16 M_Jup`); plus `GumSn`, `SsoObservation`, and `CommandedScanLaw` frame/scale bindings.
- **All-Sky DR3 → DR4 `G = 13.0` CCD Window-Class Calibration Step (`N = 5,691` Unique `RUWE < 1.2` Stars, `12/12` HEALPix-0):** Clean bright 2D-window stars (`G ∈ [7, 13)`, `N = 1,282`) show a `6.99×` median jump in `ipd_gof_harmonic_amplitude` with **`46.3%` exceeding DR3's `0.15` blend cut** (vs `0.23%` in DR3), dropping sharply by `3.1×` right at Gaia's `G = 13.0` 2D→1D window boundary to **`15.2%` (`3.33×`)** for `G ∈ [13, 14)` (`N = 745`).

### 2. Four Unpublished, Red-Team-Cleared Compact-Object Binary Candidates
1. **Target #01 — `Gaia DR4 472003196296355712` (`2M04253116+6036061`, `V = 13.17`, `1.63 kpc`):** Edge-on (`88.6°–88.8°`), `P = 6.86–7.07 yr`, ultra-dark (`l95 ≤ 3.1%–3.5%`) **Heavy Neutron Star Candidate** (`M2 = 1.75–2.05 M☉`). Wave 6 raw APOGEE DR17 pixel forensics prove FERRE's Mg I / Ti II / V I / `[Ce/Fe]` / `[C/N]` anomalies are `VMICRO_WARN` artifacts (`14.1×` Mg I collapse with `logg = 2.48` twin; honest `[Ce/Fe] ≈ +0.00 to +0.16 dex`), LAMOST MRS confirms quiet Hα & Li-poor status, and crowding-corrected 4-sector TESS rejects unsuppressed oscillations at `3.9–5.3σ` (`1.25–1.50 M☉`). Decisive test: **1 `R ≥ 40,000` blue-optical spectrum**.  
   → [Packet #01](target_packets/PACKET_01_472003196296355712_HeavyNS.md) · [Track 6A Forensics](wave6_discoveries/track6A_raw_spectroscopy_forensics/raw-apogee-lamost-tess-forensics.md)
2. **Target #02 — `Gaia DR4 5788346533133183744` (`TYC 9420-878-1`, `G = 10.37`, `451 ly` ZP):** Bright solar twin on an `e = 0.847, P = 6.91–6.95 yr, i ≈ 8°` orbit around an unseen `1.19–1.25 M☉` (`l = 0`) compact remnant (`6.1σ–18.0σ` MS/MS+MS elimination). Wave 6 confirms chromospheric activity via official ESA `gaiadr4.ap_emission` (`+0.01982 ± 0.00035 nm`, `+56.6σ`) and high-SNR RVS twins (`+0.0182 nm`), corroborating `P_rot = 3.67 d`, plus zero archival spectra/AO/UV/X-ray data. Decisive tests: **VLT/SPHERE-GRAVITY AO (`56–62 mas` NOW)**, **HST FUV**, **2029.2 RVs**.  
   → [Packet #02](target_packets/PACKET_02_5788346533133183744_454ly_CompactRemnant.md) · [Track 6A Activity Audit](wave6_discoveries/track6A_raw_spectroscopy_forensics/dr4-rvs-ca-irt-activity-and-archive-audit.md)
3. **Target #03 (`NEW v1.1.0`) — `Gaia DR4 3158024448422975104` (`TIC 374988349`, `407 pc`, `G = 14.88`):** Isolated K5V dwarf in `nss_two_body_orbit_supp` completing **3.0 full cycles** (`P = 685.97 d, e = 0.664, i = 15.4°–16.2°, AMRF = 0.867, M2 = 1.13 [1.07–1.19] M☉`; K35 `p = 0.94`; lone `24.5σ` glitch proved instrumental at apastron; 2D MS+MS photocenter dilution impossible by **`2.65–2.95×`**). **Actionable imminent periastron: `2027-02-18`** (`Dec = +9.94°`, `2*K1 = 13.0–13.7 km/s`).  
   → [Dossier & Figure](wave6_discoveries/track6B_supplemental_compact_remnants/gaia-dr4-3158024448422975104-k5v-compact-remnant.md)
4. **Target #04 (`NEW v1.1.0`) — `Gaia DR4 5760347057211910272` (`TIC 62529283`, `653 pc`, `G = 12.80`):** Isolated metal-poor F3V dwarf (`[Fe/H] = -0.29`, `flags = 0, efficiency = 0.0425` in `_supp`) on an `e = 0.855, P = 2696 ± 70 d` orbit (structural twin of `5788346533133183744`), with a continuous U-shaped global mass floor `M2 ≥ 1.213 M☉` and 2D MS+MS photocenter dilution impossible (`0.248 vs 0.326 M☉`).  
   → [Dossier & Figure](wave6_discoveries/track6B_supplemental_compact_remnants/gaia-dr4-5760347057211910272-f3v-compact-remnant.md)

### 3. Two Ironclad TESS Refutations of Live GAMS DR4 Candidates & 2027–2029 Self-Lensing Ephemeris (`NEW v1.1.0`)
- **`Gaia DR4 2325938753170457216` (`TIC 77020410`, live GAMS DR4 `q_nss41 = True`):** Refuted by TESS S69 double-eclipse hierarchical triple syzygy (`-2.51% / 18.9 hr` at `O - C = -0.25σ`, `-3.19% / 14.4 hr` `+3.78 d` later, `<0.31"` SPOC centroid lock, `P_BEB < 10^-6`). → [Refutation](wave6_discoveries/track6C_gams_refutations_and_ephemeris/gaia-dr4-2325938753170457216-triple-syzygy-refutation.md)
- **`Gaia DR4 3423557983998844288` (`TIC 45373166`, live GAMS DR4 `q_nss41 = True`):** Refuted by TESS S44 flat-bottomed `-6.9%, 4.9-hr` eclipse at `O - C = -0.07σ` (`0` stars `<47"` capable of `>=6.9%` dip, `P_BEB < 10^-4`), matching an `R_2 ≈ 0.36 R☉` M-dwarf inner-binary transit under `rvs_two_body_orbit` (`ω_1 = +83.44°`). → [Refutation](wave6_discoveries/track6C_gams_refutations_and_ephemeris/gaia-dr4-3423557983998844288-eclipse-refutation.md)
- **Cleaned 32-Target `2027–2029` Dual-Branch Self-Lensing Ephemeris (`206` Windows):** Verified `6/6` prior Skydex self-lensing audits clean on `J2017.5`, removed El-Badry+26 refuted `6490750737462184064`, and explicitly tagged the `10` GAMS DR4 overlaps. → [Catalog & CSV](wave6_discoveries/track6C_gams_refutations_and_ephemeris/untouched_32_self_lensing_2027_2029_ephemeris.csv)

### 4. Radical Transparency — Isolated Wave 6 Red-Team Reports
Both adversarial Wave 6 murder-board audits — documenting every kill (including prior Zenodo disclosure on `1583774486095457664`, `[C/N]` `VMICRO_WARN` bias, and giant-template H-band F7V overstatement) and hold (`3356997707582630656`, `5835855674761586304`) — are archived verbatim under [`wave6_discoveries/redteam_audit_reports/`](wave6_discoveries/redteam_audit_reports/).

---

## Generative AI & Verification Disclosure

See [`AI_DISCLOSURE.md`](AI_DISCLOSURE.md). Research design, verification gates, retractions, and accountability are solely by River Baig; supervised multi-agent workflows powered by Google Antigravity (Gemini 4 Neon) assisted with code generation, orbit fitting, adversarial verification, and drafting.
