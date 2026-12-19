# Gaia DR4 Dark Compact-Object Search & Upstream ESA Metadata Disclosure

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25403308.svg)](https://doi.org/10.5281/zenodo.25403308)
[![License: CC BY 4.0](https://img.shields.io/badge/Data%20%26%20Docs-CC%20BY%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)
[![License: MIT](https://img.shields.io/badge/Code-MIT-blue.svg)](LICENSE)

**Author:** River Baig ([ORCID: 0009-0007-9272-9577](https://orcid.org/0009-0007-9272-9577), Independent Researcher)  
**Archived Zenodo Release:** [`doi:10.5281/zenodo.25403308`](https://doi.org/10.5281/zenodo.25403308)  
**Interactive Offline/Live Explorer:** [alchemistchaos.github.io/gaia-dr4-dark-companions](https://alchemistchaos.github.io/gaia-dr4-dark-companions/) (`docs/index.html`, zero external CDN dependencies)

---

## Quick Verification (< 5 Seconds Offline / ~40 Seconds Live)

```bash
# 100% offline verification (validates 77/77 SHA-256 digests, 4 official ESA MD5-checked shards,
# 14-orbit Δχ² = +3,166,037.03 RV proof, 23,930-row firewall, and patched MCMC posteriors):
python3 verify_release_offline.py

# Live check directly against ESA Gaia DR4 CDN77 VOParquet footers (~40 s):
python3 esa_bug_evidence/reproduce_dr4_tperi_bug.py
```

---

## Summary of Verified Results

### 1. Upstream ESA Gaia DR4 Orbital Metadata Defects (`T0-01`)
Full technical report: [`esa_bug_evidence/ESA_DPAC_BUG_REPORT.md`](esa_bug_evidence/ESA_DPAC_BUG_REPORT.md)

The numerical orbital solutions stored in Gaia DR4 are accurate; the defects are machine-readable schema contradictions verified directly on untouched ESA `_MD5SUM.txt`-checked VOParquet shards and Gaia DR4 TAP schemas:

- **Primary Defect (`t_periastron*` `<TIMESYS>` offset, `6,595,803` primary orbital solutions across 7 tables):** `IVOA.VOTable-Parquet.content` binds `t_periastron*` to `<TIMESYS timeorigin="2455197.5">` (`J2010.0 TCB`), while numerical values use `J2017.5 TCB` (`JD 2457936.875`) — an exact **`+2,739.375`-day** shift proven empirically across 14 eccentric orbits (`Δχ²_RV = +3,166,037.03`, fitted offset `+2,739.37505 ± 0.00336 d`, Gaia BH1 along-scan astrometric RMS `1.586 → 0.036 mas`).
- **Secondary Defect A (`eclipse_time_*` missing `ref=`):** `1,188,430` populated rows in `NssTwoBodyOrbit` omit `ref=` despite storing `J2017.5`-referenced values (`median |Δφ| = 0.00000` across `1.14M` circular EBs).
- **Secondary Defect B (Upstream TAP/Data Model + VOParquet `arg_periastron2` unit):** Both upstream Gaia DR4 TAP schemas (`unit="km / s"`) and VOParquet XML (`unit="km.s**-1"`) declare velocity units on `arg_periastron2` and `arg_periastron2_error` across `2,623` rows storing degrees (`max(err) = 572,957,786,112 = 10^10 rad × 180/π`).
- **Community Advisories:** `EpochAstrometryGoldenSample` omits `<TIMESYS>`, and matched clean (`RUWE < 1.2`) stars show an empirical `~41.5×` DR3→DR4 upward shift in `ipd_gof_harmonic_amplitude`.

### 2. Two Unpublished, Follow-Up-Ready Compact-Object Candidates
- **Target #01 — `Gaia DR4 472003196296355712` (`2M04253116+6036061`, `V = 13.17`, `1.63 kpc`):** Edge-on (`i = 88.6°–88.8°`), `P = 6.86–7.07 yr`, ultra-dark (`l95 ≤ 3.1%–3.5%`) **Heavy Neutron Star Candidate** (`M2 = 1.75–2.05 M☉` from clean non-ASPCAP gravity clocks after diagnosing an APOGEE FERRE `v_micro = 0.3035 km/s` grid-edge failure; `sp_sig35 = 9.60 → 1.15` proven pure orbital leakage). Decisive test: **1 high-res optical spectrum (`R ≥ 40,000`, `380–700 nm`)**.  
  → Packet: [`target_packets/PACKET_01_472003196296355712_HeavyNS.md`](target_packets/PACKET_01_472003196296355712_HeavyNS.md) · [Ephemeris CSV](target_packets/ephemeris_01_472003196296355712.csv)
- **Target #02 — `Gaia DR4 5788346533133183744` (`TYC 9420-878-1`, `G = 10.37`, `451–454 ly`):** Bright nearby solar twin on an ultra-eccentric (`e = 0.847`, `P = 6.91–6.95 yr`, `i ≈ 8°`) orbit around an unseen `1.19–1.27 M☉` (`l = 0`) **Compact-Remnant Binary Candidate**. Ten-band Gaia+2MASS+WISE SED and self-consistent photocenter dilution exclude all single MS stars and all MS+MS inner triples at **`6.1σ–17.8σ`**. Decisive tests: **VLT/SPHERE-GRAVITY NIR AO (`56–62 mas` apastron NOW)**, **HST FUV**, and **2029.2 periastron RVs (`ΔRV ≈ 5.8–5.9 km/s`)**.  
  → Packet: [`target_packets/PACKET_02_5788346533133183744_454ly_CompactRemnant.md`](target_packets/PACKET_02_5788346533133183744_454ly_CompactRemnant.md) · [Ephemeris CSV](target_packets/ephemeris_02_5788346533133183744.csv)
- **Methodology Benchmark #03 — `Gaia DR4 1398283438516900096`:** Rescued from an unmassed `11.79 yr` `OrbitalPeriodConstrained` entry into a clean circular `7.17 yr` orbit (`M2 = 0.96–0.97 M☉`; retained strictly as a pipeline-rescue benchmark, not a compact-object claim).  
  → Benchmark: [`target_packets/BENCHMARK_03_1398283438516900096_OPC_Rescue.md`](target_packets/BENCHMARK_03_1398283438516900096_OPC_Rescue.md)

---

## Generative AI & Verification Disclosure

See [`AI_DISCLOSURE.md`](AI_DISCLOSURE.md). Research design, verification gates, retractions, and accountability are solely by River Baig; supervised multi-agent workflows powered by Google Antigravity (Gemini 4 Neon) assisted with code generation, orbit fitting, adversarial triple-blind verification, and drafting.
