# Gaia DR4 Dark Compact-Object Search, Refutations & Archive-Wide ESA Metadata Disclosure (`v1.2.0`)

[![Concept DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25403307.svg)](https://doi.org/10.5281/zenodo.25403307)
[![License: CC BY 4.0](https://img.shields.io/badge/Data%20%26%20Docs-CC%20BY%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)
[![License: MIT](https://img.shields.io/badge/Code-MIT-blue.svg)](LICENSE)

**Author:** River Baig ([ORCID: 0009-0007-9272-9577](https://orcid.org/0009-0007-9272-9577), Independent Researcher)  
**Release Version:** `v1.2.0` (`2026-12-20 UTC`; Concept DOI [`10.5281/zenodo.25403307`](https://doi.org/10.5281/zenodo.25403307); ESA Gaia Helpdesk Ticket `GAIASD-1345`)  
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

## New in `v1.2.0` (Wave 7 Red-Team-Cleared Release & 3-Referee-Cleared `arXiv` Paper)

### 1. New Unscooped Compact-Remnant Discovery + Mechanistic Main-Table SB1 Refutation
- **Target #05 (`NEW v1.2.0`) — `Gaia DR4 914338240273555072` (`TIC 307792664`, `G = 12.90`, `468.7 pc`):** Mechanistically refutes Gaia DR4's main-table `21.703 d` `SB1` period alias via `71` raw AL transits (**`Delta chi2_AL = +1,988.3`**) and `35` valid DR4 RVS epochs (`P = 40.2674 d`, `FAP = 8.81e-8`, `K1 = 13.45 km/s`). The true `46.6`-cycle `_supp` orbit (`P = 40.2706 d`, `i = 18.8 deg`, `K35 p = 0.073`, `2,258` flat 7.5-yr ZTF epochs + TESS S47) yields `M2 = 1.07 [1.01-1.12] Msun` (`mass_flame = 1.023 Msun`, `AMRF = 0.6474 +/- 0.0190`), clearing all 2D MS+MS triples by **`2.98-3.55 sigma`** under empirical Pecaut & Mamajek (2022) magnitudes. Exact 2027 RV quadratures (`+/- 0.95 d`): **`RV_max = 2027-02-04, Mar 16, Apr 25`**.  
  → [Dossier & Figure](wave7_discoveries/track7C_supp_remnant_and_vcc_refutations/gaia-dr4-914338240273555072-sb1-alias-and-remnant.md)

### 2. Four Ironclad Wave 7 Refutations & Two Clean All-Sky Null Results
- **Spurious `_supp` `2.39 Msun` Orbit Refuted (`Gaia DR4 6593961481644958464`):** Destroyed by `51/51` flat DR4 RVs (`rchi2 = 0.65`, `K1 = 1.03` vs `121.4 km/s`), AL failure (`rchi2 = 17.88`), root-cause `nss_acceleration_astro` `JerkColour` (`sig = 11.11`), and clean TESS-SPOC S01/S28/S68. → [Refutation](wave7_discoveries/track7C_supp_remnant_and_vcc_refutations/gaia-dr4-6593961481644958464-supp-impostor-refutation.md)
- **`VariCompactCompanion` (`N = 6,224`) Honest Null & Three Refutations:** `58.7%` already NSS EBs; exact Bessel `2*I1/I0` cuts `q_3s > 1` by `-59.8%` (`366 -> 147`); `0` unpublished ellipsoidal BH/NS/WD; three headline false positives refuted (`4056463535868914304` `4XMM` RS CVn, `4090625190283788160` RV fail `rchi2 = 46.2`, `1270141233816466176` `UV CrB` `Swift 2SXPS` + `32x` TESS drop + `M2_min = 0.38 Msun`). → [Audit & Refutations](wave7_discoveries/track7C_supp_remnant_and_vcc_refutations/gaia-dr4-vari-compact-companion-three-refutations.md)
- **`NssAccelerationAstro` + `NssNonLinearSpectro` (`3,452,488` rows) `>5 Msun` BH3-Scale Null:** Zero confirmed `>5 Msun` BHs; two unscooped 2027-2028 spectroscopic follow-up targets (`3263540627968122368`, `1349343072157497984`) reported strictly with prior-free profile-likelihood `2 sigma / 3 sigma` mass floors and twin caveats. → [Null Audit](wave7_discoveries/track7A_acceleration_bh_null/gaia-dr4-acceleration-bh3-scale-null-audit.md)
- **Full Wave 7 Murder-Board Transparency:** All three independent Wave 7 Red-Team audit reports (`7A`, `7B` [blocked `0/18`], `7C`) archived verbatim under [`wave7_discoveries/redteam_audit_reports/`](wave7_discoveries/redteam_audit_reports/).

### 3. Three-Referee-Cleared `arXiv` (`astro-ph.IM`) / `ApJS` Manuscript Source
Complete `LaTeX` source (`main.tex`), `7.0 in` print-width vector PDF figures (`fig1-3`), metadata, and adversarial referee resolution log (14 blockers + 18 majors resolved across 3 independent specialist referees) under [`manuscript_arxiv_astro_ph_IM/`](manuscript_arxiv_astro_ph_IM/).

---

## Preserved `v1.0.1` + `v1.1.0` Core Deliverables
- **Complete 142-Table ESA Gaia DR4 Metadata Audit (`GAIASD-1345`):** `10/10` orbital tables `+2,739.375 d`, `NEW-01`–`NEW-07` (`14` newly discovered defective tables), `66/66` `(ucd="time.epoch", unit="d")` exporter bijection, and `N = 5,691` `12/12` HEALPix-0 `G = 13.0` CCD window step (`46.3% -> 15.2%`). → [`wave6_discoveries/track6D_142table_archive_audit/`](wave6_discoveries/track6D_142table_archive_audit/)
- **Prior Red-Team-Cleared Compact-Remnant Targets & GAMS Refutations:** `472003196296355712`, `5788346533133183744`, `3158024448422975104` (`2027-02-18` periastron), `5760347057211910272`, live GAMS TESS refutations (`2325938753170457216`, `3423557983998844288`), and cleaned 32-target 2027-2029 self-lensing ephemeris.

---

## Generative AI & Verification Disclosure
See [`AI_DISCLOSURE.md`](AI_DISCLOSURE.md). Research design, verification gates, retractions, and accountability are solely by River Baig; supervised multi-agent workflows powered by Google Antigravity assisted with code generation, orbit fitting, adversarial verification, and drafting.
