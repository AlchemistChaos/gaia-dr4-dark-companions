# Wave 7 — Track 7C Hostile Red-Team Murder Board Audit

**Date:** 2026-12-19 UTC  
**Auditor:** Hostile Wave 7C Red-Team Murder Board (Zero-Trust Adversarial Audit)  
**Target Under Review:** [wave7_track7C.md](./research/wave7_track7C.md) and pipeline artifacts in [`code/wave7/track7C/`](./code/wave7/track7C/)  
**Independent Verification Scripts & Receipts:** [`code/wave7/redteam_7C/`](./code/wave7/redteam_7C/)  
**Paid API Spend:** `$0.00` (100% free ESA Gaia TAP, CfA Sesame, VizieR, MAST, IRSA ZTF, Zenodo REST API, GitHub API, Skydex, GAMS DR4 TAP, arXiv API)  
**External Download Volume:** `~206 MB` (`205.1 MB` across `896` attached Zenodo files + `~1 MB` ZTF/TAP/VizieR/GitHub receipts; `< 42%` of `500 MB` cap)

---

## 1. Executive Murder-Board Verdict Scorecard

Track 7C ran an unusually disciplined local pipeline, and its **deep anti-scoop hygiene on its top Territory B discoveries actually survived a brutal 896-file Zenodo + GitHub `macrogrants/skydex` + GAMS DR4 TAP teardown** (unlike earlier HVS sweeps). **However**, zero-trust independent recomputation blew open **four major failures** that MUST be fixed before any external publication or Skydex/Zenodo submission:

1. **GOLD #2 (`6043787441022451840`) — `DOWNGRADE_CANDIDATE` (GOLD → High-Priority SILVER Follow-Up):** Track 7C's headline claim of *"0 surviving 2D MS+MS pairs"* is **falsified** once the covariant partial-arc $(P, l_{\rm dyn})$ degeneracy is evaluated honestly. Gaia DR4 covers only `0.53` cycles (`orig = ['TrendSB1', 'OrbitalPoorlyConstrained']`, `eff = 0.0348`, `sig = 7.07`) along a monotonic RV slope with zero turnaround. At `P = 2,800 d` (only `Δχ² = +4.25`, **`2.06σ`** from minimum!), `AMRF_obs` drops from `0.7085` to `0.603–0.611`, `l_dyn` flips positive to `+0.051`, and a real Pecaut & Mamajek (2022) `0.55+0.55` or `0.60+0.60 M☉` M0V+M0V inner binary matches AL+RV AND **improves** the empirical 9-band SED (`Δχ²_raw = −2.4 to −5.8`). Track 7C also used **uncalibrated** DR4 `ap_rvs` parameters (`log g = 3.65`, `[Fe/H] = +0.51`, `R_1 = 2.47 R☉`) instead of Gaia DR4's official calibrated values (`logg_gspspec_calib = 4.131`, `mh_gspspec_calib = +0.292`, `mh_gspspec_ann = +0.047`, `radius_flame_spec = 1.479 R☉`, `mass_flame_spec = 1.038 M☉`) and missed a DR4 `vari_rotation_modulation` detection (`P = 6.235 d`, `FAP = 6.6e-5`).
2. **REFUTATION #2 (`4262419694582401920`, Pawlak, Mazeh & Ratajczak 2026 #3) — `KILL` (FALSE / INVALID REFUTATION!):** Track 7C tried to refute a published headline DR4 compact-companion candidate using a **65%-flagged, mid-sector Earthshine-corrupted TESS Sector 54 QLP light curve** (`corr(flux, sap_bkg) = +0.422`, visible vertical sawtooth jump at phase `0.62` in Track 7C's own `fig1c`!), folded on `P_VCC = 17.47801 d` instead of `P_SB1 = 17.48359 d` (`21°` phase drift), while missing TESS Sector 80 and hiding that its own SED **rejected** luminous Algol models (`Δχ²_resc = +4.04`). Our live **1,647-epoch, 7.5-year IRSA ZTF light curve** proves clean, phase-locked ellipsoidal modulation (`zr`: `A2 = 81.5–83.1 ppt`, `φ₂ = +178.2°`, `A1/A2 = 0.118`, `A4/A2 = 0.043`), matching Gaia EP (`φ₂ = +179.2°`, flat `BP−RP = 2.029 ± 0.006`). Publishing this refutation would be a severe self-own.
3. **SILVER\* #1 (`5234126461531836672`) — `KILL` (LIVE GAMS DR4 TAP SCOOP + `2.6σ` LUMINOUS TRIPLE):** Caught live in `tap.gams-triage.org` (`gams_dr4.main`, `gams_dr4.orbits`, `gams_dr4.gaia_source`, `gams_dr4.gsp_phot`, `gams_dr4.gsp_spec`), violating Track 7C's claim that all GAMS DR4 matches were excluded, on top of its `2.6σ` light detection (`l_dyn = +0.0703`, `P(l≤0) = 0.0053`) and `946` surviving real-Mamajek 2D MS+MS triples. **SILVER\* #2 (`4254085465180448512`)** is also **`KILL`** (`2.1σ` light, `rχ²_AL = 3.59`, `max|z| = 9.95σ`, `2,897` triples, DR4 `mass_flame_spec = 2.66 M☉`).
4. **GOLD #1 (`914338240273555072`) — `PASS_WITH_CAVEATS` (Plus `PASS_PUBLISHABLE` on its Main-Table `SB1` `21.703 d` Alias Refutation):** The `40.270 d` orbit, the `Δχ²_AL = 1988` refutation of DR4's main-table `SB1` (`21.703 d`) alias, the `0`-scoop novelty status, 7.5-year flat ZTF photometry (`2,258` epochs), and a **`2.7–3.6σ` real-Mamajek astrometric AMRF clearance** above all 2D MS+MS triples are **genuinely real**. However, **4 mandatory manuscript fixes** are required: (a) retract the Planck-blackbody twin SED kill (`Δχ²_resc = +4.59` collapses to `+0.80`–`+1.19` under real Mamajek colors), (b) reconcile `M1` (`mass_flame = 1.023 M☉` vs `MultipleLower = 1.247 M☉`) and replace Track 7C's `0.33 mag`-too-bright K/M `M_G(M)` grid, (c) acknowledge zero Mode 3 coupled dynamical kill power at face-on `i = 18.8°` (`Δχ² = +1.96` even at `l = 1.00`), and (d) fix "50-cycle" → `46.6` cycles and replace the false-precision periastron timestamp (`2027-01-19 18:51 UTC`, `σ(Tp) = ±5–10 d` at `e = 0.032`) with the ascending-node / RV quadrature ephemeris (`±0.95 d`).

### Master Verdict Table (All 15 Audited Targets + 1 Bonus Main-Table Alias Refutation)

| Track 7C Claim | `source_id` (`int64`) | Alias / Name | Anti-Scoop Status | **Red-Team Verdict** | Decisive Basis |
| :--- | :---: | :--- | :---: | :---: | :--- |
| **GOLD #1** (Dark Remnant) | `914338240273555072` | `TIC 307792664` | **CLEAN (`0` hits)** | **`PASS_WITH_CAVEATS`** | Real `2.7–3.6σ` Mamajek AMRF gap + `46.6` cyc + `2,258` flat ZTF epochs; must fix twin SED kill, `M1` prose/code mismatch, `M_G(M)` grid, face-on `l` caveat, and circular `Tp` false precision. |
| **GOLD #1** (Main `SB1` Alias Refutation) | `914338240273555072` | `TIC 307792664` | **CLEAN (`0` hits)** | **`PASS_PUBLISHABLE`** | `Δχ²_AL = 1988.3` (`71.06` vs `2059.35`), RV global #1 LS peak `40.2674 d` (`FAP = 8.8e-8` across 35/35 valid RVs). Ironclad. |
| **GOLD #2** (Dark Remnant) | `6043787441022451840` | `TIC 67604637` | **CLEAN (`0` hits)** | **`DOWNGRADE_CANDIDATE`** | `0.53`-cycle `OrbitalPoorlyConstrained` + `TrendSB1` (`sig = 7.07`): at `P = 2800 d` (`2.06σ`), `l_dyn = +0.051` & `0.55+0.55 M☉` M0V+M0V fits AL+RV & improves empirical SED (`Δχ² = −2.4 to −5.8`). Used uncalibrated `log g = 3.65`/`[Fe/H] = +0.51`; missed `6.235 d` DR4 rot-mod. Downgrade to SILVER priority RV/VLTI target. |
| **SILVER #1** | `2629313699403900416` | `TYC 5226-121-1` | **CLEAN (`PM*` only)** | **`PASS_WITH_CAVEATS`** | 2009 RAVE DR6 RV (`-6.78 ± 1.45 km/s`) locks orbit to `+0.44 km/s` across `10.5 yr`! Caveats: `93` real-Mamajek 2D pairs, bad AL `rχ² = 9.64`, `max|z| = 15.6σ`, `ipd_mp = 2`. |
| **SILVER #2** | `4538366910897880704` | `TIC 82516387` | **CLEAN (`0` hits)** | **`DOWNGRADE_CANDIDATE`** | `0/69` valid RVs, `389` surviving 2D MS+MS triples, SED prefers 1MS (`Δχ²_r = −1.49`), `nss_multiplicity = 1`, `mass_flame = 1.12 M☉`. Watchlist only. |
| **SILVER #3** | `5310002620783094656` | `2MASS 09202681-5530078` | **CLEAN (`0` hits)** | **`DOWNGRADE_CANDIDATE`** | Luminous K-giant (`R_1 ~ 19 R☉`) allows `3,004` 2D triples, `i = 171.5°` noisy RVs (`K1 = 1.07 km/s`, `M2_dyn = 0.48`), `nss_multiplicity = 3`, `flags = 0xc2..` (`COMBINATION_FAILED`), `31.7 d` SRV. |
| **SILVER #4** | `1191877893072488192` | `TIC 105738931` | **CLEAN (`0` hits)** | **`PASS_WITH_CAVEATS`** | Strongest SILVER giant (`29/29` RVs `rχ² = 0.53`, `740` flat ZTF epochs), but `0.50`-cycle `b56:TREND_COMBINATION`, `726` surviving 2D triples, `l_dyn = +0.052`, `M1` tension (`0.93` vs `1.48 M☉`). |
| **SILVER\* #1** | `5234126461531836672` | `gams_dr4` member | **SCOOPED (`GAMS DR4`)** | **`KILL`** | **Live hit in `gams_dr4.main` & `gams_dr4.orbits`!** Plus `2.6σ` light detection (`l_dyn = +0.0703`, `P(l≤0) = 0.0053`) + `946` 2D triples. |
| **SILVER\* #2** | `4254085465180448512` | — | **CLEAN (`0` hits)** | **`KILL`** | `2.1σ` light (`P(l≤0) = 0.016`), bad AL (`rχ² = 3.59`, `max|z| = 9.95σ`), `2,897` 2D triples, `40 R☉` giant, DR4 `mass_flame_spec = 2.66 M☉` (`2×` Track 7C's `M1`). |
| **REFUTATION #6** (`_supp`) | `6593961481644958464` | — | **CLEAN (`0` hits)** | **`PASS_PUBLISHABLE`** | `51/51` flat RVs (`rχ² = 0.65`, `K1 = 1.03` vs `121.4 km/s`), AL `rχ² = 17.88`; true cause found in `nss_acceleration_astro` (`JerkColour`, `sig = 11.1`). Fix S95 `14.1 d` QLP lunar-artifact claim. |
| **REFUTATION #1** (VCC) | `3795442709482393344` | `ASAS J114259-0041.5` | Known `EW` (`VSX`, `Zenodo 25402338`, `APOGEE`) | **`PASS_WITH_CAVEATS`** | Confirmed W UMa (`APOGEE Vsini = 76–90 km/s`, `ipd_mp = 16`, TESS S46/72 `A4/A2 = 0.12`), but already known `EW` in VSX/ASAS-SN/DR4 `vari_eclipsing_binary`/Zenodo — frame as catalog audit, not novel discovery. |
| **REFUTATION #2** (VCC) | `4262419694582401920` | `ZTF J190651.53-011900.6` *(Pawlak+2026 #3)* | In `pub_excl`, `OURANOS v8.1` | **`KILL`** | **FATAL TESS ARTIFACT:** S54 QLP `65%` bad, `corr_sap_bkg = +0.422`, folded on wrong `P_VCC`; 7.5-yr ZTF (`1,647` epochs) proves `φ₂ = +178.2°`, `A2 = 83 ppt`, `A4/A2 = 0.043`; own SED rejected Algol (`+4.04`). Do NOT publish! |
| **REFUTATION #3** (VCC) | `4056463535868914304` | `OGLE-BLG-ELL-007730` | `VSX=ELL`, `4XMM` | **`PASS_PUBLISHABLE`** | `4XMM` X-ray (`4.38e-14`), TESS S39/91/92 `152°` spot flips (`±200 ppt`), `Δ(BP−RP) = 98 mmag`, RVs fail `P_VCC` (`rχ² = 14.2`, `FAP = 1.0`), `nss_multiplicity = 23`. Ironclad. |
| **REFUTATION #4** (VCC) | `4090625190283788160` | `TIC 244510012` | **CLEAN (not in VSX)** | **`PASS_PUBLISHABLE`** | `16/23` DR4 RVs fail `P_VCC = 47.08 d` (`rχ² = 46.16`, `FAP = 1.0`; real `P_RV = 5.459 d`, `FAP = 7.2e-6`), TESS S91/92 `P_dom = 11.8–14.4 d`, `vbroad = 39.4 km/s`. Ironclad. |
| **REFUTATION #5** (VCC) | `1270141233816466176` | `UV CrB` (`TIC 282851301`) | Known `ELL/RS` (`VSX`, `SIMBAD`, `2SXPS`, `GAMS`) | **`PASS_PUBLISHABLE`** | `68/68` RVs give `K1 = 21.93 km/s`, `M2_min = 0.38 M☉` (`0.43 M☉` at `116°`), TESS S78 collapses `32×`; add missed `Swift 2SXPS` X-ray + `vbroad = 36.76 km/s` + `UV CrB` attribution. |
| **CONTROL** (VCC) | `6438289399868305664` | `ASASSN-V J184850.96-644309.3` | In `kco`, `OURANOS v8.1` | **`PASS_PUBLISHABLE`** | Correctly NOT falsely refuted: 4-sector TESS pure-`A2` locked (`−179.8° to +171.7°`), `56/72` RVs (`f(M) = 0.6405 M☉`, `rχ² = 1.64`, `Δφ = +4.6°`). |

---

## 2. Live Anti-Scoop Firewall & SIMBAD / Multi-Archive Receipts

Full machine-readable receipts are stored in [rt1b_live_audit.json](./code/wave7/redteam_7C/rt1b_live_audit.json), [rt1c_esa_dr4_ap.json](./code/wave7/redteam_7C/rt1c_esa_dr4_ap.json), and [rt5_deep_antiscoop_receipt.json](./code/wave7/redteam_7C/rt5_deep_antiscoop_receipt.json).

### 2.1 Deep File-Level Zenodo + GitHub `macrogrants/skydex` + GAMS DR4 + Askully Audit
Because Zenodo's REST `?q=<source_id>` metadata search does **not** index `source_id`s buried inside attached `.csv`, `.zip`, `.parquet`, or `.tex` files, [rt5_deep_zenodo_skydex_antiscoop.py](./code/wave7/redteam_7C/rt5_deep_zenodo_skydex_antiscoop.py) queried `zenodo.org/api/records` across 7 Gaia DR4 queries (`size=25`, pages 1–4), collected **373 unique Nov–Dec 2026 Zenodo records**, grepped all 373 metadata blocks, and **directly downloaded, extracted (for `.zip`), and grepped `896` attached data/text/parquet/zip files (`205.1 MB`)** for all 15 `source_id`s, TICs, and 2MASS IDs:
- **Zenodo File-Level Hits:** ONLY `3795442709482393344` (`REFUTE1_VCC`, `TIC 502497871`) in `10.5281/zenodo.25402338/DSCT_Catalogz_V14.csv` (*Catalogs of Eclipsing Binaries with Pulsating Components*). **`0 / 896` hits on GOLD #1, GOLD #2, or any of the 4 clean SILVER targets!** (The 7 Gaia-related `>20 MB` skipped files were verified to be unrelated ML/dip/seismology archives, e.g., `zenodo.25384688` Gaia DR4 dip catalogue).
- **Live `skydex.org/llms.txt` (`579,912` chars — `39 KB` newer than Track 7C's check):** **`0 / 15` hits.**
- **Live GitHub `macrogrants/skydex` (`100` recent PR metadata + `16` Gaia DR4 PRs / `68` raw files including OURANOS v8.1 PR #2320 `findings/code/ouranos-gaia-dr4-dark-companions/catalog.csv`):** Hits ONLY on `4262419694582401920` (`REFUTE2_VCC`, `Batch 33 DR4 Ellip+SB1`) and `6438289399868305664` (`CONTROL_VCC`, `Batch 33 DR4 Ellip+SB1`). **`0` hits on GOLD #1, GOLD #2, or any SILVER!**
- **Live GAMS DR4 TAP (`https://tap.gams-triage.org/tap/sync`):**
  - **CAUGHT LIVE SCOOP:** **`5234126461531836672` (`SILVER*1`)** is present in `gams_dr4.main`, `gams_dr4.gaia_source`, `gams_dr4.orbits`, `gams_dr4.gsp_phot`, and `gams_dr4.gsp_spec`! (Also `1270141233816466176`, `REFUTE5_VCC`).
  - **`0` hits** for GOLD #1, GOLD #2, and all 4 clean SILVERs.
- **Live arXiv API (exact `source_id`, `TIC`, `2MASS`) & Askully (`askully.com/api/posts`):** **`0` hits** on all GOLD/SILVER targets.
- **SIMBAD Resolution & Outage Transparency:** Live probing proved `simbad.cds.unistra.fr` and `simbad.u-strasbg.fr` (TAP, `sim-coo`, `sim-script`, and root) were returning `HTTP 404 — "Page unavailable — CDS"` (active CDS Strasbourg SIMBAD outage) and `simbad.cfa.harvard.edu` timed out at `25 s`. We bypassed this via **live CfA Harvard Sesame (`vizier.cfa.harvard.edu/viz-bin/nph-sesame/-oI/SNV`)** + **live VizieR** + **live web/ADS search** across all 15 targets (`Gaia DR3 <id>`, `TIC`, `2MASS`):
  - `2629313699403900416` (`SILVER1`) resolved in CfA SIMBAD cache as **`TYC 5226-121-1` (`PM*`, `RV = -6.78 ± 1.45 km/s` from RAVE DR6)**.
  - `1270141233816466176` (`REFUTE5`) resolved in CfA SIMBAD cache as **`UV CrB` (`SB*`, `K1III`, `RV = -19.73 km/s`, `2004MNRAS.349.1069K`)**.
  - **GOLD #1, GOLD #2, SILVER #2–#4, and `6593961481644958464` returned ZERO SIMBAD/ADS/compact-object literature entries.**
- **Live VizieR Spectroscopic / Variability / WDS / X-Ray Hits Missed by Track 7C:**
  - `2629313699403900416` (`SILVER1`): **RAVE DR6** (`2009-08-23`, `HRV = -6.78 ± 1.45 km/s`, `S/N = 28.6`).
  - `3795442709482393344` (`REFUTE1`): **APOGEE DR17** (`2M11425943-0041302`, `Nvis = 7`, `Vsini = 76.4–90.4 km/s`, `HRV = +25.9 km/s`).
  - `1270141233816466176` (`REFUTE5`): **Swift `2SXPS J152225.2+253727`** (`CR = 0.0381 cts/s`, `0.93"`), **WDS `15224+2537`** (`sep = 42.6"`), **VSX `UV CrB` (`ELL/RS`)**.
  - `4056463535868914304` (`REFUTE3`): **4XMM `J175030.1-294232`** (`Flux8 = 4.38e-14 erg/cm²/s`, `2.02"`), **VSX `OGLE-BLG-ELL-007730` (`ELL`)**.
  - `4262419694582401920` (`REFUTE2`): **ZTF Var `ZTFJ190651.53-011900.6`** (`Per = 17.48392 d`, `R21 = 0.059`), **VSX `EB:`**.
  - `0` APOGEE / LAMOST DR9 / GALAH DR3 / RAVE / WDS / El-Badry WB / X-ray (`eRASS1/2RXS/2SXPS/4XMM/CSC2`) hits on GOLD #1 or GOLD #2.

---

## 3. Global Methodology & Code Audits (`track7C` Pipeline Bugs)

Zero-trust inspection of [step1_audit_territories.py](./code/wave7/track7C/step1_audit_territories.py), [step4b_territory_b_raw_triage.py](./code/wave7/track7C/step4b_territory_b_raw_triage.py), and [step5_mcmc_sed_2dtriple_k35.py](./code/wave7/track7C/step5_mcmc_sed_2dtriple_k35.py) verified **exact DR4 time-origin hygiene** (`t_periastron` referenced to `J2017.5 = JD 2457936.875`, `obs_time_rv` / `obs_time_tcb` / `g_obs_time` / `vari_compact_companion.t0_g` referenced to `J2010.0 = JD 2455197.5`) and authentic ESA CDN77 raw epoch provenance. However, we caught **four systemic bugs**:

1. **Systemic `M_G(M)` Brightness Bias in `ms_props_at_feh` (`step5` lines 73–84):** Track 7C's 14-point `gmg` table is **`+0.23 to +0.33 mag` too bright** in the critical K/M-dwarf regime (`0.50–0.70 M☉`) compared to the empirical Pecaut & Mamajek (2022, v2022.04.16) dwarf sequence (`M = 0.55 M☉`: Track 7C `7.94` vs Mamajek `8.22`; `M = 0.60 M☉`: `7.51` vs `7.83`; `M = 0.65 M☉`: `7.07` vs `7.38`). Making companion MS stars artificially `~30%` brighter inflated $l_G$ and **artificially suppressed `max_AMRF(2D MS+MS)` by `0.025–0.030`** across ALL Territory B targets!
2. **Non-Self-Consistent Flux Ratio Formula (`step5` line 592):** Track 7C set `l_G = 10^(-0.4*(M_G2 - M_G0))`, equating $L_2 / L_{\rm tot}$ with $l = L_2 / L_1$ instead of solving $L_1 = L_{\rm tot} - L_2 \implies l = x / (1 - x)$ (with physical bound $x < 0.50$).
3. **Planck-Blackbody SED False Companion Kills (`step5` lines 525–583):** Fitting single-temperature Planck blackbodies to broadband optical–UV–MIR magnitudes ignores Balmer jumps and line blanketing, giving inflated `rχ² = 6–12` and producing **false `4.6σ`-style rejections** of K/M twin companions that vanish (`Δχ²_resc < 1.2` or even negative!) under real empirical Mamajek (2022) stellar colors.
4. **Bessel Text Typo (`wave7_track7C.md` line 64):** The text states $A_{2,\rm flux} = I_1(c a_2)/I_0(c a_2)$ (missing the factor of `2`!), whereas `step1_audit_territories.py` line 181 correctly implements `2.0 * iv(1, k) / iv(0, k)`. Must fix the manuscript formula.

---

## 4. Deep Forensic Teardown of GOLD #1 — `Gaia DR4 914338240273555072` (`TIC 307792664`)

**Verdict:** **`PASS_WITH_CAVEATS`** *(Dark Remnant Candidate)* | **`PASS_PUBLISHABLE`** *(DR4 Main-Table `SB1` `21.703 d` Alias Refutation)*  
**Verification Script:** [rt2_gold1_local_killtests.py](./code/wave7/redteam_7C/rt2_gold1_local_killtests.py) + live `gaiadr4.ap_xp` / `ap_rvs` / `all_source_rvs` + live `2,258`-epoch IRSA ZTF ([ztf_914338240273555072.csv](./code/wave7/redteam_7C/ztf_914338240273555072.csv)).

### 4.1 What Independently Survived Every Kill Test
- **Exact Time-Origin & Data Provenance:** Evaluating Gaia DR4's exact published `_supp` Campbell elements (`P = 40.2752 d`, `e = 0.0324`, `a0 = 0.3178 mas`, `i = 18.94°`, `plx = 2.0768 mas`) on the `71` raw AL transits gives `χ²_AL = 71.84` at `J2017.5` vs `104.36` at `J2010.0` (and published main `SB1` gives `χ²_RV = 64.63` at `J2017.5` vs `313.46` at `J2010.0`).
- **Main-Table `SB1` (`P = 21.703 d`) Alias Refutation is 100% Ironclad:**
  - Raw AL (`71` transits, `46.63` cycles over `1,877.7 d`; `5p` null `χ² = 3701.48`): `P = 40.2696 d` gives **`χ²_raw = 71.06`** (`71.37` unclipped, `RMS = 31.9 μas`, `max|z| = 2.65σ`), whereas `21.703 d` fails at **`χ²_raw = 2059.35`** (`Δχ² = +1988.3`), `2×P = 80.55 d` fails at `2051.15`, and `P/2 = 20.14 d` fails at `2364.81`.
  - Raw RVs: `P = 40.2674 d` is the **#1 global Lomb-Scargle peak** across Track 7C's `32` clean RVs (`pwr = 0.7449`, `FAP = 1.54e-6`), ALL `35` `rv_validity_flag = True` RVs (`pwr = 0.7603`, **`FAP = 8.81e-8`**), AND ALL `36` raw RVs (`pwr = 0.7509`, **`FAP = 8.15e-8`**), beating `21.703 d` (`pwr = 0.549–0.586`) in every cut! Even the `4` excluded RVs agree within `−1.73σ` to `+1.86σ` of the `40.27 d` curve.
- **No Hidden Variability Over 7.5 Years (New Red-Team Proof):**
  - MAST confirms Sector 47 is the only TESS sector (`TESS-SPOC`, `MAD = 1.89 ppt`, `top LS FAP = 1.0`, deepest 1-hr bin `−3.02 ppt`).
  - Our newly fetched **2,258-epoch IRSA ZTF light curve** (`2,764 d` span: `zg = 848`, `zr = 1,256`, `zi = 113`, `catflags == 0`) is dead flat (`MAD = 11.4 mmag` in `zg`, `13.1 mmag` in `zr`) with **zero power** at `40.27 d` (`0.0035–0.0070`), `20.14 d` (`0.0020–0.0068`), or `21.70 d` (`0.0009–0.0055`) — only standard `0.50 d` / `1.00 d` sidereal aliases.
- **RVS `vbroad` / Error Audit (Cleared):** Live `gaiadr4.all_source_rvs` shows `vbroad = None (vbroad_invalid_reason = 194)` solely because `G_RVS = 12.215` is `0.2 mag` fainter than Gaia's `G_RVS < 12.0` `vbroad` threshold (identical to 5 other `G_RVS > 12` stars in our sample). The `4.55 km/s` median single-transit RV error is normal for a `G_RVS = 12.22` G0V star, NOT SB2 line blending (`0` `RvsEpochParametersDouble` epochs).
- **Real Pecaut & Mamajek (2022) + Calibrated DR4 AMRF Still Clears All 2D MS+MS Triples (`2.7–3.6σ`):**
  Live `gaiadr4.ap_xp` and `ap_rvs` anchor the primary cleanly: `teff_gspphot = 5959 K`, `logg_gspphot = 4.330`, `mh_gspphot = -0.038`, `ag_gspphot = 0.150` (`M_G0 = +4.392`), `radius_flame = 1.143 R☉`, **`mass_flame = 1.023 M☉`**, `mass_gspphot = 1.001 M☉` (DR3 `mass_flame = 0.988 M☉`, StarHorse `0.946 M☉`), and `mh_gspspec_calib = -0.316`. Using exact astrometric invariant $C = (a_0/\varpi_{\rm zp})(P/\mathrm{yr})^{-2/3} = 0.65229 \pm 0.01917\,M_\odot^{1/3}$ and self-consistent Mamajek (2022) photocenter dilution ($l = x/(1-x)$):
  - **`M1 = 1.023 M☉` (`mass_flame`), `[Fe/H] = −0.04`:** `AMRF_obs = 0.6474 ± 0.0190` vs `max_2D = 0.5908` (`0.59+0.59 M☉`, `l = 0.085`) → **`+0.0566` (`2.98σ` astrometric gap!)**.
  - **`M1 = 1.023 M☉` (`mass_flame`), `[Fe/H] = −0.32` (`gspspec_calib`):** `AMRF_obs = 0.6474 ± 0.0190` vs `max_2D = 0.5799` (`0.58+0.58 M☉`, `l = 0.088`) → **`+0.0675` (`3.55σ` astrometric gap!)**.
  - **`M1 = 1.001 M☉` (`mass_gspphot`), `[Fe/H] = −0.04`:** `AMRF_obs = 0.6521 ± 0.0192` vs `max_2D = 0.6001` → **`+0.0520` (`2.71σ` astrometric gap!)**.
  - *(Note: higher `M1 = 1.096–1.15 M☉` actually WIDENS the gap to `3.8–4.4σ` because `AMRF_obs ∝ M1^(-1/3)` falls more slowly than `max_2D`!)*

### 4.2 Four Mandatory Fixes Required Before Publication
1. **RETRACT THE TWIN SED KILL (`Δχ²_resc = +4.59`):** Under a real 10-band empirical Mamajek (2022) SED (`B, V, BP, G, RP, J, H, Ks, W1, W2`), the dark baseline improves from Planck's `rχ² = 11.96` down to **`rχ² = 2.58` (`χ² = 18.09`, `T1 = 5806 K`, `Av = 0.208`)**, and adding a `0.55+0.55 M☉` twin yields **`Δχ²_raw = +3.07` (`Δχ²_resc = +1.19`)**, while `0.60+0.60 M☉` yields **`Δχ²_raw = +2.07` (`Δχ²_resc = +0.80`)** — completely indistinguishable (`< 1σ`) from a dark companion! The SED rules out a single `1.11 M☉` MS star (`Δχ²_raw = +397`), **not** a K/M twin. Also fix the SDSS parser so unsaturated `SDSS u = 15.216 ± 0.006` (row 1 of `sdss16`) is included.
2. **FIX THE `M1` PROSE/CODE MISMATCH & `M_G(M)` TABLE:** `nss_masses_supp` has TWO rows for `914338240273555072`: `SB1_M1` (`m1 = 1.023`, `FLAME_GSPPHOT`) and `ORBITAL_M1` (`m1 = 1.247`, `MultipleLower`, `flag = 'M'`). Track 7C's prose printed `m1_supp = 1.023` while its code averaged `1.247` and `0.946` to get `1.096 ± 0.151`. Recompute using Gaia DR4 `mass_flame = 1.023 ± 0.05 M☉` (`M2 ≈ 1.08 M☉`) and real Mamajek/MIST `M_G(M)` (`max_2D = 0.580–0.591`, NOT `0.5421`).
3. **ACKNOWLEDGE ZERO DYNAMICAL `l_dyn` KILL POWER AT FACE-ON `i = 18.8°`:** Our exact coupled joint AL+RV profile likelihood across `l ∈ [0, 1.0]` yields `χ²_tot = 102.90` (`l = 0`), `102.97` (`l = 0.05`, `Δχ² = +0.07`), `103.94` (`l = 0.10`, `+1.04`), `103.78` (`l = 0.20`, `+0.88`), and `104.85` (`l = 1.00`, `+1.96`, `i = 7.76°`). Darkness relies strictly on the `2.7–3.6σ` astrometric AMRF clearance (and `WD + M-dwarf` triples with `P_in ≲ 8.5 d` remain allowed).
4. **FIX FALSE PRECISION ON CYCLE COUNT & PERIASTRON:** Change "50-cycle" to **`46.6` cycles** (`1877.7 d / 40.27 d`). At `e = 0.032 ± 0.054`, periastron time is uncertain by **`σ(Tp) = ±5.0 d` (MCMC) to `±9.9 d` (DR4 `_supp`)** (`±45–90°`!). Remove the to-the-minute periastron claim (`2027-01-19 18:51 UTC`) and publish the **ascending-node / RV quadrature ephemeris** (`±0.95 d`) instead.

---

## 5. Deep Forensic Teardown of GOLD #2 — `Gaia DR4 6043787441022451840` (`TIC 67604637`)

**Verdict:** **`DOWNGRADE_CANDIDATE`** *(Downgrade GOLD → High-Priority SILVER Follow-Up Target)*  
**Verification Script:** [rt3_gold2_local_killtests.py](./code/wave7/redteam_7C/rt3_gold2_local_killtests.py) + live `gaiadr4.ap_xp` / `ap_rvs` / `vari_rotation_modulation`.

### 5.1 Fatal Kill Switches Against GOLD Status
1. **PARTIAL-ARC COVARIANT `(P, l_dyn)` LOOPHOLE DESTROYS "0 SURVIVING 2D MS+MS TRIPLES":**
   - Gaia DR4's `69` AL transits span only **`1,730.5 d` (`0.53` cycles)** and the `20` RVs trace a **monotonic downward slope (`−4 → −21 km/s`) with ZERO turnaround**, which is why `gaiadr4.nss_non_linear_spectro` classifies it as **`TrendSB1`** and `nss_two_body_orbit_supp` lists **`original_solution_types = ['TrendSB1', 'OrbitalPoorlyConstrained']`, `flags = b56:TREND_COMBINATION`, `efficiency = 0.0348`, `significance = 7.07`** (`a0 = 10.38 ± 1.47 mas`, `14%` error — Track 7C omitted `OrbitalPoorlyConstrained` and `sig = 7.07`!).
   - Our independent **coupled (`l = 0`) and decoupled (free `l`) continuous profile-likelihood scan** across `P ∈ [2000, 6000] d` proves a severe covariant degeneracy:
     | Trial `P` (d) | `Δχ²` (dec) | `Δχ²` (`l=0`) | `a0` (mas) | `K1` (km/s) | `M2(l=0)` | `M2_dyn` | **`l_dyn`** | **`AMRF_obs` (`M1=1.038`)** |
     | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
     | `3245` | `+0.00` | `+0.00` | `10.617` | `10.72` | `1.187` | `1.167` | `−0.0060` | `0.6997` |
     | `2950` | `+1.43` | `+2.03` | `9.087` | `10.86` | `1.030` | `1.130` | **`+0.0322`** | `0.6344` |
     | **`2800`** | **`+4.25` (`2.06σ`)** | `+5.85` | `8.350` | `10.92` | `0.955` | **`1.107`** | **`+0.0513`** | **`0.6033`** |
     | **`2660`** | **`+9.35` (`3.06σ`)** | `+12.28` | `7.687` | `10.97` | `0.889` | **`1.080`** | **`+0.0678`** | **`0.5744`** |
   - Compare **`P = 2,800 d` (`2.06σ`)** to real Mamajek (2022) 2D MS+MS pairs at DR4 calibrated `M1 = 1.038 M☉` (`[Fe/H] = +0.29`): **`max_2D = 0.5937`** (`0.60+0.60 M☉`, `l_G = 0.083`; or `0.6179` at Track 7C's `M1 = 1.00, [Fe/H] = +0.51` — already EXCEEDING `AMRF_obs = 0.6108` at `2.06σ`!). Even better, a **`0.55+0.55 M☉` M0V+M0V inner binary** (`M2 = 1.10 M☉`, `l_G = 0.043–0.052`) matches `M2_dyn = 1.11 M☉` AND `l_dyn = +0.051` to `< 0.01`, AND **IMPROVES the 9-band empirical Mamajek SED by `Δχ²_raw = −2.39` (`[Fe/H]=0`) to `−5.80` (`[Fe/H]=+0.51`)** (`Δχ²_resc = −0.64` to `−1.34`)! At `P = 2,660 d` (`3.06σ`), `AMRF_obs = 0.5744 < max_2D = 0.5937` outright. **The claim of "0 surviving 2D MS+MS triples" is therefore FALSIFIED across the `2–3σ` partial-arc corridor.**
2. **UNCALIBRATED DR4 `ap_rvs` PARAMETERS & `1.9×` `R_1` CONTRADICTION:**
   - Live `gaiadr4.ap_rvs` reveals Track 7C cited **uncalibrated** `logg_gspspec = 3.647` & `mh_gspspec = +0.506`, and computed `R_1 = 2.47 R☉` from `log g = 3.65` in its self-lensing check (`b/R_1 = 21.3`), contradicting BOTH its own SED (`R_1 = 1.28 R☉`) AND Gaia DR4's official calibrated outputs: **`teff_gspspec_calib = 5492 K`, `logg_gspspec_calib = 4.131`, `mh_gspspec_calib = +0.292`, `radius_flame_spec = 1.479 R☉`, `mass_flame_spec = 1.038 M☉`**, `teff_gspspec_ann = 5512 K`, `logg_gspspec_ann = 4.148`, **`mh_gspspec_ann = +0.047`** (`flags = '000000000000'`), and `ap_xp mh_gspphot = 0.000`! (Note `ap_xp` `distance_gspphot = 468 pc` and StarHorse `dist50 = 442 pc, met50 = -0.54` were biased by single-star DR3/DR4 `RUWE = 6.93 / 11.13` parallax bias!). True `b/R_1 = 52.6 / 1.35 = 39` (still no self-lensing).
3. **UNDISCLOSED `gaiadr4.vari_rotation_modulation` SIGNAL & TESS S91 CONTAMINATION:**
   - Live ESA TAP shows `6043787441022451840` is cataloged in `gaiadr4.vari_rotation_modulation` with **`best_rotation_period = 6.23477 ± 0.00001 d` (`FAP = 6.63e-5`, `amp = 1.27 mmag`)** and `outliers_time = [1836.24 d]`. In TESS S91 (sole sector confirmed by MAST; `TIC Rcont = 0.1971` from the `8.74"` `G = 14.84` neighbor), our LS check shows a `15.49 d` drift (`pwr = 0.1335`, `corr_sap_x = -0.28`), visibly present in Track 7C's `fig3f` inset.
4. **AL `t_J2010 = 1835–1837 d` OUTLIER BURST AUDIT:**
   - All top `|z|` AL residuals (`-4.46σ` to `+3.19σ`) occur during an 18-transit early-mission revisit burst (`t_J2010 ∈ [1834.5, 1837.5] d`, NOT 4 transits as Track 7C stated) at scan angles `ψ = 170°–179°`, within `13°–17°` of the `8.74"` `G = 14.84` neighbor (`PA = 11.4°` / anti-`191.4°`). Positively, dropping all 18 transits in that window (`N = 51`) collapses `χ²_AL` from `100.28 (rχ² = 1.67)` to **`36.59 (rχ² = 0.87, RMS = 22.2 μas, max|z| = 2.29σ)`** while preserving the orbit (`a0 = 10.82 mas, i = 92.06°`).

### 5.2 Why It Remains a High-Priority SILVER Target
The VLTI/GRAVITY angular separation math is independently confirmed (`Mode 1`: `ρ = 5.09 → 10.08 → 14.55 → 18.30 mas` across `2027.0–2028.5`; published `_supp`: `7.35 → 12.16 → 16.34 → 19.66 mas`), and **a single `2027` high-res RV (`G = 12.10`, `σ < 0.2 km/s`)** immediately collapses the `2660–5017 d` period degeneracy and decisively separates a `P ~ 2,800 d` M0V+M0V triple from a `P ≥ 3,245 d` dark compact remnant!

---

## 6. Independent Audit of All 6 SILVER / SILVER\* Contenders

Executed via [rt4_silver_and_refutations_audit.py](./code/wave7/redteam_7C/rt4_silver_and_refutations_audit.py) + live ESA DR4 TAP + VizieR + ZTF:

1. **`2629313699403900416` (`TYC 5226-121-1`, SILVER #1) → `PASS_WITH_CAVEATS`:**
   - **Bonus Red-Team Confirmation:** Live VizieR uncovered a **2009-08-23 RAVE DR6 radial velocity (`HRV = -6.78 ± 1.45 km/s`)** that agrees with Gaia DR4 `_supp`'s `1439.4 d` orbit prediction (`-7.22 km/s`) to **`+0.44 km/s` (`0.3σ`)** across a `10.5`-year baseline!
   - **Required Caveats:** Real Mamajek (2022) expands surviving 2D MS+MS pairs from `26` to **`93`** (down to `0.46+0.44 M☉`, `l = 0.020`). Raw AL residuals are severely non-Gaussian (`χ²_raw = 539.7`, `rχ² = 9.64`, `RMS = 80.6 μas`, `max|z| = 15.64σ`, `ipd_frac_multi_peak = 2` — Track 7C did not report `rχ²_AL = 9.64` or `15.6σ`!). Fix SDSS `u` halo in SED (`rχ² = 130.7`).
2. **`4538366910897880704` (`TIC 82516387`, SILVER #2) → `DOWNGRADE_CANDIDATE`:**
   - Clean `2.50`-cycle AL (`rχ² = 1.05`) and quiet `2,193 d` ZTF light curve (`543` epochs, `MAD = 13.1 mmag`). **However:** `0/69` valid DR4 RVs, **`389`** surviving real-Mamajek 2D triples (down to `l = 0.009`), SED prefers a single MS star (`Δχ²_resc = -1.49`), `nss_multiplicity = 1` (`3.57"` neighbor), DR4 `ap_xp mass_flame = 1.118 M☉`. Watchlist only until first RVs are taken.
3. **`5310002620783094656` (SILVER #3) → `DOWNGRADE_CANDIDATE`:**
   - Luminous K-giant (`M_G0 = -0.43`, `R_1 = 18.1–20.5 R☉`) permits **`3,004`** real-Mamajek 2D triples (down to `l = 0.0013`), face-on `i = 171.5°` gives flat/noisy RVs (`K1 = 1.07 km/s`, `RMS = 3.65 km/s`, `M2_dyn = 0.475 M☉`), `flags = 0xc2000000000000` (`COMBINATION_REJECTED_BAD_F2` + `COMBINATION_FAILED`), `nss_multiplicity = 3`, and `31.7 d` Gaia EP SRV.
4. **`1191877893072488192` (`TIC 105738931`, SILVER #4) → `PASS_WITH_CAVEATS`:**
   - Strongest SILVER giant (`29/29` RVs `rχ² = 0.53`, `RMS = 1.15 km/s`, also in `rvs_two_body_orbit`; `rχ²_AL = 1.47`; `740` flat ZTF `zg` epochs `MAD = 10.9 mmag`; calibrated `ap_rvs mh_gspspec_calib = -0.65`, `mass_flame_spec = 0.928 M☉`). Must disclose `0.50`-cycle `b56:TREND_COMBINATION`, **`726`** surviving real-Mamajek 2D triples (`l ≥ 0.004`), `l_dyn = +0.052`, `2.15"` neighbor (`nss_multiplicity = 1`), and `M1` tension (`mass_flame = 1.484` in `ap_xp` vs `0.928` in `ap_rvs`).
5. **`5234126461531836672` (SILVER\* #1) → `KILL`:**
   - **SCOOPED in live `tap.gams-triage.org` (`gams_dr4.main` + `gams_dr4.orbits`)** + **`2.6σ` companion light (`l_dyn = +0.0703`, `P(l≤0) = 0.0053`, `ΔlnL = +4.33`)** + **`946`** surviving 2D MS+MS triples (`R_1 ~ 10.5 R☉`). Remove from candidate list!
6. **`4254085465180448512` (SILVER\* #2) → `KILL`:**
   - **`2.1σ` companion light (`l_dyn = +0.0598`, `P(l≤0) = 0.016`)** + bad AL residuals (`rχ²_AL = 3.59`, `max|z| = 9.95σ`, `s_AL = 42.7 μas`) + **`2,897`** surviving 2D triples + luminous `40 R☉` giant whose DR4 `ap_rvs` **`mass_flame_spec = 2.657 M☉`** (`2×` Track 7C's `1.327 M☉`!).

---

## 7. Independent Audit of All 6 Refutations + Control

All `t0_g` zero points in `vari_compact_companion` were independently verified to be **`J2010.0 = JD 2455197.5`** (all 6 Gaia EP curves yield `φ₂ = ±177° to ±179.6°` at `J2010.0` vs scrambled phases at `J2017.5`).

1. **REFUTATION #6 (`_supp` Spurious Orbit) — `6593961481644958464` → `PASS_PUBLISHABLE`:**
   - Verified across both `J2017.5` and `J2010.0`: `51/51` valid RVs are dead flat (`χ²_flat = 32.54`, `rχ² = 0.65`, `K1 = 1.03 km/s` vs `121.4 km/s` predicted by `_supp` `2.39 M☉`), AL fails (`rχ² = 17.88`, `max|z| = 11.48σ`), and live ESA DR4 TAP reveals the **root cause**: `gaiadr4.nss_acceleration_astro` lists a `JerkColour` solution (`sig = 11.11`, `gof = 24.68`, `acc = (−0.046, −0.112) mas/yr²`), i.e., a long-period acceleration misfit as a `26.98 d`, `e = 0.754` orbit.
   - **Minor Fix:** Delete the claim that TESS S95 reveals "`14.07 d` rotational starspots" — TESS S01/S28/S68 (`TESS-SPOC`) are dead flat (`0.49–1.50 ppt`), proving the S95 QLP `14.07 d` signal is a **13.7-day TESS lunar-orbit scattered-light artifact**.
2. **REFUTATION #1 (VCC) — `3795442709482393344` (`ASAS J114259-0041.5`) → `PASS_WITH_CAVEATS`:**
   - W UMa overcontact nature is 100% real (TESS S46/S72 `A4/A2 = 0.116–0.122`, unequal minima, `ipd_frac_multi_peak = 16`, live APOGEE DR17 `Vsini = 76.4–90.4 km/s`), **but** it is already cataloged as `EW` in VSX, ASAS-SN, Gaia DR4 `vari_eclipsing_binary`, and Zenodo `10.5281/zenodo.25402338`. Present as a catalog-contamination finding (`#3` bright non-EB in DR4 VCC is a known W UMa), not an original classification.
3. **REFUTATION #2 (VCC — Pawlak, Mazeh & Ratajczak 2026 #3) — `4262419694582401920` (`TIC 374080423`, `ZTF J190651.53-011900.6`) → `KILL` (DO NOT PUBLISH!):**
   - **Fatal Audit Findings:**
     1. Track 7C's sole TESS sector (`S54 QLP`) lost `65%` of cadences to `QUALITY != 0` (`987 / 2,781`), has **`corr(flux, sap_bkg) = +0.422`** (`sap_bkg` swings `−6,680` to `+23,601`), exhibits a massive vertical Earthshine ramp at phase `0.62` (clearly visible in Track 7C's `fig1c`!), and was folded on `P_VCC = 17.47801 d` instead of `P_SB1 = 17.48359 d` (creating a `21°` phase drift over 91 cycles: `φ₂` shifts from `−136.7°` to `−157.6°` immediately upon fixing `P`!). Track 7C also missed **TESS Sector 80 (`QLP`)**.
     2. Our newly downloaded **1,647-epoch, 7.5-year IRSA ZTF light curve** ([ztf_4262419694582401920.csv](./code/wave7/redteam_7C/ztf_4262419694582401920.csv)) **completely demolishes** Track 7C's TESS metrics: `LS 2×P = 17.47876 d` (`pwr = 0.828` in `zr`), **`zr` (`N = 1,136`): `A2 = 81.5–83.1 ppt`, `φ₂ = +178.2°` (`P_SB1`), `A1/A2 = 0.118`, `A4/A2 = 0.043`** (NOT `A1/A2 = 0.591`, `A4/A2 = 0.123`, `φ₂ = −136.7°`!). Gaia EP (`N = 75`) likewise shows clean `φ₂ = +179.2°`, symmetric maxima (`+77.6 / +80.1 ppt`), and flat `BP−RP = 2.029 ± 0.006`.
     3. Track 7C's own `step4a` SED **rejected** both `2.36 M☉` (`Δχ²_resc = +4.04`) and stripped `1.72 M☉` (`+2.28`) luminous Algols (omitted from `wave7_track7C.md`!).
   - While ZTF `zr` shows real `~37 ppt` unequal minima (`−113` vs `−76 ppt`), in an `e = 0.158`, `f_RL ~ 1.1` giant that can arise from eccentric gravity darkening/beaming or a shallow grazing eclipse (`VSX = EB:`). This target is **unsettled** and requires optical/NIR spectroscopy — **retract this refutation completely!**
4. **REFUTATION #3 (VCC) — `4056463535868914304` (`OGLE-BLG-ELL-007730`) → `PASS_PUBLISHABLE`:**
   - Confirmed `4XMM J175030.1-294232` X-ray source (`4.38e-14`), massive `±200 ppt` non-repeatable TESS S39/91/92 spot swings (`φ₂ = −164° → +44° → −172°`), `Δ(BP−RP) = 98 mmag`, RVs fail `P_VCC` (`rχ² = 14.2`, `FAP = 1.0`), `nss_multiplicity = 23`.
5. **REFUTATION #4 (VCC) — `4090625190283788160` (`TIC 244510012`) → `PASS_PUBLISHABLE`:**
   - Unlisted in VSX, `16/23` RVs fail `P_VCC = 47.078 d` (`rχ² = 46.16`, `FAP = 1.0`; real `P_RV = 5.459 d`, `FAP = 7.2e-6`), TESS S91/92 dominated by `11.8–14.4 d` with drifting phase (`+18.7° → +79.3°`), `vbroad = 39.4 km/s`.
6. **REFUTATION #5 (VCC) — `1270141233816466176` (`UV CrB`, `TIC 282851301`) → `PASS_PUBLISHABLE`:**
   - `68/68` RVs lock `P = 18.660 d` to `+0.3°` (`FAP = 6.3e-68`, `K1 = 21.93 km/s`, `f(M) = 0.0204 M☉`, `M2_min = 0.38 M☉` / `0.43 M☉` at `i = 116°`; Gaia's `Orbital` `e = 0.404` fails RVs at `rχ² = 541`!), and TESS S78 `TESS-SPOC` collapses `32×` (`2.30 ppt` vs `74.9 ppt` Gaia EP). **Mandatory additions:** credit `UV CrB` (`VSX = ELL/RS`, SIMBAD `SB* K1III`), report the missed **Swift `2SXPS J152225.2+253727`** X-ray detection (`CR = 0.0381 cts/s`) and DR4 **`vbroad = 36.76 ± 0.19 km/s`**.
7. **CONTROL (VCC) — `6438289399868305664` (`ASASSN-V J184850.96-644309.3`) → `PASS_PUBLISHABLE`:**
   - Confirmed clean 4-sector TESS pure-`A2` lock (`−179.8° to +171.7°`) and `56/72` locked RVs (`f(M) = 0.6405 M☉`, `rχ² = 1.64`). Rightly NOT refuted.

---

## 8. Independent Verification Artifact Inventory (`code/wave7/redteam_7C/`)

- [rt1b_live_audit_fast.py](./code/wave7/redteam_7C/rt1b_live_audit_fast.py) → [rt1b_live_audit.json](./code/wave7/redteam_7C/rt1b_live_audit.json) (Live ESA DR4/DR3 TAP, CfA Sesame, Skydex, GitHub, VizieR, MAST, IRSA ZTF).
- [rt1c_esa_dr4_ap_and_gs.py](./code/wave7/redteam_7C/rt1c_esa_dr4_ap_and_gs.py) → [rt1c_esa_dr4_ap.json](./code/wave7/redteam_7C/rt1c_esa_dr4_ap.json) (Live `gaiadr4.gaia_source`, `ap_xp`, `ap_xp_supp`, `ap_rvs`, `ap_chem`, `nss_acceleration_astro`, MAST TIC sectors).
- [rt2_gold1_local_killtests.py](./code/wave7/redteam_7C/rt2_gold1_local_killtests.py) (GOLD #1 coupled `l` profile likelihood, real Mamajek 2022 2D AMRF & empirical SED, J2017.5/J2010.0 check, ephemeris audit).
- [rt3_gold2_local_killtests.py](./code/wave7/redteam_7C/rt3_gold2_local_killtests.py) (GOLD #2 coupled & decoupled partial-arc profile scan, `t = 1835–1837 d` burst & `8.74"` neighbor PA audit, real Mamajek 2D AMRF & SED, VLTI separation).
- [rt4_silver_and_refutations_audit.py](./code/wave7/redteam_7C/rt4_silver_and_refutations_audit.py) (All 6 SILVERs, REFUTATION #6, Bessel check, and all 5 Territory A VCC refutations + control).
- [rt5_deep_zenodo_skydex_antiscoop.py](./code/wave7/redteam_7C/rt5_deep_zenodo_skydex_antiscoop.py) → [rt5_deep_antiscoop_receipt.json](./code/wave7/redteam_7C/rt5_deep_antiscoop_receipt.json) (896 attached files across 373 Nov–Dec 2026 Zenodo records + GitHub `macrogrants/skydex` raw files + live GAMS DR4 TAP + Askully).
- Downloaded ZTF Light Curves: [ztf_914338240273555072.csv](./code/wave7/redteam_7C/ztf_914338240273555072.csv), [ztf_4262419694582401920.csv](./code/wave7/redteam_7C/ztf_4262419694582401920.csv), [ztf_4538366910897880704.csv](./code/wave7/redteam_7C/ztf_4538366910897880704.csv), [ztf_1191877893072488192.csv](./code/wave7/redteam_7C/ztf_1191877893072488192.csv).
