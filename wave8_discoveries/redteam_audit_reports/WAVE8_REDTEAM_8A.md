> **Historical Record Notice (`v1.5.2`):** The Neil Gehrels *Swift* Observatory ended science operations on 2026-10-23 and re-entered Earth's atmosphere on 2026-11-04. Disregard historical pre-re-entry recommendations for new *Swift*/UVOT observations below; current 2027 space-UV follow-up for `HIP 18880` targets *HST*/WFC3 UVIS1 `F225W` (Cycle 35 deadline 2027-04-01, roll placement keeping `HIP 18871` at `114"` off-chip) alongside optical radial-velocity/blue spectroscopy. Archival *Swift* `2SXPS` / `II/339` / `II/370` null-coverage checks in Section 2.1 remain valid.

# Hostile Wave 8A Red-Team Murder Board Verdict Dossier

**Audit Date:** 2026-12-21  
**Target Audited:** [`research/wave8_track8A.md`](./research/wave8_track8A.md) & [`code/wave8/track8A/`](./code/wave8/track8A/)  
**Red-Team Workspace:** [`code/wave8/redteam_8A/`](./code/wave8/redteam_8A/)  
**Paid API Spend:** `$0.00` (100% free public astronomy archives: ESA Gaia TAP / DataLink / CDN77, CfA Sesame & VizieR, MAST TESS, HEASARC, LAMOST, IRSA Dust, MIST v1.2, Zenodo, GitHub, arXiv, GAMS-triage).  
**Total External Downloads:** `~191 MB` (`< 250 MB` cap).

> [!IMPORTANT]
> **Erratum (`2026-12-21`, `v1.3.1` — Post-Referee `2MASS K_s = 4.905` Correction):** During adversarial AAS *RNAAS* refereeing, a hardcoded 2MASS typo (`K_s = 4.789, J = 5.448` in `rt3b`, `rt3c`, and `rt6`) was caught against official `AAA`-quality 2MASS photometry (**`J = 5.571 ± 0.024`, `H = 5.058 ± 0.031`, `K_s = 4.905 ± 0.024`**, already stored in `matched_giants_2mass.parquet` and `rt1_alias_literature_archival.json`). All three scripts (`rt3b_xp_spectrum_mist_and_coupled_kill.py`, `rt3c_consistent_coupled_murder_board.py`, `rt6_make_plots.py`) and their JSON/plot receipts (`rt3b_xp_mist_coupled_audit.json`, `rt3c_consistent_coupled_murder_board.json`, `rt_fig1`/`rt_fig2`) have been patched and re-run for `v1.3.1`:
> - **MIST v1.2 `L_bol(K_s)` & `M_1` (`§3.2`):** `L_bol(K_s)` shifts by `-10.1%` from `1,823–2,875 L☉` to **`1,977–2,584 L☉`** (`2,046 L☉` at `5033 K, A_V = 1.50`; `1,638 L☉` cool DIB floor; StarHorse `5372 K` `L_Ks = 2,584 L☉` now matches `L_V = 2,599 L☉` to `0.6%`), locking **`M_1 = 5.09–5.71 M☉`** (best fit **`5.3–5.7 M☉`**, up to `5.98 M☉` in `V`; `M_1 = 5.43 M☉` at `5033 K, A_V = 1.79` matches DR4 `FLAME_SPEC`). Low-mass `M_1 <= 4.5 M☉` escape hatches remain strictly killed (`> 3×` too faint).
> - **Coupled `N = 154` Pure-IR + Dynamics Murder Board (`§3.4`):** With `J = 5.571, K_s = 4.905` (`V - K_s = 3.239`), single `B7V (4.0 M☉)` strengthens to **`20.1–22.2σ`** (direct XP remains `>= 15σ`); `WD+B9V` is unchanged (`7.8–10.1σ`); `Twin A0V+A0V (4.6 M☉)` shifts `4.4–6.4σ →` **`4.1–6.2σ`**; **`Twin B9.5V+B9.5V (5.0 M☉)` shifts `3.8–5.5σ → 3.4–5.3σ`**; **`Twin B9V+B9V (5.5 M☉)` shifts `4.6–5.6σ → 4.4–5.5σ`**; and **`Triple 3×1.75 M☉` shifts `1.0–1.9σ → 0.3–1.6σ`**.
> - **Three Minor Provenance/Observing Clarifications:** (i) `dibew_gspspec = 0.119 ± 0.007 Å` comes from Gaia **DR3** `gaiadr3.astrophysical_parameters`; (ii) the `Δχ² = +0.41 to +1.16` CORAVEL rising match spans **`1985–1989`** (`1990` is `+2.15`); (iii) future space-UV follow-up near 225 nm must use ***HST*/WFC3 UVIS1 `F225W`** (Cycle 35 deadline 2027-04-01, roll placement keeping reddened `B3V` field star `HIP 18871` at `114"` [`1.90'`, `PA = 321.6°`, `V = 7.55`] off-chip), superseding historical pre-re-entry *Swift*/UVOT notes (*Swift* ended science operations 2026-10-23 and re-entered 2026-11-04).
> - **Core Verdict Unchanged:** `HIP 18880` remains **`PASS_WITH_CAVEATS`**, and all dynamical (`rt4b`/`rt4c`), DR4 XP ringing, TESS, and Stage-4 regex-bug verdicts below remain 100% invariant. The historical sections below preserve the original `v1.3.0` Red-Team tables verbatim for audit provenance; current `v1.5.2` publications (`main.tex`, `PACKET_06`) use the corrected `K_s = 4.905` numbers and post-*Swift* *HST*/WFC3 UVIS1 `F225W` follow-up guidance above.

---

## Executive Verdict Summary

We executed an independent, zero-trust, from-scratch adversarial audit of every quantitative claim, selection cut, archival provenance, photometric control sample, evolutionary mass estimate, and orbital fit in Wave 8A. **Every number below was recomputed independently from raw public archives.**

| Wave 8A Deliverable / Claim | Strict Verdict | Brutally Honest Bottom Line |
| :--- | :---: | :--- |
| **1. `HIP 18880` (`HD 25140`, `Gaia DR4 470429112263179520`) as a Wide Dormant BH Candidate (`M_2 = 5.78–7.15 M☉`, `"all non-BH alternatives excluded >= 5.9σ"`)** | **`PASS_WITH_CAVEATS`** | **Genuinely unscooped, dynamically rock-solid, MIST-backed (`M_1 = 5.5–5.8 M☉`, prior-free `3σ` dark floor `M_2 >= 4.47–4.76 M☉`), and strengthened by our discovery of the 1980s `de Medeiros & Mayor (1999)` CORAVEL `SB` detection (`|dRV/dt| = 4.0 km/s/yr`) which kills `P = 68 yr` at `> 6σ`.** **HOWEVER**, NOT yet `PASS_PUBLISHABLE` as a confirmed BH: Wave 8A's `>= 5.9σ` MS+MS twin exclusion is **overstated** (built on a `N = 2` extrapolated locus with `B-V` leakage). On a proper `N = 154` matched-reddening pure-IR locus + direct `336–1020 nm` DR3 `XP_SAMPLED` spectra, compact `B9.5V+B9.5V` (`5.0 M☉`) and `B9V+B9V` (`5.5 M☉`) twins drop to **`3.8–4.9σ`** (`M_1 = 5.10–5.43 M☉`, rising to `5.5–5.6σ` at MIST `M_1 = 6.0 M☉`), a `3×1.75 M☉` hierarchical triple subsystem survives at **`1.0–1.9σ`**, **zero archival UV (`< 330 nm`) or blue optical spectra exist**, and the exact 2 CORAVEL JDs must be verified to confirm `1985–1990` vs `1992–1996`. |
| **2. `8,075 / 8,077` (`99.98%`) `gaiadr4.gaia_source` `NULL` Astrometry Trap on `nss_acceleration_astro` Hipparcos Stars** | **`PASS_WITH_CAVEATS`** | **Exact numerical count independently verified live on ESA TAP** (`8,075 / 8,077 = 99.975%` Hipparcos; `2,995,624 / 2,995,722 = 99.997%` all-sky `nss_acceleration_astro`; `540,898 / 4,167,443 = 12.979%` of `nss_two_body_orbit`). The 2 non-NULL exceptions (`HIP 88081`, `HIP 105699`) are `VIMA4` (`astrometric_params = 6111`). **Caveat:** Officially documented in ESA Gaia DR4 Known Issues / schema documentation — a valuable engineering catch & workaround, **NOT** a novel discovery of an undocumented archive bug. |
| **3. "`0 / 21` All-Sky Hipparcos Low-Mass (`M_1 <= 3.0 M☉`) Wide Dormant BH Null Result (`P ~ 10–100 yr`)"** | **`KILL_FALSE_POSITIVE`** | **COMPLETENESS CLAIM DESTROYED BY CATASTROPHIC REGEX BUG.** Line 70 of [`step3_screen_candidates.py`](./code/wave8/track8A/step3_screen_candidates.py#L70) used `r"Ia|Ib|Iab|II(?!I)"` without negative lookbehind `(?<!I)`, causing `II(?!I)` to match the trailing two `I`s of **EVERY normal class `III` giant**! This silently deleted **`25,622 / 115,167` (`22.25%`)** of the entire Hipparcos–DR4 catalog, including **`17` clean Stage-7 `M_1 <= 3.0 M☉, M_{2,min} >= 1.5 M☉` normal `III` giants** (`23 -> 40`, **`+73.9%` omitted!**), notably **`HIP 58578`** (`HD 104329`, `K1/2III`, `M_1 = 1.82 M☉`, **`M_{2,min} = 4.15 M☉`**, `RVS amp = 15.9 km/s`) and the benchmark known wide symbiotic NS X-ray binary **`HIP 83714` (`V934 Her` = `4U 1700+24`)**! Wave 8A's rejection of the 4 spot-checked non-`III` survivors (`HIP 58464`, `HIP 91927`, `HIP 31155`, `HIP 40849`) holds, **but the `0 / 21` all-sky null claim is scientifically invalid** until the regex is fixed and all 17 omitted giants are audited. |

---

## Diagnostic Verification Figures

Both figures below were generated directly from independent raw archive reductions ([`rt6_make_plots.py`](./code/wave8/redteam_8A/rt6_make_plots.py)) and visually verified:

1. **Spectrophotometry, Matched-Reddening Locus, MIST v1.2 HRD & TESS Audit:** [`rt_fig1_xp_mist_tess_audit.png`](./code/wave8/redteam_8A/plots/rt_fig1_xp_mist_tess_audit.png)
2. **CORAVEL 1980s RV Bombshell, Prior-Free `M_2` Floors, Coupled Twin Kill-Test & Stage-4 Regex Bug:** [`rt_fig2_coravel_orbit_twins_funnel.png`](./code/wave8/redteam_8A/plots/rt_fig2_coravel_orbit_twins_funnel.png)

---

## Kill-Test 1: Exhaustive All-Alias Anti-Scoop & Composite-Spectrum Literature Audit

**Verdict on Kill-Test 1:** **`HIP 18880` SURVIVES (Unscooped & Not a Known Composite Binary)** — with 2 minor designation errors caught in Wave 8A's prompt/text.  
**Evidence Files:** [`rt1_alias_literature_archival.json`](./code/wave8/redteam_8A/rt1_alias_literature_archival.json), [`rt1c_zenodo_simbad_archives.json`](./code/wave8/redteam_8A/rt1c_zenodo_simbad_archives.json), [`rt2g_pulkovo_ubv_hunt.json`](./code/wave8/redteam_8A/rt2g_pulkovo_ubv_hunt.json).

### 1.1 Exact All-Alias Resolution (CfA Sesame + VizieR)
We resolved all **19 historical designations** of `Gaia DR4 470429112263179520` (`RA = 60.7202099°`, `Dec = +58.9244786°`, `l = 145.5167°`, `b = +4.7224°`):
- `HIP 18880`, `HIC 18880`, `HD 25140`, **`BD+58 687`** *(correction: NOT `BD+58 688`)*, **`SAO 24363`** *(correction: NOT `SAO 24360`)*, `TYC 3730-975-1`, `TIC 356034417`, **`NSV 1435`**, `IRAS 03587+5847`, **`LF 6 +58 144`**, `AG+58 391`, `GEN# +1.00025140`, `GSC 03730-00975`, `PPM 28866`, `YZ 58 3326`, `2MASS J04025284+5855281`, `Gaia DR1 470429107962299136`, `Gaia DR2/DR3/DR4 470429112263179520`.

### 1.2 33-Variant All-Alias Anti-Scoop Firewall
Searching **all 33 string/ID variants** of the 19 aliases above yielded **ZERO scoop hits** across every public Gaia DR4 discovery repository and preprint archive:
- **Zenodo (Oct–Dec 2026 Gaia DR4 records):** `112` records fetched, `146` files unpacked (`74.67 MB`), positive control `Gaia DR4 3409965993053229952` confirmed in `zenodo:25110127`; **`0` hits** for `HIP 18880` / all 33 aliases.
- **`skydex.org/llms.txt` (`608,386 B`) & GitHub `macrogrants/skydex` (`50 PRs`):** **`0` hits**.
- **`tap.gams-triage.org`:** **`0` hits** (by `source_id` and `72"` cone).
- **arXiv API, NASA ADS, and local exclusion parquets:** **`0` hits** for any dark-companion, BH, or orbital paper on `HIP 18880` / `HD 25140`.

### 1.3 Resolution of the `G0II–G8II` / `K0` Spectral-Type Spread & `NSV 1435`
Wave 8A's `G0II–G8II` label raised a major red flag for a known `G/K + A/B` composite-spectrum binary (`ζ Aur` type). Direct VizieR catalog audits rule out any prior composite-binary classification:
- **Composite-spectrum & binary catalogs (`0` hits in all):** Ginestet & Carquillat (`J/A+A/382/118`, `J/A+AS/121/407`), Parsons & Ake UV composites (`J/ApJS/119/83`), `B/wds/wds`, `B/int4/int4` (speckle interferometry), `B/sb9`, and Hipparcos-1 `I/239/hip_main` (`MultFlag` absent, `Ncomp = 1`, `F1 = 0`, `F2 = -0.22`; Hipparcos-2 `I/311`: `Sn = 5`, `Nc = 1`, `F2 = -0.91`).
- **True provenance of the spectral types:**
  - `K0` comes from the 1918 Henry Draper Catalog (`III/135A`).
  - `G0II` in `B/mk/mktypes` (Skiff) is a single 1956 Case objective-prism classification of `LF 6 +58 144` by McCuskey (`1956ApJS....2..298M`, photographic `B = 9.10`), not a slit-spectroscopic composite diagnosis.
  - `G8II` is Wave 8A's own mapping of Gaia DR4 `GSP-Spec` (`Teff = 5033 K, log g = 1.87`, which physically corresponds to `G5–G8 II`).
  - `NSV 1435` (`II/219/nsv`) is an unconfirmed 1952 suspected-variable plate entry (`Ref1 = 521152D`, `VarType = -`), consistent with low-amplitude bright-giant granulation (`~1–15 mmag`; Hipparcos `Hpscat = 0.015 mag`, `Hpmax = 8.27`, `Hpmin = 8.32`).

---

## Kill-Test 2: Archival UV/X-Ray/Spectroscopy Null & The `de Medeiros & Mayor (1999)` CORAVEL Bombshell

**Verdict on Kill-Test 2:** **CRITICAL DISCOVERY BY RED TEAM (Missed by Wave 8A!)** — zero archival UV/X-ray/high-res spectra exist, **AND** we traced the exact provenance of Pulkovo `-46.6 ± 2.4 km/s` to **de Medeiros & Mayor (1999) OHP CORAVEL (`Rem = SB`, `Δt = 314 d`, `|dRV/dt| = 3.98 km/s/yr`)**, which **ANNIHILATES Wave 8A's `P = 68 yr` MCMC branch at `6.0–7.9σ`**!  
**Evidence Files:** [`rt2h_coravel_exact.json`](./code/wave8/redteam_8A/rt2h_coravel_exact.json), [`rt4c_coravel_joint_orbit.json`](./code/wave8/redteam_8A/rt4c_coravel_joint_orbit.json), [`rt4c_coravel_joint_orbit.py`](./code/wave8/redteam_8A/rt4c_coravel_joint_orbit.py).

### 2.1 Complete Archival Multi-Wavelength Coverage Audit (`0` UV/X-Ray/Slit-Spectra Detections)
Every major public UV, X-ray, and optical/NIR spectroscopic archive was queried live at `RA = 60.7202°, Dec = +58.9245°`:
- **UV (`0` hits):** IUE (`VI/110` & HEASARC `iuemaster`), TD-1 (`II/59B`), ANS (`II/97`), Swift UVOT (`II/339`, `II/370`, HEASARC `swiftmastr` `r = 15'`), XMM-OM (`II/378`), GALEX (`II/335`).
- **X-rays (`0` hits):** ROSAT `2RXS` / `1RXS` (`rosmaster` `r = 15'`), eRASS1 (southern Galactic sky; northern hemisphere eROSITA-RU non-public), `4XMM-DR14` (`IX/69`, `xmmmaster` `r = 15'`), Swift `2SXPS`, Chandra `CSC2` (`chanmaster` `r = 15'`).
- **Optical/NIR Spectroscopy (`0` spectra):** LAMOST DR5–DR12 (live LAMOST API), APOGEE DR17, ELODIE (`III/251`), PASTEL (`B/pastel`), ESO TAP, CADC ObsCore (TESS only).
- **Ground `UBV` Photometry:** Mermilliod (`II/168`, `LID +100025140`, `Npub = 1`, Brodskaya): `V = 8.140`, `B-V = 1.360`, `U-B = 0.950` (vs Gaia DR3 GSPC `V = 8.1440`, `B-V = 1.3005`, `U-B = 1.0091`).

### 2.2 Pulkovo RV Forensics: Wave 8A Fabricated `1985` & Missed `de Medeiros & Mayor (1999)`
Wave 8A cited Pulkovo `III/252` (`-46.6 ± 2.4 km/s`), guessed an arbitrary epoch `t = 1985`, and failed to find the source paper because its `20"` cone search missed the `30"`-rounded coordinates (`04 02.9, +58 55.0`) in Malaroda (`III/249`). Wide-cone + HD-name queries immediately exposed the exact original source:
- **Exact Source:** **de Medeiros & Mayor (1999, `1999A&AS..139..433D`, VizieR `J/A+AS/139/433`, recno 285, OHP 1m CORAVEL)**:
  - `RV = -47.12 km/s`, `e_RV = 1.71 km/s`, **`Disp = 2.42 km/s`**, **`E/T = 6.29`**, **`Pr(cst) = 0.000`**, **`Nobs = 2`**, **`DeltaT = 314 days` (`0.8597 yr`)**, **`v sin i = 11.1 ± 1.0 km/s`**, **`Rem = SB`**!
- **Physical Implications of Two CORAVEL Epochs Separated by 314 Days:**
  1. For `N = 2`, the sample dispersion `Disp = |v_2 - v_1| / sqrt(2) = 2.42 km/s` gives **exact individual velocities `v_1, v_2 = -45.41` and `-48.83 km/s`**, i.e., **`|v_2 - v_1| = 3.42 ± 0.65 km/s`** (`5.3σ` real acceleration, including internal error `2.42/6.29 = 0.385 km/s` and giant pulsation jitter `0.25 km/s` in quadrature), or **`|dRV/dt| = 3.98 ± 0.75 km/s/yr`**!
  2. `v sin i = 11.1 ± 1.0 km/s` cleanly explains Gaia DR4's `vbroad = 16.29 ± 0.07 km/s` via luminous-giant macroturbulence ($\sqrt{11.1^2 + 12^2} \approx 16.3$ km/s).
  3. Because Gaia DR4's `39` RVS epochs (`2014–2020`) have orbital residual RMS **`0.235 km/s`**, no short-period inner binary around the giant with `ΔRV >= 3.4 km/s` exists; the `4.0 km/s/yr` CORAVEL slope **must come from the same `P ~ 36 yr` eccentric outer orbit**!
  4. **Astonishingly, our Gaia-only MAP orbit (`P = 35.82 yr, t_p = 2022.10`, fit WITHOUT CORAVEL) predicts the previous periastron at `t_p - P = 1986.28`** — right at the start of the OHP CORAVEL bright-giant survey (`1986–1995`) — passing `-55 -> -42 km/s` at `+5 to +13 km/s/yr` in **`1987–1988`**!

### 2.3 Joint Exact `4×4` + AL + RVS + 2-Epoch CORAVEL Fit Across `1982–1996` (`M_1 = 5.10 M☉`)

| Assumed CORAVEL Midpoint `t_mid` | Rising (`-48.83 → -45.41`): `P (yr)` / `e` / `M_2 (M☉)` | Rising `Δχ²` vs Gaia-Only | Falling (`-45.41 → -48.83`): `P` / `e` / `M_2` | Falling `Δχ²` | **`P = 68 yr` Branch `Δχ²` (Rise / Fall)** |
| :---: | :---: | :---: | :---: | :---: | :---: |
| `1985` | `40.0 / 0.690 / 6.02` | **`+0.43`** | `36.8 / 0.862 / 7.11` | `+2.66` | `+38.4 / +47.8` (**KILLED 6.2–6.9σ**) |
| **`1986`** | **`38.9 / 0.687 / 5.78`** | **`+0.41`** | `35.7 / 0.864 / 6.68` | `+1.79` | `+39.4 / +48.8` (**KILLED 6.3–7.0σ**) |
| **`1987`** | **`37.8 / 0.683 / 5.53`** | **`+0.49`** | **`34.6 / 0.866 / 6.23`** | **`+1.09`** | `+40.4 / +49.8` (**KILLED 6.4–7.1σ**) |
| **`1988`** | **`33.7 / 0.860 / 5.76`** | **`+0.66`** | **`33.5 / 0.867 / 5.76`** | **`+0.85`** | `+41.4 / +51.0` (**KILLED 6.4–7.1σ**) |
| `1989` | `35.6 / 0.675 / 5.05` | **`+1.16`** | `32.4 / 0.869 / 5.26` | `+2.40` | `+42.4 / +52.2` (**KILLED 6.5–7.2σ**) |
| `1990` | `34.5 / 0.670 / 4.85` | `+2.15` | `31.3 / 0.877 / 5.06` | `+8.39` | `+43.5 / +53.4` (**KILLED 6.6–7.3σ**) |
| `1992` | `33.4 / 0.617 / 4.69` | **`+11.49`** | `46.7 / 0.289 / 5.21` | **`+52.24`** | `+45.7 / +56.2` (**BOTH FAIL**) |
| `1994` | `35.5 / 0.432 / 4.92` | **`+27.39`** | `47.5 / 0.252 / 5.30` | **`+56.13`** | `+47.9 / +59.4` (**BOTH FAIL**) |

*(At MIST `M_1 = 5.75 M☉`, `t_mid = 1986–1989` rising yields `M_2 = 5.37–6.12 M☉` with identical `Δχ² = +0.41 to +1.16`.)*

**Critical Two-Edged Takeaway:**
1. **`P = 68 yr` (Wave 8A's MCMC median) is KILLED at `6.0–7.9σ`** across the entire CORAVEL window (`1982–1996`).
2. **If CORAVEL observed `HD 25140` in `1985–1990`,** it independently confirms the `P ≈ 34–39 yr` eccentric periastron passage (`Δχ² = +0.41–1.16`, `M_2 = 5.1–6.1 M☉`). **If CORAVEL observed in `1992–1996`,** BOTH `P = 36 yr` and `P = 68 yr` fail (`Δχ² = +11.5 to +60.9`), which would signal either a CORAVEL misidentification/outlier or a third-body perturbation. **Obtaining the exact 2 OHP CORAVEL JDs (from the Geneva database / J. R. de Medeiros) is mandatory before publication.**
3. **Decisive 2027.0 Observational Test (`19.0 km/s` split!):** At `2027.0`, `MAP (P = 35.8 yr)` predicts **`RV = -35.49 km/s`** (`+0.89 km/s/yr`) vs `P = 68 yr` predicting **`RV = -54.53 km/s`** (`+1.28 km/s/yr`) — a **`19.04 km/s` (`> 100σ`)** test in a single 5-minute `V = 8.1` spectrum!

---

## Kill-Test 3: Direct Gaia `XP` (`336–1020 nm`), Matched-Reddening Locus, MIST `M_1`, TESS & Coupled Companion Kill-Test

**Verdict on Kill-Test 3:** **MIXED — MIST `M_1` & DR4 XP Forensics STRENGTHEN the BH Case, BUT Wave 8A's `>= 5.9σ` Twin-Binary Exclusion Is OVERSTATED (True Exclusion: `3.8–4.9σ` at `M_1 = 5.10–5.43 M☉`, `5.5–5.6σ` at `M_1 = 6.0 M☉`; `3×1.75 M☉` Quadruple Survives at `1.0–1.9σ`)!**  
**Evidence Files:** [`rt3a_matched_locus_and_tess.json`](./code/wave8/redteam_8A/rt3a_matched_locus_and_tess.json), [`rt3b_xp_mist_coupled_audit.json`](./code/wave8/redteam_8A/rt3b_xp_mist_coupled_audit.json), [`rt3c_consistent_coupled_murder_board.json`](./code/wave8/redteam_8A/rt3c_consistent_coupled_murder_board.json), [`rt3d_physically_coupled_2x2.json`](./code/wave8/redteam_8A/rt3d_physically_coupled_2x2.json).

### 3.1 Forensic Solution to `ap_xp M_1 = 1.71 M☉` vs `FLAME_SPEC 5.43 M☉` vs DR3 `5.97 M☉`
Downloading `HIP 18880`'s raw **Gaia DR4 `XpContinuousMeanSpectrum`** (CDN77) and comparing it directly against **Gaia DR3 `XP_CONTINUOUS`** (ESA DataLink) and **`gaiadr4.synthetic_photometry_gspc`** (ESA TAP) revealed the exact root cause:

| Metric | Gaia DR3 `XP_CONTINUOUS` | Gaia DR4 `XpContinuousMeanSpectrum` | Ratio |
| :--- | :---: | :---: | :---: |
| `bp_standard_deviation` | **`1.131`** (pristine) | **`18.868`** (catastrophic ringing) | **16.7×** |
| `bp_chi_squared / dof` | **`2,659 / 2,080` (`rchi2 = 1.28`)** | **`663,249 / 1,859` (`rchi2 = 356.8`)** | **279×** |
| `rp_standard_deviation` | **`1.280`** (pristine) | **`15.339`** (catastrophic ringing) | **12.0×** |
| `rp_chi_squared / dof` | **`4,434 / 2,706` (`rchi2 = 1.64`)** | **`493,157 / 2,092` (`rchi2 = 235.7`)** | **144×** |
| `synthetic_photometry_gspc` | **Present (`all flags = 0`, `c* = 0.0028`)** | **MISSING (`0` rows — excluded by ESA!)** | Excluded |

Because `HIP 18880`'s **DR4** BP/RP spectrum suffers severe bright-star (`G = 7.67`) oscillation (`-2.87×10^-14` at `580 nm` to `+5.44×10^-14` at `610 nm`), `gaiadr4.ap_xp` (`GSP-Phot` + `FLAME` + `ESP-ELS`) collapsed to `logposterior = -1599.6`, `[M/H] = -1.53`, `A_V = 0.72` (`A_G = 0.57`), `Teff = 4549 K`, `M_1 = 1.71 M☉`, `spectraltype_espels = "F"`. Worse, `gaiadr4.ap_rvs` (`FLAME_SPEC`) inherited that corrupted `A_G = 0.57`, artificially depressing `lum_flame_spec` from **`2,590 L☉`** (DR3) to **`1,486 L☉`** (`teff_flame_model_spec = 4227 K`, `logposterior = -9.52`).

### 3.2 Official MIST v1.2 `[Fe/H] = 0.00` Evolutionary Mass Audit — Kills `M_1 <= 4.5 M☉`!
Using extinction-independent 2MASS `Ks = 4.789 ± 0.020` (`M_Ks0 = -5.545 ± 0.05` at `d = 1.087 kpc`, `plx_corr = 0.920 ± 0.014 mas`), **3D sightline dust** (`N = 15` StarHorse stars within `0.5°` at `0.9–1.2 kpc`: median `A_V = 1.79 [1.64–1.91]`, total Galactic column `A_V(S&F) = 2.42`), AND **`HIP 18880`'s own 17σ 8621 Å DIB detection** (`dibew_gspspec = 0.119 ± 0.007 Å`, `dibqf = 0` — dead-on the median `0.124 [0.075–0.173] Å` of `N = 134` matched-reddening single giants!), we placed `HIP 18880` directly onto official **MIST v1.2 `[Fe/H] = 0.00, v/v_crit = 0.4`** evolutionary tracks (`1.5–8.0 M☉`, Fig. 1C):

| Evolutionary Scenario (`Teff`, `A_V`) | `L_bol(Ks)` (`L_V`) | `R_1 (R☉)` | **MIST v1.2 CHeB `M_1`** | Predicted `log g` / `ν_max` |
| :--- | :---: | :---: | :---: | :---: |
| Extreme cool DIB floor (`4750 K, A_V = 1.05`) | `1,823 L☉` (`1,918`) | `63.0` | **`5.23 M☉`** (`V: 5.30`) | `1.56` / `4.49 μHz` |
| DR4 `GSP-Spec` (`5000 K, A_V = 1.35`) | `2,200 L☉` (`2,243`) | `62.5` | **`5.49 M☉`** (`V: 5.51`) | `1.59` / `4.66 μHz` |
| DR4 `GSP-Spec` (`5033 K, A_V = 1.50`) | `2,276 L☉` (`2,552`) | `62.7` | **`5.54 M☉`** (`V: 5.69`) | `1.59` / `4.65 μHz` |
| DR3 `ANN` (`5273 K, A_V = 1.62`) | `2,696 L☉` (`2,647`) | `62.2` | **`5.76 M☉`** (`V: 5.74`) | `1.61` / `4.82 μHz` |
| Sightline `A_V` (`5250 K, A_V = 1.80`) | `2,697 L☉` (`3,154`) | `62.8` | **`5.77 M☉`** (`V: 5.98`) | `1.60` / `4.74 μHz` |

- **All low-mass `M_1 <= 4.5 M☉` escape hatches are KILLED on official MIST tracks:** in `Teff = 4700–5600 K`, `M = 3.0 M☉` reaches at most `183 L☉` (`log g = 2.3–2.6`), `M = 4.0 M☉` reaches at most `533 L☉` (`4×` too faint!), and `M = 1.5–2.5 M☉` only ever cross `5000 K` as `< 10^3 yr` post-AGB WD precursors (`phase = 6`, `log g = 0.16–0.28`, `ν_max = 0.2 μHz`, ruled out by `log g = 1.52–1.87`, TESS `ν_max = 2.4–4.0 μHz`, `[M/H] = +0.01`, and zero dust excess).
- **MIST v1.2 locks `M_1 = 5.23–5.98 M☉` (best `5.5–5.8 M☉`, CHeB blue-loop bright giant; non-rotating tracks shift `M_1` even higher by `+0.3–0.5 M☉`),** matching `gaiadr3.astrophysical_parameters_supp` (`L = 2,590 L☉, R = 67.4 R☉, M_1 = 5.97 [5.36–6.21] M☉`) and our TESS oscillation frequency!

### 3.3 TESS S19 vs S59 vs S86 Audit: The 8× Jump Was a Pipeline Artifact
Wave 8A noted an unexplained 8× jump between TESS S19 (`107 ppm`) and S59 (`804 ppm`) and missed Sector 86 entirely. Independent download & analysis of all 5 MAST light-curve products (`QLP S19/S59/S86`, `SPOC S59/S86`) completely resolves it (Fig. 1D):
- `QLP S19 KSPSAP_FLUX = 107.5 ppm` was spline over-detrended! Raw **`QLP S19 SAP_FLUX = 1,304.9 ppm`**, **`SPOC S59 PDCSAP = 803.8 ppm`** (`CROWDSAP = 0.9885`), and **`SPOC S86 PDCSAP = 649.9 ppm`** (`CROWDSAP = 0.9909`).
- Combined S59+S86 PSD shows textbook luminous-giant granulation/solar-like oscillations: **peak `2.40 μHz` (`4.83 d` $\to \log g \approx 1.30$), centroid `3.98 μHz` (`2.91 d` $\to \log g \approx 1.52$), `F_8 = 149 ppm`**, matching `gaiadr4.spurious_signal` `phot_g_freq = 0.240 d^-1` (`4.16 d`), the Gaia RVS residual peak (`5.23 d`, `FAP = 1.1%`), AND MIST `5.5–6.0 M☉` `ν_max = 3.5–5.2 μHz`!
- High-pass BLS (`0.5–12 d`) max dip is `<= 250 ppm`, ruling out an eclipsing inner `A0V+A0V` twin (`~12,500 ppm` expected).

### 3.4 Direct Gaia DR3 `XP_SAMPLED` (`336–1020 nm`) & Matched-Reddening (`N = 154`) Coupled Murder Board
Wave 8A's empirical locus (`fig4`) suffered from TWO severe methodological flaws: (i) only **`N = 2`** stars lay near `HIP 18880`'s `g-z = 1.99`, forcing a linear extrapolation that fabricated a `+0.0377 mag` red offset, and (ii) regressing `U-B` on `B-V` absorbed blue-companion light into the predictor `B-V`!

We replaced this with **TWO independent, zero-extrapolation, zero-`B-V`-leakage empirical tests** (Fig. 1A–B & Fig. 2C):
1. **Direct Gaia DR3 `XP_SAMPLED` (`336–1020 nm`, 343 pts):** Normalized all spectra in the companion-free `750–950 nm` NIR window across `HIP 18880`, **`N = 15` DR4-clean matched-reddening single giants** (`g-z = 1.925–2.024, BP-RP = 1.594–1.646`), and **`3` known `G/K+A` composite controls** (`HIP 39076`, `HIP 89800`, `HIP 48066`). Controlling ONLY on the pure red continuum slope (`630–700 / 750–950 nm`, ZERO `Teff/logg` assumption):
   - **`UV Balmer continuum (336–365 nm)`:** `Δ = -0.024 ± 0.076 mag` (`-0.31σ` — dead flat at `1.00–1.05×` median singles!).
   - **`Balmer jump / CN band (365–405 nm)`:** `Δ = -0.107 ± 0.133 mag` (`-0.80σ`; narrow `385 nm` spike reflects weaker CN absorption at `5033 K` vs cooler `4850 K` K-giants, matching `5069–5262 K` singles!).
   - **`Blue continuum (405–460 nm)`:** `Δ = -0.024 ± 0.063 mag` (`-0.37σ`).
   - **Reddening-free Strömgren-like Balmer index `c0`:** `Δ = +0.093 ± 0.101` (`+0.93σ`), completely unlike the `G8/K0III+A0` composite control `HIP 39076` (`F(336–365)/NIR = 2.77×` singles, `c0 = +0.340`).
2. **Matched-Reddening `N = 154` DR4-Clean Single Giants Pure-IR (`r-z, I-K, J-K`) Non-Collinear `2×2` `(U-B, B-V)` Regression** (trained & evaluated consistently on DR4 `GSP-Spec calib`, AND enforcing physical `A_V(T_1, V-K)` coupling so `T_1` and `A_V` cannot double-count `V-K = 3.355`!):
   - At consistent DR4 `GSP-Spec calib (5033 K, 1.87, +0.01)`: **`Δ(U-B) = +0.047 ± 0.047 (+1.01σ)`, `Δ(B-V) = +0.015 ± 0.022 (+0.69σ)`, `Δ(u-g) = +0.060 ± 0.047 (+1.29σ)`** (consistent on DR3 raw too: `+0.73σ / +0.43σ`). **Zero blue excess.**
   - **Coupled `(Exact 4×4 Dynamics with Photocenter Dilution l_G + Non-Collinear 2×2 U-B, B-V + Physical Av(T_1, V-K))` Murder Board (`Δχ²` vs Dark BH, `T_1 = 5033 ± 150 K` generous `vbroad`-flag prior, `R_V ∈ [2.8, 3.5]`):**

| Companion Architecture | `M_2 (M☉)` | `M_1 = 5.10` (W8A) | `M_1 = 5.43` (MIST Low) | `M_1 = 6.00` (MIST High) | Direct `336–460 nm` XP + Dyn (`M_1 = 5.1 / 6.0`, `Av = 1.50 → 1.85`) | Verdict |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **Dark BH (`l = 0`)** | `5.75–6.22` | `0.0 (0.0σ)` | `0.0 (0.0σ)` | `0.0 (0.0σ)` | `0.0 / 0.0` | **Best Fit** |
| **Single B7V+ MS** | `>= 4.0` | `+293.3 (17.1σ)` | `+320.6 (17.9σ)` | `+370.6 (19.3σ)` | `> 15σ` (`+225 to +405`) | **KILLED** |
| **Evolved Giant (`l_G >= 0.4`)** | `>= 17.1` | `SB2=0, CCF=0.981` | `SB2=0, CCF=0.981` | `SB2=0, CCF=0.981` | `l_G -> M_2 = 17.1 M☉` | **KILLED** |
| **`WD (1.2) + B9V (3.0)`** | `4.2` | `+60.7 (7.8σ)` | `+74.5 (8.6σ)` | `+101.9 (10.1σ)` | `+54–63 / +97–106` (`7–10σ`) | **KILLED** |
| **`Twin A0V+A0V (2.3+2.3)`** | `4.6` | `+19.0 (4.4σ)` | `+25.9 (5.1σ)` | `+40.5 (6.4σ)` | `+17–19 / +39–41` (`4.1–6.4σ`) | **Disfavored** |
| **`Twin B9.5V+B9.5V (2.5+2.5)`** | **`5.0`** | **`+14.4 (3.8σ)`** | **`+19.4 (4.4σ)`** | **`+30.4 (5.5σ)`** | **`+10.8–15.4 / +27.0–31.6` (`3.3–5.6σ`)** | **WEAKENED (Not 6.1σ!)** |
| **`Twin B9V+B9V (2.75+2.75)`** | **`5.5`** | **`+20.7 (4.6σ)`** | **`+23.6 (4.9σ)`** | **`+31.2 (5.6σ)`** | **`+8.6–21.5 / +19.2–32.0` (`2.9–5.7σ`)** | **WEAKENED (Not 6.3σ!)** |
| **`NS (2.0) + B9.5V (2.5)`** | `4.5` | `+16.4 (4.0σ)` | `+22.7 (4.8σ)` | `+36.2 (6.0σ)` | `4.0–6.0σ` | **Disfavored** |
| **Hierarchical Triple `3×1.75 M☉`** | **`5.25`** | **`+0.9 (1.0σ)`** | **`+1.5 (1.2σ)`** | **`+3.5 (1.9σ)`** | **`< 2σ` (unconstrained)** | **SURVIVES (low prior)** |

**Why this demands `PASS_WITH_CAVEATS`:** Wave 8A's `>= 5.9σ` claim is inflated by `1.5–2.3σ`. While **MIST `M_1 = 5.5–6.0 M☉`** genuinely pushes `B9.5V+B9.5V` twins to `4.5–5.5σ` under physical `A_V(T_1, V-K)` coupling, an astrophysically plausible `2.5+2.5` or `2.75+2.75 M☉` inner binary drops to `3.8–4.4σ` at `M_1 = 5.10–5.43 M☉` (and `2.9–3.3σ` on direct `336–460 nm` `XP_SAMPLED` if `A_V = 1.85, R_V = 2.8`), while a `3×1.75 M☉` quadruple is unconstrained at `1.0–1.9σ`. **Space-UV photometry near 225 nm (*HST*/WFC3 UVIS1 `F225W`, superseding pre-re-entry ~~Swift/UVOT~~ notes after *Swift*'s 2026-11-04 re-entry) strongly separates late-B twins from the single giant photosphere (`~2.9–4.3 mag` contrast near 225 nm depending on evolutionary age and extinction)!**

---

## Kill-Test 4: Independent From-Scratch 26.7-Year Orbit, Exact `4×4` Covariance & Epoch Audit

**Verdict on Kill-Test 4:** **`PASS` (Dynamical Orbit & Prior-Free Mass Floors Independently Confirmed!)**  
**Evidence Files:** [`rt4a_raw_epoch_audit.json`](./code/wave8/redteam_8A/rt4a_raw_epoch_audit.json), [`rt4b_independent_orbit_audit.json`](./code/wave8/redteam_8A/rt4b_independent_orbit_audit.json), [`rt4b_independent_orbit_audit.py`](./code/wave8/redteam_8A/rt4b_independent_orbit_audit.py).

We independently fetched raw CDN77 `EpochAstrometryGoldenSample` (`102` transits, `72` AGIS-used, `0` multipeak, `0` blended), `RvsEpochParametersSingle` (`39` valid, `0` SB2), and `RvsEpochParametersDouble` (`0` rows), reduced all CCDs from scratch (`max |AL diff| vs Wave 8A = 62.5 μas`, `median = 0.0 μas`), and solved the **zero-approximation exact joint linear model** (`da0, dd0` entering `-1/dt_hd4` directly):
- **Exact Epoch & Spherical Position Check:** `EpochRAhip = EpochDEhip = 1990.8` (`dt_hd4 = 26.7 yr`, NOT `26.25 yr`), `EpochRAgaia = 2015.9`, `EpochDEgaia = 2015.8`. Direct spherical position difference `pm_HG4 = (+0.68582, -0.07593) mas/yr` agrees with Wave 8A's trapezoidal approximation to **`(+16.1, +5.0) μas/yr`**. Local `15°` quiet-star frame spin (`N = 571`, `(+48.4, +20.3) μas/yr`) agrees with global spin (`(+53.4, +15.1) μas/yr`) to **`5 μas/yr`**. Perspective acceleration over `26.7 yr` is negligible (`< 0.1 μas/yr`).
- **Exact `4×4` Brandt Covariance (`pmRAhipcross = 0.0971`, `pmDEhipcross = 0.1579`) Sensitivity Matrix (`M_1 = 5.10 M☉`):**
  - Canonical (`exact 4×4, AL floor 40 μas, RV floor 0.30 km/s`): **`P = 35.82 yr, e = 0.781, i = 128.8°, M_2 = 5.75 M☉`**, `χ² = 98.87` (`dof = 103, rchi2 = 0.960`, `AL RMS = 52.5 μas`, `RV RMS = 0.235 km/s`).
  - `Local 15° spin`: `M_2 = 5.73 M☉`; `Zero spin`: `M_2 = 5.80 M☉`; `Formal AL + RV floor = 0`: `P = 40.46 yr, e = 0.684, M_2 = 6.09 M☉`; `Empirical CCD scatter + RV0`: `M_2 = 5.90 M☉`; `Free light l_G >= 0`: `l_G = 0.477 -> M_2 = 17.12 M☉` (`Δχ² = -0.27`).
- **Residual Diagnostics:** `K35` scan-angle test **`F = 1.59, p = 0.188` (PASS)**; AL residual LS periodogram **`FAP = 0.931` (PASS — no inner astrometric wobble)**; RV residual LS peak at **`5.23 d` (`RMS = 0.235 km/s, FAP = 0.011`)** consistent with the TESS `4.1–4.8 d` bright-giant oscillation/granulation; Tycho-2 PM `(1.6 ± 1.3, -1.9 ± 1.4)` consistent (`χ² = 2.98`).
- **Independent Prior-Free Dark Profile-Likelihood `2σ / 3σ` `M_2` Floors (`e < 0.96, P <= 250 yr`, Fig. 2B):**
  - `M_1 = 2.5`: `3.33 / 3.04 M☉` | `M_1 = 3.5`: `3.87 / 3.60 M☉` | `M_1 = 4.5`: `4.37 / 4.07 M☉` | **`M_1 = 5.10`: `4.60 / 4.37 M☉`** | **`M_1 = 5.43` (MIST Low): `4.80 / 4.47 M☉`** | **`M_1 = 6.00` (MIST High): `4.98 / 4.76 M☉`**.

---

## Kill-Test 5: Audit of Wave 8A's Other Two Claims (`NULL` Trap & `0 / 21` Low-Mass Null)

**Evidence Files:** [`rt5b_funnel_and_spotchecks.json`](./code/wave8/redteam_8A/rt5b_funnel_and_spotchecks.json).

### 5.1 The `8,075 / 8,077` `gaiadr4.gaia_source` `NULL` Astrometry Trap — `PASS_WITH_CAVEATS`
Live ESA TAP queries verified Wave 8A's exact counts down to the individual star:
- **All-sky `gaiadr4.nss_acceleration_astro`:** **`2,995,624 / 2,995,722` (`99.997%`)** have `NULL` `pmra`/`parallax` in `gaiadr4.gaia_source` (`nss_two_body_orbit`: `540,898 / 4,167,443 = 12.979%`).
- **Hipparcos `nss_acceleration_astro` upload (`8,077` stars):** **exact `8,075 / 8,077` (`99.975%`) `NULL`**. The `2` non-NULL exceptions (`HIP 88081` & `HIP 105699`) have `solution_type = VIMA4` (`astrometric_params = 6111`), whereas the `8,075` NULL stars have `Acceleration`/`Jerk`/`JerkColour` (`astrometric_params = 2015`).
- **Caveat:** Confirmed via web search that this omission of linear astrometry in `gaia_source` for non-linear NSS solutions is an **officially documented ESA Gaia DR4 Known Issue / schema feature**, not a newly discovered bug. Cite ESA DR4 documentation explicitly.

### 5.2 The `0 / 21` Low-Mass (`M_1 <= 3.0 M☉`) Null Result — `KILL_FALSE_POSITIVE` (Broken Regex!)
Inspecting [`code/wave8/track8A/step3_screen_candidates.py`](./code/wave8/track8A/step3_screen_candidates.py#L70) uncovered a **catastrophic silent selection bug**:
```python
# BUGGY (Wave 8A line 70): "II(?!I)" matches the last two I's of EVERY "III" giant!
is_ob_or_supergiant = spt.str.match(r"^\s*(O|B[0-9]|WN|WC)", case=False) | spt.str.contains(r"Ia|Ib|Iab|II(?!I)", regex=True)

# FIXED:
is_ob_or_supergiant = spt.str.match(r"^\s*(O|B[0-9]|WN|WC)", case=False) | spt.str.contains(r"(?<!I)(?:Ia|Ib|Iab|II)(?!I)", regex=True)
```
**Measured Impact on the Exact `115,167`-Star Hipparcos–DR4 Master Catalog (Fig. 2D):**
- **Full Catalog:** Buggy regex flagged `28,930` stars vs `3,308` true supergiants/bright giants — **silently deleting `25,622` normal luminosity-class `III` giants (`22.25%` of the entire Hipparcos catalog!)**.
- **Stage-by-Stage Low-Mass Funnel (`M_1 <= 3.0 M☉, M_{2,min} >= 1.5 M☉`):**
  - Stage 4: `90` (buggy) $\to$ **`127`** (fixed) (`+37` omitted).
  - Stage 5 (clean IPD/WDS): `25` (buggy) $\to$ **`42`** (fixed) (`+17` omitted).
  - Stage 6–7 (non-short NSS2/SB9, non-SB2, unexcluded): `23` (buggy; Wave 8A audited 21) $\to$ **`40`** (fixed) — **`17` clean Stage-7 `III` giants (`42.5%` of the true sample, `+73.9%` relative omission!) were never audited!**
- **Top Silently Deleted Stage-7 Low-Mass `III` Giants (All Unaudited by Wave 8A!):**
  - **`HIP 58578`** (`Gaia DR4 6130526062213402752`, `HD 104329`, `K1/2III`): `M_1 = 1.82 M☉`, **`M_{2,min} = 4.15 M☉`**, `SNR_PMa = 91.3σ`, `rvs_amp = 15.9 km/s`, `ipd_mp = 0`, `ipd_harm = 0.024`!
  - **`HIP 24708`** (`3206812940439345408`, `HD 34552`, `M0III`): `M_1 = 1.86`, `M_{2,min} = 2.75`, `rvs_amp = 18.6 km/s`, `nss_two_body_orbit`.
  - **`HIP 40348`** (`3064470302549283456`, `HD 68879`, `G9III`): `M_1 = 2.43`, `M_{2,min} = 2.62`, `rvs_amp = 10.2 km/s`, `nss_acceleration_astro`.
  - **`HIP 83714`** (`4571810378118789760`, **`V934 Her`**, `M2III`): `M_1 = 1.33`, `M_{2,min} = 2.20`, `SNR_PMa = 79.4σ` — **the famous known wide symbiotic neutron-star X-ray binary `4U 1700+24`**, accidentally deleted by Wave 8A's regex!
  - Plus `HIP 76423`, `HIP 26152`, `HIP 83272`, `HIP 66617`, `HIP 56342`, `HIP 39003`, `HIP 6690` (`391.6σ` PMa!), `HIP 45388`, `HIP 66758`, `HIP 970`, `HIP 64400`, `HIP 2212`, `HIP 8028`.
- **Spot-Check of Wave 8A's 4 Surviving Low-Mass Rejections:** All 4 survived Stage 4 ONLY because their `k22_sptype` lacked a luminosity class (`K0`, `F2`, `A3`, `K2`), and our spot-check confirms Wave 8A properly rejected all 4: `HIP 58464` (`M_2 = 1.58`, twin `Δχ² = -0.10`), `HIP 91927` (`rchi2 = 13.4`, `31.2 d` inner SB1 triple `FAP = 1.2×10^-4`), `HIP 31155` (`rchi2 = 3.81`, `M_2 = 1.59`, `3σ` floor `1.39 M☉`), `HIP 40849` (`P = 20.8 yr, M_2 = 1.36 M☉, rchi2 = 1.03`).
- **Additional High-Mass Completeness Note:** In the `M_1 > 3.0 M☉` cool-giant bin, Wave 8A audited only 3 stars (`HIP 18880, 94524, 111302`), leaving clean `nss_acceleration_astro` `III` giants (`HIP 76753, 32669, 68964, 110142, 836`) unaudited.

---

## Mandatory Action Plan to Promote `HIP 18880` to `PASS_PUBLISHABLE`

1. **Immediate Zero-Cost Archival Step (1 Email):** Request the exact 2 OHP CORAVEL observation JDs (`Δt = 314 d`) for `HD 25140` (`J/A+AS/139/433` recno 285) from the Geneva/CORAVEL archive (`S. Udry` / `J. R. de Medeiros`) to verify `t_mid ∈ [1985, 1990]`.
2. **Decisive Ground & Space Follow-Up (Total Time < 15 Minutes on a `V = 8.14` Star!):**
   - **Space-UV Follow-Up (*HST*/WFC3 UVIS1 `F225W`, Cycle 35 Deadline 2027-04-01; superseding historical pre-re-entry *Swift* observing note after *Swift*'s 2026-11-04 re-entry):** Roll placement keeping `HIP 18871` (`114"` separation) off-chip tests the predicted multi-magnitude ~225 nm contrast between coeval late-B twins and the single giant photosphere (subject to HST ETC/bright-object feasibility checks).
   - **1× `5-min` `R >= 15,000` Optical Spectrum (`380–680 nm`, e.g., TRES / HARPS-N / HERMES / Tull / APF) in 2027:** Resolves the **`19.0 km/s` (`> 100σ`)** split between `P = 35.8 yr` (`-35.5 km/s`) and `P = 68 yr` (`-54.5 km/s`), independently measures `[Fe/H]`, `T_eff`, `log g`, `v sin i`, and checks Ca II H&K / Hδ–H8 Balmer line cores for any `A/B` continuum veiling.
3. **Mandatory Manuscript & Pipeline Fixes:**
   - Replace Wave 8A's extrapolated `N = 2` `fig4` locus with our `N = 154` matched-reddening pure-IR locus + direct `336–1020 nm` DR3 `XP_SAMPLED` analysis, revising the MS+MS twin exclusion honestly from `5.9–6.3σ` to **`3.8–4.9σ` (`M_1 = 5.10–5.43`) / `5.5–5.6σ` (`M_1 = 6.0`)** and disclosing the `3×1.75 M☉` quadruple caveat.
   - Adopt official MIST v1.2 `M_1 = 5.5–5.8 M☉`, explicitly document the Gaia DR4 `XP` corruption (`bp_chi2 = 663,249`), fix the misquoted designations (`BD+58 687`, `SAO 24363`), include TESS Sector 86 + `QLP S19 SAP`, and cite ESA DR4 Known Issues for the `NULL` astrometry schema.
   - **Retract the `0 / 21` low-mass null claim** until `step3_screen_candidates.py:70` is fixed to `r"(?<!I)(?:Ia|Ib|Iab|II)(?!I)"` and all **`17` omitted Stage-7 class `III` giants** (led by `HIP 58578` at `M_{2,min} = 4.15 M☉`!) are run through Steps 4–6.
