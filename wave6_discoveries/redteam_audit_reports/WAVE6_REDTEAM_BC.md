# Wave 6 Independent Hostile Red-Team Murder-Board Report — Tracks 6B & 6C-v2

**Audit Role:** Independent Hostile Red-Team Murder-Board Referee  
**Audit Date (UTC):** `2026-12-19`  
**Scope:** Pre-release adversarial verification of [wave6_trackB.md](./research/wave6_trackB.md) (`code/wave6/trackB/`) and [wave6_trackC.md](./research/wave6_trackC.md) (`code/wave6/trackC/`) prior to ANY public Skydex, Zenodo, or telescope outreach release.  
**Audit Integrity:** Strictly read-only audit (zero modifications to `code/wave6/trackB/` or `code/wave6/trackC/`; zero external posts/emails; `$0.00` paid API spend; 100% lossless `int64` Gaia DR4 `source_id` preservation).

---

## Executive Summary — Murder-Board Verdict Scorecard

An independent, from-scratch adversarial audit — encompassing live novelty checks across Skydex `llms.txt`, 300 GitHub `macrogrants/skydex` PRs + 30 recent DR4 PR raw diffs + 45 main-branch files + `OURANOS v8.1` (`catalog.csv`, 1,702 IDs), live Zenodo REST API, live arXiv API, live GAMS DR4 TAP (`tap.gams-triage.org`), live SIMBAD CfA Harvard TAP, and live VizieR CfA Harvard (`60"` Gaia DR3 neighbors + multi-wavelength X-ray/radio/UV/optical/IR), combined with independent from-scratch orbit, period-profile, 2D unequal-mass photocenter dilution, Mardling-Aarseth stability, and TESS centroid/`SAP_BKG` forensics — yields the following binding pre-release rulings:

| Track / Claim | Gaia DR4 `source_id` (`int64`) | Aliases (TIC / 2MASS / Other) | Murder-Board Verdict | Headline Finding & Mandatory Pre-Submission Action |
| :--- | :--- | :--- | :---: | :--- |
| **Track 6B GOLD #2** | **`3158024448422975104`** | `TIC 374988349` / `2MASS J07024606+0956372` | **`PUBLISH_GOLD`** | **STRONGEST CLEAN SURVIVOR.** 100% novel; 3.0 full cycles (`P=685.97 d, e=0.664, AMRF=0.867, M2=1.135 M_sun`); single `24.5σ` glitch proved instrumental (`phase=0.616`, flat BP/RP, spotless ±1.8–4.2 hr neighbors); 2D MS+MS dilution impossible by `2.65–2.95×`; **`2027-02-18`** periastron independently verified! **Minor edits:** note pure-`Orbital` RV sign ambiguity (`ω↔ω+180°`), rescale `289σ` blackbody SED (`rchi2=14.3` → `76σ`), note `>=0.85 WD + <=0.37 M` loophole. |
| **Track 6B GOLD #1** | **`5760347057211910272`** | `TIC 62529283` / `2MASS J08494261-0549580` | **`PUBLISH_GOLD`** *(after 4 fixes)* | **GENUINE ASTROMETRIC SURVIVOR, 4 MANDATORY TEXT/MATH FIXES.** 100% novel; continuous period profile confirms `P=2696±70 d` (`rchi2=1.07`) with U-shaped global minimum `M2 >= 1.213 M_sun`; 2D MS+MS dilution impossible at LAMOST `[Fe/H]=-0.29` (`max fm=0.248` vs `0.326`). **MUST FIX:** (1) `flags=0` (efficiency `0.0425`), NOT `0xc2000000000000`; (2) replace bogus `step5b` grid `χ²=9233/16039` with true continuous profile `115/108`; (3) drop hyped *"1.0° RV phase-lock"* (`33` RVs give only `Δχ²=+3.20`, `1.8σ` over flat line!); (4) rescale blackbody SED `5.8σ` (`rchi2=4.74` → `2.7σ`). |
| **Track 6C Refutation A** | **`2325938753170457216`** | `TIC 77020410` / `TYC 7514-638-1` / `2MASS J23342895-3110598` | **`PUBLISH_REFUTATION`** | **IRONCLAD, PUBLICATION-GRADE DOUBLE-ECLIPSE TRIPLE SYZYGY.** 100% novel as eclipser **AND listed in live GAMS DR4 (`q_nss41=True, amrf=0.628, q_min=0.996`)!** Detrended TESS-SPOC centroids (`|Δc| <= 0.00020 px` → `<0.31"` localization!), `0` neighbors `<25"` brighter than `G=17.15`, exact `ω_1` convention verified (`90°` = companion in front, `O-C=-0.54 d = -0.25σ`), `P_BEB < 10^-6`. Ready to publish! |
| **Track 6C Refutation B** | **`3423557983998844288`** | `TIC 45373166` / `2MASS J06092498+2224067` | **`PUBLISH_REFUTATION`** *(after 1 physics fix)* | **IRONCLAD REFUTATION OF LIVE GAMS DR4 CANDIDATE (`q_nss41=True, amrf=0.606, q_min=0.944`).** Verified real symmetric flat-bottomed `-6.9%`, `4.9-hr` eclipse (zero `sap_bkg` jump); `0` stars within `47"` have enough flux (`>=6.9%`) even at 100% depth (`P_BEB < 10^-4`). **MUST FIX:** It IS in `rvs_two_body_orbit` (`ORBITAL_LIA_M1`, `ω_1=+83.44°`), which ALREADY breaks `ω↔ω+180°` and makes `90°` a **primary transit** (`R_2≈0.36 R_sun` M-dwarf in an inner binary at `b≈0.85, T14≈4.9 hr`), NOT a secondary occultation (unless `ω` is flipped). |
| **Track 6B SILVER #3** | **`5341903546248363264`** | `TIC 375829833` | **`PUBLISH_FOLLOWUP`** *(fix coords!)* | 100% novel, genuinely non-NSS (`0` main, `0` `_supp`, `0` GAMS). Honest `l_dyn=+0.104` (`2.03σ`) triple caveat holds. **CRITICAL FIX:** `wave6_trackB.md` lists WRONG coordinates `164.08462, -62.58315` (`8.5°` off!); TRUE DR4 coords are **`178.82438, -58.40467`**. |
| **Track 6C 2027–29 Ephemeris** | `33 → 32` targets (`208` windows) | [part2_untouched_2027_2029_ephemeris.csv](./code/wave6/trackC/part2_untouched_2027_2029_ephemeris.csv) | **`PUBLISH_FOLLOWUP`** *(drop 1 ID)* | All `33/33` `J2017.5` `next_window_btjd` & `90°/270°` Thiele-Innes math verified to `< 42 s`. **MUST REMOVE `6490750737462184064`** (already refuted in El-Badry+2026 `arXiv:2608.06453`, *"RVs inconsistent with orbit"*!) and disclose `10` remaining targets are in GAMS DR4 (untouched by prior Skydex SL audits). |
| **Track 6C Tier-A Ellipsoidal** | **`3356997707582630656`** | `TIC 307129037` / `ASASSN-V J063328.84+152544.3` | **`HOLD`** | **DO NOT PUBLISH AS BH/NS CANDIDATE WITHOUT BLUE SPECTRUM.** Track 6C's own `final_sed_fits.json` shows EVERY luminous Algol/triple model fits BETTER than dark compact (`Δχ² = -11.6` to `-15.3`!) + saturated PS1 bands `<13.5` used; stripped `0.7–0.8 M_sun` giant fits Roche lobe within `1σ` of `R1`; TESS `A2` varies by `+35%` across sectors despite no crowding + `s1` flips sign; `P_TESS` worsens RV `χ²` by `+20.3` (`4.5σ`); `vbroad` swings `72–244 km/s`; `16.4"` `eRASS1` X-ray source; **AND `wave6_trackC.md` has `1.9°` WRONG coords** (`96.47, +15.86` vs true **`98.370, +15.429`**)! |
| **Track 6B SILVER #4** | **`5835855674761586304`** | `TIC 83268868` | **`HOLD`** | **3 UNREPORTED ISSUES:** (1) IS in live GAMS DR4 (`gams_dr4.catalog_best`, `q_nss41=True`) despite Track 6B claiming `0 GAMS`; (2) has a conflicting `P=3.9945 d` `SB1` solution (`sig=26.8, chi2=5.29`, sparse-epoch alias) in main `nss_two_body_orbit`; (3) **`wave6_trackB.md` has `2.6°` WRONG coords** (`234.61, -55.73` vs true **`238.254, -57.446`**). Plus `13.36 d` (`FAP=2.3e-6`) Gaia photometry + `3.53"` bright neighbor. Hold for spectroscopy. |
| **Track 6C Detached G-Dwarf** | **`1583774486095457664`** | `TIC 147681622` / `2MASS J12371978+6325234` | **`KILL`** *(PRIOR DISCLOSURE)* | **FATAL PRIOR-DISCLOSURE KILL!** Already published by **Varun Mathur** on Zenodo **1–2 days earlier** across 3 records: **`DOI: 10.5281/zenodo.25330088`** (v1), **`10.5281/zenodo.25340676`** (`2026-12-17`), and **`10.5281/zenodo.25343313`** (`2026-12-18`: *"Research note: Gaia DR4 1583774486095457664 - a 1.3-solar-mass unseen companion, probably a massive white dwarf or neutron star"*). Independent refit dropping 1 `6.5σ` RV outlier also lowers `K1` to `95.61±1.22 km/s` (`M2_min=1.225–1.274 M_sun`), confirming Mathur's `K1=96.0–96.7 km/s`! **DO NOT CLAIM NOVELTY.** |

---

## 1. Step 1 — Independent Live Novelty & Prior-Disclosure Matrix (`2026-12-19 UTC`)

All 8 exact `int64` Gaia DR4 `source_id`s plus their TIC, 2MASS, Tycho-2, and ASAS-SN aliases were independently queried live against every local and external registry.

| Gaia DR4 `source_id` (`int64`) | Static FW (`known_compact_objects.csv` + `published_exclusions` + `outputs/publication/skydex`) | Live Skydex `llms.txt` (`518,421` chars) | Live GitHub `macrogrants/skydex` (`300` PRs up to `#2347` + `30` PR diffs + `45` repo files + `OURANOS v8.1` `1,702` IDs) | Live Zenodo REST API (exact IDs, aliases, & 50 recent DR4 records) | Live arXiv API (IDs & aliases) | Live GAMS DR4 TAP (`gams_dr4.catalog_best`) | Live SIMBAD CfA Harvard TAP (`10"` cone) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`5760347057211910272`** | `0` (cone `>2051"`) | `0` | `0` | `0` | `0` | `0` | `0` (`[]`) |
| **`3158024448422975104`** | `0` (cone `>667"`) | `0` | `0` | `0` | `0` | `0` | `0` (`[]`) |
| **`5341903546248363264`** | `0` (cone `>838"`) | `0` | `0` | `0` | `0` | `0` | `0` (`[]`) |
| **`5835855674761586304`** | `0` (cone `>1485"`) | `0` | `0` | `0` | `0` | **HIT (`q_nss41=True`, `amrf=NaN`)** | `0` (`[]`) |
| **`3356997707582630656`** | `0` (cone `>4993"`) | `0` | `0` | `0` | `0` | `0` | *503* (VSX=`ROT`) |
| **`1583774486095457664`** | `0` (cone `>1714"`) | `0` | `0` | **⛔ HIT: 3 DOIs (`25330088`, `25340676`, `25343313` — V. Mathur, Dec 17–18 2026!)** | `0` | `0` | `0` (`[]`) |
| **`2325938753170457216`** | `0` (cone `>2030"`) | `0` | `0` | `0` (incl. `TYC 7514-638-1`) | `0` | **HIT (`q_nss41=True, amrf=0.628, q_min=0.996`)** | `TYC 7514-638-1` (`SB*`, `1` ref) |
| **`3423557983998844288`** | `0` (cone `>1975"`) | `0` | `0` | `0` | `0` | **HIT (`q_nss41=True, amrf=0.606, q_min=0.944`)** | `0` (`[]`) |

**Three Critical Novelty & Registry Findings Missed by Tracks 6B/6C:**
1. **`1583774486095457664` Prior Disclosure (`KILL`):** Track 6C-v2 never checked the live Zenodo REST API. Varun Mathur published **three** Zenodo research notes on `Gaia DR4 1583774486095457664` ("G1583") on `2026-12-17` and `2026-12-18` (`DOI: 10.5281/zenodo.25330088`, `10.5281/zenodo.25340676`, and `10.5281/zenodo.25343313`), reporting its `305 pc` G-dwarf host, `4.95 d` circular orbit, `K1 = 96.0–96.7 km/s`, and `~1.3 M_sun` unseen massive WD/NS companion. Submitting it to Skydex as a discovery would duplicate prior published work.
2. **Live GAMS DR4 Hits on `5835855674761586304`, `2325938753170457216`, and `3423557983998844288`:**
   - Track 6B incorrectly reported `0 GAMS` for Silver #4 (`5835855674761586304`), which is present in `gams_dr4.catalog_best` with `q_nss41_orbit_cuts = True`.
   - Conversely, discovering that **BOTH** Track 6C eclipsing refutations (`2325938753170457216` with `amrf=0.628, q_min=0.996` and `3423557983998844288` with `amrf=0.606, q_min=0.944`) sit inside live GAMS DR4 (`q_nss41_orbit_cuts = True`) **amplifies the scientific value of both refutations**!
3. **Three Severe Coordinate Transcription Errors Across Both Dossiers:**
   - `5341903546248363264`: [wave6_trackB.md](./research/wave6_trackB.md#L67) prints `164.08462, -62.58315` (`8.5°` error!); true DR4 ICRS is **`178.82438, -58.40467`**.
   - `5835855674761586304`: [wave6_trackB.md](./research/wave6_trackB.md#L68) prints `234.61144, -55.72947` (`2.6°` error!); true DR4 ICRS is **`238.25438, -57.44603`**.
   - `3356997707582630656`: [wave6_trackC.md](./research/wave6_trackC.md#L98) prints `96.47306, +15.86266` (`1.9°` error!); true DR4 ICRS is **`98.37019, +15.42896`**.

---

## 2. Independent From-Scratch Physics & Forensics — Track 6B

### 2.1 Track 6B GOLD #1 — `Gaia DR4 5760347057211910272` (`TIC 62529283`) — Verdict: `PUBLISH_GOLD` *(after 4 mandatory fixes)*

**What Survives Hostile Attack:**
- **Raw Astrometric Orbit (`92` AL transits, `2014-10-28` to `2019-12-06`, span `1,865.4 d`):** Independently refitted from `epoch_astro.parquet` using exact `J2010.0 + (obs_time_tcb + obs_time_bary_corr)/86400e9` and `tentative_parallax_bias = -0.05958 mas`. Global AL-only minimum yields **`P = 2695.9 d`, `e = 0.8549`, `tp_BJD = 2458325.94` (`2018-07-26`), `a0 = 3.991 mas`, `plx_zp = 1.5310 mas` (`d = 653.2 pc`), `i = 167.4°`, `chi2_AL = 85.80` (`rchi2 = 1.07, RMS = 29.9 uas`), `fm_ast = 0.3251 M_sun`, `AMRF = 0.6601`, `M2_dark = 1.213 M_sun`** (matching Track 6B's `1.215 [1.152–1.280] M_sun`).
- **True Continuous Period-Profile Lock (Partial-Arc Stress Test):** Our hostile multi-start continuous optimization over `(e ∈ [0.005, 0.97], tp free, A, B, F, G, b5)` proves `P` is genuinely locked by the `2018-07` sharp periastron passage (`Δχ² = +10.5` at `2500 d`, `+14.4` at `3000 d`, `+42.4` at `3300 d`), AND crucially **`M2_dark(P)` has a global U-shaped minimum of `1.213 M_sun` at `P = 2700 d`** (moving `P` either shorter OR longer only *increases* `M2`!):

| Fixed `P` (d) | Best `e` | `tp` (BJD) | True Continuous `chi2_AL` | Track 6B `step5b` Grid `chi2_AL` *(BUGGY!)* | `a0` (mas) | `plx_zp` (mas) | `i` (`°`) | `AMRF` | `M2_dark` ($M_\odot$) | `K1_pred` (km/s) | `K1_free` (km/s) | `chi2_RV_dark` |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `2100.0` | `0.8671` | `2458370.00` | `284.85` | `25,003.0` | `4.293` | `1.4697` | `138.2` | `0.8739` | `1.910` | `20.23` | `8.96` | `23.75` |
| `2300.0` | `0.8532` | `2458351.84` | `145.38` | — | `4.001` | `1.4996` | `149.6` | `0.7512` | `1.485` | `12.24` | `7.93` | `19.12` |
| `2500.0` | `0.8516` | `2458337.28` | `96.28` | *(`9,232.7` @ 2400)* | `3.913` | `1.5185` | `161.8` | `0.6862` | `1.288` | `6.69` | `7.30` | `18.80` |
| `2600.0` | `0.8529` | `2458331.17` | `87.92` | — | `3.909` | `1.5254` | `169.6` | `0.6648` | `1.226` | `3.71` | `6.04` | `20.54` |
| **`2700.0`** | **`0.8550`** | **`2458325.72`** | **`85.81`** | — | **`3.996`** | **`1.5312`** | **`167.1`** | **`0.6602`** | **`1.213`** | **`4.53`** | `16.12` | `18.17` |
| `2736.6` | `0.8559` | `2458323.88` | `86.19` | `86.4` | `4.044` | `1.5331` | `164.7` | `0.6614` | `1.216` | `5.36` | `14.78` | `17.36` |
| `2800.0` | `0.8576` | `2458320.86` | `87.97` | — | `4.128` | `1.5362` | `161.3` | `0.6637` | `1.223` | `6.52` | `13.66` | `16.46` |
| `3000.0` | `0.8636` | `2458312.59` | `100.21` | *(`16,039.3` @ 3100)* | `4.398` | `1.5441` | `154.1` | `0.6717` | `1.246` | `8.95` | `12.32` | `15.18` |
| `3300.0` | `0.8730` | `2458302.95` | `128.22` | *(`11,867.5` @ 3500)* | `4.800` | `1.5528` | `147.7` | `0.6841` | `1.281` | `11.18` | `11.47` | `14.78` |

- **2D Unequal-Mass & Metallicity Photocenter Dilution Cap:** Testing ALL `(m_a, m_b) ∈ [0.10, 1.80]^2 M_sun` MS+MS inner binaries around `M1 = 1.13 M_sun, M_G0 = +3.666` confirms Track 6B's kill:
  - At its actual LAMOST metallicity `[Fe/H] = -0.29 ± 0.04` (`ΔM_G ≈ -0.25 mag` brighter MS): **`max fm_pred = 0.2478 M_sun`** (at `0.63+0.63 M_sun, l_Ks = 23.3%`) vs observed `fm_ast = 0.3260 M_sun` → **IMPOSSIBLE**.
  - At solar `[Fe/H] = 0`: **`max fm_pred = 0.2700 M_sun`** (`0.67+0.67`) → **IMPOSSIBLE**.
  - Even at metal-rich `[Fe/H] = +0.3` (`+0.25 mag` fainter MS): **`max fm_pred = 0.2936 M_sun`** (`0.69+0.69`) → **IMPOSSIBLE**.
  - Only an extreme, unphysical simultaneous combination (`M1 = 1.05 M_sun` + `M_G0 = +3.55` + metal-rich `[Fe/H] >= +0.3`, contradicting LAMOST `[Fe/H] = -0.29 ± 0.04` by `15σ`!) reaches `0.3287 M_sun` (while still adding `l_Ks = 24.6%`).
  - **Isolation:** Live VizieR Gaia DR3 `60"` cone confirms `0` neighbors `< 25"` with `ΔG <= 5.5` (closest bright star `48.5"` at `G = 15.75`).
- **`WD + M-dwarf` Loophole (Confirmed):** Unlike MS+MS, a compact-remnant triple **`WD(0.70–0.85) + M(0.55–0.37)`** yields `l_G = 0.15–1.08%`, `l_Ks = 2.3–6.6%`, `alpha = 0.980–0.997`, and **`fm_pred = 0.324–0.326 M_sun`** — matching `fm_ast`! Keep this explicitly disclosed alongside a `1.22 M_sun` O-Ne WD or `0.61+0.61` DWD.

**4 MANDATORY FIXES BEFORE PUBLIC SUBMISSION (`5760347057211910272`):**
1. **Fix `_supp` Exile Reason:** [wave6_trackB.md](./research/wave6_trackB.md#L39) falsely states BOTH Gold survivors have `flags = 0xc2000000000000` (`COMBINATION_FAILED`). In `data/nss_two_body_orbit_supp.parquet`, `5760347057211910272` has **`flags = 0`**; it was relegated to `_supp` because of its low **`efficiency = 0.04247`** (partial-arc `P = 2706 d > 1865 d` baseline).
2. **Replace Bogus `step5b` Period-Lock `χ²` Numbers:** [step5b_referee_stress_tests.py](./code/wave6/trackB/step5b_referee_stress_tests.py#L91-L97) scanned `e ∈ [0.75, 0.90]` and `dtp ∈ [-60, +60] d` on a coarse 5-day grid, artificially blowing up off-period `chi2_AL` to `9,233–25,003`. Replace with our true continuous profile (`284.9, 96.3, 85.8, 100.2, 128.2` across `2100–3300 d`), and note that `step5b`'s 200× bootstrap held `(P, e, tp)` fixed.
3. **De-escalate Overstated RV Claim:** Across the `33` strict DR4 RVs (`med_err = 7.20 km/s`), a **flat constant line** (`v = -9.11 km/s`) achieves `chi2_const = 21.48` (`dof = 32, rchi2 = 0.67`). Adding the dark Keplerian orbit (`K1 = 4.53 km/s`) lowers `χ²` to `18.17` — only **`Δχ² = +3.31` (`1.8σ`)**! Moreover, free-`K1` RV fits want `14.8–16.3 km/s` (and `mode_decoupled` gives `K1 = 11.85 ± 7.0 km/s`, `p05 = 1.25–p95 = 23.49`). Remove *"33 clean DR4 RVs `1.0°` phase-locked"* as an independent dynamical lock and describe it honestly as **astrometry-driven + RV-consistent (`<2σ` RV orbit signal, cleanly excluding short-period SB1/SB2)**; likewise note LAMOST's `~4–5 km/s` zero-point offset at `phase = 0.265` (`pred = -8.6 km/s`).
4. **Rescale Blackbody SED `σ`:** Baseline `dark_model` in [step4c_sed_tess_vetting.json](./code/wave6/trackB/step4c_sed_tess_vetting.json#L403-L411) has `rchi2 = 4.74` (`chi2 = 66.3`, `17` bands), so the `0.65+0.65` twin `Δχ² = +33.45` is **`~2.7σ`** after `rchi2` rescaling (not `5.8σ`). Lead with the exact photocenter dilution kill + clean UV/IR residuals (`GALEX_NUV = -0.040`, `WISE_W1 = +0.016`).

---

### 2.2 Track 6B GOLD #2 — `Gaia DR4 3158024448422975104` (`TIC 374988349`) — Verdict: `PUBLISH_GOLD`

**Rock-Solid Independent Verification (Flagship Wave 6 Discovery!):**
- **3.0 Full Cycles & Raw Astrometry (`94/95` clean transits):** Independently verified `P = 685.97 d`, `e = 0.6638`, `tp_BJD = 2458025.205` (`t_peri_J17.5 = +88.330 d`), `a0 = 2.8520 mas`, `plx_zp = 2.4567 mas` (`d = 407.1 pc`), `i = 16.20°`, `chi2 = 86.89` (`rchi2 = 1.060`), **`AMRF = 0.8673`, `M2 = 1.1346 M_sun`** (`K1_pred = 6.87 km/s`, `2*K1 = 13.73 km/s`). Even **without clipping** the `24.5σ` outlier (`N = 95`), the fit recovers `P = 686.17 d`, `e = 0.6599`, `AMRF = 0.8620`, `M2 = 1.1228 M_sun`.
- **Single-Transit Glitch Forensics (`obs_day = 3249.550`, `transit_id = 102446998302536767`) — PROVED INSTRUMENTAL:**
  - **Orbital Phase:** `phase = 0.61559`, true anomaly `ν = 191.68°`, `r/a = 1.595` (near **apastron**, nowhere near periastron!).
  - **Multi-Band & Adjacent-Transit Kill of Eclipse Hypothesis:** On the exact glitch transit (`g_obs_time = 3249.550`), `g_mag` jumps `+47.33 mmag` (`snr` drops from `1,576` to `80.4`), AF CCDs show `al_span = 3.01 mas` (`used_by_agis_al = [F, F, T, F, T, T, T, T, T, T]`), **WHILE `bp_mag` (`+0.25 mmag`) AND `rp_mag` (`-3.41 mmag`) MEASURED SECONDS LATER ON THE SAME FOCAL PLANE SHOW ZERO DIP!** Furthermore, adjacent Gaia transits taken **`1.8 hr` before** (`obs_day = 3249.476`, `z = -0.63σ`, `dg = -0.17 mmag`) and **`4.2 hr` after** (`obs_day = 3249.726`, `z = +2.45σ`, `dg = -1.22 mmag`) and **`6.0 hr` after** (`obs_day = 3249.800`, `z = -0.35σ`, `dg = +0.58 mmag`) are completely clean! That conclusively proves an AF-field instrumental/FOV glitch, NOT an astrophysical eclipse.
- **Exact Next Periastron Date (`2027-02-18`) — 100% VERIFIED (`J2017.5`, ZERO `J2010.0` BUG!):**
  - From our independent raw AL fit (`J2017.5`): **`JD 2461455.054 = 2027-02-18 13:18 UTC`**.
  - From Gaia `_supp` catalog (`J2017.5`, `t_periastron = +87.917 d`, `P = 685.944 d`): **`JD 2461454.514 = 2027-02-18 00:20 UTC`**.
  - Matches Track 6B's `2027-02-18` to the exact day! Predicted RV peak-to-peak swing `2*K1 = 13.0–13.7 km/s`.
- **Unbreakable 2D Photocenter Dilution Kill & `WD + M` Floor:**
  - Around `M1 = 0.68 M_sun, M_G0 = +6.63`, ALL equal & unequal MS+MS inner binaries are capped at **`max fm_pred = 0.1488 M_sun`** at LAMOST `[Fe/H] = -0.36` (`0.1656` solar, `0.1977` extreme `+0.45m` metal-rich) vs observed **`fm_ast = 0.439–0.444 M_sun`** — a **2.65–2.95× insurmountable gap**!
  - Even a **`WD + M-dwarf` triple** fails for `M_WD <= 0.80 M_sun` (`0.80 WD + 0.42 M` gives `fm_pred = 0.417 < 0.439`); ONLY a **massive `>= 0.85 M_sun` WD + `<= 0.37 M_sun` M-dwarf** (`l_Ks = 9.9%`) can reach `fm_ast = 0.439`.
- **Minor Mandatory Pre-Submission Polish:** (1) Explicitly flag the pure-`Orbital` `ω ↔ ω + 180°` RV **sign** ambiguity (sharp RV plunge vs sharp RV spike at `2027-02-18`); (2) rescale the blackbody SED `289σ` (`rchi2_dark = 14.34` due to K5V `H`-band opacity bump `-0.291 mag` → `~76σ` rescaled); (3) explicitly state the `>= 0.85 M_sun WD + <= 0.37 M_sun M-dwarf` loophole alongside `1.13 M_sun` O-Ne WD / close DWD; (4) note the `_supp` flag IS indeed `0xc2000000000000` (`54606145481867264`) for GOLD #2.

---

### 2.3 Track 6B SILVER #3 (`5341903546248363264`) & SILVER #4 (`5835855674761586304`)

- **SILVER #3 — `5341903546248363264` (`PUBLISH_FOLLOWUP` after coordinate fix):** 100% novel (`0` GAMS, `0` Skydex/Zenodo/arXiv/SIMBAD) and genuinely absent from both main `nss_two_body_orbit` and `_supp`. Track 6B's honest `2.03σ` dynamical light caveat (`l_dyn_zp = +0.104`, matching `0.86+0.86` MS+MS triple) is sound. **MUST FIX `8.5°` coordinate error** in [wave6_trackB.md](./research/wave6_trackB.md#L67) (`164.08462, -62.58315` → **`178.82438, -58.40467`**) before any `2027-02-21` follow-up alert.
- **SILVER #4 — `5835855674761586304` (`HOLD`):** Three critical unreported defects caught by our audit:
  1. **Present in live GAMS DR4** (`gams_dr4.catalog_best`, `q_nss41_orbit_cuts = True`) contrary to Track 6B's `0 GAMS` claim.
  2. **Conflicting `P = 3.99449 d` `SB1` solution** (`e = 0.272, K1 = 17.61 km/s, sig = 26.8, chi2 = 5.29, RMS = 1.36 km/s`) exists in main `data/nss_two_body_orbit.parquet` on the exact same `13` RVs! Our per-epoch phase audit shows the 13 RVs occupy only **9 distinct nights** (pairs separated by `1.78 hr`), allowing `3.9945 d` to alias the true `656.4 d` orbit (`chi2 = 7.33, RMS = 1.20 km/s`, `0.5°` phase-locked to 84-transit astrometry). One epoch (`obs_time = 2477.66`) also spikes to `vbroad = 59.96 km/s` (`outlier_prob = 0.29`).
  3. **`2.6°` wrong coordinates** in [wave6_trackB.md](./research/wave6_trackB.md#L68) (`234.61144, -55.72947` → **`238.25438, -57.44603`**). Combined with Gaia's `13.356 d` (`FAP = 2.3e-6`) modulation and `3.53"` bright neighbor, keep strictly on **`HOLD`**.

---

## 3. Independent From-Scratch Physics & Forensics — Track 6C-v2

### 3.1 Detached `305 pc` G-Dwarf — `Gaia DR4 1583774486095457664` (`TIC 147681622`) — Verdict: `KILL` *(PRIOR DISCLOSURE)*

- **Fatal Kill:** Already published by **Varun Mathur** on Zenodo across three records (`DOI: 10.5281/zenodo.25330088`, `10.5281/zenodo.25340676` [`2026-12-17`], and `10.5281/zenodo.25343313` [`2026-12-18`]).
- **Independent Physics Audit (What We Verified & Corrected):**
  - **Raw DR4 RVs (`40` valid / `43` total):** Track 6C's `RMS = 8.62 km/s` (`chi2_red = 2.62`) was inflated by **one `-6.55σ` outlier RV** (`obs_time = 2608.25, RV = -119.28 ± 5.79, res = -37.92 km/s`)! Removing `outlier_prob >= 0.25` and `|z| >= 4` (`N = 35` clean RVs) drops `RMS` to **`5.43 km/s` (`rchi2 = 1.38`, matching `med_err = 5.40 km/s`)**, yields zero outer trend (`dv/dt = +0.47 ± 0.58 km/s/yr`), and **lowers `K1` from `99.05` to `95.61 ± 1.22 km/s`** — exactly reproducing Varun Mathur's Zenodo abstract (`K1 = 96.0–96.7 km/s`)! This reduces `f(M)` from `0.498` to **`0.4484 M_sun`** and **`M2_min` from `1.35` to `1.225–1.274 M_sun`** (firmly in the massive O-Ne WD regime unless `i < 70°`).
  - **Isolation & Asynchronous Rotation (`P_rot = 5.65 d` vs `P_orb = 4.9515 d`):** Live VizieR confirms **`0` Gaia DR3 neighbors `< 60"`** brighter than `G = 18.25`, `0` X-ray (`eRASS1/2RXS/2SXPS/4XMM`), `0` radio (`VLASS/FIRST/NVSS`), and `0` GALEX detections. Gaia DR4 `SpuriousSignal` independently detects **`phot_g_freq = 0.180006 d^-1` → `P_phot = 5.555 d` (`FAP = 10^-10.18`)**, proving the `5.52–5.78 d` (`RMS = 5.5–6.2 ppt`) TESS signal is genuine asynchronous starspot rotation on the G-dwarf itself (not a TESS neighbor!).
  - **Mardling & Aarseth (2001) Dynamical Stability:** Inside `P_out = 4.9515 d` (`a_out = 15.9–16.7 R_sun`), a coplanar equal-mass inner binary (`0.68+0.68` to `0.85+0.85 M_sun`) has `(a_out/a_in)_crit = 3.33–3.43`, forcing **`P_in,max = 0.991–0.999 d`** (`a_in,max = 4.64–5.02 R_sun`, `R_L,in = 1.76–1.90 R_sun`). Note that `R/R_L = 0.40–0.43`, so a detached `P_in ≈ 0.8–0.95 d` K+K inner binary IS dynamically possible without contact (so stability alone does not kill it; SED does).
  - **Track 6C SED Hygiene Bug:** [final_sed_fits.json](./code/wave6/trackC/final_sed_fits.json#L522-L584) included **saturated Pan-STARRS1 photometry** (`g = 13.165, r = 13.887` — `g` is `0.72 mag` brighter than `r` on a `5611 K` G-dwarf!), and VizieR SDSS DR16 returns `clean = 0, umag = 24.64 ± 8.14` on the primary matched row. Regardless, **prior Zenodo publication kills novelty completely**.

---

### 3.2 Track 6C Tier-A Ellipsoidal — `Gaia DR4 3356997707582630656` (`TIC 307129037`) — Verdict: `HOLD`

**Why the Murder Board Kills the "Tier-A BH/NS Candidate" Framing and Places It on `HOLD`:**
1. **Track 6C's OWN SED Fits PREFER Every Luminous Algol & Triple Model Over a Dark Compact Companion!** Inspecting [final_sed_fits.json](./code/wave6/trackC/final_sed_fits.json#L141-L508) directly (values completely omitted from `wave6_trackC.md`!):
   - `Single_DarkCompact` (`T1 = 4475 K, R1 = 8.16 R_sun, AV = 1.22`): **`chi2_data = 76.75`** (`dof = 12`).
   - `Plus_F0V_1.57Msun_strip` (`AV = 1.31` — only `+0.21 mag` above StarHorse `AV = 1.10`!): **`chi2_data = 65.12` (`Δχ² = -11.63` BETTER!)**.
   - `Plus_A5V_1.8Msun` (`AV = 1.66`): **`chi2_data = 62.47` (`Δχ² = -14.28` BETTER!)**.
   - `Plus_A0V_2.3Msun` (`AV = 2.13`): **`chi2_data = 61.45` (`Δχ² = -15.30` BETTER!)**.
   - `Plus_Inner_F8V+F8V_2x1.15` (`AV = 1.13` — exact StarHorse match!): **`chi2_data = 69.47` (`Δχ² = -7.28` BETTER!)**.
   - Moreover, Track 6C fed **saturated Pan-STARRS1 `r=13.27, i=12.91, z=12.49, y=12.21`** (`< 13.5 mag`) into that SED!
2. **Stripped-Giant Algol Fits the Roche Lobe Within `1σ` of `R1`:** While `M1 = 0.40 M_sun` yields `R_L1 = 5.95 R_sun` (`f_RL = 1.32`), at `M1 = 0.65–0.80 M_sun` we compute **`R_L1 = 7.0–7.54 R_sun` (`f_RL = 1.04–1.12`)** against `R1 = 7.86 ± 0.8 R_sun` (`±10%` uncertainty in the `b = -1°` Galactic plane) with `M2 = 1.83–2.39 M_sun` — a textbook semi-detached/near-contact **stripped K-giant + A/F Algol**!
3. **Unexplained `+35%` Sector-to-Sector `A2` Variation & `s1` Sign Flip:** Refitting our independent 4-sector TESS light curve (`S6, 43, 45, 87`) locks **`P_TESS = 8.595182 d`** (`A2 = 53.76 ppt, A4/A2 = 0.0081, dphi2 = +4.65°`, `0` sharp eclipses in 20 phase bins — confirmed by Gaia DR4 `SpuriousSignal` `2 * P_phot = 8.59516 d, FAP = 10^-25.27` and VSX `8.5954 d`). **However**, sector-by-sector amplitudes jump wildly: `S6: A2 = 45.93 ppt (s1 = +0.70)`, `S43: A2 = 62.17 ppt (s1 = +4.89)`, `S45: A2 = 59.74 ppt (s1 = +3.45)`, `S87: A2 = 50.09 ppt (s1 = -3.76 ppt)`! Live VizieR proves `0` bright neighbors `< 25"` (brightest is `13.28"` at `G = 16.72`, `3.9%` flux), so crowding cannot explain a `+35%` `A2` swing + `s1` sign flip — implicating massive K-giant spot evolution / active RS CVn or Algol accretion-stream activity.
4. **Raw DR4 RVS Anomalies:** Across the `19` raw RVS epochs (`med_snr = 5.37`), `vbroad` swings wildly across **`72–244 km/s`** (with one `628 km/s` spike vs `v_sync = 46 km/s`), `6/19` epochs carry `rv_outlier_probability = 0.25–0.75`, and refitting the `19` RVs at `P_TESS = 8.595295 d` **worsens RV `χ²` from `51.10` (`RMS = 10.51 km/s`) to `71.44` (`RMS = 12.12 km/s`, `Δχ² = +20.34`)**!
5. **Nearby `eRASS1` X-Ray Source & `1.9°` Coordinate Bug:** Live VizieR flags `1eRASS J063329.8+152537` at `16.44"` (`MLFlux1 = 9.18e-14 erg/s/cm^2`, `L_X ≈ 2.4e31 erg/s` at `1,485 pc` if associated — classic active giant corona), AND [wave6_trackC.md](./research/wave6_trackC.md#L98) published **`1.9°` wrong coordinates** (`96.47306, +15.86266` vs true **`98.37019, +15.42896`**).
- **Ruling:** **`HOLD`** until a single `R >= 2,000` blue-optical spectrum (`390–500 nm`, pointed at true RA `98.37019°, Dec +15.42896°`!) checks for A/F Balmer lines.

---

### 3.3 Track 6C Unmasked Eclipsing Dark-Companion Refutations (`2325938753170457216` & `3423557983998844288`)

First, we independently calibrated Gaia DR4's exact `arg_periastron` ($\omega_1$) geometry directly on positive control `SLB6` (`4763604543604790272`) and `2325938753170457216`'s 48 raw DR4 RVs:
- `2325938753170457216` RVs fit `+K1*(cos(ν+ω) + e cos ω)` at **`RMS = 1.225 km/s`** (vs `34.174 km/s` for minus sign).
- `SLB6` TESS flux shows **`+140.3 ppm` (self-lensing — companion IN FRONT!) at `ν + ω_1 = 90°`** and **`-81.3 ppm` (WD occultation — primary IN FRONT!) at `ν + ω_1 = 270°`**.
- **Proven Convention:** In Gaia DR4 (`AstroSpectroSB1` and `rvs_two_body_orbit`), **`ν + ω_1 = +90°` is COMPANION IN FRONT OF PRIMARY (PRIMARY TRANSIT / SELF-LENSING)**!

#### Discovery A — `Gaia DR4 2325938753170457216` (`TIC 77020410`, `TYC 7514-638-1`) — Verdict: `PUBLISH_REFUTATION`
- **Live GAMS DR4 Impact:** Listed in live `gams_dr4.catalog_best` (`q_nss41_orbit_cuts = True, amrf = 0.628, q_min = 0.996`) as a `1.38 M_sun`, `fluxratio = 0.026` dark-companion candidate!
- **Hostile BEB, Centroid & `SAP_BKG` Verification (100% IRONCLAD):**
  - **Zero bright neighbors `< 25"`:** Live VizieR Gaia DR3 `60"` cone (`G = 11.65`) finds **`0` neighbors `< 25"`** brighter than `G = 17.15` (`ΔG <= 5.5`, max `< 0.6%` flux). The only neighbor `< 60"` is `40.58"` (`1.93 px`) away at `G = 13.67` (`ΔG = +2.02`), which would produce a massive `~0.052 px` centroid step during a `2.7%` dip.
  - **Detrended TESS-SPOC Centroid Steps (Quadratic Local OOT Detrending):**
    - **Eclipse 1 (`BTJD 3192.16`, `O - C = -0.54 d = -0.25σ`, depth `-2.51%`, `18.9 hr`):** `Δcx = +0.00020 ± 0.00011 px`, `Δcy = +0.00006 ± 0.00012 px`! Hourly profile confirms `sap_bkg` rises monotonically (`1437 → 2314`) while flux executes an independent sharp ingress (`3191.8`), flat bottom (`-2.17%` vs `1.0`), and full egress (`3192.8`) BEFORE `sap_bkg` peaks.
    - **Eclipse 2 (`BTJD 3195.94`, `+3.78 d` later, depth `-3.19%`, `14.4 hr`):** Occurs on dead-flat `sap_bkg = 1227.5 ± 5.9` (`+0.4σ` vs local OOT), with detrended **`Δcx = +0.00003 ± 0.00010 px`, `Δcy = +0.00006 ± 0.00009 px`**! At `2.70%` depth, `|Δc| < 0.0004 px` (`3σ`) localizes the eclipsing source to **`< 0.015 px = < 0.31 arcsec`** of `2325938753170457216`!
  - **Exact Coincidence Probability:** Zero other eclipses in Sector 69 (`21.8 d` active) or Sector 106 (`27.5 d`, out of conjunction); temporal window coincidence `P(|O-C| <= 0.54 d in 21.8 d) = 4.95%`, combined with `< 0.31"` centroid localization and `0` bright neighbors `< 25"` → **`P_BEB < 10^-6`**. Textbook double-eclipse hierarchical triple syzygy (`~0.69+0.69 M_sun` K+K inner binary transiting the `3.76 R_sun` subgiant at `ν + ω_1 = 90°`)!

#### Discovery B — `Gaia DR4 3423557983998844288` (`TIC 45373166`) — Verdict: `PUBLISH_REFUTATION` *(after 1 mandatory physics correction)*
- **Live GAMS DR4 Impact:** Listed in live `gams_dr4.catalog_best` (`q_nss41_orbit_cuts = True, amrf = 0.606, q_min = 0.944`) as a `1.30 M_sun`, `fluxratio = 0.096` dark-companion candidate!
- **Hostile `SAP_BKG` & BEB Verification (100% IRONCLAD):**
  - **Zero `SAP_BKG` Artifact:** Although QLP's median `sap_bkg` during `BTJD 2509.2–2509.4` is `-351`, cadence-by-cadence inspection across `BTJD 2508.9–2509.7` proves `sap_bkg` fluctuates steadily around `-300 ± 150` BEFORE, DURING, and AFTER the event with zero step, while `flux_norm` executes a textbook symmetric flat-bottomed trapezoidal eclipse (`ingress 1.6 hr`, `flat bottom 1.6 hr` at `-6.9%`, `egress 1.7 hr`, `T14 = 4.9 hr`).
  - **Zero BEB Possible Within `47"`:** Live VizieR Gaia DR3 `60"` cone (`G = 13.14`) shows the brightest neighbor within `25"` is `14.62"` away at `G = 17.25` (`ΔG = +4.11`, max `2.27%` flux!), and within `45"` is `41.8"` away at `G = 16.27` (`ΔG = +3.14`, max `5.5%` flux!) — **NO star within `47"` can physically cause a `-6.9%` eclipse even at 100% occultation!** Combined with `O - C = -0.73 d = -0.07σ` (`P_time = 2*0.73 / 20.5 = 7.1%`, zero other dips in S44) → **`P_BEB < 10^-4`**.
- **1 MANDATORY PHYSICS CORRECTION BEFORE PUBLICATION:**
  - [wave6_trackC.md](./research/wave6_trackC.md#L156-L159) treated `3423557983998844288` as a pure astrometric `Orbital` solution whose eclipse is a *"total secondary occultation ... simultaneously breaking the pure `Orbital` `ω ↔ ω + 180°` degeneracy."*
  - **CORRECTION:** `3423557983998844288` IS present in `data/rvs_two_body_orbit.parquet` (`P = 1024.06 d, K1 = 20.27 km/s, e = 0.702, ω_1 = +83.44°, i = 90.53°, 29` transits) AND `nss_masses` explicitly used `combination_method = ORBITAL_LIA_M1`! Because `rvs_two_body_orbit` already breaks `ω ↔ ω + 180°` in the **same quadrant** (`ω_1 = +83.44°` vs `Orbital` `83.16°`), `ν + ω_1 = +90°` (`ν = +6.84°`, right at periastron `r = 0.948 AU, v_t = 60.27 km/s`) places the **companion IN FRONT of the primary (PRIMARY TRANSIT)**! Under that geometry, a flat-bottomed `-6.9%`, `4.9-hr` eclipse matches a **total transit of a `R_2 ≈ 0.36 R_sun` (`~0.35 M_sun`) M-dwarf component of an inner binary** across the `1.38 R_sun` F-star at `b ≈ 0.85` (`i = 90.35°`, `-1.2σ` from Gaia's `90.86 ± 0.41°`, where `T14 = 11.2 hr * sqrt(1 - b^2) ≈ 5.0 hr`) — whereas total secondary occultation of a `fluxratio ≈ 0.074` K-dwarf requires `ω` to be flipped by `180°` relative to `rvs_two_body_orbit`. **Both geometries decisively refute a `1.30 M_sun` dark compact object**, so revise the physical diagnosis to present the primary-transit inner-binary interpretation first (citing `rvs_two_body_orbit`) and secondary occultation only as the `ω + 180°` caveat!

---

### 3.4 Track 6C 208-Window 2027–2029 Self-Lensing Ephemeris Catalog — Verdict: `PUBLISH_FOLLOWUP` *(after removing 1 refuted target)*

- **Exact Mathematical Verification:** Independently recomputed all `33/33` `next_window_btjd` values and window counts (`112` `90°` + `96` `270°` = `208` windows in `2027-01-01` to `2029-12-31`) from raw `data/nss_two_body_orbit.parquet` using exact `J2017.5` (`BTJD 936.875`). Result: **`0` mismatches**, `max |diff| = 0.000489 d` (`42.2 s`, matching CSV rounding). The pure-`Orbital` Thiele-Innes `(ω, Ω) ↔ (ω+180°, Ω+180°)` `90°/270°` 50/50 degeneracy claim is mathematically exact.
- **Mandatory Cleanup Before Release:**
  1. **DELETE `6490750737462184064` (`ElBadry26_SB1_6490750737462184064`)** from [part2_untouched_2027_2029_ephemeris.csv](./code/wave6/trackC/part2_untouched_2027_2029_ephemeris.csv): It appears in BOTH `data/published_exclusions.parquet` (`arXiv:2608.06453`) and `code/agy_gamma/known_compact_objects.csv` as **already refuted by ground RVs in El-Badry et al. (2026)** (*"RVs inconsistent with orbit"*).
  2. **Explicitly Label GAMS DR4 Overlaps:** `10` of the remaining `32` targets (`971037679800084224`, `1808055582364926080`, `2042771658131836928`, `2395608860787830912`, `4082508840278345344`, `5514492649475488640`, `5937290535845195392`, `6214889493464322816`, `6560736787170333312`, `6599028447837586432`) are in Shahaf et al. (2026) GAMS DR4 (`known_compact_objects.csv`), though genuinely untouched by the 6 prior Skydex self-lensing submissions — clarify that distinction in the submission text.

---

## 4. Recommended Publication & Outreach Action Plan (Zero-Hype Release Checklist)

1. **IMMEDIATE GREEN-LIGHT SUBMISSIONS (4 High-Impact Deliverables):**
   - **Skydex Finding #1 (`PUBLISH_GOLD`):** **`Gaia DR4 3158024448422975104`** (`TIC 374988349`, `407 pc` K5V + `1.13 M_sun` dark remnant, 3.0 cycles, `AMRF = 0.867`, **`2027-02-18` periastron**!) — apply the 3 minor caveats (RV sign ambiguity, rescaled SED `76σ`, `>=0.85 WD + <=0.37 M` note). Highest time-critical priority for `2027-02-18` spectroscopy!
   - **Skydex Finding #2 (`PUBLISH_GOLD`):** **`Gaia DR4 5760347057211910272`** (`TIC 62529283`, `653 pc` F3V + `1.215 M_sun` dark remnant, `P = 2700–2737 d, e = 0.855`) — apply all 4 mandatory fixes (`flags=0` / `eff=0.0425`, continuous period-profile `χ²`, de-escalate `1.8σ` DR4 RV claim, rescale blackbody SED).
   - **Skydex Finding #3 (`PUBLISH_REFUTATION` — Joint or Pair):** **`Gaia DR4 2325938753170457216`** (`TIC 77020410` — double-eclipse triple syzygy, `<0.31"` centroid lock) & **`Gaia DR4 3423557983998844288`** (`TIC 45373166` — `-6.9%`, `4.9-hr` flat-bottomed eclipse, corrected primary-transit + `rvs_two_body_orbit` geometry) — highlight that **BOTH directly refute live GAMS DR4 (`q_nss41=True`) candidates**!
   - **Skydex Follow-Up Catalog (`PUBLISH_FOLLOWUP`):** Cleaned `32`-target `2027–2029` self-lensing ephemeris catalog (after dropping refuted `6490750737462184064` and clarifying the `10` GAMS DR4 entries) + optional follow-up note for non-NSS **`5341903546248363264`** (with corrected coords **`178.82438, -58.40467`**).
2. **HOLD (DO NOT SUBMIT TO SKYDEX YET):** **`3356997707582630656`** (wait for 1 blue spectrum at true coords **`98.37019, +15.42896`**; SED favors Algol by `Δχ² = -11.6` to `-15.3`) and **`5835855674761586304`** (in live GAMS DR4, conflicting `3.99 d` SB1, `13.36 d` Gaia photometry, wrong coords in report).
3. **PERMANENT KILL (DO NOT SUBMIT AS DISCOVERY):** **`1583774486095457664`** (already published by Varun Mathur on Zenodo `DOI: 10.5281/zenodo.25330088 / 25340676 / 25343313` on Dec 17–18, 2026).
