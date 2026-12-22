# Wave 9A (Track 2 — Final Sign-Off Revised): End-to-End Verification of 7 Overlooked Gaia DR4 Black-Hole Leads

**Audit Date:** 2026 December 22  
**Revision Status:** Final P0 Sign-Off Edition — Fully Reconciled with Codex 6.3 Max (`peer_review/codex63_stage2_final_signoff.md` §2) & AGY Final Sign-Off (`peer_review/final_stage2_signoff_agy.md`)  
**Scope:** Live 5-layer literature/anti-scoop check (bounded through 2026-12-22), raw Gaia DR4 epoch astrometry/RVS/SB2/photometry, direct CDN77 Gaia DR4 `XpContinuousMeanSpectrum` (`336–1020 nm`), SkyMapper DR4, VizieR (`B/mk`, `WDS`, `INT4`, `SB9`, `2MASS`, `AllWISE`, `APASS`, `StarHorse`), HEASARC/MAST/ESO/IUE/LAMOST DR7+DR12 archives, exact linear-parallax joint orbital modeling, and luminous-companion murder-board verification on all 7 targets flagged in `peer_review/codex63_max_independent_review.md` Sections 9–11.  
**Verification Receipts:** `code/wave9/track9A/cache/step5_dual_redteam_verified.json`, `code/wave9/track9A/cache/step3d_dr4_xp_verified.json`, `code/wave9/redteam_9A/rt9a_3b_dr4_zp_and_ephem.json`, `code/wave9/redteam_9A/rt9a_4b_sed_mist_xp_followup.json`, `peer_review/codex63_stage2_final_signoff.md`, `peer_review/final_stage2_signoff_agy.md`.

---

## 1. Executive Summary & Final Sign-Off Verdict Table

Independent Dual Red-Team auditing and empirical sign-off testing cleanly separated our leading compact-object candidate from three deprioritized southern massive-giant leads and two prior kills:

1. **Leading Unresolved Compact-Object Candidate — `Gaia DR4 1970157234485553024` (`G1970`, Cygnus, `Dec = +43.73°`) → `PASS_WITH_CAVEATS`:**
   - Edge-on (`i = 91.41°` Step 5 / `91.53°` independent DR4-ZP fit), `P = 971.611 d` (Step 5; `971.64 d` independent), `e = 0.3718`, **`ω_1 = 339.29°`**, `K_1 = 24.03 km/s`, `f(M) = 1.12–1.13 M☉`, `AL RMS = 38.4 μas`, `RV RMS = 0.503 km/s` (`48.5 km/s` swing), `rχ² = 0.9566`, `K35 p = 0.300`. Survives deletion of all `13` deblended bit-56 RVs (`M_2 = 2.70 M☉`) and adding `0.5–2.0 km/s` white-noise RV error in quadrature (`M_2 = 2.73–2.82 M☉`; note that quadrature inflation tests additional white noise, not coherent LPV pulsations).
   - At exact official Gaia DR4 parallax bias (`-55.11 μas`): decoupled **`α_obs = 0.954 ± 0.028` (`-1.6σ`, consistent with dark)**; Step 5 empirical `rχ² = 1` light-ratio profile excludes `l_G >= 0.10` at **`Δχ² = +9.47`** (`+9.75` independent) and `l_G >= 0.15` at **`Δχ² = +31.81`** (`+33.13` independent). Direct CDN77 DR4 `XpContinuousMeanSpectrum` (`bp_rchi2 = 1.91, 0/276` negative) yields `F(380–405 nm)/F(540–560 nm) = +0.0479`, ruling out obvious single main-sequence companions (`2.70 M☉` B9V is `4.7–4.8×` too bright; `2.27 M☉` A0V is `2.24–2.45×` too bright).
   - **Honest Mandatory Caveats:** Companion mass spans **`M_2 = 2.27 M☉`** (massive NS, FLAME `M_1 = 0.94 M☉`) to **`2.66–2.70 M☉`** (StarHorse/FLAME_SPEC `M_1 = 1.42–1.51 M☉`) to **`3.08–3.40 M☉`** (lower mass-gap BH, MIST `M_1 = 2.0–2.5 M☉`). The coeval equal-mass twin bound `M_1 > 9 f(M)/(8 sin³ i) ≈ 1.26 M☉` fails at `0.94 M☉` (absent mass exchange) and passes at `1.42–1.51 M☉`, where equal-mass inner twins require **`~1.33–1.35 M☉` each** (`F4V`, `l_G ≈ 0.016`; `2 × 1.14 M☉` belongs to the lower `0.94 M☉` branch). Absence of an obvious single MS companion leaves compact multiples viable pending May–Nov 2027 northern blue spectroscopy. Photometric variability (`56`-visit median Lomb-Scargle `FAP = 0.512–0.621`; deepest `G` dip **`48.5 mmag`** record / **`47.5 mmag`** visit median at `J2010 + 1863.6 d`, `r_proj ≈ 56.4–57.9 R☉ ≈ R_1`, vs `35.7–36.4 mmag` in `RP`) leaves pulsation plus grazing eclipses open pending May 2028 monitoring of BOTH **2028 May 17** (predicted conjunction, `r_proj = 13.55 R☉`) and **2028 May 27–28** (historical-dip phase repeat, `r_proj = 57.92 R☉`).
2. **All Three Southern Massive-Giant Leads Are Deprioritized for BH Follow-Up (Calibrated Honest Classifications):**
   - **`Gaia DR4 5865217647344332928` (`G5865`) → `LIKELY_HOT_COMPOSITE_DEPRIORITIZED`:** Genuine violet/blue excess in direct CDN77 Gaia DR4 XP (`bp_rchi2 = 1.69, 0/276` negative): while all `15/15` matched-reddening single K-giant controls suffer negative basis samples in `350–405 nm`, **`405–430 nm` (`1.635×`) and `430–460 nm` (`1.253×`) have `0/15` negative controls, and `G5865` exceeds ALL `15/15` comparison stars in `405–430 nm` (`14/15` in `430–460 nm`)**! Restricting two-component modeling to positive-control `400–950 nm` still improves the fit by `Δχ² ≈ 336–340` under approximate correlated basis weighting (`360–950 nm` grid minimum at `10,500 K`, with `14,000 K` an illustrative alternative). Ground-based SkyMapper DR4 (`u - v = +0.100 mag`) independently supports excess blue light (without identifying which bound component produces it), and empirical astrometry at official DR4 ZP `-61.57 μas` (`M_1 = 5.83 M☉`, Step 5) favors `l_G = 0.0851` (`M_2 = 7.798 M☉`) by **`Δχ² = -14.82`** (`l_G = 0.08` gives `-14.76`). Deprioritized for BH follow-up pending an optional 15-min April–May 2027 blue+optical snapshot (`>= 447.1 nm` for `He I 4471 Å` + `> 40 km/s` RV check).
   - **`HIP 54499` (`HD 96968`, `5340327877368469632`) → `DEPRIORITIZED_UNRESOLVED` (True `10.74 yr` Period; Mild Luminous Preference Pending Spectroscopy):** Our discovery that Gaia DR4's `5.23 yr` NSS orbit is a half-period alias strongly survives (`Δχ² = +6,310`). Crucially, Codex empirically proved across `7,791` quiet HGCA stars that Brandt HGCA Gaia coordinates ARE ALREADY at individual `(EpochRAgaia, EpochDEgaia)` (`0.84 mas` median residual vs `6.55 mas` if double-propagated from `J2016.0`). Reverting the extra propagation yields **`P = 10.739 yr`, `i = 105.35°`**, conditional 3σ dark floors **`3.56 / 3.08 / 2.69 M☉`** (`M_1 = 5.88 / 4.50 / 3.50`), and a **mild luminous preference at official DR4 ZP `-56.28 μas` (`Δχ² = -6.44` at `l_G = 0.12`, peaking at `-7.67` near `l_G = 0.08`)** — weaker than the biased double-propagated `-11.5 to -14.1` value, so `HIP 54499` requires spectroscopy rather than claiming definitive composite identification.
   - **`HIP 50576` (`HD 89756`, `5258699275099407232`) → `DEPRIORITIZED_UNRESOLVED`:** At `M_1 = 6.23 M☉`, warm-start continuation spans `M_2 = 4.103` (`l_G = 0`) to **`8.374 M☉ > M_1`** at `l_G = 0.30` (`Δχ² = +1.11`). *The orbital data place weak constraints on companion light. A conventional luminous companion remains viable, so HIP 50576 is deprioritized as a compact-remnant candidate.*
3. **Prior Kills (`HIP 84142`, `HIP 74305`) and `HIP 6690` LAMOST Forensics Remain Intact.**

| # | Target | Gaia DR4 `source_id` (`int64`) | Literature Check (through 2026-12-22) | Official DR4 ZP (`μas`) | Step 5 Joint Orbit (`P`, `e`, `i`) | Dynamical `M_2` (`M☉`) | `l_G` & Direct DR4 XP Assessment | **Final Verdict** |
|---:|---|---|---|---:|---|---|---|---|
| **5** | **`G1970`** (`TIC 136103496`, Cygnus, `Dec +43.7°`) | `1970157234485553024` | 0 hits (8 Dec 2026 DR4 papers + Skydex + Zenodo) | `-55.11` | `971.61 d`, `0.372`, `91.41°` (`ω_1=339.29°`) | **`2.27–3.40`** (`M_1 = 0.94–2.5`) | `α = 0.954 ± 0.028`; Step 5 `Δχ² = +9.47 / +31.81` at `l_G = 0.10 / 0.15`; DR4 XP `392 nm` rules out single B9V/A0V (`2.2–4.8×`); **compact multiples & LPV/eclipse open** | **`PASS_WITH_CAVEATS`** *(LEADING CANDIDATE)* |
| **1** | **`G5865`** (`TIC 449775150`, Centaurus, `Dec -63.2°`) | `5865217647344332928` | 0 hits (DR4 `nss_masses` `m2 = 7.52 ± 0.29`) | `-61.57` | `1938–1948 d` (`1966 d` NSS mask), `0.52`, `69°` | `7.55` dark → `7.80` at `l_G=0.0851` (`M_1=5.83`) | Exceeds **all `15/15`** clean controls in `405–430 nm` (`1.635×`) & `14/15` in `430–460 nm` (`1.253×`); SkyMapper `u-v=+0.10`; Step 5 `l_G=0.0851` `Δχ²=-14.82` (ZP-degenerate) | **`LIKELY_HOT_COMPOSITE`** *(Deprioritized pending spec.)* |
| **4** | **`HIP 54499`** (`HD 96968`, `A8II/F3II`) | `5340327877368469632` | 0 hits | `-56.28` | **`10.739 yr`** (kills `5.23 yr` alias `Δχ²=+6,310`), `0.40`, `105.35°` | `3.67` (`M_1=4.5`); cond. 3σ floors **`3.56 / 3.08 / 2.69`** (`M_1=5.88/4.5/3.5`) | **Mild** DR4-ZP luminous preference (`Δχ² = -6.44` at `l_G=0.12`, `-7.67` at `0.08`); MK `A2–A8II` vs `6657 K` tension; requires spectroscopy | **`DEPRIORITIZED_UNRESOLVED`** *(Long `P` survives; spec. needed)* |
| **2** | **`HIP 50576`** (`HD 89756`, `F0II`) | `5258699275099407232` | 0 hits | `-57.32` | `7.91 yr`, `0.22`, `160.6°` | `4.10` (`l=0`) → `8.37` (`l=0.30, Δχ²=+1.11`) at `M_1=6.23` | Weak constraints on companion light (`Δχ² ∈ [-0.53, +1.11]` for `l=0–0.30`); conventional luminous companion remains viable | **`DEPRIORITIZED_UNRESOLVED`** *(Weak light constraint)* |
| **3** | **`HIP 84142`** (`HD 155319`, `K3/4III`) | `5980638644387991680` | 0 hits | `-56.4` | `31.6 yr`, `0.78`, `109°` | `1.13–1.47` (3σ floor `0.90–1.05`) | IPD=0.28 clean (`K35 p = 0.72`), **but** `M_2 < 1.5 M☉` | **`KILL_LOW_MASS`** |
| **6** | **`HIP 74305`** (`HD 134270`, `HR 5637`) | `5886622703508749440` | Known IUE `G5/6Ib + B4–B6.5V` composite (Parsons & Ake 1998) | `-42.1` | `~43 yr`, `53` lockstep DR4 SB2 epochs | `~4.3–4.8` | Positive composite control: `ΔV = 3.4–3.6` B5V matches dynamical `M_2` | **`KILL_FALSE_POSITIVE`** |
| **7** | **`HIP 6690`** (`HD 8728`, `K1III`) | `2477338411938928896` | Wave 8A low-mass giant (`M_2 = 1.4` allowed) | `-55.8` | `~45–50 yr` (APOGEE + DR4 + HGCA) | `1.4–2.4` (`Δχ² = 0.00` after plate ZP) | LAMOST `ObsID 56101129`: `spId=1` 10× throughput drop prevented red saturation; plate ZP `-4.68 ± 4.87 km/s` shifts RV to `+14.45 ± 5.50 km/s` | **`NEEDS_OBSERVATION`** *(1 high-res RV)* |

---

## 2. Pipeline Defects Caught by Dual Red-Team & Sign-Off Audits and Fixed in `code/wave9/track9A/`

All verified via `code/wave9/track9A/step5_verify_fixed_pipeline.py` → `code/wave9/track9A/cache/step5_dual_redteam_verified.json` & `code/wave9/track9A/cache/step3d_dr4_xp_verified.json`:

1. **Exact Parameter DOF Subtraction (`step3a`, `step3b`):** Exact `n_par = 13` dark / `14` free-light (`12`/`13` without RV) propagated into `rχ²` and `K35`/`K24` F-tests.
2. **Removal of Over-Inflated `40 μas / 0.30 km/s` Floors (`step3a`, `step3b`):** Default pure formal errors (`0/0`) scaled by per-channel empirical `rχ² = 1` factors (`s_al >= 1, s_rv >= 1`).
3. **Exact Official Gaia DR4 Parallax Biases (`step3a`, `step3b`):** `load_official_dr4_zp(source_id)` loads `tentative_parallax_bias` (`-61.57, -57.32, -56.28, -55.11 μas`) with zero arbitrary fallbacks.
4. **Verified Individual-Epoch HGCA Handling (`step3b`):** Reverted an intermediate Stage-2 edit that had erroneously double-propagated HGCA `RA_ICRS, DE_ICRS` by `(EpochGaia - 2016.0) * pm`. Empirical testing by Codex across `7,791` quiet HGCA stars (`973` at `2015.8`, `3,927` at `2016.0`, `2,891` at `2016.2`) proved Brandt HGCA Gaia coordinates are already tabulated at individual `(EpochRAgaia, EpochDEgaia)` (`0.84 mas` median residual vs `6.55 mas` double-propagated).
5. **Bidirectional Warm-Start Continuation & Explicit Root-Failure Sentinels (`step3b`):** Eliminated both `HIP 54499`'s invalid bracket-endpoint return (`3.766`) and `HIP 50576`'s cold-start `l_G = 0.50` spike (`+98.35 → +2.34`).
6. **Clipped Isochrone-Age Fix (`step3c`):** `ms_star_from_mist` restricts to `phase == 0` MS, flags `evolved_off_MS = True` when `age_yr > ms_lifetime_yr` (`52.1 Myr` for `6.8 M☉`), and evaluates young rejuvenated tracks separately.
7. **Direct CDN77 Gaia DR4 XP Calibration with Control-Quality Disclosure (`step3d`):** Deleted the 7 bogus 47 KB VizieR basis-function JSONs and replaced `step3d_xp_sampled_blue_excess.py` with official GaiaXPy DR4 calibration (`XpFilter_v461z-q15_v198u-q18.npz`), explicitly counting negative-sample controls per band (`15/15` in `350–405 nm`, `0/15` in `405–460 nm`) and evaluating both `360–950 nm` and positive-control-only `400–950 nm` windows while disclosing the 106-coefficient basis correlation.
8. **Visit-Median Photometric Lomb-Scargle (`step3a`):** `group_phot_visits(gap_days=1.0)` groups `G1970`'s `101` transits into `56` independent visits (`FAP = 0.5120`), retiring the invalid correlated-record `2.29e-5` FAP.

---

## 3. Five-Layer Literature & Anti-Scoop Check (Bounded Through 2026 December 22)

Strict `dtype=str` / `int64` matching across all 7 targets and all historical Sesame aliases found **zero prior compact-object / black-hole claims** for `G1970`, `G5865`, `HIP 50576`, `HIP 54499`, and `HIP 84142` in checked databases through **2026 December 22** (while recovering known composite `HIP 74305` and `34/34` positive controls):
- `known_compact_objects.csv` (`23,930` rows / `41,085` strict `int64` IDs): `0` hits on survivors.
- Live `skydex.org/llms.txt`, GitHub `macrogrants/skydex` PRs, live `tap.gams-triage.org`, and Nov–Dec 2026 Zenodo Gaia DR4 uploads: `0` hits.
- Full-text LaTeX & machine-readable tables of all **8 Dec 2026 Gaia DR4 BH/NS arXiv papers** (`2612.30798`, `2612.29369`, `2612.29017`, `2612.21716`, `2612.21534`, `2612.15890`, `2612.15148`, `2612.13669v2`): `0` hits through 2026-12-22.
- VizieR/SIMBAD/composite catalogs: `HIP 74305` matched Parsons & Ake (1998) IUE `G5/6Ib + B4–B6.5V` composite; SkyMapper DR4 (`II/379/smssdr4`, `_r = 0.109"`, `ClassStar = 0.999`) independently detected `G5865`'s flat blue `u - v = +0.100 mag`.

---

## 4. Target-by-Target Forensic Verdicts

### 4.1 Target 5 — `Gaia DR4 1970157234485553024` (`G1970`, `TIC 136103496`, Cygnus) → `PASS_WITH_CAVEATS` *(LEADING CANDIDATE)*

- **Coordinates & Photometry:** `RA = 317.183415°` (`21h 08m 44.02s`), `Dec = +43.732254°` (`+43° 43' 56.1"`), `(l, b) = (86.25°, -2.72°)`; `G = 11.800`, `BP = 13.287`, `RP = 10.582`; APASS `V = 12.976 ± 0.068`, `B = 14.847 ± 0.132` (`B - V = 1.871 ± 0.149`); 2MASS `J21084402+4343563` (`Qflg = AAA`: `J = 8.606, H = 7.678, Ks = 7.342`); AllWISE `J210844.02+434356.2` (`W1 - W4 = -0.066`, zero warm dust). Nearest neighbor `5.72"` (`G ~ 15.8`).
- **Exact Joint Orbital Mechanics (`89` AGIS-clean AL transits + `35` valid DR4 RVs [`33` non-outlier NSS-used], `0` SB2):**
  - At official Gaia DR4 parallax bias **`-55.11 μas`**, our **Step 5 pipeline fit** yields **`P = 971.611 d`, `e = 0.3718`, `ω_1 = 339.29°`, `i = 91.41°`, `K_1 = 24.029 km/s`, `γ = -61.076 km/s`, `M_2 = 2.7038 M☉` (`M_1 = 1.50`), `rχ² = 0.9566`** (`AL RMS = 38.4 μas`, `RV RMS = 0.503 km/s`, `K35 p = 0.300`, `K24 p = 0.403`). Our **independent Red-Team DR4-ZP fit** yields matching **`P = 971.64 d`, `e = 0.3718`, `ω_1 = 339.29°`, `i = 91.53°`, `K_1 = 24.027 km/s`, `f(M) = 1.12–1.13 M☉`, `M_2 = 2.7037 M☉`**.
  - **Deblended-RV & White-Noise Stress Tests:** Dropping all **`13` deblended bit-56 RVs** leaves `M_2 = 2.70 M☉` invariant. Adding `0.5–2.0 km/s` in quadrature to RV uncertainties shifts `M_2` only to `2.73–2.82 M☉` (note: quadrature error inflation tests additional white noise, not coherent LPV pulsation modes).
- **Dynamical Darkness & Direct CDN77 DR4 XP Rejection of Single MS Stars:**
  - Decoupled astrometry at DR4 ZP `-55.11 μas` (`ϖ_true = 0.2880 mas`, `d = 3.47 kpc`) gives **`α_obs = 0.954 ± 0.028` (`-1.6σ`, dark-consistent)**.
  - Light-ratio exclusions: Step 5 empirical `rχ² = 1` gives **`Δχ² = +9.47` at `l_G = 0.10`** and **`+31.81` at `l_G = 0.15`** (independent Red-Team fit: **`+9.75`** and **`+33.13`**).
  - Direct CDN77 DR4 XP (`bp_rchi2 = 1.91`, `rp_rchi2 = 4.53`, `0/276` negative) yields `F(380–405 nm)/F(540–560 nm) = +0.0479`, killing an obvious single MS star (`2.70 M☉` B9V alone produces `+0.226–0.229`, `4.7–4.8×` too bright; `2.27 M☉` A0V alone produces `+0.107–0.118`, `2.24–2.45×` too bright). `GSP-Phot` (`3627 K`) matches `GSP-Spec` (`3863 K`) and DR4 `ap_rvs` (`3726 K`), with `ew_espels_halpha = 0.039 nm`.
- **Mandatory Honest Caveats:**
  1. **`M_1` Uncertainty Spans Massive NS to Lower Mass-Gap BH:** `M_1 = 0.94 M☉` (FLAME → **`M_2 = 2.27 M☉`** massive NS), `1.26` (GSP-Phot → `2.53`), `1.42–1.51` (StarHorse/FLAME_SPEC → **`2.66–2.70 M☉`**), `2.0–2.5` (MIST → **`3.08–3.40 M☉`** lower mass-gap BH).
  2. **Compact Multiples Remain Viable:** Absence of an obvious luminous single companion leaves compact inner binaries open. A coeval equal-mass twin (`M_2/2 < M_1`) requires `M_1 > 9 f(M)/(8 sin³ i) ≈ 1.26 M☉`: this fails at `M_1 = 0.94 M☉` (where a `2 × 1.14 M☉` F7V twin requires prior mass exchange) and passes at `M_1 = 1.42–1.51 M☉`, where equal twins require **`~1.33–1.35 M☉` each** (`F4V`, `l_G ≈ 0.016`).
  3. **Photometric Variability & Grazing Eclipses Remain Open:** Stage 1's overstated LPV-veto refutation, correlated-record pulsation significance, and eclipse-rejection claims are formally retracted. Grouping the `101` DR4 transits into **`56` independent visits (`gap > 1 d`)** yields Lomb-Scargle **`FAP = 0.512–0.621`**. The deepest `G`-band dip (`J2010 + 1863.6 d`) is **`48.5 mmag`** (record; **`47.5 mmag`** visit median; the `35.7–36.4 mmag` figure belonged to `RP`) occurring at projected separation `r_proj ≈ 56.4–57.9 R☉ ≈ R_1`. Monitoring BOTH the predicted conjunction (**`2028 May 17`**, `r_proj = 13.55 R☉`, `RV = -52.73 km/s`) and the historical-dip phase repeat (**`2028 May 27–28`**, `r_proj = 57.92 R☉`, `RV = -49.96 km/s`) with timing margins will settle the eclipse hypothesis cleanly.

---

### 4.2 Target 1 — `Gaia DR4 5865217647344332928` (`G5865`, `TIC 449775150`, Centaurus) → `LIKELY_HOT_COMPOSITE` *(Deprioritized for BH Follow-Up Pending Spectroscopy)*

Despite Gaia DR4 `nss_masses` reporting `m_1 = 5.83 M☉, m_2 = 7.52 ± 0.29 M☉, fluxratio = 0.002 ± 0.040` and `0/21` SB2 epochs, multiple lines of evidence point to a **likely hot composite**, substantially deprioritizing `G5865` as a BH candidate pending direct blue spectroscopy:

1. **Direct CDN77 Gaia DR4 `XpContinuousMeanSpectrum` (`bp_rchi2 = 1.69, 0/276` negative) — Clean Positive-Control Excess with Full Basis-Limitation Disclosure:**

| Band | `G5865` Norm. Flux | 15-Control Median | Ratio (`G5865`/Ctrl) | Controls w/ Negative Samples | Controls Exceeded by `G5865` |
|---|---:|---:|---:|---:|---:|
| `350–380 nm` | `0.01471` | `-0.00904` | *(invalid physical ratio)* | **`15/15`** | `15/15` |
| `380–405 nm` | `0.04209` | `0.00865` | `4.865×` *(caution: neg. controls)* | **`15/15`** | `15/15` |
| **`405–430 nm`** | **`0.08833`** | **`0.05403`** | **`1.635×`** | **`0/15` (CLEAN)** | **`15/15` (ALL!)** |
| **`430–460 nm`** | **`0.15319`** | **`0.12226`** | **`1.253×`** | **`0/15` (CLEAN)** | **`14/15`** |
| `540–560 nm` | `0.49771` | `0.48360` | `1.029×` | `0/15` | `10/15` |
| `840–870 nm` | `1.38617` | `1.44700` | `0.958×` | `0/15` | `6/15` |

   - **Methodological Disclosure:** Previous drafts divided the `380–405 nm` offset by the 15-star control spread and quoted an uncalibrated Gaussian significance; that Gaussian interpretation is retracted because all `15/15` comparison stars contain negative basis-function ringing below `405 nm` and the `591` reconstructed wavelength samples derive from only `106` correlated XP coefficients. Crucially, the qualitative excess **survives completely cleanly in `405–460 nm`** (`0/15` negative controls; `G5865` exceeds **every single one of the 15 comparison stars** at `1.635×` in `405–430 nm`, and `14/15` at `1.253×` in `430–460 nm`). In approximate correlated two-component fitting (`step3d`), `~888.5` of the `360–950 nm` `Δχ²` (`-1,772` at the **`10,500 K` grid minimum**, with `14,000 K` an illustrative alternative) originates from negative-control wavelengths, while restricting strictly to positive-control **`400–950 nm`** retains **`Δχ² ≈ 336–340`** (with `l_RVS < 3%`, naturally explaining `0/21` SB2s).
2. **Corroborating Photometry & Catalog Indicators:** Ground-based SkyMapper DR4 (`II/379/smssdr4`, `_r = 0.109"`, `ClassStar = 0.999`, `uPSF = 16.380, vPSF = 16.281, u - v = +0.100 mag`) independently supports excess blue light (while not by itself proving which dynamically bound component produces that light), alongside `-0.261 mag` empirical `(B-V)` excess (`N = 100`), DR3 `GSP-Phot` `6341 K` vs `GSP-Spec 4297 K`, and DR4 `ap_xp` `-0.73 dex` metallicity veiling.
3. **Official DR4 Parallax-Bias Astrometry (`-61.57 μas`):** Exact Step 5 verification at `M_1 = 5.83 M☉` (`s_al = 1.244, s_rv = 1.000`) yields dark `M_2 = 7.546 M☉`, while free companion light prefers **`l_G = 0.0851`**, **`M_2 = 7.798 M☉`**, **`Δχ² = -14.82`** (`l_G = 0.08` gives `-14.76`; an earlier `M_1 = 4.5` run gave `-15.08`). Pure astrometry carries an exact `ZP ↔ l_G` degeneracy (`(-61.58 μas, 0.0883) ≡ (-42.36 μas, 0.0300) ≡ (-33.03 μas, 0)`), and Gaia's `nss_epoch_flags` mask (`109 AL + 19 RV`) shifts the joint solution to `P = 1965.7 d, M_2 = 6.407, l_G = 7.49%`.
4. **Recommended Action:** Classify as a **likely hot composite, deprioritized for BH follow-up pending spectroscopy**. Retain the low-cost April–May 2027 periastron opportunity (`T_p = 2027-06-10`; `> 40 km/s` RV-branch split), extending blue wavelength coverage through **`>= 447.1 nm`** for `He I 4471 Å` + Balmer verification (using broadened secondary-template injection tests for any non-detection bound).

---

### 4.3 Target 4 — `HIP 54499` (`HD 96968`, `Gaia DR4 5340327877368469632`, `A8II/III` / `F3II`) → `DEPRIORITIZED_UNRESOLVED`

- **True Single Longer Period Strongly Survives (`P = 10.739 yr`):** Gaia DR4's `5.23 yr` (`1911 d`) NSS astrometric solution is definitively a half-period alias (`Δχ² = +6,310`; RV-only `χ² = 3318 → 31.36`).
- **Corrected Individual-Epoch HGCA Solution (Double-Propagation Reverted):** Reverting Stage 2's erroneous extra `(EpochGaia - 2016.0) * pm` shift (empirically refuted across `7,791` quiet HGCA stars by Codex) gives clean Step 5 parameters at official DR4 ZP `-56.28 μas`: **`P = 10.739 yr`**, **`i = 105.35°`**, `M_2(M_1 = 4.50) = 3.670 M☉`, and exact resolved conditional 3σ dark mass floors of **`3.562 M☉`** (`M_1 = 5.88`), **`3.079 M☉`** (`M_1 = 4.50`), and **`2.688 M☉`** (`M_1 = 3.50`) (eliminating Stage 1's invalid `3.766` endpoint value).
- **Mild Astrometric Luminous Preference — Spectroscopy Required:** At official DR4 ZP `-56.28 μas`, the clean individual-epoch light-ratio profile yields **`Δχ² = -6.18` (`l_G = 0.04`), `-7.67` (`l_G = 0.08`), `-6.44` (`l_G = 0.12`), `-3.85` (`l_G = 0.16`), `-0.70` (`l_G = 0.20`), `+7.34` (`l_G = 0.30`)**. This mild luminous preference (weaker than the biased `-11.5 to -14.1` value) alongside MK `A2–A8II` vs `GSP-Spec 6657 K` (`F3II`), `-0.67 dex` veiling, and `Δ(B-V) = -0.15 mag` does **not** constitute a definitive composite proof without direct spectroscopy; `HIP 54499` is therefore classified as **unresolved and deprioritized** (`2027` RV is nearly flat, `ΔRV = -0.07 km/s` over 6 months).

---

### 4.4 Target 2 — `HIP 50576` (`HD 89756`, `Gaia DR4 5258699275099407232`, `F0II`) → `DEPRIORITIZED_UNRESOLVED`

- Clean individual-epoch HGCA + `83` AL + `53` RVs (`0` SB2) converges to **`P = 7.91 yr`**, `e = 0.22`, `i = 160.6°` (`K35 p = 0.424`).
- Warm-start continuation at `M_1 = 6.23 M☉` (official DR4 ZP `-57.32 μas`) eliminates Stage 1's cold-start glitch and reveals a wide, nearly flat companion-light valley where mathematically acceptable luminous solutions span **`M_2 = 4.103 M☉` (`l_G = 0`, `Δχ² = 0`)**, `5.427` (`l_G = 0.10`, `-0.53`), `6.856` (`l_G = 0.20`, `+0.27`), and **`8.374 M☉ > M_1` (`l_G = 0.30`, `+1.11`)** (superseding our earlier dark-only mass-hierarchy statement).
- **Verdict:** *The orbital data place weak constraints on companion light. A conventional luminous companion remains viable, so HIP 50576 is deprioritized as a compact-remnant candidate.* (Retracted Stage 1's overstated UV companion contrast estimate and `log g = 1.84` vs `2.37` reconciliation claim.)

---

### 4.5 Targets 3, 6, and 7 (Unchanged)

- **Target 3 — `HIP 84142` (`5980638644387991680`) → `KILL_LOW_MASS`:** IPD `0.28` benign (`K35 p = 0.72`), `P = 31.6 yr`, `M_2 = 1.13–1.47 M☉` (3σ floor `0.90–1.05`).
- **Target 6 — `HIP 74305` (`5886622703508749440`) → `KILL_FALSE_POSITIVE`:** Known IUE `G5/6Ib + B4–B6.5V` composite (Parsons & Ake 1998) + `53` lockstep DR4 SB2 epochs (`P ≈ 43 yr, M_2 ≈ 4.3–4.8`).
- **Target 7 — `HIP 6690` (`2477338411938928896`) → `NEEDS_OBSERVATION`:** LAMOST `ObsID 56101129` `spId=1` 10× throughput drop prevented red saturation while wiping out `3700–4200 Å` (`94.9%` negative); plate ZP `-4.68 ± 4.87 km/s` shifts RV to `+14.45 ± 5.50 km/s` (`Δχ² = 0.00` vs APOGEE + DR4 + HGCA; `M_2 = 1.4 M☉` allowed, high-`e` `2.2–3.0 M☉` corner open to 1 modern RV).

---

## 5. Publication & 2027–2028 Follow-Up Outputs

- **Skydex PR #6 Draft (Staged Locally — NOT Pushed):** `outputs/publication/skydex_pr6_wave9a_g1970_and_impostors/finding.md` and `figure.webp`.
- **Actionable 2027–2028 Follow-Up Plan:** `outputs/publication/followup_plan_wave9a_2027.md` — Priority 1 northern spectroscopy & May 2028 dual-window (`May 17` conjunction + `May 27–28` historical-dip repeat) photometry of `G1970`, plus Priority 2 optional 15-min southern April–May 2027 control (`>= 447.1 nm`) on `G5865`.
