# Wave 6 Independent Hostile Red-Team Referee Audit — Tracks 6A & 6D

- **Audit Date:** `2026-12-19 UTC`
- **Role:** Independent Hostile Red-Team Referee (Zero-Trust Verification, Strictly Read-Only Audit, `$0.00` Paid API Spend)
- **Audited Tracks:**
  - **Track 6D:** `research/wave6_trackD.md` & `code/wave6/trackD/` (142-table ESA Gaia DR4 VOParquet XML & TAP audit `NEW-01`..`NEW-07` + `N = 5,164` DR3→DR4 scale-shift benchmark)
  - **Track 6A:** `research/wave6_trackA.md` & `code/wave6/trackA/` (Raw APOGEE DR17 pixel forensics, 3-visit SB2 limits, LAMOST DR12 MRS, 4-sector TESS asteroseismology, Gaia DR4 RVS Ca II IRT, and archive virginity for `472003196296355712` and `5788346533133183744`)
- **Verification Basis:** Independent Python re-parsing of all `142` cached `.xml` headers (`xml.etree.ElementTree` + `astropy.io.votable`), direct Parquet/FITS re-analysis of all cached data, visual inspection of all `6` diagnostic figures, plus targeted read-only live spot checks against `cosmos.esa.int/web/gaia/dr4-known-issues`, `gea.esac.esa.int/tap-server/tap`, and SDSS DR17 (`skyserver.sdss.org` / `dr17.sdss.org`, fetching 3 real F7V/G2V/K1V `aspcapStar` spectra).

---

## Executive Verdict Scorecard (Release Gate)

### Track 6D — ESA Gaia DR4 Archive-Wide Audit (`OVERALL: HOLD SECTION 4; PUBLISH_WITH_FIXES FOR NEW-01..NEW-07`)

| Component | Verdict | Key Audit Finding |
| :--- | :---: | :--- |
| **`NEW-01`** (3 XML-crashing tables, `7,956,211` rows) | **PUBLISH** | 100% verified (`ElementTree` + `astropy.io.votable` crash at exact lines/cols `L353:10` & `L82:78`); 0 false positives across 142 XMLs; confirmed absent on live ESA Known Issues. |
| **`NEW-02`** (`ApEmission` `unit="mm"` vs `nm`, `32.71M` vals) | **PUBLISH_WITH_FIXES** | 100% real upstream in ESA TAP + XML; empirical nm parity confirmed. **Fix:** Markdown table `p05–p95` numbers disagree slightly with `empirical_verification_part2.json`. |
| **`NEW-03`** (`VariMicrolensing` triple `<TIMESYS>` + `+5,197.5 d`) | **PUBLISH_WITH_FIXES** | 100% real; `<DESCRIPTION>` does NOT mention `JD - 2450000`. **Fix:** `fig1` Panel D plots only `8` dots while legend says `N=64`; clarify `51.6%` exact match is vs `p1_tmax` (`17.2%` vs `p2_tmax`). |
| **`NEW-04a/b`** (`10/10` orbital tables + `+6,722 yr` full-JD + `?ISOTime'`) | **PUBLISH_WITH_FIXES** | 100% real on XML, cached PV Parquets, and live ESA TAP (`GbotObservation` `max_jd = 2458795.62`, not `2458800.xxx`). **Fix:** Persist `GbotObservation` empirical JSON; fix `fig1` Panel B `20.2` vs `20.3 mas` rounding; note `t0_rv2..4` have 0 full-JD rows. |
| **`NEW-05`** (`AllSourceRvs` `km.s**-1` on `stat.snr`, `38.69M` rows) | **PUBLISH** | 100% verified in XML, ESA TAP, and shard stats (`med=1.180`); absent on live ESA Known Issues. |
| **`NEW-06`** (`VariAgn` slopes `unit="mag"`, `1.97M` rows) | **PUBLISH_WITH_FIXES** | 100% verified in XML, ESA TAP, and live ESA TAP empirical query. **Fix:** `empirical_verification_results.json` was never saved on disk — persist empirical stats so offline verifier covers `NEW-06`. |
| **`NEW-07`** (`GumSn`, `SsoObservation`, `CommandedScanLaw`) | **PUBLISH_WITH_FIXES** | 100% verified in XML and live ESA TAP (`GumSn` `4,862` rows `[-20, +106] d`, `SsoObservation` `88.93 s`, `CommandedScanLaw` `±362.9 s`). **Fix:** Persist empirical JSON & add assertion to `verify_all_trackD_findings.py` (currently untested!). |
| **DR3→DR4 Scale-Shift Benchmark (`N = 5,164`)** | **HOLD** | **MAJOR SQL SKY-SAMPLING BIAS:** Bright `N=1,500` sample lacked `ORDER BY random_index` and landed **`86.7%` in a single HEALPix-0 pixel (`hp0=3`, 0% Southern sky)**, understating bright `G<13` `DR4>0.15` false-blend rate by **`4.3×`** (`10.7%` vs true live all-sky **`46.5%`**; ratio `4.69×` vs **`6.66×`**) and creating a fake cliff at `G=13` in `fig2` Panel B! Also 3 duplicate `source_id`s (`5,161` unique), meaningless `1.48×` ratio on signed `[M/H]`, undisclosed `N_pos=285/1500` on `aen`, and column-count typo (`63+17` vs `63+20` vs `60+20`). |

---

### Track 6A — Raw APOGEE / LAMOST / TESS / RVS Forensics (`OVERALL: HOLD SECTION 2 & KILL [C/N] CLOCK; PUBLISH_WITH_FIXES ELSEWHERE`)

| Sub-Claim | Verdict | Key Audit Finding |
| :--- | :---: | :--- |
| **6A-1a: APOGEE FERRE Failure (`v sin i = 7.85`, `14.1×` Mg I drop, `Ti II`, `V I`)** | **PUBLISH_WITH_FIXES** | Core raw-pixel proof (`313.4 → 22.2` Mg I drop, `Ti II` gravity meter, `V I` crush) is 100% genuine. **Fixes:** Correct physical explanation of APOGEE `7.85` vs Gaia `13.5 km/s` (macroturbulence + Frémat+23 low-`vsini` floor + differential vs twin, not raw `R`); fix `SNR ≈ 427` vs header `418.1`; fix `fig01` Panel A legend overlap. |
| **6A-1b: "Bonus `[C/N]` Mass Clock" (`[C/N] ≈ 0.00 → M1 ~ 1.1–1.6 M_sun`)** | **KILL** | **FALSIFIED ON TRACK 6A'S OWN DATA:** In `controls_manifest.json` (`N=100`) & `clean_controls_manifest.json` (`N=500`), `VMICRO_WARN` inflates `[C/N]` by **`+0.154 dex` (`p = 2.1×10^-4`)** (`+0.270 dex` vs slow clean giants: `-0.223 → +0.047`). Target #1's `[C/N] = -0.008` is a `VMICRO_WARN` FERRE artifact! |
| **6A-2: `[Ce/Fe]` Artifact (`+0.22/+0.276 → true +0.06–0.10`)** | **PUBLISH_WITH_FIXES** | Exact Cunha+17 vacuum wavelengths, `66%` `logg` bias, zero excess on CO-free `16599.71`/`16727.08 Å`, and `+0.167 dex` `VMICRO_WARN` shift are REAL. **Fix:** Stop hiding Track 6A's own linear regressions (`+0.196 ± 0.107` 6-twin, `+0.16 dex` `logg≈2.5` printed in `fig02` Panel D!); explain `15789 Å` CO/CN blend & `CeRich32` `[Fe/H]=-0.16`, quote honest range `~+0.00 to +0.16 dex`. |
| **6A-3: 3-Visit APOGEE SB2 Subtraction (`7.6–10.7σ` kill of F7V+F7V; K1V+K1V below floor)** | **KILL (F7V kill) / HOLD (Sec 2)** | **CRITICAL INVERSE-CRIME TEMPLATE BUG:** Injecting a REAL APOGEE DR17 F7V (`2M17072526+3303483`, 6200 K) at `f_H=2.42%` into Target #1's `V2-V3` gives **`2.14σ`** under Track 6A's `0.70×` giant filter (`3.5×` overstated!) and only **`2.98σ` single (`2.24σ` at `vsini=15`)** even with an optimal F7V filter! Plus `0%` V2-V3 phase sensitivity at `P_in ≈ 11, 22 d` and `P_in ≥ 200 d`, a `5.6σ` residual at `-26 km/s`, and backwards fiber-LSF ordering. *(Note: `0.85+0.85 K1V+K1V` at `1.74σ` optimal IS genuinely below floor, and CCF bisectors `<0.02 km/s` are clean.)* |
| **6A-4a: Raw LAMOST DR12 MRS (`Hα` quiet, `EW(Li I) < 25 mÅ`)** | **PUBLISH** | 100% verified on raw FITS (`obsid=953501140`, `SNR_R=89.3`, `Hα core=0.285`, `Li I = 12.5 ± 4.2 mÅ` blended with Fe I `6709.29 Å`). Minor note: mention `rv_ha = +21.1` vs `+15.5 km/s` (`0.12 Å`, sub-resolution at `R=7,500`). |
| **6A-4b: 4-Sector TESS Oscillation Suppression (`5.21–6.29σ`)** | **PUBLISH_WITH_FIXES** | Null detection & Huber+11 scaling relation verified sound, **BUT `CROWDSAP` was `NaN` and never checked!** Live Gaia DR4 `r ≤ 42"–52.5"` aperture sum gives `CROWDSAP = 0.835–0.901` (`c^2 = 0.697–0.811`), lowering rejections to **`4.67–5.29σ` (`1.25 M_sun`), `3.89–4.40σ` (`1.50 M_sun`), and `2.21–2.67σ` (`1.75 M_sun`, <3σ!)**. Also fix fake `flux == sap_flux` "QLP vs SAP" check and note unequal sector noise floors & `b2 = 29.85 uHz` degeneracy. |
| **6A-5: Target #2 DR4 RVS Ca II IRT & Multi-Archive Virginity** | **PUBLISH_WITH_FIXES** | **Ca II IRT 100% VINDICATED** by live official `gaiadr4.ap_emission` (`activityindex = +0.01982 ± 0.00035 nm`, `+56.6σ`) and high-SNR (`SNR≥60`) fixed-`vsini` controls (`+0.0182 nm`, `4/4` positive). **Fixes:** Remove `extra_vsini = 30 km/s` noise-smoothing wall bug on 8/15 low-SNR controls; cite `gaiadr4.ap_emission`; remove inaccurate `"100% HTTP-200"` claim (`SIMBAD_ASCII` returned `HTTP 404` on both targets). |

---

## Part A — Detailed Hostile Audit of Track 6D (142-Table ESA Gaia DR4 Audit)

### A.1 Independent Verification of `NEW-01` through `NEW-07` & Live ESA Known Issues Cross-Check

We independently parsed all `142` cached VOParquet XML headers in `code/wave6/trackD/xml_headers/` using both `xml.etree.ElementTree.fromstring()` and `astropy.io.votable.parse(..., verify="warn")`, audited the live `https://www.cosmos.esa.int/web/gaia/dr4-known-issues` page (`HTTP 200`, `141,576 bytes` on `2026-12-19 UTC`), and queried live `https://gea.esac.esa.int/tap-server/tap` for every defect lacking a saved offline empirical JSON.

- **Non-Duplication Against Live ESA Known Issues (`VERIFIED 100%`):** None of `NEW-01` through `NEW-07` (nor Wave 4's `T0-01` orbital bugs) appear on ESA's live `dr4-known-issues` page. Although the table names `nss_acceleration_astro`, `ap_emission`, and `vari_microlensing` appear on that page, they refer exclusively to unrelated issues (missing `JerkColour` parallaxes in `gaia_source`, missing ESP-ELS pre-selection targets, and zero `paczynski` formal errors).
- **Archive Structural Invariants (`VERIFIED 100%`):** Total columns across `archive_142_tables_audit.csv` = `6,076` (`5,949` `<FIELD>`s across `139` parseable XMLs + `127` across the 3 crashing XMLs). Exactly `35` tables declare `<TIMESYS>`, and all `35` declare the single identical tag `ID="ref_JD_BARYCENTRIC" timeorigin="2455197.5" timescale="TCB" refposition="BARYCENTER"` (`66` bound `<FIELD>`s). Every `<COOSYS>` carries `epoch="2017.5"`.

#### Detailed Defect-by-Defect Findings

1. **`NEW-01` (`NssAccelerationAstro`, `NssAccelerationAstroSupp`, `GravLensInputList`) — `PUBLISH`:**
   - Independently reproduced exact hard parse crashes on exactly `3 / 142` XMLs:
     - `Non-single_stars__NssAccelerationAstro.xml` & `NssAccelerationAstroSupp.xml`: `ElementTree` → `ParseError: mismatched tag: line 353, column 10`; `astropy.io.votable` → `ValueError: 353:10: mismatched tag` (verbatim L352: `Fcms / <Fg> flux factor` inside `<FIELD name="flux_factor_cms_vim">`).
     - `Extra-galactic__GravLensInputList.xml`: `ElementTree` → `ParseError: not well-formed (invalid token): line 82, column 78`; `astropy.io.votable` → `ValueError: 82:78: not well-formed (invalid token)` (verbatim L82: `\citep{2021A&A...656A..51G}`).
   - Zero false positives; official ESA TAP row counts (`3,365,947 + 6,888 + 4,583,376 = 7,956,211`) verified in `esa_tap_final_checks.json`.

2. **`NEW-02` (`ApEmission` `unit="mm"` vs `nm`) — `PUBLISH_WITH_FIXES`:**
   - Confirmed across all `6,076` archive columns that `unit="mm"` occurs exclusively on `activityindex_t2_{spec,phot,espcs}_uncertainty` in `ApEmission` (verified identically in XML and live ESA TAP `tap_schema.columns`). All 6 `t1`/`t3` counterparts declare `unit="nm"`. All 9 uncertainty columns also omit `stat.error;` from `ucd="spect.index"`.
   - Empirical shard values (`empirical_verification_part2.json`) prove `t2` sits at `0.96×–0.98×` of `t1`/`t3` in `nm` (`med = 0.001642` spec, `0.007658` phot). Total populated values verified (`2,394,941 + 19,707,504 + 10,606,022 = 32,708,467`).
   - **Required Fix (Minor):** In `wave6_trackD.md` lines 89–94, the `p05–p95` ranges (`0.000370–0.00380`, `0.000350–0.00368`, `0.00105–0.0176`, etc.) do not match `empirical_verification_part2.json` (`0.000452–0.00374`, `0.000410–0.00365`, `0.00108–0.0173`, `0.00102–0.0172`, `0.00107–0.0177`) even though medians match identically. Reconcile the table with the JSON.

3. **`NEW-03` (`VariMicrolensing` Triple `<TIMESYS>` Bug + `+5,197.5 d` Origin Split) — `PUBLISH_WITH_FIXES`:**
   - Confirmed verbatim in `Variability__VariMicrolensing.xml`: `paczynski{0,1,2}_te` ("Event timescale") bind `ref="ref_JD_BARYCENTRIC"` (`2455197.5`) with `ucd="time.epoch"`; `paczynski{0,1,2}_tmax` omit `ref=`; and `paczynski2_t0_parallax` has `<DESCRIPTION>Moment of time for which the geocentric parallax model was calculated</DESCRIPTION>` — **zero mention of `JD - 2,450,000.0`** — with `ref=None`.
   - Archive-wide ESA TAP (`1,360 / 1,360` rows: `t0_parallax - p2_tmax ∈ [+4,544.51, +5,682.68] d`) and `N = 64` shard rows (`median = +5,197.500000 d`) prove the `JD - 2450000.0` convention unequivocally.
   - **Required Fixes:** (i) In `fig1_archive_defects_overview.png` Panel D (`verify_all_trackD_findings.py:364–366`), only **8** sample points (`ml_s["samples"]`) are scattered while the legend labels them `"Sampled events (N=64 across 3 shards; 1,360 archive-wide)"` — relabel accurately or plot all 64 points; (ii) clarify in Section 2.3 that `51.6%` exact `< 0.001 d` agreement is for `t0_parallax - p1_tmax` (`17.2%` for `p2_tmax`).

4. **`NEW-04a/b` (`10/10` Orbital Tables + `+6,722 yr` Full-JD Double-Offset + `"?ISOTime'"`) — `PUBLISH_WITH_FIXES`:**
   - Directly verified all 4 XMLs and all 3 cached PV Parquets (`ResolvedPairOrbit` `480` rows, `RvConstrainedSingleSystems` `546` rows, `RvConstrainedMultipleSystems` `165` primary / `88` secondary rows):
     - Confirmed `RvConstrainedSingleSystems` binds BOTH `t_periastron` (`J2017.5`, `544/545` in `[-P/2, +P/2]`, internal phase `med|Δφ| = 0.00836` vs `0.24727` for `J2010.0` across `N = 387`) AND `t0_rv` (`388` full-JD rows `~2,454,606` + `158` literal `0.0` sentinels) to `ref="ref_JD_BARYCENTRIC"` (`2455197.5`).
     - Confirmed all `9` negative `m2_lower` rows down to `-9.2073 × 10^16 M_Jup` and `1` overflow `t_periastron = +1,055,335,040.0 d` (`source_id = 5300239064919282816`).
     - Confirmed `RvConstrainedMultipleSystems` (`N = 111`, `med|Δφ| = 0.00284` under `J2017.5` vs `0.26993` under `J2010.0`). Note that `t0_rv2` has `2` literal `0.0` rows and `0` full-JD rows (`t0_rv3/4` are all null), though all 4 carry the erroneous `ref="ref_JD_BARYCENTRIC"` binding.
     - Confirmed `GbotObservation` XML (`obs_time_jd` bound to `2455197.5`; `obs_time_iso` has `unit="?ISOTime'"` crashing `astropy.units` VOUnit while ESA TAP has `'ISOTime'`). Live ESA TAP verified `6,226` rows with `obs_time_jd ∈ [2456854.60110346, 2458795.61639482]` (note: `wave6_trackD.md:159` wrote `2458800.xxx` instead of `2458795.62`).
     - Note on `ResolvedPairOrbit`: `esa_tap_bright_and_rpo.py:122` took `min(hypot(obs-p), hypot(obs+p))` per pair to tolerate `±180°` primary/secondary `ω` convention; still, the `7.9×` collapse (`20.25 mas` vs `159.49 mas`) across 21 eccentric pairs is unmistakable (`~20 mas` floor reflects nonlinear orbital motion vs Gaia's 5-parameter linear `gaia_source` mean position).
   - **Required Fixes:** (i) Persist `GbotObservation` empirical evidence on disk (currently missing because `empirical_verification_results.json` was never written) and correct `2458800.xxx → 2458795.62`; (ii) fix `fig1` Panel B rounding inconsistency (`med=20.2 mas` box label via IEEE round-to-even vs `20.3 mas` title and `20.25 mas` text); (iii) clarify `t0_rv2..4` have 0 populated full-JD rows.

5. **`NEW-05` (`AllSourceRvs` `scan_angle_signal_significance` `unit="km.s**-1"`, `38,692,178` rows) — `PUBLISH`:**
   - 100% verified in XML, live ESA TAP (`tap_schema.columns` + exact count `38,692,178`), and `empirical_verification_part2.json` (`N=47,850`, `min=0.00557`, `med=1.180`, `max=38.38`). Both UCD defects (`pos.posAng` on `scan_angle_signal_amplitude`; `stat.error;spect.dopplerVeloc.opt;em.opt.I` on `grvs_mag_amplitude_robust`) verified identically in XML and TAP.

6. **`NEW-06` (`VariAgn` Slopes `unit="mag"`, `1,966,371` rows) — `PUBLISH_WITH_FIXES`:**
   - XML and ESA TAP defects 100% verified (`unit="mag"`, `ucd="phot.mag"` on both `linear_trend` and `max_slope`, `1,966,371` populated rows). Live ESA TAP independently verified archive-wide distributions (`linear_trend ∈ [-0.00235, +0.00252]`, `max_slope ∈ [0.00174, 23.365]`, `avg = 1.534`).
   - **Required Fix (Reproducibility Gap):** `code/wave6/trackD/empirical_verification_results.json` (which `verify_empirical_rows.py` was supposed to save) **does not exist on disk**, leaving Section 2.6's cited shard stats (`[-0.001044, +0.000809]`, `N=8,729`) unbacked by any cached file. Persist an offline JSON/Parquet cache for `NEW-06`.

7. **`NEW-07` (`GumSn`, `SsoObservation`, `CommandedScanLaw`) — `PUBLISH_WITH_FIXES`:**
   - All three XML `<TIMESYS>` defects verified verbatim (`GumSn.epoch` = `"Time since the explosion"` bound to `J2010.0`; `SsoObservation.epoch_utc` = `"Gaiacentric TCB epoch converted to UTC"` & `epoch` = `"Gaiacentric epoch TCB(Gaia)"` bound to `TCB BARYCENTER`; `CommandedScanLaw.jd_time` = `"TCB at Gaia"` bound to `BARYCENTER`).
   - Live ESA TAP independently verified all three empirically: `GumSn` has `4,862` archive rows with `epoch ∈ [-20.0, +106.0] d` (`avg = +38.48 d`); `SsoObservation` (`N=5,000`) has `epoch - epoch_utc ∈ [85.56, 90.25] s` (`med = 88.93 s`); `CommandedScanLaw` (`N=5,000`) has `bjd_fov1 - jd_time ∈ [-362.87, +362.90] s`.
   - **Required Fix (Reproducibility Gap):** Zero empirical data for `NEW-07` exists on disk (`empirical_verification_results.json` is missing), and `verify_all_trackD_findings.py` contains **zero assertions** testing `NEW-07`. Persist the empirical cache and add a `NEW-07` assertion.

### A.2 CRITICAL CATCH on Track 6D Section 4 (`N = 5,164` DR3→DR4 Scale-Shift Audit) — **HOLD**

Direct inspection of `cache/dr3_dr4_clean_matched.parquet` (`3,664` rows) and `cache/dr3_dr4_bright_extra_clean.parquet` (`1,500` rows) exposed **five concrete errors**, led by a **severe SQL sky-sampling bias**:

1. **Severe Regional Sky Bias in `Bright Clean (N = 1,500)` (`4.3×` Understatement of Bright False-Blend Rate!):**
   - `esa_tap_bright_and_rpo.py:146,180` ran `SELECT TOP 1500 ... WHERE g4.random_index < 15000000 AND ...` **without `ORDER BY g4.random_index`**. PostgreSQL scanned in `source_id` order and returned **`1,301 / 1,500` (`86.7%`) stars from a SINGLE HEALPix level-0 pixel (`hp0 = 3`, Northern sky / NEP)**, `196` from `hp0 = 0`, `3` from `hp0 = 1–2`, and **`0` stars from the entire Southern sky (`hp0 = 4..11`)**!
   - Why this matters physically: `hp0 = 3` (high ecliptic latitude near the NEP) has far denser, more uniform Gaia scan-angle coverage and **`~2.8×` lower** `ipd_gof_harmonic_amplitude` than the rest of the sky (verified inside `dr3_dr4_clean_matched.parquet`: `DR4 > 0.15 = 6.7%` in `hp0 = 3` vs `18.8%` in `hp0 ≠ 3`).
   - **Live All-Sky Verification (`N = 600` bright clean `G ∈ [7, 13]` + `N = 400` `G ∈ [13, 14]`, `12/12` HEALPix pixels):**
     - **Track 6D (`hp0 = 3`-biased `N=1,500`):** `med3 = 0.0129 → med4 = 0.0579`, `pw_rat = 4.69×`, **`DR4 > 0.15 = 10.7%`**.
     - **TRUE All-Sky `G ∈ [7, 13]` (`N=600`, `12/12` HEALPix):** `med3 = 0.0203 → med4 = 0.1347`, **`pw_rat = 6.66×`**, `DR3 > 0.15 = 0.2%`, **`DR4 > 0.15 = 46.5%`** (`19.8%` inside `hp0=3`, **`51.0%`** outside `hp0=3`)!
     - **TRUE All-Sky `G ∈ [13, 14]` (`N=400`, omitted by Track 6D!):** `med3 = 0.0203 → med4 = 0.0703`, **`pw_rat = 3.47×`**, **`DR4 > 0.15 = 19.0%`**!
   - **Consequence:** The bizarre downward cliff at `G < 13` in `fig2_dr3_dr4_scale_shifts.png` Panel B (`10.5%` at `G=12.75` jumping up to `20.8%` at `G=15`) is **100% an artifact of the `hp0 = 3` SQL bug**! In reality, there is a **sharp `2.5×` upward step at Gaia's `G = 13` 2D/1D CCD window-class boundary**, with **nearly HALF (`46.5%`) of all clean bright 2D-window stars (`G < 13`, `RUWE < 1.2`) in Gaia DR4 failing the classic DR3 `> 0.15` blend cut**!
2. **Duplicate Star Double-Count (`3` Overlapping Stars):** `dr3_dr4_clean_matched.parquet` (`3,664`) and `dr3_dr4_bright_extra_clean.parquet` (`1,500`) share `3` identical `source_id`s (`5,161` unique stars, not `5,164`).
3. **Meaningless `1.48×` Ratio on Signed `[M/H]`:** `mh` (`med_dr3 = -0.775`, `med_dr4 = -0.061`) is negative for `~90%` of stars; the reported `1.48×` ratio in Section 4.2 was computed only on the `142 / 1,506` (`9.4%`) metal-rich stars with `mh > 0` in both releases. Report only the additive `+0.655 dex` shift.
4. **Undisclosed Zero-Inflation on `astrometric_excess_noise`:** `med_dr4 = 0.000`; the reported `0.164×` ratio used only the `285 / 1,500` (`19%`) positive-in-both stars. Disclose `N_pos = 285/1500` (and `81%` exact zero in DR4).
5. **Column-Count Typo Across Report:** Line 5 claims `80` (`63 GaiaSource + 17 extra`), lines 236–237 claim `63 + 20 = 83`, while `dr3_dr4_scale_shifts_summary.csv` actually has **`80` rows = `60` All-Sky + `20` Bright** (`71` distinct columns with `9` audited in both samples).
- **Verified Clean in Section 4:** `vbroad_error` (`0.221×`, `N=478`, `med 3.161 → 0.658 km/s`, `ρ = 0.898`), `vbroad` (`1.015×`), `ag` (`1.95×`), `ebpminrp` (`1.81×`), `distance_gspphot` (`1.67×`), and `activityindex` (`+0.00571 nm`) all reproduce identically from the cached Parquets.

**Action Required Before Publishing Track 6D:** Re-fetch a truly all-sky (`12/12` HEALPix, `ORDER BY g4.random_index`) `G ∈ [7, 13]` + `[13, 14]` bright clean sample, fix items 2–5, regenerate `fig2` and Section 4, and persist the missing `NEW-04b/06/07` empirical JSON + verifier assertions.

---

## Part B — Detailed Hostile Audit of Track 6A (Raw APOGEE / LAMOST / TESS / RVS Forensics)

### B.1 Raw APOGEE DR17 Pixel Forensics (`6A-1a`: **PUBLISH_WITH_FIXES**; `6A-1b [C/N] Clock`: **KILL**)

- **Verified Genuine Raw Data & Core Physics:** We directly inspected `apStar-dr17-2M04253116+6036061.fits` (`RA=66.379853, DEC=+60.601704, NVISITS=3, SNR=418.1`), `aspcapStar-dr17-2M04253116+6036061.fits` (`FPARAM=[4613.2, 2.9092, -0.5179, -0.0282, +0.0864, +0.0942, ...]`, `v_micro = 0.3035 km/s`), and all 8 real DR17 control FITS files.
  - `v sin i = 7.85 ± 0.83 km/s` (4 slow twins) and `14.1×` Mg I triplet `rchi2(photon)` collapse (`313.4 → 22.2` with broadened `logg=2.48` twin `2M07483360+4342097`) are completely real and reproducible.
  - `Ti II 15878.18 Å` gravity meter (`EW = 74.0 mÅ` vs FERRE `43.3 mÅ` vs `g=2.48` twin `58.2 mÅ`) and `V I 15929.16 Å` (`6.5 mÅ` vs FERRE `13.0 mÅ`) hold robustly under both Track 6A's `p88` continuum and our independent linear left-right sideband continuum (`Ti II`: `74.1` vs `40.1` vs `58.3 mÅ`, `core/lin = 0.9207` vs `0.9505` vs `0.9308`).
- **Required Fixes on `6A-1a`:**
  1. **Correct the APOGEE (`7.85–10.3 km/s`) vs Gaia DR4 (`vsini_deconv = 13.5 km/s`) physical explanation:** Line 58 attributes the lower APOGEE value simply to *"APOGEE's 2× higher resolving power `R=22,500` vs `11,500`"*. Properly deconvolved `v sin i` does not scale inversely with `R`; the real reasons are (a) Gaia `vbroad` aggregates rotation + macroturbulence (`ζ_RT ~ 4–6 km/s`) and exhibits a documented `+2 to +5 km/s` upward floor/bias below `15 km/s` at `R = 11,500` (Frémat+ 2023), while (b) APOGEE's `7.85 km/s` is a *differential* broadening kernel above slow-rotating giant twins that already include `v_macro ~ 4 km/s` and `v sin i ~ 2–3 km/s` (quadrature total `~8.2–10.3 km/s`).
  2. Fix `SNR ≈ 427` (line 15) vs `apStar` HDU0 header `SNR = 418.1` (`fig01` Panel A correctly prints `SNR=418`).
  3. Fix `fig01_apogee_ferre_failure_anatomy.png` Panel A where the legend box overlaps the `"15745v"` text annotation.
- **KILL — "Bonus `[C/N]` Mass Clock" (`wave6_trackA.md` Lines 18, 71, 191):**
  - Track 6A took `[C/M] = +0.086`, `[N/M] = +0.094` (`[C/N] ≈ 0.00`) straight from Target #1's **broken `VMICRO_WARN` FERRE `FPARAM` fit** and claimed this independently favors a low-mass (`1.1–1.6 M_sun`) giant under Martig+ (2016) / Ness+ (2016).
  - **Direct Falsification Using Track 6A's Own Rotator Tables:**
    - In `controls_manifest.json` (`N=100` high-SNR rotators): clean `flag=0` rotators (`N=81`) have `med [C/N] = -0.205` (`[C/Fe] = -0.032, [N/Fe] = +0.188`), whereas `VMICRO_WARN` rotators (`N=18`) have **`med [C/N] = -0.051`** (`[C/Fe] = +0.079, [N/Fe] = +0.148`) — a systematic **`+0.154 dex` `[C/N]` inflation (`Mann-Whitney p = 2.1 × 10^-4`)**, driven by `+0.111 dex` `[C/Fe]` inflation (`p = 3.3 × 10^-6`) and `-0.040 dex` `[N/Fe]` suppression (`p = 0.047`)!
    - In `clean_controls_manifest.json` (`rotator_pop_500`): `slow flag=0` (`N=110`) has `med [C/N] = -0.223`, `fast flag=0` (`N=31`) has `-0.151`, and **`fast VMICRO_WARN` (`N=14`) jumps to `med [C/N] = +0.047`** (`+0.270 dex` bias!).
  - Target #1's `[C/N] = -0.008` sits squarely on the `VMICRO_WARN` systematic-bias locus. Removing the bias restores normal field-giant `[C/N] ≈ -0.20 to -0.28`. **Delete this claim completely.**

### B.2 Empirical `[Ce/Fe]` Verdict (`6A-2`: **PUBLISH_WITH_FIXES**)

- **Verified Sound:** All 7 Cunha+ (2017, ApJ 844, 145) Ce II air→vacuum Ciddor (1996) wavelengths are exact (`15281.83, 15789.06, 15962.76, 15981.49, 16380.95, 16599.71, 16727.08 Å`). The `log g` ionization effect (`+38.2 mÅ` of `+57.9 mÅ` from `logg=2.82 → 2.48`), the zero excess on the two cleanest CO-free Ce II lines (`16599.71 Å`: `47.0 vs 47.1 mÅ` `p88`, `40.1 vs 44.4 mÅ` `lin_LR`; `16727.08 Å`: `44.5 vs 43.7 mÅ` `p88`, `37.1 vs 37.9 mÅ` `lin_LR`), and the `+0.167 dex` `VMICRO_WARN` population shift (`p = 8.3 × 10^-4`) are all completely verified.
- **Required Fix (Disclosure & Cherry-Picking Correction):** Track 6A's text exclusively quotes `true [Ce/Fe] ≈ +0.06 to +0.10 dex` while **omitting its own formal stacked linear regressions** stored in `apogee_forensics_results.json` (`primary3` 6-twin fit: **`+0.196 ± 0.107 dex`**; `all6` 6-twin fit: **`+0.184 ± 0.108 dex`**) and contradicting its own `fig02` Panel D legend (`log g ≈ 2.5 fit: Target -> +0.16 dex; +0.06 vs g=2.48`). Explain transparently why the 3-line fit yields `+0.16 dex` (`CeRich32` has lower `[Fe/H] = -0.16`, depressing CO/CN-blended `15789.06 Å` to `88.6 mÅ` and flattening the slope), while CO-free `16599.71`/`16727.08 Å` sit at solar `~0.00 dex`. Conclude honestly: `[Ce/Fe]_true ≈ +0.00 to +0.16 dex` (best CO-free estimate `~0.00–+0.08 dex`, ruling out strong AGB enhancement `> +0.25–0.30 dex`, awaiting optical Ba II/La II/Ce II).

### B.3 CRITICAL CATCH on 3-Visit APOGEE SB2 Subtraction (`6A-3`: **KILL F7V Kill Claim / HOLD Section 2**)

Track 6A claims `V2 - V3` independently kills `1.21+1.21 F7V+F7V` (`f_H = 2.42%`/★) at **`7.6σ` single / `10.7σ` pair (`5.3σ` even at `vsini = 15 km/s`)** for `|Δv_in| ≥ 25 km/s`. **We falsified this claim directly with real APOGEE DR17 dwarf spectra and an orbital-phase Monte Carlo:**

1. **Critical Inverse-Crime Template Bug (`3.5×` SNR Overestimate on F7V!):**
   - `refine_partB_and_rvs.py:57` synthesized and matched-filtered ALL companion hypotheses (`F7V`, `G2V`, `K1V`) using the exact same giant-derived template `t_abs_k = 0.70 × (1 - ferre_mod_4690K)`!
   - A `4690 K` red giant's H-band spectrum (even outside the 6 narrow CO bandheads) is blanketed by CN/OH molecular lines and deep low-excitation neutral lines that vanish in a `6250 K` F7V dwarf (whose H-band has weak metallic lines + broad Brackett hydrogen wings).
   - **Direct Empirical Test on Target #1's Exact `V2 - V3` Spectrum Using Real APOGEE DR17 Dwarf `aspcapStar` Spectra (`SNR > 200`, `aspcapflag = 0`):**

| Companion (`M_H`, $f_H$/★) | Real APOGEE DR17 Dwarf Used | Track 6A Claim (`0.70×` Giant) | Actual SNR w/ Track 6A K-Filter | Actual SNR w/ **Optimal Real-Dwarf Filter** (`|Δv|≥25` / `|Δv|≥35`) | Spun-Up (`vsini=15`) Optimal Filter |
| :--- | :--- | :---: | :---: | :---: | :---: |
| **`1.21+1.21 F7V+F7V`** (`2.42%`) | `2M17072526+3303483` (`6200 K, g=4.27`) | **`7.6σ` (1★) / `10.7σ` (pair) / `5.3σ` (r15)** | **`2.14σ`** (`3.5×` overstated!) | **`2.98σ`** / `3.30σ` (`std=0.734%`, `4.2σ` ideal pair) | **`2.24σ`** (`std=0.915%`) |
| **`1.00+1.00 G2V+G2V`** (`1.14%`) | `2M15103423+0803253` (`5829 K, g=4.43`) | `3.3σ` / `4.7σ` / `2.1σ` | **`1.46σ`** (`2.3×` overstated!) | **`2.29σ`** / `2.51σ` (`std=0.495%`) | **`1.68σ`** |
| **`0.85+0.85 K1V+K1V`** (`0.58%`) | `2M11213739+5420497` (`5220 K, g=4.54`) | `1.4σ` / `2.0σ` / `0.7σ` | **`0.90σ`** | **`1.74σ`** / `1.90σ` (`std=0.339%`) | **`1.38σ`** |

   - Even with an optimal F7V matched filter at ideal opposite quadrature, a single F7V companion is only **`2.98σ`** (`2.24σ` for a realistic spun-up `vsini = 15 km/s` F7V — well below a `5σ` kill!), because an F7V template suffers `2.6×` higher null CCF noise (`0.734%` vs `0.287%`) than a dense giant template.

2. **3-Epoch 26-Day Orbital-Phase Blind Spots (`MJD 57324.36, 57328.38, 57350.31`):**
   - Running a `20,000`-orbit isotropic Monte Carlo of a `1.21+1.21 M_sun` circular inner binary (with outer-orbit barycentric offset `v_rel_bary ≈ -17.5 km/s` at apastron $\phi = 0.46$):
     - **`P_in = 11.0 d` or `22.0 d` (aliasing `Δt_23 = 21.93 d`):** `V2 - V3` detects **`0.0%`** of orbits!
     - **`P_in = 100 d`:** `V2 - V3` has `≥1` star moving `≥20 km/s` & reaching `|v|≥30 km/s` in only **`49.0%`** of orbits (`10.3%` both stars; `0.0%` ideal opposite quadrature `(+v0, -v0)`!).
     - **`P_in = 200–300 d` (still dynamically stable inside `P_out = 2,506 d`):** **`0.0%`** of orbits across ALL three visit pairs!

3. **`5.6σ` Wing Residual at `-26 km/s` & Backwards Fiber-LSF Ordering:**
   - `V2 - V3` has a `5.61σ` (`1.61%`) giant-wing residual at `-26 km/s` (`partB_clean_and_rvs_teff.json:157–159`), so the search is NOT clean at `|Δv| ≥ 25 km/s` (only `|Δv| ≥ 35 km/s`).
   - Track 6A lines 108–110 state *"wider fiber 128 and narrower fibers 80/38"* and call `V2 - V3` *"the cleanest matching fiber pair"*, directly contradicting its own JSON (`V1-V2`: `broaden_V2_sig = 0.583 px`; `V1-V3`: `broaden_V1_sig = 0.562 px`; `V2-V3`: `broaden_V2_sig = 0.611 px` — **`V3` fiber 38 is actually the WIDEST fiber**, not `V1`!).

- **What Survives:** CCF bisector constancy (`< 0.02 km/s`, `0.3σ`), the clean negative proof that **`0.85+0.85 K1V+K1V` (`1.74σ` optimal) and `0.95 WD + 0.85 K1V` sit well below APOGEE's H-band floor**, and the strengthened conclusion that blue-optical `R ≥ 40,000` spectroscopy is essential (since even F7V+F7V and G2V+G2V are NOT `5σ`-killed in APOGEE H-band!). **HOLD Section 2** until re-run with real APOGEE F7V/G2V/K1V templates, `|Δv| ≥ 35 km/s`, corrected fiber ordering, and explicit phase-completeness curves.

### B.4 Raw LAMOST DR12 MRS (`6A-4a`: **PUBLISH**) & 4-Sector TESS PSD (`6A-4b`: **PUBLISH_WITH_FIXES**)

- **LAMOST DR12 MRS (`obsid = 953501140`) — `PUBLISH`:** Directly verified raw FITS (`RA=66.37986, DEC=+60.60171, DATE-OBS=2021-12-15, SNR_R=89.3`). Hα (`core=0.285, EW=1206 ± 6 mÅ`) is cleanly in absorption; Li I `6709.61 Å` vac (`EW = 12.5 ± 4.2 mÅ` centered at `6709.46 Å`, blended with Fe I `6709.29 Å`) cleanly enforces `EW(Li I) < 25 mÅ` (`A(Li) < 0.8`), ruling out Li-rich engulfment giants. *(Minor note: `rv_ha = +21.1 km/s` vs catalog `+15.5 km/s` is `0.12 Å`, well below `R=7,500` resolution `0.88 Å`.)*
- **4-Sector TESS Asteroseismology (`TIC 148288037`) — `PUBLISH_WITH_FIXES`:**
  - Verified the Huber+ (2011) `A_max` / `H_env` scaling relation (`A_max_Kep = 85.5 ppm` at `M1=1.50 M_sun`, within `4%` of exact `3.53 / c_K` = `82.2 ppm`), the `S19` `sinc^2` factor (`att4 = 0.995` at `44.3 uHz`, negligible), and the null PSD detection.
  - **CRITICAL MISSING CHECK — TESS QLP Crowding (`CROWDSAP`):** `TIC 148288037` lies near the Galactic plane (`b = +7.9°`, `T = 11.76`). Track 6A's `tess_manifest_TIC148288037.json` recorded **`crowdsap: NaN, flfrcsap: NaN`** on all 4 QLP sectors, and QLP `SAP_FLUX` is NOT PRF-deblended. Our live Gaia DR4 query (`r ≤ 72"`, `54` sources) measures:
    - `r ≤ 42.0"` (`2.0 px`): `contratio = 0.110`, `CROWDSAP = 0.901`, `c^2 = 0.811`
    - `r ≤ 52.5"` (`2.5 px`): `contratio = 0.198`, `CROWDSAP = 0.835`, `c^2 = 0.697`
    - `r ≤ 63.0"` (`3.0 px`): `contratio = 0.246`, `CROWDSAP = 0.802`, `c^2 = 0.644`
    - Recomputing Track 6A's exact `fit_tess_harvey.py` profile likelihood with `att4 × c^2` (`2.0–2.5 px` QLP aperture) revises normal-RG rejection from `6.29 / 5.21 / 3.49σ` to **`4.67–5.29σ` (`1.25 M_sun`)**, **`3.89–4.40σ` (`1.50 M_sun`)**, and **`2.21–2.67σ` (`1.75 M_sun`, drops below `3σ`!)**. Suppression at `1.25–1.50 M_sun` **survives at `~4–5σ`**, but `CROWDSAP` MUST be incorporated!
  - **Additional Fixes Required:** (i) In all 4 cached QLP Parquet files, `flux == sap_flux` is bit-for-bit `True` (`bg = 3880.65` vs `3880.65`), so Track 6A's claimed "QLP detrended vs raw SAP" check was a no-op (and `S19` `kspsap_flux` was ignored); (ii) acknowledge unequal sector noise floors (`3,244–4,868 ppm²/uHz`) slightly softening exact $\chi^2_8$ significance, plus the `b2 = 29.85 uHz` (`a2_rms = 438 ppm`) Harvey degeneracy absorbing the `25–35 uHz` shelf.

### B.5 Target #2 (`5788346533133183744`) DR4 RVS Ca II IRT & Archive Virginity (`6A-5`: **PUBLISH_WITH_FIXES**)

- **Ca II IRT Chromospheric Activity (`100% VINDICATED`):**
  - **Independent Live ESA Confirmation:** Querying live `gaiadr4.ap_emission` directly returns ESA's official ESP-CS measurement for Target #2 (`5788346533133183744`): **`activityindex = +0.019824 ± 0.00035 nm` (`+56.6σ`, `input = EspCs`; `t1/t2/t3_phot = +0.0160 / +0.0166 / +0.0165 nm`)** — while Target #1 is absent/quiet!
  - **Methodological Bug Caught in `refine_partB_and_rvs.py:271`:** When fitting `extra_vsini` individually to each of the 15 G0V controls, **8 / 15 low-SNR (`SNR = 27–41`) controls slammed into the `30.0 km/s` upper bound** because Gaussian/Gray smoothing suppresses control pixel noise to minimize `χ²` against Target #2's `SNR = 121.5` spectrum! That over-broadening artificially shallowed low-SNR control cores and *dragged down* the individual-control median (`+0.0065` at bound `40`, `+0.0103` at bound `30`). Recomputing on the **4 high-SNR (`SNR ≥ 60`) controls** or with fixed `extra_vsini = 10.3 km/s` yields **`alpha_Ca = +0.0182 ± 0.0006 nm` (`+31.2σ` formal; `4/4` high-SNR controls positive: `+0.0132` to `+0.0248 nm`; `12/15` overall positive)**, matching ESA's official `+0.0198 nm` to `< 10%`!
- **Archive Virginity Check (`Minor Fix Required`):**
  - Across `archival_scout_verified.json`, `archival_scout_final.json`, and `koa_simbad_verified.json`, all spectroscopic/imaging/X-ray/UV archives (ESO TAP, Keck KOA 10/10, Gemini GOA, CADC/CFHT, MAST, HEASARC W3Browse, XMM XSA, VizieR) ultimately returned HTTP 200 OK confirming `0` archival spectra/AO/UV/X-ray data on Target #2 (and confirming the GALEX AIS non-detection & serendipitous comet Chandra ObsIDs `1754/1753` on Target #1).
  - **HOWEVER**, `SIMBAD_ASCII` returned **`HTTP 404`** on BOTH targets in `koa_simbad_verified.json` (`88–90`, `146–148`), contradicting the headline claim of `"100% HTTP-200 Coverage"`. Fix wording to exclude SIMBAD (or re-query SIMBAD TAP `simbad.cds.unistra.fr/simbad/sim-tap`).

---

## Summary of Mandatory Pre-Release Checklist

1. **Track 6D (`ESA DPAC Addendum / Skydex`):**
   - **MUST FIX BEFORE RELEASE (HOLD):** Re-fetch a genuinely all-sky (`12/12` HEALPix, `ORDER BY random_index`) bright clean `G ∈ [7, 13]` + `[13, 14]` DR3×DR4 sample and rebuild Section 4 & `fig2` (updating the bright `DR4 > 0.15` rate from the biased `10.7%` to the true all-sky `~46.5%` and highlighting the `G = 13` 2D/1D window-class step!); deduplicate the 3 overlapping `source_id`s (`5,161` unique); fix `[M/H]` ratio, `aen` `N_pos`, and column counts (`60+20`).
   - **QUICK FIXES (`NEW-02/03/04/06/07`):** Persist missing `GbotObservation`, `VariAgn`, `GumSn`, `SsoObservation`, `CommandedScanLaw` empirical JSON + add `NEW-07` assertion to `verify_all_trackD_findings.py`; fix `ApEmission` table `p05–p95` typo, `GbotObservation` `max_jd`, `fig1` Panel B (`20.2 vs 20.3 mas`) & Panel D (`8` vs `64` dots) legend.
2. **Track 6A (`Skydex Technical Addendum`):**
   - **MUST KILL:** Delete the `"Bonus [C/N] Mass Clock"` claim (`VMICRO_WARN` `+0.154–0.270 dex` artifact).
   - **MUST KILL / REDO (HOLD Section 2):** Retract the `7.6–10.7σ` APOGEE H-band kill of `1.21+1.21 F7V+F7V`; re-run Section 2 with real APOGEE F7V/G2V/K1V templates, `|Δv| ≥ 35 km/s`, corrected fiber-LSF ordering, and explicit orbital-phase completeness over `P_in ∈ [3, 300] d`.
   - **REQUIRED FIXES BEFORE RELEASE:** Disclose full `[Ce/Fe]` regressions (`+0.16` to `+0.196 ± 0.107 dex`) alongside CO-free lines; apply Gaia DR4 TESS crowding dilution (`CROWDSAP = 0.835–0.901`, revising suppression to `4.7–5.3σ` at `1.25 M_sun`, `3.9–4.4σ` at `1.50 M_sun`, `2.2–2.7σ` at `1.75 M_sun`) and fix the no-op `flux == sap_flux` check; fix Target #2 RVS `30 km/s` overfitting wall and cite official `gaiadr4.ap_emission` (`+0.01982 ± 0.00035 nm`); fix APOGEE vs Gaia `v sin i` explanation, `SNR = 418`, `fig01` Panel A legend overlap, and `"100% HTTP-200"` SIMBAD 404 wording.
