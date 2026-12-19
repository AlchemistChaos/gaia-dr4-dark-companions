# Wave 6 Track 6D: Complete Archive-Wide Forensic Audit of ESA Gaia DR4 VOParquet Schemas, TAP Metadata, and DR3 → DR4 Column-Scale Shifts

- **Date:** `2026-12-19 UTC` *(v2 — Red-Team Patched & Verified)*
- **Track:** Wave 6 Track 6D (Archive-Wide ESA Gaia DR4 Schema & Metadata Forensic Auditor)
- **Scope:** **142 / 142 public ESA Gaia DR4 VOParquet product tables** (`6,076` columns across all 21 archive categories on `https://cdn.gea.esac.esa.int/Gaia/gdr4/`), cross-checked against **ESA's live official TAP schema** (`https://gea.esac.esa.int/tap-server/tap`), **ARI Heidelberg TAP** (`data/schemas/gaiadr4_schemas.json`), **ESA's live Gaia DR4 Known Issues page** (`https://www.cosmos.esa.int/web/gaia/dr4-known-issues`, fetched `2026-12-19 UTC`), and a **`N = 5,691` unique-star (`3,664` all-sky + `1,282` all-sky bright $G \in [7,13)$ + `745` all-sky transition $G \in [13,14)$; `0` duplicates, `12/12` HEALPix-0 coverage across every sample) mutually clean (`RUWE < 1.2` in both DR3 and DR4) Gaia DR3 $\to$ DR4 scale-shift audit** across `80` column-sample pairs (`60` all-sky + `20` bright; `73` distinct numeric columns, `7` audited in both samples).
- **Resource & Boundary Compliance:** Total cumulative live network transfer **`98.65 MB`** (`< 100 MB` budget), `$0.00` paid API spend, zero external transmissions, all code/outputs confined strictly to `code/wave6/trackD/` and `research/wave6_trackD.md`.
- **Deterministic Offline Reproducibility:** **`12 / 12` assertions PASS** (covering every defect `NEW-01` through `NEW-07`, `12/12` HEALPix sky uniformity, the `G = 13` window-class step, and honest clean nulls) via `.venv/bin/python3 code/wave6/trackD/verify_all_trackD_findings.py`.

---

## 1. Executive Summary & Archive-Wide Audit Scorecard

In Waves 1–4 (`outputs/esa_bug_report/ESA_DPAC_BUG_REPORT.md`), we audited 14 Gaia DR4 orbital/epoch tables and proved three unreported machine-readable metadata defects (`t_periastron*` $+2,739.375\text{ d}$ `<TIMESYS>` bug across 7 orbital tables; `eclipse_time_*` missing `ref=`; upstream TAP+XML `arg_periastron2*` labeled `km/s` instead of `deg`), plus two community advisories (`EpochAstrometryGoldenSample` missing `<TIMESYS>`, and the DR3 $\to$ DR4 `ipd_gof_harmonic_amplitude` scale shift).

Track 6D extends that audit deterministically to **100% of the public ESA Gaia DR4 VOParquet archive** — enumerating all **142 public product directories** (the only 6 entries from `_catalogue_sizes.txt` absent from bulk CDN77 download are the 6 `(*)` DataLink/Helpdesk-only epoch products `epoch_astrometry`, `epoch_image`, `epoch_photometry_ccd`, `rvs_epoch_spectrum`, `xp_epoch_crowding`, `xp_epoch_spectrum`, whose Golden Sample mirrors are public and audited).

### Diplomatic Framing
As in our Wave 4 disclosure, **nearly all underlying numerical catalog measurements in Gaia DR4 are scientifically sound** (the sole numerical outliers flagged below are `9` unphysical negative `m2_lower` values and `1` overflow `t_periastron` in the PV table `RvConstrainedSingleSystems`). The discoveries below are primarily **machine-readable XML, `<TIMESYS>`, and upstream TAP/VOUnit metadata defects** that silently corrupt standards-compliant IVOA pipelines (`astropy.io.votable`, TOPCAT/STILTS, PyVO) or cause hard XML parse failures.

### Archive-Wide Classification of All 142 Public ESA Gaia DR4 VOParquet Tables

| Audit Classification | Tables | Share | Summary |
| :--- | ---: | ---: | :--- |
| **Confirmed NEW Unreported Defects (`NEW-01` – `NEW-07`)** | **14** | 9.9% | Parser-crashing malformed XML (`3` tables), `10^6×` `mm`-vs-`nm` unit typo (`ApEmission`), triple `<TIMESYS>` + `+5,197.5 d` bug (`VariMicrolensing`), `t_periastron` expansion to `10` orbital tables (`3` PV tables) + `+6,722 yr` full-JD double-offset (`3` tables), `km/s` on dimensionless SNR (`AllSourceRvs`), missing `/d` on AGN slopes (`VariAgn`), wrong `<TIMESYS>` semantics (`GumSn`, `SsoObservation`, `CommandedScanLaw`). |
| **Wave 4 Previously Documented Orbital Defects (`T0-01`)** | **7** | 4.9% | `NssTwoBodyOrbit`, `NssTwoBodyOrbitSupp`, `RvsTwoBodyOrbit`, `BhTwoBodyOrbit`, `NssMultipleOrbits`, `NssMultipleOrbitsSupp`, `RvCombinedOrbitalSolutions` (`6,595,803` primary rows). |
| **ESA Known Issues Independently Reproduced** | **2** | 1.4% | `ApRvsEpoch` & `ApXpEpoch` (`observation_time` stores OBMT `ns` in `unit="d"` `TIMESYS`; already published `2026-12-02` on ESA Known Issues, plus `SsoObservation.phase_angle` in radians). Explicitly credited — NOT claimed as new. |
| **Lower-Severity `<TIMESYS>` Omissions / UCD Advisories (`NEW-08`)** | **16** | 11.3% | Valid XML & numerically consistent data, but omit `<TIMESYS>` / `ref=` on epoch columns (`13` tables) or carry secondary UCD mismatches (`3` tables). |
| **Verified Clean (`CLEAN_VERIFIED`)** | **103** | 72.5% | Valid XML (`astropy.io.votable` clean), `COOSYS epoch="2017.5"`, zero dangling `ref=`, zero Parquet-vs-XML column mismatches, consistent units/UCDs/time systems. |
| **Total Public Gaia DR4 VOParquet Archive** | **142** | **100.0%** | **`6,076` columns audited** (`archive_142_tables_audit.csv`). |

> **Archive-Wide Structural Fact:** Across all **142 public Gaia DR4 tables**, **only one `<TIMESYS>` declaration exists anywhere in the archive**:
> `<TIMESYS ID="ref_JD_BARYCENTRIC" timeorigin="2455197.5" timescale="TCB" refposition="BARYCENTER"/>` (declared in `35` tables, bound to `66` `<FIELD>` columns). **Zero** Gaia DR4 VOParquet files declare a `J2017.5` (`2457936.875`), `JD 0`, `JD 2450000.0`, `UTC`, or `GAIA`-centric `<TIMESYS>`.

---

## 2. Confirmed NEW Unreported ESA Gaia DR4 Defects (`NEW-01` – `NEW-07`)

All defects in this section were cross-checked against ESA's live `cosmos.esa.int/web/gaia/dr4-known-issues` page (fetched `2026-12-19 UTC`; `esa_dr4_known_issues.txt`) and verified **unreported**, then independently proven on live official ESA CDN77 shards and/or ESA's official `gea.esac.esa.int` TAP server, with full offline empirical evidence persisted in `code/wave6/trackD/`.

### Summary Table of Confirmed New Unreported Defects

| ID | Severity | Affected Gaia DR4 Table(s) | Scope (Official ESA TAP Exact Counts) | Origin | Defect Summary |
| :--- | :--- | :--- | ---: | :--- | :--- |
| **`NEW-01`** | **High** | `NssAccelerationAstro`, `NssAccelerationAstroSupp`, `GravLensInputList` | **`7,956,211` rows** (`3,365,947` + `6,888` + `4,583,376`) | VOParquet XML | **Malformed XML crashes `astropy.io.votable` & `xml.etree.ElementTree`** (unescaped `<Fg>` tag & unescaped `&` in `\citep{2021A&A...}`). |
| **`NEW-02`** | **High** | `ApEmission` (`42,249,078` rows) | **`32,708,467` values** (`2.39M` spec + `19.71M` phot + `10.61M` espcs) | **Upstream TAP + XML** | **`1,000,000×` unit error:** `activityindex_t2_{spec,phot,espcs}_uncertainty` declare **`unit="mm"`** despite storing **`nm`** (`med=0.00164` & `0.00766`, identical to `t1`/`t3` in `nm`). |
| **`NEW-03`** | **High** | `VariMicrolensing` | **`1,360 / 1,360` rows (`100%`)** | VOParquet XML + Data Origin | **Triple `<TIMESYS>` bug:** (i) Einstein **duration** `paczynski{0,1,2}_te` (`med=40.7 d`) bound to `timeorigin="2455197.5"`; (ii) true peak epochs `paczynski{0,1,2}_tmax` omit `ref=`; (iii) **`paczynski2_t0_parallax`** stores undocumented **`JD - 2,450,000.0`** (exact **`+5,197.500 d`** median offset from `tmax`!). |
| **`NEW-04a`** | **High** | `ResolvedPairOrbit`, `RvConstrainedSingleSystems`, `RvConstrainedMultipleSystems` | **`1,191` primary rows** (`480` + `546` + `165`; +`88` `tp2`) | VOParquet XML | **Expands Wave 4 `t_periastron*` `+2,739.375 d` bug from `7 → 10` tables (`6,596,994` total primary orbits):** all 3 PV tables store `J2017.5` while binding `ref="ref_JD_BARYCENTRIC"` (`2455197.5`). |
| **`NEW-04b`** | **High** | `RvConstrainedSingleSystems`, `RvConstrainedMultipleSystems`, `GbotObservation` | **`6,725` full-JD rows** (`388` + `111` + `6,226`) | VOParquet XML | **NEW `+2,455,197.5 d` (`+6,722 yr`) full-JD double-offset bug:** `t0_rv`, `t0_rv1` (plus schema `t0_rv2..4`), and `obs_time_jd` store **full unoffset JD (`~2,455,000`)** while bound to `timeorigin="2455197.5"` (yielding `JD ~4.91M` = year ~8722 AD!). Plus `GbotObservation.obs_time_iso` has corrupted VOUnit **`"?ISOTime'"`** (`'ISOTime'` on TAP), and `RvConstrainedSingleSystems` has `9` negative `m2_lower` (`-9.21e16 M_Jup`) + `1` overflow `t_periastron` (`+1.055e9 d`). |
| **`NEW-05`** | **Med-High** | `AllSourceRvs` | **`38,692,178` rows** | **Upstream TAP + XML** | **`scan_angle_signal_significance`** declares **`unit="km.s**-1"`** (`km / s`) on a dimensionless `stat.snr` ratio (`med=1.180`); `scan_angle_signal_amplitude` carries `ucd="pos.posAng"`; `grvs_mag_amplitude_robust` carries `ucd="stat.error;spect.dopplerVeloc.opt;em.opt.I"`. |
| **`NEW-06`** | **Medium** | `VariAgn` | **`1,966,371` rows** (`100%`) | **Upstream TAP + XML** | **`linear_trend`** (`[-0.00235, +0.00252] mag/d`) & **`max_slope`** (`[0.00174, 23.365] mag/d`, `avg=1.534`) declare **`unit="mag"`** (`ucd="phot.mag"`), missing the `/d` time denominator. |
| **`NEW-07`** | **Medium** | `GumSn`, `SsoObservation`, `CommandedScanLaw` | `3` full products (`4,862` SN rows + `13 GB` + `985 MB`) | VOParquet XML | **Wrong `<TIMESYS>` semantics/frame/scale:** `GumSn.epoch` ("Time since explosion", `[-20,+106] d`) bound to `J2010.0`; `SsoObservation.epoch_utc` (empirically `88.90 s` behind TCB = **Gaiacentric UTC**) bound to `TCB BARYCENTER`; `SsoObservation.epoch` & `CommandedScanLaw.jd_time` (empirically Gaiacentric, `±362.9 s` vs `bjd_fov1`) bound to `BARYCENTER`. |

---

### 2.1 `NEW-01` — Three Official ESA VOParquet Tables Contain Malformed XML That Crashes `astropy.io.votable` & `xml.etree.ElementTree`

Running `astropy.io.votable.parse(fn, verify="warn")` and Python's `xml.etree.ElementTree.fromstring()` across all `142` extracted `IVOA.VOTable-Parquet.content` headers produces **exact hard parse crashes on 3 official ESA Gaia DR4 tables (`7,956,211` rows total)** while `139 / 142` parse cleanly:

1. **`Non-single_stars/NssAccelerationAstro`** (`3,365,947` rows, `1.2 GB`, shard `NssAccelerationAstro_000_001_001.parquet`, XML SHA-256 `b5bcdfaa...`) & **`Non-single_stars/NssAccelerationAstroSupp`** (`6,888` rows, `63 MB`, XML SHA-256 `355e0183...`):
   - **Parser crash:** `astropy.io.votable` → `ValueError: 353:10: mismatched tag` (preceded by `W10: Unknown tag 'Fg'`); `xml.etree.ElementTree` → `ParseError: mismatched tag: line 353, column 10`.
   - **Verbatim offending XML (lines 348–354):**
     ```xml
     <FIELD name="flux_factor_cms_vim"
            datatype="double"
            ucd="phot.flux;arith.ratio">
       <DESCRIPTION>
         Fcms / <Fg> flux factor
       </DESCRIPTION>
     </FIELD>
     ```
   - **Root cause:** Unescaped `<Fg>` angle brackets inside `<DESCRIPTION>` are interpreted by every XML parser as an unclosed child element `<Fg>`.
2. **`Extra-galactic/GravLensInputList`** (`4,583,376` rows, `56 MB`, shard `GravLensInputList_000_001_001.parquet`, XML SHA-256 `72b7bf35...`):
   - **Parser crash:** `astropy.io.votable` → `ValueError: 82:78: not well-formed (invalid token)`; `xml.etree.ElementTree` → `ParseError: not well-formed (invalid token): line 82, column 78`.
   - **Verbatim offending XML (line 82):**
     ```xml
     \item 19: Gonz{\'a}lez-Santamar{\'\i}a+2021 \citep{2021A&A...656A..51G}
     ```
   - **Root cause:** Unescaped ampersand `&` inside the LaTeX ADS bibcode `2021A&A...656A..51G` in the table `<DESCRIPTION>`.
- **Remediation:** XML-escape `<Fg>` $\to$ `&lt;Fg&gt;` and `2021A&A` $\to$ `2021A&amp;A` in the VOParquet header generator.

---

### 2.2 `NEW-02` — `1,000,000×` Upstream TAP & VOParquet Unit Typo (`mm` Instead of `nm`) in `ApEmission` (`32,708,467` Values)

Across the entire `6,076`-column Gaia DR4 archive, the unit string `'mm'` (millimeters) appears **exactly three times** — all three in **`Astrophysical_parameters/ApEmission`** (`42,249,078` rows, `4.5 GB`), on the Ca II 854.2 nm (`t2`) activity-index uncertainty columns across all three ESP-CS input modes (`spec`, `phot`, `espcs`). Verified identically in **both ESA's official `gea.esac.esa.int` TAP `tap_schema.columns` AND the VOParquet XML header (`ApEmission_000_001_001.parquet`)**:

| Column (`gaiadr4.ap_emission`) | ESA TAP & XML `unit` | XML `ucd` | Archive Populated Rows (ESA TAP) | Shard `000_001_001` Empirical Median (`p05 – p95`, exact JSON) |
| :--- | :---: | :--- | ---: | :--- |
| `activityindex_t1_spec_uncertainty` | `nm` | `spect.index` *(missing `stat.error;`)* | — | `0.001713` (`0.000452 – 0.003740`, $N=6,774$) |
| **`activityindex_t2_spec_uncertainty`** | **`mm`** *(**`10^6×` typo!**)* | `spect.index` | **`2,394,941`** | **`0.001642`** (`0.000410 – 0.003654`, $N=6,774$) |
| `activityindex_t3_spec_uncertainty` | `nm` | `spect.index` | — | `0.001708` (`0.000435 – 0.003775`, $N=6,774$) |
| `activityindex_t1_phot_uncertainty` | `nm` | `spect.index` | — | `0.007785` (`0.001081 – 0.017338`, $N=42,172$) |
| **`activityindex_t2_phot_uncertainty`** | **`mm`** *(**`10^6×` typo!**)* | `spect.index` | **`19,707,504`** | **`0.007658`** (`0.001022 – 0.017185`, $N=42,172$) |
| `activityindex_t3_phot_uncertainty` | `nm` | `spect.index` | — | `0.007915` (`0.001071 – 0.017727`, $N=42,172$) |
| `activityindex_t1_espcs_uncertainty` | `nm` | `spect.index` | — | `[0.000139, 0.474312]` *(footer min–max)* |
| **`activityindex_t2_espcs_uncertainty`** | **`mm`** *(**`10^6×` typo!**)* | `spect.index` | **`10,606,022`** | **`[0.000132, 0.222385]`** *(footer min–max)* |
| `activityindex_t3_espcs_uncertainty` | `nm` | `spect.index` | — | `[0.000138, 0.125413]` *(footer min–max)* |

- **Empirical proof (visualized in `fig1_archive_defects_overview.png` Panel A):** The stored numerical values of `activityindex_t2_{spec,phot,espcs}_uncertainty` sit at **`0.96×–0.98×`** of the identical-scale `t1` and `t3` uncertainties in **nanometers** (`~0.0016–0.0077 nm`), NOT millimeters (`1 mm = 10^6 nm`). Any unit-aware Astropy/TOPCAT workflow comparing `activityindex_t2_*` (`nm`) to `activityindex_t2_*_uncertainty` (`mm`) inflates the error bar by **$10^6$**!
- **Bonus UCD bug:** All 9 `activityindex_t{1,2,3}_{spec,phot,espcs}_uncertainty` columns declare `ucd="spect.index"` (missing the `stat.error;` prefix that `activityindex_uncertainty` properly carries).
- **Remediation:** Change `unit` from `mm` to `nm` on all three `t2_*_uncertainty` columns in the Gaia DR4 Data Model, TAP schema, and VOParquet XML, and prepend `stat.error;` to all 9 `t{1,2,3}_*_uncertainty` UCDs.

---

### 2.3 `NEW-03` — Triple `<TIMESYS>` Defect + Undocumented `+5,197.500 d` (`JD - 2,450,000.0`) Time-Origin Split in `VariMicrolensing` (`1,360 / 1,360` Rows)

Inspecting `Variability/VariMicrolensing` across **all `1,360` archive rows** (cached offline in `code/wave6/trackD/cache/vari_microlensing_all_1360.parquet` and `empirical_verification_results.json`) reveals **three simultaneous time-metadata defects inside a single table**:

```xml
<TIMESYS ID="ref_JD_BARYCENTRIC" timeorigin="2455197.5" timescale="TCB" refposition="BARYCENTER"/>
<!-- (1) Einstein crossing DURATION wrongly bound to TIMESYS & time.epoch! -->
<FIELD name="paczynski0_te" datatype="float" ucd="time.epoch" unit="d" ref="ref_JD_BARYCENTRIC">
  <DESCRIPTION>Event timescale (level 0)</DESCRIPTION>
</FIELD>
<!-- (identical on paczynski1_te and paczynski2_te!) -->
<!-- (2) Actual peak epochs omit ref= completely! -->
<FIELD name="paczynski2_tmax" datatype="double" ucd="time" unit="d">
  <DESCRIPTION>Time of maximum amplification (level 2)</DESCRIPTION>
</FIELD>
<!-- (3) Hidden +5,197.5 d different time origin (JD - 2450000.0) with ref=None! -->
<FIELD name="paczynski2_t0_parallax" datatype="double" ucd="stat.param;time.epoch" unit="d">
  <DESCRIPTION>Moment of time for which the geocentric parallax model was calculated</DESCRIPTION>
</FIELD>
```

1. **Einstein crossing durations (`paczynski{0,1,2}_te`) wrongly bound to `<TIMESYS>`:** Across all `1,360` archive rows, `paczynski0_te` spans `[2.77, 1524.5] d` (`p05–p95 = [11.3, 198.1] d`, `median = 40.7 d`) — pure **durations** ($t_E$), NOT epochs! Yet all three (`paczynski{0,1,2}_te`) bind `ref="ref_JD_BARYCENTRIC"` (`timeorigin="2455197.5"`) with `ucd="time.epoch"`, causing IVOA parsers to turn a 41-day Einstein timescale into `JD 2455238.2` (Feb 2010).
2. **True peak epochs (`paczynski{0,1,2}_tmax`) omit `ref=`:** All three genuinely store `BJD - 2455197.5` (`[1560.7, 3726.8] d`, `median = 2641.2 d`), yet omit `ref="ref_JD_BARYCENTRIC"`.
3. **Undocumented `+5,197.500 d` zero-point split on `paczynski2_t0_parallax` (all `1,360` events plotted in `fig1_archive_defects_overview.png` Panel D):**
   - Across **all `1,360 / 1,360` archive events**: `paczynski2_t0_parallax ∈ [6,866.2, 8,925.5] d` (`median = 7,838.6 d`), while `paczynski2_tmax ∈ [1,560.7, 3,726.8] d` (`median = 2,641.2 d`), with `paczynski2_t0_parallax - paczynski2_tmax ∈ [+4,544.51, +5,682.68] d`.
   - **`median(paczynski2_t0_parallax - paczynski2_tmax) = +5,197.500000 d`** (`15.0%` matching `+5,197.5` to `< 0.001 d`) and **`median(paczynski2_t0_parallax - paczynski1_tmax) = +5,197.499997 d`** (**`44.9%`** matching `+5,197.5` to `< 0.001 d`, reflecting that the level-2 parallax anchor $t_{0,\rm par}$ is fixed near the level-1 peak time in OGLE/microlensing `JD - 2,450,000.0` coordinates!).
   - Its `<DESCRIPTION>` never mentions `JD - 2,450,000.0`, and `ref=None` leaves `<TIMESYS timeorigin="2455197.5"/>` as the sole `<TIMESYS>` declared in the table (`2455197.5 - 2450000.0 = +5,197.5 d`).
- **Remediation:** Remove `ref="ref_JD_BARYCENTRIC"` from `paczynski{0,1,2}_te` (set `ucd="time.scale"`), add `ref="ref_JD_BARYCENTRIC"` to `paczynski{0,1,2}_tmax`, and declare `<TIMESYS ID="ref_JD_2450000" timeorigin="2450000.0" timescale="TCB" refposition="BARYCENTER"/>` bound to `paczynski2_t0_parallax` (or re-center `t0_parallax` to `2455197.5`).

---

### 2.4 `NEW-04` — Expansion of `t_periastron*` `+2,739.375 d` Bug (`7 → 10` Tables) + NEW `+2,455,197.5 d` (`+6,722 yr`) Full-JD Double-Offset `<TIMESYS>` Bug in 3 Tables

#### (a) Three Newly Proven `J2017.5`-vs-`J2010.0` (`+2,739.375 d`) Orbital Tables (Expanding Archive Total to **10 / 10 Orbital Tables, `6,596,994` Primary Solutions**)

1. **`Performance_verification/ResolvedPairOrbit`** (`480` rows — **Table #8/10**):
   - Binds `t_periastron` to `ref="ref_JD_BARYCENTRIC"` (`2455197.5`), yet `t_periastron` has `median = -1,200.9 d` (`80.4%` in `[-P/2, +P/2]`).
   - **Independent Sky-Position Proof (`fig1_archive_defects_overview.png` Panel B):** Evaluating the exact zero-free-parameter Campbell orbital sky separation $(\Delta\alpha^*, \Delta\delta)$ at `J2017.5` against `gaiadr4.gaia_source` across **`21` shortest-period ($P < 7,000\text{ d}$), eccentric ($e > 0.35$) resolved pairs** (tolerating `±180°` primary/secondary $\omega$ convention via $\min(\|\mathbf{r}_{\rm obs} \pm \mathbf{r}_{\rm pred}\|)$) yields:
     - **True `J2017.5` (`2457936.875`):** **`median residual = 20.25 mas`** (`IQR: [13.01, 38.27] mas`, **`95.2%` (20/21) `< 50 mas`**, down to `1.87 mas` on `2528433919874132224`; the `~20 mas` floor reflects nonlinear orbital curvature relative to Gaia's 5-parameter linear `gaia_source` mean position).
     - **XML-declared `J2010.0` (`2455197.5`):** **`median residual = 159.49 mas`** (`IQR: [67.61, 238.99] mas`, **`7.9×` worse**, only `14.3% < 50 mas`).
     - Competing origins `J2016.0` (`84.23 mas`) and `J2000.0` (`179.12 mas`) are decisively ruled out.
2. **`Performance_verification/RvConstrainedSingleSystems`** (`546` rows — **Table #9/10**):
   - `t_periastron` binds `ref="ref_JD_BARYCENTRIC"` (`2455197.5`), yet `median = -7.20 d` and **`99.82%`** of valid rows (`544/545`) lie in `[-P/2, +P/2]` around `J2017.5`.
   - Cross-matching `45` same-period orbits against `NssTwoBodyOrbit` gives `median(t_peri_PV - t_peri_NSS) = -2.49 d` (`med|Δφ| = 0.052`, vs `245.6 d` residual under `J2010.0`).
   - **Internal `t0_rv` self-proof (`387` systems, `fig1_archive_defects_overview.png` Panel C):** Computing `|(t0_rv - (t_periastron + origin)) / P| mod 1` gives **`median |Δφ| = 0.00836` (`74.4%` within `0.05` cycle) under `J2017.5`** versus **`0.2473` (random uniform phase, `10.6%` within `0.05`) under XML `J2010.0`**!
3. **`Performance_verification/RvConstrainedMultipleSystems`** (`165` primary + `88` secondary rows — **Table #10/10**):
   - `t_periastron1` (`median = +4.29 d`, `100.0%` in `[-P/2, +P/2]`) and `t_periastron2` (`median = -0.12 d`) bind `ref="ref_JD_BARYCENTRIC"` (`2455197.5`).
   - **Internal `t0_rv1` self-proof (`111` systems):** **`median |Δφ| = 0.00284` (`91.9%` within `0.05` cycle) under `J2017.5`** versus **`0.2699` (random phase, `4.5%` within `0.05`) under XML `J2010.0`**!

#### (b) NEW `+2,455,197.5 d` (`+6,722-Year`) Full-JD Double-Offset `<TIMESYS>` Bug in 3 Tables (+ Corrupted VOUnit & Data-Integrity Anomalies)

In **three official ESA Gaia DR4 VOParquet tables**, columns that numerically store **full unoffset Julian Dates (`~2,455,000`)** are nevertheless bound to `<TIMESYS ID="ref_JD_BARYCENTRIC" timeorigin="2455197.5" .../>`. Any IVOA-compliant parser adding `timeorigin` produces **`JD ~4,910,000` (year ~8725 AD — off by `+6,722.0 years`)**:

1. **`Auxiliary/GbotObservation`** (`6,226` rows, `219 kB`; exact archive stats persisted in `empirical_verification_results.json`):
   - `obs_time_jd` (`ref="ref_JD_BARYCENTRIC"`, `timeorigin="2455197.5"`) stores exact full Julian Dates **`[2456854.60110346, 2458795.61639482]`** (`median = 2457671.7037`). Verified directly against `obs_time_iso` on row 0: `2014-07-16T02:25:35.33900000` $\equiv$ `JD 2456854.60110346` (to `< 1 ms`).
   - **Corrupted VOParquet VOUnit in the same table:** `obs_time_iso` declares **`unit="?ISOTime'"`** in `GbotObservation.parquet` (failing `astropy.units.Unit(..., format="vounit", parse_strict="raise")` and raising `W50: Invalid unit string '?ISOTime''` in `astropy.io.votable`), whereas ESA's own TAP `tap_schema.columns` stores `unit="'ISOTime'"` — proving the VOParquet export mangled the leading single quote `'` into `?`.
2. **`Performance_verification/RvConstrainedSingleSystems.t0_rv`** (`388` full-JD rows in `[2411054.5, 2464881.0]`, `median = 2,454,605.6`, plus `158` unmasked `0.0` sentinels): bound to `ref="ref_JD_BARYCENTRIC"` (`2455197.5`) right alongside `t_periastron` (`J2017.5`) — **two columns in the exact same table sharing the identical `<TIMESYS>` ID (`2455197.5`), while one uses `J2017.5` and the other uses `JD 0` (neither using `2455197.5`!)**.
3. **`Performance_verification/RvConstrainedMultipleSystems.t0_rv1`** (`111` full-JD rows in `[2440041.0, 2463786.4]`, `median = 2,453,235.0`, plus `54` literal `0.0` rows): identical dual-conflict bug inside the same table. *(Exact population note: sibling columns `t0_rv2`, `t0_rv3`, `t0_rv4` carry the identical erroneous `ref="ref_JD_BARYCENTRIC"` XML binding, though `t0_rv2` contains only `2` literal `0.0` entries and `0` full-JD rows, and `t0_rv3`/`t0_rv4` are all-null.)*

- **Bonus Data-Integrity Anomalies in `RvConstrainedSingleSystems` (`546` rows):**
  - **`9` rows store unphysical NEGATIVE companion mass lower bounds (`m2_lower < 0`)** down to **`-9.2073 × 10^16 M_Jup`** (e.g., `169149766470219520`: `-4.56e6` and `-5.32e10 M_Jup`; `5300239064919282816`: `-7.96e10 M_Jup`; `1090159839002347136`: `-1.10e7 M_Jup`; `1709456705329541504`: `-36.37 M_Jup`).
  - **`1` row (`source_id = 5300239064919282816`, `period = 1860.65 d`)** has an overflow **`t_periastron = +1,055,335,040.0 d`** (`2.89 million years`), and `158 / 546` rows store literal `0.0` instead of `NULL/NaN` for missing `t0_rv`.

---

### 2.5 `NEW-05` — Upstream TAP & VOParquet Unit and UCD Defects in Core `AllSourceRvs` (`38,692,178` Rows)

Verified identically in **both ESA's official `gea.esac.esa.int` TAP schema, ARI Heidelberg TAP, and `AllSourceRvs_000_001_001.parquet` VOParquet XML** (`28 GB` core catalog):

| Column (`gaiadr4.all_source_rvs`) | Declared `unit` (ESA TAP & XML) | Declared `ucd` (ESA TAP & XML) | Empirical Distribution (`N = 47,850` shard rows; `38,692,178` archive-wide) | Defect |
| :--- | :---: | :--- | :--- | :--- |
| **`scan_angle_signal_significance`** | **`km.s**-1`** (`km / s`) | `stat.snr` | `min=0.0056`, **`med=1.180`**, `max=38.38` | **Dimensionless SNR/significance wrongly given velocity unit `km/s`!** |
| **`scan_angle_signal_amplitude`** | `km.s**-1` | **`pos.posAng`** | `min=0.0044`, `med=30.32`, `max=3655.7` | Genuine velocity amplitude (`km/s`), wrong **position-angle UCD** (`pos.posAng`). |
| **`grvs_mag_amplitude_robust`** | `mag` | **`stat.error;spect.dopplerVeloc.opt;em.opt.I`** | `min=0.00084`, `med=0.532`, `max=3.872` | Genuine `G_RVS` magnitude amplitude (`mag`), copy-pasted **Doppler velocity UCD**. |

- **Remediation:** Clear `unit` (set dimensionless/empty) on `scan_angle_signal_significance`; update `ucd` on `scan_angle_signal_amplitude` to `spect.dopplerVeloc;src.var.amplitude` and on `grvs_mag_amplitude_robust` to `phot.mag;em.opt.I;src.var.amplitude`.

---

### 2.6 `NEW-06` — Upstream TAP & VOParquet Missing Time Denominator on AGN Magnitude Slopes in `VariAgn` (`1,966,371` Rows)

Verified identically in **ESA's official TAP schema and `VariAgn_000_001_001.parquet` XML** across all **`1,966,371` populated AGNs** (`100%` of table; full archive & `N = 5,000` sample stats persisted in `empirical_verification_results.json` and asserted offline):
- **`linear_trend`** (*"Slope of a linear fit to the light-curve in magnitude"*): declares **`unit="mag"`** (`ucd="phot.mag"`), empirically archive-wide **`[-0.00235, +0.00252]`** (`N = 5,000` sample `median = +3.80 × 10^-7`, `p05–p95 = [-2.5e-4, +2.5e-4]`) — physically **`mag.d**-1`** (over Gaia's `~2,000 d` baseline, `±0.0005 mag/d ≈ ±1 mag`).
- **`max_slope`** (*"Maximum absolute magnitude slope between two consecutive observations"*): declares **`unit="mag"`** (`ucd="phot.mag"`), empirically archive-wide **`[0.00174, 23.365]`** (`avg = 1.534`, `N = 5,000` sample `median = 1.344`) — physically **`mag.d**-1`** (time derivative, not a magnitude).
- **Remediation:** Update `unit` on `linear_trend` and `max_slope` from `mag` to `mag.d**-1` (and add `arith.rate` to UCD).

---

### 2.7 `NEW-07` — Wrong `<TIMESYS>` Semantics, Timescale (`UTC` vs `TCB`), and Refposition (`GAIA` vs `BARYCENTER`) in 3 Tables

All three defects are empirically verified via live ESA TAP, persisted in `empirical_verification_results.json`, and asserted offline in `verify_all_trackD_findings.py` (`new07_timesys_semantics_offline`):

1. **`Simulation/GumSn.epoch`** (`4,862` total archive rows, `34 MB` simulated supernova table): Description states `"Time since the explosion"`, and across **all `4,862` archive rows** `epoch ∈ [-20.0, +106.0] d` (`median = +38.00 d`, `mean = +38.48 d`) — a **relative offset from SN explosion**, yet bound to `ref="ref_JD_BARYCENTRIC"` (`timeorigin="2455197.5"`, `J2010.0 TCB`), turning a 38-day post-explosion light curve into `JD 2455235.5` (Feb 2010).
2. **`Solar_system/SsoObservation.epoch_utc` & `epoch`** (`13 GB` SSO astrometry table):
   - Empirically across `N = 5,000` observations (`empirical_verification_results.json`), `epoch - epoch_utc ∈ [85.56, 90.25] s` (`median = 88.90 s`), matching the exact `TCB - UTC` offset in `2014–2020` (`~67–69 s` `TT-UTC` + `~19–21 s` `TCB-TT`). Thus `epoch_utc` is genuinely **Gaiacentric UTC**, yet binds `<TIMESYS timescale="TCB" refposition="BARYCENTER"/>` (`~89 s` timescale error + up to `±500 s` light-time error!).
   - Likewise `SsoObservation.epoch` is **Gaiacentric `TCB(Gaia)`** yet binds `refposition="BARYCENTER"`.
3. **`Auxiliary/CommandedScanLaw.jd_time`** (`985 MB`): Description explicitly states `"Time [Julian Date in TCB at Gaia - 2455197.5]"`, and empirically across `N = 5,000` rows, `bjd_fov1 - jd_time ∈ [-362.87, +362.91] s`, confirming `jd_time` is **Gaiacentric**, yet it binds the same `refposition="BARYCENTER"` `<TIMESYS>` as `bjd_fov1` and `bjd_fov2`.

---

### 2.8 `NEW-08` — Archive-Wide Inventory of Lower-Severity `<TIMESYS>` Omissions, Secondary UCD Nits, & Strict VOUnit Warnings

Distinct from the formal defects above, our 142-table sweep logged the following lower-severity metadata omissions and nits:

1. **Tables WITH `<TIMESYS>` omitting `ref=` on sibling epoch columns (`3` additional tables beyond Wave 4's `NssTwoBodyOrbit*`):**
   - `VariCepheid` & `VariRrlyrae`: `epoch_g`, `epoch_bp`, `epoch_rp`, `epoch_grvs`, `epoch_rv` (all empirically `J2010.0`, `~1700 d`) omit `ref="ref_JD_BARYCENTRIC"` even though `reference_time_*` in the same tables carry `ref="ref_JD_BARYCENTRIC"`. *(Minor doc typo also noted in both tables: `epoch_rv` description says "minimum of the radial velocity curve" while `epoch_rv_error` says "maximum".)*
   - `VariRotationModulation`: `segments_start_time`, `segments_end_time`, `outliers_time` (`1707–3667 d`, `J2010.0`) omit `ref=` next to `segments_model_reference_time` which carries `ref="ref_JD_BARYCENTRIC"`.
2. **Tables with epoch columns omitting `<TIMESYS>` entirely (`10` additional tables beyond Wave 4's `EpochAstrometryGoldenSample`):**
   - `J2010.0` (`BJD - 2455197.5`, `unit="d"`): `VariPlanetaryTransit.transit_reference_time` (`2678–2752 d`), `VariFlaringStar.{segments_start_time,segments_end_time,outliers_time,flares_time}` (`1705–3667 d`), `VariSummary.mean_obs_time_{g_fov,bp,rp,grvs,gccd}` (`1708–3667 d`), `VariRadVelStatistics.mean_obs_time_rv` (`1708–3667 d`), `CrowdedFieldImage` & `CrowdedFieldImageSummary.{image_start_time,image_end_time}` (`1883–3572 d`).
   - `J2010.0` (`unit="ns"`): `BrightSourceEpochAstrometry.obs_time_tcb` (`2.50e17–3.17e17 ns`), `CrowdedFieldEpochAstrometry.obs_time_tcb`, `EpochAstrometryGoldenSample.obs_time_tcb` (`1.47e17–3.17e17 ns`).
   - **Important distinction for `Spectroscopy/RvsTransitDescription.ccd_obs_times` (`unit="ns"`, `TIMESYS=0`):** Empirically `[2.662e16, 1.962e17] ns` — this is **OBMT nanoseconds** (matching `CommandedScanLaw.obmt_time`), **NOT** TCB nanoseconds since `J2010.0` (`~1.47e17–3.17e17 ns`)! Adding an explicit `<DESCRIPTION>` note or OBMT metadata prevents a `~1,400-day` misinterpretation if users assume `ccd_obs_times` shares `obs_time_tcb`'s `J2010.0` epoch.
3. **Secondary UCD & strict VOUnit nits:**
   - `SsoObservation.g_flux` (`'electron'.s**-1`) carries `ucd="phot.mag;stat.mean"` instead of `phot.flux`.
   - `VariClassifierFeature.{ls,hybrid,model,model_half}_frequency` (`unit="d**-1"`) carry `ucd="src.var;time.period"`.
   - `GumMw.periastron_date` (`unit="d"`, `ref=None`) carries `ucd="src.orbital.periastron"` (angular UCD on a date).
   - `Gbms.v{ra,dec}_{lo,med,hi}_kinegeo` (`unit="km.s**-1"`, empirically `[-378, +405] km/s`) carry `ucd="pos.pm;pos.eq.*"` instead of `phys.veloc`.
   - **Strict IVOA VOUnits v1.1 (`astropy.units`):** Only 3 of 61 unique unit strings fail strict VOUnit parsing: `"?ISOTime'"` (`GbotObservation.obs_time_iso` — genuine bug `NEW-04b`), `'jupiterMass'` (`9` columns across `NssOrbitalAlternativeValidationCriteriaK1A0`, `RvConstrainedSingleSystems`, `RvConstrainedMultipleSystems` — non-standard VOUnit string for `M_jup`, though numerical values are genuine Jupiter masses), and `'log(cm.s**-2)'` (`52` `logg` columns — established Gaia DR3/DR4 convention).

---

## 3. Cross-Check Against ESA's Live `dr4-known-issues` (Validation & Non-Duplication)

Our automated forensic pipeline independently detected **two issues already documented by ESA** on `https://www.cosmos.esa.int/web/gaia/dr4-known-issues` (published `2026-12-02`), confirming end-to-end detector sensitivity while strictly excluding both from our new defect claims:
1. **`Astrophysical_parameters/ApRvsEpoch` & `ApXpEpoch.observation_time`:** Empirically `[2.67e16, 1.96e17]` (OBMT `ns`) stored inside `unit="d" ref="ref_JD_BARYCENTRIC"` — **already reported** under *"Astrophysical parameters: Incorrect time stamp in the `ap_xp_epoch` and `ap_rvs_epoch` tables"*.
2. **`Solar_system/SsoObservation.phase_angle`:** Empirically `[0.0904, 0.7787]` (radians) — **already reported** under *"Solar system objects: `sso_observation.phase_angle` is in radians instead of degrees"*.

None of `NEW-01` through `NEW-08` (nor Wave 4's `T0-01` orbital defects) appear anywhere on ESA's live `dr4-known-issues` page as of `2026-12-19 UTC`.

---

## 4. Systematic Gaia DR3 → DR4 All-Sky Column-Scale Shift Audit (`N = 5,691` Unique Mutually Clean Stars Across `80` Column-Sample Pairs)

To test whether **any other** DR4 quality, astrometric, photometric, RVS, or astrophysical-parameter column silently shifted scale between Gaia DR3 and Gaia DR4 alongside `ipd_gof_harmonic_amplitude`, we constructed three disjoint, strictly **all-sky (`12/12` HEALPix level-0 pixels)**, mutually clean (`RUWE < 1.2` in **both** DR3 and DR4) matched samples (`0` overlapping `source_id`s across all three samples → **`5,691` unique stars**):

1. **Unbiased All-Sky Clean Sample (`N = 3,664`, `12/12` HEALPix-0):** Drawn from ESA's official `Gaia/gdr4/GaiaSource/_thumbnail.parquet` (`20,000` all-sky stars, $G \in [5, 22]$) matched by exact `source_id` to `gaiadr3.gaia_source` on ESA ESAC TAP (`60` populated shared numeric columns audited with $N \ge 20$).
2. **All-Sky Bright 2D-Window Clean Sample (`N = 1,282`, $G \in [7, 13)$, `12/12` HEALPix-0, `99–117` stars per pixel, max pixel share `9.1%`, `53.4%` Southern sky $\delta < 0$):** Sampled across 24 uniformly dispersed sky patches (2 per HEALPix-0 pixel) joining `gaiadr4.{gaia_source,all_source_rvs,ap_xp,ap_rvs,ap_emission}` and `gaiadr3.{gaia_source,astrophysical_parameters}` (`20` quality, RVS, FLAME, GSP-Spec, ESP-ELS, and ESP-CS columns audited; combined table has **`80` column-sample rows = `60` all-sky + `20` bright, spanning `73` distinct columns with `7` audited in both samples**).
3. **All-Sky Transition 1D-Window Clean Sample (`N = 745`, $G \in [13, 14)$, `12/12` HEALPix-0, `60–63` stars per pixel, `58.4%` Southern sky):** Directly resolves Gaia's **`G = 13.0` 2D → 1D CCD window-class boundary**.

### 4.1 Key Discovery #1: `ipd_gof_harmonic_amplitude` Is the SOLE Astrometric/Photometric/RVS Quality Metric with an Anomalous Upward Shift — Driven by a Sharp `G = 13` 2D/1D CCD Window-Class Step (`46.3%` False-Blend Rate for `G < 13`!)

Combining all three genuinely all-sky (`12/12` HEALPix-0) mutually clean (`RUWE < 1.2`) samples (`fig2_dr3_dr4_scale_shifts.png` Panel B):

| $G$-band Bin (mag) | Gaia Window Class | Sample ($12/12$ HP0) | $N$ | Med DR3 | Med DR4 | Pairwise Med Ratio (`DR4/DR3`) | IQR | Clean Stars DR3 `> 0.15` | **Clean Stars DR4 `> 0.15`** |
| :--- | :---: | :--- | ---: | ---: | ---: | ---: | :---: | ---: | ---: |
| `[7.0, 10.0)` | **2D Window** | Bright All-Sky | 127 | 0.0194 | 0.1169 | **`6.04×`** | `[2.93, 14.67]` | `0.0%` | **`40.9%`** |
| `[10.0, 11.5)` | **2D Window** | Bright All-Sky | 273 | 0.0185 | 0.1179 | **`7.91×`** | `[3.61, 16.82]` | `0.0%` | **`42.1%`** |
| `[11.5, 12.5)` | **2D Window** | Bright All-Sky | 447 | 0.0181 | 0.1416 | **`7.52×`** | `[3.34, 19.10]` | `0.0%` | **`48.8%`** |
| `[12.5, 13.0)` | **2D Window** | Bright All-Sky | 435 | 0.0209 | 0.1396 | **`6.30×`** | `[2.89, 13.87]` | `0.7%` | **`47.8%`** |
| **`[13.0, 14.0)`** | **1D Window** | Transition All-Sky | 745 | 0.0207 | 0.0655 | **`3.33×`** | `[1.63, 6.37]` | `0.0%` | **`15.2%`** |
| `[14.0, 16.0)` | 1D Window | All-Sky Thumbnail | 432 | 0.0185 | 0.0714 | **`3.87×`** | `[2.00, 8.18]` | `0.2%` | **`20.8%`** |
| `[16.0, 18.0)` | 1D Window | All-Sky Thumbnail | 591 | 0.0203 | 0.0723 | **`3.58×`** | `[1.81, 8.79]` | `0.3%` | **`20.5%`** |
| `[18.0, 19.5)` | 1D Window | All-Sky Thumbnail | 976 | 0.0229 | 0.0653 | **`2.83×`** | `[1.45, 6.01]` | `1.8%` | **`16.9%`** |
| `[19.5, 22.0)` | 1D Window | All-Sky Thumbnail | 1,555 | 0.0308 | 0.0660 | **`2.10×`** | `[1.12, 4.07]` | `3.0%` | **`14.7%`** |
| **All Bright 2D (`G ∈ [7, 13)`)** | **2D Window** | **`N = 1,282` (`12/12` HP0)** | **1,282** | **0.0192** | **0.1302** | **`6.99×`** | **`[3.21, 16.5]`** | **`0.23%`** | **`46.3%`** |
| **All-Sky Thumbnail Total** | Mixed (85% $G\ge 16$) | `N = 3,664` (`12/12` HP0) | 3,664 | 0.0248 | 0.0673 | **`2.66×`** | `[1.37, 5.95]` | `2.0%` | **`17.1%`** |

- **Physical & Instrumental Origin (Sharp `G = 13` Window-Class Step + Strong Ecliptic Scan-Law Anisotropy):**
  1. Right across Gaia's **`G = 13.0` 2D → 1D CCD window-class boundary**, `ipd_gof_harmonic_amplitude` exhibits a sharp **`2×` median step (`0.1396 → 0.0655`, ratio `6.30× → 3.33×`)** and a **`3.1×` jump in clean stars failing the classic DR3 `> 0.15` blend cut (`47.8% → 15.2%`)**.
  2. Across the entire bright 2D-window sky ($G < 13$, $N = 1,282$), **nearly half (`46.3%`) of all mutually clean single-like stars (`RUWE < 1.2`) fail the classic DR3 `> 0.15` blend cut** (vs `0.23%` in DR3; Spearman $\rho = +0.238$), matching Wave 4's `45.7%` finding on `gaia_source_priority_join.parquet` (`RUWE < 1.2`) while explaining Wave 4's even larger `41.5×` jump on high-RUWE/RV binary outliers (`unmodeled_ruwe_rv_outliers.parquet`).
  3. **Scan-law spatial anisotropy caution:** Inside high-ecliptic-latitude North Ecliptic Pole pixel `hp0 = 3` (dense, isotropic scan angles), only **`6.8%`** of bright clean `G < 13` stars exceed `0.15`, compared to **`50.2%`** across the other 11/12 of the sky (`hp0 ≠ 3`) — demonstrating why regional/unrandomized SQL sampling can misestimate DR4 `ipd_gof_harmonic_amplitude` thresholds by `> 4×`.

### 4.2 Key Discovery #2: Other Significant DR3 → DR4 Shifts (Error-Model & GSP-Phot Recalibrations) vs Clean Scale-Stable Columns

Full results are exported in `code/wave6/trackD/dr3_dr4_scale_shifts_summary.csv` (`80` rows = `60` all-sky + `20` bright, `73` distinct columns) and plotted in `fig2_dr3_dr4_scale_shifts.png` Panel A. Signed columns (`mh`, `mh_gspspec`, `astrometric_gof_al`, `rv_renormalised_gof`) are reported strictly via **additive median shifts** (no ratio on signed subsets), and zero-inflated `astrometric_excess_noise` explicitly discloses `N_pos / N_tot`:

| Category | Column (`DR4` vs `DR3`) | Sample ($N$, `N_pos`) | Med DR3 | Med DR4 | Pairwise Ratio | Med `(DR4−DR3)` | Spearman $\rho$ | Physical / Pipeline Interpretation |
| :--- | :--- | :--- | ---: | ---: | ---: | ---: | ---: | :--- |
| **Anomalous Quality Shift** | **`ipd_gof_harmonic_amplitude`** | Bright All-Sky (`1,282`, `1,282`) | `0.0192` | `0.1302` | **`6.99×`** | `+0.1063` | `+0.238` | **Unique upward quality-metric shift** (`46.3%` exceed DR3 `>0.15` cut for $G<13$ 2D windows). |
| **Error-Model Shift** | **`vbroad_error`** | Bright All-Sky (`355`, `355`) | `3.382` | `0.663` | **`0.221×`** | `-2.599` | `+0.896` | **`4.5×` drop** (far beyond `√(66/34)=1.39×`); `vbroad` itself is `0.978×`! DR3 `vbroad/vbroad_error` S/N cuts jump `~4.5×`. |
| **Error-Model Shift** | **`astrometric_excess_noise`** | Bright All-Sky (`1,282`, **`436` pos; `66.0%` zero in DR4**) | `0.0779` | `0.000` | **`0.201×`** *(on `436` pos)* | `-0.0719` | `+0.371` | **`5.0×` drop** on positive subset (`66.0%` drop to exact `0` in DR4; improved bright-star calibration). |
| **GSP-Phot Recalibration** | **`mh`** (`mh_gspphot`) | All-Sky (`1,506`) | `-0.775` | `-0.061` | *(additive only)* | **`+0.655 dex`** | `+0.532` | Major recalibration removing DR3's notorious metal-poor GSP-Phot bias. |
| **GSP-Phot Recalibration** | **`ag`** (`ag_gspphot`) | All-Sky (`1,506`) | `0.285` | `0.676` | **`1.95×`** | `+0.212 mag` | `+0.747` | Systematic upward `A_G` shift in DR4 `ap_xp` (`extinction_origin='ap_xp'`). |
| **GSP-Phot Recalibration** | **`ebpminrp`** (`ebpminrp_gspphot`) | All-Sky (`1,506`) | `0.157` | `0.342` | **`1.81×`** | `+0.092 mag` | `+0.748` | Tracks DR4 `ag` recalibration. |
| **GSP-Phot Recalibration** | **`distance_gspphot`** | All-Sky (`1,506`) | `1,221 pc` | `2,490 pc` | **`1.67×`** | `+946 pc` | `+0.556` | Upward spectrophotometric distance shift (coupled to `ag`/`mh`/`teff +284 K`). |
| **GSP-Spec / ESP-CS** | `mh_gspspec` / `activityindex` | Bright All-Sky (`935` / `459`) | `-0.140` / `0.00617` | `+0.016` / `0.00830` | *(additive)* / `0.872×`*(pos)* | `+0.118 dex` / `+0.00289 nm` | `+0.801` / `+0.474` | Modest zero-point updates (`activityindex` `N_pos = 312/459`). |
| **Expected `66/34` Scaling** | `astrometric_n_obs_al`, `chi2_al`, `rv_nb_transits`, `phot_g_n_obs` | All-Sky (`3,664`) | — | — | **`1.85–1.94×`** | — | `+0.76–0.86` | Exact `66 / 34 = 1.941×` mission-duration scaling. |
| **Expected `66/34` Scaling** | `pmra_error`, `pmdec_error` | All-Sky (`3,664`) | `0.273` | `0.096` | **`0.345–0.349×`** | — | `+0.98–0.99` | Exact `(66/34)^-1.5 = 0.370×` proper-motion baseline gain. |
| **Expected `66/34` Scaling** | `parallax_error`, `ra_error`, `dec_error`, `radial_velocity_error` | All-Sky (`3,664`) | — | — | **`0.55–0.68×`** | — | `+0.93–0.99` | Expected `~1/√1.94 = 0.72×` + calibration gain. |
| **Scale-Stable (CLEAN)** | `ruwe` (`1.006×`), `astrometric_gof_al` (`+0.23`), `ipd_frac_multi_peak`, `ipd_frac_odd_win`, `rv_renormalised_gof` (`+0.05`), `rv_amplitude_robust` (`1.14×`), `rv_chisq_pvalue` (`1.05×`), `vbroad` (`0.98×`), `mass_flame` (`1.00×`), `radius_flame` (`0.99×`), `lum_flame` (`1.06×`), `age_flame` (`1.02×`), `ew_espels_halpha` (`0.88×`), `teff_gspspec` (`0.99×`), `logg_gspspec` (`1.03×`) | `355–3,664` | — | — | **`0.88–1.14×`** | `~0` | `+0.25–0.998` | **No anomalous silent scale shift!** (`radius_flame ρ=0.998`, `lum_flame ρ=0.998`, `teff_gspspec ρ=0.963`). |

---

## 5. Honest Clean Verifications (Verified Clean Tables & Cleared False Alarms)

Equally important in a rigorous forensic audit is separating genuine bugs from verified-clean tables and cleared candidates:
1. **`AllSourcePhotometry.correlation_metric_diag_dist` (`unit="deg"`, `ucd="stat.correlation"`):** Initially flagged as a dimensionless UCD carrying an angular unit; empirically verified `[0.0036, 89.9998]` — it is genuinely an angle in **degrees (`[0°, 90°]`)**. **VERIFIED CLEAN.**
2. **`VariCepheid.orbit_tp` (`27` populated rows across `19,339` Cepheids):** Bound to `ref="ref_JD_BARYCENTRIC"` (`2455197.5`); verified across all `27` archive rows via ESA TAP to span `[967.15, 2147.68] d` (`mean = 1766.88 d`) — **genuinely `J2010.0`**, NOT shifted to `J2017.5`! **VERIFIED CLEAN.**
3. **All other `J2010.0` `<TIMESYS>`-bound epoch tables empirically verified on real shard rows:** `VariEclipsingBinary.reference_time` (`2621–3190 d`), `VariLongPeriodVariable.model_reference_time` (`2665–3121 d`), `VariCepheid.reference_time_g` (`1392–2033 d`), `VariRrlyrae.reference_time_g` (`1704–1826 d`), `VariCompactCompanion.t0_*` (`2159–3181 d`), `VariRotationModulation.segments_model_reference_time` (`1707–2443 d`), `GravLensObservation.epoch` (`1705–3667 d`), `GravLensOutlier.epoch` (`1705–3667 d`), `OnboardSsoAfDetection.epoch` (`1666–3672 d`), `CrowdedFieldEpochPhotometry.g_obs_time` (`1883–3572 d`), `RvsEpochParametersDouble.obs_time_rv` (`1705–3667 d`), `SsoSource.ref_epoch_phot` (`1667–3671 d`) — all genuinely match `JD 2455197.5` (`J2010.0`). **VERIFIED CLEAN.**
4. **PV angular & variability unit checks empirically cleared:** `RvCombinedOrbitalSolutions`, `RvConstrainedSingleSystems`, `RvConstrainedMultipleSystems` `argument_periastron*` (`unit="rad"`) genuinely span `[0.005, 6.280] rad`; `VariPlanetaryTransit.transit_depth` (`unit="mmag"`) genuinely spans `[7.01, 20.76] mmag`; `NssResolvedPairSupp` `ra_diff`/`dec_diff` (`unit="deg"`) genuinely span `±0.005 deg` with `mas` errors; `NssNonLinearSpectro` velocity derivatives (`km.s**-1.d**-n`) match physical scales; `GaiaExoplanetCandidates` (`9,595` rows, 7 ID/metadata columns) is clean.
5. **Archive-wide structural invariants verified `100%` clean across all `142` tables:**
   - **`0 / 142`** tables have a stale `COOSYS` epoch (every `COOSYS` in Gaia DR4 is cleanly stamped `epoch="2017.5"`).
   - **`0 / 6,076`** `<FIELD>` elements have a dangling `ref="..."` pointing to a nonexistent `TIMESYS`/`COOSYS`/`GROUP` ID.
   - **`0 / 142`** tables have any Parquet-schema vs VOTable-XML column mismatch.
   - **`0`** genuine physical-unit conflicts exist between ARI Heidelberg TAP and ESA VOParquet XML across overlapping tables (all 180 raw string differences are purely syntactic VOUnit notation such as `um**-1` vs `1 / um` or `pixel` vs `pix`).

---

## 6. Artifacts, Verification Scripts, & Figures (`code/wave6/trackD/`)

All scripts, verbatim XML headers, summary CSVs, persisted empirical JSON caches, and figures are stored cleanly inside `code/wave6/trackD/`:

- **Standalone Offline Deterministic Verifier (`12/12` PASS):** [`code/wave6/trackD/verify_all_trackD_findings.py`](../code/wave6/trackD/verify_all_trackD_findings.py) → [`verification_assertions.json`](../code/wave6/trackD/verification_assertions.json)
- **Complete 142-Table Audit Ledger:** [`code/wave6/trackD/archive_142_tables_audit.csv`](../code/wave6/trackD/archive_142_tables_audit.csv)
- **Complete 80-Pair DR3 → DR4 Scale-Shift Table (`73` distinct columns):** [`code/wave6/trackD/dr3_dr4_scale_shifts_summary.csv`](../code/wave6/trackD/dr3_dr4_scale_shifts_summary.csv)
- **Persisted Offline Empirical Evidence Caches:** [`empirical_verification_results.json`](../code/wave6/trackD/empirical_verification_results.json) (`VariMicrolensing` all `1,360` rows, `GbotObservation` all `6,226` rows, `VariAgn` all `1,966,371` rows, `GumSn` all `4,862` rows, `SsoObservation`, `CommandedScanLaw`), [`empirical_verification_part2.json`](../code/wave6/trackD/empirical_verification_part2.json), [`allsky_bright_dr3_dr4_patch.json`](../code/wave6/trackD/allsky_bright_dr3_dr4_patch.json), plus `cache/{dr3_dr4_clean_matched,dr3_dr4_bright_allsky_clean,dr3_dr4_g13_14_allsky_clean,vari_microlensing_all_1360,ResolvedPairOrbit,RvConstrainedSingleSystems,RvConstrainedMultipleSystems,RvCombinedOrbitalSolutions}.parquet`.
- **Empirical Proof Figures:**
  - [`code/wave6/trackD/fig1_archive_defects_overview.png`](../code/wave6/trackD/fig1_archive_defects_overview.png) (4-panel empirical proof of `NEW-02` `ApEmission` `mm`-vs-`nm`, `NEW-04a` `ResolvedPairOrbit` J2017.5 sky-position collapse `20.25 mas` vs `159.49 mas`, `NEW-04b` `RvConstrainedSingleSystems` dual-`TIMESYS` phase collapse, and `NEW-03` `VariMicrolensing` all `1,360` events `+5,197.5 d` split)
  - [`code/wave6/trackD/fig2_dr3_dr4_scale_shifts.png`](../code/wave6/trackD/fig2_dr3_dr4_scale_shifts.png) (2-panel all-sky `12/12` HEALPix DR3 $\to$ DR4 scale-shift summary + sharp `G = 13.0` 2D/1D CCD window-class step across `N = 5,691` unique clean stars)
- **Verbatim Cached XML Headers (`142` files):** `code/wave6/trackD/xml_headers/*.xml`
- **Crawler & Live Verification Scripts:** `crawl_cdn77_footers.py`, `audit_all_voparquet_xml.py`, `verify_empirical_rows.py`, `verify_empirical_part2.py`, `run_pv_and_dr3_dr4_audit.py`, `esa_tap_final_checks.py`, `esa_tap_bright_and_rpo.py`, `patch_redteam_allsky_and_cache.py`.
