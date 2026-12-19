# Technical Metadata Disclosure to ESA Gaia DPAC: Three Machine-Readable Schema Defects in Gaia DR4 Orbital Tables (VOParquet XML & TAP Data Model)

- **Prepared:** `2026-12-19 UTC` (`v1.0.1` — Disclosed to ESA Gaia Helpdesk `2026-12-19`; frozen Zenodo archive `doi:10.5281/zenodo.25403308`)
- **Severity:** **High (Silent Systematic Phase Error of `+2,739.375 d` in IVOA-Compliant Parsers; Unit Mismatch in Upstream TAP/Data Model)**
- **Affected Gaia DR4 Products:**
  - **Primary Defect (`t_periastron*` `<TIMESYS>` contradiction):** `NssTwoBodyOrbit`, `NssTwoBodyOrbitSupp`, `RvsTwoBodyOrbit`, `BhTwoBodyOrbit`, `NssMultipleOrbits`, `NssMultipleOrbitsSupp`, and `RvCombinedOrbitalSolutions` (**`6,595,803` primary orbital solutions** + `2,626+` secondary orbits).
  - **Secondary Defect A (`eclipse_time_*` missing `ref=`):** `NssTwoBodyOrbit` (**`1,188,430` populated rows**) and `NssTwoBodyOrbitSupp` (identical XML defect; `0` populated rows).
  - **Secondary Defect B (`arg_periastron2*` velocity unit `km/s` on degree values):** Upstream Gaia DR4 Data Model / TAP schema **and** VOParquet XML for `NssMultipleOrbits` & `NssMultipleOrbitsSupp` (**`2,623` populated rows**).
- **Status vs. ESA Gaia DR4 Known Issues (`cosmos.esa.int`):** Verified unreported as of `2026-12-18 UTC`.
- **Included Reproducer & Proof Bundle (`esa_bug_evidence/`):**
  - `reproduce_dr4_tperi_bug.py` (standalone Python reproducer; zero non-standard repo dependencies; verifies live ESA CDN77 footers + 8 orbits)
  - `esa_voparquet_xml_extract.txt` (verbatim `IVOA.VOTable-Parquet.content` v1.0 extracts)
  - `repro_results.json` (structured 8-orbit + 3 cross-table empirical verification JSON)
  - `tperi_bug_proof.png` & `gate4_t_periastron_proof.png` (independent phase-folded empirical proofs)
  - `MANIFEST_SHA256.txt` (at release root; cryptographic `shasum -a 256` manifest)

---

## 1. Executive Summary (Diplomatic Clarification of Scope)

We wish to emphasize at the outset that **the numerical values stored in `t_periastron`, `t_periastron1`, and `t_periastron2` across Gaia DR4 are internally consistent and accurately referenced to the intended Gaia DR4 astrometric reference epoch `J2017.5 TCB` (`JD 2457936.875`)**.

The defects documented here are **machine-readable metadata mismatches** in ESA's official Gaia DR4 **IVOA VOParquet v1.0 XML headers** (`IVOA.VOTable-Parquet.content`) and, for `arg_periastron2`, in the **upstream Gaia DR4 Data Model / TAP schema**:

1. **Primary Defect — `t_periastron*` Bound to `<TIMESYS timeorigin="2455197.5">` (`J2010.0`) Instead of `2457936.875` (`J2017.5`):**
   - Every Gaia DR4 orbital VOParquet table binds `t_periastron` (and `t_periastron1`/`t_periastron2`) via `ref="ref_JD_BARYCENTRIC"` to `<TIMESYS ID="ref_JD_BARYCENTRIC" timeorigin="2455197.5" timescale="TCB" refposition="BARYCENTER"/>` — **byte-for-byte identical** to the `<TIMESYS>` binding of `RvsEpochParametersSingle.obs_time_rv`, `RvsEpochParametersDouble.obs_time_rv`, `EpochPhotometry.{g,bp,rp}_obs_time`, and `VariCompactCompanion.t0_{g,bp,rp}`, all of which genuinely use `JD 2455197.5` (`J2010.0 TCB`).
   - Per IVOA VOTable 1.4/1.5 §3.5, `<TIMESYS timeorigin=...>` is normative machine-readable metadata. Any standards-compliant parser (`astropy.io.votable`, TOPCAT/STILTS, PyVO) combining DR4 orbital solutions with DR4 epoch RVs, DR4 epoch astrometry, or external ground-based spectroscopy silently injects an exact **`7.5 × 365.25 = +2,739.375000`-day** phase offset.
2. **Secondary Defect A — `eclipse_time_primary` & `eclipse_time_secondary` Omit `ref=`:**
   - In `NssTwoBodyOrbit` (`1,188,430` populated rows; `0` populated rows in `NssTwoBodyOrbitSupp`), both eclipse-epoch columns carry `unit="d" ucd="time.crossing"` with **`ref` omitted**, leaving `<TIMESYS timeorigin="2455197.5"/>` as the sole `<TIMESYS>` declared in the file, even though their numerical values are referenced to **`J2017.5`** (`96.45%` positive; proven tied to `t_periastron` with `median(|Δφ|) = 0.000000` across `1,143,300` near-circular eclipsing binaries).
3. **Secondary Defect B (Upstream Data Model + TAP + VOParquet) — `arg_periastron2` & `arg_periastron2_error` Declare `km/s` Instead of `deg`:**
   - Both the **upstream Gaia DR4 TAP / Data Model schema** (`unit='km / s'`, verified on ARI Heidelberg TAP and ASI/SSDC Gaia DR4 Data Model) and the **VOParquet XML headers** (`unit="km.s**-1"`) declare velocity units on `arg_periastron2` and `arg_periastron2_error` across `NssMultipleOrbits` (`2,586` populated rows) and `NssMultipleOrbitsSupp` (`37` populated rows; **`2,623` total**), despite storing angles in **degrees** (`[0.0000, 359.7444]`). Smoking gun: in both tables, `max(arg_periastron2_error) = 572,957,786,112.0` $\equiv 10^{10}\,\mathrm{rad} \times (180/\pi)\,\mathrm{deg}$.
4. **Community Schema Advisories (Section 6):** We append two brief non-bug schema notes that may assist DR4 users: (i) `EpochAstrometryGoldenSample` omits `<TIMESYS>` entirely on `obs_time_tcb` (`unit="ns"` since J2010.0), and (ii) following ESA's documented DR3 G-band-flux bug fix, DR4 `ipd_gof_harmonic_amplitude` shifts upward relative to DR3 even on mutually clean single stars (`2.10×–6.07×` across `N = 5,164` `RUWE < 1.2` stars; `41.45×` specifically on our `N = 345` `RUWE > 1.4` binary outlier sample), so legacy DR3 `> 0.15` blend cuts should not be ported blindly to DR4.

*(Note: `<VOTABLE version="1.5" xmlns="http://www.ivoa.net/xml/VOTable/v1.3">` is intentional per the IVOA VOTable 1.5 specification and is NOT flagged as a defect.)*

---

## 2. Primary Defect: Verbatim VOParquet XML Contradiction & Archive-Wide Scope

### 2.1 Verbatim XML Extracted from Official ESA CDN77 VOParquet Footers (`IVOA.VOTable-Parquet.version = 1.0`)

Across all 7 orbital tables (`BhTwoBodyOrbit`, `NssTwoBodyOrbit`, `NssTwoBodyOrbitSupp`, `NssMultipleOrbits`, `NssMultipleOrbitsSupp`, `RvsTwoBodyOrbit`, `RvCombinedOrbitalSolutions`), the Parquet footer metadata key `IVOA.VOTable-Parquet.content` contains:

```xml
<!-- Present in NssTwoBodyOrbit, NssTwoBodyOrbitSupp, BhTwoBodyOrbit, NssMultipleOrbits, NssMultipleOrbitsSupp -->
<COOSYS ID="ref_ICRS"     epoch="2017.5" system="ICRS"     refposition="BARYCENTER"/>
<TIMESYS ID="ref_JD_BARYCENTRIC" timeorigin="2455197.5" timescale="TCB" refposition="BARYCENTER"/>

<!-- Bound identically across all 7 orbital tables (t_periastron; t_periastron2 in NssMultipleOrbits*; t_periastron1/2 in RvCombinedOrbitalSolutions) -->
<FIELD name="t_periastron"
       datatype="double"
       ucd="time.epoch"
       unit="d"
       ref="ref_JD_BARYCENTRIC">
  <DESCRIPTION>Periastron epoch</DESCRIPTION>
</FIELD>
```

Compare this with `RvsEpochParametersSingle_000_001_001.parquet`, where `timeorigin="2455197.5"` **is** the true numerical zero-point (`obs_time_rv ∈ [1707, 3667] d`, calendar `2014.7–2020.1`):

```xml
<TIMESYS ID="ref_JD_BARYCENTRIC" timeorigin="2455197.5" timescale="TCB" refposition="BARYCENTER"/>
<FIELD name="obs_time_rv"
       datatype="double"
       ucd="time.epoch"
       unit="d"
       ref="ref_JD_BARYCENTRIC">
  <DESCRIPTION>Observing time</DESCRIPTION>
</FIELD>
```

Four untouched official ESA CDN77 Parquet shards (`BhTwoBodyOrbit.parquet`, `NssTwoBodyOrbitSupp_000_001_001.parquet`, `NssMultipleOrbits_000_001_001.parquet`, `RvsTwoBodyOrbit_000_001_001.parquet`) were additionally verified bit-for-bit against ESA's live `_MD5SUM.txt` (`4/4 MATCH`).

### 2.2 Archive-Wide Distribution Across All `6,595,803` Primary Orbital Rows (7 Tables)

All values below are verified directly against full Gaia DR4 orbital tables (with zero rounded `100.00%` overstatements and zero stale min/max values):

| ESA Gaia DR4 Table | Audited Column(s) | Populated Primary Rows | Min (d) | Median (d) | Max (d) | Fraction in `[-P/2, +P/2]` | Verification Method |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | :--- |
| **`NssTwoBodyOrbit`** | `t_periastron` | `5,901,111` | `-3,117.31` | `-0.000` | `+3,495.04` | **`99.9994%`** (`5,901,077`)* | XML + Full Table + Live RV & AL |
| **`NssTwoBodyOrbitSupp`** | `t_periastron` | `37,603` | `-2,767.58` | `-0.154` | `+2,830.12` | `100.0000%` (`37,603`) | XML + Full Table + Live RV |
| **`RvsTwoBodyOrbit`** | `t_periastron` | `638,966` | `-1,580.64` | `-0.262` | `+1,502.88` | `100.0000%` (`638,966`) | XML + Full Table + Live RV |
| **`BhTwoBodyOrbit`** (PV) | `t_periastron` | `126` | `-1,156.81` | `-2.007` | `+1,201.78` | `100.0000%` (`126`) | XML + Full Table + Live RV & AL |
| **`NssMultipleOrbits`** | `t_periastron` *(+2,589 `tp2`)* | `16,681` | `-2,357.03` | `-0.013` | `+2,291.91` | `100.0000%` (`16,681`) | XML + Full Table + Live RV |
| **`NssMultipleOrbitsSupp`** | `t_periastron` *(+37 `tp2`)* | `1,153` | `-2,128.26` | `+0.006` | `+2,021.46` | `100.0000%` (`1,153`) | XML + Full Table |
| **`RvCombinedOrbitalSolutions`** (PV) | `t_periastron1`, `t_periastron2` | `163` | `-4,225.9` | `+17.35` | `+2,819.9` | *(centered on J2017.5)* | XML Header + Value Distribution** |
| **Total Affected (7 Tables)** | **`t_periastron*`** | **`6,595,803`** | — | — | — | *(+`2,626+` secondary `tp2`)* | — |
| *Control:* `VariCompactCompanion` | `t0_g` (`ref_JD_BARYCENTRIC`) | `6,224` | `+2,159.34` | **`+2,692.31`** | `+3,181.02` | *(truly J2010.0)* | Matches XML `2455197.5` |

*\*Exact note on the `34` outliers in `NssTwoBodyOrbit`:* Exactly `34` rows out of `5,901,111` have `|t_periastron / period| > 0.5`; **all `34/34` are `solution_type == 'VIMO'`** (`t_periastron / period ∈ [-2.216, -0.518]`, numerical values `[-895.39, -362.74] d`, still near `J2017.5` / mission start, NOT `+2,739 d`).  
*\*\*Exact scope note on `RvCombinedOrbitalSolutions`:* Verified via its live CDN77 VOParquet XML header (`t_periastron1` and `t_periastron2` bound to `ref_JD_BARYCENTRIC`, `2455197.5`) and numerical value distribution (`N = 163`, median `+17.35 d`), whereas the 5 core tables (`NssTwoBodyOrbit`, `NssTwoBodyOrbitSupp`, `RvsTwoBodyOrbit`, `BhTwoBodyOrbit`, `NssMultipleOrbits`) were empirically RV-verified against live `RvsEpochParametersSingle` transits.

---

## 3. Empirical Triple-Blind Verification (`Δt₀ = +2,739.375000 d` to Sub-Minute Precision)

Three completely independent codebases evaluated published DR4 orbital elements directly against live ESA CDN77 `RvsEpochParametersSingle` (and `EpochAstrometryGoldenSample`) epochs with zero free orbital shape parameters:

### 3.1 Standalone Reproducer (`esa_bug_evidence/reproduce_dr4_tperi_bug.py`, 8 Orbits + 3 Cross-Table Checks)

Evaluating 8 high-S/N orbits spanning `P = 1.88 d` to `4,400 d` (`BhTwoBodyOrbit` + `NssTwoBodyOrbit`; visualized in `tperi_bug_proof.png`):

| Target (`source_id`) | Table | $N_{\rm RV}$ | $P$ (d) | $e$ | `Δφ` (cyc) | RMS (`2455197.5`) | RMS (`2457936.875`) | $\chi^2_\nu$ (`2455197.5`) | $\chi^2_\nu$ (`2457936.875`) | Free $\Delta t_0 \pm \sigma_{\rm eff}$ (d) | $\Delta t_0 - 2739.375$ (d) | $z$ |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Gaia-BH4 (`6081751760764752640`) | `BhTwoBodyOrbit` | 34 | 1.878 | 0.031 | 0.825 | 228.08 | 22.99 | 720.77 | 5.67 | `2739.37505 ± 0.00436` | `+0.000055` | `+0.01` |
| SB1 (`552611967772800`) | `NssTwoBodyOrbit` | 53 | 4.140 | 0.011 | 0.755 | 41.34 | 3.19 | 294.97 | 1.97 | `2739.37502 ± 0.01090` | `+0.000017` | `+0.00` |
| SB1 (`4974665563019499264`) | `NssTwoBodyOrbit` | 51 | 22.142 | 0.346 | 0.718 | 24.93 | 0.19 | 13,030.32 | 0.76 | `2739.37505 ± 0.00606` | `+0.000052` | `+0.01` |
| AS-SB1 (`453848476917961344`) | `NssTwoBodyOrbit` | 39 | 189.557 | 0.022 | 0.451 | 32.55 | 1.21 | 833.36 | 0.97 | `2739.36748 ± 0.26345` | `-0.007519` | `-0.03` |
| AS-SB1 (`6425795958477665280`) | `NssTwoBodyOrbit` | 72 | 726.230 | 0.793 | 0.772 | 23.86 | 0.25 | 21,730.06 | 2.02 | `2739.37556 ± 0.04776` | `+0.000555` | `+0.01` |
| AS-SB1 (`66627828480768`) | `NssTwoBodyOrbit` | 41 | 943.918 | 0.034 | 0.902 | 2.51 | 0.36 | 34.81 | 0.70 | `2738.57053 ± 2.37845` | `-0.804475` | `-0.34` |
| AS-SB1 (`472003196296355712`) | `NssTwoBodyOrbit` | 45 | 2583.139 | 0.202 | 0.060 | 3.83 | 1.55 | 8.29 | 0.96 | `2746.26630 ± 7.76945` | `+6.891302` | `+0.89` |
| Gaia-BH3 (`4318465066420528000`) | `BhTwoBodyOrbit` | 17 | 4399.627 | 0.739 | 0.623 | 47.27 | 1.61 | 1,154.88 | 1.12 | `2745.92587 ± 8.00323` | `+6.550868` | `+0.82` |

- **Inverse-variance weighted mean (8 orbits):** **`Δt₀ = +2,739.375053 ± 0.003360 d`** vs exact `7.5 × 365.25 = +2,739.375000 d` (residual **`+0.000053 d = +4.6 seconds`**, `z = +0.016σ`, global consistency `χ² = 1.572 / 8 dof`, cumulative **`ΣΔχ² = +2,322,574.79`**).
- **Cross-table checks on the same sources:** Gaia-BH3 in `NssTwoBodyOrbit` (`RMS 47.62 → 1.52 km/s`, `Δt₀ = 2738.953 ± 6.266 d`, `-0.07σ`) and `RvsTwoBodyOrbit` (`RMS 47.63 → 1.51 km/s`, `Δt₀ = 2741.152 ± 6.370 d`, `+0.28σ`); `66627828480768` in `RvsTwoBodyOrbit` (`RMS 1.50 → 0.59 km/s`, `Δt₀ = 2745.847 ± 3.405 d`).

### 3.2 Independent Cross-Table, Non-Modular & Along-Scan Astrometry Proofs (`gate4_t_periastron_proof.png`)

1. **14-Orbit Zero-Free-Parameter RV Proof Across All 5 Core Tables (`531` clean RVs, `0` free parameters):**
   - Literal XML `2455197.5`: $\chi^2_A = 3,166,932.26$ ($\chi^2_\nu = 5,964.09$) $\to$ True `J2017.5 = 2457936.875`: $\chi^2_B = 895.23$ ($\chi^2_\nu = 1.686$), **`Δχ² = +3,166,037.03`** (`14/14` unanimous).
   - 10 CU4 orbits (`403` RVs): `ΔT₀* = +2,739.3700 ± 0.0098 d` (`-7.2 min`, `-0.51σ`).
   - **Zero modulo-$P$ ambiguity:** Directly anchored by two single-star $P > 2739.375\text{ d}$ orbits — Gaia BH3 (`4318465066420528000`, `P = 4399.63 d`, `ΔT₀ = +2745.93 ± 7.50 d`) and `520352128482187136` (`RvsTwoBodyOrbit`, `P = 3598.22 d`, `ΔT₀ = +2750.76 ± 10.77 d`) — AND by a 27.4-year global Chinese Remainder Theorem scan over `ΔT₀ ∈ [-4000, +6000] d` (`0.05 d` step), which beats the second-deepest minimum anywhere in 10,000 days by `Δχ² = +104,217.4` and rules out all alternative Gaia epochs (`J2010.0`, `J2015.0`, `J2015.5`, `J2016.0`, `J2017.0`, `J2018.0`) by `Δχ² ≥ +780,000`.
2. **Independent 12-Orbit Zero-Free-Parameter Replication (`833` clean RVs, `4` catalogs including Gaia BH1 & BH2):**
   - $\chi^2_A = 1,030,797.31 \to \chi^2_B = 1,973.76$ (`Δχ² = +1,028,823.55`); 10 CU4 orbits (`744` RVs) give `χ²_ν = 0.904` and global scan `Δt = +2,739.37455 ± 0.01939 d` (`-38.6 s`, `-0.023σ`).
3. **Independent 1D Along-Scan Astrometry Proof (`EpochAstrometryGoldenSample`, `267` transits across 3 eccentric orbits):**
   - `Δχ²_AL = +40,813.5` in favor of `J2017.5`; on Gaia BH1 (`4373465352415301632`, `64` AL transits), residual RMS drops from `1.586 mas` (worse than a single-star fit!) to **`0.036 mas` (`36 μas`)** (`Δχ²_AL = +36,175.4`).
4. **Spacecraft `transit_id` Clock Verification (`obs_time_rv` Confirmed `J2010.0`):**
   - Matching `122` identical `transit_id` rows between `RvsEpochParametersSingle` and `EpochAstrometryGoldenSample` across 3 stars gives `obs_time_rv - t_AF = +57.5 to +58.3 s` — the physical Gaia focal-plane AF-to-RVS crossing time — confirming `obs_time_rv` genuinely uses `JD 2455197.5` (`J2010.0 TCB`).
5. **Archive-Wide `RvsTwoBodyOrbit ∩ NssTwoBodyOrbit` Cross-Table Tie:**
   - Across `33,219` shared eccentric ($e > 0.3$, $|\Delta P/P| < 0.002$, $P > 100\text{ d}$) orbits in both CU6 `RvsTwoBodyOrbit` and CU4 `NssTwoBodyOrbit`, `median(t_periastron_RVS - t_periastron_NSS) = -0.00045 d` (`-39 seconds`), confirming archive-wide agreement on `J2017.5`.

---

## 4. Secondary Defect A: `eclipse_time_primary` & `eclipse_time_secondary` Omit `ref=`

### 4.1 Verbatim XML Defect (`NssTwoBodyOrbit` & `NssTwoBodyOrbitSupp`)

```xml
<TIMESYS ID="ref_JD_BARYCENTRIC" timeorigin="2455197.5" timescale="TCB" refposition="BARYCENTER"/>
...
<FIELD name="eclipse_time_primary" datatype="double" ucd="time.crossing" unit="d">
  <DESCRIPTION>Time of mid-eclipse of the primary by the secondary</DESCRIPTION>
</FIELD>
<FIELD name="eclipse_time_secondary" datatype="double" ucd="time.crossing" unit="d">
  <DESCRIPTION>Time of mid-eclipse of the secondary by the primary</DESCRIPTION>
</FIELD>
```

Both columns omit `ref=` completely while `ref_JD_BARYCENTRIC` (`timeorigin="2455197.5"`) is the sole `<TIMESYS>` declared in the table.

### 4.2 Verified Archive-Wide Population & Exact `J2017.5` Phase Proof
- **Populated counts:** **`1,188,430` populated rows in `NssTwoBodyOrbit`** (`1,182,252` `EclipsingBinary`, `5,749` `EclipsingSpectroSB1`, `429` `EclipsingSpectroSB2`) and **`0 / 37,603` populated rows in `NssTwoBodyOrbitSupp`** (which shares the identical XML schema omission).
- **Distribution:** `eclipse_time_primary` spans `[-118.4163, +743.1811] d` with `median = +0.3084 d` and **`96.45%` positive** (wrapped mostly into `[0, ~1.5 P)` after `J2017.5`, NOT symmetric around zero; for `1,981` `P > 100 d` EBs, `median = +87.2 d`).
- **Exact phase tie to `J2017.5`:** Across all **`1,143,300` near-circular (`e < 0.01`) eclipsing binaries** with both `eclipse_time_primary` and `t_periastron` populated, the phase residual `|((eclipse_time_primary - t_periastron) / period - (90° - arg_periastron) / 360°) mod 1|` has **`median = 0.000000`** (`p90 = 0.00000`), proving directly that `eclipse_time_primary` and `eclipse_time_secondary` share the exact `J2017.5` (`JD 2457936.875`) origin.

---

## 5. Secondary Defect B (Upstream Data Model / TAP + VOParquet): `arg_periastron2` & `arg_periastron2_error` Declared in `km/s`

### 5.1 Upstream Gaia DR4 TAP Schema & VOParquet XML Evidence

This defect originates **upstream in the Gaia DR4 Data Model / TAP metadata**, propagating identically into TAP mirrors (`https://gaia.ari.uni-heidelberg.de/tap`, ASI/SSDC Gaia DR4 Data Model) AND into ESA's official VOParquet XML headers (`NssMultipleOrbits`, `NssMultipleOrbitsSupp`):

- **ARI Heidelberg TAP Schema (`gaiadr4.nss_multiple_orbits` & `gaiadr4.nss_multiple_orbits_supp`, queried `2026-12-18T09:33Z`):**
  - `arg_periastron`: `datatype='DOUBLE'`, `unit='deg'`, `ucd='src.orbital.periastron'`
  - **`arg_periastron2`**: `datatype='DOUBLE'`, **`unit='km / s'`**, `ucd='src.orbital.periastron'`
  - **`arg_periastron2_error`**: `datatype='REAL'`, **`unit='km / s'`**, `ucd='stat.error;src.orbital.periastron'`
- **Official ESA VOParquet XML (`NssMultipleOrbits.votable.xml` & `NssMultipleOrbitsSupp.votable.xml`):**
  ```xml
  <FIELD name="arg_periastron2" datatype="double" ucd="src.orbital.periastron" unit="km.s**-1">
    <DESCRIPTION>Argument of periastron of the outer system</DESCRIPTION>
  </FIELD>
  <FIELD name="arg_periastron2_error" datatype="float" ucd="stat.error;src.orbital.periastron" unit="km.s**-1">
    <DESCRIPTION>Standard error of Argument of periastron of the outer system</DESCRIPTION>
  </FIELD>
  ```

### 5.2 Empirical Proof That Stored Values Are Degrees (`2,623` Populated Rows)
- **`NssMultipleOrbits`:** `2,586` populated rows spanning `[0.0000, 359.7444]` (`median = 175.92`).
- **`NssMultipleOrbitsSupp`:** `37` populated rows spanning `[15.8100, 346.1032]` (`median = 208.27`).
- **Numerical Smoking Gun:** In **both** tables, **`max(arg_periastron2_error) = 572,957,786,112.0`**, which is literally:
  $$10^{10}\,\mathrm{rad} \times \frac{180^\circ}{\pi} = 5.72957795 \times 10^{11}\,\mathrm{deg}$$
  proving that ESA's numerical pipeline exported angles in **degrees** (converting an internal `1e10 rad` cap to degrees) while the metadata unit string `km / s` / `km.s**-1` was inadvertently copied from `semi_amplitude_primary2`.
- **Empirical RV Check (`5004137766041813888`, `SB1SB1`):** Interpreting `arg_periastron2` in degrees yields $\chi^2 = 28.84$ ($\chi^2_\nu = 0.67$) vs radians $\chi^2 = 1,039.48$ ($\chi^2_\nu = 24.17$).

---

## 6. Brief Community Schema Advisories (Distinct from the Three Formal Metadata Bugs)

1. **`EpochAstrometryGoldenSample` Omits `<TIMESYS>` in VOParquet XML:** Its `IVOA.VOTable-Parquet.content` header declares no `<TIMESYS>` element at all; `obs_time_tcb` (`unit="ns"`, `arraysize="*"`, `ucd="time.epoch"`) and `obs_time_bary_corr` (`unit="ns"`) carry `ref=None`, leaving their `J2010.0` (`JD 2455197.5`) origin undocumented in the XML header. Adding `<TIMESYS ID="ref_JD_BARYCENTRIC" timeorigin="2455197.5" timescale="TCB" refposition="BARYCENTER"/>` and `ref="ref_JD_BARYCENTRIC"` would make epoch-astrometry files self-describing under VOParquet v1.0.
2. **DR3 $\to$ DR4 Upward Shift in `ipd_gof_harmonic_amplitude` (Community Threshold Warning):** ESA's Gaia DR4 documentation notes that Gaia DR3/FPR `ipd_gof_harmonic_amplitude` contained a bug (computed from IPD G-band flux rather than IPD GoF) that was corrected in Gaia DR4 (where clean single stars have geometric mean `~0.066`). Users porting legacy Gaia DR3 binary/blend cuts (`ipd_gof_harmonic_amplitude > 0.15`) directly to Gaia DR4 should recalibrate their thresholds:
   - Across `N = 5,164` **mutually clean stars (`RUWE < 1.2` in both DR3 and DR4)** sampled across magnitude bins: pairwise median DR4/DR3 ratio increases monotonically with brightness from `2.10×` ($G \in [19.5, 22)$) to `3.58×` ($G \in [16, 18)$), `4.69×` ($G \in [7, 13]$, flipping `0.0% → 10.7%` above `0.15`), and **`6.07×`** ($G < 10$), with `2.0% → 17.1%` all-sky exceeding `0.15`.
   - Across our separate **`RUWE > 1.4` binary/RV outlier sample** (`N = 345` matched stars, `RUWE ∈ [1.404, 27.374]`, median `2.87`): DR3 median `0.0220` vs DR4 median `1.0629` (pairwise median ratio **`41.45×`**, Spearman `ρ = -0.0727`); and across `N = 680` `RUWE < 1.2` stars in our priority RV table, `45.7%` exceed `0.15`. Porting DR3's `0.15` cut unchanged therefore triggers widespread false-blend rejections in DR4.

---

## 7. Recommended Remediation for ESA Gaia DPAC

1. **VOParquet XML (`7` Orbital Tables):** Declare a dedicated J2017.5 `<TIMESYS>` element:
   ```xml
   <TIMESYS ID="ref_JD_BARYCENTRIC_J2017_5" timeorigin="2457936.875" timescale="TCB" refposition="BARYCENTER"/>
   ```
   and bind `t_periastron`, `t_periastron1`, `t_periastron2`, `eclipse_time_primary`, and `eclipse_time_secondary` to `ref="ref_JD_BARYCENTRIC_J2017_5"`.
2. **Gaia DR4 Data Model, TAP Services & VOParquet XML (`NssMultipleOrbits`, `NssMultipleOrbitsSupp`):** Change `unit` on `arg_periastron2` and `arg_periastron2_error` from `km / s` (`km.s**-1`) to **`deg`**.
3. **ESA Gaia DR4 Known Issues Erratum:** Post a brief Known Issues notice advising VOParquet and TAP users that:
   - `t_periastron*` and `eclipse_time_*` are numerically referenced to `J2017.5 TCB` (`JD 2457936.875`), not the `2455197.5` (`J2010.0`) `<TIMESYS>` declared in the VOParquet headers;
   - `arg_periastron2` and `arg_periastron2_error` store degrees despite their `km/s` unit metadata.

---

## 8. Reproduction Instructions

To reproduce the primary XML contradiction and 8-orbit empirical verification live against ESA CDN77 (standard scientific Python only: `numpy`, `scipy`, `pyarrow`, `requests`, `matplotlib`; outputs are written to `./repro_live_output/` so frozen release checksums remain untouched):

```bash
python3 esa_bug_evidence/reproduce_dr4_tperi_bug.py
```

All frozen release files are cryptographically indexed in `MANIFEST_SHA256.txt` and verified offline in `< 5 s` via `python3 verify_release_offline.py`.
