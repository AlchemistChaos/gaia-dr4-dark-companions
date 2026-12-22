# Gaia DR4 Eclipsing-Binary Photometric Mass-Ratio Conditional Reliability Study (`N = 100` Matched `EclipsingBinary` × `SB2` Sample + External SB9 Benchmark)

**Track:** Wave 9 / Track 9C (Part B)  
**Date:** 2026-12-22  
**Status:** Independently Verified & Visually Audited  
**Primary Script:** [`eb_mass_ratio_reliability_study.py`](./code/wave9/track9C/eb_mass_ratio_reliability_study.py)  
**Receipts & Data:** [`eb_mass_ratio_reliability_receipt.json`](./code/wave9/track9C/eb_mass_ratio_reliability_receipt.json), [`eb100_matched_catalog.csv`](./code/wave9/track9C/eb100_matched_catalog.csv)  
**Diagnostic Figure:** [`fig_dr4_eb_q_reliability.png`](./code/wave9/track9C/fig_dr4_eb_q_reliability.png)

---

## 1. Executive Summary

We present an independent, conditional reliability assessment of pure photometric mass ratios (`mass_ratio`) published for `solution_type = 'EclipsingBinary'` entries ($N = 1{,}182{,}252$ solutions) in ESA *Gaia* DR4 `nss_two_body_orbit`, benchmarked directly against high-precision double-lined spectroscopic mass ratios (`q_RV = K1 / K2`) from both *Gaia* DR4 itself (`nss_two_body_orbit` + `nss_multiple_orbits`) and the external Ninth Catalogue of Spectroscopic Binary Orbits (SB9).

Across **100 unique systems** having separate *Gaia* DR4 `EclipsingBinary` and double-lined spectroscopic (`SB2`, `SB2ScanAngleK1`, `SB2SB1`, `SB2TrendSB1`) solutions satisfying tight period agreement ($|\Delta P / P| < 0.1\%$), abundant secondary velocities ($N_{\mathrm{RV2,good}} \ge 15$), and precise spectroscopic mass-ratio errors ($\sigma(K_1/K_2)/(K_1/K_2) < 5\%$), folding both ratios to $\min(q, 1/q)$ to remove all primary/secondary label-swap ambiguity:

- **35 / 100 systems (`35.0%`, Wilson 95% CI `[26.4%, 44.7%]`) disagree by more than a factor of 2** between photometric and spectroscopic mass ratios, and **8 / 100 (`8.0%`) disagree by more than a factor of 10** (up to `30.1×`).
- **Direction of bias is overwhelmingly one-sided:** **33 / 35 (`94.3%`)** of `> 2×` discrepancies are **photometric underestimates** ($q_{\mathrm{phot}} \ll q_{\mathrm{RV}}$), turning near-equal-mass SB2 pairs (median $q_{\mathrm{RV}} = 0.926$) into apparent extreme mass-ratio binaries ($q_{\mathrm{phot}} = 0.03$–$0.35$).
- **Ordinary two-body SB2s are not immune:** Restricting strictly to `nss_two_body_orbit` `solution_type = 'SB2'` ($N = 82$) still yields **27 / 82 (`32.9%`)** disagreements `> 2×` and **6 / 82 (`7.3%`)** disagreements `> 10×`.
- **Independent external SB9 validation confirms the contrast:** Against SB9 SB2 orbits ($|\Delta P/P| < 0.5\%$, sky match $< 5''$), pure photometric `EclipsingBinary` solutions fail `> 2×` in **18 / 76 (`23.7%`, `6 / 76 > 10×`, `15 / 18` underestimates; `17 / 70` at `< 2''`)**, whereas spectroscopically anchored joint **`EclipsingSpectroSB2`** solutions achieve **0 / 40 (`0.0%`, max ratio `1.65×`, median `1.037×`)** failures!
- **Smoking-gun physical diagnostic — Roche fill-factor inversion & shallow eclipses:** The catastrophic tail is **not** driven by sparse *Gaia* cadence (`p = 0.83`), `RUWE` (`p = 0.28`), or `IPD` (`p = 0.57`). Instead, it arises from the classic photometric $q$–$i$–$(r_1,r_2)$–$\ell_3$ light-curve degeneracy in shallow/partial or third-light-diluted eclipses (primary eclipse depth `< 0.35 mag`: `22 / 42 = 52.4%` vs. `≥ 0.55 mag`: `3 / 32 = 9.4%`, Fisher $p = 0.0028$), which manifests in the catalog as an artificial **"fake semi-detached / fake Algol" Roche fill-factor inversion** where the photometrically less-massive component fills a larger fraction of its Roche lobe than the more-massive component:
  - Orientation-invariant $f_{\mathrm{light}} > f_{\mathrm{heavy}}$: **33 / 72 (`45.8%`)** fail `> 2×` and **8 / 8 (`100%`)** of `> 10×` failures occur here, versus **2 / 28 (`7.1%`, `0 > 10×`)** when $f_{\mathrm{light}} \le f_{\mathrm{heavy}}$ (Fisher $p = 1.59 \times 10^{-4}$).
  - Raw $f_2 > f_1$: **30 / 46 (`65.2%`)** vs. **5 / 54 (`9.3%`, `0 > 10×`)** (Fisher $p = 3.52 \times 10^{-9}$).
  - **Combined danger zone (`f2 > f1` and primary depth `< 0.35 mag`):** **21 / 22 (`95.5%`)** fail by `> 2×` (`6 > 10×`, median discrepancy `6.29×`)!
  - **Archive-wide relevance:** Across all `1,182,252` pure photometric `EclipsingBinary` rows in DR4, `91.3%` fit $q$ freely (`Mass*`), `34.1%` (`403,021` systems) report folded $q < 0.2$ (`12.3%` / `145,986` report $q < 0.1$), and **`85.4%`** exhibit $f_{\mathrm{light}} > f_{\mathrm{heavy}}$—exactly **$2.00\times$ higher** than the **`42.7%`** rate in spectroscopically constrained `EclipsingSpectroSB2` ($N = 429$).

**Crucial framing caveat:** Because our `N = 100` sample consists specifically of systems with *separate* `EclipsingBinary` and `SB2` entries (rather than converged joint `EclipsingSpectroSB2` solutions), it preferentially selects hierarchical triples (`15%` in `nss_multiple_orbits`), poorer photometric fits (median EB `gof = 17.9` vs. `9.1` in `EclipsingSpectroSB2`), and systems whose photometric-only parameters conflicted with RVS velocities. Accordingly, **these results do not claim a coding bug in ESA's eclipsing-binary pipeline**; rather, they establish a quantitative **conditional reliability map** demonstrating that photometric `mass_ratio` values in `gaiadr4.nss_two_body_orbit` should not be used blindly as physical mass ratios for population inference or compact-companion searches without eclipse-depth and Roche fill-factor conditioning.

---

## 2. Independent Verification of Codex 6.3 Max (Section 12B) Benchmarks

| Benchmark Metric | Codex 6.3 Max Claim | Independent Reproduction (Track 9C) | Match Status |
|---|---:|---:|---|
| Matched `EclipsingBinary` × `SB2` (`nss_two_body_orbit` + `nss_multiple_orbits`, `\|ΔP/P\| < 0.1%`, `N_RV2 ≥ 15`, `σ_q/q < 5%`) | `100` | **`100`** (`82 SB2`, `3 SB2ScanAngleK1`, `14 SB2SB1`, `1 SB2TrendSB1`) | **EXACT** |
| Folded `min(q, 1/q)` disagreement `> 2×` | `35 / 100` | **`35 / 100`** (`33 / 35` underestimate $q_{\mathrm{phot}} < q_{\mathrm{RV}}$) | **EXACT** |
| Folded `min(q, 1/q)` disagreement `> 10×` | `8 / 100` | **`8 / 100`** (`max = 30.06×`) | **EXACT** |
| Ordinary `SB2` subset disagreeing `> 2×` | `27 / 82` | **`27 / 82`** (`32.9%`; `6 / 82 > 10×`) | **EXACT** |
| Pure photometric `EclipsingBinary` vs. external SB9 (`> 2×`) | `18 / 75` | **`18 / 76`** (`sep < 5''`, `23.7%`, `6 > 10×`, `15/18` underest.; `17 / 70` at `< 2''`) | **VERIFIED** ($\pm 1$ match-radius star) |
| Joint `EclipsingSpectroSB2` vs. external SB9 (`> 2×`) | `0 / 40` | **`0 / 40`** (`max = 1.650×`, median `1.037×`) | **EXACT** |
| Showcase `HIP 108478 / κ¹ Ind` (`Gaia DR4 6410494364389396992`) | `q_phot = 0.0497 ± 0.0136`, `q_RV = 0.8855`, `q_SB9 ≈ 0.8941` | **`q_phot = 0.04970 ± 0.01361`**, **`q_RV = 0.88553`**, **`q_SB9 = 0.89411`** (`17.82×` vs. Gaia RV; `17.99×` vs. SB9) | **EXACT** |

---

## 3. Anti-Scoop & Literature Audit (Through 2026 December 21/22 UTC)

To verify whether DPAC or any external group has already quantified this photometric-vs.-SB2 mass-ratio reliability rate for *Gaia* DR4, we audited four independent sources:

1. **ESA *Gaia* DR4 Known Issues (live retrieval 2026-12-21 UTC; [`esa_dr4_known_issues_20261221.txt`](./code/wave9/track9C/esa_dr4_known_issues_20261221.txt)):**
   - Contains **0 occurrences** of `mass_ratio` reliability warnings for `EclipsingBinary`.
   - Lists two `EclipsingSpectroSBx` entries (both published 2026-12-02): (a) 560 combined solutions retained despite rescaled RV uncertainties in the $F_2$ statistic, and (b) 686 `EclipsingSpectroSBx` solutions needing primary/secondary component swaps for visualization due to differing spectroscopic vs. spectrophotometric labeling conventions. Neither addresses the factor-of-2 to factor-of-30 bias in pure photometric `EclipsingBinary` mass ratios, and our folded $\min(q, 1/q)$ metric is **strictly invariant** to component-label swaps.
2. **Cached December 2026 *Gaia* DR4 Papers (`code/agy_beta/literature/papers/`, 37 preprints):**
   - Full-text grep across all 37 cached arXiv `2612.*` papers confirms zero empirical audits of `EclipsingBinary` `mass_ratio` vs. `SB2` `K1/K2`. Specifically:
     - `arXiv:2612.07386` (DU434 spectroscopic binaries & multiples) discusses `SB1` + `EclipsingBinary` combinations into `EclipsingSpectroSB1` (`5,749` systems), with `0` mentions of `mass_ratio`.
     - `arXiv:2612.04293` (OBA massive-star multiplicity PVP) summarizes NSS `solution_type` fractions and hierarchical triple period ratios without auditing photometric `EclipsingBinary` mass ratios.
     - `arXiv:2612.27483` (Pawlak et al., ellipsoidal compact companions) addresses ellipsoidal minimum mass ratios (`mMMR`) in `vari_compact_companion` (a completely separate pipeline and table from CU4 `nss_two_body_orbit` `EclipsingBinary`).
3. **Live arXiv / Web / Zenodo / Skydex Queries (2026-12-22 UTC):**
   - Searches across `arXiv:2612.*`, `gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu4nss/`, Zenodo, and Skydex confirm that while DPAC's companion astrophysical-modeling eclipsing-binary catalog paper (Siopis et al., *"The second Gaia catalogue of eclipsing binary candidates — astrophysical modelling"*) is listed as forthcoming alongside DR4 Chapter 11 documentation, no published paper or public Zenodo/Skydex analysis as of 2026 December 22 quantifies the empirical `EclipsingBinary` vs. `SB2`/`SB9` mass-ratio failure rate or identifies the Roche fill-factor inversion diagnostic.
   - **Priority framing:** Following disciplined scientific standards, we state simply that we found no prior published empirical quantification of the *Gaia* DR4 `EclipsingBinary` vs. `SB2` photometric mass-ratio discrepancy in the literature and ESA Known Issues reviewed through 2026 December 22.

---

## 4. Diagnostic Visualization

![Gaia DR4 Eclipsing-Binary Photometric Mass-Ratio Conditional Reliability](./code/wave9/track9C/fig_dr4_eb_q_reliability.png)

*Figure 1: Four-panel empirical audit of Gaia DR4 photometric eclipsing-binary mass-ratio reliability (`fig_dr4_eb_q_reliability.png`, visually verified). **(a)** Folded photometric vs. Gaia SB2 spectroscopic mass ratio across all `N = 100` tightly period-matched systems (`35/100 > 2×`, `8/100 > 10×`, `33/35` underestimates), colored by orientation-invariant Roche fill-factor inversion (`f_light > f_heavy`, red diamonds vs. normal `f_light <= f_heavy`, blue circles), highlighting `HIP 108478 / κ¹ Ind` (`17.8×`). **(b)** External SB9 benchmark contrasting pure photometric `EclipsingBinary` (`18/76 > 2×`, `6/76 > 10×`) with joint `EclipsingSpectroSB2` (`0/40 > 2×`, green squares). **(c)** Conditional `> 2×` failure rates with binomial Wilson 95% confidence intervals across physical and solver regimes. **(d)** Orientation-invariant Roche fill-factor diagnostic plane (`f_heavy` vs. `f_light`), showing `33/35` `> 2×` failures and `8/8` `> 10×` failures concentrated in the `f_light > f_heavy` half-plane.*

---

## 5. Physical & Statistical Driver Dissection

### 5.1 Master Conditional Reliability Table (`N = 100` EB × SB2 Sample)

| Regime / Conditioning Split | $N$ | Fail `> 2×` | Rate (Wilson 95% CI) | Fail `> 10×` | Median Discrep. | Med $q_{\mathrm{phot}}$ | Med $q_{\mathrm{RV}}$ | Fisher Exact $p$ |
|---|---:|---:|---|---:|---:|---:|---:|---:|
| **All matched EB × SB2** | **100** | **35** | **35.0% `[26.4, 44.7]`** | **8** | **1.46×** | **0.654** | **0.915** | — |
| **Raw fill inverted (`f2 > f1`)** | 46 | 30 | **65.2% `[50.8, 77.3]`** | **8** | **2.96×** | 0.262 | 0.921 | **$3.52 \times 10^{-9}$** |
| **Raw fill normal (`f2 ≤ f1`)** | 54 | 5 | **9.3% `[4.0, 19.9]`** | **0** | **1.13×** | 0.845 | 0.912 | (vs. above) |
| **Orientation-inv. (`f_light > f_heavy`)** | 72 | 33 | **45.8% `[34.8, 57.3]`** | **8** | **1.83×** | 0.468 | 0.915 | **$1.59 \times 10^{-4}$** |
| **Orientation-inv. (`f_light ≤ f_heavy`)** | 28 | 2 | **7.1% `[2.0, 22.6]`** | **0** | **1.12×** | 0.846 | 0.926 | (vs. above) |
| **Shallow primary eclipse (`< 0.35 mag`)** | 42 | 22 | **52.4% `[37.7, 66.6]`** | **6** | **2.16×** | 0.402 | 0.928 | **$0.0028$** |
| Moderate primary eclipse (`0.35–0.55 mag`) | 26 | 10 | 38.5% `[22.4, 57.5]` | 2 | 1.38× | 0.604 | 0.914 | — |
| **Deep primary eclipse (`≥ 0.55 mag`)** | 32 | 3 | **9.4% `[3.2, 24.2]`** | **0** | **1.21×** | 0.825 | 0.872 | — |
| **Danger zone (`f2 > f1` & depth `< 0.35 mag`)** | **22** | **21** | **95.5% `[78.2, 99.2]`** | **6** | **6.29×** | **0.131** | **0.941** | — |
| **Safe zone (`f2 ≤ f1` & depth `≥ 0.55 mag`)** | **21** | **2** | **9.5% `[2.7, 28.9]`** | **0** | **1.13×** | **0.896** | **0.880** | — |
| Free-$q$ photometric fit (`Mass*` subtypes) | 33 | 15 | 45.5% `[29.8, 62.0]` | 3 | 1.89× | 0.414 | 0.739 | `0.180` |
| Fixed/prior-$q$ fit (`S1S2*` subtypes) | 67 | 20 | 29.9% `[20.2, 41.7]` | 5 | 1.18× | 0.813 | 0.930 | (vs. above) |
| Circular orbit (`e ≤ 0.01`) | 81 | 32 | 39.5% `[29.6, 50.4]` | 8 | 1.50× | 0.632 | 0.918 | `0.063` |
| Eccentric orbit (`e > 0.01`) | 19 | 3 | 15.8% `[5.5, 37.6]` | 0 | 1.19× | 0.689 | 0.896 | (vs. above) |
| Hierarchical triple (`nss_multiple_orbits`) | 15 | 7 | 46.7% `[24.8, 69.9]` | 2 | 1.48× | 0.664 | 0.972 | `0.381` |
| Ordinary two-body `SB2` (`nss_two_body_orbit`) | 82 | 27 | 32.9% `[23.7, 43.7]` | 6 | 1.46× | 0.629 | 0.891 | — |
| **Joint `EclipsingSpectroSB2` vs. SB9 (control)** | **40** | **0** | **0.0% `[0.0, 8.8]`** | **0** | **1.04×** | — | — | — |

### 5.2 Why Photometric `q` Fails — Three Physical Mechanisms

1. **The Roche Fill-Factor Inversion ("Fake Semi-Detached / Fake Algol") Degeneracy:**
   In an eclipsing binary light curve without radial velocities, the eclipse durations primarily constrain the fractional sum of stellar radii $(R_1 + R_2)/a$ (`r_sphere_sum`, which shows **no** difference between failing and agreeing systems: `0.322` vs. `0.345`, $p = 0.75$). In detached or moderately close binaries with partial eclipses, the photometric mass ratio $q = M_2/M_1$ is weakly constrained only through subtle ellipsoidal out-of-eclipse tidal distortion. When the solver explores low $q \ll 1$, Eggleton's Roche-lobe radius for the less-massive star, $R_{L,\mathrm{light}}(q)/a$, shrinks drastically while $R_{L,\mathrm{heavy}}(q)/a$ expands. Holding the physical stellar radii $(R_1, R_2)$ nearly fixed to preserve eclipse durations automatically drives the less-massive star's Roche fill factor $f_{\mathrm{light}} = R_{\mathrm{light}}/R_{L,\mathrm{light}}(q)$ sharply upward (toward $0.6$–$1.0$, mimicking a Roche-filling semi-detached Algol donor) while lowering $f_{\mathrm{heavy}}$—producing an artificial **Spearman correlation $\rho = +0.389$ ($p = 6.44 \times 10^{-5}$) between `fill_factor_secondary` and mass-ratio discrepancy** and opposite correlation $\rho = -0.206$ ($p = 0.040$) with `fill_factor_primary`!
   - Accounting for component-label swaps (`mass_ratio > 1`, where star 1 is the less-massive component—present in `28/100` EB×SB2 systems and `15/76` EB×SB9 systems, e.g. `HIP 107960` with `mass_ratio = 83.33`, `f1 = 0.828`, `f2 = 0.294`), **`33 / 35` (`94.3%`)** of EB×SB2 failures, **`8 / 8` (`100%`)** of `> 10×` EB×SB2 failures, **`16 / 18` (`88.9%`)** of EB×SB9 failures, and **`6 / 6` (`100%`)** of `> 10×` EB×SB9 failures exhibit $f_{\mathrm{light}} > f_{\mathrm{heavy}}$.
   - Notice also that `Mass*` free-$q$ models fail *more* frequently (`15 / 33 = 45.5%`, including `7 / 10 = 70%` in `MassS1S2T2`; and `16 / 18 = 88.9%` of SB9 failures!) than fixed/auxiliary-$q$ `S1S2*` models (`20 / 67 = 29.9%`), though `5 / 67` `S1S2*` solutions still exhibit `> 10×` underestimates despite `mass_ratio_error = NaN`.

2. **Shallow / Partial Eclipses & Third-Light Dilution:**
   Failing systems have significantly shallower primary eclipses (median `0.288 mag` vs. `0.490 mag` for agreeing systems, Mann-Whitney $p = 0.0067$) and secondary eclipses (`0.207` vs. `0.274 mag`, $p = 0.039$). Deep eclipses (`≥ 0.55 mag`, often approaching totality or high central chord crossing) strongly break the $i$–$(r_1,r_2)$–$L_2/L_1$ degeneracy and drop the `> 2×` failure rate to `9.4%` (`3 / 32`, `0 > 10×`). Conversely, shallow eclipses (`< 0.35 mag`)—whether caused by grazing inclination or dilution from an unmodeled third star ($\ell_3 > 0$, absent as a free parameter in standard CU4 two-body EB models)—fail `52.4%` of the time overall, and **`95.5%` (`21 / 22`)** when combined with $f_2 > f_1$!

3. **Hierarchical Triples (Third Light) vs. Null Drivers (Cadence, `RUWE`, `IPD`):**
   Confirmed spectroscopic triples in `nss_multiple_orbits` (`SB2SB1` + `SB2TrendSB1`, $N = 15$) show an elevated failure rate (`7 / 15 = 46.7%`, `2 > 10×`), and `34 / 100` systems carry at least one triple or astrometric-perturbation indicator (`nss_multiple_orbits`, astrometric orbit/acceleration in `astrometry_origin`, `RUWE > 1.4`, or `ipd_frac_multi_peak > 0`). Crucially, however, isolated binaries without any astrometric triple indicator still fail at `33.3%` (`22 / 66`, `5 > 10×`), and direct Mann-Whitney tests prove that **cadence (`phot_g_n_good_obs`: med `97` vs. `91`, $p = 0.83$), `RUWE` (`1.009` vs. `1.011`, $p = 0.28$), `IPD` harmonic amplitude (`0.106` vs. `0.097`, $p = 0.57$), `G` magnitude (`9.92` vs. `9.49`, $p = 0.15$), and `gof_eb` (`19.3` vs. `16.6`, $p = 0.97$) are NOT primary drivers of failure**. Even brightly observed systems with ~100 clean *Gaia* photometric transits suffer severe $q$ collapse whenever light-curve geometry is degenerate.

---

## 6. Showcase System: `HIP 108478` / $\kappa^1$ Ind (`HD 208496` / `BG Ind`, `Gaia DR4 6410494364389396992`)

`HIP 108478` ($\kappa^1$ Ind, $G = 6.06$, `BP - RP = 0.64`) is the textbook astrophysical demonstration of how third light plus partial eclipses trigger the "fake semi-detached" mass-ratio collapse:

| Parameter | Gaia DR4 `EclipsingBinary` (`MassS1S2T1`) | Gaia DR4 `nss_multiple_orbits` (`SB2SB1`) | External SB9 Ground-Truth |
|---|---|---|---|
| Inner Orbital Period $P_1$ | `1.4640645 d` | `1.4640677 d` ($|\Delta P/P| = 2.2 \times 10^{-6}$) | `1.4641 d` |
| Outer Triple Period $P_2$ | *(unmodeled; third light $\ell_3 = 0$)* | **`724.23 d`** ($e_2 = 0.179$, $K_{1,\mathrm{out}} = 11.0\,$km\,s$^{-1}$) | Known hierarchical triple |
| Mass Ratio $q = \min(q, 1/q)$ | **`0.04970 ± 0.01361`** (`17.8×` too low!) | **`0.88553`** | **`0.89411`** ($K_1 = 119.9$, $K_2 = 134.1\,$km\,s$^{-1}$) |
| Eclipse Geometry & Depths | $i = 77.42^\circ \pm 1.10^\circ$; depths `0.250` & `0.200 mag` | — | Shallow/diluted eclipses |
| Roche Fill Factors $(f_1, f_2)$ | **`f1 = 0.562`**, **`f2 = 0.980`** (fake semi-detached!) | — | Near-equal-mass F-type pair |
| Photometric Fit Quality | `phot_g_n_good_obs = 113`, `gof = 9.73`, `flags = 0` | — | Unflagged clean-looking EB fit |

Notice the warning for automated catalog users: **`HIP 108478` carries `flags = 0`, 113 clean *Gaia* photometric transits, a respectable `gof = 9.73`, and a tight formal uncertainty `mass_ratio = 0.0497 ± 0.0136` ($3.7\sigma$ away from zero, $> 60\sigma$ away from the true $q = 0.89$!)**. Unmodeled third light from the $724.2\,$d outer companion diluted the primary and secondary eclipses to `0.250` and `0.200 mag`, driving the photometric solver into a grazing ($i = 77.4^\circ$), 98%-Roche-filling ($f_2 = 0.980$), extreme-mass-ratio local minimum.

### Top 8 Extreme Discrepancies (`> 10×`) in the `N = 100` Sample

| Gaia DR4 `source_id` | Alias / Table | Subtype | $P$ (d) | $q_{\mathrm{phot}}$ ($\pm \sigma$) | $q_{\mathrm{RV}}$ | Factor | $i$ ($^\circ$) | $(f_1, f_2)$ | Depth$_1$ (mag) |
|---|---|---|---:|---|---:|---:|---:|---|---:|
| `3851986847287294080` | `MO SB2SB1` | `S1S2T2` | 3.594 | `0.0325` (`NaN`) | 0.9767 | **30.1×** | 85.8 | `(0.28, 0.60)` | 0.274 |
| `1852995989841683456` | `TBO SB2` | `MassS1S2T2` | 2.552 | `0.0288 ± 0.0009` | 0.7389 | **25.7×** | 88.3 | `(0.51, 1.00)` | 0.294 |
| `5290673829139963520` | `TBO SB2` | `S1S2T2` | 3.175 | `0.0428` (`NaN`) | 0.9526 | **22.3×** | 83.1 | `(0.25, 0.47)` | 0.278 |
| `5925202431909916544` | `TBO SB2` | `MassS1S2T2` | 2.184 | `0.0473 ± 0.0232` | 0.9255 | **19.6×** | 66.9 | `(0.62, 0.99)` | 0.112 |
| `2039696500216316288` | `TBO SB2` | `S1S2T1` | 4.687 | `0.0511` (`NaN`) | 0.9448 | **18.5×** | 88.0 | `(0.18, 0.48)` | 0.509 |
| `6410494364389396992` | `HIP 108478` (`MO SB2SB1`) | `MassS1S2T1` | 1.464 | `0.0497 ± 0.0136` | 0.8855 | **17.8×** | 77.4 | `(0.56, 0.98)` | 0.250 |
| `4580403542529188224` | `TBO SB2` | `S1S2T1` | 2.145 | `0.0693` (`NaN`) | 0.8098 | **11.7×** | 84.9 | `(0.28, 0.55)` | 0.358 |
| `5371053970290479744` | `TBO SB2` | `S1S2T1` | 5.957 | `0.0767` (`NaN`) | 0.8111 | **10.6×** | 85.3 | `(0.25, 0.48)` | 0.302 |

Every single one of the `8 / 8` `> 10×` failures has `f2 > f1` (`f_light > f_heavy`), circular orbit (`e = 0`), and `q_phot < 0.08` despite true `q_RV ∈ [0.74, 0.98]`!

---

## 7. Selection Effects, Archive-Wide Scope, and User Recommendations

### 7.1 Selection Effects vs. Joint `EclipsingSpectroSB2` (`N = 429`)

Why are these 100 systems published as *separate* `EclipsingBinary` + `SB2` solutions rather than joint `EclipsingSpectroSB2`? Direct comparison of our `N = 100` sample against the `N = 429` `EclipsingSpectroSB2` population highlights clear selection differences:

- **Higher photometric `gof`:** Median `gof_eb = 17.93` in the separate `N = 100` sample vs. `9.09` in joint `EclipsingSpectroSB2`.
- **Higher triple fraction:** `15%` (`15/100`) belong to `nss_multiple_orbits` (`SB2SB1`/`SB2TrendSB1`) and cannot enter two-body `EclipsingSpectroSB2`; `27%` (`27/100`) have non-single-star astrometric origins (`nss_two_body_orbit` or `nss_acceleration_astro`).
- **Higher Roche fill-factor inversion:** `46.0%` have `f2 > f1` (`72.0%` `f_light > f_heavy`) in the separate sample, versus only `18.9%` `f2 > f1` (`42.7%` `f_light > f_heavy`) in `EclipsingSpectroSB2`.

Crucially, however, **selection into separate solutions cannot explain away the archive-wide relevance**, because **the full `1,182,252`-system DR4 `EclipsingBinary` catalog is even *more* heavily skewed toward the failure-prone regime than our `N = 100` sample**:
- **`91.3%`** (`1,079,153 / 1,182,252`) are free-$q$ `Mass*` models (vs. `33%` in our bright SB2-matched sample).
- **`34.1%`** (`403,021` systems) report folded photometric $q < 0.2$, and **`12.3%`** (`145,986` systems) report folded $q < 0.1$.
- **`78.7%`** (`930,867`) have `f2 > f1` and **`85.4%`** (`1,009,637`) have $f_{\mathrm{light}} > f_{\mathrm{heavy}}$—roughly double the `42.7%` baseline observed in spectroscopically anchored `EclipsingSpectroSB2` binaries!

### 7.2 Practical Recommendations for *Gaia* DR4 Users

1. **Prefer `EclipsingSpectroSB2` whenever dynamical mass ratios are required:** Joint spectroscopic+eclipsing solutions achieve **`0 / 40` `> 2×` failures** against SB9 (`median discrepancy 1.037×`, `max 1.65×`).
2. **Never treat pure photometric `EclipsingBinary.mass_ratio` as a reliable physical $q$ or dark-companion mass-ratio proxy without vetting:** Formal `mass_ratio_error` values can underestimate true systematic error by $> 50\sigma$ (as in `HIP 108478`), and `mass_ratio_error = NaN` (`S1S2*`) still produces `> 10×` underestimates.
3. **Apply conditional geometric screening when statistical photometric $q$ samples are unavoidable:** Requiring **both** normal Roche fill-factor ordering ($f_{\mathrm{light}} \le f_{\mathrm{heavy}}$, or $f_2 \le f_1$) **and** deep eclipses (`derived_primary_ecl_depth >= 0.55 mag` in `vari_eclipsing_binary`) reduces the `> 2×` failure rate in our benchmark from `35.0%` (`8% > 10×`) down to **`7.1%–9.5%` (`0% > 10×`)**, whereas systems failing both cuts (`f2 > f1` and depth `< 0.35 mag`) fail **`95.5%` (`21 / 22`)** of the time.
4. **Screen for third light in bright systems:** Check `nss_multiple_orbits`, `astrometry_origin`, `RUWE`, `ipd_frac_multi_peak`, and WDS/speckle catalogs before trusting photometric inclinations or mass ratios of shallow eclipsing binaries.
