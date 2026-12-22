# Morphology-Stratified Calibration of Photometric Mass Ratios in ESA Gaia DR4 `nss_two_body_orbit` Eclipsing Binaries

**Date:** 2026-12-22  
**Status:** Dual-Red-Team Reworked & Verified (Stage 2)  
**Primary Script & Receipt:** [step3_reworked_eb_calibration.py](./code/wave9/track9C/step3_reworked_eb_calibration.py), [step3_reworked_eb_calibration_receipt.json](./code/wave9/track9C/step3_reworked_eb_calibration_receipt.json)  
**Benchmark Catalogs:** [eb100_matched_catalog.csv](./code/wave9/track9C/eb100_matched_catalog.csv) (`N = 100`), [sb9_disjoint_calibrated_catalog.csv](./code/wave9/track9C/sb9_disjoint_calibrated_catalog.csv) (`N = 68` strictly disjoint from `EB100`; `N = 76` total)  
**Diagnostic Figure:** [fig_dr4_eb_q_reliability.png](./code/wave9/track9C/fig_dr4_eb_q_reliability.png)

---

> ### Explicit Retraction of Stage 1 Framing (Dual Red-Team Audit Correction)
> Following hostile adversarial review and verbatim verification against the official ESA *Gaia* DR4 Data Model (`ssec_dm_nss_two_body_orbit.html`) and CU4 NSS Eclipsing Binary documentation (Sections `11.7.4.1`–`11.7.4.2`, `11.7.7`, `11.8.4`), the following four Stage 1 claims are **explicitly retracted and replaced**:
> 1. **Retracted — "85.4% archive-wide danger zone":** Extrapolating detached-binary `f_light > f_heavy` onto the full `1,182,252`-row `EclipsingBinary` catalog is invalid because **`689,041` (`58.3%`)** of DR4 EBs are **overcontact binaries** (`both f >= 0.99`; **`677,308` = `57.3%`** single-surface `^MassS[12]T` models), where `f_light > f_heavy` (`99.3%` overall; **`100.00%`** in `^MassS[12]T`) is a **shared-equipotential geometric tautology**, not a failure mode.
> 2. **Retracted — "`f2 > f1` predicts photometric mass-ratio failure":** In `EB100`, `f2 > f1` is collinear with low `q_phot_fold` (Spearman $\rho = -0.716$; likelihood-ratio test adding `f2 > f1` to $\log_{10} q_{\mathrm{phot,fold}}$ gives $p = 0.206$, and `f_light > f_heavy` gives $p = 0.257$). Evaluated strictly out-of-sample on disjoint SB9 (`N = 68`), `f2 > f1` **collapses completely** (`10/45 = 22.2%` vs `6/23 = 26.1%`, Fisher $p = 0.768$; ROC-AUC $= 0.476$ — worse than chance!).
> 3. **Retracted — "Safe Zone: `f2 <= f1` & depth $\ge 0.55\,$mag":** Collapses out-of-sample on disjoint SB9 (`4/15 = 26.7%` vs `12/53 = 22.6%`, Fisher $p = 0.739$).
> 4. **Retracted — Describing `S1S2*` (`mass_ratio_error IS NULL`) as a "fixed prior":** Per GDR4 Documentation Sections `11.7.4.1`–`11.7.4.2`, `S1S2*` mass ratios are **unfitted random global-optimizer template seeds** drawn from $q \in [0.2, 50]$ (`[0.02, 50]` after luminosity relabeling) whenever both fill factors $< 0.7$, repeating exact discrete template values up to **`394×`** across `103,099` archive rows.

---

## 1. Executive Summary & Official ESA Documentation Context

ESA's official *Gaia* DR4 Data Model (`ssec_dm_nss_two_body_orbit.html`) explicitly notes that `mass_ratio` *"is provided for `EclipsingBinary` and `EclipsingSpectro` solutions, but is well constrained for `EclipsingSpectroSB2` solutions only (cf. documentation)."* However, neither the Data Model nor the CU4 documentation quantifies the empirical failure rate of photometric `mass_ratio` across binary morphologies, the magnitude of formal-error underestimation in fitted `Mass*` solutions, or which catalog observables generalize out-of-sample to flag unreliable rows.

This calibration study decomposes all **`1,182,252`** photometric `EclipsingBinary` rows in `gaiadr4.nss_two_body_orbit` by **model architecture and Roche morphology**, benchmarks them against **two independent double-lined spectroscopic ground-truth samples** (`EB100`: `N = 100` matched DR4 `EclipsingBinary` $\times$ DR4 `SB2`, and proper-motion-propagated `SB9`: `N = 76` total, **`N = 68`** strictly disjoint from `EB100`, plus `N = 40` joint `EclipsingSpectroSB2` $\times$ `SB9`), and evaluates three nested out-of-sample predictive models (`EB100` $\rightarrow$ disjoint `SB9`).

**Four core empirical findings:**
1. **Unfitted `S1S2*` random template seeds (`103,099` rows, `8.72%` of archive, `mass_ratio_error IS NULL`):** Per Section `11.7.4.2`, when both initial fill factors $< 0.7$, `mass_ratio` is never fitted locally and remains locked to the best-matched synthetic light-curve template (`43,084` unique values across `103,099` rows; top template `q = 0.045184` repeats **`394×`**; full range `[0.02001, 49.977]`). These unfitted seeds fail $> 2\times$ at `20/67 = 29.9%` in `EB100` (supplying **`7/10`** of the worst `9.3×–30.1×` discrepancies) and `1/6 = 16.7%` in disjoint `SB9`, and must **never** be treated as measured mass ratios.
2. **Fitted detached `Mass*` solutions STILL fail at `39%–44%` with severe formal-error undercoverage:** Filtering to `mass_ratio_error IS NOT NULL` does *not* rescue detached binaries. Fitted detached `Mass*` rows fail $> 2\times$ at **`12/27 = 44.4%`** in `EB100` (all detached: `32/94 = 34.0%`; all `EB100` `Mass*`: `15/33 = 45.5%`) and **`7/18 = 38.9%`** in disjoint `SB9` (all detached: `8/24 = 33.3%`; all `SB9` detached `Mass*`: `8/22 = 36.4%`). Internal Levenberg--Marquardt photometric uncertainties (Section `11.7.7.1`) severely undercover spectroscopic truth (measured in formal photometric-error multiples $|q_{\rm RV,fold}-q_{\rm phot,fold}|/\sigma_{q,{\rm phot}}$, omitting spectroscopic error and non-Gaussian misspecification): across the `12` failing fitted detached `EB100` systems, the median multiple is **`5.24×`** (range **`1.62–76.07×`**, reaching `76.1×` on `2152084760564885376` and `61.4×` on **`BG Ind` / `κ¹ Ind` / `HIP 108478`** at `q_phot = 0.04970 ± 0.01361` vs `q_RV = 0.88553` / `SB9 Seq 3603 = 0.89411` from Bakis et al. 2010, `17.82×` / `17.99×`); across all `15` failing fitted `EB100` rows, the median multiple is **`14.63×`**, reaching `814×` on semi-detached `1852995989841683456` (`25.68×` ratio error) and `115,514×` on contact-like `5267846696433877504`.
3. **Exploratory deep-eclipse contact-like split (`58.3%` of archive) is consistent with Terrell & Wilson (2005) physics:** Using `both f >= 0.99` as a morphological contact-like proxy on disjoint `SB9` (`N = 29`, of which `24/29` belong to single-surface `^MassS[12]T`), an exploratory eclipse-depth cut at `0.35 mag` separates **`0/18 = 0.0%`** failures (Wilson 95% CI `[0.0%, 17.6%]`, median discrepancy `1.15×`, max `1.69×`) at $\ge 0.35\,$mag from **`5/11 = 45.5%`** failures (`[21.3%, 72.0%]`, up to `13.56×`) at $< 0.35\,$mag (two-sided Fisher **`p = 0.00389`**; single-surface `^MassS[12]T` subset: **`0/17` vs `3/7`, `p = 0.0173`**). While eclipse depth alone cannot establish totality or a universal safe cut, this exploratory split is consistent with expected Terrell & Wilson (2005) total-eclipse degeneracy breaking.
4. **Nested out-of-sample validation shows `q_phot_fold` alone ranks well (`ROC AUC = 0.809`, average precision `0.748`) while overpredicting absolute probability, whereas `f2 > f1` collapses (`AUC = 0.476`):** Training logistic classifiers strictly on `EB100` (`N = 100`) and testing strictly out-of-sample on disjoint `SB9` (`N = 68`), Model 1 ($\log_{10} q_{\mathrm{phot,fold}}$ alone) achieves **`ROC AUC = 0.809`** (`[0.631, 0.959]`, average precision `0.748`; `0.831` on non-contact `SB9`) but overpredicts absolute failure probability (**mean predicted `49.4%`** vs **observed `23.5%`**, **Brier `0.244`** vs **`0.193`** constant-prevalence baseline). Adding model family, inclination, and `GOF` (Model 2: `AUC = 0.809`) or eclipse depth and fill-factor ordering (Model 3a: `AUC = 0.825`; Model 3b with `f2 > f1`: `AUC = 0.800`) produces tiny external AUC shifts compatible with zero in paired resampling. Joint **`EclipsingSpectroSB2`** solutions achieve **`0/40 = 0.0%`** failures vs `SB9` (max `1.65×`), subject to ESA's 2026 December 2 Known Issues (`24` excluded and `104` component-swapped `EclipsingSpectroSB2` rows).

---

## 2. Full `1,182,252`-Row Archive Architecture & Morphology Decomposition

| Stratum (`gaiadr4.nss_two_body_orbit`, `EclipsingBinary`) | Archive Rows | Archive Share | Unfitted `S1S2*` (`err IS NULL`) | `f_light > f_heavy` | `q_fold < 0.20` | `q_fold < 0.35` | Med `q_fold` |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **Overcontact** (`both f >= 0.99`) | 689,041 | 58.28% | 4 | **99.3%** | 34.7% | 55.6% | 0.305 |
| — *Single-surface `^MassS[12]T`* | *677,308* | *57.29%* | *0* | ***100.00%*** | *35.0%* | *56.0%* | *0.302* |
| **Semi-detached** (`one f >= 0.99`; `104,082` fitted) | 104,589 | 8.85% | 507 | 74.9% | 45.0% | 67.3% | 0.228 |
| **Detached** (`both f < 0.99`) | 388,622 | 32.87% | 102,588 | 63.6% | 30.1% | 46.9% | 0.376 |
| — *Detached fitted `Mass*`* | *286,034* | *24.19%* | *0* | *64.8%* | *32.9%* | *50.5%* | *0.345* |
| — *Detached unfitted `S1S2*` seeds* | *102,588* | *8.68%* | *102,588* | *60.1%* | *22.3%* | *36.9%* | *0.471* |
| **All Unfitted `S1S2*` (`err IS NULL`)** | **103,099** | **8.72%** | **103,099** | 60.2% | 22.4% | 37.0% | 0.470 |
| **Total `EclipsingBinary`** | **1,182,252** | **100.00%** | **103,099** | **85.4%** | **34.1%** | **53.8%** | **0.318** |

**Template pile-up proof (`S1S2*`):** Across all `103,099` rows with `mass_ratio_error IS NULL`, there are only `43,084` distinct `mass_ratio` floating-point values; the most common value (`q = 0.045184`) repeats identically across **`394`** independent stars, and values span `[0.02001, 49.977]` (exact `[0.2, 50]` random draw from the 3.02M-LC reference library after luminosity relabeling per GDR4 Sections `11.7.4.1` & `11.7.5.3`).

---

## 3. Stratified Failure Rates Across `EB100`, Strictly Disjoint `SB9`, and `EclipsingSpectroSB2`

All `SB9` matches use proper-motion propagation from Gaia DR4 `J2017.5` to `J2000.0` ($\Delta t = -17.5\,$yr, separation $< 5''$, $|\Delta P/P| < 0.5\%$), recovering **`N = 76`** total `EclipsingBinary` matches (`8` overlapping `EB100`, leaving **`N = 68`** strictly disjoint external binaries) and **`N = 40`** `EclipsingSpectroSB2` matches. Discrepancy is measured symmetrically on folded mass ratios $q_{\mathrm{fold}} = \min(q, 1/q)$ as $D = \max(q_{\mathrm{phot,fold}}/q_{\mathrm{RV,fold}},\, q_{\mathrm{RV,fold}}/q_{\mathrm{phot,fold}})$.

| Benchmark & Morphology Stratum | $N$ | Fail $> 2\times$ | Rate (Wilson 95% CI) | Fail $> 10\times$ | Median $D$ | Max $D$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| **`EB100` — All matched DR4 EB $\times$ SB2** | 100 | 35 | 35.0% [26.4, 44.7] | 8 | 1.38× | 30.06× |
| — Detached unfitted `S1S2*` (`err IS NULL`) | 67 | 20 | 29.9% [20.2, 41.7] | 5 | 1.35× | 30.06× |
| — Detached fitted `Mass*` (`err IS NOT NULL`) | 27 | 12 | **44.4%** [27.6, 62.7] | 2 | 1.71× | 19.58× |
| — Semi-detached fitted `Mass*` | 3 | 2 | 66.7% [20.8, 93.9] | 1 | 3.74× | 25.68× |
| — Overcontact fitted `Mass*` | 3 | 1 | 33.3% [6.1, 79.2] | 0 | 1.33× | 2.16× |
| — *All `EB100` fitted `Mass*`* | *33* | *15* | ***45.5%*** [29.8, 62.0] | *3* | *1.80×* | *25.68×* |
| **Disjoint `SB9` — All (`N = 68`; all `SB9` `N = 76`: `18/76`)** | 68 | 16 | 23.5% [15.0, 34.9] | 5 | 1.24× | 29.48× |
| — Detached unfitted `S1S2*` | 6 | 1 | 16.7% [3.0, 56.4] | 0 | 1.43× | 3.01× |
| — Detached fitted `Mass*` *(all SB9: `8/22 = 36.4%`)* | 18 | 7 | **38.9%** [20.3, 61.4] | 3 | 1.56× | 24.69× |
| — Semi-detached fitted `Mass*` (`104,082` archive rows) | 15 | 3 | 20.0% [7.0, 45.2] | 1 | 1.25× | 29.48× |
| — **Contact-like (`both f>=0.99`) — Deep ($\ge 0.35\,$mag; exploratory)** | **18** | **0** | **0.0%** [0.0, 17.6] | **0** | **1.15×** | **1.69×** |
| — **Contact-like (`both f>=0.99`) — Shallow ($< 0.35\,$mag)** | **11** | **5** | **45.5%** [21.3, 72.0] | **1** | **1.94×** | **13.56×** |
| **Joint `EclipsingSpectroSB2` vs. `SB9`** | **40** | **0** | **0.0%** [0.0, 8.8] | **0** | **1.03×** | **1.65×** |

*Note on `EclipsingSpectroSB2`:* While `0/40` `SB9` matches fail $> 2\times$, ESA's 2026 December 2 Known Issues and GDR4 Sections `11.8.4.1.2`/`11.8.4.2.2` flag `24` of `429` `EclipsingSpectroSB2` solutions for exclusion (rescaled spectroscopic $F_2$) and `104` for component-swap correction when visualizing RV curves (mass ratio folding $\min(q, 1/q)$ is invariant to component swaps).

### Internal Formal-Error Undercoverage in Fitted `Mass*` Failures & Showcase: `BG Ind` (`κ¹ Ind`)

Measuring discrepancies in multiples of internal photometric formal uncertainty $|q_{\mathrm{RV,fold}} - q_{\mathrm{phot,fold}}|/\sigma_{q,\mathrm{phot}}$ (noting spectroscopic errors are omitted and model misspecification is non-Gaussian, so these are formal uncertainty-undercoverage multiples rather than physical Gaussian $\sigma$ significances): across the `12` failing fitted detached `Mass*` solutions in `EB100`, the median formal-error multiple is **`5.24×`** (range **`1.62–76.07×`**); across all `15` failing fitted `Mass*` solutions, the median is **`14.63×`**:
- Gaia DR4 `1852995989841683456` (`MassS1S2T2`, **semi-detached** `f2 = 1.000`): $q_{\mathrm{phot}} = 0.02877 \pm 0.00087$ vs. $q_{\mathrm{RV}} = 0.73892$ (**`25.68×`** ratio error, **`814.2×`** $\sigma_{q,\mathrm{phot}}$).
- Gaia DR4 `2152084760564885376` (`MassS1S2T1`, detached, deep eclipse `1.79 mag`): $q_{\mathrm{phot,fold}} = 0.08995 \pm 0.00756$ vs. $q_{\mathrm{RV}} = 0.66533$ (**`7.40×`** ratio error, **`76.07×`** $\sigma_{q,\mathrm{phot}}$).
- **Showcase — `BG Ind` (`HIP 108478` / `κ¹ Ind` / Gaia DR4 `6410494364389396992`, `MassS1S2T1`):** $q_{\mathrm{phot}} = 0.04970 \pm 0.01361$ vs. Gaia SB2 $q_{\mathrm{RV}} = 0.88553$ (**`17.82×`** ratio error, **`61.4×`** $\sigma_{q,\mathrm{phot}}$) and SB9 Seq `3603` $q = 0.89411$ (**`17.99×`**; Bakış et al. 2010, `2010NewA...15....1B`). `BG Ind` is the nearest known compact `2+2` doubly eclipsing hierarchical quadruple ($P_A = 1.464\,$d, $P_B = 0.528\,$d, outer $P_{\mathrm{out}} = 721\,$d; Borkovits et al. 2021), whose outer orbit is detected directly in DR4 `Orbital` (`723.6 d`) and `nss_multiple_orbits` (`724.2 d`). Its `EclipsingBinary` fit exhibits high `GOF = 9.73`, shallow primary depth (`0.250 mag`), and single-band $G$-only temperature handling where `MassS1S2T1` fits `T1 = 21,634 K` while holding `T2 = 19,498 K` fixed to the global template seed (Section `11.7.4.2`). Thus third-light dilution from the second binary, detached inclination--fill-factor degeneracy, and poor single-band convergence all plausibly contribute rather than third light acting uniquely.
- Gaia DR4 `5925202431909916544` (`MassS1S2T2`, detached): $q_{\mathrm{phot}} = 0.04727 \pm 0.02317$ vs. $q_{\mathrm{RV}} = 0.92553$ (**`19.58×`** ratio error, **`37.9×`** $\sigma_{q,\mathrm{phot}}$).
- *(One contact-like `EB100` failure, `5267846696433877504`, carries a degenerate numerical-derivative uncertainty `3e-6` yielding `115,514×` $\sigma_{q,\mathrm{phot}}$ for a `2.16×` ratio error.)*

---

## 4. Nested Out-of-Sample Predictive Validation (`EB100` $\rightarrow$ Disjoint `SB9`)

To avoid in-sample overfitting and test whether any observable adds genuine predictive power beyond $q_{\mathrm{phot,fold}}$, we fit three nested logistic models strictly on `EB100` (`N = 100`) and evaluate strictly out-of-sample on disjoint `SB9` (`N = 68`, `16` failures), as well as on the disjoint non-contact (`N = 39`, `11` failures) and detached (`N = 24`, `8` failures) subsets, plus 5-fold stratified cross-validation within disjoint `SB9` (where all morphologies exist):

| Predictive Model | Features | Train AUC (`EB100`) | Test AUC (`SB9` All, `N=68`) [95% CI] | Test PR-AUC | Test Brier | Test Prec / Rec (`p>=0.5`) | Non-Contact `SB9` AUC (`N=39`) |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| **M1: `q_phot` alone** | $\log_{10} q_{\mathrm{phot,fold}}$ | 0.947 | **0.809** [0.631, 0.959] | 0.748 | 0.244 | 0.45 / 0.81 | **0.831** [0.599, 0.994] |
| **M2: + arch + $i$ + GOF** | M1 + `S1S2*` + $i$ + $\ln(1+\mathrm{GOF}_+)$ | 0.948 | **0.809** [0.620, 0.963] | 0.763 | 0.235 | 0.43 / 0.81 | 0.818 [0.556, 1.000] |
| **M3a: + depth + `f_light>f_heavy`** | M2 + depth + `f_light > f_heavy` | 0.963 | **0.825** [0.654, 0.962] | 0.768 | 0.232 | 0.45 / 0.81 | 0.847 [0.631, 0.997] |
| **M3b: + depth + `f2>f1`** | M2 + depth + `f2 > f1` | 0.968 | **0.800** [0.618, 0.957] | 0.745 | 0.247 | 0.41 / 0.81 | 0.828 [0.606, 0.994] |
| *Depth alone* | `derived_primary_ecl_depth` | 0.665 | 0.678 [0.477, 0.865] | 0.554 | 0.188 | 0.00 / 0.00 | 0.604 [0.328, 0.856] |
| *Retracted `f2 > f1` alone* | `fill_factor_secondary > primary` | 0.805 | **0.476** [0.336, 0.610] | 0.227 | 0.307 | 0.22 / 0.62 | 0.558 [0.377, 0.739] |
| *Retracted `f_light > f_heavy` alone* | `f_light > f_heavy` | 0.671 | **0.555** [0.462, 0.627] | 0.257 | 0.210 | 0.00 / 0.00 | 0.615 [0.481, 0.732] |

Within disjoint `SB9` via 5-fold stratified CV (allowing an explicit `is_overcontact` indicator): M1 achieves OOF AUC `0.799` (Brier `0.119`, Prec `0.89`, Rec `0.50`), M2 (`+ arch + morph + i + GOF`) achieves `0.820` (Brier `0.104`, Prec `0.91`, Rec `0.62`), and M3 (`+ depth + f_light>f_heavy`) achieves `0.826` (Brier `0.110`, Prec `0.90`, Rec `0.56`). Simple threshold audit on disjoint `SB9`: **`q_phot_fold < 0.35`** flags `13/28 (46.4%)` failures vs `3/40 (7.5%)` for `q_phot_fold >= 0.35` (Fisher $p = 3.17 \times 10^{-4}$), and requiring **fitted `Mass*` AND `q_phot_fold >= 0.35`** reduces failure to **`2/34 (5.9%)`** ($p = 1.15 \times 10^{-3}$).

---

## 5. Practical Guidance for Gaia DR4 Science Users

1. **Always reject `mass_ratio_error IS NULL` (`S1S2*`, `103,099` rows):** These are unfitted synthetic template draws, not measurements.
2. **Never trust detached photometric `EclipsingBinary` mass ratios or their formal uncertainties for precision masses (`39%–45%` fail $>2\times$, up to `814σ` formal discrepancy):** Require `EclipsingSpectroSB2` (checking ESA's 24 excluded and 104 swapped rows) or external spectroscopy.
3. **For overcontact (`^MassS[12]T`, `both f >= 0.99`) statistical samples, require deep eclipses (`derived_primary_ecl_depth >= 0.35 mag`):** In SB9, deep overcontact binaries show `0/18` (`0.0%`) $>2\times$ failures versus `5/11` (`45.5%`, $p=0.0039$) for shallow overcontact systems.
4. **Treat `q_phot_fold < 0.35` as a high-risk warning flag** across non-contact binaries (`93.1%` fail in `EB100`, `46.4%` in disjoint `SB9`) rather than using `f2 > f1` or `f_light > f_heavy`.
