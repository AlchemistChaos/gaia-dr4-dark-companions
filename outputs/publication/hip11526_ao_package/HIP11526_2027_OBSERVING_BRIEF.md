# 2027 Northern High-Contrast Imaging & Spectroscopic Observing Brief: `HIP 11526` (`HD 15305` / `BD+29 419` / `Gaia DR4 131473694870545152`)

**Prepared:** 2026 December 22 *(Coordinate-corrected `R10-08`–`R10-10` & observing-feasibility release revision)*  
**Target Class:** Nearby (`d = 135 pc`, `G = 8.463`, `K_s = 7.714`) F1–F2V `γ Doradus`-like pulsator with a dynamically massive (`3σ ≥ 1.868 M☉` under full HGCA; open upper tail to `~4.2 M☉`), optically faint companion system  
**Status:** `PASS_WITH_CAVEATS` (Dual-Red-Team verified; zero prior compact-object claims found in checked databases through 2026 December 22; prior PMa detections in Brandt HGCA `χ² = 73,030` & Kervella et al. 2022 `180.3σ`; cached Skiff spectral catalog record `1979RA......9..479C` carries an unverified `"composite?"` remark)

---

## 1. Exact Target Coordinates, Identifiers & Photometry

| Field | Exact Value |
|---|---|
| **Primary Identifiers** | `HIP 11526` = `HD 15305` = `BD+29 419` = `TYC 1778-529-1` = `TIC 118417718` = `NSV 15517` = `Gaia DR4 131473694870545152` |
| **Coordinates (`ICRS, J2017.5`)** | **`RA = 37.1508256°` (`02h 28m 36.20s`), `Dec = +29.7368699°` (`+29° 44' 12.7"`)** *(Triangulum; exact Gaia DR4 J2017.5 astrometry)* |
| **Proper Motion (`J2017.5`)** | `μ_α* = +4.648 mas yr⁻¹`, `μ_δ = +35.785 mas yr⁻¹` (`a_AL = (-0.521, -0.133) mas yr⁻²`; tabulated HG–DR4 mean `(11.484, 27.297) mas yr⁻¹` on `26.2/25.9 yr` baselines) |
| **Parallax & Distance** | `ϖ_corr = 7.482 mas` (`ϖ_raw = 7.421 mas`, official DR4 `ZP = -60.67 μas`) → **`d = 133.7–135.0 pc`** |
| **Brightness & Colors** | `G = 8.463`, `V = 8.534`, `B-V = +0.356`, `J = 7.843 ± 0.026`, **`H = 7.780 ± 0.026`**, `K_s = 7.714 ± 0.018` (`V-K_s = +0.820`), `W1 = 7.627`, `FUV = 15.676 ± 0.029` (`Fafl=0`), `NUV = 12.756` (`Nafl=8` bright-star artifact caution) |
| **Primary Properties** | Calibrated `T_eff = 6712–6958 K` (`F1–F2V`), `M_1 ≈ 1.45–1.55 M☉` (adopted `1.50 M☉`), `γ Dor`-like pulsator (`f_1 = 0.5011 c d⁻¹`, `P_1 = 1.9956 d`, `14.75 mmag`) |
| **Northern Observing Season** | **2027 August – 2028 January** (Opposition / Midnight Transit: **2027 November 1**; airmass `< 1.15` from Maunakea, Palomar, Kitt Peak, & La Palma) |

---

## 2. Primary Science Goal: All-PA (`0°–360°`) High-Contrast Imaging (Sub-`0.10"` Speckle + `0.10"–0.50"` AO) & Spectroscopy

Coordinate-specific joint Gaia DR4 (`52` clean AL transits, rebuilt AL residual RMS `52.9 μas`; `23` valid RVs) + Brandt HGCA astrometry (evaluating Hipparcos RA on its `1991.3` epoch grid and Declination on its `1991.6` epoch grid, with coordinate-specific HGCA spin baseline ratios) yields a strong conditional lower companion mass bound (`M_3 ≥ 1.868 M☉` at `3σ`, best found `χ²_min = 68.440` at `M_3 = 2.184 M☉, P = 52.05 yr`, `Δχ²(1.45 M☉) = +64.25` / `8.02σ` full HGCA; `8.06σ` / `1.874 M☉` with zero RVs; `1.858 M☉` with finer DR3 epochs; conditional `2.73–3.28σ` when dropping `pm_HIP`) paired with an open upper mass tail (`3.00 M☉` at `P = 292.3 yr`, `Δχ² = +3.29`; `3.50 M☉` at `P = 520.0 yr`, `Δχ² = +3.61`; and `4.20 M☉` at `P = 520.0 yr`, `Δχ² = +7.94`, where both the `3.5` and `4.2 M☉` examples sit on our `520 yr` search ceiling). Variability-induced astrometric photocenter motion (`VIM`, `N = 48` high-S/N transits spanning `0.137 mag`) constrains unresolved constant light inside Gaia's AL window to **`f_const = +0.00161 ± 0.00196` (`138 yr`, `3σ < 0.0075`, `ΔG ≳ 5.3 mag`)** and **`+0.00128 ± 0.00153` (`292 yr`, `3σ < 0.0059`, `ΔG ≳ 5.6 mag`)**, subject to AL-window scope and awaiting color-dependent centroid calibration. Consistent `3.0 Gyr` solar-metallicity MIST modeling strongly disfavors ordinary single MS stars and bright `MS+MS` pairs.

**Three physically distinct companion architectures remain viable and require direct observational discrimination:**
1. **Faint hierarchical multiples & hybrid WD + M-dwarf systems (e.g., `1.30 M☉ WD + 2 × 0.45 M☉`, `ΔG = 5.67, ΔK_s = 3.14`; `4 × 0.55 M☉`, `ΔK_s = 1.57`; `6 × 0.367 M☉`, `ΔK_s = 2.39`):** Directly testable by deep NIR AO (`K_s/H`) and optical speckle imaging, **subject to measured on-sky contrast curves across all position angles and separations down to `< 0.10"`**. Note that on the same `3.0 Gyr` solar-metallicity MIST grid, a single `0.15 M☉` M-dwarf has **`ΔK_s ≈ 6.34–6.35 mag`**, so final companion-mass completeness cannot be guaranteed in advance and must be established from empirical post-processing contrast curves.
2. **Cool massive double white dwarf (`~1.1 + 1.1 M☉`):** Optically and NIR faint (`ΔG, ΔK_s > 8 mag`); cooling age is model-dependent and unconstrained by GALEX. **Critical FUV sensitivity constraint:** two `10,000 K` white dwarfs (`R = 0.0068 R☉` at `135 pc`) emit an unextincted blackbody flux at `130 nm` of only **`~4.06 × 10⁻¹⁷ erg s⁻¹ cm⁻² Å⁻¹`** — **12× fainter** than a shallow `5 × 10⁻¹⁶ erg s⁻¹ cm⁻² Å⁻¹` threshold. Consequently, a `5 × 10⁻¹⁶` FUV null observation can test only hotter/younger WDs and **cannot** rule out a `10,000 K` cool double WD; reaching `10,000 K` cool WDs requires `~10⁻¹⁷`-level deep `HST/COS` FUV spectroscopy (still subject to interstellar `E(B-V)` extinction and glare from the F1–F2V primary's UV wing).
3. **Single `~2.2–4.2 M☉` massive neutron star or lower mass-gap black hole at `135 pc`:** Under a non-accreting dormant-remnant expectation, produces no significant photospheric excess above the F1–F2V primary across optical, NIR, or FUV wavelengths (`ΔK_s > 8`).

### 2027.5 & 2027.8 Illustrative Multi-Family Astrometric & Primary-RV Ephemeris

Because the posterior spans distinct short-period and long-period orbital families — including a **corrected short-period `3.00 M☉` branch reaching `ρ = 84.8 mas` at `PA = 173.5°` (`2027.5`; `82.6 mas, PA 170.7°` at `2027.8`; `Δχ² = +5.63` before approximate Tycho-2 information)** — **do NOT restrict imaging to a narrow sector or `≥ 0.10"` inner working angle**. Request **all-position-angle (`0°–360°`) coverage** combining **sub-`0.10"` optical speckle (`0.02"–0.50"`, explicitly covering `50–100 mas`)** and **full-field NIR AO (`0.10"–0.50"`)**:

| Illustrative Orbital Family | `P` (yr) | `e` | `M_3` (`M☉`) | `Δχ²` (main fit) | `2027.5` `ρ` / `PA` | `2027.8` `ρ` / `PA` | Predicted Primary RV* `2027.5` / `2027.8` (`γ`) (km/s) |
|---|---:|---:|---:|---:|---|---|---|
| **Short-period `3.0 M☉` branch** *(before approx. Tycho-2)* | `37.00` | `0.603` | `3.00` | `+5.63` | **`84.8 mas / 173.5°`** | **`82.6 mas / 170.7°`** | **`+12.40` / `+12.82`** (`γ = +0.30`) |
| **Short-period best found** | `52.05` | `0.371` | `2.184` | `0.00` | **`162.8 mas / 208.6°`** | **`163.4 mas / 207.3°`** | **`+5.43` / `+5.53`** (`γ = +3.19`) |
| **Tycho-2–favored branch** *(approx. `1905–1991` chord)* | `138.26` | `0.580` | `2.26` | `+3.83` *(finer-epoch excl. Tycho; `+6.14` tabulated; `χ²_tyc = 73.564`)* | **`314.1 mas / 230.4°`** | **`316.2 mas / 229.8°`** | **`+3.07` / `+3.09`** (`γ = +3.77`) |
| **Long-period `3.0 M☉` branch** | `292.28` | `0.765` | `3.00` | `+3.29` | **`412.6 mas / 239.7°`** | **`415.6 mas / 239.3°`** | **`+1.90` / `+1.90`** (`γ = -0.74`) |
| **Extended `3.5–4.2 M☉` tail** *(at `520 yr` search ceiling)* | `520.0` | `0.842–0.852` | `3.50–4.20` | `+3.61` to `+7.94` | `454–490 mas / 242°–244°` | `458–493 mas / 242°–244°` | `+1.96` to `+1.97` / `+1.95` to `+1.96` |

*\*Predicted **primary** radial velocities (`γ + v_1(t)`) exclude intrinsic `γ Dor`-like pulsation excursions (`±4–6 km s⁻¹`).*

---

## 3. Recommended Northern Facilities & Exposure Plan

| Priority | Facility & Instrument | Band / Mode | Target Metric & Measured-Contrast Requirement | Specific Hypothesis Tested |
|---:|---|---|---|---|
| **1A (Imaging — All-PA Optical Speckle, incl. Sub-`0.10"`)** | **Gemini-North / `'Alopeke`** (`562 & 832 nm`) OR **WIYN 3.5 m / `NESSI`** (`562 & 832 nm`) | Dual-channel optical speckle, **all PAs (`0°–360°`), `0.02"–1.2"`** | Measured empirical contrast curves across `0.05"–0.50"` (aiming for `Δm_832 ≈ 4–6 mag`, calibrated directly on-sky) | **Essential sub-`0.10"` coverage** for the corrected short-period `3.0 M☉` branch (`82.6–84.8 mas, PA 170.7°–173.5°`), plus optical checks for any hidden `0.02"–0.10"` inner perturber across all PAs. |
| **1B (Imaging — All-PA NIR AO)** | **Keck II / `NIRC2`** (`Brγ` / `K_s` + `H`, NGS on `V = 8.53` target) OR **Palomar 200" / `PHARO`** (`Brγ` / `K_s`) | `K_s`, `H` full field, **all PAs (`0°–360°`), `0.08"–0.60"`** | Measured on-sky `5σ` contrast curve targeting **`ΔK_s ≈ 4.5–6.0 mag`** across `0.10"–0.50"` (and deepest achievable contrast at `0.08"–0.10"`) | Directly tests the hybrid `1.30 M☉ WD + 2 × 0.45 M☉` (`ΔK_s = 3.14`), `4 × 0.55 M☉` (`1.57`), and `6 × 0.367 M☉` (`2.39`) architectures; single `0.15 M☉` M-dwarfs reach `ΔK_s ≈ 6.34–6.35 mag`, so final mass completeness must be derived from the measured contrast curve. |
| **2 (Time-Series Spectroscopy + Photometry)** | **TNG / `HARPS-N`** OR **NOT / `FIES`** (`380–680 nm`, `R ≥ 67,000`), paired with simultaneous multicolor ground photometry | `6–10` epochs over `10–14` nights (`2027 Oct–Nov`, `~2027.8`) | `S/N ≥ 80` at `400 nm` (~5–8 min/epoch on `V = 8.53`) | (i) Tests line-profile bisector variability vs coherent barycentric `2.888 d` SB1 (`+2.18 ± 0.45 km/s` residual vs `G`–RV `-0.916`); (ii) Directly inspects `390–450 nm` for the cached Skiff `1979RA......9..479C` `"composite?"` remark & precision `T_eff / log g / [Fe/H]`; (iii) Measures the `2027.8` mean **primary** RV (`+12.82` vs `+5.53` vs `+3.09` vs `+1.90 km/s`) separating orbital branches. |
| **3 (UV Remnant Classifier — Conditional on Clean AO + Speckle Null)** | **`HST` / `COS` (`G140L`, deep multi-orbit exposure)** | FUV `115–160 nm` | **Deep sensitivity approaching `~10⁻¹⁷ erg s⁻¹ cm⁻² Å⁻¹` at `130 nm`** (after accounting for `E(B-V)` extinction and F1–F2V primary UV wing glare) | Two `10,000 K` WDs (`R = 0.0068 R☉` at `135 pc`) emit only `~4.06 × 10⁻¹⁷ erg s⁻¹ cm⁻² Å⁻¹` at `130 nm` (`12×` below `5 × 10⁻¹⁶`). A shallow `5 × 10⁻¹⁶` limit constrains only hotter/younger WDs; testing `10,000 K` cool DWDs vs a single `2.2–4.2 M☉` NS/BH requires `~10⁻¹⁷`-level deep `HST/COS` FUV spectroscopy with careful primary-wing and reddening modeling. |
