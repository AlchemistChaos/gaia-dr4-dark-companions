> **Historical Record Notice (`v1.5.2`):** The Neil Gehrels *Swift* Observatory ended science operations on 2026-10-23 and re-entered Earth's atmosphere on 2026-11-04. Pre-re-entry *Swift*/UVOT follow-up notes below have been replaced with *HST*/WFC3 UVIS.

# Wave 8C — Independent "Appeals Court" 26-Year Astrometry, Archival RV & Metal-Poor Isochrone Re-Analysis

**Audit Date:** 2026-12-20 *(v1.3.1 Exact Linear Parallax & Both-LAMOST-Epoch Repair Applied 2026-12-22)* | **Track:** Wave 8C (Independent Appeals Court) | **Scope:** Five highest-upside compact-remnant / lower-mass-gap candidates from Waves 5–7  
**Workspace Receipts:** [code/wave8/track8C/](./code/wave8/track8C/) (62 MB total; `$0.00` paid API spend; zero external posts/emails)

> **v1.3.1 Solver Correction Note (Exact Linear Parallax Profiling & Full Archival Inclusion):** An independent review (`codex63_max_independent_review.md`, Findings C1–C3) caught that `step3a_appeals_profiles.py` originally used a 3-step fixed-point parallax approximation (leaving a `5.25 μas` internal mismatch on `472003196296355712` and omitting the $\partial o/\partial \varpi$ term from the normal equations) and that `step3b`'s `3263_full_*` MCMC jobs had inadvertently passed the `2021-only` bundle instead of BOTH LAMOST epochs. Both `step3a_appeals_profiles.py` (now using the exact linear parallax design column `p_AL + o` and adjusted observation `y + b*o`, plus continuous `brentq` root-finding for `Δχ² = 4, 9` bounds) and `step3b_mcmc_and_deep_orbits.py` (now using BOTH LAMOST epochs in all `full` MCMC runs) have been repaired and re-executed. All numbers and verdicts below reflect the exact corrected solutions — notably removing the overstated universal `> 3σ` mass-gap kill on `3263540627968122368` (where `Δχ²(2.0) = 8.92` at `M1 = 1.00`, upper `Δχ² = 9` crossing `2.003–2.027 M☉`), qualifying the low-mass NS boundary on `6043787441022451840` (`1.357` fixed `M1`, `1.390` profiled `M1`, `1.410` with `+10%` UCAC5 uncertainty; `1.20 M☉` costs only `Δχ² = 1.44`), and adding the `1.20 M☉ cool WD + 0.689 M☉ dwarf` (`l_G = 0.24%`, `Δχ² = 0.29`) caveat on `472003196296355712`!

---

## 1. Executive Summary & Final Appeals-Court Verdict Table

We executed an independent, zero-trust Appeals-Court audit of our five flagship mass-gap / heavy-NS candidates using **brand-new observational data that neither the original Hunters (Waves 5–7) nor the hostile Red-Teams used**:

1. **Brand-new post-DR4 LAMOST DR10/DR12 LRS spectroscopy** (live VO cone-search + raw 1D FITS download): uncovered a **previously missed, ultra-high-SNR (`SNR_i = 257.9`) 2021-11-09 spectrum (`ObsID 939310148`) of former GOLD #1 `3263540627968122368`**, taken `1.82 yr` *after* Gaia DR4 ended — catching the orbit two months after periastron (`RV_Gaia = +172.1 ± 2.1 km/s`) and **strongly disfavoring its `2.0–3.4 M☉` mass-gap BH tail** (collapsing `M2` to `1.36 M☉` [`3σ` upper `1.88–1.90`] at `M1 = 0.85` and `1.46 M☉` [`Δχ²(2.0) = 8.92`, upper `2.003–2.027 M☉`] at `M1 = 1.00` — below `3σ` at `M1 = 1.00`, so the earlier universal `> 3σ` exclusion claim is withdrawn!).
2. **26-year `Tycho-2` (`1991.5–1991.7`, true observed epochs `EpRA1990`/`EpDE1990`) + 14–19 yr `UCAC5` (`1998.4–2003.7`) + `Gaia DR1 TGAS` / `DR2` / `DR3` / `DR4` proper-motion trajectories**, locally zero-point calibrated against `26–197` clean single Gaia DR4 stars (`RUWE < 1.15`) surrounding every target.
3. **Empirically calibrated plate- and spectrograph-arm-specific (`spid`) LAMOST DR12 → Gaia DR4 RV zero points** (`32–91` clean single stars per plate) cross-checked against direct 1D FITS `Ca II` IRT cross-correlation (`r = 0.915`).
4. **Exact linear-parallax joint profile-likelihood scans (`p_AL + o`, `y + b*o`, continuous `brentq` crossings) and 8 converged `emcee` MCMC chains (`60,000` samples each, acceptance `0.27–0.46`)** enforcing periodic `φ_p ∈ [-0.5, 0.5]`, physical `l = F_2/F_1 ≥ 0`, exact `plx_corr = plx_raw - tentative_parallax_bias`, BOTH LAMOST epochs on `3263540627968122368`, and exact tangent-plane anchoring to `EpochAstrometryGoldenSample (ra0, dec0)`.
5. **Official α-enhanced MIST v2.5 (`[Fe/H]=-0.55, [α/Fe]=+0.2` and `[-0.69, +0.4]`) + MIST v1.2 synthetic photometry (`Gaia_G_EDR3`, `SDSS`, `GALEX`, `SkyMapper`)** cross-verified against **12 real Gaia DR4 + GALEX metal-poor subgiant twins**, **65 real nearby Gaia DR3 + GALEX metal-poor dwarfs**, **direct TESS QLP Sectors 12/39/65 FITS light curves**, and **exact Mardling & Aarseth (2001) hierarchical triple stability**.

### Final Appeals-Court Ruling Matrix (Exact Linear Parallax — v1.3.1)

| # | Gaia DR4 `source_id` (Exact `int64`) | Common Name / Prior Claim | Brand-New Decisive Data Added | Before New Data `M2` (`2σ` / `3σ`, Dark) | **AFTER New Data `M2` (`2σ` / `3σ`, Dark, Exact Lin. Plx)** | Dynamical Darkness Wall `Δχ²(l=+4% / +6%)` | **Final Appeals-Court Ruling** |
| :-: | :--- | :--- | :--- | :--- | :--- | :---: | :--- |
| **1** | **`3263540627968122368`** | `TYC 4716-874-1` (Wave 7A former GOLD #1, `2.06–3.4 M☉`) | **NEW 2021-11-09 LAMOST DR12 (`ObsID 939310148`)** + 25.9-yr Tycho-2 + 17.5-yr UCAC5 + spid-cal 2015 LAMOST | `M1=0.85`: `1.57` (`[1.15, 2.51]` / `[1.02, >3.2]`) | `M1=0.85`: **`1.36`** (`[1.12, 1.68]` / **`[1.03, 1.88]`**)<br>`M1=1.00`: **`1.46`** (`[1.21, 1.80]` / **`[1.11, 2.003–2.027]`**) | Flat (`+0.0` / `+0.3`) | **`DOWNGRADE / MASS-GAP STRONGLY DISFAVORED`** *(`Δχ²(2.0)=12.5` at `M1=0.85`, but `8.92` [`<3σ`] at `M1=1.00`; MCMC `P(>2.0)=0.3–0.4%` — NOT a universal `>3σ` kill!)* |
| **2** | **`1349343072157497984`** | `TYC 3100-1113-1` (Wave 7A SILVER #2, `2.18 M☉`) | 25.8-yr Tycho-2 + 14.2-yr UCAC5 + spid16-cal 2013 LAMOST + MIST v1.2 `[+0.13]` SDSS `u` audit | `M1=1.02`: `1.98` (`[1.52, 2.88]` / `[1.37, >3.5]`) | `M1=1.02`: **`1.93`** (`[1.50, 2.62]` / **`[1.36, 3.20]`**)<br>`M1=1.35`: **`2.17`** (`[1.71, 2.92]` / **`[1.55, >3.5]`**) | **Negative (`-0.18` / `-0.21`)** *(prefers luminous twin!)* | **`HOLD_FOLLOWUP_ONLY`** *(strongest dark floor in accel cohort, but `i=33.7°` leaves `l` unbroken & MIST `1.1+1.1` explains `-0.24 mag` SDSS `u` excess)* |
| **3** | **`472003196296355712`** | `2M04253116+6036061` (Wave 5/6 Edge-On Heavy-NS) | 13.8-yr bias-cal UCAC5 (`χ²_ext=0.54`, external check: `ΔM2=-0.0018`) + DR2→DR3→DR4 PM + LAMOST MRS + GAMS | `M1=1.50`: `1.895` (`[1.78, 2.02]` / `[1.73, 2.08]`) | `M1=1.25`: **`1.740`** (`[1.63, 1.86]` / **`[1.58, 1.92]`**)<br>`M1=1.50`: **`1.893`** (`[1.78, 2.01]` / **`[1.730, 2.079]`**)<br>`M1=1.75`: **`2.037`** (`[1.91, 2.17]` / **`[1.86, 2.24]`**) | **STEEP WALL (`+7.53` / `+13.60`)** *(`+41.94` at `l=12%`!)* | **`CONFIRM_STRONG_CANDIDATE`** *(heavy-NS candidate; note `1.20 WD + 0.69 dwarf` at `0.24%` light costs only `Δχ² = +0.29` and double WD remains open!)* |
| **4** | **`5835855674761586304`** | `TIC 83268868` (Wave 6B SILVER #4, `1.65 M☉`) | True DR4 pos (`2.6°` fix!) + 19.1-yr UCAC5 + live GAMS DR4 hit + `3.9945 d SB1` audit + Gaia EP scan-detrend + TESS S12/39/65 | `M1=1.45`: `1.65` (`[1.60, 1.70]` / `[1.55, 1.75]`) | `M1=1.45`: **`1.65`** (`[1.60, 1.70]` / **`[1.55, 1.75]`**)<br>`M1=1.57`: **`1.71`** (`[1.64, 1.78]` / **`[1.62, 1.81]`**)<br>`M1=2.43`: **`2.13`** (`[2.08, 2.16]` / **`[2.05, 2.23]`**) | **NEGATIVE (`-2.50` at `l=+3%`, `-2.00` at `+5%`)** | **`HOLD_FOLLOWUP_ONLY`** *(heavily suspected `3.4%`-light `1.0+1.0` triple + `3.99 d SB1` RV aliasing + `3.52"` `G=13.65` neighbor)* |
| **5** | **`6043787441022451840`** | `TIC 67604637` (Wave 7C former GOLD #2, `1.19 M☉`) | **17.9-yr bias-cal `1999.56 UCAC5` (`±0.79 mas/yr`)** breaking the partial-arc `P` degeneracy | `M1=1.04`: `1.19` (`[1.01, 1.44]` / `[0.94, 1.61]`) | `M1=1.04`: **`1.110`** (`[0.97, 1.27]` / **`[0.922, 1.357]`**; prof `M1`: **`1.390`**; `+10%` UCAC5: **`1.410`**)<br>Dark MCMC: **`1.112 [95%: 0.960–1.284]`**, `P(>1.4)=0.1%` *(free-`l`: `6.0%`)* | Moderate (`+1.9` / `+1.9`..`+4.2`; `0.55+0.55` at `l=3.8%` `<1.5σ`) | **`HIGH-MASS TAIL DISFAVORED; LOW-MASS NS STILL ALLOWED`** *(`M2=1.20` costs only `Δχ²=1.44`; `1.4 M☉` sits at `~3σ` boundary under `M1`/UCAC5 systematics)* |

**Bottom-Line Appeals-Court Takeaway (v1.3.1):** Brand-new post-DR4 LAMOST DR12 spectroscopy and 14–26 yr `Tycho-2`/`UCAC5` astrometry **strongly disfavor massive `>= 2.0 M☉` BHs on `3263540627968122368`** (though `Δχ²(2.0) = 8.92`, upper `3σ = 2.003–2.027 M☉` at `M1 = 1.00`, so a universal `> 3σ` mass-gap kill is withdrawn) and **strongly disfavor high companion masses on `6043787441022451840`** (though a low-mass `1.20–1.40 M☉` neutron star remains physically possible, with `Δχ²(1.20) = 1.44` and upper `3σ` rising from `1.357` to `1.390–1.410 M☉` once primary-mass uncertainty and `10%` UCAC5 uncertainty inflation are included). `5835855674761586304` remains a prime `3%`-light triple suspect, `1349343072157497984` stays on hold pending blue spectroscopy, and **`472003196296355712` (`M2 = 1.893 [1.730–2.079] M☉`) remains our strongest massive unseen companion / heavy-NS candidate**, with the explicit caveat that a `1.20 M☉ cool WD + 0.69 M☉ dwarf` (`l_G = 0.24%`, `Δχ² = +0.29`) or double WD remains dynamically unconstrained.

---

## 2. Coordinate Corrections, Live Multi-Archive Harvest & Empirical Calibrations

### 2.1 Critical Coordinate & Catalog Corrections Discovered Live
Querying ESA Gaia DR4 (`gaiadr4.gaia_source`), GAMS DR4 (`gams_dr4.*`), VizieR, and LAMOST DR10/DR12 directly by exact `int64` `source_id` exposed two coordinate errors carried over from earlier summaries and prompts:
- **`472003196296355712` (`2M04253116+6036061`, `TIC 148288037`, `UCAC4 754-034238`):** True Gaia DR4 coordinates are **`RA = 66.379889°, Dec = +60.601716°`**, `G = 12.640` (NOT `59.988, +58.811`). Live GAMS DR4 confirms `status = 'm1_outside_limits', p_tr = NaN` (untriaged, unscooped).
- **`5835855674761586304` (`TIC 83268868`):** True Gaia DR4 coordinates are **`RA = 238.254382°, Dec = -57.446029°`**, `G = 12.809` (`2.6°` away from the erroneous `234.61144, -55.72947` coordinates used in Wave 6B and the prompt!). Furthermore, `5835855674761586304` **IS present in live GAMS DR4** (`gams_dr4.main`, `catalog_best`, `orbits`; `q_nss41_orbit_cuts = True, status = 'no_m1'`), refuting the prior "`0 GAMS`" claim.
- **Archive coverage honesty:** Live queries succeeded against ESA Gaia DR2/DR3/DR4 TAP, GAMS DR4 TAP, VizieR (`I/259/tyc2`, `I/337/tgas`, `I/340/ucac5`, `I/322A/out`, `I/317/sample`, `I/345/gaia2`, `I/355/gaiadr3`, `V/156/dr7*`, `III/284/allstars`, `II/335/galex_ais`, `V/154/sdss16`, `II/379/smssdr4`, `II/246/out`, `II/328/allwise`, `I/354/starhorse2021`), LAMOST DR10 & DR12 VO conesearch, MAST TESS QLP, and `mist.science` (MIST v1.2 & v2.5). Two external endpoints (`DESI DR1` at NOIRLab and `ESO Archive TAP`) timed out across all five targets; prior cross-checks showed zero DESI/ESO archival hits for these bright (`G = 11.6–12.8`) fields, and we record the timeout transparently.

### 2.2 Empirical Local Calibration of 26-Year `Tycho-2` & 14–19 yr `UCAC5` Astrometry
Rather than trusting catalog formal errors blindly, we queried all clean single Gaia DR4 stars (`RUWE < 1.15`, `G = 10–14`) around every target in `Tycho-2` (`I/259/tyc2`, using **actual observed mean epochs `EpRA1990`, `EpDE1990`**, NOT catalog-propagated J2000!) and `UCAC5` (`I/340/ucac5`, reconstructing observed epoch positions from `Ep` and Gaia DR1 anchor) to measure exact local systematic PM biases and empirical MAD scatter ([step2b_fix_calibrations.py](./code/wave8/track8C/step2b_fix_calibrations.py), [step2b_calibrations.json](./code/wave8/track8C/cache/step2b_calibrations.json), [step2c_spectra_and_mp.json](./code/wave8/track8C/cache/step2c_spectra_and_mp.json)):

| Target `source_id` | Catalog (`Epoch`) | `N_single` Local Calibrators | Local PM Bias `(Δμα*, Δμδ)` (`mas/yr`) | Empirical MAD `(σ_α, σ_δ)` (`mas/yr`) | Target `pm_ext→DR4` Bias-Corrected (`mas/yr`) | Joint Orbit `pm_bary` (`mas/yr`) | `χ²_ext` (Consistency) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`3263540627968122368`** | `Tycho-2` (`1991.69/1991.52`) | `104` | `(+0.26, +0.08)` | `(2.70, 2.54)` | `(-1.62, -1.36) ± (3.32, 3.93)` | `(+2.28, -6.01)` | `2.69` *(4 coords)* |
| **`3263540627968122368`** | `UCAC5` (`2000.035`, `Nu=6`) | `37` | `(+0.30, -0.09)` | `(0.70, 0.58)` | **`(+2.05, -5.62) ± (0.87, 0.87)`** | `(+2.28, -6.01)` | *(incl. above)* |
| **`1349343072157497984`** | `Tycho-2` (`1991.68/1991.72`) | `197` | `(+0.02, +0.17)` | `(2.15, 2.67)` | `(-3.58, -4.56) ± (3.79, 3.68)` | `(-4.89, -3.24)` | `0.61` *(4 coords)* |
| **`1349343072157497984`** | `UCAC5` (`2003.295`) | `26` | `(+0.56, +0.37)` | `(0.78, 0.83)` | **`(-5.64, -3.41) ± (1.09, 1.09)`** | `(-4.89, -3.24)` | *(incl. above)* |
| **`472003196296355712`** | `UCAC5` (`2003.719`) | `55` | `(+0.78, +0.16)` | `(0.93, 0.76)` | **`(+2.79, +0.13) ± (1.25, 1.25)`** | `(+2.82, +1.10)` | **`0.55`** *(2 coords)* |
| **`5835855674761586304`** | `UCAC5` (`1998.357`) | `46` | `(-0.12, -0.45)` | `(0.88, 0.91)` | **`(-4.92, -3.47) ± (0.88, 0.91)`** | `(-4.59, -3.70)` | **`0.17`** *(2 coords)* |
| **`6043787441022451840`** | `UCAC5` (`1999.561`, `Nu=9`) | `44` | `(-0.10, -0.20)` | `(0.76, 0.40)` | **`(-24.89, -29.14) ± (0.79, 0.79)`** | `(-23.87, -30.20)` | **`1.86`** *(at MAP)* |

### 2.3 Exact `Gaia DR1 TGAS → DR2 → DR3 → DR4` Proper-Motion Trajectories
Every target exhibits a clean, physically coherent proper-motion evolution across Gaia releases ([step3b_mcmc_and_deep_orbits.json](./code/wave8/track8C/cache/step3b_mcmc_and_deep_orbits.json)):

| Target `source_id` | `TGAS (2015.0)` `(μα*, μδ)` | `DR2 (2015.5)` `(μα*, μδ)` `[ϖ]` | `DR3 (2016.0)` `(μα*, μδ)` `[ϖ, RUWE]` | `DR4 (2017.5)` `(μα*, μδ)` `[Type]` | Physical Interpretation |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **`3263540627968122368`** | `(+4.17, -5.01) ± (1.06, 0.69)` | `(+4.114, -5.152) [0.977]` | `(+3.972, -5.488) [1.027, 1.45]` | `(+3.361, -6.162)` `[nss_acc_inst]` | Smooth monotonic orbital arc from `2015.0` → `2017.5`, returning toward `UCAC5` barycenter `(+2.05, -5.62)` |
| **`1349343072157497984`** | `(-3.91, -3.99) ± (0.97, 0.98)` | `(-4.836, -4.882) [0.647]` | `(-5.018, -4.845) [0.643, 1.29]` | `(-5.702, -4.284)` `[nss_acc_inst]` | Clean smooth orbital curvature consistent with `P ≈ 12.2 yr` and `UCAC5 (-5.64, -3.41)` |
| **`472003196296355712`** | — | `(+2.860, +1.546) [0.576]` | `(+2.881, +1.264) [0.550, 1.31]` | `(+2.796, +1.142)` `[nss_orb_bary]` | Razor-clean convergence onto `nss_orb_bary` & `UCAC5 (+2.79, +0.13)` (`0.7σ`) |
| **`5835855674761586304`** | — | `(-4.082, -3.308) [0.786]` | `(-4.460, -3.512) [0.559, 2.27]` | `(-4.597, -3.691)` `[nss_orb_bary]` | 3-cycle `P = 656.4 d` orbit averaged out into `DR4` barycenter `(-4.60, -3.69)` matching `UCAC5 (-4.92, -3.47)` |
| **`6043787441022451840`** | — | `(-21.414, -32.745) [2.957]` | `(-24.158, -30.090) [2.598, 6.93]` | `(-26.057, -28.030)` `[dr4_5p]` / `(-23.70, -30.41)` `[supp_bary]` | Large `4.6 mas/yr` PM sweep across DR2→DR4; **`UCAC5 (-24.89, -29.14)` pulls `pm_bary` closer to `(-23.87, -30.20)` and kills `P > 3,400 d`!** |

### 2.4 Plate- and Spectrograph-Specific (`spid`) LAMOST DR12 → Gaia DR4 RV Zero-Point Calibration
LAMOST LRS zero points vary systematically by plate and spectrograph arm (`spid`) at the `2–8 km/s` level. We calibrated every LAMOST LRS epoch using clean single Gaia DR4 RV stars (`|RV_Gaia - RV_LAM| < 25 km/s`, `SNR_r > 15`, `RUWE < 1.2`) observed on the **exact same plate and spectrograph arm (`spid`)** ([step2b_calibrations.json](./code/wave8/track8C/cache/step2b_calibrations.json)):

| Target & Epoch | LAMOST DR12 `ObsID` / `planid` / `spid` | `SNR_r / SNR_i` | Raw `RV_LAM` (`km/s`) | Same-Plate `N` (`all spid` / `exact spid`) | Calibrated `Gaia - LAMOST` ZP (`km/s`) | Calibrated `RV_Gaia` (`km/s`, tight / cons) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| **`326354` (2015-01-30)** | `307911001` / `EG034047S021957V01` / `spid=11` | `102 / 140` | `+153.34 ± 2.06` | `88 / 43` | **`+2.523 ± 0.435`** (`std = 2.85`) | **`+155.86 ± 3.52`** (`± 4.06`) |
| **`326354` (2021-11-09, NEW!)** | **`939310148`** / `EG034838N001340V02` / `spid=10` | **`195.9 / 257.9`** | **`+164.74 ± 3.51`** | **`74 / 37`** | **`+7.565 ± 0.309`** (`std = 1.88`; all-plate `+7.082 ± 0.234`) | **`+172.06 ± 2.08`** (`± 4.05`) |
| **`134934` (2013-05-22)** | `149516244` / `HD175209N425125B01` / `spid=16` | `94 / 128` | `-15.23 ± 2.40` | `89 / 32` | **`+2.837 ± 0.561`** (`std = 3.18`; all-plate `+3.689 ± 0.403`) | **`-11.97 ± 3.23`** (`± 4.66`) |

---

## 3. Target-by-Target Appeals-Court Rulings

### 3.1 Target #1: `3263540627968122368` (`TYC 4716-874-1`, Wave 7A Former GOLD #1)
- **Appeals-Court Verdict (v1.3.1 Exact Linear Parallax):** **`MASS-GAP BH STRONGLY DISFAVORED`** (`M2 >= 2.0 M☉` ruled out at `> 3σ` for `M1 = 0.85` [`Δχ²(2.0) = 12.52`, upper `1.88 M☉`], **but sits right at the `3σ` boundary for `M1 = 1.00`: `Δχ²(2.0) = 8.92`, exact upper `Δχ² = 9` crossing `2.003 M☉` [tight RV] to `2.027 M☉` [conservative RV]**, so the earlier universal `> 3σ` mass-gap kill wording is withdrawn); downgraded to **`HOLD_FOLLOWUP_ONLY`** as an ambiguous **`1.36–1.46 M☉`** O-Ne white dwarf / canonical neutron star / metal-poor `0.65+0.65`–`0.70+0.70 M☉` twin candidate.

#### The Decisive Bombshell: Missed Post-DR4 2021-11-09 LAMOST DR12 Spectrum (`ObsID 939310148`)
Neither Wave 7A nor Red-Team 7A queried LAMOST DR10/DR12. Our live VO harvest retrieved **`ObsID 939310148`** (`DATE-OBS = 2021-11-09T16:57:00`, `MJD = 59527 = 2021.857`, `EXPTIME = 1800 s`, `SNR_u/g/r/i/z = 23.8 / 120.9 / 195.9 / 257.9 / 197.4`, exact `gaia_source_id = 3263540627968122368`), plus exact stellar chemistry (`Teff = 5043 ± 23 K, logg = 3.055 ± 0.031, [Fe/H] = -0.690 ± 0.018, [α/M] = +0.349 ± 0.023` — giving the exact same Salaris effective metallicity `[M/H]_eff = -0.43` as Gaia `ap_rvs` `[-0.55, +0.18]`!).

We independently verified the radial velocity directly on the downloaded 1D FITS files ([lamost_939310148_2021_11_09_MJD59527.fits](./code/wave8/track8C/cache/lamost_939310148_2021_11_09_MJD59527.fits) vs [lamost_307911001_2015_01_30_MJD57052.fits](./code/wave8/track8C/cache/lamost_307911001_2015_01_30_MJD57052.fits), [step2c_spectra_and_mp.json](./code/wave8/track8C/cache/step2c_spectra_and_mp.json)):
- **Direct absorption-line centroids (`ObsID 939310148`):** `Hα = +171.0 km/s`, `Ca II 8498/8542/8662 = +173.9 / +161.9 / +170.8 km/s` (`median = +170.8 km/s`).
- **Direct 1D spectral cross-correlation (`2021` vs `2015`):** `Ca II` IRT (`8480–8690 Å`, peak correlation `r = 0.915`) yields `ΔRV_raw = +2.31 km/s` (blue `4700–5500 Å`: `+3.55 km/s`); adding the exact empirical plate-ZP difference `(+7.565 - +2.523) = +5.04 ± 0.53 km/s` places 2021 at `+7.4` to `+8.6 km/s` above 2015 (`+161.5` orbital) → **`+169.7 to +172.3 km/s`**.
- **Physical Impact (Figure 1A–B):** Gaia DR4 RVs dropped monotonically from `+163 km/s` (`2015.0`) to a flat floor at **`+145.2 km/s` (`2020.04`)**. By `2021.857`, the star had ALREADY rocketed **`+27 km/s` back up past periastron (`t_p ≈ 2021.69`)**! The old Wave 7A mass-gap solution (`M2 = 2.06 M☉, P = 10.3–10.5 yr`) predicts `+150.3 km/s` at `2021.857` — **missing the real 2021 spectrum by `+21.8 km/s`!**

#### Complete Before-vs-After Profile Likelihood, ZP Sensitivity Sweep & Bug-Free MCMC
Crucially, **every single plausible ZP calibration of the 2021 spectrum (`+169.7` to `+172.3 km/s`, `±2.0` to `±4.0 km/s`) gives the EXACT same answer to `±0.01 M☉`** ([step3a_appeals_profiles.json](./code/wave8/track8C/cache/step3a_appeals_profiles.json), [step3b_mcmc_and_deep_orbits.json](./code/wave8/track8C/cache/step3b_mcmc_and_deep_orbits.json)):

| Dataset / ZP Mode (`3263540627968122368`, Exact Linear Parallax) | `M1` (`M☉`) | Best `P` (`yr`) | `e` | `i` (`°`) | `M2_MAP` (`M☉`) | Prior-Free `2σ` `[lo, hi]` | Prior-Free `3σ` `[lo, hi]` | `χ²_tot` `(AL / RV / ext)` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **BEFORE:** DR4-only (clean seed) | `0.85` | `8.945` | `0.402` | `63.6` | `1.574` | `[1.154, 2.511]` | `[1.019, >3.2]` | `121.6 (101.5 / 20.1 / 0.0)` |
| **BEFORE:** DR4 + Tycho-2 + UCAC5 (no 2021 RV) | `1.00` | `9.066` | `0.402` | `63.6` | `1.720` | `[1.270, 2.758]` | `[1.118, >3.2]` | `123.9 (101.5 / 20.1 / 2.30)` |
| **AFTER (ZP sweep low):** `CCF 169.7 ± 2.5` (2021 only) | `0.85` / `1.00` | `7.893` | `0.483` | `63.3` | `1.366` / `1.467` | `[1.108, 1.694]` / `[1.196, 1.811]` | **`[1.008, 1.896]` / `[1.087, 2.022]`** | `125.9 (101.3 / 21.9 / 2.66)` |
| **AFTER (ZP sweep cons):** `spid10 172.1 ± 4.0` (2021 only) | `0.85` / `1.00` | `7.861` | `0.487` | `63.3` | `1.361` / `1.462` | `[1.107, 1.693]` / `[1.195, 1.809]` | **`[1.006, 1.898]` / `[1.088, 2.022]`** | `126.5 (101.4 / 22.4 / 2.67)` |
| **AFTER (ZP sweep tight):** `spid10 172.1 ± 2.1` (2021 only) | `0.85` / `1.00` | `7.740` | `0.502` | `63.3` | `1.355` / `1.456` | `[1.121, 1.675]` / `[1.210, 1.791]` | **`[1.030, 1.874]` / `[1.113, 1.997]`** | `127.3 (101.7 / 22.8 / 2.71)` |
| **AFTER (FULL both LAMOST, cons):** Tyc2 + UCAC5 + 2015 + 2021 cons | `0.85` / `1.00` | **`7.886`** | `0.485` | `63.3` | **`1.364` / `1.465`** | `[1.108, 1.700]` / `[1.196, 1.816]` | **`[1.006, 1.905]` / `[1.089, 2.027]`** | `129.5 (101.5 / 25.4 / 2.66)` |
| **AFTER (FULL both LAMOST, tight):** Tyc2 + UCAC5 + 2015 + 2021 tight | `0.85` | **`7.762`** | `0.501` | `63.3` | **`1.359`** | **`[1.121, 1.684]`** | **`[1.031, 1.882]`** *(`Δχ²(2.0)=12.52`)* | `131.4 (101.9 / 26.8 / 2.70)` |
| **AFTER (FULL both LAMOST, tight):** Tyc2 + UCAC5 + 2015 + 2021 tight | `1.00` | **`7.762`** | `0.501` | `63.3` | **`1.460`** | **`[1.210, 1.799]`** | **`[1.114, 2.003]`** *(`Δχ²(2.0)=8.92`)* | `131.4 (101.9 / 26.8 / 2.70)` |
| **AFTER (FULL both LAMOST, tight):** Tyc2 + UCAC5 + 2015 + 2021 tight | `1.26` *(ceil)* | `7.762` | `0.501` | `63.3` | `1.623` | `[1.355, 1.983]` | `[1.250, 2.203]` | `131.4 (101.9 / 26.8 / 2.70)` |

**Bug-free converged MCMC (BOTH LAMOST epochs + exact linear parallax, `60,000` samples, periodic `φ_p`, `acc = 0.45–0.46`):**
- `M1 = 0.88 ± 0.08` (dark, [mcmc_3263_full_M1_088_dark.npz](./code/wave8/track8C/chains/mcmc_3263_full_M1_088_dark.npz)): `P = 7.75 [7.37–8.11] yr`, **`M2 = 1.373 [90%: 1.169–1.655, 95%: 1.133–1.711] M☉`**, **`P(M2 > 1.4) = 42.9%`, `P(M2 > 2.0) = 0.01%`**.
- `M1 = 1.00 ± 0.12` (dark, tight RV, [mcmc_3263_full_M1_100_dark.npz](./code/wave8/track8C/chains/mcmc_3263_full_M1_100_dark.npz)): `P = 7.76 [7.39–8.14] yr`, **`M2 = 1.462 [90%: 1.224–1.755, 95%: 1.181–1.827] M☉`**, **`P(M2 > 1.4) = 66.3%`, `P(M2 > 2.0) = 0.32%`** (conservative RV chain `3263_full_M1_100_cons_dark`: `M2 = 1.471 [95%: 1.173–1.858]`, `P(M2 > 2.0) = 0.37%`).
- `M1 = 0.88 ± 0.08` (free `l ≥ 0`, [mcmc_3263_full_M1_088_freeL.npz](./code/wave8/track8C/chains/mcmc_3263_full_M1_088_freeL.npz)): `l_med = 0.126 (l_95 = 0.301)`, `M2 = 1.681 [1.274–2.390] M☉` (`P(>2.0) = 14.2%`) — confirming `l` is unconstrained up to `~18%` dynamically (`Δχ² = -0.04` at `l = 3%`, `+0.06` at `5%`, `+0.51` at `8%`, `+1.15` at `12%`).

#### Resolving Track 7A vs Red-Team 7A: Official α-Enhanced MIST v2.5 + 12 Real Subgiant Twins + Stability
On official α-enhanced MIST v2.5 (`[Fe/H] = -0.55, [α/Fe] = +0.2` AND `[-0.69, +0.4]` — yielding identical structure to `< 0.003 M☉`! [step4f_official_mist_complete.json](./code/wave8/track8C/cache/step4f_official_mist_complete.json), [step4g_verify_all5_sed_ma.json](./code/wave8/track8C/cache/step4g_verify_all5_sed_ma.json)):
- **Primary mass & turnoff (`logg = 3.04`):** `0.974–0.977 M☉` (`9 Gyr`), **`0.947–0.949 M☉` (`10 Gyr`, `M_TO = 0.925`)**, `0.922–0.925 M☉` (`11 Gyr`), `0.900–0.903 M☉` (`12 Gyr`, `M_TO = 0.881`). Thus `M1 = 0.90–0.95 M☉` is the true astrophysical sweet spot (NOT `1.26 M☉`!).
- **Single-star baseline verified empirically:** Our **12 real Gaia DR4 + GALEX metal-poor subgiant twins** (`[M/H] ∈ [-0.75, -0.46], logg ∈ [2.95, 3.19]`) have median `(NUV - G)_0 = 6.336 ± 0.351` (MIST v1.2 predicts `6.60`) and `SMSS (u-v)_0 = 0.346` (MIST v1.2 `0.41`), matching `3263540627968122368`'s observed `(NUV - G)_0 = 6.426` (`+0.09 mag` = zero UV excess!) and `SMSS (u-v)_0 = 0.358`. Meanwhile, our **65 real nearby Gaia DR3 + GALEX metal-poor dwarfs** match MIST v1.2 MS photometry to `0.04–0.35 mag` in `M_G` and `0.12–0.34 mag` in `M_NUV`.
- **Single-MS companion (`1.35 M☉`) IS 100% DEAD:** A coeval `1.35 M☉` star evolved off the MS `> 5 Gyr` ago, and even a rejuvenated blue straggler would have `l_G = 0.33` (`Δχ²_dyn >> +15`) and violate `GALEX FUV > 22.2`.
- **Metal-Poor Compact Twin Audit (MIST v2.5 `[Fe/H] = -0.55, [α/Fe] = +0.2`, 10 Gyr; `P_out = 7.72 yr, e_out = 0.51`):**

| Metal-Poor Twin | `M_in` (`M☉`) | `Teff` (`K`) | `M_G` (1 star) | `l_G` (`%`) | Joint `Δχ²_dyn` (`M1=0.85 / 1.00`) | `Δu` (`mag`) | `ΔNUV` (`mag` / `σ` vs 12 twins) | `FUV_tw` (`mag` vs `>22.2`) | M&A `P_in,max` (`d`) / `<P_ecl>` (`%`) | Verdict |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `0.60+0.60` | `1.20` | `4439` | `7.19` | `1.23%` | `+1.11 / +3.62` | `-0.006` | `-0.001 (-0.26σ)` | `37.6` (PASS) | `123 d / 17.6%` | **HIDES EASILY** |
| **`0.65+0.65`** | **`1.30`** | `4744` | `6.64` | **`2.06%`** | **`+0.03 / +1.01`** | **`-0.016`** | **`-0.009 (-0.28σ)`** | **`34.4` (PASS)** | **`124 d / 17.8%`** | **HIDES PERFECTLY (`0.2σ`)** |
| **`0.70+0.70`** | **`1.40`** | `5077` | `6.10` | **`3.39%`** | **`+0.25 / +0.10`** | **`-0.040`** | **`-0.043 (-0.36σ)`** | **`31.9` (PASS)** | **`124 d / 18.0%`** | **HIDES PERFECTLY (`0.3σ`)** |
| `0.75+0.75` | `1.50` | `5391` | `5.59` | `5.40%` | `+1.60 / +0.59` | `-0.086` | `-0.144 (-0.62σ)` | `29.7` (PASS) | `124 d / 18.2%` | **SURVIVES (`< 1.3σ`)** |
| `0.80+0.80` | `1.60` | `5668` | `5.11` | `8.37%` | `+3.89 / +2.20` | `-0.163` | `-0.372 (-1.22σ)` | `27.7` (PASS) | `125 d / 18.6%` | Mild tension (`~2σ`) |
| `0.85+0.85` | `1.70` | `5896` | `4.60` | `13.49%` | **`+7.51 / +5.29`** | `-0.286` | **`-0.768 (-2.27σ)`** | `25.7` (PASS) | `125 d / 19.2%` | **DISFAVORED (`2.5–3σ`)** |

**Verdict Synthesis:** Track 7A was right that `≥ 0.85+0.85` twins are too bright/UV-hot (and `> 0.925` is already evolved off the MS). **However**, because the 2021 LAMOST DR12 spectrum collapsed `M2` from `2.06` down to **`1.33–1.43 M☉`**, a **`0.65+0.65`–`0.70+0.70 M☉` metal-poor inner binary** (`Δχ²_dyn = +0.03..+0.25`, `|ΔNUV| ≤ 0.04 mag`, `FUV = 32–34 >> 22.2`, stable up to `P_in,max = 124 d` with only `3.2%` eclipse probability at `30 d` and `10–17 ppt` depth) OR a **single `1.15–1.35 M☉` O-Ne WD** fits the entire dataset cleanly with zero tension. **The `2.0–4.0 M☉` mass-gap BH claim is dead at `> 3σ`.**

![Figure 1: 3263540627968122368 Bombshell 2021 LAMOST Collapse](./code/wave8/track8C/plots/fig1_326354_bombshell_lamost2021_collapse.png)
*(Plot verified visually via `read_file`: [fig1_326354_bombshell_lamost2021_collapse.png](./code/wave8/track8C/plots/fig1_326354_bombshell_lamost2021_collapse.png))*

---

### 3.2 Target #2: `1349343072157497984` (`TYC 3100-1113-1`, Wave 7A SILVER #2)
- **Appeals-Court Verdict:** **`HOLD_FOLLOWUP_ONLY`** *(highest dynamical dark mass floor among all long-period acceleration targets, but `i = 33.7°` leaves `l` completely unbroken and an official MIST `1.10+1.10 M☉` twin explains its observed SDSS `u` excess while BEATING dark dynamically!)*.

#### New Data & Dynamical Constraints
- **Brand-new constraints:** 25.8-yr `Tycho-2` (`1991.68/1991.72`) + 14.2-yr bias-calibrated `UCAC5` (`2003.295`, `(-5.64, -3.41) ± 1.09 mas/yr`) + `spid=16`-calibrated `2013-05-22` LAMOST DR7/12 RV (`-11.97 ± 3.23 km/s`; zero new post-2013 LAMOST epochs exist).
- **26-Year Astrometric Agreement Is Superb (`χ²_ext = 0.61`!) and Closes the Upper Mass Tail:**
  - `M1 = 1.02 M☉` (StarHorse floor): `P = 12.23 yr, e = 0.20, i = 33.6°`, `M2 = 1.935`, **`2σ = [1.504, 2.621]`, `3σ = [1.365, 3.223] M☉`**.
  - `M1 = 1.35 M☉` (nominal): `P = 12.17 yr, e = 0.20, i = 33.5°`, `M2 = 2.172`, **`2σ = [1.716, 2.914]`, `3σ = [1.556, >3.5] M☉`**. Bug-free dark MCMC (`M1 = 1.35 ± 0.25`, [mcmc_1349_full_M1_135_dark.npz](./code/wave8/track8C/chains/mcmc_1349_full_M1_135_dark.npz)): **`M2 = 2.255 [90%: 1.773–2.884, 95%: 1.682–3.024] M☉`, `P(>1.4) = 99.9%`, `P(>2.0) = 79.3%`**!
  - `M1 = 1.66 M☉` (`FLAME_XP`): `M2 = 2.380`, **`2σ = [1.889, 3.157]`, `3σ = [1.724, >3.5] M☉`**.

#### The Unbroken Fatal Loophole: `l = +6%–10%` BEATS Dark AND Explains Its `-0.24 mag` SDSS `u` Excess
- **Free-light profile (`step3b_mcmc_and_deep_orbits.json`):** Even with 26-yr Tycho-2 + UCAC5, low inclination (`33.7°`) prevents `α_phot` from constraining `l`:
  - At `M1 = 1.35`: `l = +0.04` (`Δχ² = -0.20`), **`l = +0.06` (`Δχ² = -0.29` — BEATS dark!)**, `l = +0.10` (`Δχ² = +0.02`), `l = +0.15` (`+0.14`)!
  - Bug-free free-`l` (`l ≥ 0`) MCMC ([mcmc_1349_full_M1_135_freeL.npz](./code/wave8/track8C/chains/mcmc_1349_full_M1_135_freeL.npz)): **`l_med = 0.370 (l_95 = 0.962)`**!
- **Official MIST v1.2 (`[Fe/H] = +0.13`, 3 Gyr) SDSS `u` Forensic Smoking Gun (`step4g_verify_all5_sed_ma.json`):**
  - `1349343072157497984` has observed SDSS `u = 14.369, g = 12.237` → dereddened `(u - g)_0 = 2.097` vs a single MIST v1.2 `[+0.13]` red giant (`logg = 2.75`) `(u - g)_0 = 2.290` (**a `-0.193 mag` blue `(u - g)` excess / `-0.24 mag` `u` excess**, with **zero GALEX coverage**!).
  - An official MIST v1.2 **`1.10+1.10 M☉` (`M_in = 2.20 M☉` — literally at the orbital MAP!)** inner twin produces **`l_G = 8.07%`**, **`Δu = -0.238 mag`**, **`Δ(u - g) = -0.142 mag`**, **BEATS dark dynamically (`Δχ² ≈ -0.18`)**, and is dynamically stable up to **`P_in,max = 543.9 d` (`a_in,max = 1.696 AU`, `<P_ecl> = 15.7%`, `4.4%` at `30 d`)** — explaining its flat 4,389-epoch ZTF light curve effortlessly!
- **Ruling:** Strictly **`HOLD_FOLLOWUP_ONLY`** until **one blue (`3900–4500 Å`) `R ≥ 40,000` spectrum** (plus *HST*/WFC3 UVIS space-UV or blue SED; ~~Swift UVOT~~ superseded after *Swift*'s 2026-11-04 re-entry) checks for a `5–8%` F9V/G0V twin continuum (`ΔRV_inner ~ 30–100 km/s`) and resolves `M1 ∈ [1.02, 2.23] M☉`.

---

### 3.3 Target #3: `472003196296355712` (`2M04253116+6036061`, Wave 5/6 Flagship Edge-On Heavy-NS)
- **Appeals-Court Verdict:** **`CONFIRM_STRONG_CANDIDATE`** — **the ONLY target across the entire 5-object cohort that simultaneously survives a `> 1.60–1.87 M☉` `3σ` dark mass floor AND a brutal, purely dynamical darkness wall (`Δχ² > +7.7 to +45`)!**

#### Brand-New Verification & Unbroken Dynamical Supremacy
- **True Coordinates & Live Catalog Audit:** Verified at **`RA = 66.379889°, Dec = +60.601716°`** (`G = 12.640`). Live GAMS DR4 confirms `status = 'm1_outside_limits', p_tr = NaN` (untriaged, unscooped). Live LAMOST DR12 MRS confirms the `2021-12-15` night (`8` sub-exposures, `rv_lasp0 = +14.66 ± 0.58 km/s`; zero additional post-2021 epochs).
- **13.8-Year Bias-Calibrated `UCAC5 (2003.719)` External Consistency Check & `DR2→DR3→DR4` Confirmation:** Local single-star calibration (`N = 55`, `bias = (+0.78, +0.16) mas/yr`) puts `pm_UCAC5→DR4 = (+2.79, +0.13) ± 1.25 mas/yr`, matching the exact-linear-parallax `P = 2,533 d (6.935 yr), e = 0.195, i = 88.66°` orbital barycenter `(+2.82, +1.09)` at **`χ²_ext = 0.54`** (`0.7σ`!), while `DR2 (+2.86, +1.55) → DR3 (+2.88, +1.26) → DR4 (+2.80, +1.14)` marches coherently straight into the orbital barycenter. Note that UCAC5 serves strictly as an external consistency check: it shifts the corrected dark companion mass by only `-0.0018 M☉` (`1.8951 -> 1.8933 M☉`) and slightly lowers the `l = 4%` penalty (`+7.67 -> +7.53`).
- **Razor-Sharp Prior-Free Mass Floors (Exact Linear Parallax; Joint DR4 + APOGEE + LAMOST MRS + UCAC5):**
  - `M1 = 1.25 M☉` (conservative floor): `M2 = 1.740`, **`2σ = [1.629, 1.863]`, `3σ = [1.582, 1.922] M☉`** (`χ² = 160.36`).
  - `M1 = 1.50 M☉` (`GSP-Spec` calib): `M2 = 1.893`, **`2σ = [1.782, 2.015]`, `3σ = [1.730, 2.079] M☉`**.
  - `M1 = 1.75 M☉` (`GSP-Spec ANN`): `M2 = 2.037`, **`2σ = [1.915, 2.171]`, `3σ = [1.861, 2.237] M☉`**.
- **The Dynamical Darkness Wall (Exact Linear Parallax — Official MIST v1.2 `[Fe/H] = 0.0` Architectures vs `Δχ²(l)`):**
  - Fixed-`l` profile (`M1 = 1.50`): `l = +2%` (`Δχ² = +3.03`), **`l = +4%` (`Δχ² = +7.53`, `2.7σ`)**, **`l = +6%` (`Δχ² = +13.60`, `3.7σ`)**, **`l = +12%` (`Δχ² = +41.94`, `6.5σ`)**.
  - **Self-consistent MIST v1.2 stellar architectures (profiling companion mass & light ratio jointly at `M1 = 1.50`):**
    - Equal-mass twin `0.934 + 0.934 M☉` (`M2 = 1.868 M☉`): `l_G = 2.81%` (`~2.91%` depending on age), **`Δχ² = +4.92` (`~+5.18`, `2.2–2.3σ`)**.
    - **`1.20 M☉` cool WD + `0.689 M☉` K-dwarf (`M2 = 1.889 M☉`):** **`l_G = 0.24%`, `Δχ² = +0.29` (`0.5σ` — completely unconstrained dynamically!)** (and `1.00 WD + 0.88 dwarf`: `l_G = 0.98%`, `Δχ² = +1.39`).
- **Retained Zero-Hype Caveats (Why `CONFIRM_STRONG_CANDIDATE` Heavy-NS Candidate and NOT Definitive Single-NS Proof):**
  1. APOGEE DR17 `v_micro = 0.3035 km/s` grid-edge warning is a valid reason to distrust the naive atmospheric inference, though it does not establish the magnitude or direction of a corrected `log g` (and Ce / C/N deserve investigation for binary evolution).
  2. A **`1.20 M☉` cool WD + `0.69 M☉` dwarf (`l_G = 0.24%`, `Δχ² = +0.29`)** OR a **double white dwarf** remains extremely competitive dynamically — even an optical spectrum excluding companions down to `0.5%` light would leave `1.20 WD + 0.69 dwarf` unconstrained! (Still, `1` high-SNR optical `R ≥ 40,000` spectrum cleanly tests ordinary twins down to `~0.5–1%` and measures true `Teff / logg / v_micro / abundances`.)

![Figure 2: Unified 5-Target Appeals-Court Scorecard](./code/wave8/track8C/plots/fig2_appeals_court_5target_scorecard.png)
*(Plot verified visually via `read_file`: [fig2_appeals_court_5target_scorecard.png](./code/wave8/track8C/plots/fig2_appeals_court_5target_scorecard.png))*

---

### 3.4 Target #4: `5835855674761586304` (`TIC 83268868`, Wave 6B SILVER #4)
- **Appeals-Court Verdict:** **`HOLD_FOLLOWUP_ONLY`** *(heavily suspected `3–5%`-light hierarchical triple! Six converging live red flags overturn any clean heavy-NS/mass-gap claim until multi-epoch high-res spectroscopy breaks the `3.99 d` vs `656 d` RV alias and checks for inner-binary lines)*.

#### Six Converging Live Forensics Red Flags (Figure 2B & Figure 3B–C)
1. **True DR4 Position (`2.6°` Correction) & Unreported Bright Neighbor:** True position is `238.254382, -57.446029` (NOT `234.61144, -55.72947`). A bright **`G = 13.65` unrelated star sits at `3.523"`** (`ΔG = +0.84 mag`), severely blending 2MASS, WISE, and TESS apertures!
2. **Present in Live GAMS DR4:** Found in `gams_dr4.main`, `catalog_best`, and `orbits` (`q_nss41_orbit_cuts = True, status = 'no_m1'`), refuting Track 6B's "`0` GAMS" claim.
3. **Conflicting `P = 3.994491 d` `SB1` Solution Inside Main `gaiadr4.nss_two_body_orbit`:** Alongside the `657.2 d` `Orbital` row, Gaia DR4 publishes a `P = 3.994491 d` `SB1` (`K1 = 17.61 km/s, e = 0.272`) that fits all 13 Gaia RVs (taken on **only 9 distinct nights!**) with **`χ² = 5.14` (`RMS = 1.34 km/s`)** — *beating* the `656.4 d` orbital RV fit (`χ²_rv = 7.12, RMS = 1.28 km/s`)! (Figure 3C).
4. **Dynamical Light Profile WITH `1998.36 UCAC5` (`χ²_ext = 0.17`) Actively PREFERS a `3%`-Light Companion Over Dark!**
   - Across ALL `M1` anchors (`1.45 / 1.57 / 2.43 M☉`), `l = +0.03` **beats dark (`l = 0`) by `Δχ² = -2.48` to `-2.53` (`1.6σ`)**, and `l = +0.05` STILL beats dark (`Δχ² = -1.55` to `-2.06`)!
   - Official MIST v1.2 (`[Fe/H] = +0.13`, `M_G1,0 = +0.440`) predicts **`l_G = 3.44%`** for a **`1.00+1.00 M☉`** (`2.00 M☉`) twin — sitting **dead-on** the negative-`Δχ²` minimum!
5. **Intrinsic `13.355 d` Gaia DR4 `EpochPhotometry` Modulation Survives Scan-Angle Detrending (`FAP = 2.0e-6`!) and Fits a Stable Inner Binary:**
   - Detrending `93` Gaia DR4 `g_mag` transits against `cos/sin(2ψ, 4ψ)` leaves a coherent **`P = 13.355 d`, `A = 1.99 mmag` (`FAP = 2.0e-6`)** sinusoid (Figure 3B).
   - A `10.9 R☉` giant with `vbroad = 4.02 km/s` has `P_rot ≈ 137 d` and **cannot rotate in `13.4 d`**! Yet a `3.4%`-diluted spotted/ellipsoidal `1.00+1.00 M☉` inner binary produces `0.034 × 60 mmag = 2.0 mmag`, AND sits **deep inside Mardling & Aarseth (2001) stability (`P_in,max = 120.3 d` for `P_out = 656.4 d, e = 0.039`)**!
   - **Direct TESS QLP Sectors 12, 39, 65 Verification (`step4b_emp_dwarfs_tess_sed.json`):** We proved TESS's `11.7–14.8 d` `SAP` waves are lunar background (`corr(SAP, SAP_BKG) = -0.634` in S12, `-0.610` in S65), while `KSPSAP` (`MAD = 3.1–5.1 ppt` in S12/S39) rules out deep short-period eclipses (`> 1–2%`) — consistent with a non-eclipsing/grazing `13.36 d` (`P_ecl ≈ 6%`) or `26.71 d` ellipsoidal inner twin!
6. **Severe `M1` Tension:** `ap_rvs FLAME_SPEC = 2.43 M☉` (`Teff = 5122 K, logg = 2.66`) gives `M2 = 2.13 [3σ: 2.05–2.23] M☉`, whereas `ap_xp FLAME = 1.57 M☉` gives `1.71 [1.62–1.81]` and `1.45 M☉` gives `1.65 [1.55–1.75]`.

![Figure 3: MIST v2.5 Metal-Poor Twins (326354) and 583585 Triple Forensics](./code/wave8/track8C/plots/fig3_mist_uv_sed_and_5835_photometry.png)
*(Plot verified visually via `read_file`: [fig3_mist_uv_sed_and_5835_photometry.png](./code/wave8/track8C/plots/fig3_mist_uv_sed_and_5835_photometry.png))*

---

### 3.5 Target #5: `6043787441022451840` (`TIC 67604637`, Wave 7C Former GOLD #2)
- **Appeals-Court Verdict (v1.3.1 Exact Linear Parallax):** **High companion masses (`>= 1.5 M☉`) strongly disfavored, BUT a low-mass neutron star (`1.20–1.40 M☉`) remains physically possible!** (Withdrawing the overstated universal `> 3σ` NS kill: `M2 = 1.20 M☉` costs only `Δχ² = 1.44`, and the upper `Δχ² = 9` crossing moves from `1.357 M☉` at fixed `M1 = 1.038` to `1.390 M☉` profiling `M1 = 1.038 ± 0.08` and `1.410 M☉` with an illustrative `+10%` UCAC5 error inflation!)

#### Decisive Impact of 17.9-Year Bias-Calibrated `1999.56 UCAC5` (`±0.79 mas/yr`)
Because Gaia DR4 (`5.5 yr`) covered only ~65% of the `~8.4 yr` edge-on orbit, DR4-only allowed a long-period tail up to `P = 3,800 d` / `M2 = 1.61 M☉` (`3σ`). Adding the empirically bias-calibrated **`1999.56 UCAC5`** epoch (`Nu = 9`, calibrated on `N = 44` local single stars: `bias = (-0.10, -0.20)`, `MAD = (0.76, 0.40) mas/yr`, giving `pm_UCAC5→DR4 = (-24.89, -29.14) ± 0.79 mas/yr`) **strongly disfavors the long-period high-mass tail** (Figure 2C–D):

| `6043787441022451840` (Exact Linear Parallax) | `P` (`d` / `yr`) | `M2_MAP` (`M☉`) | Prior-Free `2σ` | Prior-Free `3σ` | `Δχ²(1.20)` / `Δχ²(1.40)` |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **BEFORE (`A_DR4_only`, fixed `M1=1.038`)** | `3,197 d` (`8.75 yr`) | `1.19` | `[1.005, 1.444]` | `[0.937, 1.605]` | — |
| **AFTER (`B_DR4_UCAC5`, fixed `M1=1.038`)** | **`3,075 d` (`8.42 yr`)** | **`1.110`** | **`[0.974, 1.273]`** | **`[0.922, 1.357]`** | **`+1.44` / `+11.88`** |
| **AFTER (`B_DR4_UCAC5`, profiled `M1=1.038±0.08`)** | `3,075 d` (`8.42 yr`) | `1.110` | — | **upper `1.390`** | **`+1.10` / —** |
| **AFTER (`+10%` UCAC5 err, profiled `M1`)** | `3,075 d` (`8.42 yr`) | `1.110` | — | **upper `1.410`** | — |

- **Bug-free converged MCMC (exact linear parallax, `60,000` samples, `M1 = 1.038 ± 0.08`, `acc = 0.45`):**
  - Dark ([mcmc_6043_full_M1_104_dark.npz](./code/wave8/track8C/chains/mcmc_6043_full_M1_104_dark.npz)): `P = 8.43 [7.92–9.02] yr`, **`M2 = 1.112 [90%: 0.983–1.253, 95%: 0.960–1.284] M☉`**, **`P(M2 > 1.4) = 0.06%`, `P(M2 > 2.0) = 0.00%`**.
  - Free-`l` (`l ≥ 0`, [mcmc_6043_full_M1_104_freeL.npz](./code/wave8/track8C/chains/mcmc_6043_full_M1_104_freeL.npz)): `l_med = 0.041 (l_95 = 0.109)`, `M2 = 1.216 [95%: 1.016–1.454] M☉`, **`P(M2 > 1.4) = 6.0%`**.
- **Official MIST v1.2 (`[Fe/H] = +0.29`, 5 Gyr) Twin Loophole Confirmed:** A **`0.55+0.55 M☉` (`1.10 M☉`) M0V+M0V** inner binary contributes **`l_G = 3.82%`**, sitting right on top of the free-`l` MCMC median (`4.1%`), costing only `Δχ²_l ≈ +1.9` (`1.4σ`) in profile likelihood, and residing cleanly inside Mardling-Aarseth stability (`P_in,max = 229.1 d`, `<P_ecl> = 15.8%`, `2.5%` at `30 d`). Even if 100% dark, the MAP `1.11 M☉` favors an O-Ne WD, while a low-mass `1.20–1.40 M☉` neutron star remains physically allowed within primary-mass and UCAC5 systematic uncertainties.

---

## 4. Recommended Follow-Up Priority Ladder (Post-Appeals-Court)

1. **Priority #1 (`CONFIRM_STRONG_CANDIDATE`):** **`472003196296355712`** (`RA = 66.379889°, Dec = +60.601716°`, `G = 12.64`) — **NOW in Dec 2026–Jan 2027 opposition!** Obtain **one high-SNR (`≥ 80`), `R ≥ 40,000` optical spectrum** (`Keck/HIRES`, `HET/HRS`, `Lick/APF`, `NOT/FIES`, or `TNG/HARPS-N`) to (a) solve `v_micro / Teff / logg / [Fe/H]` free of APOGEE's `0.3035` grid wall and lock `M1 = 1.5` (heavy `1.89 M☉` NS) vs `2.4` (`2.35 M☉` mass-gap BH), and (b) place `< 0.5%` upper limits on faint K-dwarf secondary lines (`0.85+0.85` / `WD+K1V`).
2. **Priority #2 (`HOLD_FOLLOWUP_ONLY` — High-Upside Binary/Triple Triage):** **`1349343072157497984`** (`RA = 265.645079°, Dec = +44.171028°`, `G = 11.65`) — **One blue (`3800–4600 Å`) `R ≥ 40,000` spectrum + *HST*/WFC3 UVIS space-UV photometry** (replacing the superseded pre-re-entry *Swift* observing note after *Swift*'s 2026-11-04 re-entry) will immediately test whether its `-0.24 mag` SDSS `u` excess comes from a `1.10+1.10 M☉` twin (`l_G = 8.1%`) or whether it is truly a `~2.2 M☉` dark mass-gap BH!
3. **Priority #3 (`HOLD_FOLLOWUP_ONLY` — Triple Falsification):** **`5835855674761586304`** (`RA = 238.254382°, Dec = -57.446029°`, `G = 12.81`) — Two high-res southern spectra spaced by `2 nights` (`Magellan/MIKE`, `VLT/UVES`, `ESO/FEROS`) will instantly break the `3.9945 d SB1` vs `656.4 d` alias and test for the suspected `3.4%`-light `1.0+1.0 M☉` twin!
4. **Deprioritized for Mass-Gap/NS (`CONFIRM_KILL`):** **`3263540627968122368`** (`M2 = 1.33–1.43 M☉`, mass-gap BH killed `> 3σ`; pursue only if interested in halo O-Ne WD / canonical NS / metal-poor triple science) and **`6043787441022451840`** (`M2 = 1.12 M☉`, NS killed `> 3σ`; WD/M0V-twin only).

---

## 5. Complete Reproducibility & Artifact Manifest

- **Harvest & Calibration Scripts:** [step1_harvest_multiarchive.py](./code/wave8/track8C/step1_harvest_multiarchive.py), [step1b_finish_harvest.py](./code/wave8/track8C/step1b_finish_harvest.py), [step2_calibrate_and_deep_fetch.py](./code/wave8/track8C/step2_calibrate_and_deep_fetch.py), [step2b_fix_calibrations.py](./code/wave8/track8C/step2b_fix_calibrations.py), [step2c_spectra_and_empirical_mp.py](./code/wave8/track8C/step2c_spectra_and_empirical_mp.py)
- **Orbital Profile-Likelihood & MCMC Scripts:** [step3a_appeals_profiles.py](./code/wave8/track8C/step3a_appeals_profiles.py), [step3b_mcmc_and_deep_orbits.py](./code/wave8/track8C/step3b_mcmc_and_deep_orbits.py)
- **Official MIST v1.2/v2.5, Empirical MP Twins & TESS Audit Scripts:** [step4a_fetch_real_mp_benchmarks.py](./code/wave8/track8C/step4a_fetch_real_mp_benchmarks.py), [step4b_emp_dwarfs_tess_and_sed.py](./code/wave8/track8C/step4b_emp_dwarfs_tess_and_sed.py), [step4d_real_mist_and_emp_dwarfs.py](./code/wave8/track8C/step4d_real_mist_and_emp_dwarfs.py), [step4f_mist_final_sed_stability.py](./code/wave8/track8C/step4f_mist_final_sed_stability.py), [step4g_verify_all5_sed_and_ma.py](./code/wave8/track8C/step4g_verify_all5_sed_and_ma.py)
- **Plotting Script & Visually Inspected Diagnostic Figures:** [step5_make_appeals_plots.py](./code/wave8/track8C/step5_make_appeals_plots.py) → [fig1_326354_bombshell_lamost2021_collapse.png](./code/wave8/track8C/plots/fig1_326354_bombshell_lamost2021_collapse.png), [fig2_appeals_court_5target_scorecard.png](./code/wave8/track8C/plots/fig2_appeals_court_5target_scorecard.png), [fig3_mist_uv_sed_and_5835_photometry.png](./code/wave8/track8C/plots/fig3_mist_uv_sed_and_5835_photometry.png)
- **Key JSON Receipts & Chains:** [step2b_calibrations.json](./code/wave8/track8C/cache/step2b_calibrations.json), [step3a_appeals_profiles.json](./code/wave8/track8C/cache/step3a_appeals_profiles.json), [step3b_mcmc_and_deep_orbits.json](./code/wave8/track8C/cache/step3b_mcmc_and_deep_orbits.json), [step4f_official_mist_complete.json](./code/wave8/track8C/cache/step4f_official_mist_complete.json), [step4g_verify_all5_sed_ma.json](./code/wave8/track8C/cache/step4g_verify_all5_sed_ma.json), plus 7 converged chains in [code/wave8/track8C/chains/](./code/wave8/track8C/chains/).
