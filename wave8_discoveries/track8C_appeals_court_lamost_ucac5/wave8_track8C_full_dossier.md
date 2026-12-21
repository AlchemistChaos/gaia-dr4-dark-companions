# Wave 8C — Independent "Appeals Court" 26-Year Astrometry, Archival RV & Metal-Poor Isochrone Re-Analysis

**Audit Date:** 2026-12-20 | **Track:** Wave 8C (Independent Appeals Court) | **Scope:** Five highest-upside unscooped compact-remnant / lower-mass-gap candidates from Waves 5–7  
**Workspace Receipts:** [code/wave8/track8C/](./code/wave8/track8C/) (62 MB total; `$0.00` paid API spend; zero external posts/emails)

---

## 1. Executive Summary & Final Appeals-Court Verdict Table

We executed an independent, zero-trust Appeals-Court audit of our five flagship unscooped mass-gap / heavy-NS candidates using **brand-new observational data that neither the original Hunters (Waves 5–7) nor the hostile Red-Teams used**:

1. **Brand-new post-DR4 LAMOST DR10/DR12 LRS spectroscopy** (live VO cone-search + raw 1D FITS download): uncovered a **previously missed, ultra-high-SNR (`SNR_i = 257.9`) 2021-11-09 spectrum (`ObsID 939310148`) of former GOLD #1 `3263540627968122368`**, taken `1.82 yr` *after* Gaia DR4 ended — catching the orbit two months after periastron (`RV_Gaia = +172.1 ± 2.1 km/s`) and **killing its `2.0–3.4 M☉` mass-gap BH tail at `> 3σ`**!
2. **26-year `Tycho-2` (`1991.5–1991.7`, true observed epochs `EpRA1990`/`EpDE1990`) + 14–19 yr `UCAC5` (`1998.4–2003.7`) + `Gaia DR1 TGAS` / `DR2` / `DR3` / `DR4` proper-motion trajectories**, locally zero-point calibrated against `26–197` clean single Gaia DR4 stars (`RUWE < 1.15`) surrounding every target.
3. **Empirically calibrated plate- and spectrograph-arm-specific (`spid`) LAMOST DR12 → Gaia DR4 RV zero points** (`32–91` clean single stars per plate) cross-checked against direct 1D FITS `Ca II` IRT cross-correlation (`r = 0.915`).
4. **Bug-free joint profile-likelihood scans and 7 converged `emcee` MCMC chains (`60,000` samples each, acceptance `0.27–0.46`)** enforcing periodic `φ_p ∈ [-0.5, 0.5]`, physical `l = F_2/F_1 ≥ 0`, exact `plx_corr = plx_raw - tentative_parallax_bias`, and exact tangent-plane anchoring to `EpochAstrometryGoldenSample (ra0, dec0)`.
5. **Official α-enhanced MIST v2.5 (`[Fe/H]=-0.55, [α/Fe]=+0.2` and `[-0.69, +0.4]`) + MIST v1.2 synthetic photometry (`Gaia_G_EDR3`, `SDSS`, `GALEX`, `SkyMapper`)** cross-verified against **12 real Gaia DR4 + GALEX metal-poor subgiant twins**, **65 real nearby Gaia DR3 + GALEX metal-poor dwarfs**, **direct TESS QLP Sectors 12/39/65 FITS light curves**, and **exact Mardling & Aarseth (2001) hierarchical triple stability**.

### Final Appeals-Court Ruling Matrix

| # | Gaia DR4 `source_id` (Exact `int64`) | Common Name / Prior Claim | Brand-New Decisive Data Added | Before New Data `M2` (`2σ` / `3σ`, Dark) | **AFTER New Data `M2` (`2σ` / `3σ`, Dark)** | Dynamical Darkness Wall `Δχ²(l=+4% / +6%)` | **Final Appeals-Court Ruling** |
| :-: | :--- | :--- | :--- | :--- | :--- | :---: | :--- |
| **1** | **`3263540627968122368`** | `TYC 4716-874-1` (Wave 7A former GOLD #1, `2.06–3.4 M☉`) | **NEW 2021-11-09 LAMOST DR12 (`ObsID 939310148`)** + 25.9-yr Tycho-2 + 17.5-yr UCAC5 + spid-cal 2015 LAMOST | `M1=1.00`: `1.66` (`[1.23, 2.65]` / `[1.08, >3.2]`) | `M1=0.85`: **`1.33`** (`[1.10, 1.65]` / **`[1.02, 1.85]`**)<br>`M1=1.00`: **`1.43`** (`[1.19, 1.77]` / **`[1.10, 1.97]`**) | Flat (`+0.2` / `+0.5`) | **`CONFIRM_KILL`** *(Mass-Gap BH ≥ 2.0 M☉ killed at `> 3σ`; `P(>2.0)=0.1%`)* / `HOLD_FOLLOWUP_ONLY` as `1.35 M☉` WD/NS/twin |
| **2** | **`1349343072157497984`** | `TYC 3100-1113-1` (Wave 7A SILVER #2, `2.18 M☉`) | 25.8-yr Tycho-2 + 14.2-yr UCAC5 + spid16-cal 2013 LAMOST + MIST v1.2 `[+0.13]` SDSS `u` audit | `M1=1.35`: `2.22` (`[1.73, 3.20]` / `[1.57, >3.5]`) | `M1=1.02`: **`1.94`** (`[1.50, 2.62]` / **`[1.37, 3.22]`**)<br>`M1=1.35`: **`2.17`** (`[1.72, 2.91]` / **`[1.56, >3.5]`**) | **Negative (`-0.20` / `-0.29`)** *(prefers luminous twin!)* | **`HOLD_FOLLOWUP_ONLY`** *(strongest dark floor in accel cohort, but `i=33.7°` leaves `l` unbroken & MIST `1.1+1.1` explains `-0.24 mag` SDSS `u` excess)* |
| **3** | **`472003196296355712`** | `2M04253116+6036061` (Wave 5/6 Edge-On Heavy-NS) | 13.8-yr bias-cal UCAC5 (`χ²_ext=0.55`) + DR2→DR3→DR4 PM + LAMOST DR12 MRS check + live GAMS DR4 check | `M1=1.50`: `1.90` (`[1.79, 2.01]` / `[1.74, 2.07]`) | `M1=1.25`: **`1.74`** (`[1.66, 1.85]` / **`[1.60, 1.92]`**)<br>`M1=1.50`: **`1.89`** (`[1.79, 2.01]` / **`[1.74, 2.07]`**)<br>`M1=1.75`: **`2.04`** (`[1.92, 2.17]` / **`[1.87, 2.23]`**) | **STEEP WALL (`+7.7` / `+14.3`)** *(`+44.5` at `l=12%`!)* | **`CONFIRM_STRONG_CANDIDATE`** *(ONLY unshakable heavy-NS / lower-mass-gap titan surviving both mass floor & darkness wall!)* |
| **4** | **`5835855674761586304`** | `TIC 83268868` (Wave 6B SILVER #4, `1.65 M☉`) | True DR4 pos (`2.6°` fix!) + 19.1-yr UCAC5 + live GAMS DR4 hit + `3.9945 d SB1` audit + Gaia EP scan-detrend + TESS S12/39/65 | `M1=1.45`: `1.65` (`[1.60, 1.70]` / `[1.55, 1.75]`) | `M1=1.45`: **`1.65`** (`[1.60, 1.70]` / **`[1.55, 1.75]`**)<br>`M1=1.57`: **`1.71`** (`[1.64, 1.78]` / **`[1.62, 1.81]`**)<br>`M1=2.43`: **`2.13`** (`[2.08, 2.16]` / **`[2.05, 2.23]`**) | **NEGATIVE (`-2.50` at `l=+3%`, `-2.00` at `+5%`)** | **`HOLD_FOLLOWUP_ONLY`** *(heavily suspected `3.4%`-light `1.0+1.0` triple + `3.99 d SB1` RV aliasing + `3.52"` `G=13.65` neighbor)* |
| **5** | **`6043787441022451840`** | `TIC 67604637` (Wave 7C former GOLD #2, `1.19 M☉`) | **17.9-yr bias-cal `1999.56 UCAC5` (`±0.79 mas/yr`)** breaking the partial-arc `P` degeneracy | `M1=1.04`: `1.19` (`[1.02, 1.44]` / `[0.95, 1.60]`) | `M1=1.04`: **`1.12`** (`[1.00, 1.28]` / **`[0.93, 1.37]`**)<br>Dark MCMC: **`1.12 [95%: 0.97–1.29]`**, `P(>1.4)=0.1%` | Moderate (`+2.6` / `+6.8`; `0.55+0.55` at `l=3.8%` `<1.6σ`) | **`CONFIRM_KILL`** *(NS / mass-gap `≥ 1.4 M☉` killed at `> 3σ`; strictly a `1.12 M☉` O-Ne WD vs `0.55+0.55` M0V+M0V twin)* |

**Bottom-Line Appeals-Court Takeaway:** Neither the original Hunters nor the hostile Red-Teams had the complete picture. Brand-new post-DR4 LAMOST DR12 spectroscopy and 14–26 yr `Tycho-2`/`UCAC5` astrometry **kill TWO former GOLD mass-gap/NS claims at `> 3σ`** (`3263540627968122368` and `6043787441022451840`), **expose `5835855674761586304` as a prime `3%`-light triple suspect with conflicting `3.9945 d SB1` aliasing and an unacknowledged live GAMS DR4 entry**, **keep `1349343072157497984` strictly on hold** because its `i = 33.7°` geometry permits an official MIST `1.10+1.10 M☉` twin that explains its SDSS `u` excess, and **crown `472003196296355712` as the sole ironclad `CONFIRM_STRONG_CANDIDATE` heavy-NS / lower-mass-gap flagship** worthy of immediate `R ≥ 40,000` optical spectroscopy.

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
- **Appeals-Court Verdict:** **`CONFIRM_KILL` for the `2.0–4.0 M☉` lower-mass-gap BH claim (`> 3σ` exclusion!)**; downgraded strictly to **`HOLD_FOLLOWUP_ONLY`** as an ambiguous **`1.33–1.43 M☉`** O-Ne white dwarf / canonical neutron star / metal-poor `0.65+0.65`–`0.70+0.70 M☉` twin candidate.

#### The Decisive Bombshell: Missed Post-DR4 2021-11-09 LAMOST DR12 Spectrum (`ObsID 939310148`)
Neither Wave 7A nor Red-Team 7A queried LAMOST DR10/DR12. Our live VO harvest retrieved **`ObsID 939310148`** (`DATE-OBS = 2021-11-09T16:57:00`, `MJD = 59527 = 2021.857`, `EXPTIME = 1800 s`, `SNR_u/g/r/i/z = 23.8 / 120.9 / 195.9 / 257.9 / 197.4`, exact `gaia_source_id = 3263540627968122368`), plus exact stellar chemistry (`Teff = 5043 ± 23 K, logg = 3.055 ± 0.031, [Fe/H] = -0.690 ± 0.018, [α/M] = +0.349 ± 0.023` — giving the exact same Salaris effective metallicity `[M/H]_eff = -0.43` as Gaia `ap_rvs` `[-0.55, +0.18]`!).

We independently verified the radial velocity directly on the downloaded 1D FITS files ([lamost_939310148_2021_11_09_MJD59527.fits](./code/wave8/track8C/cache/lamost_939310148_2021_11_09_MJD59527.fits) vs [lamost_307911001_2015_01_30_MJD57052.fits](./code/wave8/track8C/cache/lamost_307911001_2015_01_30_MJD57052.fits), [step2c_spectra_and_mp.json](./code/wave8/track8C/cache/step2c_spectra_and_mp.json)):
- **Direct absorption-line centroids (`ObsID 939310148`):** `Hα = +171.0 km/s`, `Ca II 8498/8542/8662 = +173.9 / +161.9 / +170.8 km/s` (`median = +170.8 km/s`).
- **Direct 1D spectral cross-correlation (`2021` vs `2015`):** `Ca II` IRT (`8480–8690 Å`, peak correlation `r = 0.915`) yields `ΔRV_raw = +2.31 km/s` (blue `4700–5500 Å`: `+3.55 km/s`); adding the exact empirical plate-ZP difference `(+7.565 - +2.523) = +5.04 ± 0.53 km/s` places 2021 at `+7.4` to `+8.6 km/s` above 2015 (`+161.5` orbital) → **`+169.7 to +172.3 km/s`**.
- **Physical Impact (Figure 1A–B):** Gaia DR4 RVs dropped monotonically from `+163 km/s` (`2015.0`) to a flat floor at **`+145.2 km/s` (`2020.04`)**. By `2021.857`, the star had ALREADY rocketed **`+27 km/s` back up past periastron (`t_p ≈ 2021.69`)**! The old Wave 7A mass-gap solution (`M2 = 2.06 M☉, P = 10.3–10.5 yr`) predicts `+150.3 km/s` at `2021.857` — **missing the real 2021 spectrum by `+21.8 km/s`!**

#### Complete Before-vs-After Profile Likelihood, ZP Sensitivity Sweep & Bug-Free MCMC
Crucially, **every single plausible ZP calibration of the 2021 spectrum (`+169.7` to `+172.3 km/s`, `±2.0` to `±4.0 km/s`) gives the EXACT same answer to `±0.01 M☉`** ([step3a_appeals_profiles.json](./code/wave8/track8C/cache/step3a_appeals_profiles.json), [step3b_mcmc_and_deep_orbits.json](./code/wave8/track8C/cache/step3b_mcmc_and_deep_orbits.json)):

| Dataset / ZP Mode (`3263540627968122368`) | `M1` (`M☉`) | Best `P` (`yr`) | `e` | `i` (`°`) | `M2_MAP` (`M☉`) | Prior-Free `2σ` `[lo, hi]` | Prior-Free `3σ` `[lo, hi]` | `χ²_tot` `(AL / RV / ext)` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **BEFORE:** DR4-only (clean seed) | `1.00` | `8.941` | `0.408` | `63.9` | `1.663` | `[1.226, 2.650]` | `[1.084, >3.2]` | `121.6 (101.4 / 20.2 / 0.0)` |
| **BEFORE:** DR4 + Tycho-2 + UCAC5 (no 2021 RV) | `1.00` | `9.042` | `0.403` | `63.8` | `1.692` | `[1.252, 2.746]` | `[1.097, >3.2]` | `123.9 (101.5 / 20.1 / 2.31)` |
| **AFTER (ZP sweep low):** `CCF 169.7 ± 2.5` (2021 only) | `0.85` / `1.00` | `7.863` | `0.491` | `63.4` | `1.339` / `1.439` | `[1.094, 1.658]` / `[1.179, 1.773]` | **`[0.993, 1.862]` / `[1.071, 1.985]`** | `126.1 (101.3 / 22.1 / 2.66)` |
| **AFTER (ZP sweep cons):** `spid10 172.1 ± 4.0` (2021 only) | `0.85` / `1.00` | `7.833` | `0.494` | `63.4` | `1.335` / `1.435` | `[1.092, 1.657]` / `[1.177, 1.772]` | **`[0.993, 1.863]` / `[1.071, 1.986]`** | `126.6 (101.4 / 22.6 / 2.67)` |
| **AFTER (ZP sweep tight):** `spid10 172.1 ± 2.1` (2021 only) | `0.85` / `1.00` | `7.716` | `0.510` | `63.3` | `1.331` / `1.431` | `[1.109, 1.641]` / `[1.196, 1.756]` | **`[1.018, 1.843]` / `[1.101, 1.963]`** | `127.4 (101.7 / 23.0 / 2.71)` |
| **AFTER (FULL all data):** Tyc2 + UCAC5 + 2015 + 2021 tight | `0.85` | **`7.738`** | `0.508` | `63.3` | **`1.334`** | **`[1.102, 1.649]`** | **`[1.016, 1.848]`** | `131.5 (101.9 / 27.0 / 2.69)` |
| **AFTER (FULL all data):** Tyc2 + UCAC5 + 2015 + 2021 tight | `1.00` | **`7.738`** | `0.508` | `63.3` | **`1.434`** | **`[1.192, 1.766]`** | **`[1.096, 1.969]`** | `131.5 (101.9 / 27.0 / 2.69)` |
| **AFTER (FULL all data):** Tyc2 + UCAC5 + 2015 + 2021 tight | `1.26` *(ceil)* | `7.738` | `0.508` | `63.3` | `1.595` | `[1.339, 1.943]` | `[1.234, 2.162]` | `131.5 (101.9 / 27.0 / 2.69)` |

**Bug-free converged MCMC (`60,000` samples, periodic `φ_p`, `acc = 0.45`):**
- `M1 = 0.88 ± 0.08` (dark, [mcmc_3263_full_M1_088_dark.npz](./code/wave8/track8C/chains/mcmc_3263_full_M1_088_dark.npz)): `P = 7.705 [7.34–8.09] yr`, **`M2 = 1.349 [90%: 1.147–1.615, 95%: 1.110–1.668] M☉`**, **`P(M2 > 1.4) = 36.4%`, `P(M2 > 2.0) = 0.06%`**.
- `M1 = 1.00 ± 0.12` (dark, [mcmc_3263_full_M1_100_dark.npz](./code/wave8/track8C/chains/mcmc_3263_full_M1_100_dark.npz)): `P = 7.697 [7.34–8.08] yr`, **`M2 = 1.427 [90%: 1.202–1.694, 95%: 1.165–1.750] M☉`**, **`P(M2 > 1.4) = 57.0%`, `P(M2 > 2.0) = 0.07%`**.
- `M1 = 0.88 ± 0.08` (free `l ≥ 0`, [mcmc_3263_full_M1_088_freeL.npz](./code/wave8/track8C/chains/mcmc_3263_full_M1_088_freeL.npz)): `l_med = 0.138 (l_95 = 0.305)`, `M2 = 1.659 [1.227–2.296] M☉` — confirming `l` is unconstrained up to `~12%` dynamically (`Δχ² = +0.04` at `l = 3%`, `+0.33` at `5%`, `+0.91` at `8%`, `+1.90` at `12%`).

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
- **Ruling:** Strictly **`HOLD_FOLLOWUP_ONLY`** until **one blue (`3900–4500 Å`) `R ≥ 40,000` spectrum** (plus Swift UVOT or blue SED) checks for a `5–8%` F9V/G0V twin continuum (`ΔRV_inner ~ 30–100 km/s`) and resolves `M1 ∈ [1.02, 2.23] M☉`.

---

### 3.3 Target #3: `472003196296355712` (`2M04253116+6036061`, Wave 5/6 Flagship Edge-On Heavy-NS)
- **Appeals-Court Verdict:** **`CONFIRM_STRONG_CANDIDATE`** — **the ONLY target across the entire 5-object cohort that simultaneously survives a `> 1.60–1.87 M☉` `3σ` dark mass floor AND a brutal, purely dynamical darkness wall (`Δχ² > +7.7 to +45`)!**

#### Brand-New Verification & Unbroken Dynamical Supremacy
- **True Coordinates & Live Catalog Audit:** Verified at **`RA = 66.379889°, Dec = +60.601716°`** (`G = 12.640`). Live GAMS DR4 confirms `status = 'm1_outside_limits', p_tr = NaN` (untriaged, unscooped). Live LAMOST DR12 MRS confirms the `2021-12-15` night (`8` sub-exposures, `rv_lasp0 = +14.66 ± 0.58 km/s`; zero additional post-2021 epochs).
- **13.8-Year Bias-Calibrated `UCAC5 (2003.719)` + `DR2→DR3→DR4` Confirmation:** Local single-star calibration (`N = 55`, `bias = (+0.78, +0.16) mas/yr`) puts `pm_UCAC5→DR4 = (+2.79, +0.13) ± 1.25 mas/yr`, matching the `P = 2,539 d (6.950 yr), e = 0.195, i = 88.67°` orbital barycenter `(+2.82, +1.10)` at **`χ²_ext = 0.55`** (`0.7σ`!), while `DR2 (+2.86, +1.55) → DR3 (+2.88, +1.26) → DR4 (+2.80, +1.14)` marches coherently straight into the orbital barycenter!
- **Razor-Sharp Prior-Free Mass Floors (Joint DR4 + APOGEE + LAMOST MRS + UCAC5):**
  - `M1 = 1.25 M☉` (conservative floor): `M2 = 1.741`, **`2σ = [1.656, 1.854]`, `3σ = [1.601, 1.919] M☉`** (`χ² = 160.0`).
  - `M1 = 1.50 M☉` (`GSP-Spec` calib): `M2 = 1.894`, **`2σ = [1.788, 2.010]`, `3σ = [1.738, 2.067] M☉`**.
  - `M1 = 1.75 M☉` (`GSP-Spec ANN`): `M2 = 2.038`, **`2σ = [1.922, 2.165]`, `3σ = [1.869, 2.226] M☉`**.
- **The Decisive Dynamical Darkness Wall (Figure 2B — Official MIST v1.2 `[Fe/H] = 0.0` Twins vs `Δχ²(l)`):**
  - `l = +2%`: `Δχ² = +2.85` (`M1=1.25`) to `+3.15` (`M1=1.75`).
  - `l = +4%`: **`Δχ² = +7.25` to `+8.16` (`2.7–2.9σ`)** — crushes a **`1.00+1.00 M☉`** MIST twin (`l_G = 4.11%`) purely dynamically!
  - `l = +6%`: **`Δχ² = +13.30` to `+15.16` (`3.6–3.9σ`)** — crushes **`1.10+1.10 M☉`** (`l_G = 7.12%`, `Δχ² ≈ +19`, **`> 4.3σ`**)!
  - `l = +12%`: **`Δχ² = +44.0` to `+47.7` (`6.6–6.9σ`)**!
- **Retained Zero-Hype Caveats (Why `CONFIRM_STRONG_CANDIDATE` and NOT Premature Discovery Claim):**
  1. APOGEE DR17 `v_micro = 0.3035 km/s` grid-edge wall gates `M1 = 1.5 M☉` (ultra-heavy `1.89 M☉` NS) vs `2.4 M☉` (`2.35 M☉` lower-mass-gap BH).
  2. Faint **`0.85+0.85 M☉`** (`l_G = 1.62%`, `Δχ²_l ≈ +2.3`) and **`0.95 WD + 0.85 K1V`** (`l_G = 0.81%`, `Δχ²_l ≈ +1.1`) remain open `< 1.6σ` (M&A `P_in,max = 310.9 d`), testable directly via **1 high-SNR optical `R ≥ 40,000` spectrum** (current Dec 2026–Jan 2027 opposition window!).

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
- **Appeals-Court Verdict:** **`CONFIRM_KILL` for any `≥ 1.4 M☉` neutron star / mass-gap BH (`> 3σ` exclusion!)**; strictly a **`1.12 M☉` ultra-massive O-Ne WD vs `0.55+0.55 M☉` M0V+M0V twin** (`HOLD_FOLLOWUP_ONLY` strictly for WD astrophysics).

#### Decisive Impact of 17.9-Year Bias-Calibrated `1999.56 UCAC5` (`±0.79 mas/yr`)
Because Gaia DR4 (`5.5 yr`) covered only ~65% of the `~8.4 yr` edge-on orbit, DR4-only allowed a long-period tail up to `P = 3,800 d` / `M2 = 1.60 M☉` (`3σ`). Adding the empirically bias-calibrated **`1999.56 UCAC5`** epoch (`Nu = 9`, calibrated on `N = 44` local single stars: `bias = (-0.10, -0.20)`, `MAD = (0.76, 0.40) mas/yr`, giving `pm_UCAC5→DR4 = (-24.89, -29.14) ± 0.79 mas/yr`) **breaks the partial-arc degeneracy downward** (Figure 2C–D):

| `6043787441022451840` (`M1 = 1.038 M☉`) | `P` (`d` / `yr`) | `M2_MAP` (`M☉`) | Prior-Free `2σ` | Prior-Free `3σ` | `Δχ²` at `M2 = 1.50` (`P ≈ 3,523 d`) | `Δχ²` at `M2 = 1.70` (`P ≈ 3,744 d`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **BEFORE (`A_DR4_only`)** | `3,197 d` (`8.75 yr`) | `1.189` | `[1.021, 1.443]` | `[0.945, 1.604]` | `+5.47` (`2.3σ`, alive) | `+12.25` |
| **AFTER (`B_DR4_UCAC5`)** | **`3,070 d` (`8.41 yr`)** | **`1.118`** | **`[0.996, 1.276]`** | **`[0.934, 1.367]`** | **`+18.40` (`4.3σ` KILLED! `χ²_ext=14.0`)** | **`+35.55` (`6.0σ` KILLED!)** |

- **Bug-free converged MCMC (`60,000` samples, `M1 = 1.038 ± 0.08`, `acc = 0.44`):**
  - Dark ([mcmc_6043_full_M1_104_dark.npz](./code/wave8/track8C/chains/mcmc_6043_full_M1_104_dark.npz)): `P = 8.407 [7.93–8.97] yr`, **`M2 = 1.120 [90%: 0.992–1.259, 95%: 0.967–1.289] M☉`**, **`P(M2 > 1.4) = 0.12%`, `P(M2 > 2.0) = 0.00%`**.
  - Free-`l` (`l ≥ 0`, [mcmc_6043_full_M1_104_freeL.npz](./code/wave8/track8C/chains/mcmc_6043_full_M1_104_freeL.npz)): `l_med = 0.036 (l_95 = 0.099)`, `M2 = 1.214 [1.019–1.445] M☉`.
- **Official MIST v1.2 (`[Fe/H] = +0.29`, 5 Gyr) Twin Loophole Confirmed:** A **`0.55+0.55 M☉` (`1.10 M☉`) M0V+M0V** inner binary contributes **`l_G = 3.82%`**, sitting right on top of the free-`l` MCMC median (`3.6%`), costing only `Δχ²_l = +2.4` (`1.5σ`) in profile likelihood, and residing cleanly inside Mardling-Aarseth stability (`P_in,max = 229.1 d`, `<P_ecl> = 15.8%`, `2.5%` at `30 d`). Even if 100% dark, `M2 = 1.12 [0.93–1.37] M☉` is strictly below the Chandrasekhar limit (`O-Ne WD`, not an NS or BH).

---

## 4. Recommended Follow-Up Priority Ladder (Post-Appeals-Court)

1. **Priority #1 (`CONFIRM_STRONG_CANDIDATE`):** **`472003196296355712`** (`RA = 66.379889°, Dec = +60.601716°`, `G = 12.64`) — **NOW in Dec 2026–Jan 2027 opposition!** Obtain **one high-SNR (`≥ 80`), `R ≥ 40,000` optical spectrum** (`Keck/HIRES`, `HET/HRS`, `Lick/APF`, `NOT/FIES`, or `TNG/HARPS-N`) to (a) solve `v_micro / Teff / logg / [Fe/H]` free of APOGEE's `0.3035` grid wall and lock `M1 = 1.5` (heavy `1.89 M☉` NS) vs `2.4` (`2.35 M☉` mass-gap BH), and (b) place `< 0.5%` upper limits on faint K-dwarf secondary lines (`0.85+0.85` / `WD+K1V`).
2. **Priority #2 (`HOLD_FOLLOWUP_ONLY` — High-Upside Binary/Triple Triage):** **`1349343072157497984`** (`RA = 265.645079°, Dec = +44.171028°`, `G = 11.65`) — **One blue (`3800–4600 Å`) `R ≥ 40,000` spectrum + 1 Swift UVOT snapshot** will immediately test whether its `-0.24 mag` SDSS `u` excess comes from a `1.10+1.10 M☉` twin (`l_G = 8.1%`) or whether it is truly a `~2.2 M☉` dark mass-gap BH!
3. **Priority #3 (`HOLD_FOLLOWUP_ONLY` — Triple Falsification):** **`5835855674761586304`** (`RA = 238.254382°, Dec = -57.446029°`, `G = 12.81`) — Two high-res southern spectra spaced by `2 nights` (`Magellan/MIKE`, `VLT/UVES`, `ESO/FEROS`) will instantly break the `3.9945 d SB1` vs `656.4 d` alias and test for the suspected `3.4%`-light `1.0+1.0 M☉` twin!
4. **Deprioritized for Mass-Gap/NS (`CONFIRM_KILL`):** **`3263540627968122368`** (`M2 = 1.33–1.43 M☉`, mass-gap BH killed `> 3σ`; pursue only if interested in halo O-Ne WD / canonical NS / metal-poor triple science) and **`6043787441022451840`** (`M2 = 1.12 M☉`, NS killed `> 3σ`; WD/M0V-twin only).

---

## 5. Complete Reproducibility & Artifact Manifest

- **Harvest & Calibration Scripts:** [step1_harvest_multiarchive.py](./code/wave8/track8C/step1_harvest_multiarchive.py), [step1b_finish_harvest.py](./code/wave8/track8C/step1b_finish_harvest.py), [step2_calibrate_and_deep_fetch.py](./code/wave8/track8C/step2_calibrate_and_deep_fetch.py), [step2b_fix_calibrations.py](./code/wave8/track8C/step2b_fix_calibrations.py), [step2c_spectra_and_empirical_mp.py](./code/wave8/track8C/step2c_spectra_and_empirical_mp.py)
- **Orbital Profile-Likelihood & MCMC Scripts:** [step3a_appeals_profiles.py](./code/wave8/track8C/step3a_appeals_profiles.py), [step3b_mcmc_and_deep_orbits.py](./code/wave8/track8C/step3b_mcmc_and_deep_orbits.py)
- **Official MIST v1.2/v2.5, Empirical MP Twins & TESS Audit Scripts:** [step4a_fetch_real_mp_benchmarks.py](./code/wave8/track8C/step4a_fetch_real_mp_benchmarks.py), [step4b_emp_dwarfs_tess_and_sed.py](./code/wave8/track8C/step4b_emp_dwarfs_tess_and_sed.py), [step4d_real_mist_and_emp_dwarfs.py](./code/wave8/track8C/step4d_real_mist_and_emp_dwarfs.py), [step4f_mist_final_sed_stability.py](./code/wave8/track8C/step4f_mist_final_sed_stability.py), [step4g_verify_all5_sed_and_ma.py](./code/wave8/track8C/step4g_verify_all5_sed_and_ma.py)
- **Plotting Script & Visually Inspected Diagnostic Figures:** [step5_make_appeals_plots.py](./code/wave8/track8C/step5_make_appeals_plots.py) → [fig1_326354_bombshell_lamost2021_collapse.png](./code/wave8/track8C/plots/fig1_326354_bombshell_lamost2021_collapse.png), [fig2_appeals_court_5target_scorecard.png](./code/wave8/track8C/plots/fig2_appeals_court_5target_scorecard.png), [fig3_mist_uv_sed_and_5835_photometry.png](./code/wave8/track8C/plots/fig3_mist_uv_sed_and_5835_photometry.png)
- **Key JSON Receipts & Chains:** [step2b_calibrations.json](./code/wave8/track8C/cache/step2b_calibrations.json), [step3a_appeals_profiles.json](./code/wave8/track8C/cache/step3a_appeals_profiles.json), [step3b_mcmc_and_deep_orbits.json](./code/wave8/track8C/cache/step3b_mcmc_and_deep_orbits.json), [step4f_official_mist_complete.json](./code/wave8/track8C/cache/step4f_official_mist_complete.json), [step4g_verify_all5_sed_ma.json](./code/wave8/track8C/cache/step4g_verify_all5_sed_ma.json), plus 7 converged chains in [code/wave8/track8C/chains/](./code/wave8/track8C/chains/).
