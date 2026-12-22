# Actionable 2027–2028 Spectroscopic & Photometric Follow-Up Plan — Wave 9A

**Prepared:** 2026 December 22  
**Dual Red-Team & Final Sign-Off Status:** Fully aligned with Codex 6.3 Max + AGY Red-Team B sign-off audits (`peer_review/codex63_stage2_final_signoff.md`, `peer_review/final_stage2_signoff_agy.md`)  
**Facility Scope:** Public/open-access international northern and southern observatories (Canary Islands, mainland Spain, Hawaiʻi, Arizona, Chile, South Africa, Australia).

---

## Executive Priority Ranking

| Priority | Target | Gaia DR4 `source_id` (`int64`) | Hemisphere / Window | Science Objective | Recommended Effort |
|---:|---|---|---|---|---|
| **Priority 1 (Primary Science)** | **`G1970`** (`TIC 136103496`, Cygnus) | `1970157234485553024` | **North (`Dec +43.73°`), May–Nov 2027** (+ May & Aug 2028) | Lock primary mass `M_1` (`0.94` NS vs `1.5–2.5 M☉` mass-gap BH); test compact equal-mass F-dwarf inner twins (`2×1.33–1.35 M☉` at `M_1 = 1.42–1.51`; `2×1.14 M☉` on the `0.94 M☉` branch) at `390–430 nm` via broadened-template injection; monitor `Hα` & BOTH `2028 May 17` conjunction AND `2028 May 27–28` historical-dip repeat! | `1–2 × 30–45 min` high-res spectra (`2027`) + `1` periastron spectrum (`Aug 2028`) + small-telescope `g/B/V` photometry (`May 2028`) |
| **Priority 2 (Optional Control)** | **`G5865`** (`TIC 449775150`, Centaurus) | `5865217647344332928` | **South (`Dec -63.20°`), Apr–May 2027** (`T_p = 2027-06-10`) | Low-cost spectroscopic verification of a **likely hot composite** (deprioritized for BH follow-up pending spectroscopy): test `>40 km/s` RV split (`+10.2..+11.3` vs `-29.5..-30.2 km/s`) & inspect `380–450 nm` (`>= 447.1 nm`) for Balmer + `He I 4026/4471 Å` lines | `1 × 15 min` opportunistic blue+optical snapshot (`>= 447.1 nm` coverage) |
| **Deprioritized / Unresolved (Pending Spec.)** | `HIP 54499`, `HIP 50576` | `5340327877368469632`, `5258699275099407232` | South | `HIP 54499`: true `10.74 yr` period survives strongly with mild DR4-ZP luminous preference (`Δχ² ≈ -6.4`, unresolved without spectroscopy); `HIP 50576`: weak light constraints leave conventional luminous companions viable | `0 hr` BH priority (2027 RV flat `<= 0.2 km/s`) |
| **Killed** | `HIP 84142`, `HIP 74305` | `5980638644387991680`, `5886622703508749440` | South | Low-mass `M_2 = 1.1–1.5 M☉` (`HIP 84142`); known IUE `G5/6Ib + B4–B6.5V` composite (`HIP 74305`) | `0 hr` |
| **Opportunistic Filler** | `HIP 6690` (`HD 8728`, `V = 6.72`) | `2477338411938928896` | Equatorial (`Dec -8.50°`), Aug–Dec 2027 | Single `1-min` high-res RV epoch to close the remaining high-`e` `2.2–3.0 M☉` corner left after LAMOST `spId=1` ZP calibration | `1 min` filler |

---

## Priority 1 — Northern Primary Target: `Gaia DR4 1970157234485553024` (`G1970`)

### 1.1 Target Coordinates, Photometry & Environment
- **Identifiers:** `Gaia DR4 1970157234485553024` | `TIC 136103496` | `2MASS J21084402+4343563` | `AllWISE J210844.02+434356.2`
- **Coordinates (ICRS, J2017.5):** `RA = 317.183415°` (`21h 08m 44.02s`), `Dec = +43.732254°` (`+43° 43' 56.1"`); Galactic `(l, b) = (86.25°, -2.72°)` (Cygnus)
- **Proper Motion & Distance:** `μ_α* = -2.842 mas/yr`, `μ_δ = -4.967 mas/yr`; `ϖ_corr = 0.279–0.288 mas` (`d = 3.47–3.58 kpc`)
- **Brightness & Colors:** `G = 11.800`, `BP = 13.287`, `RP = 10.582`, `G_RVS = 10.01`; APASS `V = 12.976 ± 0.068`, `B = 14.847 ± 0.132` (`B - V = 1.871`); 2MASS `J = 8.606`, `H = 7.678`, `Ks = 7.342` (`Qflg = AAA`); AllWISE `W1 = 7.066`, `W4 = 7.132` (`W1 - W4 = -0.066`).
- **Field Crowding:** Clean for slit/fiber spectroscopy — nearest Gaia neighbor is `5.72"` away (`1970157230180101760`, `G ~ 15.8`).
- **Orbital Parameters (Independent DR4-ZP `-55.11 μas` Joint AL+RV Fit):** `P = 971.64 d` (`2.6602 yr`; Step 5 fit `971.61 d`, `i = 91.41°`), `e = 0.3718`, **`ω_1 = 339.29°`**, `i = 91.53°`, `Ω = 4.03°`, `K_1 = 24.03 km/s` (`24.13 km/s` at ZP `-25 μas`), `γ = -61.08 km/s`, `f(M) = 1.12–1.13 M☉`, `T_p = J2010 + 2915.63 d` (next periastron **`2028 August 16`**).

### 1.2 Exact 2027–2028 Ephemeris & Key Observing Windows
- **Midnight Transit:** **August 7** (prime northern visibility **May through November** at airmass `1.01–1.25`).
- **2027 Quadrature Minimum RV Window (May–Nov 2027):** Primary RV reaches its deepest negative extremum (**`-75.85 to -76.74 km/s`**, peaking at **`-76.74 km/s` on 2027 August 15** at projected separation `r_proj ≈ 875 R☉`), maximizing velocity separation (`|v_comp - v_1| ≈ 24–27 km/s`) between the red giant and any compact F-dwarf inner binary!
- **2028 Photometric Conjunction & Historical-Dip Windows (Observe BOTH with Timing Margins!):**
  - **2028 May 17 (`2028.374`, `RV = -52.60 to -52.73 km/s`, `r_proj = 13.55–13.75 R☉`):** Exact predicted inferior/superior conjunction (`u = 270°`, minimal sky-projected separation `<< R_1`, dead-center transit/occultation test!).
  - **2028 May 27–28 (`2028.40`, `RV = -49.96 km/s`, `r_proj = 56.4–61.5 R☉ ≈ 57.9 R☉`):** Exact orbital-phase repeat of the historical Gaia DR4 `J2010 + 1863.6 d` deepest `G` dip (**`48.5 mmag`** record / `~47.5 mmag` visit median; `35.7 mmag` in `RP`) where `r_proj ≈ R_1`. Recommend continuous `g/B/V/r` photometric monitoring across **2028 May 10 – June 5** covering BOTH windows with comfortable timing margins!
  - **2028 August 16 (`2028.623`, `RV = -30.25 km/s`, `r_proj = 392 R☉`, `r_3d ≈ 419 R☉`):** Periastron passage (Roche filling `58–85%`), followed by maximum positive RV **`-28.78 km/s` on 2028 September 15** (`r_proj = 428 R☉`, a `+47.96 km/s` swing from Aug 2027!) — prime epoch for wind-accretion `Hα` and phase-locked RV confirmation.

| Date (UTC) | Julian Year | Predicted `RV_1` (`km/s`) | Projected Sep. `r_proj` (`R☉`) | Orbital Phase / Scientific Purpose |
|---|---:|---:|---:|---|
| 2027-05-15 | `2027.375` | `-75.85` | `878` | Start of prime northern season; entering quadrature RV minimum |
| 2027-06-15 | `2027.458` | `-76.38` | `891` | High-SNR blue (`390–430 nm`) + optical spectrum #1 (`M_1` + F-twin search) |
| 2027-07-15 | `2027.542` | `-76.68` | `890` | Near peak velocity separation (`|v_1 - γ| = 15.6 km/s`) |
| **2027-08-15** | **`2027.625`** | **`-76.74`** | **`875`** | **Midnight transit (Aug 7); deepest RV minimum; optimal single-epoch slot** |
| 2027-09-15 | `2027.708` | `-76.51` | `843` | Optional epoch #2 (tests coherent LPV RV drift + inner-twin orbital shift!) |
| 2027-10-15 | `2027.792` | `-75.97` | `798` | Late autumn backup slot |
| 2027-11-15 | `2027.875` | `-75.03` | `734` | End of 2027 season (west evening sky) |
| **2028-05-17** | **`2028.374`** | **`-52.73`** | **`13.55`** | **Predicted conjunction (`u = 270°`): central eclipse/occultation test!** |
| **2028-05-27/28** | **`2028.403`** | **`-49.96`** | **`57.92`** | **Historical-dip phase repeat (`J2010 + 1863.6 d`, `48.5 mmag` G dip; monitor May 10–Jun 5!)** |
| 2028-07-15 | `2028.542` | `-36.57` | `290` | Rapid periastron climb (`+16 km/s` in 2 months) |
| **2028-08-16** | **`2028.623`** | **`-30.25`** | **`392`** | **Periastron passage (`r_3d ≈ 419 R☉`): `Hα` wind-accretion & RV check** |
| **2028-09-15** | **`2028.708`** | **`-28.78`** | **`428`** | **Maximum positive RV (`+47.96 km/s` swing from Aug 2027!)** |

### 1.3 Decisive Spectroscopic Diagnostics Required
1. **Primary-Mass Resolution (`M_1 = 0.94` NS vs `1.5–2.5 M☉` Mass-Gap BH):**
   - Measure high-resolution optical/NIR atmospheric parameters **`T_eff` (`±50 K`), `log g` (`±0.10 dex`), `[Fe/H]`, `[α/Fe]`, `v sin i`**, and **dredge-up `[C/N]` (plus `¹²C/¹³C` if NIR available)**!
   - Why `[C/N]` + `log g` is decisive: For red giants, post-first-dredge-up `[C/N]` cleanly separates low-mass (`~1.0 M☉`, massive NS companion `M_2 = 2.27 M☉`, where coeval MS+MS twins fail `M_1 > 1.26 M☉`) from intermediate-mass (`1.8–2.5 M☉`, lower mass-gap BH `M_2 = 3.08–3.40 M☉`) giants!
2. **Compact Equal-Mass Inner F-Dwarf Twin Test:**
   - At `M_1 = 1.42–1.51 M☉`, equal-mass twins require **`~1.33–1.35 M☉` each** (`F4V`, `l_G ≈ 0.016`); `2 × 1.14 M☉` (`F7V`, `l_G ≈ 0.007`) corresponds to the lower `M_1 = 0.94 M☉` branch (which cannot be coeval without prior mass exchange).
   - Target **`S/N >= 15–25` per resolution element at `395–430 nm`** (`B = 14.85`) and **`S/N >= 50–80` at `500–650 nm`** (`V = 12.98`).
   - Run **spectral disentangling & broadened secondary-template injection/recovery tests** (`T_eff = 6000–6800 K`, `v sin i = 10–150 km/s`, `l_400 = 0.10–0.40`, `l_550 = 0.015–0.035`), testing BOTH continuum veiling of deep K/M-giant metallic lines (`Fe I 4045/4063/4071`, `Ca I 4226`, `G-band 4300`) and broadened Balmer (`Hγ/Hδ`) + metal CCF peaks offset by `~24–27 km/s` (and shifting between two epochs separated by days/weeks if the inner twin has `P_in ~ 2–30 d`!).
3. **Accretion / Wind Interaction Diagnostics:**
   - Inspect **`Hα` (`6562.8 Å`)** and **`Ca II` H&K (`3933.7 / 3968.5 Å`)** cores in 2027 (baseline) and Aug 2028 (periastron, `58–85%` Roche filling) for asymmetric emission wings or orbital-phase-dependent absorption.

### 1.4 Recommended Northern Facilities & Exposure Budgets
| Observatory (Location) | Telescope / Instrument | Latitude | Max Alt / Min Airmass | Wavelength & `R` | Recommended Exposure (`V = 12.98, B = 14.85`) | Best Role |
|---|---|---:|---:|---|---|---|
| **ORM La Palma** (Canary Islands, Spain) | **NOT 2.56 m / FIES** | `+28.76°` | `75.0° / 1.035` | `370–830 nm`, `R = 25k / 46k` (med-res fiber) | `2 × 1800 s` (`60 min` total) | Fast-turnaround Nordic/OPTICON optical+blue spectroscopy (`395–680 nm`, `Hα`, `M_1`, RV) |
| **ORM La Palma** (Canary Islands, Spain) | **TNG 3.58 m / HARPS-N** | `+28.76°` | `75.0° / 1.035` | `383–693 nm`, `R = 115k` | `2 × 1800 s` (`60 min` total) | Ultra-stable RV (`~10 m/s`) + high-`R` metallic-line veiling & `T_eff/log g/[Fe/H]` |
| **Maunakea** (Hawaiʻi, USA) | **Keck I 10 m / HIRES** | `+19.82°` | `66.1° / 1.094` | `310–1000 nm`, `R = 45k–67k` | `1 × 900–1200 s` (`15–20 min`) | **Gold-standard `380–430 nm` blue-continuum & broadened F-twin injection test** (`S/N > 40` at `400 nm`!) |
| **Maunakea** (Hawaiʻi, USA) | **CFHT 3.6 m / ESPaDOnS** | `+19.82°` | `66.1° / 1.094` | `370–1050 nm`, `R = 68k` | `2 × 1500 s` (`50 min`) | Full blue-to-CaT simultaneous coverage (`370–1050 nm`, including `CN` bands!) |
| **CAHA Calar Alto** (Almería, Spain) | **3.5 m / CARMENES** | `+37.22°` | `83.5° / 1.006` | `520–1710 nm`, `R = 80k–95k` | `1 × 1200 s` (`20 min`) | Overhead (`X = 1.006`) optical+NIR `T_eff/log g/[C/N]` + `Hα` + RV (`J = 8.61`!) |
| **Mt. Graham** (Arizona, USA) | **LBT 2×8.4 m / PEPSI** | `+32.70°` | `79.0° / 1.019` | `383–907 nm`, `R = 50k` | `1 × 900 s` (`15 min`) | High-throughput `383–480 nm` blue + `Hα` + CaT simultaneous |

---

## Priority 2 — Optional 15-Minute Southern Verification Control: `Gaia DR4 5865217647344332928` (`G5865`)

**Framing Note:** `G5865` is classified as a **likely hot composite, deprioritized for BH follow-up pending spectroscopy** (exceeding all `15/15` positive-control matched single K-giants in `405–430 nm` [`1.635×`] and `14/15` in `430–460 nm` [`1.253×`], backed by SkyMapper `u - v = +0.100 mag` blue excess, `-6.79σ` empirical `B - V`, and official DR4 ZP `-61.57 μas` astrometry favoring `l_G = 0.0851` by `Δχ² = -14.82` at `M_1 = 5.83 M☉`). Do **not** allocate primary BH-discovery time to it; however, because Gaia DR4 `nss_masses` listed `m_2 = 7.52 ± 0.29 M☉, fluxratio = 0.002 ± 0.040`, a **single 15-minute opportunistic southern snapshot in April–May 2027** cleanly settles BOTH the orbital period branch and the origin of its violet/blue excess!

### 2.1 Target Metadata & 2027 Periastron Test
- **Identifiers:** `Gaia DR4 5865217647344332928` | `TIC 449775150` | `2MASS J13243310-6312126` | `SMSS J132433.11-631212.7`
- **Coordinates (ICRS, J2017.5):** `RA = 201.137884°` (`13h 24m 33.09s`), `Dec = -63.203510°` (`-63° 12' 12.6"`), Centaurus; `G = 12.04, V = 13.08, B = 14.96, Ks = 7.57`. Midnight transit: **April 11**.
- **Periastron Passage:** **`2027 June 10` (`2027.438`)**.
- **Two Instantaneous Tests in One 15-Minute Blue+Optical Spectrum (`380–455 nm` / `>= 447.1 nm`, Apr–May 2027):**
  1. **RV Period-Branch Check (`> 40 km/s` split):** Joint `P ≈ 1938 d` orbit predicts **`RV = +10.24 km/s` (Apr 15)** and **`+11.32 km/s` (May 15)** (`+9.07` Jun 15), cleanly separated by **`> 40 km/s`** from Gaia's `P = 2232 d` astrometric NSS alias (`-30.2 to -29.5 km/s`).
  2. **Direct `380–450 nm` (`>= 447.1 nm`) Hot-Companion Confirmation:** Look directly for broad Balmer (`Hγ 4340`, `Hδ 4102`, `Hε 3970`, `H8 3889`) and **`He I` (`4026, 4471 Å`)** absorption (extending the blue wavelength requirement through **`>= 447.1 nm`** specifically for `He I 4471 Å`!) plus continuum veiling of K-giant `Ca II H&K` and `Fe I 4045/4063 Å`. *(Methodological guardrail: a single 15-min snapshot can confirm a hot companion, whereas setting any upper limit against a rapidly rotating B star or unbound contaminant requires explicit broadened secondary-template injection tests across `v sin i = 50–300 km/s`!)*

### 2.2 Recommended Southern Facilities (Apr–May 2027)
| Observatory (Location) | Telescope / Instrument | Latitude | Max Alt / Min Airmass | Wavelength & `R` | Exposure | Notes |
|---|---|---:|---:|---|---|---|
| **Las Campanas** (Chile) | **Magellan Clay 6.5 m / MIKE** | `-29.01°` | `55.8° / 1.209` | `335–940 nm` (dual blue+red), `R = 28k–40k` | `1 × 900 s` (`15 min`) | **Best blue-arm sensitivity (`350–455 nm`)** covering Balmer + `He I 4026/4471 Å`! |
| **ESO La Silla** (Chile) | **MPG/ESO 2.2 m / FEROS** | `-29.26°` | `56.1° / 1.205` | `350–920 nm`, `R = 48k` | `1 × 1200 s` (`20 min`) | Wide single-shot blue+red coverage (`>= 447.1 nm`) + immediate `>40 km/s` RV check |
| **SAAO Sutherland** (South Africa) | **SALT 10 m / HRS** | `-32.38°` | `59.2° / 1.164` | `370–890 nm`, `R = 14k–65k` | `1 × 900 s` (`15 min`) | Queue-scheduled; covers `370–455 nm`; `Dec = -63.2°` squarely inside SALT annulus |
| **Siding Spring** (Australia) | **AAT 3.9 m / HERMES** | `-31.28°` | `58.1° / 1.178` | `471–789 nm`, `R = 28k` | `1 × 900 s` (`15 min`) | RV-branch check only (lacks `380–450 nm` Balmer/`He I 4471` coverage) |

---

## Deprioritized & Negative-Priority Notes
- **`HIP 54499` (`HD 96968`, `5340327877368469632`):** The longer `P ≈ 10.74 yr` single-orbit period survives strongly (crushing Gaia's `5.23 yr` NSS alias by `Δχ² = +6,310`), with a mild astrometric luminous preference (`Δχ² ≈ -6.4` at `l_G = 0.12`, DR4 ZP `-56.28 μas` using exact individual-epoch HGCA coordinates) and MK `A2–A8II` vs `GSP-Spec 6657 K` tension. Unresolved without spectroscopy, but deprioritized for 2027 BH RV time because 2027 RV is nearly flat (`+8.71 → +8.64 km/s`, `ΔRV = -0.07 km/s` over 6 months).
- **`HIP 50576` (`HD 89756`, `5258699275099407232`):** The orbital data place weak constraints on companion light. A conventional luminous companion remains viable, so `HIP 50576` is deprioritized as a compact-remnant candidate (`2027` RV varies by only `-0.21 km/s`).
- **`HIP 84142` (`5980638644387991680`) & `HIP 74305` (`5886622703508749440`):** Killed (`M_2 = 1.1–1.5 M☉` low-mass; known IUE `G5/6Ib + B4–B6.5V` composite).
- **`HIP 6690` (`HD 8728`, `2477338411938928896`, `V = 6.72`):** Not a BH priority (ordinary `M_2 = 1.4 M☉` allowed at `Δχ² = 0.00` after LAMOST `spId=1` plate-ZP correction to `+14.45 ± 5.50 km/s`), though any `1-min` opportunistic bright-star RV epoch (`Dec = -8.50°`, Aug–Dec 2027) trivially closes the remaining high-`e` `2.2–3.0 M☉` corner.
