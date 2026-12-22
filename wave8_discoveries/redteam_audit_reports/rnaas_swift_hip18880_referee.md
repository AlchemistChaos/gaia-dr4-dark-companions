# Adversarial AAS RNAAS Moderator & NASA *Swift* SOC Referee Report — `HIP 18880` (`HD 25140`)

**Review Date:** 2026-12-21  
**Audit Scope:** 100% Local Zero-Trust Audit (`$0.00` spend, zero external downloads/posts/emails)  
**Documents Audited:**
1. **AAS RNAAS Manuscript & Figure:** [`outputs/publication/rnaas_hip18880/main.tex`](./outputs/publication/rnaas_hip18880/main.tex), [`fig1_hip18880_rnaas.pdf`](./outputs/publication/rnaas_hip18880/fig1_hip18880_rnaas.pdf) ([`_preview_fig1_rnaas.png`](./outputs/publication/rnaas_hip18880/_preview_fig1_rnaas.png)), [`build_rnaas_figure.py`](./outputs/publication/rnaas_hip18880/build_rnaas_figure.py)
2. **NASA *Swift* ToO & Cycle 23 Package:** [`outputs/publication/swift_hip18880/SWIFT_TOO_AND_CYCLE23_PROPOSAL.md`](./outputs/publication/swift_hip18880/SWIFT_TOO_AND_CYCLE23_PROPOSAL.md), [`swift_uvot_safety_and_snr.json`](./outputs/publication/swift_hip18880/swift_uvot_safety_and_snr.json), [`verify_swift_uvot_safety_and_snr.py`](./outputs/publication/swift_hip18880/verify_swift_uvot_safety_and_snr.py)

**Ground-Truth Reference Files Cross-Checked:** [`peer_review/wave8_redteam_8A.md`](./peer_review/wave8_redteam_8A.md), [`research/wave8_track8A_rescue.md`](./research/wave8_track8A_rescue.md), [`code/wave8/redteam_8A/rt4b_independent_orbit_audit.json`](./code/wave8/redteam_8A/rt4b_independent_orbit_audit.json), [`rt4c_coravel_joint_orbit.json`](./code/wave8/redteam_8A/rt4c_coravel_joint_orbit.json), [`rt3b_xp_mist_coupled_audit.json`](./code/wave8/redteam_8A/rt3b_xp_mist_coupled_audit.json), [`rt3d_physically_coupled_2x2.json`](./code/wave8/redteam_8A/rt3d_physically_coupled_2x2.json), [`hip18880_gaia_all_tables.json`](./code/wave8/redteam_8A/hip18880_gaia_all_tables.json), [`matched_giants_2mass.parquet`](./code/wave8/redteam_8A/matched_giants_2mass.parquet), [`rt1_alias_literature_archival.json`](./code/wave8/redteam_8A/rt1_alias_literature_archival.json), and [`outputs/publication/zenodo/WAVE8C_APPEALS_COURT_UPDATE.md`](./outputs/publication/zenodo/WAVE8C_APPEALS_COURT_UPDATE.md).

---

## Executive Verdicts

| Deliverable | Verdict | Summary |
| :--- | :---: | :--- |
| **1. AAS RNAAS Manuscript + Fig. 1** | **`HOLD — MAJOR REVISION`** | Word count, float count, single-author voice, Unicode cleanliness, and core science **PASS**, **but 2 Blockers & 6 Majors must be patched before submission**: (i) erroneous 2MASS `K_s = 4.789` (true official `AAA` 2MASS is **`4.905 ± 0.024`**, shifting `L_bol(K_s)`, MIST `M_1`, Panel d, and the `N=154` locus); (ii) invalid math-mode LaTeX `\mathrm{m\AA}` AND misattribution of Gaia **DR3** `dibew_gspspec` as "DR4"; (iii) `figure*` in single-column `[RNAAS]`; (iv) stale `AL RMS 50.5 μas` (true `rt4b` value: `52.5 μas`) + unstated `M_1` for `M_2 = 5.75 M☉`; (v) CORAVEL `1985–1990` vs `1985–1989` range slip; (vi) `2–3.5×` underestimate of `HIP 18871` `UVM2` rate; (vii) missing Gaia DR3/DR4 & Dotter (2016) citations; (viii) Figure 1 curve collisions & undefined `*` footnote in Panel (c). |
| **2. NASA *Swift* ToO & Cycle 23 Proposal** | **`HOLD — MAJOR REVISION`** | Target `HIP 18880` `UVM2` SNR arithmetic and J2000 coordinates **PASS**, **but 2 Blockers & 4 Majors require fixing before SOC/MOC submission**: (i) `HIP 18871` (`V=7.55, B3V`) `UVM2` rate is underestimated by **`2–3.5×`** (`6.68–7.50 mag`, **`5,500–11,700 ct/s`** nominal; **`31,000 ct/s`** at `E(B-V)=0.05` — still hardware-safe in `UVM2`, but `UVW1`/`UVW2` must be explicitly forbidden and MOC reddening evidence + `PA = 321.6°` roll/offset strategy must be added); (ii) `XRT PC` optical loading is **NOT** "minimal" for a reddened `G8II` (`V=8.14, B-V=1.36, I_C=6.66`) — Grade 0 (`> 0.5–1.0 keV`) filtering is mandatory; (iii) Cycle 23 Target #2 (`472003196296355712`) has wrong `G = 12.1` (true **`G = 12.64, V = 13.17`**) and Targets #2–#4 lack bright-star/SNR audits. |

---

## Part 1: AAS RNAAS Editorial & Compliance Audit

### 1.1 Automated Compliance Scorecard (`main.tex` & `fig1_hip18880_rnaas.pdf`)

| Check | Requirement | Measured Value | Status |
| :--- | :--- | :--- | :---: |
| **Total Word Count** | `<= 1,500` words | `993` raw whitespace / `1,002` TeXcount-style (`1` word/math, `132` inline spans) / **`1,172` stripped words** (incl. title `20`, abstract `132`, keywords `12`, caption `103`, ack `25`, bib `35`) / `1,288` strict upper bound (split all math/alphanumeric tokens) | **PASS** (`~210–330` words headroom) |
| **Abstract Word Count** | `<= 150` words | `113` raw whitespace / `118` TeXcount-style / **`132` stripped words** / `147` upper-bound split tokens | **PASS** |
| **Float Count** | `<= 1` float | `1` figure (`0` tables) | **PASS** |
| **Single-Author Voice** | `0` `"we"/"our"/"us"` | `0` matches across entire body | **PASS** |
| **Line Numbers** | No `linenumbers` | Absent (`\documentclass[RNAAS]{aastex631}`) | **PASS** |
| **Non-ASCII / Unicode** | `0` non-ASCII bytes | `0` bytes `> 127` | **PASS** |
| **UAT Keywords** | Valid `aastex631` UAT | `Stellar mass black holes (1611) --- Astrometric binary stars (79) --- Giant stars (655)` | **PASS** |
| **PDF Figure Fonts & Size** | Vector, Type-42/CID, `<= 7 in` | `7.00 × 5.45 in` (`504 × 392.4 pt`), embedded `CIDFontType2`/`Type0` (`DejaVuSans`, `Oblique`, `Bold`) | **PASS** |
| **LaTeX Math/Text Safety** | Zero invalid macros | **`\mathrm{m\AA}` on L46 fails (`\r` invalid in math mode!)** | **FAIL (Blocker R2)** |
| **`aastex631 [RNAAS]` Float Env** | Single-column `\begin{figure}` | **Uses `\begin{figure*}[t]` on L37** | **FAIL (Major R3)** |
| **Essential Citations** | Gaia, MIST (both papers) | **Missing Gaia DR3/DR4 & Dotter (2016)** | **FAIL (Major R7)** |

---

### 1.2 RNAAS Blockers (Must Fix Before Submission)

#### **[BLOCKER R1] Erroneous 2MASS `K_s = 4.789` (True Official `AAA` 2MASS Is `K_s = 4.905 ± 0.024`) — Cascading Bias in `L_bol`, MIST `M_1`, Panel (d), and `N = 154` Locus**
- **Location:** [`main.tex` L18, L40, L46, L48](./outputs/publication/rnaas_hip18880/main.tex#L46); [`build_rnaas_figure.py` L184–187](./outputs/publication/rnaas_hip18880/build_rnaas_figure.py#L184-L187).
- **Root Cause Found:** `rt3b_xp_spectrum_mist_and_coupled_kill.py` (L387, L422, L502), `rt3c_consistent_coupled_murder_board.py` (L37), and `rt6_make_plots.py` (L148) hardcoded **`K_s = 4.789`** and **`J = 5.448`**, propagating `K_s = 4.789` into `wave8_redteam_8A.md` (L122), `PACKET_06`, and `main.tex`. However, **every official archival source — including the Red-Team's own [`matched_giants_2mass.parquet`](./code/wave8/redteam_8A/matched_giants_2mass.parquet), SIMBAD/Sesame (`2003yCat.2246....0C` in `rt1_alias_literature_archival.json:20`), Kervella et al. (2022) (`hgca_dr4_master.parquet`), `rt3a`, and `step6d` — proves `HIP 18880`'s `AAA`-quality 2MASS magnitudes are:**
  - **`J = 5.571 ± 0.024`**, **`H = 5.058 ± 0.031`**, **`K_s = 4.905 ± 0.024`** (`0.116 mag` fainter than `4.789`!).
- **Exact Quantitative Impact (Independently Recomputed on Official MIST v1.2 & `N = 154` Pure-IR Locus):**
  1. **MIST v1.2 `L_bol(K_s)` & `M_1` (`DM = 10.181`):**
     - `DIB_cool (4750 K, A_V=1.05)`: `L_Ks = 1,823 → 1,638 L☉`, `M_1 = 5.23 → 5.09 M☉` (`L_V = 1,918 L☉ → 5.30 M☉`).
     - `GSPSpec (5000 K, A_V=1.35)`: `L_Ks = 2,200 → 1,977 L☉`, `M_1 = 5.49 → 5.34 M☉` (`L_V = 2,243 L☉ → 5.51 M☉`).
     - `GSPSpec (5033 K, A_V=1.50)`: `L_Ks = 2,276 → 2,046 L☉` (`log10 L = 3.311`), `M_1 = 5.54 → 5.39 M☉`.
     - `GSPSpec (5033 K, A_V=1.79)`: `L_Ks = 2,347 → 2,109 L☉`, **`M_1 = 5.43 M☉`** (exact match to `FLAME_SPEC`!).
     - `DR3_ANN (5273 K, A_V=1.62)`: `L_Ks = 2,696 → 2,423 L☉`, `M_1 = 5.76 → 5.62 M☉`.
     - `StarHorse (5372 K, A_V=1.62)`: `L_Ks = 2,875 → 2,584 L☉` (`M_1 = 5.71 M☉`) — **now agreeing with `L_V = 2,599 L☉` (`5.71 M☉`) to `0.6%`!**
     - **Corrected MIST v1.2 summary:** `K_s`-anchored **`L_bol = 1,977–2,584 L☉`** (`1,638 L☉` cool floor), locking **`M_1 = 5.09–5.71 M☉`** (best fit **`5.3–5.7 M☉`**, extending to `5.98 M☉` in `V`-band at `A_V = 1.80` / DR3 `FLAME_SPEC 5.97 M☉`).
  2. **Coupled `N = 154` Pure-IR `(U-B, B-V)` + Dynamics Murder Board (exact replication of `rt3d` with `±0.15 A_V` slack, fixing `J = 5.571, K_s = 4.905, V - K_s = 3.239`):**
     - Observed `5033 K` locus residual flips from `Δ(U-B) = +0.047, Δ(B-V) = +0.015` to **`-0.061 (-0.77σ), -0.041 (-1.29σ)`**, nearly offset by the `-0.13 mag` lower `A_V(T_1, V-K_s)`:
     - `Single B7V (4.0 M☉)`: `17.1–19.3σ` → **`20.1–22.2σ`** (stronger; Direct XP remains `>= 15σ`).
     - `WD(1.2)+B9V(3.0)`: `7.8–10.1σ` → **`7.8–10.1σ`** (unchanged).
     - `Twin A0V+A0V (4.6 M☉)`: `4.4–6.4σ` → **`4.1–6.2σ`**.
     - **`Twin B9.5V+B9.5V (5.0 M☉)`:** `3.8–5.5σ` → **`3.4–5.3σ`** (`3.43σ` at `M_1=5.10`, `4.11σ` at `5.43`, `5.34σ` at `6.00`).
     - **`Twin B9V+B9V (5.5 M☉)`:** `4.6–5.6σ` → **`4.4–5.5σ`** (`4.44σ` at `5.10`, `4.75σ` at `5.43`, `5.50σ` at `6.00`).
     - **`Triple 3×1.75 M☉` (quadruple):** `1.0–1.9σ` → **`0.3–1.6σ`** (`Δχ² = +0.08, +0.68, +2.70`).
- **Required Patch:** Update `main.tex` L18 (`M_1=5.09\text{--}5.71\,M_\odot` or `5.1\text{--}5.7\,M_\odot`; twins `3.4\text{--}5.3\sigma`, quadruples `0.3\text{--}1.6\sigma`), L46 (`K_s=4.905`, `L_{\rm bol}=1{,}980\text{--}2{,}580\,L_\odot`, `M_1=5.09\text{--}5.71\,M_\odot`, best fit `5.3\text{--}5.7\,M_\odot`), L48 (`3.4\text{--}5.3\sigma`, `0.3\text{--}1.6\sigma`), and Panel (d) in `build_rnaas_figure.py` (plus re-run `rt3b`/`rt3d` with `4.905` so Zenodo receipts match!).

#### **[BLOCKER R2] Invalid Math-Mode `\mathrm{m\AA}` & Wrong Data-Release Attribution ("DR4 DIB 8621 Å")**
- **Location:** [`main.tex` L46](./outputs/publication/rnaas_hip18880/main.tex#L46): `a $17\sigma$ DR4 DIB~8621\,\AA\ measurement ($119\pm7\,\mathrm{m\AA}$)`.
- **Problems:**
  1. **LaTeX Failure:** `\AA` expands to `\r{A}` (text-mode accent). Inside math-mode `\mathrm{m\AA}`, `pdflatex` raises `LaTeX Warning: Command \r invalid in math mode` and drops/corrupts the ring diacritic. (Line 52 correctly used `\text{\AA}`; line 46 did not!)
  2. **Wrong Gaia Release:** In [`hip18880_gaia_all_tables.json` L996–1004](./code/wave8/redteam_8A/hip18880_gaia_all_tables.json#L996-L1004), `dibew_gspspec = 0.119 ± 0.007` (`dibqf = 0`, verified in `Å` via Gaussian area $\sqrt{2\pi}|p_0|p_2 = 0.118\,\text{\AA}$) resides in **`gaiadr3.astrophysical_parameters`**, NOT `gaiadr4.ap_rvs` (which has no `dibew_gspspec` column in that table).
- **Required Patch:** Change to `a $17\sigma$ DR3 DIB~8621\,\AA\ measurement ($119\pm7\,\text{m\AA}$)`.

---

### 1.3 RNAAS Majors (Strongly Required Before Submission)

#### **[MAJOR R3] `\begin{figure*}[t]` Used in Single-Column `[RNAAS]` Class**
- **Location:** [`main.tex` L37 & L42](./outputs/publication/rnaas_hip18880/main.tex#L37-L42).
- **Issue:** `\documentclass[RNAAS]{aastex631}` uses single-column layout. In `aastex631` (`revtex4-1` kernel), `figure*` is reserved for two-column spans and can trigger float-page deferral or AAS production warnings.
- **Patch:** Replace `\begin{figure*}[t]` / `\end{figure*}` with `\begin{figure}[ht!]` / `\end{figure}`.

#### **[MAJOR R4] Stale `AL RMS 50.5 μas` Mixed Into `rt4b` Orbit Fit & Unstated `M_1` for `M_2 = 5.75 M☉`**
- **Location:** [`main.tex` L18 & L33](./outputs/publication/rnaas_hip18880/main.tex#L33).
- **Issues:**
  1. L33 quotes `P=35.82 yr, e=0.781, M_2=5.75 M_sun (chi^2_nu=0.960, AL RMS 50.5 uas, K35 p=0.188, AL FAP=0.931, Tycho-2 chi^2=2.98)`. Every statistic in that sentence comes from [`rt4b_independent_orbit_audit.json` (`exact_4x4_floor40_rv30`, L43–69)](./code/wave8/redteam_8A/rt4b_independent_orbit_audit.json#L43-L69) — where **`al_rms_uas = 52.5 μas`** (and `RV RMS = 0.235 km s^-1`). `50.5 μas` is a leftover from the earlier Wave 8A `step5b` fit (`K35 p = 0.153`).
  2. `M_2 = 5.75 M☉` is the MAP companion mass **specifically at `M_1 = 5.10 M☉`**, whereas at the MIST `M_1 = 5.43–6.00 M☉` range (Section 3 / Panel b), the identical orbital fit yields **`M_2 = 5.92–6.22 M☉`** (`6.09 M☉` at `M_1 = 5.75 M☉`). Quoting `M_2 = 5.75` without stating `M_1 = 5.10` creates an apparent Keplerian-mass contradiction with Section 3.
- **Patch:** Change `AL RMS 50.5 uas` → **`AL RMS 52.5 uas`** and state `M_2=5.75\,M_\odot$ (for $M_1=5.10\,M_\odot$; $5.92\text{--}6.09\,M_\odot$ for $M_1=5.43\text{--}5.75\,M_\odot$)`.

#### **[MAJOR R5] CORAVEL `1985–1990` vs `1985–1989` $\Delta\chi^2$ Mismatch**
- **Location:** [`main.tex` L35](./outputs/publication/rnaas_hip18880/main.tex#L35).
- **Issue:** Text states `matching the Gaia-only P=35.8 yr periastron (1986.28) at \Delta\chi^2 = +0.41 to +1.16 if observed during 1985--1990`. In [`rt4c_coravel_joint_orbit.json`](./code/wave8/redteam_8A/rt4c_coravel_joint_orbit.json#L392-L633) (and `wave8_redteam_8A.md` L85–90), `+0.41 to +1.16` holds for **`1985–1989` (rising branch)** (`falling: +0.85 to +2.66`), whereas **`1990`** gives **`+2.15` (rising)** and **`+8.39` (falling)**.
- **Patch:** Replace `1985--1990` with `1985--1989` (or write `+0.41 to +2.15` for rising across `1985--1990`).

#### **[MAJOR R6] Underestimated `HIP 18871` *Swift* `UVM2` Count Rate**
- **Location:** [`main.tex` L52](./outputs/publication/rnaas_hip18880/main.tex#L52): `~3.5 x 10^3 ct s^-1 << 2 x 10^5 ct s^-1 in UVM2`.
- **Issue:** Under CCM89 (`R_V = 3.1`, `E(B-V) = 0.224`), `HIP 18871` produces **`5.5×10^3`–`1.2×10^4 ct s^-1`** (and `3.1×10^4 ct s^-1` at worst-case `E(B-V) = 0.05`; see Part 2 Blocker S1).
- **Patch:** Replace `\sim3.5\times10^3` with `\sim0.6\text{--}1.2\times10^4` (noting `<= 3.1×10^4 ct s^-1` even for light reddening, safely below `1\text{--}2\times10^5\,\mathrm{ct\,s}^{-1}`).

#### **[MAJOR R7] Missing Essential Citations (Gaia Collaboration DR3/DR4 & Dotter 2016)**
- **Location:** [`main.tex` L25, L46, L57–62](./outputs/publication/rnaas_hip18880/main.tex#L57-L62).
- **Issue:** The bibliography contains only 4 entries (`Baig2026`, `Brandt2021`, `Choi2016`, `deMedeiros1999`) and omits:
  1. **Gaia Collaboration DR3** (Vallenari et al. 2023, `\aap`, 674, A1) and **Gaia Collaboration DR4** (2026 / ESA DR4 release citation) — essential for a paper built on DR4 astrometry/RVS and DR3 XP spectra.
  2. **Dotter (2016, `\apjs`, 222, 8)** — explicitly requested companion citation to Choi et al. (2016) for MIST v1.2.
  3. **Optional high-value survey citations** (space permitting): Skrutskie et al. (2006, `\aj`, 131, 1163; 2MASS), Ricker et al. (2015, JATIS, 1, 014003; TESS), Roming et al. (2005, `\ssr`, 120, 95; *Swift*/UVOT).
- **Word-Budget Check:** Adding 5 concise `\bibitem`s adds `~75` words (`1,172 → ~1,247` stripped words; `1,288 → ~1,365` strict upper bound), remaining comfortably `<= 1,500` words!

#### **[MAJOR R8] Visual Audit of `_preview_fig1_rnaas.png` — Text Collisions, Undefined `*` Footnote, and Stale `K_s` Panel (d)**
Visual inspection of [`_preview_fig1_rnaas.png`](./outputs/publication/rnaas_hip18880/_preview_fig1_rnaas.png) and [`build_rnaas_figure.py`](./outputs/publication/rnaas_hip18880/build_rnaas_figure.py) catches **four concrete figure defects**:
1. **Panel (a) Curve & Legend Collisions:**
   - The purple box `"2027.0:\nΔRV=19 km/s"` at `(2026.0, -45.0)` sits **directly on top of both the blue `Gaia-only MAP` curve (`2023.5–2024.5`) and the green dash-dot `Gaia+CORAVEL 1987` curve (`~2025`)**. Move the box into the wide open whitespace at `(2015.0, -45.0)` with a thin leader arrow to `(2027.0, -45.0)` (or `(2018.5, -45.5)` if shortened).
   - The lower-left legend (`loc="lower left"`) **occludes the entire 1986 periastron trough** (`-58 km/s`) and its top border clips the bottom error bar of the `1986.57` CORAVEL point (`-48.83`). Use `ylim(-66, -28)` or compact 2-column / bottom-center-left placement (`fontsize=5.0`, shifted right to `x ~ 1990–2021` via `bbox_to_anchor` or raising `ylim` top to `-25` and placing legend at `upper center`/`upper left` — actually `1992–2013, y = -48 to -62` is completely empty!).
2. **Panel (c) Undefined Footnote `*`, Misattributed Range, & Curve Collision:**
   - Legend line `Twin B9V² (5.5, Rv=2.8) 2.9–3.3σ*` contains an **asterisk `*` that is NEVER defined anywhere in the figure or `main.tex` `\caption{}`**. Furthermore, `2.9–3.3σ` is the range across *both* `B9V²` (`2.9σ`) and `B9.5V²` (`3.3σ`) at `M_1 = 5.10` on raw DR3 XP (`B9V²` alone spans `2.9–4.4σ` across `M_1 = 5.1–6.0`). Change label to `Twin B9V² (5.5, Rv=2.8) 2.9–4.4σ*` (and `Twin B9.5V² (5.0) 3.4–5.3σ` after `K_s` fix) and explicitly define `*` in `\caption{}` (`*raw DR3 XP + dynamics without T_eff prior at A_V=1.85, R_V=2.8`).
   - Bottom-left text `"Balmer\nCont."` at `(348, 0.70)` **collides with the black `HIP 18880` flux-ratio dip at `348 nm`**, and `"Balmer\nJump"` touches the bottom of the blue `16–84%` band. Lower `ylim` to `(0.58, 2.55)` and place both labels at `y = 0.60`.
3. **Panel (d) Stale `K_s = 4.789` Box & Star (`M_1 = 5.43` vs `5.5–6.0` Inconsistency):**
   - Panel (d) plots the black star at `log10(L) = 3.357` (`L = 2,276 L☉`) and yellow box `log10(L) = 3.31–3.48` (`M_1 = 5.5–6.0 M☉`), both computed from erroneous `K_s = 4.789` — clashing with Panel (b)'s orange `M_1 = 5.43 [MIST]` label! Fixing `K_s = 4.905` shifts the black star to **`(5033 K, log10 L = 3.311, L = 2,046 L☉)`** and the yellow box to **`log10 L = 3.296–3.412` (`Ks → M_1 = 5.3–5.7 M☉`)**, bringing Panel (b) (`5.43 [MIST]`) and Panel (d) into seamless agreement!
4. **Panel (a) Legend Mass Consistency:** Add `(M₁=5.1)` next to `M₂=5.75 M☉` (or note in caption that Panel (a) curves are shown at `M_1 = 5.10 M☉`).

---

### 1.4 RNAAS Minors (Recommended Polish)

- **[MINOR R9]** `main.tex` L54: Replace legacy `\acknowledgments` with AASTeX v6.3.1 environment `\begin{acknowledgments} ... \end{acknowledgments}`.
- **[MINOR R10]** `main.tex` L25: `Bridging Hipparcos \citep{Brandt2021} and Gaia DR4` attributes the Hipparcos mission to Brandt (2021); rephrase to `Bridging Hipparcos and Gaia DR4 via the calibrated Hipparcos--Gaia Catalog of Accelerations \citep{Brandt2021}`.
- **[MINOR R11]** `main.tex` L31: Replace `exact J2017.5 periastron convention` with `exact J2017.5 Gaia DR4 reference epoch`, and clarify `v_{\rm broad}=16.30\pm0.34\,\mathrm{km\,s}^{-1}` as epoch median ± scatter (catalog `all_source_rvs` mean is `16.29 ± 0.07 km s^-1` across 38 valid transits; `wave8_redteam_8A.md` L77).
- **[MINOR R12]** `main.tex` L18 & L48: Clarify that `>= 17σ` (`>= 20σ` after `K_s` fix) for single B-stars comes from the `N = 154` pure-IR locus + dynamics, while Direct DR3 `XP_SAMPLED` + dynamics independently excludes single B-stars at `>= 15σ`.
- **[MINOR R13]** `main.tex` L52: `B9.5V+B9.5V twin (UVM2 = 15.1--15.9 mag, S/N > 50) ... by 3.4--4.2 mag` — `B9.5V+B9.5V` itself gives `Δ = 3.7 mag` (`S/N > 60` in `1.5 ks`) vs a photospheric giant (`2.3 mag` vs chromospherically active ceiling); `3.3–4.2 mag` is the contrast across `A0V+A0V` through `B9V+B9V` twins. Align the wording cleanly.
- **[MINOR R14]** Panel (c) caption: Consider noting briefly that the narrow `383 nm` spike (`~2×`) in `HIP 18880` reflects weaker CN absorption at `5033 K` relative to cooler `~4850 K` comparison giants (`wave8_redteam_8A.md` L147), preempting referee confusion. Also confirm that `doi:10.5281/zenodo.25485379` (`v1.3.0`) resolves publicly before final RNAAS upload.

---

## Part 2: NASA *Swift* SOC Technical & Safety Audit

### 2.1 Independent Verification of `HIP 18871` (`V = 7.55, B3V`, `1.90'`) UVOT Safety

The proposal ([L16 & L49](./outputs/publication/swift_hip18880/SWIFT_TOO_AND_CYCLE23_PROPOSAL.md#L16)) claims `HIP 18871` (`Gaia DR3 470430005616372352`, `V = 7.55`, `G = 7.513`, `B-V = +0.024`, `BP-RP = +0.093`, `SpType = B3V`, Gaia DR3 `Teff_gspphot = 14,505 K`, `A_G = 0.564`, separation **`1.90'` (`114.0"`), `PA = 321.6°`**) has `UVM2 ≈ 7.9–8.3 mag` (`~3,000–4,000 ct/s`).

**Independent CCM89 Recomputation (`ZP_UVM2 = 16.85 Vega`, `A_UVM2/A_V = 2.955` at `2246 Å` / `3.10` bandpass-integrated, properly computing `V_0 = V - A_V` so `UVM2 = V - A_V + (UVM2 - V)_0 + A_UVM2`):**

| Model / Reddening Assumption for `HIP 18871` (`V = 7.55`) | `(UVM2-V)_0` | `E(B-V)` / `A_V` | `A_UVM2` | **`UVM2` (Vega)** | **`UVM2` Rate (`ct/s`)** | Margin vs `10^5` / `2×10^5 ct/s` |
| :--- | :---: | :---: | :---: | :---: | ---: | :---: |
| **Nominal `B3V` (Pickles/Siegel), CCM89 `2246 Å`** | `-2.23` | `0.224` / `0.694` | `2.05` | **`6.68 mag`** | **`11,721 ct/s`** | `8.5×` / `17.1×` below |
| **Nominal `B3V` (bandpass `A_M2/A_V = 3.10`)** | `-2.23` | `0.224` / `0.694` | `2.15` | **`6.78 mag`** | **`10,683 ct/s`** | `9.4×` / `18.7×` below |
| **Cooler `B3V` (`~17,000 K`), CCM89** | `-1.90` | `0.224` / `0.694` | `2.05` | **`7.01 mag`** | **`8,649 ct/s`** | `11.6×` / `23.1×` below |
| **Gaia `gspphot` `B6V` (`14,505 K`, `A_G=0.564`)** | `-1.35` | `0.214` / `0.663` | `1.96` | **`7.50 mag`** | **`5,511 ct/s`** | `18.1×` / `36.3×` below |
| **Worst-Case Lightly Reddened `B3V` (`E(B-V)=0.05`)** | `-2.23` | `0.050` / `0.155` | `0.46` | **`5.62 mag`** | **`30,959 ct/s`** | `3.2×` / `6.5×` below |
| **Extreme Unreddened `B3V` (`E(B-V)=0.00`)** | `-2.23` | `0.000` / `0.000` | `0.00` | **`5.32 mag`** | **`40,926 ct/s`** | `2.4×` / `4.9×` below |

**Other UVOT Filters for `HIP 18871` (`E(B-V) = 0.224` nominal / `0.05` worst-case):**
- **`White` (`ZP = 20.29`):** `~130,600 ct/s` — **EXCEEDS SAFETY LIMIT (UNSAFE!)**
- **`B` (`ZP = 19.11`):** `~41,200 ct/s` | **`U` (`ZP = 18.34`):** `~33,700 ct/s` | **`V` (`ZP = 17.89`):** `~13,700 ct/s`
- **`UVW2` (`1928 Å`, `ZP = 17.38`):** **`24,600 ct/s` nominal / `58,200 ct/s` at `E(B-V)=0.05`** (`74,500` unreddened) — **MUST BE EXCLUDED!**
- **`UVW1` (`2600 Å`, `ZP = 17.44`):** **`24,300 ct/s` nominal / `42,400 ct/s` at `E(B-V)=0.05`** (`49,700` unreddened) — **MUST BE EXCLUDED!**

**Diagnosis & Safety Verdict:**
- The proposal's `UVM2 ≈ 7.9–8.3 mag` (`~3,000–4,000 ct/s`) **underestimates `HIP 18871` by `2–3.5×` (`0.8–1.5 mag`)**, consistent with forgetting to subtract `A_V` from `V` (`V + (UVM2-V)_0 + A_UVM2` instead of `V - A_V + (UVM2-V)_0 + A_UVM2`).
- **Could `HIP 18871` trigger a UVOT safety warning in `UVM2` (`0x015a`)?**
  - **Hardware safety:** **NO** — even at worst-case `E(B-V) = 0.05` (`31,000 ct/s`) or `0.00` (`41,000 ct/s`), `HIP 18871` stays below the `10^5–2×10^5 ct/s` MCP detector shutdown/damage threshold in `UVM2` (`0x015a`).
  - **Automated MOC bright-star screening warning:** **YES — LIKELY MANUAL REVIEW FLAG!** Automated bright-star screening tools often evaluate cataloged `V = 7.55, B3V` assuming zero reddening (`~41,000 ct/s`, near conservative `50,000 ct/s` warning levels / halo-artifact limits for early-B stars), AND `HIP 18871` is `1.90'` (`114"`) from target, bright enough (`UVM2 = 6.7–7.5 mag`) to cast a **readout streak, diffraction spikes, ghost ("smoke") ring, and scattered-light halo**!

---

### 2.2 *Swift* Blockers & Majors

#### **[BLOCKER S1] Fix `HIP 18871` `UVM2` Rate, Forbid `UVW1`/`UVW2`, Document Reddening & Add `PA = 321.6°` Roll/Offset Mitigation**
- **Location:** [`SWIFT_TOO_AND_CYCLE23_PROPOSAL.md` L16 & L49](./outputs/publication/swift_hip18880/SWIFT_TOO_AND_CYCLE23_PROPOSAL.md#L16).
- **Required Patch:**
  1. Replace `UVM2 ≈ 7.9–8.3 mag → ~3,000–4,000 ct/s` with **`UVM2 ≈ 6.7–7.5 mag → ~5,500–11,700 ct/s`** (nominal `E(B-V) = 0.21–0.22`, explicitly citing observed `B-V = +0.024`, Gaia `BP-RP = +0.093`, `Teff_gspphot = 14,505 K`, and `A_G = 0.564`; worst-case `E(B-V) = 0.05` still `~31,000 ct/s << 1–2×10^5 ct/s`).
  2. Expand `"DO NOT use white, v, b, or u"` to **`"DO NOT use white, v, b, u, uvw1, or uvw2 — strictly UVM2-only (mode 0x015a)"`**.
  3. Include exact **`PA = 321.6°` (NW of `HIP 18880`)** in the MOC roll-avoidance note AND note that if MOC prefers zero in-field bright-star halo/ghost risk, an **`~6.6'` pointing offset toward `PA ≈ 141.6°`** places `HIP 18871` completely off the `17'×17'` UVOT detector while keeping `HIP 18880` well inside both UVOT and XRT FOVs!

#### **[BLOCKER S2] Incorrect XRT PC Optical Loading Claim for Reddened `G8II` (`V = 8.14, B-V = 1.36`)**
- **Location:** [`SWIFT_TOO_AND_CYCLE23_PROPOSAL.md` L15 & L47](./outputs/publication/swift_hip18880/SWIFT_TOO_AND_CYCLE23_PROPOSAL.md#L15).
- **Issue:** Claiming `V = 8.14 > 8.0 → minimal XRT PC optical loading` and promising a clean `0.3–10 keV` PC limit violates the UKSSDC / PSU Swift XRT Optical Loading guidelines (`swift.ac.uk/analysis/xrt/optical_loading.php`). Because XRT's silicon CCD sensitivity peaks in red/NIR (`600–900 nm`), optical loading depends strongly on color: for **K-type colors (`B-V ≈ 1.3–1.4`)**, noticeable PC-mode optical loading begins around **`V ~ 8.5–9.5`**! `HIP 18880` is a heavily reddened `G8II` with **`B-V = 1.36`, `G = 7.67`, `I_C = 6.66`, `J = 5.57`** — squarely in the **moderate PC-mode optical loading regime** (generating spurious soft `< 0.5–0.7 keV` Grade 1–12 events).
- **Required Patch:** Clarify that XRT PC mode is hardware-safe and appropriate, **but will experience optical loading below `~0.5–0.7 keV`**, so analysis will restrict to **Grade 0 events above `0.5–1.0 keV`** (yielding a clean `0.5–10 keV` / `1–10 keV` wind-accretion limit; alternatively note WT mode is free of optical loading if soft `< 0.5 keV` sensitivity were ever needed, though PC + Grade 0 `> 0.5–1.0 keV` is ideal for faint limits!).

#### **[MAJOR S3] Propagated `K_s = 4.789` Numbers & Unstated `M_1` in ToO Scientific Justification**
- **Location:** [`SWIFT_TOO_AND_CYCLE23_PROPOSAL.md` L51](./outputs/publication/swift_hip18880/SWIFT_TOO_AND_CYCLE23_PROPOSAL.md#L51) (`139` words — nicely `<= 150`).
- **Patch:** Update `MIST M1=5.5–5.8 Msun` → **`MIST M1=5.3–5.7 Msun`** (`5.1–5.7` full `K_s` range), `3.8–5.5 sigma` → **`3.4–5.3 sigma`**, and specify `M2=5.75 Msun (M1=5.10; 5.9–6.1 at MIST M1)`.

#### **[MAJOR S4] Cycle 23 Secondary Targets: Wrong Magnitude (`472003196296355712`) & Missing UVOT Feasibility / Bright-Star Audits**
- **Location:** [`SWIFT_TOO_AND_CYCLE23_PROPOSAL.md` L59–63](./outputs/publication/swift_hip18880/SWIFT_TOO_AND_CYCLE23_PROPOSAL.md#L59-L63).
- **Issues:**
  1. Target #2 (`Gaia DR4 472003196296355712`) is listed as **`G = 12.1`**, whereas its actual Gaia magnitude is **`G = 12.64` (`V = 13.17`, `d = 1.63 kpc`)** (`research/agy_alpha.md`, `PACKET_01`).
  2. Zero `21'` bright-star checks or `UVM2` SNR calculations have been run for Targets #2, #3 (`1349343072157497984`), or #4 (`914338240273555072`). Crucially, for a `G = 12.64` reddened Galactic-plane giant (`472003196296355712`), a `1.0+1.0 M☉` solar-type twin may be `UVM2 > 22 mag` (below the `1.5 ks` UVOT `3σ` limit `~21.5 mag`!), so Cycle 23 technical justification MUST compute exact `UVM2`/`UVW1` magnitudes and `21'` bright-star tables for all 4 targets before ARK RPS submission (due Jan 28, 2027).

#### **[MAJOR S5] `UVM2` Contrast Range Precision, Chromospheric Ceiling, & Bandpass-Integrated `2175 Å` Extinction**
- **Location:** [`SWIFT_TOO_AND_CYCLE23_PROPOSAL.md` L20, L24–28, L51](./outputs/publication/swift_hip18880/SWIFT_TOO_AND_CYCLE23_PROPOSAL.md#L20-L28); [`verify_swift_uvot_safety_and_snr.py` L53](./outputs/publication/swift_hip18880/verify_swift_uvot_safety_and_snr.py#L53).
- **Issues:**
  1. L51 writes `a twin (UVM2=15.1–15.9, S/N>60) from a single giant (UVM2~18.8–19.5) by 3.4–4.2 mag`. Strictly, `15.1–15.9` is `B9.5V²` (`Δ = 3.7 mag` vs photospheric giant, **`2.3 mag` vs chromospherically active ceiling `17.4–18.1 mag`**!), whereas `3.3–4.2 mag` spans `A0V²` (`15.5–16.2`) through `B9V²` (`14.7–15.4`). Note the active-giant ceiling (`2.3 mag`, still `> 20σ`) explicitly so an SOC referee cannot dismiss the single-giant baseline as overly quiet.
  2. `verify_swift_uvot_safety_and_snr.py` L53 comments `A_UVM2/A_V = 3.06` while `SWIFT_TOO_AND_CYCLE23_PROPOSAL.md` L20 prints monochromatic `ccm89(2246 Å) = 2.955`. Bandpass-integrated `A_UVM2/A_V` across the `2175 Å` bump for a hot star is `~3.05–3.15` (`~0.18–0.35 mag` extra extinction at `A_V = 1.79`, nudging worst-case `B9.5V²` `1.5 ks` SNR from `61` to `~52` — still `> 50σ`!).

#### **[MAJOR S6] Local Background Sensitivity to `HIP 18871` Scattered-Light Halo**
- **Location:** [`verify_swift_uvot_safety_and_snr.py` L83](./outputs/publication/swift_hip18880/verify_swift_uvot_safety_and_snr.py#L83) (`BKG_UVM2 = 0.003 ct/s`).
- **Issue:** Dark-sky background `0.003 ct/s` ignores elevated halo/scattered light from `UVM2 = 6.7–7.5 mag` `HIP 18871` `1.90'` away. Even a `10×` elevated local background (`0.03 ct/s`) keeps `B9.5V²` at `S/N > 60` and the faintest photospheric giant (`0.085–0.16 ct/s`) at `S/N ≈ 9–13σ`, so `1.5 ks` remains well-sized — state this robustness explicitly!

### 2.3 *Swift* Minors

- **[MINOR S7]** Add exact `snr_1p5ks` to `verify_swift_uvot_safety_and_snr.py` and `swift_uvot_safety_and_snr.json` (which currently save only `snr_1ks` and `snr_2ks`) and fix the four `0.1σ` table rounding slips (`11.0→11.1`, `21.3→21.4`, `75.0→74.9`, `73.1→73.2`).
- **[MINOR S8]** Clarify `G_DR4 = 7.67` vs `G_DR3 = 7.64` (since `swift_uvot_safety_and_snr.json` queries `gaiadr3.gaia_source` returning `7.638`, while the proposal header/table state `7.67`).
- **[MINOR S9]** Add the exact *Swift* `46°` Sun-constraint visibility window (`ecl_lon = 71.48°, ecl_lat = +37.35°`): **`HIP 18880` is Swift-observable immediately through `~May 3, 2027`, Sun-constrained `~May 4–July 2, 2027`, and observable again from `July 3, 2027` onward** — strengthening both the immediate ToO and Cycle 23 (starting April 1, 2027) scheduling feasibility.

---

## Prioritized Patch Checklist (Order of Execution)

1. **Fix `K_s = 4.905, J = 5.571`** in `rt3b`/`rt3c`/`rt3d` and lock the exact updated `L_bol(K_s) = 1,977–2,584 L☉`, MIST `M_1 = 5.09–5.71 M☉` (best `5.3–5.7`), and coupled twin/quadruple `σ` bounds (`3.4–5.3σ`, `0.3–1.6σ`).
2. **Patch `main.tex`:** Fix `\mathrm{m\AA}` → `\text{m\AA}`, `DR4 DIB` → `DR3 DIB`, `figure*` → `figure`, `AL RMS 50.5` → `52.5 μas`, state `M_1 = 5.10` for `M_2 = 5.75` (`5.92–6.09` at MIST `M_1`), `1985–1990` → `1985–1989`, `HIP 18871` rate `~0.6–1.2×10^4 ct s^-1`, add Gaia DR3/DR4 + Dotter (2016) + 2MASS/TESS/UVOT citations, and convert `\acknowledgments` to `\begin{acknowledgments}`. Re-verify total words `<= 1,500` and abstract `<= 150`.
3. **Rebuild `fig1_hip18880_rnaas.pdf` (`build_rnaas_figure.py`):** Move Panel (a) `2027.0` callout & legend off curves/trough; fix Panel (c) `Balmer Cont.` collision, legend range, and define `*` in `\caption{}`; update Panel (d) star/box to true `K_s = 4.905` (`2,046 L☉`, `M_1 = 5.3–5.7 M☉`).
4. **Patch `SWIFT_TOO_AND_CYCLE23_PROPOSAL.md` + JSON:** Fix `HIP 18871` `UVM2` rate (`6.7–7.5 mag`, `5,500–11,700 ct/s`, `31,000 ct/s` at `E(B-V)=0.05`), forbid `UVW1`/`UVW2`, add `HIP 18871` reddening proof + `PA = 321.6°` roll/offset option, fix XRT PC optical loading note (Grade 0 `> 0.5–1.0 keV`), sync `M_1`/`σ` to `K_s = 4.905`, add `snr_1p5ks` & Sun-visibility dates, and audit Cycle 23 Targets #2–#4 (`472003196296355712` true `G = 12.64`).
