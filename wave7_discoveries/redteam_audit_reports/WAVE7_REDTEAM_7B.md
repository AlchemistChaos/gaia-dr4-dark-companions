# Hostile Wave 7B Red-Team Murder Board Audit

**Target Audited:** [`research/wave7_track7B.md`](./research/wave7_track7B.md) and [`code/wave7/track7B/`](./code/wave7/track7B)  
**Audit Date:** `2026-12-19 UTC`  
**Audit Mode:** Zero-trust adversarial replication (`$0.00` paid API spend; `< 80 MB` live free archive downloads; independent verification scripts in [`code/wave7/redteam_7B/`](./code/wave7/redteam_7B))  
**Overall Publication Gate Verdict:** **`BLOCK PUBLICATION — DO NOT POST TO SKYDEX, ZENODO, OR ARXIV IN CURRENT FORM`** (`0/18` claims achieve `PASS_PUBLISHABLE`).

---

## 1. Executive Summary of Lethal Findings

A hostile, zero-trust replication of Wave 7B across live **ESA Gaia DR4/DR3 TAP**, **GAMS DR4 TAP**, **VizieR (31 catalogs)**, **TESS QLP FFI light curves (15 sectors)**, **ZTF DR22 light curves**, **live Zenodo archive ZIP/LaTeX unpacking**, **live arXiv e-print full-text tarballs**, **OURANOS v8.1 (`1,044` dark companions)**, and **all 275 Gaia DR4 Skydex findings** destroys the core novelty and astrophysics claims of **both** tracks:

1. **TOTAL NOVELTY COLLAPSE OF TRACK 1A (6/7 HVSs — INCLUDING 3/3 GOLDs — ARE ALREADY PUBLISHED!):**
   - Track 7B's novelty audit only searched Zenodo API *description metadata* (`sids_in_desc`), never opened Zenodo ZIP/LaTeX/CSV files, never checked **Scholz (2024, `arXiv:2402.10714`)**, and let SIMBAD fail silently (`unavailable_cached`) on 100% of targets.
   - Unpacking the actual archives proves **all three GOLD HVSs (`1518135183809719552`, `6469123725996992640`, `6303664161071398272`)** and **three of four SILVER HVSs (`5781553883439521664`, `1796173125828371712`, `3580041436638983936`)** were already published between **Feb 2024** and **Dec 15, 2026** — and **two of Track 7B's headline discoveries (`6469123725996992640` and `5781553883439521664`) were already vetoed/flagged as Lutz–Kelker / Eddington subdwarf artifacts** in `doi:10.5281/zenodo.24903799` (2026-12-06)!
   - Even Track 1B's D6 white-dwarf null and **both** Track 1C refutations (`BD+10° 2179` = `3869993888517231872` and Paliwal 2026 `zenodo:24772311` `3496894958596522368`) were already published 13 days earlier in **`doi:10.5281/zenodo.24904827`** (Devine 2026, 2026-12-06).
   - The **sole** un-scooped Track 1A star (`6353522065588675200`, SILVER) is a 5D-only star whose StarHorse21 distance collapses `P_unb` to `48.6%` (`MW14`) / `23.6%` (`McM17`) and whose `[Fe/H] = -0.94` subdwarf distance collapses $v_{\mathrm{tan}}$ to `453 km/s`.

2. **DOUBLE ASTROPHYSICAL KILL ON TRACK 2 ("CLASS III DARK NS" + "THICK-DISK NATAL KICK" BOTH DESTROYED!):**
   - **Live Novelty Passes (`0/8` scooped):** All 8 Track 2 `source_id`s return `0` hits in **OURANOS v8.1** (`catalog.csv`, 1,044 rows), all 275 Gaia DR4 Skydex findings, 500 `macrogrants/skydex` PRs, 6 Dec 2026 compact-object arXiv e-prints, `zenodo:24903799`, `zenodo:25394787`, and local firewalls. *(All 7 giants exist in the all-sky 4.24M-row `gams_dr4.catalog_best` database of Shahaf+2026 `arXiv:2612.15890`, though none are individually highlighted in the paper text).*
   - **PHYSICS KILL #1 — Fatal Misapplication of Shahaf+2019/2023 Main-Sequence Class III Limit to Red Giants:** Track 7B ([`make_figures.py`](./code/wave7/track7B/make_figures.py#L416-L422)) plotted a fabricated **main-sequence** linear boundary (`amrf_c3 = 0.71 - 0.03*(M1 - 0.8)`) and cited GAMS DR4 `p_tr = 0.05–0.22` (which GAMS's own `TAP_SCHEMA` explicitly documents is the **Shahaf+2023 main-sequence triple limit**, with all 7 giants carrying evolved-star status `m1_flag_m`!). Because all 7 giant primaries have **$L_{\mathrm{FLAME}} = 54\text{--}835\,L_\odot$ ($100\text{--}178\,L_\odot$ for the 4 GOLDs)**, a coeval twin MS+MS inner binary ($M_A = M_B \le M_1$, $q \le 2$) contributes $< 1\%$ of optical light ($S < 0.01$) and reaches **`True A_III = 0.848–0.959` (`0.903–0.938` for the 4 GOLDs)**. **7/7 Track 2 red giants (`AMRF_ZP = 0.687–0.820`) FAIL the true Red-Giant Class III boundary** and are reproduced to exact precision by mundane `0.61+0.61` to `0.73+0.73 Msun` coeval K/G-dwarf inner binaries contributing `0.06%–0.99%` of G-band light! Ironically, the *only* Track 2 target that genuinely passes true Class III (`0.693 > 0.684` solar / `0.648` metal-poor) is the SILVER F9/G0 dwarf `5589790160681658112` — which has no RV and a white-dwarf-mass companion ($M_2 = 1.05\,M_\odot$).
   - **PHYSICS KILL #2 — Cherry-Picked Photometric `[Fe/H]` Conceals That 8/8 Track 2 Stars Are Metal-Poor Halo / GSE / Thamnos Stars (Zero Natal Kick Required!):** Track 7B reported StarHorse21 *photometric* `[M/H] = -0.23` to `-0.68` to argue for "thick-disk supernova natal kicks", while hiding **Gaia DR4 GSP-Spec spectroscopic `[M/H] = -0.99` to `-1.48`** sitting inside its own `track2_final_verified_table.parquet` — AND missing **two high-S/N (`SNR_r = 150–171`) LAMOST DR7 AFGK spectra** of its crown jewel **`2078454800487637888` (`KIC 7058977`)** that measure **`[Fe/H] = -1.266 ± 0.038` (2013) and `-1.190 ± 0.036` (2015)** (`mean [Fe/H] = -1.23 ± 0.03`, `log g = 1.90 ± 0.06`, exposing GSP-Spec's `-0.57` as a `log g = 3.42` degeneracy error!). Using realistic old halo-giant primary masses ($M_1 = 0.80\text{--}0.85\,M_\odot$) drops `2078454800487637888` to $M_{2,\mathrm{ast,ZP}} = 1.22\text{--}1.26\,M_\odot$ (below the Chandrasekhar limit!), and places **every Track 2 star squarely in accreted halo / Gaia-Enceladus-Sausage (GSE) / Thamnos kinematics** (`L_z = +66` to `+475`, `e_gal = 0.60–0.94`, or planar retrograde Thamnos `[Fe/H] = -1.23`).
   - **Data Integrity & Pipeline Bugs Found in Track 7B:** Hardcoded placeholder StarHorse21 distances `(4.5, 5.2, 6.0)` and `(3.8, 4.4, 5.0)` for `4371792406819129600` and `6156833664607459328` ([`recompute_final_orbits.py`](./code/wave7/track7B/recompute_final_orbits.py#L62-L63)); dropped `SB1` solution on `4371792406819129600` (`f(M) = 0.1426 Msun`, which collapses $M_2$ from `1.84` to **`1.06 Msun`** at halo $M_1 = 0.85\,M_\odot$!); algebraic tautology in `KIC 7058977`'s claimed `0.36°` inclination agreement inside a `±10.26°` error bar; and `KIC 7058977` was **never** observed by Kepler Q0–Q17 (KIC10 input catalog only!).

---

## 2. Master Verdict Scorecard (All 18 Claims)

| # | Track / Claim | `source_id` (`int64`) | Track 7B Tier | **Murder Board Verdict** | Primary Kill / Downgrade Reason |
| :-: | :--- | :--- | :--- | :--- | :--- |
| 1 | Track 1A HVS | `1518135183809719552` | GOLD #1 | **`KILL`** | **Quad-scooped:** Scholz (2024, `2402.10714`) #21 + `zenodo:24904827` (Dec 6) + `zenodo:24903799` (Dec 6) + `zenodo:25017533` (Dec 9). *(Astrophysically solid turnoff star; dead as novel discovery).* |
| 2 | Track 1A HVS | `6469123725996992640` | GOLD #2 | **`KILL`** | **Scooped & previously vetoed:** `zenodo:24903799` (Dec 6, `VETO_LUTZ_KELKER_OR_ASTROMETRIC`); circular SH21 EDR3-parallax agreement; unconfirmed 5D tail star (`plx/err=6.46`). |
| 3 | Track 1A HVS | `6303664161071398272` | GOLD #3 | **`KILL`** | **Scooped in 2024:** Scholz (2024, `2402.10714`) #63; faint (`G=18.49`), `plx/err=5.92`, 5D only; metal-poor subdwarf $d=1.21$ kpc matches parallax to `+0.55σ`. |
| 4 | Track 1A HVS | `5781553883439521664` | SILVER #1 | **`KILL`** | **Scooped & flagged:** `zenodo:24903799` (Dec 6, `SGR_A_STAR_GC_CANDIDATE`, `TIER2_EDDINGTON_OR_FLAGGED_5D`, `Eddington/subdwarf dM=+0.79, vMS=437`); DR4 `VARIABLE`; `P_minRV(McM17)=41.8%`. |
| 5 | Track 1A HVS | `1796173125828371712` | SILVER #2 | **`KILL`** | **Scooped:** `zenodo:25243620` (Dec 15, `sweep_a_survivors.csv` & `zp_survivors_vetted.csv`); SH21 collapses to bound `517 km/s` (`P_McM17=9.9%`). |
| 6 | Track 1A HVS | `6353522065588675200` | SILVER #3 | **`DOWNGRADE_CANDIDATE`** | **Only un-scooped Track 1A star**, but 5D only, SH21 collapses to `P_MW14=48.6%` (`McM17=23.6%`), `[Fe/H]=-0.94` subdwarf gives `v_tan=453 km/s`, `astro_scanangle_sig35=3.10`. |
| 7 | Track 1A HVS | `3580041436638983936` | SILVER #4 | **`KILL`** | **Scooped & flagged:** `zenodo:24903799` (`TIER2_EDDINGTON_OR_FLAGGED_5D`, `dM=+1.21, vMS=398`); SH21 `P_McM17=41.6%`; `phot_g_scanangle_sig24=11.19`. |
| 8 | Track 1B D6 Null | All-sky WD box | HONEST NULL | **`DOWNGRADE_CANDIDATE`** | Accurate inside shallow `plx/err>=5, pm>=20` box, but superseded by deeper (`G<=21.2`) forward-modeled null in `zenodo:24904827` (Dec 6). |
| 9 | Track 1C Refutation | `3869993888517231872` | KILL (`BD+10°2179`) | **`PASS_WITH_CAVEATS`** | Physically confirmed (`-549 km/s` EHe RVS alias), **but already published Dec 6** in `zenodo:24904827` — must cite as independent replication, not first refutation. |
| 10 | Track 1C Refutation | `3496894958596522368` | REFUTED (`24772311`) | **`PASS_WITH_CAVEATS`** | Physically confirmed (`v_GC: 571 -> 426 km/s`, `P_unb=0.0%`), **but all 6/6 binaries already refuted Dec 6** in `zenodo:24904827` — credit as confirmation only. |
| 11 | Track 2 Binary | `2078454800487637888` (`KIC 7058977`) | GOLD #1 | **`DOWNGRADE_CANDIDATE`** | **Novel real orbit**, no Kepler LC; TESS `0.5134 d` W UMa proven off-target blend (`26.62"` `ECL` `2078454044573396992`). **BOTH claims killed:** LAMOST `[Fe/H]=-1.23±0.03` (Thamnos halo giant, no kick; `M1=0.85 -> M2=1.26 Msun`, `P(M2<1.2)=47%` under `i_orb`); fails Red-Giant Class III (`0.737 << 0.916`); `Orbital` vs `SB1` `e` differs `1.89σ`, `gof=3.11`, `q41_plx=F`. |
| 12 | Track 2 Binary | `4247800622296689536` | GOLD #2 | **`DOWNGRADE_CANDIDATE`** | **Best Track 2 follow-up target** (novel, clean ZTF/TESS/GALEX, `M2_ast=1.36–1.41 Msun`), **but fails Red-Giant Class III** (`AMRF_ZP=0.820 < True A_III=0.903–0.921`, matched by `0.73+0.73` MS+MS at `0.99%` flux), `1.42` cycles, `q41=F`, GSE/halo orbit (`[M/H]_GSP=-1.46`, `13.1 Gyr`). |
| 13 | Track 2 Binary | `3749864688336487680` | GOLD #3 | **`DOWNGRADE_CANDIDATE`** | Novel, clean 5-sector TESS, `M2_SB1_min=1.30 Msun`, **but fails Red-Giant Class III** (`0.784 << 0.938`, `0.61+0.61` MS+MS at `0.25%` flux), only `1.17` cycles, `5.00σ` RV outlier, `astro_scanangle_sig35=3.84`, `q41=F`, halo giant (`[M/H]_GSP=-1.19, z_max=7.55 kpc`). |
| 14 | Track 2 Binary | `5129467316920818048` | GOLD #4 | **`DOWNGRADE_CANDIDATE`** | Novel, cleanest orbit (`q41=T`, `2.87` cycles, clean GALEX; TESS `0.388 d` off-target blend), **but textbook GSE halo giant** (`[Fe/H]=-0.91/-0.99`, `L_z=+66`, `e_gal=0.84`, `13.2 Gyr` — no kick!), sub-Chandrasekhar (`M2_SB1=1.11`, `M2_ast=1.23 Msun`), fails Red-Giant Class III (`0.795 << 0.934`). |
| 15 | Track 2 Binary | `5589790160681658112` | SILVER #1 (MS) | **`DOWNGRADE_CANDIDATE`** | **ONLY Track 2 star passing true Class III** (`0.693 > 0.684/0.648`), novel, clean orbit; **but zero RV**, `M2=1.05 Msun` (massive WD, not NS), `q41_plx=F`, halo `[M/H]=-1.06`. |
| 16 | Track 2 Binary | `6076116553213724800` | SILVER #2 | **`KILL`** | `22/55` (`40%`) RVS epochs flagged outliers, `4.37σ` clean residual, `6.54σ` DR3–DR4 ZP parallax mismatch, `M2_SB1=0.99–1.11 Msun` (WD/triple; `0.687 << 0.848`), retrograde halo (`[M/H]_GSPPhot=-0.90`). |
| 17 | Track 2 Binary | `4371792406819129600` | SILVER #3 | **`KILL`** | Fabricated SH21 distance in script; missed `SB1` (`f(M)=0.1426`) + clean GSP-Spec `[M/H]=-1.48, [alpha/Fe]=+0.51` (halo `M1=0.85`) collapses `M2` to **`1.06 Msun`** (WD/triple; `0.689 << 0.911`); unphysical `fluxratio=-0.073±0.036`; `4.23σ` DR3–DR4 ZP mismatch; GSE halo (`e_gal=0.94`). |
| 18 | Track 2 Binary | `6156833664607459328` | SILVER #4 | **`KILL`** | Fabricated SH21 distance in script; `P=1940 d` (~1.0 cycle), `q41=F`, `astro_scanangle_sig35=3.62`; clean GSP-Spec `[M/H]=-1.26, [alpha/Fe]=+0.30` (GSE halo `e_gal=0.81`); fails giant Class III (`0.819 << 0.957`). |

---

## 3. Verification of Foundational Systematics

### 3.1 Gaia DR4 `tentative_parallax_bias` Sign Convention — **EMPIRICALLY PROVEN CORRECT**
We queried live ESA Gaia DR4 TAP (`https://gea.esac.esa.int/tap-server/tap/sync`) via [`step2_fast_novelty_and_zp.py`](./code/wave7/redteam_7B/step2_fast_novelty_and_zp.py) on **`N = 4,996` pure extragalactic AGN (`gaiadr4.vari_agn`, `ruwe < 1.4`)**:

| `G` Bin | $N_{\mathrm{AGN}}$ | $\mathrm{med}(\varpi_{\mathrm{raw}})$ [$\mu$as] | $\mathrm{med}(\mathrm{bias})$ [$\mu$as] | **$\mathrm{med}(\varpi_{\mathrm{raw}} - \mathrm{bias})$ [$\mu$as]** | $\mathrm{med}(\varpi_{\mathrm{raw}} + \mathrm{bias})$ [$\mu$as] |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `17.0 – 18.5` | `157` | `-56.84` | `-63.92` | **`+8.36`** | `-122.37` |
| `18.5 – 20.5` | `3,594` | `-60.03` | `-53.88` | **`-5.23`** | `-116.38` |
| **`14.0 – 21.0` (All)** | **`4,996`** | **`-54.42`** | **`-52.77`** | **`+1.89`** | **`-110.61`** |

*(Warning for future auditors: querying raw `gaiadr4.qso_candidates` with a tight `parallax_error < 0.3 mas` cut at `G = 16–19` preferentially harvests bright stellar contaminants and yields a spurious `-4.46 uas` median; using pure `gaiadr4.vari_agn` proves cleanly that $\varpi_{\mathrm{corr}} = \varpi_{\mathrm{raw}} - \texttt{tentative\_parallax\_bias}$ is the exact ESA DR4 convention).* Track 7B applied the correct sign.

### 3.2 Gaia DR4 `t_periastron` J2017.5 (`JD 2457936.875`) Audit — **VERIFIED CORRECT**
Independent zero-free-parameter phase-folding of raw `RvsEpochParametersSingle` transits ([`step1b_offline_forensics.py`](./code/wave7/redteam_7B/step1b_offline_forensics.py)) confirms Track 7B's [`make_fig4_epoch_rv.py`](./code/wave7/track7B/make_fig4_epoch_rv.py#L30) properly applied `T_REF_DR4 = +2739.375 d`:
- `2078454800487637888`: $\chi^2_\nu(\text{J2017.5}) = 0.96$ vs $\chi^2_\nu(\text{J2010.0}) = 21.3$ (`32` clean / `34` valid, `8.03` cycles, max phase gap `0.184`, worst clean residual `2.35σ`).
- `5129467316920818048`: $\chi^2_\nu = 0.80$ vs `24.5` (`34/35`, `2.87` cycles, max gap `0.101`, worst `2.56σ`).
- `4247800622296689536`: $\chi^2_\nu = 0.65$ vs `12.9` (`21/24`, `1.42` cycles, max gap `0.153`, worst `1.63σ`).
- `3749864688336487680`: $\chi^2_\nu = 1.15$ vs `16.9` (`43/46`, **`1.17` cycles**, max gap `0.104`, **worst clean residual `5.00σ`** at $\phi = 0.08$, $+304\text{ km/s}$!).
- `6076116553213724800`: $\chi^2_\nu = 1.38$ vs `12.2` (**only `33/55` clean — `22` flagged outliers!**, `4.40` cycles, **worst clean residual `4.37σ`**).

---

## 4. Live Novelty & Anti-Scoop Firewall Forensics (Verbatim Receipts)

We executed live checks across: (1) `https://skydex.org/llms.txt` (`579.5 KB`) + **all 275 matching Gaia DR4 Skydex `.md` pages** + **OURANOS v8.1 `catalog.csv`** (`187.7 KB`, 1,044 candidates, `https://github.com/macrogrants/skydex/blob/main/findings/code/ouranos-gaia-dr4-dark-companions/catalog.csv`) + 500 GitHub `macrogrants/skydex` PRs; (2) live **Zenodo REST API** including full ZIP/LaTeX/CSV unpacking of `zenodo:24904827`, `24903799`, `25017533`, `25082085`, `25243620`, `25418831`, `25420649`, `24772311`, and `25394787`; (3) live **arXiv API** + full e-print source tarballs of **Scholz (2024, `arXiv:2402.10714`)**, `2612.25759`, `2612.21716`, `2612.15890`, `2612.25937`, `2612.29369`, and `2612.09075`; (4) live **VizieR** (31 catalogs); and (5) local firewalls (`23,930` KCOs, `995` published exclusions). Full JSON logs saved in [`step2_fast_report.json`](./code/wave7/redteam_7B/step2_fast_report.json), [`step7_final_live_kills.json`](./code/wave7/redteam_7B/step7_final_live_kills.json), [`step9_scoop_receipts.json`](./code/wave7/redteam_7B/step9_scoop_receipts.json), and [`step13_ouranos_skydex_hits.json`](./code/wave7/redteam_7B/step13_ouranos_skydex_hits.json).

### Verbatim Scoop Receipts (Killing 6/7 Track 1A HVSs + All Track 1B/1C Claims)
1. **`1518135183809719552` (Track 1A GOLD #1 — QUAD-SCOOPED):**
   - **Scholz (2024, `https://arxiv.org/abs/2402.10714`, `hvsDR2DR3_arXiv.tex`):** Candidate **#21**: `21 & 1518135183809719552 & 16.814 & 19 & 0.299 & 4.32 & -49.64±0.04 & -38.05±0.07 ... & 993±230 & 765`.
   - **Devine (2026-12-06, `https://zenodo.org/records/24904827`, `doi:10.5281/zenodo.24904827`, `main.tex` Table 3):** `\texttt{1518135183809719552}$^\star$ & (151.0,+81.1) & 16.83/0.77 & 0.346(43)[7.9] & -0.10 & 676[569--819] & 555 & 0.938/0.767/0.904 ...` (`TIER1_PHOT_CONSISTENT_5D_FOLLOWUP`).
   - **Compendium v1.0 (2026-12-06, `https://zenodo.org/records/24903799`, `doi:10.5281/zenodo.24903799`):** Listed in `catalogs/wave7C_dr4_d6_and_hvs_discoveries.csv` and `catalogs/wave7C_dr4_orbit_tracebacks.csv`.
   - **AS-018 (2026-12-09, `https://zenodo.org/records/25017533`, `doi:10.5281/zenodo.25017533`):** Listed in `data/dr4_zpt_trap_300_apparent_unbound_audit.csv`.
2. **`6469123725996992640` (Track 1A GOLD #2 — SCOOPED & PREVIOUSLY VETOED):**
   - **`https://zenodo.org/records/24903799` (2026-12-06):** `catalogs/wave7C_dr4_d6_and_hvs_discoveries.csv` & `wave7C_dr4_orbit_tracebacks.csv`: `final_tier = VETO_LUTZ_KELKER_OR_ASTROMETRIC`, `MG_ast_zpcorr = 6.059`, `MG_halo_ms = 6.688` (`dMG_halo_ms = +0.629`), `v_halo_ms_est = 544.5 km/s`, `veto_or_flag_reason = Bound or Gate 1-6 vetoed (Pr200=0.928, G1-6=False)`.
3. **`6303664161071398272` (Track 1A GOLD #3 — SCOOPED IN 2024):**
   - **Scholz (2024, `https://arxiv.org/abs/2402.10714`, `hvsDR2DR3_arXiv.tex`):** Candidate **#63**: `63 & 6303664161071398272 & 18.463 & 15 & 0.599 & 3.58 & -117.06±0.20 & -66.92±0.17 ... & 1068±298 & 842`.
4. **`5781553883439521664` (Track 1A SILVER #1 — SCOOPED & FLAGGED):**
   - **`https://zenodo.org/records/24903799` (2026-12-06):** `catalogs/wave7C_dr4_d6_and_hvs_discoveries.csv`: `orbit_origin_class = SGR_A_STAR_GC_CANDIDATE`, `final_tier = TIER2_EDDINGTON_OR_FLAGGED_5D`, `veto_or_flag_reason = Eddington/subdwarf(dM=+0.79,vMS=437)`.
5. **`1796173125828371712` (Track 1A SILVER #2 — SCOOPED):**
   - **`https://zenodo.org/records/25243620` (2026-12-15, `doi:10.5281/zenodo.25243620`):** Present in both `data/sweep_a_survivors.csv` and `data/zp_survivors_vetted.csv` (`d_zp_kpc = 6.647`, `v_gc_zp_med = 572.4 km/s`, `origin_zp = Galactic disk (R=8.3 kpc)`, `p_unb_zp_def = 0.6505`, `p_unb_zp_hvy = 0.318`).
6. **`3580041436638983936` (Track 1A SILVER #4 — SCOOPED & FLAGGED):**
   - **`https://zenodo.org/records/24903799` (2026-12-06):** `catalogs/wave7C_dr4_d6_and_hvs_discoveries.csv`: `final_tier = TIER2_EDDINGTON_OR_FLAGGED_5D`, `veto_or_flag_reason = Eddington/subdwarf(dM=+1.21,vMS=398)`.
7. **Track 1B Null & Track 1C Refutations (`3869993888517231872` & `3496894958596522368` — SCOOPED DEC 6):**
   - **`https://zenodo.org/records/24904827` (2026-12-06, `main.tex` L232 & L243):** Already published the exact `BD+10° 2179` (`V* DN Leo`, `3869993888517231872`, `RV_DR4 = -394.0` vs `RV_true = +155 km/s`) EHe template-aliasing kill, the complete 6/6 ZP-collapse refutation of Paliwal (2026, `zenodo:24772311`, incl. `3496894958596522368`), and a deeper (`G <= 21.2`, 6/9 El-Badry+2026 controls) all-sky DR4 D6 white-dwarf null!

*(Note: A bare `"7058977"` Zenodo search returned an unrelated 2022 computer-vision deposit `zenodo:7058977`; exact queries for `"2078454800487637888"` and `"KIC 7058977"` returned `0` hits across Zenodo, arXiv, Skydex, and OURANOS v8.1).*

---

## 5. Track 1A & 1C Adversarial Physics Audit (Bayesian Priors, 3 Potentials, & Subdwarf Distances)

We independently tested all 7 Track 1A stars across **three calibrated Milky Way potentials** (`MWPotential2014`: $v_{\mathrm{esc}}(8.2)=520.4$ km/s; `Cautun+2020/Deason+2019`: $560.8$ km/s; `McMillan 2017`: $583.7$ km/s) and **five distance models** (naive `1/plx`, Bailer-Jones `EDSD L=1.35 kpc` & `L=0.80 kpc`, realistic `Galactic Disk+Halo`, and pure `Halo`), evaluating exact worst-case $v_{\mathrm{GC,minRV}}$ across the entire 10,000-draw posterior ([`step5_track1_bayesian_kill.py`](./code/wave7/redteam_7B/step5_track1_bayesian_kill.py)):

| `source_id` (Tier) | 10" Nb | DR4 $\varpi_{\mathrm{corr}}$ ($\sigma$) [mas] | $d_{\mathrm{ZP}}$ / $d_{\mathrm{BJ21,pgeo}}$ / $d_{\mathrm{SH21}}$ [kpc] | Disk+Halo $v_{\mathrm{GC}}$ [$v_{\mathrm{minRV}}$] | $P_{\mathrm{unb}}$ (Disk+Halo: MW14 / Cautun20 / McM17) | Subdwarf Kill Test ($d_{\mathrm{sub}}$, $v_{\mathrm{tan,sub}}$, $\Delta\varpi$ tension) | Live Spectroscopic / Astrometric Finding |
| :--- | :-: | :--- | :--- | :--- | :--- | :--- | :--- |
| `1518135183809719552` (G1) | `0` | `0.3464±0.0432` | `2.89 / 3.04 / 3.05` | `659.9` [`658.5`] | `94.5% / 86.8% / 80.3%` | `1.77 kpc`, `527 km/s` (`+5.03σ` ruled out!) | **LAMOST DR7 AFGK confirms turnoff/subgiant:** $T_{\mathrm{eff}}=5830\pm276$ K, **$\log g = 3.94\pm0.45$**, $[\mathrm{Fe/H}]=-1.32\pm0.26$, $\mathrm{RV}=-63.6\pm14.6$. Clean physics, **KILLED by 4× prior pub**. |
| `6469123725996992640` (G2) | `0` | `0.5042±0.0707` | `1.98 / 2.01 / 1.99` | `707.5` [`705.3`] | `93.7% / 86.8% / 81.2%` *(naive minRV McM17: `71.5%`)* | `1.89 kpc`, `844 km/s` (`+0.36σ`) | DR3 $\varpi=0.585\pm0.102$ (`BJ21 r_geo=1.71 kpc`); SH21 agreement is partially circular (uses EDR3 $\varpi$). **KILLED by prior disclosure & veto in `zenodo:24903799`**. |
| `6303664161071398272` (G3) | `0` | `0.7577±0.1212` | `1.32 / 1.80 / 1.52` | `679.7` [`676.7`] | `88.4% / 79.2% / 73.4%` *(naive minRV McM17: `59.8%`)* | `1.21 kpc`, `775 km/s` (`+0.55σ`) | `G=18.49`, `plx/err=5.92`, `ap_xp d=1.21 kpc`, 5D only. **KILLED by Scholz (2024) #63**. |
| `5781553883439521664` (S1) | `1` (`7.7"`) | `0.3253±0.0478` | `3.07 / 2.92 / 3.17` | `639.3` [`617.9`] | `84.2% / 71.0% / 63.2%` *(naive minRV McM17: `41.8%`)* | `3.34 kpc` (solar-ish) vs `zenodo:24903799` halo MS `437 km/s` | DR4 `phot_variable_flag = VARIABLE`; **KILLED by prior disclosure in `zenodo:24903799`**. |
| `1796173125828371712` (S2) | `0` | `0.1505±0.0185` | `6.65 / 7.84 / 6.12` | `591.2` [`589.8`] | `85.2% / 68.7% / 57.6%` *(SH21: `50.6% / 9.9%`)* | Giant (`logg=2.65`, `L=41 Lsun`) | `plx/err=5.38`; borderline bound under SH21 (`517 km/s`); **KILLED by `zenodo:25243620`**. |
| `6353522065588675200` (S3) | `0` | `0.2464±0.0292` | `4.06 / 3.65 / 3.41` | `681.9` [`659.7`] | `95.2% / 86.7% / 79.6%` *(SH21: `48.6% / 23.6%`)* | `2.44 kpc`, **`453 km/s`** (`+5.60σ` if MS; turnoff allowed) | **Only un-scooped Track 1A star**, but 5D only, SH21 drops below 50%, `astro_scanangle_sig35 = 3.10` (`f2=+4.05`). **`DOWNGRADE_CANDIDATE`**. |
| `3580041436638983936` (S4) | `1` (`6.5"`) | `0.3629±0.0472` | `2.76 / 2.25 / 2.38` | `689.6` [`679.2`] | `96.1% / 90.0% / 84.5%` *(SH21: `50.9% / 41.6%`)* | `2.10 kpc`, `653 km/s` (`+2.38σ`); halo MS `398 km/s` | `phot_g_scanangle_sig24 = 11.19` (`fap=-5.21`), `ipd_gof_harmonic = 0.95`. **KILLED by `zenodo:24903799`**. |

*Important Bayesian Selection Caveat:* Standard line-of-sight spatial priors ($r^2 \rho(r)$) actually shift distances slightly *outward* relative to `1/plx`, because volume grows as $r^2$. However, selecting the extreme high-$v_{\mathrm{tan}}$ tail of $2.7\times 10^9$ stars at `plx/err = 5.4–6.8` incurs massive **Eddington / velocity-prior selection bias** (stars with downward-scattered parallax errors jump into the tail), empirically demonstrated by `zenodo:24904827`'s `14/14` DESI DR1 follow-up where 100% of faint 5D tail stars had positive $\Delta M_G = +0.35\text{ to }+2.63$ mag and collapsed below $v_{\mathrm{esc}}$! No 5D star without optical spectroscopy ($\mathrm{RV}, \log g, [\mathrm{Fe/H}]$) should ever be labeled a "GOLD confirmed HVS".

---

## 6. Track 2 Adversarial Physics Audit (The #1 Red-Giant Triple Kill, LAMOST/GSP-Spec Halo Kill, & TESS/ZTF/GALEX Forensics)

### 6.1 THE #1 PHYSICS KILL TEST: Shahaf+2019/2023 Red-Giant Hierarchical Triple Boundary
In Shahaf et al. (2019, MNRAS 487, 5610), the exact Astrometric Mass Ratio Function is:
$$\mathrm{AMRF}(q, S) = \frac{|q - S|}{(1 + q)^{2/3}(1 + S)}, \qquad q = \frac{M_2}{M_1}, \qquad S = \frac{L_{G,2}}{L_{G,1}}.$$
For a **main-sequence primary** ($L_1 = L_{\mathrm{MS}}(M_1)$), a twin MS+MS inner binary ($M_A = M_B \le M_1$) cannot exceed $\mathrm{AMRF} \approx 0.65\text{--}0.71$ because as $M_A, M_B \to M_1$, companion light $S \to 2$ cancels the photocenter shift ($|q - S| \to 0$). **For a luminous red giant ($L_1 = 48\text{--}835\,L_\odot \gg L_{\mathrm{MS}}$), $S \approx 0.001\text{--}0.04$ even at $q = 2$ ($M_A = M_B = M_1$)!** Thus a coeval, long-lived twin MS+MS inner binary reaches:
$$A_{\mathrm{III,giant}} = \max_{q \le 2} \frac{q - S_{\mathrm{twin}}(q)}{(1 + q)^{2/3}(1 + S_{\mathrm{twin}}(q))} \approx 0.85\text{--}0.96.$$

Track 7B committed a **double methodological error**: (1) in [`make_figures.py`](./code/wave7/track7B/make_figures.py#L418-L419), it drew a fabricated **main-sequence** linear curve `amrf_c3 = 0.71 - 0.03*(M1 - 0.8)` across 7 red giants; and (2) it cited GAMS DR4 `p_tr = 0.05–0.22` as ruling out triples, despite GAMS DR4's own `TAP_SCHEMA` explicitly stating: *"p_tr: Probability that the orbit lies below the triple limit of Shahaf et al. (2023)"* (the **MS** limit, with all 7 giants carrying evolved-star status `m1_flag_m`!). Exact recomputation ([`step6_track2_triple_and_kick_kill.py`](./code/wave7/redteam_7B/step6_track2_triple_and_kick_kill.py)):

| `source_id` (Track 7B Tier) | Type | $L_{\mathrm{FLAME}}$ / $L_{G,\mathrm{ZP}}$ [$L_\odot$] | $M_{1,\mathrm{SH21}}$ [$M_\odot$] | `AMRF_ZP` | Track 7B Fake MS $A_{\mathrm{III}}$ | **True Giant $A_{\mathrm{III}}$ (Sol / MP)** | **Coeval Twin MS+MS Allowed?** | Matching Twin ($M_A + M_B$) & $G$-Flux Ratio $S$ | $M_{2,\mathrm{ast,ZP}}$ at Halo $M_1=0.85\,M_\odot$ |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | :-: | :--- | ---: |
| **`2078454800487637888`** (G1) | **GIANT** | `177.6 / 149.0` | `1.115` | `0.737` | `0.701` | **`0.930 / 0.916`** | **YES (KILLS C-III)** | `0.72 + 0.72 Msun` (`0.30%`) | **`1.26 Msun`** (`< 1.4!`) |
| **`4247800622296689536`** (G2) | **GIANT** | `99.9 / 48.6` | `0.931` | `0.820` | `0.706` | **`0.921 / 0.903`** | **YES (KILLS C-III)** | `0.73 + 0.73 Msun` (`0.99%`) | **`1.36 Msun`** (`< 1.4!`) |
| **`3749864688336487680`** (G3) | **GIANT** | `123.5 / 85.6` | `0.865` | `0.784` | `0.708` | **`0.945 / 0.938`** | **YES (KILLS C-III)** | `0.61 + 0.61 Msun` (`0.25%`) | **`1.21 Msun`** (`< 1.4!`) |
| **`5129467316920818048`** (G4) | **GIANT** | `99.9 / 66.8` | `0.854` | `0.795` | `0.708` | **`0.942 / 0.934`** | **YES (KILLS C-III)** | `0.62 + 0.62 Msun` (`0.34%`) | **`1.23 Msun`** (`< 1.4!`) |
| `5589790160681658112` (S1) | **MS F9** | `2.38 / 2.38` | `0.906` | **`0.693`** | `0.707` | **`0.684 / 0.648`** | **NO (PASSES!)** | *Ruled out — real dark comp.* | **`1.02 Msun`** (WD) |
| `6076116553213724800` (S2) | **GIANT** | `54.4 / 48.2` | `1.076` | `0.687` | `0.702` | **`0.881 / 0.848`** | **YES (KILLS C-III)** | `0.62 + 0.62 Msun` (`0.47%`) | **`1.10 Msun`** (WD) |
| `4371792406819129600` (S3) | **GIANT** | `835.3 / 677.2` | `1.605` | `0.689` | `0.686` | **`0.927 / 0.911`** | **YES (KILLS C-III)** | `0.93 + 0.93 Msun` (`0.27%`) | **`1.06 Msun`** *(via missed SB1!)* |
| `6156833664607459328` (S4) | **GIANT** | `298.8 / 389.5` | `0.837` | `0.819` | `0.709` | **`0.959 / 0.957`** | **YES (KILLS C-III)** | `0.64 + 0.64 Msun` (`0.06%`) | **`1.28 Msun`** (`< 1.4!`) |

**Result:** **7/7 Track 2 red giants FAIL the Shahaf+2019/2023 Class III criterion**, and **all 8/8 drop below the `1.4 Msun` Chandrasekhar limit** once realistic old halo primary masses ($M_1 = 0.85\,M_\odot$) are used! Neither massive white dwarfs nor coeval twin MS+MS hierarchical triples are ruled out for a single Track 2 GOLD target.

### 6.2 THE #2 PHYSICS KILL TEST: Spectroscopic Metallicities Expose 8/8 Track 2 Stars as Halo / GSE / Thamnos Stars (Zero Natal Kick Evidence!)
Querying live **LAMOST DR7 AFGK (`V/156/dr7slrs`)** and **Gaia DR4 `gaiadr4.ap_rvs`** ([`live_gaiadr4_ap_rvs.parquet`](./code/wave7/redteam_7B/live_gaiadr4_ap_rvs.parquet)) destroys Track 7B's claim that these are *"thick-disk-metallicity stars kicked onto halo orbits"*:

| `source_id` | Track 7B Cited `[Fe/H]_SH21` | **Spectroscopic `[Fe/H]` (Source & Quality)** | $[\alpha/\mathrm{Fe}]$ | $v_{\mathrm{pec}}$ / $v_\phi$ [km/s] | $L_z$ [kpc km/s] / $e_{\mathrm{gal}}$ / $z_{\max}$ [kpc] | **True Galactic Population (No Kick Required!)** |
| :--- | ---: | :--- | ---: | :--- | :--- | :--- |
| **`2078454800487637888`** (`KIC 7058977`) | `-0.55` | **LAMOST DR7 (`SNR_r=150–171`, 2 epochs): `-1.266±0.038` & `-1.190±0.036` (mean `-1.23±0.03`, $\log g = 1.90\pm0.06$)** *(GSP-Spec `-0.57` had wrong $\log g=3.42$!)* | `+0.45` | `366.8 / -115.4` | `-942 / 0.60 / 0.59` | **Metal-poor retrograde halo / Thamnos!** |
| **`4247800622296689536`** | `-0.49` | GSP-Spec `-1.46 [-2.25, -0.20]` (`flags=999...`, `age_XP=13.1 Gyr`) | `+0.81` | `226.7 / +77.5` | `+475 / 0.66 / 3.34` | **Old halo / GSE / Splash (`13.1 Gyr`)** |
| **`3749864688336487680`** | `-0.68` | GSP-Spec `-1.19 [-1.71, -0.52]` (`flags=999...`) | `+0.71` | `252.9 / +103.5` | `+969 / 0.70 / 7.55` | **Metal-poor inner/outer halo ($z_{\max}=7.55$ kpc)** |
| **`5129467316920818048`** | `-0.91` | GSP-Spec `-0.99 [-1.21, -0.73]` (`age_XP=13.2 Gyr`) | `+0.15` | `220.3 / +6.6` | **`+66 / 0.84 / 3.68`** | **Textbook Gaia-Enceladus-Sausage (GSE)!** |
| `5589790160681658112` | `-0.50` | GSP-Phot `-1.06` (`age_XP=9.2 Gyr`) | — | `413.4 / +28.4` | `+262 / 0.64 / 4.08` | **Metal-poor halo / GSE F9 turnoff** |
| `6076116553213724800` | `-0.58` | GSP-Phot `-0.90` (`age_XP=11.0 Gyr`; GSP-Spec `-3.43` bad `T=3469 K`) | — | `389.2 / -134.6` | `-976 / 0.43 / 2.32` | **Metal-poor retrograde halo** |
| `4371792406819129600` | `-0.23` | **GSP-Spec (CLEAN `flags=1100002`, `logchisq=-3.08`): `-1.48 [-1.78, -1.54]`** | `+0.51` | `431.2 / +86.0` | `+362 / 0.94 / 6.68` | **Confirmed metal-poor GSE halo giant!** |
| `6156833664607459328` | `-0.31` | **GSP-Spec (EXCELLENT `flags=0100000`, `logchisq=-3.19`): `-1.26 [-1.52, -1.50]`** | `+0.30` | `251.4 / +46.3` | `+335 / 0.81 / 4.53` | **Confirmed metal-poor GSE halo giant!** |

### 6.3 Deep Forensics on `2078454800487637888` (`KIC 7058977`) & Multi-Wavelength Time-Domain Checks
1. **Kepler Q0–Q17 Check:** Direct queries to `archive.stsci.edu/kepler/data_search/` (`ktc_kepler_id=7058977` $\to$ `no rows found`), `/missions/kepler/lightcurves/0070/007058977/` (`HTTP 404`), and VizieR `Yu+2018`/`Berger+2020`/`Mathur+2017` (`0` hits) prove **`KIC 7058977` was NEVER observed by Kepler** (KIC10 pre-launch catalog entry only; no Kepler asteroseismology exists!).
2. **TESS QLP 6-Sector Discovery & Blend Resolution (`S14, S15, S41, S54, S55, S74`, `23,576` cadences):** High-pass detrended periodograms ([`step8b_tess_sector_forensics.py`](./code/wave7/redteam_7B/step8b_tess_sector_forensics.py)) revealed a rock-solid, phase-coherent **`P = 0.5134056 d`** (`P/2 = 0.2567028 d`, `1,530 ppm`, unequal minima `-1672` vs `-1442 ppm` + O'Connell effect) W UMa contact eclipsing binary signal in all 6 sectors. However, our QLP multi-aperture test ([`step10a_qlp_aperture_check.py`](./code/wave7/redteam_7B/step10a_qlp_aperture_check.py)) proved the amplitude grows monotonically with aperture size in 5/5 sectors (`SML = 912–1206 ppm < STD = 1430–1721 ppm < LAG = 1588–1887 ppm`) with `0.3–2.9 mpix` centroid shifts — and our DR4 cone search pinned the culprit to **`2078454044573396992`** (`G = 16.06, phot_variable_best_class = ECL`, located `26.62"` away!). Thus `KIC 7058977` itself has no detected TESS eclipses (consistent with $i \approx 25^\circ$, but non-eclipsing inner MS+MS triples remain completely unconstrained).
3. **`nss_multiplicity` & `Orbital` vs `SB1` Tension:** `2078454800487637888` appears in `gaiadr4.nss_multiplicity` paired with `2078454800488200064` (`2.47"`, `G = 19.57`), which we verified is an unassociated background star (`Δμ = 8.8 mas/yr`, $>25\sigma$). Crucially, its separate `Orbital` (`e = 0.181±0.084, gof = 3.11, i = 25.32°±10.26°`) and `SB1` (`e = 0.363±0.047, gof = 0.36`) solutions disagree by **`1.89σ`** in eccentricity (`flags = 54606145481867264`, `q_nss41_parallax = False`), explaining why DPAC did not combine them into `AstroSpectroSB1` and why `nss_masses` reports only `ORBITAL_M1` with `fluxratio ∈ [0.00, 0.87]`. Propagating `i = 25.32° ± 10.26°` with `f(M)_SB1 = 0.0365 Msun` yields **`M_2 = 1.26 [0.77, 3.17] Msun`** (`47%` probability `< 1.2 Msun` at halo $M_1 = 0.85\,M_\odot$!), while combining `f(M)_SB1` with $\sin i = a_1\sin i / a_{0,\mathrm{ZP}}$ is an **algebraic tautology** identical to $a_{0,\mathrm{ZP}}^3 / P^2$!
4. **TESS / ZTF / GALEX / X-Ray Checks on Other 3 Track 2 GOLDs:**
   - **`4247800622296689536`:** `1,378` clean ZTF epochs (`7.5 yr`, `MAD = 0.011 mag`, `0` dips, no modulation at $P_{\mathrm{orb}}$ or $P_{\mathrm{orb}}/2$) + 2 TESS QLP sectors (`S54, S81`, `FAP = 0.54`, clean) + GALEX AIS `NUV = 22.16 ± 0.36` (`(NUV - G)_0 = 7.16`, normal K-giant photosphere, no hot WD/BS excess) + `0` X-ray hits (`eRASS1/ROSAT/XMM/CSC2/Swift`).
   - **`3749864688336487680`:** 5 TESS QLP sectors (`S9, S36, S62, S89, S100`, `31,090` cadences, zero eclipses or short-period signals, `amp < 176 ppm, FAP = 0.999`) + `0` X-ray hits.
   - **`5129467316920818048`:** 2 TESS QLP sectors (`S4, S31`, `0.388 d` peak proven off-target blend: `SML=469 < STD=1392 < LAG=2116 ppm`) + `102` ZTF epochs (`0` dips) + GALEX AIS `NUV = 21.00 ± 0.25` (`(NUV - G)_0 = 7.40`, normal K-giant photosphere) + `0` X-ray hits.

---

## 7. Mandatory Remediation Checklist Before Any Publication

1. **DELETE ALL 6 SCOOPED TRACK 1A CANDIDATES** (`1518135183809719552`, `6469123725996992640`, `6303664161071398272`, `5781553883439521664`, `1796173125828371712`, `3580041436638983936`) from any "unpublished discovery" list. Credit `Scholz (2024, arXiv:2402.10714)`, `Devine (2026, zenodo:24904827 & 24903799)`, `AS-018 (zenodo:25017533)`, and `zenodo:25243620` explicitly. Do **not** claim `6353522065588675200` as an unbound HVS until ground-based RV + $\log g$ spectroscopy is obtained.
2. **REFRAME TRACK 1B & 1C STRICTLY AS INDEPENDENT REPLICATIONS** of `zenodo:24904827` (2026-12-06), which already published the deeper DR4 D6 null, the `BD+10° 2179` (`DN Leo`) EHe RVS kill, and the 6/6 ZP refutation of `zenodo:24772311`.
3. **RETRACT BOTH CORE CLAIMS OF TRACK 2 ("CLASS III DARK NS" AND "THICK-DISK NATAL KICK"):**
   - Replace [`make_figures.py`](./code/wave7/track7B/make_figures.py#L418-L419)'s erroneous main-sequence Class III line with the exact luminosity-dependent **Red-Giant $A_{\mathrm{III}}(M_1, L_1) \approx 0.85\text{--}0.96$** boundary, and stop citing GAMS DR4's MS-only `p_tr` on red giants.
   - Replace cherry-picked StarHorse21 photometric metallicities with **LAMOST DR7 AFGK (`[Fe/H] = -1.23 ± 0.03` on `KIC 7058977`)** and **Gaia DR4 GSP-Spec (`-0.99` to `-1.48`)**, acknowledging that all surviving systems are **metal-poor halo / GSE / Thamnos binaries** requiring no natal kick.
   - Kill `6076116553213724800`, `4371792406819129600`, and `6156833664607459328` (remove hardcoded fake StarHorse21 distances and missed-`SB1` bugs in `recompute_final_orbits.py`).
   - Re-classify the remaining **5 novel, clean halo binary follow-up targets** (`4247800622296689536`, `2078454800487637888`, `5129467316920818048`, `3749864688336487680`, and MS heavy-WD candidate `5589790160681658112`) strictly as **spectroscopic follow-up candidates** (massive WD / NS / hierarchical MS+MS triple) pending high-resolution multi-epoch optical spectroscopy (to measure exact $M_1$, $[\mathrm{Fe/H}]$, $[\alpha/\mathrm{Fe}]$, check for SB2/SB3 inner-binary lines, and refine $K_1, e$ over full orbits).

---

## 8. Reproducibility & Verification Scripts Created

All zero-trust verification scripts and live archive caches reside in [`code/wave7/redteam_7B/`](./code/wave7/redteam_7B):
- [`step1_local_audit.py`](./code/wave7/redteam_7B/step1_local_audit.py), [`step1b_offline_forensics.py`](./code/wave7/redteam_7B/step1b_offline_forensics.py), [`step1c_epoch_ast_and_d6.py`](./code/wave7/redteam_7B/step1c_epoch_ast_and_d6.py) — Local NSS/RVS/GAMS/epoch forensics.
- [`step2_fast_novelty_and_zp.py`](./code/wave7/redteam_7B/step2_fast_novelty_and_zp.py), [`step3_live_gaia_tap.py`](./code/wave7/redteam_7B/step3_live_gaia_tap.py), [`step4b_kepler_ap_rvs_and_sed.py`](./code/wave7/redteam_7B/step4b_kepler_ap_rvs_and_sed.py) — Live ESA Gaia DR4/DR3 TAP (`4,996` AGN ZP proof, `10"` crowding, `ap_xp`, `ap_chem`, `nss_multiplicity`), VizieR (31 catalogs), ZTF, direct Kepler archive, and LAMOST DR7 AFGK.
- [`step5_track1_bayesian_kill.py`](./code/wave7/redteam_7B/step5_track1_bayesian_kill.py) & [`step6_track2_triple_and_kick_kill.py`](./code/wave7/redteam_7B/step6_track2_triple_and_kick_kill.py) — 3-potential Bayesian distance MC, subdwarf kill test, exact Red-Giant Shahaf+2019 AMRF boundary, and GSE/halo kinematics audit.
- [`step7_final_live_kills.py`](./code/wave7/redteam_7B/step7_final_live_kills.py), [`step8_lightcurve_and_sed_audit.py`](./code/wave7/redteam_7B/step8_lightcurve_and_sed_audit.py), [`step8b_tess_sector_forensics.py`](./code/wave7/redteam_7B/step8b_tess_sector_forensics.py), [`step9_extract_scoop_receipts.py`](./code/wave7/redteam_7B/step9_extract_scoop_receipts.py), [`step10a_qlp_aperture_check.py`](./code/wave7/redteam_7B/step10a_qlp_aperture_check.py), [`step12_scholz2024_and_compendium_rows.py`](./code/wave7/redteam_7B/step12_scholz2024_and_compendium_rows.py), [`step13_skydex_ouranos_and_hvs_pages.py`](./code/wave7/redteam_7B/step13_skydex_ouranos_and_hvs_pages.py) — Deep Zenodo/arXiv/Scholz2024/OURANOS v8.1/Skydex full-text anti-scoop greps, TESS QLP 15-sector light-curve + multi-aperture blend tests, and `gaiadr4.ap_rvs` quality-flag audit.
