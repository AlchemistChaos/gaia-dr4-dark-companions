> **Historical Record Notice (`v1.5.2`):** The Neil Gehrels *Swift* Observatory ended science operations on 2026-10-23 and re-entered Earth's atmosphere on 2026-11-04. Future space-UV follow-up notes below have been updated accordingly; archival *Swift* `2SXPS` upper limits remain valid.

# Wave 7 — Track 7A Hostile Red-Team Murder Board Verdict

**Audit Scope:** Zero-trust adversarial audit of [`wave7_track7A.md`](./research/wave7_track7A.md) and all scripts/outputs in [`code/wave7/track7A/`](./code/wave7/track7A/)  
**Audit Date:** 2026-12-19 / 2026-12-20 UTC  
**Red-Team Workspace:** [`code/wave7/redteam_7A/`](./code/wave7/redteam_7A/) (`4.5 MB` disk footprint; `< 105 MB` cumulative network downloads; **`$0.00` paid API spend**)  
**Targets Audited:** All `4` surviving finalists (`3263540627968122368`, `5541065715218509952`, `1349343072157497984`, `244733803536590336`), plus quarantined control `3409965993053229952`, self-killed `1688224242443721600`, and Track 7A's overall null/quarantine/vetting claims.

---

## 1. Executive Murder-Board Ruling (Zero Hype)

**HEADLINE VERDICT: ZERO OF TRACK 7A's FOUR SURVIVING FINALISTS ARE `PASS_PUBLISHABLE` AS CONFIRMED HEAVY-NS OR MASS-GAP DARK REMNANTS.**

Track 7A executed an admirably disciplined culling of BH3-scale false positives and correctly used calibrated Gaia DR4 `ap_rvs` parameters, valid AGIS-rejected transit clipping, and clean coordinate/sign conventions. **However, every single surviving dark-remnant claim collapses under prior-free profile-likelihood testing, joint dynamical+photometric twin-binary fitting, and multi-archive live forensics:**

1. **`GOLD #1` (`3263540627968122368`) $\to$ `DOWNGRADE_CANDIDATE` (STRIP `GOLD` BADGE):** Track 7A's headline mass $M_2 = 2.06\,[1.44\text{–}3.41]\,M_\odot$ is **prior-inflated** by open-orbit phase-space volume and an uncorrected `step5a` parallax bug. The true prior-free MAP is $M_2 = 1.693\,M_\odot$ ($P = 8.96\,\mathrm{yr}$), and the **exact prior-free profile-likelihood lower bounds drop BELOW the Chandrasekhar limit**: $M_2 \ge 1.255\,M_\odot$ ($2\sigma$) and $M_2 \ge 1.106\,M_\odot$ ($3\sigma$) at $M_1 = 1.00\,M_\odot$ — and **$M_2 \ge 1.145\,M_\odot$ ($2\sigma$) / $1.005\,M_\odot$ ($3\sigma$)** at $M_1 = 0.82\,M_\odot$ (ancient halo turnoff floor). Both a **single $1.15\text{–}1.35\,M_\odot$ white dwarf** ($\Delta\chi^2 = 1.1\text{–}5.4$) AND a **metal-poor ($[\mathrm{Fe/H}] = -0.55$) $0.70+0.70$ to $0.75+0.75\,M_\odot$ compact MS+MS inner binary** ($\Delta\chi^2_{\rm dyn} = +1.19\text{ to }+2.43$, $FUV = 26.1\text{–}28.0 \gg 22.2$, $|\Delta u| \le 0.12$, $|\Delta NUV| \le 0.32$) fit the ENTIRE joint astrometric + RV + 23-band FUV–W3 dataset within $1.1\text{–}1.6\sigma$! We also caught a **missed 2015-01-30 LAMOST DR7 LRS spectrum (`ObsID 307911001`)** that Track 7A claimed did not exist, plus a silently omitted `-0.44 mag` NUV residual in Track 7A's own JSON.
2. **`SILVER #1` (`5541065715218509952`) $\to$ `KILL`:** Despite a genuinely tight $7.4\,\mathrm{yr}$ orbit ($2\sigma \ge 1.59$, $3\sigma \ge 1.42\,M_\odot$ at $M_1 = 1.07$, surviving even after clipping an unflagged $+39.75\,\mathrm{km\,s^{-1}}$ RV glitch that Track 7A missed), a **luminous $1.0+1.0$ to $1.1+1.1\,M_\odot$ MS+MS inner binary fits BETTER than a dark remnant ($\Delta\chi^2_{\rm dyn} = -0.17\text{ to }-0.26$, $P(l_{\rm dyn} \ge l_{\rm twin}\mid l \ge 0) = 78.8\%$)**! Worse, live SkyMapper DR4 confirms a **$-0.98\,\mathrm{mag}$ $u$-band blue excess** ($u - v = -0.41$ across ALL THREE apertures — PSF $6.5\sigma$, 5" aperture $5.3\sigma$, Petrosian $3.2\sigma$ — while $(v-g)_0 = 2.374$ is dead-on normal for a K giant!), AND live ESA TAP caught it inside **`gaiadr4.nss_multiplicity`** paired with the $2.86''$ neighbor `5541065715212279040`, with **`16/51` (`31%`) deblended RVS transits**, `grvs_mag_amplitude_robust = 0.492 mag`, `nss_non_linear_spectro flags = 54606145481867264`, zero spectroscopy, and $b = -2.99^\circ$ heavy reddening.
3. **`SILVER #2` (`1349343072157497984`) $\to$ `DOWNGRADE_CANDIDATE`:** Ironically **dynamically stronger than GOLD #1** (spotless `0` neighbors $< 15''$, $K_{35}\,p = 0.960$, `4,389` ZTF epochs over `7.57 yr` refuting the faint `1.705 d` Gaia EP peak, and prior-free dark mass floors $2\sigma \ge 1.681 / 3\sigma \ge 1.540\,M_\odot$ at $M_1 = 1.35$, or $1.476 / 1.349\,M_\odot$ at StarHorse $M_1 = 1.02$). **However, it is unpublishable as a dark remnant** because low inclination ($i = 32.8^\circ$) yields $l_{\rm dyn}\mid_{l\ge 0} = 0.295\,[95\%: 0.629]$, allowing a **luminous $1.0+1.0$ to $1.2+1.2\,M_\odot$ MS+MS inner binary to fit BETTER than a dark remnant ($\Delta\chi^2_{\rm dyn} = -0.31\text{ to }-0.90$)** while simultaneously matching its $-0.24\,\mathrm{mag}$ `SDSS u` excess (`u_comb = 14.85–15.02` vs obs `14.95`), with zero GALEX UV coverage and a $2.2\times$ primary-mass ambiguity (`1.02` StarHorse vs `1.66` FLAME vs `2.23` FLAME_SPEC).
4. **`SILVER #3` (`244733803536590336`) $\to$ `KILL`:** **Smoking-gun luminous-companion photometric detection + failed astrometric diagnostics.** Live `V/154/sdss16` `uFlags` verify `upmag = 14.153 ± 0.020` (`psfMag_u`, identical across all 4 SDSS runs) is **completely unsaturated in $u$** and exhibits a real **`-0.41` to `-0.65 mag` blue excess** ($E(B-V) = 0.265\text{–}0.479$). At its actual `gaiadr4.ap_rvs` `mass_flame_spec = 1.14 Msun` (Track 7A inflated $M_1 = 1.35$), a **`1.20+1.20 Msun` F7V+F7V twin ($l_G = 0.065$) fits the orbit at $\Delta\chi^2_{\rm dyn} = +0.63$ ($0.8\sigma$) AND matches `SDSS u = 14.15` to `0.00 mag`!** Even a **single $1.50\text{–}1.70\,M_\odot$ F-star** fits dynamically at $\Delta\chi^2_{\rm dyn} = +3.18\text{ to }+4.55$ while matching `SDSS u = 14.15`! Compounded by an ultra-open `0.19`-cycle arc ($3\sigma$ floor $1.278\,M_\odot$ at $M_1 = 1.14$), poor `AL rchi2 = 1.96`, and a **failed $K_{35}$ scan-angle test ($p = 0.033 < 0.05$)** that Track 7A masked with a bespoke threshold override.
5. **Track 7A's Overall Null / Quarantine / Vetting Claims $\to$ `PASS_PUBLISHABLE` (for the null result & pipeline only):** All 4 surviving finalists passed our deep file-level anti-scoop firewall (`0/4` hits across `81` Gaia/DR4 Zenodo records / `132` attached files / `95.8 MB`, Skydex, GitHub `macrogrants/skydex`, GAMS DR4, Sesame, and `7` full-text Dec 2026 arXiv tarballs), `3409965993053229952` was independently verified as scooped in `10.5281/zenodo.25110127`, and Track 7A's `8` raw-epoch self-kills + `36` firewall kills solidly support a **publishable null result** on $> 5\,M_\odot$ BH3-scale BHs in Gaia DR4 acceleration tables.

### Master Red-Team Verdict Table

| Target (`int64` Gaia DR4 `source_id`) | Track 7A Claim | **Red-Team Verdict** | Live Anti-Scoop | True Dark MAP $M_2$ ($P$) | **Exact Prior-Free $M_2$ Floor ($2\sigma / 3\sigma$)** | **Best Twin MS+MS Joint Fit ($\Delta\chi^2_{\rm dyn}$ + SED)** | Decisive Failure / Caveat |
| :--- | :--- | :--- | :---: | :---: | :---: | :--- | :--- |
| **`3263540627968122368`** *(TIC 301562532)* | `GOLD #1`: $2.06\,[1.44\text{–}3.41]\,M_\odot$, $P = 10.47\,\mathrm{yr}$ | **`DOWNGRADE_CANDIDATE`** | **CLEAN** (`0` hits) | $1.693\,M_\odot$ ($8.96\,\mathrm{yr}$) | **$1.255 / 1.106\,M_\odot$** ($M_1=1.00$)<br>**$1.145 / 1.005\,M_\odot$** ($M_1=0.82$) | **`0.75+0.75` (`[Fe/H]=-0.55`): $\Delta\chi^2_{\rm dyn}=+1.19$ ($M_1=0.90$) / $+2.01$ ($M_1=1.00$)**; `FUV=26.1>>22.2`, $\Delta u=-0.12$, $\Delta NUV=-0.32$ | Prior-inflated mass; $2\sigma$ floor $< 1.4\,M_\odot$ (allows $1.15\text{–}1.35\,M_\odot$ WD **and** metal-poor $0.70\text{–}0.75\,M_\odot$ twin!); missed 2015 LAMOST spectrum |
| **`5541065715218509952`** *(TIC 134107413)* | `SILVER #1`: $2.06\,[1.67\text{–}2.70]\,M_\odot$, $P = 7.41\,\mathrm{yr}$ | **`KILL`** | **CLEAN** (`0` hits) | $2.070\,M_\odot$ ($7.43\,\mathrm{yr}$) | **$1.610 / 1.440\,M_\odot$** ($M_1=1.10$)<br>**$1.474 / 1.311\,M_\odot$** ($M_1=0.90$) | **`1.10+1.10`: $\Delta\chi^2_{\rm dyn} = \mathbf{-0.26}$** (beats dark!); $P(l\ge l_{\rm twin}\mid l\ge 0) = 78.8\%$ | Twin fits better than dark; **$-0.98\,\mathrm{mag}$ SMSS `u` excess** across all 3 apertures; in `gaiadr4.nss_multiplicity`; `31%` deblended RVS + `0.49 mag` $G_{\rm RVS}$ amp; $b=-3.0^\circ$, no spec |
| **`1349343072157497984`** *(TIC 193576480)* | `SILVER #2`: $2.18\,[1.69\text{–}2.91]\,M_\odot$, $P = 11.77\,\mathrm{yr}$ | **`DOWNGRADE_CANDIDATE`** | **CLEAN** (`0` hits) | $2.151\,M_\odot$ ($11.38\,\mathrm{yr}$) | **$1.681 / 1.540\,M_\odot$** ($M_1=1.35$)<br>**$1.476 / 1.349\,M_\odot$** ($M_1=1.02$) | **`1.10+1.10`: $\Delta\chi^2_{\rm dyn} = \mathbf{-0.31}$ ($M_1=1.35$) / $\mathbf{-0.76}$ ($M_1=1.02$)**; `1.0+1.0` matches `SDSS u=14.95` | Dynamically cleanest/highest floor, YET twin beats dark ($\Delta\chi^2 < 0$) and matches `-0.24 mag` `SDSS u` excess; $i=33^\circ$ gives $l_{95\mid l\ge 0}=0.63$; 0 GALEX; $M_1 \in [1.02, 2.23]$ |
| **`244733803536590336`** *(TIC 65573514)* | `SILVER #3`: $2.59\,[1.87\text{–}3.60]\,M_\odot$, $P = 24.74\,\mathrm{yr}$ | **`KILL`** | **CLEAN** (`0` hits) | $2.436\,M_\odot$ ($21.34\,\mathrm{yr}$) | **$1.499 / 1.278\,M_\odot$** ($M_1=1.14$)<br>**$1.628 / 1.388\,M_\odot$** ($M_1=1.35$) | **`1.20+1.20`: $\Delta\chi^2_{\rm dyn} = +0.63$**, **`u_comb = 14.15` vs obs `14.153` (`0.00 mag` match!)**; single `1.5-1.7` F-star also $\Delta\chi^2_{\rm dyn}=3.2\text{–}4.6$ | **Unsaturated `SDSS u` `-0.41..-0.65 mag` blue excess** matches `1.2+1.2` twin to `0.00 mag`; 0.19-cycle arc; `FLAME_SPEC M1=1.14` drops $3\sigma$ floor to `1.28`; `AL rchi2=1.96`; **`K35` FAILED (`p=0.033`)** |
| **`3409965993053229952`** *(Control)* | `QUARANTINED` (`10.5281/zenodo.25110127`) | **`PASS_PUBLISHABLE`** | **HIT** (`zenodo.25110127`) | — | — | — | Correctly quarantined; validated our anti-scoop pipeline |
| **Overall Null / Kill Claims** *(8 raw kills + 36 firewall kills)* | No $>5\,M_\odot$ BH3-scale BHs in DR4 acc tables | **`PASS_PUBLISHABLE`** *(null & vetting only)* | Audited | — | — | — | Self-kill of `1688224242443721600` (`P(l>=l_twin\|l>=0)=99.0%`) & 7 other kills independently confirmed |

---

## 2. Deep File-Level Live Anti-Scoop Firewall Audit (Zero Blind Spots)

Track 7A's [`step3_live_novelty_receipt.json`](./code/wave7/track7A/cache/step3_live_novelty_receipt.json) exhibited a **critical procedural blind spot**: its Zenodo query extracted only `18` IDs from metadata snippets (`size=25`, 1 page across 4 queries) and inspected attached files for only `1` record (`25110127`). Because Zenodo's search engine does **not** index `source_id`s inside `.zip`/`.tar.gz`/`.csv`/`.parquet`/`.tex`/`.pdf` payloads, we deployed an independent file-level firewall ([`rt1_deep_antiscoop.py`](./code/wave7/redteam_7A/rt1_deep_antiscoop.py) + [`rt5b_live_lc_splus_arxiv_galex.py`](./code/wave7/redteam_7A/rt5b_live_lc_splus_arxiv_galex.py), receipts in [`rt1_antiscoop_receipt.json`](./code/wave7/redteam_7A/rt1_antiscoop_receipt.json) and [`rt5b_live_lc_splus_arxiv.json`](./code/wave7/redteam_7A/rt5b_live_lc_splus_arxiv.json)):

- **Local Exclusion & DR4 Catalog Parquets (`17` catalogs):** `0 / 4` hits in `known_compact_objects.csv` (`6.87 MB`), `published_exclusions.parquet` (`995`), `bh_two_body_orbit.parquet` (`126`), `nss_two_body_orbit.parquet` (`5,901,111`), `nss_two_body_orbit_supp.parquet` (`37,603`), `nss_resolved_pair_supp.parquet` (`5,666`), `nss_multiple_orbits*.parquet`, `vari_compact_companion.parquet` (`6,224`), `spurious_signal_nss_join.parquet`, `nss_masses*.parquet`, and `unmodeled_ruwe_rv_outliers*.parquet`. All 4 (plus control & `1688`) appear in `nss_non_linear_spectro.parquet`.
- **Live Zenodo REST API (Deep File Extraction):** Collected `352` unique Oct–Dec 2026 records across 27 queries (`"Gaia DR4"`, `"nss_acceleration_astro"`, `"NssAccelerationAstro"`, `"nss_non_linear_spectro"`, acceleration/partial-orbit/mass-gap/BH/NS/OURANOS/GAMS + exact ID/TIC/2MASS individual searches + direct record `25110127`). Filtered to **`81` genuine Gaia/DR4 astronomy records** (including `10.5281/zenodo.25394787` *"Milky Way Black Holes — robust binary catalogue"*, `25331237` *"3D Architectures of Hierarchical Triple Stars from Gaia DR4"*, `25374000`, `25397634`, `25110127`), downloaded and unpacked **`132` attached `.csv/.tsv/.json/.tex/.zip/.tar.gz/.parquet/.pdf` files (`95.75 MB`)** — **ONLY `1` hit across all 6 tested IDs: our positive control `3409965993053229952` in `10.5281/zenodo.25110127` (`0 / 4` hits on surviving finalists!)**.
- **Live Skydex, GitHub `macrogrants/skydex`, & GAMS DR4 TAP:**
  - `https://skydex.org/llms.txt`: HTTP 200 (`585,373 bytes`) $\to$ **`0 / 4` hits**.
  - GitHub `macrogrants/skydex`: scanned `50` recent PRs, inspected `22` Gaia/compact-object PRs (including PR #2320 `OURANOS v8.1`) and `98` raw files $\to$ **`0 / 4` hits**.
  - Live GAMS DR4 TAP (`https://tap.gams-triage.org/tap/sync`): HTTP 200 across all `18` tables (`gams_dr4.main`, `gams_dr4.orbits`, `gams_dr4.catalog_best`, etc.) $\to$ **`0 / 4` hits**.
- **Live arXiv Full-Text E-Print Tarball Audit:** Direct alias searches returned `0 / 4` hits; furthermore, we downloaded and unpacked the full LaTeX/data e-print tarballs of the **`7` most dangerous Dec 2026 Gaia DR4 compact-object / PMA / LAMOST papers** (`2612.21716`, `2612.29369`, `2612.15890`, `2612.15148`, `2612.09953`, `2612.09854`, `2612.25937`; `135` files total) $\to$ **`0 / 4` hits**.
- **Live CfA Sesame (`vizier.cfa.harvard.edu/viz-bin/nph-sesame/-oI/SNV`):** Resolved SIMBAD/CfA cleanly (bypassing CDS 404): `1349343072157497984` and `244733803536590336` are plain `*` (ordinary stars with only Gaia DR2 RV bibcode `2018yCat.1345....0G`); `3263540627968122368` and `5541065715218509952` have zero SIMBAD entries (`1688224242443721600` is `RG*`, APOGEE `2020AJ....160..120J`).

**Anti-Scoop Conclusion:** All 4 finalists are genuinely **unscooped as of 2026-12-20 UTC**, though Track 7A must adopt file-level Zenodo/arXiv tarball auditing before any future publication.

---

## 3. Calibrated Gaia DR4 Parameters, Crowding Flags & Archival RV Treasure Hunt

Live ESA Gaia DR4 + DR3 TAP and VizieR/ESO/SDSS/DESI queries ([`rt2_dr4_tap_and_archival_rvs.py`](./code/wave7/redteam_7A/rt2_dr4_tap_and_archival_rvs.py), [`rt2_dr4_and_multiarchive.json`](./code/wave7/redteam_7A/rt2_dr4_and_multiarchive.json)) uncovered **four critical discrepancies** missed or glossed over by Track 7A:

### 3.1 Calibrated vs. Uncalibrated `gaiadr4.ap_rvs`, `ap_xp`, and `StarHorse` Primary Masses

| Target | `ap_rvs` Raw (`Teff / logg / [M/H]`) | `ap_rvs` **Calibrated** (`Teff / logg / [M/H] / [α/Fe]`) | `ap_rvs` `mass_flame_spec` | `ap_xp` `mass_flame` | `StarHorse EDR3` `mass50` (`[p16–p84]`) | Track 7A Prior $M_1$ | Audit Finding |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **`3263540627968122368`** | `5275 / 3.18 / -0.43` | `5261 / 3.02 / -0.55 / +0.18` | `1.258 [1.20–1.33]` (`R=4.16`, `age=3.75 Gyr`) | `1.434 [1.34–1.61]` (`R=4.79`, `ag=0.32`) | `1.097 [0.90–1.29]` (`Teff=5063`, `logg=3.06`) | `1.00 ± 0.12` | Track 7A properly used calibrated `ap_rvs`. However, ancient halo/thick-disk kinematics (`v_pec=142.5`, `|W|=98.9`, `[α/Fe]=+0.18`) physically demand $\tau \approx 9\text{–}12\,\mathrm{Gyr} \implies M_1 \approx 0.82\text{–}0.95\,M_\odot$ (spectroscopic gravity mass `0.87 Msun`), lower than `FLAME_SPEC = 1.26`! |
| **`5541065715218509952`** | *(absent)* | *(absent)* | *(absent)* | `1.072 [1.02–1.13]` (`R=10.90`, `ag=2.37`) | `1.125 [1.03–1.37]` (`Teff=4640–4800`) | `1.10 ± 0.15` | **Zero spectroscopy** (`ap_rvs` absent; DR3 `mass_flame` was `2.80 Msun`!). Pure photometric `M1` at `A_G = 2.37` is fragile. |
| **`1349343072157497984`** | `4571 / 2.55 / +0.20` | `4672 / 2.52 / +0.13 / +0.05` | **`2.232 [2.15–2.34]`** (`R=10.94`, `age=0.97 Gyr`) | **`1.662 [1.52–2.01]`** (`R=9.50`, `ag=0.33`) | **`1.015 [0.97–1.48]`** (`logg=2.39`) | `1.35 ± 0.25` | **Huge $2.2\times$ `M1` uncertainty (`1.02` vs `2.23`)!** If `M1=1.66–2.23`, system is young (`1–2.4 Gyr`) $\implies$ zero evolutionary cap on a `1.1+1.1` twin! If `M1=1.02`, dark mass drops (`2σ >= 1.48, 3σ >= 1.35`). |
| **`244733803536590336`** | `4580 / 2.01 / -0.05` | `4680 / 2.46 / -0.09 / -0.01` | **`1.137 [1.10–1.18]`** (`R=12.40`, `age=7.92 Gyr`) | **`1.190 [1.04–1.35]`** (`R=9.84`, `ag=1.00`) | `1.571 [1.04–2.51]` (`AV=1.01`) | **`1.35 ± 0.25`** | **Track 7A inflated $M_1$ by `+19%` above BOTH Gaia `FLAME_SPEC` (`1.14`) and `FLAME` (`1.19`)!** Using `M1=1.14` drops $3\sigma$ floor to `1.28 Msun`. |

### 3.2 Archival RV Treasure Hunt & Missed External Data
1. **GOLD #1 (`3263540627968122368`) — MISSED `LAMOST DR7 LRS` SPECTRUM + `TYCHO-2`:**
   - Track 7A falsely stated *"no archival APOGEE/LAMOST/GALAH/RAVE spectra exist yet"* (`wave7_track7A.md` line 104) because `step4b` only queried `V/156/dr7slrs` (AFGK parameters) instead of `V/156/dr7lrs`.
   - Live VizieR `V/156/dr7lrs` returned **`ObsID 307911001` (`Obs.Date = 2015-01-30`, `MJD = 57052` = `2015.079`, `subClass = F9`, `snrg = 11.0`, `snrr = 18.5`, `z = +0.00051148 ± 0.00000686` $\to$ `cz_raw = +153.34 ± 2.06 km/s`)**. Applying the standard LAMOST LRS-to-Gaia zero-point offset (`+5.3 km/s`) gives **`+158.6 ± 2.5 km/s`**, consistent within `1.1σ` with bracketing Gaia DR4 RVs (`2014.991`: `+163.6 ± 1.4`, `2015.125`: `+161.1 ± 1.4 km/s`, only 16 days later!). While it sits inside the DR4 baseline and does not break the open-orbit degeneracy, it confirms the Gaia RV scale and warm subgiant class (`F9`), and proves Track 7A missed an archival spectrum.
   - Zero APOGEE, RAVE, GALAH, Gaia-ESO, DESI, or KOA hits exist for any of the 4 finalists (SDSS SkyServer and ESO TAP timed out, though GOLD #1 is too bright at $G = 11.88$ for SDSS optical fibers).
   - **Tycho-2 (`I/259/tyc2`) 26-year Proper Motion Anomaly (1991 $\to$ 2017.5):**
     - `3263540627968122368` (`TYC 4716-874-1`): long-term TG PM `(-1.64 ± 3.32, -1.55 ± 3.93)` vs DR4 `(+3.36, -6.16)` (`1.91σ` PMA, consistent with orbital motion `b4_pm = (+2.06, -6.00)` within `1.6σ`).
     - `1349343072157497984` (`TYC 3100-1113-1`): TG PM `(-3.58 ± 3.79, -4.56 ± 3.53)` vs DR4 `(-5.70, -4.28)` (`0.56σ`).
     - `244733803536590336` (`TYC 3313-744-1`): TG PM `(+4.84 ± 2.09, -7.51 ± 2.28)` vs DR4 `(+8.45, -6.61)` (`1.77σ` PMA, consistent with `b4_pm = (+6.39, -4.53)` within `1.5σ`).
2. **SILVER #3 (`244733803536590336`) — `LAMOST DR7 MRS` Adds Zero Baseline:**
   - All `16` LAMOST MRS rows come from just `2` nights (`2017-12-02` and `2017-12-31`, `MJD 58089` & `58118`), squarely **inside** Gaia's `2015.02–2019.72` RV window (adding `0.00 yr` of baseline!). Removing LAMOST MRS (`gaia_only_no_archival_rv`) leaves the orbit unchanged ($P = 23.36\,\mathrm{yr}, M_2 = 2.55\,M_\odot$, RV RMS improves from `0.59` to `0.42 km/s`).

---

## 4. Zero-Trust Raw-Epoch Orbital & Prior-Free Profile-Likelihood Kill Tests

Using completely independent code ([`rt3_raw_epoch_and_profile_kill.py`](./code/wave7/redteam_7A/rt3_raw_epoch_and_profile_kill.py), [`rt4_sed_metalpoor_and_twins.py`](./code/wave7/redteam_7A/rt4_sed_metalpoor_and_twins.py), [`rt6_joint_hypothesis_verdicts.py`](./code/wave7/redteam_7A/rt6_joint_hypothesis_verdicts.py)), we first verified every astrometric convention and outlier decision, then ran **continuation-seeded, prior-free profile-likelihood scans** over fixed $P$ and fixed $M_2$ (dark $l=0$, physical free light $l \ge 0$, single MS, and twin MS+MS).

### 4.1 Raw-Epoch Provenance, Signs & Outlier Autopsy
- **Exact Sign & Unit Match Verified:** Our independent 9-parameter AL polynomial fits on raw `EpochAstrometryGoldenSample` matched live ESA `gaiadr4.nss_acceleration_astro` to `0.2–0.4%` across every component:
  - GOLD #1: `9p = (-0.5382, -0.4220, -0.2754, +0.1032)`, `plx = 0.9221` vs ESA `(-0.5371, -0.4227, -0.2739, +0.1044)`, `plx = 0.9202`.
  - SILVER #2: `9p = (-0.3620, +0.4199, +0.2033, +0.1444)`, `plx = 0.6445` vs ESA `(-0.3606, +0.4186, +0.2025, +0.1471)`, `plx = 0.6416`.
  - SILVER #3: `9p = (+0.0834, -0.4932, -0.2332, +0.0494)`, `plx = 1.0518` vs ESA `(+0.0849, -0.4954, -0.2266, +0.0521)`, `plx = 1.0477`.
  - SILVER #1 (absent from `nss_acc`): `9p` confirms `plx_raw = 0.3449` ($\implies \varpi_{\rm zp} = 0.4132\,\mathrm{mas}$), proving Gaia's 5p catalog parallax (`0.4175`) was biased by $+0.072\,\mathrm{mas}$ from orbital leakage.
- **AL Clipped Transits Verified Legitimate:** Every single clipped AL transit across all 4 targets (`2014.688` on GOLD #1, `2018.096` on SILVER #1, `2014.725` on SILVER #2, `2015.052` on SILVER #3) had **`n_ccd_used_agis = 0`** (rejected by Gaia's own AGIS pipeline and only present due to `datalink_fetch.py`'s `finite` fallback!), plus 1 `multipeak=True` transit (`2017.624`) on SILVER #1.
- **SILVER #1 Unclipped `+39.75 km/s` RV Glitch Caught:** Track 7A's `rv_outlier_probability < 0.25` filter failed to reject epoch `2017.3487` (`RV = +39.75 ± 6.44 km/s`, `prob = 0.12`), a **$5.5\sigma$ outlier** surrounded by `-4` to `+9 km/s` epochs! Clipping that 1 glitch (`n_rv = 37`) collapses `chi2_rv` from **`59.1 -> 27.74`** (`rchi2 = 0.87`), while keeping the orbit at $M_2 = 2.00\,M_\odot$ ($2\sigma \ge 1.60$, $3\sigma \ge 1.43\,M_\odot$).
- **Post-Orbit RV-Residual Lomb-Scargle (Inner-Binary Wobble Check):** Zero decisive high-amplitude short-period RV signals on the primaries (`GOLD #1`: best `P = 0.70 d`, `FAP = 0.012`, `max_res = 4.5 km/s`; `SILVER #1`: `P = 4.66 d`, `FAP = 0.18`; `SILVER #2`: `P = 1.62 d`, `FAP = 0.016`; `SILVER #3`: `P = 0.65 d`, `FAP = 0.006`, `max_res = 0.93 km/s` — note inner-binary wobble lives on the *companion*, not the outer primary!).

### 4.2 Devastating Finding: Prior-Free Profile-Likelihood Floors vs. Track 7A's Prior-Inflated MCMC

**Complete Prior-Free Dark Profile-Likelihood Table (`Δχ²` vs. Global Minimum):**

| Target | Fixed $M_1$ [$M_\odot$] | $\chi^2_{\min}$ | **$P$ Floor ($2\sigma / 3\sigma$)** | **$M_2$ Floor ($2\sigma / 3\sigma$)** | $\Delta\chi^2$ at $M_2 = 1.0$ | $\Delta\chi^2$ at $1.2$ | $\Delta\chi^2$ at $1.4$ | $\Delta\chi^2$ at $1.6$ | $\Delta\chi^2$ at $1.8$ | $\Delta\chi^2$ at $2.0$ | $\Delta\chi^2$ at $2.5$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **GOLD #1** `326354...` | **`0.82`** *(halo floor)* | `123.47` | — | **`1.145 / 1.005`** | `+9.2` | **`+2.6`** | **`+0.3`** | **`+0.0`** | `+0.5` | `+1.4` | `+4.0` |
| **GOLD #1** `326354...` | **`0.90`** *(grav/turnoff)* | `123.45` | — | **`1.191 / 1.056`** | `+11.7` | **`+3.7`** | **`+0.7`** | **`+0.0`** | `+0.3` | `+1.1` | `+3.6` |
| **GOLD #1** `326354...` | **`1.00`** *(T7A prior)* | `123.45` | **`7.43 / 6.96 yr`** | **`1.255 / 1.106`** | `+15.2` | `+5.4` | **`+1.4`** | **`+0.1`** | **`+0.1`** | `+0.7` | `+3.1` |
| **GOLD #1** `326354...` | `1.26` *(FLAME_SPEC)* | `123.50` | — | `1.395 / 1.242` | `+25.9` | `+10.8` | `+3.9` | `+0.9` | `+0.0` | `+0.1` | `+2.0` |
| **SILVER #1** `554106...` | `0.90` *(low floor)* | `147.53` | — | `1.474 / 1.311` | `+30.2` | `+14.3` | `+5.8` | `+1.7` | `+0.1` | `+0.0` | `+3.2` |
| **SILVER #1** `554106...` | `1.07` *(FLAME)* | `147.44` | — | `1.592 / 1.422` | `+40.5` | `+20.8` | `+9.8` | `+3.8` | `+0.9` | `+0.0` | `+2.0` |
| **SILVER #1** `554106...` | `1.10` *(T7A prior)* | `147.47` | `6.32 / 5.97 yr` | `1.610 / 1.440` | `+42.3` | `+22.0` | `+10.5` | `+4.2` | `+1.1` | `+0.0` | `+1.8` |
| **SILVER #2** `134934...` | `0.95` *(low floor)* | `103.51` | — | `1.432 / 1.300` | `+42.9` | `+15.9` | `+4.8` | `+1.0` | `+0.0` | `+0.2` | `+2.6` |
| **SILVER #2** `134934...` | **`1.02`** *(StarHorse)* | `103.55` | — | **`1.476 / 1.349`** | `+50.4` | `+19.6` | `+6.4` | `+1.5` | `+0.1` | `+0.0` | `+2.2` |
| **SILVER #2** `134934...` | **`1.35`** *(T7A prior)* | `103.49` | **`8.81 / 8.15 yr`** | **`1.681 / 1.540`** | `+92.8` | `+41.9` | `+17.6` | `+6.3` | `+1.8` | `+0.2` | `+0.8` |
| **SILVER #2** `134934...` | `1.66` *(FLAME)* | `103.62` | — | `1.863 / 1.696` | `+143.1` | `+68.9` | `+32.8` | `+14.2` | `+5.2` | `+1.4` | `+0.0` |
| **SILVER #3** `244733...` | `0.95` *(low floor)* | `96.73` | — | `1.384 / 1.173` | `+17.0` | `+8.0` | `+3.7` | `+1.6` | `+0.6` | `+0.1` | `+0.2` |
| **SILVER #3** `244733...` | **`1.14`** *(FLAME_SPEC)* | `96.77` | — | **`1.499 / 1.278`** | `+23.8` | `+11.7` | `+5.8` | `+2.7` | `+1.1` | `+0.3` | `+0.0` |
| **SILVER #3** `244733...` | `1.35` *(T7A prior)* | `96.73` | `11.32 / 9.27 yr` | `1.628 / 1.388` | `+32.7` | `+16.6` | `+8.6` | `+4.4` | `+2.1` | `+0.9` | `+0.0` |

**Three Structural MCMC Bugs Exposed in [`step5d_converged_mcmc_and_bootstrap.py`](./code/wave7/track7A/step5d_converged_mcmc_and_bootstrap.py):**
1. **Why Track 7A's GOLD #1 `M2` jumped from MAP `1.63–1.69 Msun` to `2.06 [1.44–3.41] Msun`:** Open-orbit `(P, e, tp)` degeneracy volume expands dramatically toward long $P$ (`10–16 yr`) under a log-uniform $P$ prior, AND the free astrometric jitter parameter `sig_al` (`8.5–20 uas`) absorbs the mild curvature penalty at long $P$, shifting posterior mass upward. Importance reweighting Track 7A's own saved chain under $\pi(P) \propto P^{-2}\pi(M_2) \propto M_2^{-2.35}$ pulls GOLD #1's median down from `2.06 -> 1.84 [1.36–2.83] Msun`, and under prior-free likelihood the MAP is **`1.69 Msun`** with **`Δχ²(1.40) = +1.4` (`1.2σ`)**!
2. **Double-Counting Phase Wall (`abs(phi_p) <= 0.75`):** Allowing $|\phi_p| \le 0.75$ spans `1.5` orbital cycles instead of `1.0`, double-counting phase regions `[0.25, 0.75]` and `[-0.75, -0.25]`! In Track 7A's saved dark chains, **`99.93%`** of GOLD #1 samples, **`90.0%`** of SILVER #1 samples, and **`100.0%`** of SILVER #2 samples sat at $|\phi_p| > 0.50$.
3. **Unphysical Negative-Light Prior (`l_dyn >= -0.20`) Artificially Suppressing Twin Compatibility:** Allowing `26–36%` of free-light MCMC posterior mass in unphysical negative light (`l_dyn < 0`) systematically understated `P_post(l_dyn >= l_twin)`. Conditioning on physical $l_{\rm dyn} \ge 0$ raises solar-metallicity twin compatibility to **`23.4%`** (GOLD #1), **`78.8%`** (SILVER #1), **`11.7%`** (SILVER #2), **`56.2%`** (SILVER #3), and **`99.0%`** (`1688224242443721600`)!
4. **Plot Mislabeling Bug in [`step6_make_plots.py`](./code/wave7/track7A/step6_make_plots.py):** Line 338 plots the GOLD #1 MAP curve (`P = 9.27 yr, M2 = 1.63 Msun`) while labeling the legend `"MAP Orbit (P=10.47 yr)"` (the MCMC median!); line 547 repeats the same error on SILVER #3 (`19.13 yr` plotted as `24.74 yr`).

---

## 5. Hostile Real-Color SED, Metal-Poor Isochrone & Joint Twin MS+MS Kill Tests

Track 7A's [`step5e_2d_sed_forensics.py`](./code/wave7/track7A/step5e_2d_sed_forensics.py) suffered from **three major methodological flaws**:
1. Fitting `R1` and `E(B-V)` with a **Planck blackbody** instead of real stellar atmospheres systematically inflated `E(B-V)` **above the total Galactic S&F dust column** (`0.091` vs `0.0675` on GOLD #1; `0.080` vs `0.0331` on SILVER #2)!
2. Evaluating `self_consistent_m2` via a broken **astrometry-only** loop (`alpha * a1(M2_sc) = a1(M2_dark)`) falsely labeled `twin_MSMS_at_M2med` as `"SELF_CONSISTENT_IMPOSSIBLE(l_G>=q)"` on **ALL FOUR finalists** even when $l_G$ was only `0.03–0.14` and $q \approx 1.7\text{–}2.0$! When we instead fold the exact physical light ratio $l_{\rm twin}(M_2, [\mathrm{Fe/H}])$ directly into the joint AL+RV likelihood, **twins fit effortlessly (and beat dark companions on SILVER #1 and SILVER #2!)**.
3. Ignoring GOLD #1's true metallicity (**$[\mathrm{Fe/H}] = -0.55$, $[\alpha/\mathrm{Fe}] = +0.18$**) for BOTH the primary's `(NUV-V)_0` line-blanketing shift AND the coeval twin's MIST/Dartmouth luminosity & $T_{\rm eff}$!

### 5.1 GOLD #1 (`3263540627968122368`): GALEX FUV Verified, Single-MS Dead, Yet Metal-Poor `0.70–0.75` Twin Survives Cleanly!
- **UV & Blue Photometry Verified Clean:**
  - Live MAST CAOM verified that GALEX MIS FUV tile `3786051879515979776` (`FUV = 2,916.2 s`, `NUV = 4,607.25 s`) sits at **`0.3933°` from tile center** (comfortably inside GALEX's clean `0.55°` FOV radius!), and tile `3786122248260157440` (`FUV = 2,444.6 s`) sits at `0.5186°`. Thus **`FUV > 22.2 AB` is 100% genuine!**
  - Live `V/154/sdss16` `uFlags` confirm `SDSS upmag = 14.272 ± 0.012` is **unsaturated in $u$** (only `g, r, i, z` are saturated), tightly matching `SMSS4 uPSF = 14.241 ± 0.014` (`Ngoodu = 8`, `flagsu = 0`, `chi2PSF = 0.85`) and unsaturated Gaia `XP_SYNTH_PHOT` `u = 14.314`.
  - At the true Galactic column $E(B-V)_{\rm SF} = 0.0675$: $(B-V)_0 = 0.826$, $(V-K_s)_0 = 2.202$, $(u-g)_0 = 1.657$, $(NUV-V)_0 = 6.190$. Accounting for the `-0.75 mag` metal-poor NUV blanketing shift at $[\mathrm{Fe/H}] = -0.55$ eliminates the `-0.44 mag` NUV excess that Track 7A's own JSON showed (and silently omitted from `wave7_track7A.md`!).
- **Single-MS Companion Truly Obliterated:** Even at the $2\sigma$ mass floor (`M2 = 1.25 Msun`), a single MS star is crushed by **`Δχ²_dyn = +47.0` ($M_1 = 1.0$) / `+34.2` ($M_1 = 0.90$)** (and `+104` to `+143` at `[Fe/H] = -0.55`!) AND predicts `NUV_comb = 17.36` vs obs `18.67` (`-1.31 mag` violation).
- **Lethal Loophole — Coeval Metal-Poor (`[Fe/H] = -0.55`) Compact MS+MS Twin Survives at `< 1.5σ`!**
  - At true `[Fe/H] = -0.55`, MS stars are `+450–600 K` hotter and `0.6–0.8 mag` brighter than solar-metallicity stars. This **kills** heavy metal-poor twins $\ge 0.85+0.85\,M_\odot$ (`Δχ²_dyn = +6.7` to `+51.5`, `ΔNUV = -1.66` to `-2.41 mag`, `FUV <= 22.1`).
  - **HOWEVER**, because the prior-free mass floor is `1.15–1.26 Msun`, a **metal-poor `0.70+0.70` ($1.40\,M_\odot$) or `0.75+0.75` ($1.50\,M_\odot$) inner binary** fits EVERY observable simultaneously:
    - `0.70+0.70 Msun` (`Teff = 5120 K, l_G = 0.039`): **`Δχ²_dyn = +1.46` ($M_1 = 0.90$) / `+2.43` ($M_1 = 1.00$)**, `u_comb = 14.21` (`Δu = -0.06`), `NUV_comb = 18.52` (`ΔNUV = -0.15`), **`FUV = 27.95 >> 22.2`**!
    - `0.75+0.75 Msun` (`Teff = 5450 K, l_G = 0.067` — identical to `l_dyn = +0.067`!): **`Δχ²_dyn = +1.19` ($M_1 = 0.90$) / `+2.01` ($M_1 = 1.00$)**, `u_comb = 14.15` (`Δu = -0.12`), `NUV_comb = 18.36` (`ΔNUV = -0.32`), **`FUV = 26.12 >> 22.2`**!
    - `0.80+0.80 Msun` (`Teff = 5800 K, l_G = 0.117`): `Δχ²_dyn = +1.92` ($M_1 = 0.90$) / `+2.92` ($M_1 = 1.00$), `FUV = 24.19 > 22.2` (only `ΔNUV = -0.77` begins creating `~2.5σ` NUV tension).

### 5.2 SILVER #3 (`244733803536590336`): Unsaturated `SDSS u` Blue Excess Proves a Luminous Companion!
- Clean Gaia XP + 2MASS colors give empirical $E(B-V) = 0.265 \pm 0.025$ (vs Gaia `ap_xp` `0.365` and total Galactic S&F `0.479`).
- Live `V/154/sdss16` `uFlags` prove `upmag = 14.153 ± 0.020` is **unsaturated in $u$** (identical across all 4 SDSS runs), yielding a real **`-0.41` (`E(B-V)=0.265`) to `-0.48` (`0.325`) to `-0.65 mag` (`0.479`) `SDSS u` blue excess** over a `4680 K, [Fe/H] = -0.09` K1III giant (`(u-g)_0 ≈ 2.55`).
- At Gaia's `FLAME_SPEC` mass `M1 = 1.14 Msun`:
  - **`1.20+1.20 Msun` F7V+F7V twin (`l_G = 0.065`)**: **`Δχ²_dyn = +0.63` (`0.8σ`), $P = 23.0\,\mathrm{yr}$**, AND **`u_comb = 14.15` (`E(B-V)=0.265`) / `14.28` (`0.325`) — EXACT `0.00 mag` MATCH TO OBSERVED `14.153`!**
  - **`1.30+1.30 Msun` twin (`l_G = 0.094`)**: **`Δχ²_dyn = +1.28` (`1.1σ`)**, **`u_comb = 14.11` (`0.325`)**!
  - **Even a single `1.50–1.70 Msun` F-star (`l_G = 0.08–0.13`)**: **`Δχ²_dyn = +3.18` to `+4.55` (`1.8–2.1σ`)** AND **`u_comb = 13.90–14.13` (`0.325`)**!
- **KILL confirmed:** A dark companion fails `SDSS u` by `0.41–0.65 mag`, while a luminous `1.2+1.2 Msun` inner F-star binary explains BOTH the orbit and the `u`-band photometry simultaneously!

### 5.3 SILVER #1 (`5541065715218509952`) & SILVER #2 (`1349343072157497984`): Twins Fit BETTER Than Dark Companions!
- **SILVER #1 (`5541065715218509952`):**
  - Joint AL+RV fit with physical twin light: **`1.00+1.00` (`l_G = 0.030`) gives `Δχ²_dyn = -0.17`**, **`1.10+1.10` (`l_G = 0.050`) gives `Δχ²_dyn = -0.26`**, **`1.20+1.20` (`l_G = 0.078`) gives `Δχ²_dyn = +0.50`** — a twin MS+MS inner binary literally fits the astrometry+RVs **better** than a dark remnant!
  - Live SkyMapper DR4 shows `(v - g)_0 = +2.374` (dead-on normal `4710 K` K-giant at `E(B-V) = 0.90`), while **`(u - g)_0 = +1.668` is `-0.99 mag` too bright in `u`** and `u - v = -0.41` holds consistently across PSF (`-0.409 ± 0.090`), 5" aperture (`-0.403 ± 0.179`), and Petrosian (`-0.414 ± 0.303`) magnitudes!
- **SILVER #2 (`1349343072157497984`):**
  - Joint AL+RV fit with physical twin light: at `M1 = 1.35`, **`1.00+1.00` gives `Δχ²_dyn = +0.63`**, **`1.10+1.10` gives `-0.31`**, **`1.20+1.20` gives `-0.90`**; at StarHorse `M1 = 1.02`, **`0.90+0.90` gives `+0.08`**, **`1.00+1.00` gives `-0.53`**, **`1.10+1.10` gives `-0.76`**!
  - Unsaturated `SDSS upmag = 14.947` (`Gaia XP u = 14.954`) at true `E(B-V)_SF = 0.0331` gives `(u - g)_0 = 2.410` (`-0.24 mag` blue excess vs `[Fe/H] = +0.13` K1III `2.65`), matched dead-on by a **`0.95+0.95` (`u_comb = 15.02`) to `1.05+1.05 Msun` (`u_comb = 14.85`) twin**, with **zero GALEX UV coverage**!

---

## 6. Live Multi-Survey Light Curves, Crowding, SB2 & X-Ray Impostor Audit

Using [`rt2_dr4_tap_and_archival_rvs.py`](./code/wave7/redteam_7A/rt2_dr4_tap_and_archival_rvs.py), [`rt5b_live_lc_splus_arxiv_galex.py`](./code/wave7/redteam_7A/rt5b_live_lc_splus_arxiv_galex.py), [`rt5d_tess_silver12_fast.py`](./code/wave7/redteam_7A/rt5d_tess_silver12_fast.py), and [`rt5e_tess_silver2.py`](./code/wave7/redteam_7A/rt5e_tess_silver2.py):

| Target | IRSA ZTF Light Curve | MAST TESS Light Curves *(New Red-Team Pulls!)* | Gaia DR4 Crowding / SB2 / `spurious_signal` / `nss_multiplicity` | X-Ray (`eRASS1/2RXS/4XMM/2SXPS/CSC2`) & Var (`VSX/ASAS-SN/ZTF`) |
| :--- | :--- | :--- | :--- | :--- |
| **`3263540627968122368`** *(GOLD #1)* | **`476` `zg` epochs (`7.22 yr`)**: `MAD=12.7 mmag`, `FAP=1.0`, `1` single-pt dip (clean!) | `S31` (`QLP`, `2,761` pts, `25.2 d`): `MAD=1.41 ppt`, `0` eclipses/dips | `1` faint nbr at `13.25"` (`G=19.98`); `ipd_multi=0`, `ipd_odd=0`, `sb2=False`, `frac_dbl=0.0`, `vbroad=7.95`; `0` in `nss_mult` / `vari_*`; `K35 post p=0.973` | **`0` X-ray**, **`0` var/WDS** |
| **`5541065715218509952`** *(SILVER #1)* | South of ZTF (`Dec=-37.9°`) | **NEW: `4` sectors (`S7, S8, S34, S35` QLP; `8` avail)**: `MAD=3.7–7.1 ppt`, `0` dips, incoherent sector-to-sector SAP drift | **RED FLAGS:** **IN `gaiadr4.nss_multiplicity`** (`related=(5541065715212279040)` at `2.86"`, `G=18.91`, `ipd_multi=3`); **`16/51` (`31%`) deblended RVS transits**; **`grvs_mag_amp=0.492 mag`**; `nss_nls flags=54606145481867264`; `vbroad` invalid; `SMSS chi2PSF=4.48` | **`0` X-ray**, **`0` var/WDS** |
| **`1349343072157497984`** *(SILVER #2)* | **`4,389` `zg` epochs (`7.57 yr`)**: `MAD=24.2 mmag`; **KILLS `1.705 d` Gaia EP peak (`pwr=0.00153`)**; best non-alias `pwr=0.0063` | MAST timed out on TIC `193576480` (mitigated by `4,389` ZTF + `90` Gaia EP) | **`0` DR4 nbrs `< 15"`**; `ipd_multi=0`, `ipd_odd=0`, `sb2=False`, `vbroad=9.96`; `0` in `nss_mult` / `vari_*`; `K35 post p=0.960` | **`0` X-ray**, **`0` var/WDS** |
| **`244733803536590336`** *(SILVER #3)* | `0` epochs in ZTF public DR | **NEW: `S18` (`QLP`, `867` pts) & `S86` (`TESS-SPOC PDCSAP`, `6,585` pts, `26.6 d`)**: `MAD=0.69–0.81 ppt`, `amp=0.18 ppt`, `0` dips (clean!) | `1` faint nbr at `11.19"` (`G=20.86`); `ipd_multi=0`, `sb2=False`, `vbroad=8.92`; **FAILS `K35` (`p=0.033 < 0.05`)**, **`AL rchi2 = 1.96`**, `ast_jitter = 25 uas` | **`0` X-ray**, **`0` var/WDS** |

---

## 7. Mandatory Remediation Checklist Before Any Publication

1. **Retract `GOLD` / `SILVER` Discovery Claims & Drop the Two `KILL`s (`5541065715218509952`, `244733803536590336`):**
   - Permanently remove `5541065715218509952` and `244733803536590336` from any dark-remnant candidate list (both have luminous-companion photometric excesses AND twins fitting at $\Delta\chi^2_{\rm dyn} = -0.26$ and $+0.63$, plus crowding/deblending on `5541065715218509952` and failed $K_{35}$ / `AL rchi2 = 1.96` on `244733803536590336`).
2. **Reframe `3263540627968122368` and `1349343072157497984` Strictly as Unconfirmed Follow-Up Targets (or Publish Only Track 7A's Clean Null Result on $>5\,M_\odot$ BHs):**
   - Report **prior-free profile-likelihood $2\sigma$ and $3\sigma$ lower bounds** alongside MCMC posteriors, explicitly acknowledging that `3263540627968122368`'s $2\sigma$ floor (`1.15–1.26 Msun`) does **not** exclude a white dwarf or a metal-poor `0.70–0.75 Msun` twin binary, and that `1349343072157497984`'s `1.0–1.2 Msun` twin binary fits *better* than a dark companion ($\Delta\chi^2 < 0$).
3. **Fix Four Code/Methodology Bugs in [`code/wave7/track7A/`](./code/wave7/track7A/):**
   - Fix `abs(phi_p) <= 0.75` $\to$ periodic `[-0.5, 0.5]` in `step5d`, and enforce physical $l_{\rm dyn} \ge 0$ (or report both unconditional and $l \ge 0$-conditioned posteriors).
   - Replace the broken astrometry-only `self_consistent_m2` and Planck-blackbody optical/IR fitter in `step5e` with **joint AL+RV fixed-$l_{\rm twin}$ profile fits** and **metallicity-dependent stellar-atmosphere / MIST colors** (`[Fe/H] = -0.55` for `3263540627968122368`).
   - Add the missed **2015-01-30 LAMOST DR7 LRS spectrum (`ObsID 307911001`)** on `3263540627968122368` and fix the mislabeled MAP period legends in `step6_make_plots.py`.
   - Upgrade the live Zenodo/arXiv anti-scoop firewall to unpack attached archives (`.zip`, `.tar.gz`, `.parquet`, `.pdf`).
4. **Decisive 2027–2028 Ground-Based Observations Required to Promote Either Surviving `DOWNGRADE_CANDIDATE`:**
   - **`3263540627968122368` ($G = 11.88$):** `1–2` high-precision optical RVs in 2027–2028 to break the $P \in [7.4, 15.9]\,\mathrm{yr}$ degeneracy (decisively testing whether $M_2$ stays $> 1.4\,M_\odot$ or collapses into the $1.15\text{–}1.35\,M_\odot$ WD / `0.70–0.75` twin regime) + a single blue high-resolution spectrum ($R \ge 30,000$, $390\text{–}450\,\mathrm{nm}$) to search for `4–7%` secondary metal-poor G/K-dwarf lines.
   - **`1349343072157497984` ($G = 11.65$):** `1` blue high-resolution spectrum + space-UV imaging (*HST*/WFC3 UVIS; ~~`Swift/UVOT`~~ superseded after *Swift*'s 2026-11-04 re-entry) to test the `1.0–1.2 Msun` twin MS+MS binary that currently beats a dark companion, plus asteroseismic or `[C/N]` spectroscopic mass calibration to resolve `M1 = 1.02` vs `1.66–2.23 Msun`.

---

## 8. Reproducible Red-Team Scripts & Live Receipts

All verification code and JSON/Parquet receipts live strictly in [`code/wave7/redteam_7A/`](./code/wave7/redteam_7A/) (`4.5 MB` total):
- [`rt1_deep_antiscoop.py`](./code/wave7/redteam_7A/rt1_deep_antiscoop.py) $\to$ [`rt1_antiscoop_receipt.json`](./code/wave7/redteam_7A/rt1_antiscoop_receipt.json)
- [`rt2_dr4_tap_and_archival_rvs.py`](./code/wave7/redteam_7A/rt2_dr4_tap_and_archival_rvs.py) $\to$ [`rt2_dr4_and_multiarchive.json`](./code/wave7/redteam_7A/rt2_dr4_and_multiarchive.json) + live ESA DR4 Parquets
- [`rt3_raw_epoch_and_profile_kill.py`](./code/wave7/redteam_7A/rt3_raw_epoch_and_profile_kill.py) $\to$ [`rt3_profile_likelihood_kill.json`](./code/wave7/redteam_7A/rt3_profile_likelihood_kill.json)
- [`rt4_sed_metalpoor_and_twins.py`](./code/wave7/redteam_7A/rt4_sed_metalpoor_and_twins.py) $\to$ [`rt4_sed_twins_and_deep_kills.json`](./code/wave7/redteam_7A/rt4_sed_twins_and_deep_kills.json)
- [`rt5b_live_lc_splus_arxiv_galex.py`](./code/wave7/redteam_7A/rt5b_live_lc_splus_arxiv_galex.py) $\to$ [`rt5b_live_lc_splus_arxiv.json`](./code/wave7/redteam_7A/rt5b_live_lc_splus_arxiv.json)
- [`rt5d_tess_silver12_fast.py`](./code/wave7/redteam_7A/rt5d_tess_silver12_fast.py) $\to$ [`rt5d_tess_silver12_fast.json`](./code/wave7/redteam_7A/rt5d_tess_silver12_fast.json)
- [`rt5e_tess_silver2.py`](./code/wave7/redteam_7A/rt5e_tess_silver2.py) $\to$ [`rt5e_silver2_ztf_tess.json`](./code/wave7/redteam_7A/rt5e_silver2_ztf_tess.json)
- [`rt6_joint_hypothesis_verdicts.py`](./code/wave7/redteam_7A/rt6_joint_hypothesis_verdicts.py)
