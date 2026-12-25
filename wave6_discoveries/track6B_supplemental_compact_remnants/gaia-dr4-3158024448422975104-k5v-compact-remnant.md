---
id: gaia-dr4-3158024448422975104-k5v-compact-remnant
name: "Gaia DR4 3158024448422975104 (TIC 374988349): 407 pc K5V Dwarf Orbiting a 1.13 Msun Compact Remnant"
short_description: "Isolated 407 pc K5V dwarf completing 3 full cycles around an unseen 1.13 Msun dark remnant; 2027-02-18 periastron"
claim: "The nearby isolated K5V main-sequence dwarf Gaia DR4 3158024448422975104 (TIC 374988349, G = 14.88, d_ZP = 407.1 pc, LAMOST Teff = 4424 K, [Fe/H] = -0.36, M1 = 0.68 +/- 0.03 Msun) completes 3.0 full eccentric cycles (P = 685.97 d, e = 0.664, i = 15.4-16.2 deg, r_p = 0.626 AU) inside Gaia DR4 around an unseen 1.13 [1.07-1.19] Msun companion (AMRF = 0.865-0.867). Relegated to nss_two_body_orbit_supp and missed by main-table surveys, the orbit survives raw 94/95-transit AL MCMC (rchi2 = 1.06, K35 p = 0.94) after proving its lone 24.5 sigma transit glitch instrumental at apastron; 2D equal- and unequal-mass photocenter dilution mathematically rules out every main-sequence inner binary by 2.65-2.95x (max fm_pred = 0.149 vs 0.439-0.444 Msun), leaving an ultra-massive WD, close DWD, or >=0.85 WD + <=0.37 M-dwarf testable at the 2027-02-18 periastron (2*K1 = 13.0-13.7 km/s)."
claim_type: new discovery
kind: compact-remnant-binary
uat:
  - White dwarf stars
  - Astrometric binary stars
  - Compact objects
moving: false
discoverer: "River Tamoor Baig (@AlchemistChaos)"
discovered_date: "2026-12-19"
viewer: figure
images:
  cutout: null
  fov_arcsec: 60
  survey: auto
  figure: findings/assets/gaia-dr4-3158024448422975104-k5v-compact-remnant/figure.webp
  figure_caption: "Four-panel forensic dossier for Gaia DR4 3158024448422975104: (a) raw 94-transit sky-plane orbit completing 3.0 full cycles (P = 685.97 d, e = 0.664, AMRF = 0.867) with the lone 24.5 sigma apastron AF glitch flagged, (b) simultaneous flat BP/RP photometry proving the obs_day = 3249.550 excursion is instrumental, (c) 2D equal- and unequal-mass MS+MS photocenter-dilution cap failing by 2.65-2.95x across all metallicities, and (d) exact J2017.5 radial-velocity ephemeris for the 2027-02-18 periastron showing both pure-Orbital omega / omega+180 deg sign branches."
coords:
  ra_deg: 105.691916
  dec_deg: 9.943635
  epoch_mjd: null
identifiers:
  - "Gaia DR4 3158024448422975104"
  - "TIC 374988349"
  - "2MASS J07024606+0956372"
summary_rows:
  - label: Orbit (3.0 full cycles)
    value: "P = 685.87-685.97 d (1.878 yr), e = 0.662-0.664, i = 15.4-16.2 deg"
    dim: "94/95 clean AL transits (rchi2 = 1.06, RMS = 66.3 uas); K35 clearance p = 0.94; exiled to _supp (flags = 0xc2000000000000)"
  - label: Companion mass & AMRF
    value: "M2 = 1.13 [1.07-1.19] Msun (AMRF = 0.865-0.867)"
    dim: "407.1 pc isolated K5V host (G = 14.88, M1 = 0.68 +/- 0.03 Msun from 2 LAMOST DR12 spectra, [Fe/H] = -0.36); r_p = 0.626 AU"
  - label: MS+MS impostor kill
    value: "ALL single MS & MS+MS inner binaries impossible (2.65-2.95x gap)"
    dim: "2D MS+MS max fm_pred = 0.149 Msun at [Fe/H] = -0.36 (0.166 solar) vs observed 0.439-0.444 Msun; rescaled SED kills single MS at ~76 sigma"
  - label: Glitch forensics
    value: "Lone 24.5 sigma transit (obs_day = 3249.550) proved instrumental"
    dim: "occurs at apastron (phase = 0.616); simultaneous BP (+0.25 mmag) & RP (-3.41 mmag) are dead flat, and +/-1.8-4.2 hr transits are clean"
  - label: Decisive test
    value: "2027-02-18 periastron spectroscopy (2*K1 = 13.0-13.7 km/s)"
    dim: "Dec = +9.94 deg (globally accessible); breaks pure-Orbital omega <-> omega+180 deg sign symmetry and tests >=0.85 WD + <=0.37 M-dwarf"
reproduce:
  command: null
  files: []
  repo: "https://github.com/AlchemistChaos/gaia-dr4-dark-companions/tree/v1.0.1"
  data_inputs: "Public ESA Gaia DR4 (nss_two_body_orbit_supp, nss_masses_supp, EpochAstrometryGoldenSample, EpochPhotometry, SpuriousSignal), LAMOST DR12 LRS (ObsIDs 392007220 & 960614224), Pan-STARRS1, SkyMapper, APASS, 2MASS, AllWISE, IRSA S&F dust, eRASS1/2RXS."
credit:
  observed_by: "ESA Gaia (DPAC); LAMOST; Pan-STARRS1; 2MASS; AllWISE"
  measured_by: "River Tamoor Baig (with Google Antigravity / Gemini 4 Neon)"
  found_by: "Supplemental Gaia DR4 astrometric orbit catalogued in nss_two_body_orbit_supp by ESA DPAC; raw-epoch 3-cycle MCMC verification, apastron glitch forensics, 2D MS+MS dilution elimination, and 2027-02-18 periastron ephemeris by River Tamoor Baig."
data:
  survey: "Gaia DR4"
  release: "Gaia DR4 (Dec 2026)"
  usage_rules: "Public ESA Gaia DR4 and LAMOST DR12 archival data."
known_check:
  date: "2026-12-19"
  sources:
    - "ESA Gaia DR4 nss_two_body_orbit (absent; in _supp only) & BhTwoBodyOrbit"
    - "Live Shahaf et al. (2026) GAMS DR4 TAP (tap.gams-triage.org)"
    - "Live Skydex llms.txt, 300 GitHub PRs incl. OURANOS v8.1 (1,702 IDs), Zenodo REST API, arXiv API, SIMBAD TAP"
  result: "Zero hits across main NSS, GAMS DR4, Skydex, OURANOS v8.1, Zenodo, arXiv, and SIMBAD; prior Gaia DR4 _supp catalog entry credited."
reported_to: "Submitted to Skydex (2026-12-19) ahead of the 2027-02-18 periastron window"
---

## Plain-language summary
Just 407 parsecs (1,328 light-years) away, a quiet K5V orange dwarf (`Gaia DR4 3158024448422975104`, `TIC 374988349`) completes three full eccentric orbits inside Gaia DR4 around an unseen `1.13` solar-mass companion that emits almost no detectable light. Because any single star or pair of ordinary stars matching that mass is ruled out by nearly a factor of three in astrometric photocenter dilution, the unseen partner must contain at least one compact stellar remnant — and it swings through its next sharp periastron on `2027-02-18`.

## Introduction
Main-table Gaia DR4 dark-companion surveys such as Shahaf et al. (2026, GAMS DR4) exclude `nss_two_body_orbit_supp`, where clean low-inclination (`i ~ 15 deg`) or RVS-faint (`G = 14.88`) astrometric binaries are often relegated (`flags = 0xc2000000000000`). `Gaia DR4 3158024448422975104` stands out in `_supp` because its `1.878 yr` period spans `3.0` complete cycles with zero partial-arc period degeneracy, has two archival LAMOST DR12 spectra confirming a single-lined metal-poor K5V host (`Teff = 4424 +/- 34 K`, `log g = 4.61 +/- 0.05`, `[Fe/H] = -0.36 +/- 0.03`), and is completely isolated (`0` Gaia neighbors `< 10"`).

## Methods
We downloaded raw Gaia DR4 `EpochAstrometryGoldenSample` (`95` AGIS transits), `EpochPhotometry` (`99` transits), and `SpuriousSignal` directly via ESA CDN77, and independently refitted the 12-parameter along-scan (`AL`) orbit with Lindegren `tentative_parallax_bias` zero-point correction (`plx_zp = 2.457 mas`, `d_ZP = 407.1 pc`) using both MCMC and 200x transit-bootstrap resampling plus a 300-trial post-Keplerian K35 orbital-leakage test. We inspected the lone `24.5 sigma` AL outlier transit (`obs_day = 3249.550`, `transit_id = 102446998302536767`) across individual AF CCDs, simultaneous BP/RP photometry, and adjacent transits, and swept the full 2D grid of equal- and unequal-mass `(m_a, m_b)` main-sequence inner binaries across `[Fe/H] = -0.36`, solar, and `+0.45 mag` metal-rich isochrones to bound photocenter dilution alongside a 19-band optical-to-MIR SED.

## Results
| Quantity | Measured Value | Independent Audit / Significance |
| :--- | :--- | :--- |
| Period $P$, Eccentricity $e$, Inclination $i$ | `685.87-685.97 d` (`3.0` cycles), `0.662-0.664`, `15.4-16.2 deg` | `94/95` AL transits: `chi2 37,902 -> 86.9-87.4` (`rchi2 = 1.06`, `RMS = 66.3 uas`) |
| Photocenter $a_0$, Parallax $\varpi_{\rm ZP}$ | `2.84-2.85 mas`, `2.457 mas` (`407.1 pc`) | `300`-trial post-Keplerian K35 clearance `p = 0.94` (`Delta chi2 = 1.83`) |
| Primary $M_1$, Companion $M_2$, AMRF | `0.68 +/- 0.03 Msun` -> **`1.13 [1.07-1.19] Msun`**, `AMRF = 0.865-0.867` | Unclipped `95`-transit fit still recovers `M2 = 1.123 Msun`, `AMRF = 0.862` |
| 2D MS+MS Dilution & SED Kill | `max fm_pred = 0.149 Msun` (`[Fe/H]=-0.36`) vs `0.439-0.444 Msun` | **`2.65-2.95x` impossible gap**; rescaled 19-band SED kills single MS at `~76 sigma` |
| Next Periastron (`J2017.5`) | **`2027-02-18`** (`JD 2461454.5-2461455.1`), `2*K1 = 13.0-13.7 km/s` | `Dec = +9.94 deg`, apastron separation `7.6 mas`, periastron `r_p = 0.626 AU` |

The lone `24.5 sigma` astrometric outlier (`obs_day = 3249.550`) coincides exactly (`dt = 0.00 d`) with a `+47.3 mmag` drop in `g_mag` near apastron (`phase = 0.616`, `r/a = 1.595`), whereas simultaneous `bp_mag` (`+0.25 mmag`) and `rp_mag` (`-3.41 mmag`) measured seconds later on the same focal plane are completely flat and adjacent Gaia transits `-1.8 hr` (`z = -0.63 sigma`) and `+4.2 hr` (`z = +2.45 sigma`) are spotless — proving an AF-field instrumental glitch rather than an eclipse. Because a `0.56+0.56 Msun` M0V+M0V inner binary would outshine the K5V host in `K_s` (`l_Ks = 408%`) and collapse its photocenter orbit (`alpha = 0.097`), no equal- or unequal-mass main-sequence inner binary can reach `fm_ast = 0.439-0.444 Msun` at any metallicity.

## Discussion
Three caveats frame follow-up cleanly: (1) all 49 Gaia DR4 RVS transits are flagged invalid at `G = 14.88`, so the pure-`Orbital` Thiele-Innes solution retains the exact `(omega, Omega) <-> (omega + 180 deg, Omega + 180 deg)` RV sign ambiguity (producing either a sharp `-13.0` to `-13.7 km/s` plunge or upward spike across `2027-02-18`, while two 2015/2021 LAMOST LRS spectra at `+61.4/+61.6 km/s` confirm single-lined stability away from periastron); (2) rescaling the blackbody SED by its `rchi2 = 14.3` K5V H-band opacity floor gives `~76 sigma` single-MS rejection rather than raw `289 sigma`; and (3) while any `<= 0.80 Msun` WD + M-dwarf pair falls short of `fm_ast`, a massive `>= 0.85 Msun` WD + `<= 0.37 Msun` M-dwarf (`l_Ks ~ 9.9%`) remains viable alongside a single `~1.13 Msun` ultra-massive WD or close double WD. Two to four medium/high-resolution optical or NIR spectra bracketing the **`2027-02-18`** periastron (January–April 2027, globally accessible at `Dec = +9.94 deg`) will immediately break the `omega + 180 deg` sign degeneracy, confirm the `13.0-13.7 km/s` orbital swing, and check for a faint M-dwarf companion in the red/NIR.
