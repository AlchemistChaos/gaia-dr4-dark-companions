---
id: gaia-dr4-142-table-archive-schema-audit
name: "Complete 142-Table ESA Gaia DR4 Archive Schema Audit: 14 Newly Discovered Defective Tables & G=13 Window-Class Step"
short_description: "142/142 DR4 tables audited: 3 XML crashes (7.96M rows), 32.7M ApEmission mm typo, 38.7M RVS km/s, & G=13 IPD step"
claim: "Auditing 100% of ESA's 142 public Gaia DR4 VOParquet tables (6,076 columns) against ESA's official TAP schema and live Gaia DR4 Known Issues uncovers 14 newly discovered defective tables across 7 unreported defect classes (NEW-01 through NEW-07): 3 tables whose malformed XML crashes astropy.io.votable and xml.etree.ElementTree (7,956,211 rows), a 1,000,000x mm-vs-nm unit typo on 32,708,467 ApEmission Ca II uncertainty values, a triple <TIMESYS> + undocumented +5,197.500 d (JD-2450000.0) split in VariMicrolensing (1,360/1,360 rows), expansion of the +2,739.375 d t_periastron bug to 10/10 orbital tables plus a +6,722 yr full-JD double-offset bug (6,725 rows) and '?ISOTime' VOUnit crash, km/s on dimensionless AllSourceRvs SNR (38,692,178 rows), unit='mag' on VariAgn slopes (1,966,371 rows), and mismatched <TIMESYS> frames/scales in GumSn/SsoObservation/CommandedScanLaw. An all-sky N=5,691 (12/12 HEALPix-0, RUWE<1.2) DR3->DR4 benchmark further resolves a sharp 3.1x cliff in ipd_gof_harmonic_amplitude > 0.15 right at Gaia's G=13.0 2D->1D CCD window boundary (46.3% -> 15.2%)."
claim_type: archival audit
kind: data-release-schema-defect
uat:
  - Astronomy databases
  - Astrometry
  - Catalogs
moving: false
discoverer: "River Baig (@AlchemistChaos)"
discovered_date: "2026-12-19"
viewer: figure
images:
  cutout: null
  fov_arcsec: 60
  survey: auto
  figure: findings/assets/gaia-dr4-142-table-archive-schema-audit/figure.webp
  figure_caption: "Empirical proofs from the 142-table ESA Gaia DR4 archive audit: (A) ApEmission Ca II t2 uncertainties labeled unit='mm' (10^6x typo) despite matching t1/t3 in nm across 32.7M values, (B) ResolvedPairOrbit J2017.5 median sky residual 20.25 mas vs XML J2010.0 159.49 mas, (C) RvConstrainedSingleSystems dual TIMESYS conflict (t_periastron J2017.5 vs full-JD t0_rv), and (D) all 1,360 VariMicrolensing events proving paczynski2_t0_parallax uses undocumented JD - 2450000.0 (+5,197.500 d offset)."
coords: null
identifiers:
  - "ESA Gaia DR4 142-Table VOParquet & TAP Archive Audit (NEW-01 through NEW-07)"
summary_rows:
  - label: Archive coverage
    value: "142 / 142 public DR4 tables (6,076 columns): 103 clean, 14 NEW defects"
    dim: "plus 7 prior orbital tables, 2 ESA Known Issues reproduced (credited), and 16 lower-severity advisories"
  - label: NEW-01 XML crashes
    value: "3 tables crash astropy.io.votable & ElementTree (7,956,211 rows)"
    dim: "NssAccelerationAstro & _Supp (unescaped <Fg> at L353:10); GravLensInputList (unescaped & in 2021A&A at L82:78)"
  - label: NEW-02 & NEW-05/06 units
    value: "ApEmission mm vs nm (32.71M); AllSourceRvs km/s on SNR (38.69M)"
    dim: "upstream TAP + XML unit errors; VariAgn slopes declare unit='mag' missing /d across 1,966,371 AGNs"
  - label: NEW-03 & NEW-04a/b/07 time
    value: "10/10 orbital tables (+2,739.375 d), +6,722 yr full-JD, +5,197.5 d split"
    dim: "VariMicrolensing (1,360/1,360), ResolvedPair/RvConstrained/Gbot ('?ISOTime'), GumSn/SsoObservation/CommandedScanLaw"
  - label: All-sky DR3->DR4 G=13 step
    value: "G<13 (2D): 46.3% > 0.15 (6.99x) -> G in [13,14) (1D): 15.2% (3.33x)"
    dim: "N = 5,691 unique clean RUWE < 1.2 stars across 12/12 HEALPix-0 (0 overlaps); vbroad_error 0.22x, aen 66% zero"
reproduce:
  command: null
  files:
    - path: findings/code/gaia-dr4-142-table-archive-schema-audit/archive_142_tables_audit.csv
      label: Deterministic classification of all 142 public ESA Gaia DR4 VOParquet tables (6,076 columns)
    - path: findings/code/gaia-dr4-142-table-archive-schema-audit/dr3_dr4_scale_shifts_summary.csv
      label: All-sky N=5,691 (12/12 HEALPix-0) DR3->DR4 column-scale benchmark across 80 column-sample pairs
    - path: findings/code/gaia-dr4-142-table-archive-schema-audit/empirical_verification_results.json
      label: Persisted empirical ESA TAP & shard verification receipts for NEW-03, NEW-04b, NEW-06, and NEW-07
  repo: "https://github.com/AlchemistChaos/gaia-dr4-dark-companions/tree/v1.0.1"
  data_inputs: "142/142 official ESA Gaia DR4 CDN77 VOParquet headers (cdn.gea.esac.esa.int/Gaia/gdr4/), live ESA Gaia Archive TAP (gea.esac.esa.int/tap-server/tap), ARI Heidelberg TAP, and live ESA Gaia DR4 Known Issues (cosmos.esa.int/web/gaia/dr4-known-issues, checked 2026-12-19 UTC)."
credit:
  observed_by: "ESA Gaia (DPAC)"
  measured_by: "River Baig (with Google Antigravity / Gemini 4 Neon)"
  found_by: "Archive-wide 142-table VOParquet/TAP forensic scan, live ESA Known Issues deduplication, empirical verification, and N=5,691 all-sky DR3->DR4 scale-shift audit by River Baig."
data:
  survey: "Gaia DR4"
  release: "Gaia DR4 (Dec 2026)"
  usage_rules: "Public ESA Gaia DR4 VOParquet headers, shards, and TAP metadata."
known_check:
  date: "2026-12-19"
  sources:
    - "Live ESA Gaia DR4 Known Issues page (cosmos.esa.int/web/gaia/dr4-known-issues, fetched 2026-12-19 UTC)"
    - "Live ESA Gaia TAP tap_schema.columns & ARI Heidelberg TAP"
    - "Prior Wave 4 orbital schema audit (gaia-dr4-voparquet-tperiastron-schema-audit), Skydex, Zenodo, arXiv"
  result: "All 7 defect groups (NEW-01 through NEW-07, 14 tables) confirmed absent from ESA DR4 Known Issues and prior Skydex/arXiv/Zenodo records; 2 ESA Known Issues (ApRvsEpoch/ApXpEpoch) explicitly credited as non-new."
reported_to: "Submitted as Wave 6 addendum to ESA Gaia Helpdesk ticket GAIASD-1345 (2026-12-19)"
---

## Plain-language summary
Extending our earlier orbital-table audit to 100% of ESA's `142` public Gaia DR4 VOParquet tables (`6,076` columns), we verify `103` tables clean while uncovering `14` newly discovered defective tables across seven unreported metadata/XML defect classes — including three tables whose malformed XML crashes standard `astropy.io.votable` parsers across `7.96 million` rows and upstream TAP/XML unit typos affecting `32.7 million` Ca II uncertainty values (`mm` instead of `nm`) and `38.7 million` RVS SNR values (`km/s`). A separate `12/12`-HEALPix all-sky benchmark of `5,691` clean single stars (`RUWE < 1.2`) also pinpoints a sharp `3.1x` step in `ipd_gof_harmonic_amplitude > 0.15` right at Gaia's `G = 13.0` 2D-to-1D CCD window boundary (`46.3%` for `G < 13` vs `15.2%` for `13 <= G < 14`).

## Introduction
Nearly all numerical science measurements in Gaia DR4 are sound, yet automated IVOA workflows (`astropy.io.votable`, PyVO, TOPCAT/STILTS) trust embedded `IVOA.VOTable-Parquet.content` XML headers and TAP unit metadata verbatim. Across the entire `142`-table archive, only a single `<TIMESYS>` definition (`timeorigin="2455197.5" timescale="TCB" refposition="BARYCENTER"`) appears anywhere (`35` tables, `66` bound fields), creating systematic failure modes whenever tables store `J2017.5`, full JD, `JD - 2450000.0`, durations, UTC, or Gaiacentric epochs.

## Methods
We extracted all `142 / 142` public `IVOA.VOTable-Parquet.content` headers directly from ESA CDN77, parsed every header with both `xml.etree.ElementTree` and `astropy.io.votable`, cross-checked every unit/UCD against live ESA TAP `tap_schema.columns`, deduplicated against live `cosmos.esa.int/web/gaia/dr4-known-issues` (`2026-12-19 UTC`), and empirically verified numerical row values on ESA TAP and cached shards (`12 / 12` deterministic offline assertions passing). For the DR3-to-DR4 scale-shift benchmark, we queried `5,691` strictly unique, mutually clean (`RUWE < 1.2` in both DR3 and DR4) stars distributed uniformly across all `12 / 12` HEALPix-0 sky pixels (`3,664` all-sky + `1,282` bright `G in [7, 13)` + `745` transition `G in [13, 14)`, `0` duplicates, `53-58%` Southern sky).

## Results
| Defect ID | Tables Affected | Scope (ESA TAP) | Origin | Concrete Failure & Empirical Proof |
| :--- | :--- | ---: | :--- | :--- |
| **`NEW-01`** | `NssAccelerationAstro`, `_Supp`, `GravLensInputList` | `7,956,211` rows | VOParquet XML | Hard XML parse crashes (`astropy.io.votable` & `ElementTree`): unescaped `<Fg>` (L353:10) & unescaped `&` in `2021A&A` (L82:78) |
| **`NEW-02`** | `ApEmission` | `32,708,467` vals | **TAP + XML** | `activityindex_t2_{spec,phot,espcs}_uncertainty` declare **`unit="mm"`** (`10^6x` typo) while storing **`nm`** (`0.96-0.98x` of `t1`/`t3`) |
| **`NEW-03`** | `VariMicrolensing` | `1,360 / 1,360` | XML + Origin | Einstein duration `paczynski*_te` bound to `2455197.5`; `tmax` unbound; `t0_parallax` uses undocumented `JD - 2450000.0` (`+5,197.500 d`) |
| **`NEW-04a/b`** | `ResolvedPairOrbit`, `RvConstrained*`, `GbotObservation` | `1,191` orb / `6,725` JD | VOParquet XML | Expands `t_periastron` bug to `10/10` orbital tables (`20.25 vs 159.49 mas`); full-JD `t0_rv`/`obs_time_jd` double-offset (`+6,722 yr`); `"?ISOTime'"` VOUnit crash; `9` negative `m2_lower` (`-9.21e16 M_Jup`) |
| **`NEW-05`** | `AllSourceRvs` | `38,692,178` rows | **TAP + XML** | `scan_angle_signal_significance` (`stat.snr`, `med = 1.180`) declares **`unit="km.s**-1"`**; UCD errors on `scan_angle_signal_amplitude` & `grvs_mag_amplitude_robust` |
| **`NEW-06`** | `VariAgn` | `1,966,371` rows | **TAP + XML** | `linear_trend` & `max_slope` declare `unit="mag"` (`ucd="phot.mag"`), missing `/d` denominator (`max_slope avg = 1.534`) |
| **`NEW-07`** | `GumSn`, `SsoObservation`, `CommandedScanLaw` | `3` full products | VOParquet XML | `GumSn.epoch` (`[-20,+106] d` since explosion), `SsoObservation.epoch_utc` (`88.90 s` behind TCB), & Gaiacentric `jd_time` (`+/-362.9 s`) bound to `BARYCENTER TCB J2010.0` |

In the all-sky DR3-to-DR4 scale-shift benchmark (`N = 5,691` unique `RUWE < 1.2` stars, `12/12` HEALPix-0), `ipd_gof_harmonic_amplitude` exhibits a sharp **`3.1x` cliff right at Gaia's `G = 13.0` 2D-to-1D CCD window boundary**: `46.3%` of clean bright 2D-window stars (`G in [7, 13)`, `N = 1,282`, median DR4/DR3 ratio `6.99x`) exceed the classic DR3 `0.15` blend cut (vs `0.23%` in DR3), dropping abruptly to `15.2%` (`3.33x`) in `G in [13, 14)` (`N = 745`). Meanwhile, bright `vbroad_error` shrinks to `0.22x`, `astrometric_excess_noise` is `66.0%` exact zero in DR4 (`0.201x` on the `436/1,282` positive subset), and `GSP-Phot` `mh` shifts additively by `+0.655 dex` (`ag` `1.95x`, `distance_gspphot` `1.67x`). Honest verified clean nulls include `AllSourcePhotometry.correlation_metric_diag_dist` (`max = 89.9998 deg`, clean) and `VariCepheid.orbit_tp` (true `J2010.0`, clean).

## Discussion
Every single defect in `NEW-01` through `NEW-07` can be fixed cleanly in metadata/XML escaping without altering underlying catalog science values (aside from auditing the `9` negative `m2_lower` and `1` overflow `t_periastron` PV rows in `RvConstrainedSingleSystems`). Researchers parsing Gaia DR4 VOParquet files should sanitize `<Fg>` and `&` before calling `astropy.io.votable` on `NEW-01` tables, override `unit` on `ApEmission.activityindex_t2_*_uncertainty` (`nm`), `AllSourceRvs.scan_angle_signal_significance` (dimensionless), and `VariAgn` slopes (`mag/d`), apply explicit per-table time origins (`J2017.5` for all `10` orbital tables, `JD - 2450000.0` for `paczynski2_t0_parallax`, and full unoffset JD for `t0_rv`/`obs_time_jd`), and avoid applying DR3's `ipd_gof_harmonic_amplitude < 0.15` cut to bright `G < 13` Gaia DR4 stars.
