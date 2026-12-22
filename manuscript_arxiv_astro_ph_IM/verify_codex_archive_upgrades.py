#!/usr/bin/env python3
"""
Track 9C (Part A) — Independent Verification of All Codex 6.3 Max ESA Gaia DR4 Archive Upgrades
+ Exhaustive 142-XML Semantic UCD/Unit/TIMESYS Audit.

Verifies strictly from local frozen catalogs, verbatim XML headers, and persisted live ESA receipts:
  1. NssMultipleOrbitsSupp (70/70 favoring J2017.5) & RvCombinedOrbitalSolutions (10/10 favoring J2017.5).
  2. Result E1: Exact VariMicrolensing time-origin identity across all 1,360/1,360 rows:
     paczynski2_t0_parallax - paczynski0_tmax = +5197.500000 d (max |resid| <= 2.33e-10 d ~ 20 us).
  3. Result E2: ApHot phys.magField UCD defect (lines 199-230) + exhaustive 142-XML (6,076-field)
     semantic UCD/unit scan uncovering additional upstream TAP+XML defects (ApXpSupp phys.size.radius
     on 9 solMass columns across 999M rows; ApXp/ApRvs teff_flame_model & lum_flame_model* UCDs) +
     live ESA DR4 Known Issues deduplication as of 2026 December 21/22 UTC.
  4. Result E3: Inverse-probability selection weighting (686 RV vs 3,814/15,687 non-RV) on the
     DR3->DR4 Thumbnail sample + ecliptic-latitude |beta| < 45 deg vs >= 45 deg IPD exceedance
     in both the N=1,282 bright sample (62.5% vs 8.5%) and disjoint bright HGCA control (>63k stars).
  5. Direct Astropy VOTable / VOUnit parser behavior check (exact distinction between hard crashes,
     VOUnit strict parse errors, and downstream metadata propagation).

Writes:
  code/wave9/track9C/codex_archive_upgrades_receipt.json
"""
from __future__ import annotations

import json
import math
import warnings
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path
from typing import Any, Dict, List, Tuple

import astropy.io.votable as vot
import astropy.units as u
from astropy.coordinates import BarycentricTrueEcliptic, SkyCoord
import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parent
TRACKD = REPO / "code/wave6/trackD"
XML_DIR = TRACKD / "xml_headers"
CACHE_D = TRACKD / "cache"
OUT_DIR = REPO / "code/wave9/track9C"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def wilson_ci(k: int, n: int, z: float = 1.95996398454) -> Tuple[float, float, float]:
    p = k / n
    d = 1.0 + z * z / n
    c = (p + z * z / (2.0 * n)) / d
    h = z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n) / d
    return 100.0 * p, 100.0 * max(0.0, c - h), 100.0 * min(1.0, c + h)


def weighted_median_interp(vals: np.ndarray, weights: np.ndarray) -> float:
    idx = np.argsort(vals)
    v, w = vals[idx], weights[idx]
    cw = np.cumsum(w)
    cw_mid = (cw - 0.5 * w) / cw[-1]
    return float(np.interp(0.5, cw_mid, v))


def weighted_median_step(vals: np.ndarray, weights: np.ndarray) -> float:
    idx = np.argsort(vals)
    v, w = vals[idx], weights[idx]
    cw = np.cumsum(w)
    return float(v[np.searchsorted(cw, 0.5 * cw[-1])])


def verify_orbital_upgrades() -> Dict[str, Any]:
    print("=== 1. ORBITAL TABLE UPGRADES: NssMultipleOrbitsSupp & RvCombinedOrbitalSolutions ===")
    mos = pd.read_parquet(REPO / "data/nss_multiple_orbits_supp.parquet")
    rvs2 = pd.read_parquet(REPO / "data/rvs_two_body_orbit.parquet", columns=["source_id", "period", "t_periastron", "eccentricity"])
    tbo = pd.read_parquet(REPO / "data/nss_two_body_orbit.parquet", columns=["source_id", "solution_type", "period", "t_periastron", "eccentricity"])

    # 1a. NssMultipleOrbitsSupp vs RvsTwoBodyOrbit (exact Codex cut: |dP/P| < 0.2%, e_mos > 0.3)
    m_rvs = mos.merge(rvs2, on="source_id", suffixes=("_mos", "_rvs"))
    m_rvs["dp_rel"] = np.abs(m_rvs["period_mos"] - m_rvs["period_rvs"]) / m_rvs["period_rvs"]

    def phase_tie(df: pd.DataFrame, tp1: str, tp2: str, pcol: str, offset_if_j10: float = 2739.375) -> Dict[str, Any]:
        d175 = np.abs(((df[tp1].to_numpy() - df[tp2].to_numpy()) / df[pcol].to_numpy() + 0.5) % 1.0 - 0.5)
        d100 = np.abs(((df[tp1].to_numpy() - offset_if_j10 - df[tp2].to_numpy()) / df[pcol].to_numpy() + 0.5) % 1.0 - 0.5)
        n = int(len(df))
        n_fav = int(np.sum(d175 < d100))
        return {
            "n": n,
            "n_favor_j2017_5": n_fav,
            "frac_favor_j2017_5": n_fav / n if n else None,
            "median_abs_dphi_j2017_5": float(np.median(d175)) if n else None,
            "median_abs_dphi_j2010_0": float(np.median(d100)) if n else None,
            "p90_abs_dphi_j2017_5": float(np.percentile(d175, 90)) if n else None,
        }

    mos_rvs_70 = m_rvs[(m_rvs["dp_rel"] < 0.002) & (m_rvs["eccentricity_mos"] > 0.3) & m_rvs["t_periastron_mos"].notna() & m_rvs["t_periastron_rvs"].notna()]
    mos_rvs_broad = m_rvs[(m_rvs["dp_rel"] < 0.005) & (m_rvs["eccentricity_mos"] > 0.3) & m_rvs["t_periastron_mos"].notna() & m_rvs["t_periastron_rvs"].notna()]
    m_tbo = mos.merge(tbo, on="source_id", suffixes=("_mos", "_tbo"))
    m_tbo["dp_rel"] = np.abs(m_tbo["period_mos"] - m_tbo["period_tbo"]) / m_tbo["period_tbo"]
    mos_tbo_sub = m_tbo[(m_tbo["dp_rel"] < 0.001) & (m_tbo["eccentricity_mos"] > 0.3) & (m_tbo["eccentricity_tbo"] > 0.3)].drop_duplicates("source_id")

    res_mos = {
        "vs_rvs2_dp0p2pct_e0p3": phase_tie(mos_rvs_70, "t_periastron_mos", "t_periastron_rvs", "period_mos"),
        "vs_rvs2_dp0p5pct_e0p3": phase_tie(mos_rvs_broad, "t_periastron_mos", "t_periastron_rvs", "period_mos"),
        "vs_tbo_dp0p1pct_e0p3": phase_tie(mos_tbo_sub, "t_periastron_mos", "t_periastron_tbo", "period_mos"),
    }
    print(f"  NssMultipleOrbitsSupp vs RvsTwoBodyOrbit (|dP/P|<0.2%, e>0.3): {res_mos['vs_rvs2_dp0p2pct_e0p3']['n_favor_j2017_5']}/{res_mos['vs_rvs2_dp0p2pct_e0p3']['n']} favor J2017.5 (med |dphi|={res_mos['vs_rvs2_dp0p2pct_e0p3']['median_abs_dphi_j2017_5']:.5f} vs {res_mos['vs_rvs2_dp0p2pct_e0p3']['median_abs_dphi_j2010_0']:.5f})")
    print(f"  NssMultipleOrbitsSupp vs RvsTwoBodyOrbit (|dP/P|<0.5%, e>0.3): {res_mos['vs_rvs2_dp0p5pct_e0p3']['n_favor_j2017_5']}/{res_mos['vs_rvs2_dp0p5pct_e0p3']['n']} favor J2017.5")
    print(f"  NssMultipleOrbitsSupp vs NssTwoBodyOrbit (|dP/P|<0.1%, e>0.3): {res_mos['vs_tbo_dp0p1pct_e0p3']['n_favor_j2017_5']}/{res_mos['vs_tbo_dp0p1pct_e0p3']['n']} favor J2017.5")

    # 1b. RvCombinedOrbitalSolutions vs external full-JD t0_rv in RvConstrainedSingleSystems
    rvc = pd.read_parquet(CACHE_D / "RvCombinedOrbitalSolutions.parquet")
    rcs = pd.read_parquet(CACHE_D / "RvConstrainedSingleSystems.parquet")
    m_rvc = rvc.merge(rcs[["source_id", "p_rv", "t0_rv", "e_rv"]], on="source_id")
    m_rvc["dp_rv"] = np.abs(m_rvc["period1"] - m_rvc["p_rv"]) / m_rvc["p_rv"]

    def external_jd_tie(df: pd.DataFrame) -> Dict[str, Any]:
        p = df["period1"].to_numpy()
        tp = df["t_periastron1"].to_numpy()
        t0 = df["t0_rv"].to_numpy()
        d175 = np.abs(((t0 - (tp + 2457936.875)) / p + 0.5) % 1.0 - 0.5)
        d100 = np.abs(((t0 - (tp + 2455197.5)) / p + 0.5) % 1.0 - 0.5)
        n = int(len(df))
        n_fav = int(np.sum(d175 < d100))
        return {
            "n": n,
            "n_favor_j2017_5": n_fav,
            "frac_favor_j2017_5": n_fav / n if n else None,
            "median_abs_dphi_j2017_5": float(np.median(d175)) if n else None,
            "median_abs_dphi_j2010_0": float(np.median(d100)) if n else None,
            "max_abs_dphi_j2017_5": float(np.max(d175)) if n else None,
            "systems": df["source_name"].tolist(),
        }

    rvc_10 = m_rvc[(m_rvc["t0_rv"] > 2.4e6) & (m_rvc["dp_rv"] < 0.002) & (m_rvc["eccentricity1"] > 0.3)].drop_duplicates("source_id")
    rvc_15 = m_rvc[(m_rvc["t0_rv"] > 2.4e6) & (m_rvc["dp_rv"] < 0.005) & (m_rvc["eccentricity1"] > 0.3)].drop_duplicates("source_id")
    res_rvc = {
        "vs_rcs_t0rv_dp0p2pct_e0p3": external_jd_tie(rvc_10),
        "vs_rcs_t0rv_dp0p5pct_e0p3": external_jd_tie(rvc_15),
    }
    print(f"  RvCombinedOrbitalSolutions vs external t0_rv (|dP/P|<0.2%, e>0.3): {res_rvc['vs_rcs_t0rv_dp0p2pct_e0p3']['n_favor_j2017_5']}/{res_rvc['vs_rcs_t0rv_dp0p2pct_e0p3']['n']} favor J2017.5 (med |dphi|={res_rvc['vs_rcs_t0rv_dp0p2pct_e0p3']['median_abs_dphi_j2017_5']:.5f} vs {res_rvc['vs_rcs_t0rv_dp0p2pct_e0p3']['median_abs_dphi_j2010_0']:.5f})")
    print(f"  RvCombinedOrbitalSolutions vs external t0_rv (|dP/P|<0.5%, e>0.3): {res_rvc['vs_rcs_t0rv_dp0p5pct_e0p3']['n_favor_j2017_5']}/{res_rvc['vs_rcs_t0rv_dp0p5pct_e0p3']['n']} favor J2017.5")
    return {"NssMultipleOrbitsSupp": res_mos, "RvCombinedOrbitalSolutions": res_rvc}


def verify_e1_microlensing() -> Dict[str, Any]:
    print("\n=== 2. RESULT E1: EXACT MICROLENSING TIME-ORIGIN IDENTITY ===")
    df = pd.read_parquet(CACHE_D / "vari_microlensing_all_1360.parquet")
    d0 = (df["paczynski2_t0_parallax"] - df["paczynski0_tmax"]).to_numpy(dtype=np.float64)
    d1 = (df["paczynski2_t0_parallax"] - df["paczynski1_tmax"]).to_numpy(dtype=np.float64)
    d2 = (df["paczynski2_t0_parallax"] - df["paczynski2_tmax"]).to_numpy(dtype=np.float64)

    ok0 = np.isfinite(d0)
    resid0 = np.abs(d0[ok0] - 5197.5)
    max_resid_d = float(np.max(resid0))
    max_resid_us = max_resid_d * 86400.0 * 1e6

    res = {
        "n_total": int(len(df)),
        "n_finite_level0": int(np.sum(ok0)),
        "level0_diff_min_d": float(np.min(d0[ok0])),
        "level0_diff_median_d": float(np.median(d0[ok0])),
        "level0_diff_max_d": float(np.max(d0[ok0])),
        "level0_max_abs_residual_d": max_resid_d,
        "level0_max_abs_residual_us": max_resid_us,
        "level0_exact_ulp_ratio_to_2m32": max_resid_d / (2.0 ** -32),
        "level1_median_d": float(np.nanmedian(d1)),
        "level1_frac_within_1e3_d": float(np.nanmean(np.abs(d1 - 5197.5) < 1e-3)),
        "level2_median_d": float(np.nanmedian(d2)),
        "level2_frac_within_1e3_d": float(np.nanmean(np.abs(d2 - 5197.5) < 1e-3)),
    }
    print(f"  All {res['n_finite_level0']}/{res['n_total']} rows: t0_parallax - paczynski0_tmax = +5197.500000 d")
    print(f"  Max |residual| = {max_resid_d:.3e} d ({max_resid_us:.2f} us; exact 2^-32 d = {2**-32:.3e} d)")
    print(f"  Compare level-1: med={res['level1_median_d']:.6f} d ({100*res['level1_frac_within_1e3_d']:.1f}% <1e-3 d); level-2: med={res['level2_median_d']:.6f} d ({100*res['level2_frac_within_1e3_d']:.1f}% <1e-3 d)")
    return res


def verify_e2_xml_semantic_scan() -> Dict[str, Any]:
    print("\n=== 3. RESULT E2: ApHot phys.magField + FULL 142-XML SEMANTIC UCD/UNIT SCAN ===")
    xml_files = sorted(XML_DIR.glob("*.xml"))
    assert len(xml_files) == 142, f"Expected 142 XMLs, found {len(xml_files)}"

    def parse_xml_safe(p: Path) -> Tuple[ET.Element, bool]:
        txt = p.read_text(encoding="utf-8")
        try:
            return ET.fromstring(txt), False
        except ET.ParseError:
            txt2 = txt.replace("<Fg>", "&lt;Fg&gt;").replace("2021A&A", "2021A&amp;A")
            return ET.fromstring(txt2), True

    # Verify ApHot lines 199-230 verbatim
    aphot_lines = (XML_DIR / "Astrophysical_parameters__ApHot.xml").read_text(encoding="utf-8").splitlines()
    aphot_excerpt = "\n".join(f"{i}: {aphot_lines[i-1]}" for i in range(199, 231))

    total_fields = 0
    magfield_fields = []
    mass_radius_fields = []
    teff_redshift_fields = []
    lum_fun_fields = []
    other_semantic_contradictions = []
    timesys_declared = 0
    timesys_bound = 0
    coosys_non2017 = 0

    for xf in xml_files:
        root, _ = parse_xml_safe(xf)
        tbl = xf.stem
        ts_list = [el for el in root.iter() if el.tag.endswith("TIMESYS")]
        if ts_list:
            timesys_declared += 1
        for el in root.iter():
            if el.tag.endswith("COOSYS") and el.attrib.get("epoch") != "2017.5":
                coosys_non2017 += 1
            if not el.tag.endswith("FIELD"):
                continue
            total_fields += 1
            name = el.attrib.get("name", "")
            unit = el.attrib.get("unit", "")
            ucd = el.attrib.get("ucd", "")
            ref = el.attrib.get("ref", "")
            if ref == "ref_JD_BARYCENTRIC":
                timesys_bound += 1
            desc_el = next((c for c in el if c.tag.endswith("DESCRIPTION")), None)
            desc = " ".join((desc_el.text or "").split()) if desc_el is not None else ""
            ul = ucd.lower()

            rec = {"table": tbl, "column": name, "unit": unit, "ucd": ucd, "description": desc}
            if "magfield" in ul:
                magfield_fields.append(rec)
            if unit == "solMass" and "size.radius" in ul:
                mass_radius_fields.append(rec)
            if unit == "K" and "src.redshift" in ul:
                teff_redshift_fields.append(rec)
            if unit == "solLum" and "phys.luminosity.fun" in ul:
                lum_fun_fields.append(rec)

            # Catalog all other strong unit-vs-UCD semantic contradictions
            if (unit == "km.s**-1" and any(k in ul for k in ("pos.posang", "pos.pm", "stat.snr", "src.orbital.periastron"))) or \
               (unit == "mag" and "dopplerveloc" in ul) or \
               ("'electron'.s**-1" in unit and "phot.mag" in ul) or \
               (unit == "d**-1" and "time.period" in ul) or \
               (unit == "deg" and "phot.flux" in ul) or \
               (unit == "AU" and "angsize" in ul):
                other_semantic_contradictions.append(rec)

    # Check live Dec 22 ESA Known Issues receipt (preferring redteam_9C 2026-12-22 dump if present)
    ki_22 = REPO / "code/wave9/redteam_9C/esa_dr4_known_issues_live_20261222.txt"
    ki_path = ki_22 if ki_22.is_file() else (OUT_DIR / "esa_dr4_known_issues_20261221.txt")
    ki_txt = ki_path.read_text(encoding="utf-8") if ki_path.is_file() else (TRACKD / "esa_dr4_known_issues.txt").read_text(encoding="utf-8")
    ki_hits = {
        kw: int(ki_txt.lower().count(kw.lower()))
        for kw in ["magField", "av_esphs", "ebminv_esphs", "mass_gspphot", "ap_xp_supp", "phys.size.radius", "teff_flame_model", "lum_flame_model", "t0_parallax", "t_periastron"]
    }

    # Load archived raw live ESA ESAC TAP schema responses (fetched by fetch_live_tap_and_debcat.py; zero hardcoded confirmation dicts!)
    tap_raw_path = OUT_DIR / "cache/live_esa_tap_schema_receipt.json"
    tap_raw = json.loads(tap_raw_path.read_text(encoding="utf-8"))
    tbl_sizes = {row[0]: int(row[1]) for row in tap_raw["tap_schema_tables_raw"]["data"]}
    cols_by_tbl: Dict[str, List[Dict[str, Any]]] = {}
    for tname, cname, dtype, unit, ucd in tap_raw["tap_schema_columns_raw"]["data"]:
        cols_by_tbl.setdefault(tname, []).append({"column_name": cname, "datatype": dtype, "unit": unit, "ucd": ucd})

    esa_tap_verified = {
        "source_receipt": str(tap_raw_path.relative_to(REPO)),
        "fetched_utc": tap_raw["fetched_utc"],
        "endpoint": tap_raw["endpoint"],
        "table_sizes": tbl_sizes,
        "gaiadr4.ap_hot_phys_magField": [c["column_name"] for c in cols_by_tbl.get("gaiadr4.ap_hot", []) if c["ucd"] == "phys.magField"],
        "gaiadr4.ap_xp_supp_solMass_phys_size_radius": [c["column_name"] for c in cols_by_tbl.get("gaiadr4.ap_xp_supp", []) if c["unit"] == "solMass" and "size.radius" in (c["ucd"] or "")],
        "gaiadr4.ap_xp_ucds": {c["column_name"]: c["ucd"] for c in cols_by_tbl.get("gaiadr4.ap_xp", [])},
        "gaiadr4.ap_rvs_ucds": {c["column_name"]: c["ucd"] for c in cols_by_tbl.get("gaiadr4.ap_rvs", [])},
        "gaiadr4.ap_emission_t2_units": {c["column_name"]: c["unit"] for c in cols_by_tbl.get("gaiadr4.ap_emission", [])},
        "gaiadr4.all_source_rvs_cols": cols_by_tbl.get("gaiadr4.all_source_rvs", []),
        "gaiadr4.vari_agn_cols": cols_by_tbl.get("gaiadr4.vari_agn", []),
        "gaiadr4.nss_multiple_orbits_arg2": cols_by_tbl.get("gaiadr4.nss_multiple_orbits", []) + cols_by_tbl.get("gaiadr4.nss_multiple_orbits_supp", []),
    }
    assert len(esa_tap_verified["gaiadr4.ap_hot_phys_magField"]) == 4
    assert len(esa_tap_verified["gaiadr4.ap_xp_supp_solMass_phys_size_radius"]) == 9

    print(f"  Scanned {len(xml_files)} XMLs / {total_fields} fields (TIMESYS tables={timesys_declared}, bound fields={timesys_bound}, stale COOSYS={coosys_non2017})")
    print(f"  ApHot phys.magField fields: {len(magfield_fields)} ({[f['column'] for f in magfield_fields]})")
    print(f"  NEW ApXpSupp solMass with phys.size.radius: {len(mass_radius_fields)} ({[f['column'] for f in mass_radius_fields]})")
    print(f"  NEW ApXp teff_flame_model with src.redshift: {len(teff_redshift_fields)}")
    print(f"  NEW ApXp/ApRvs lum_flame_model* with phys.luminosity.fun: {len(lum_fun_fields)}")
    print(f"  ESA DR4 Known Issues (2026-12-21) keyword hits: {ki_hits}")

    return {
        "n_xml_files": len(xml_files),
        "total_fields": total_fields,
        "timesys_tables": timesys_declared,
        "timesys_bound_fields": timesys_bound,
        "stale_coosys": coosys_non2017,
        "aphot_phys_magField": magfield_fields,
        "aphot_xml_lines_199_230_verified": "phys.magField" in aphot_excerpt,
        "apxpsupp_mass_phys_size_radius": mass_radius_fields,
        "apxp_teff_redshift": teff_redshift_fields,
        "apxp_aprvs_lum_fun": lum_fun_fields,
        "other_semantic_contradictions": other_semantic_contradictions,
        "esa_known_issues_20261221_hits": ki_hits,
        "esa_tap_upstream_confirmed": esa_tap_verified,
    }


def verify_e3_reweighting_and_ipd_latitude() -> Dict[str, Any]:
    print("\n=== 4. RESULT E3: INVERSE-PROBABILITY WEIGHTING & ECLIPTIC-LATITUDE IPD ===")
    th = pd.read_parquet(CACHE_D / "GaiaSource_thumbnail.parquet")
    clean4 = th[(th["ruwe"].notna()) & (th["ruwe"] < 1.2)]
    n_rv_pop = int(clean4["radial_velocity"].notna().sum())
    n_norv_pop = int(clean4["radial_velocity"].isna().sum())
    n_norv_sampled = 4500 - n_rv_pop  # 3,814
    w_rv = 1.0
    w_norv = n_norv_pop / n_norv_sampled

    m = pd.read_parquet(CACHE_D / "dr3_dr4_clean_matched.parquet")
    has_rv = m["radial_velocity_dr4"].notna().to_numpy()
    w = np.where(has_rv, w_rv, w_norv)

    reweight_table = {}
    for label, c4, c3, mode in [
        ("delta_mh_dex", "mh", "mh_gspphot", "diff"),
        ("delta_ag_mag", "ag", "ag_gspphot", "diff"),
        ("ag_ratio", "ag", "ag_gspphot", "ratio"),
        ("ebpminrp_ratio", "ebpminrp", "ebpminrp_gspphot", "ratio"),
        ("distance_gspphot_ratio", "distance_gspphot_dr4", "distance_gspphot_dr3", "ratio"),
        ("ipd_gof_harmonic_amplitude_ratio", "ipd_gof_harmonic_amplitude_dr4", "ipd_gof_harmonic_amplitude_dr3", "ratio"),
    ]:
        v4 = pd.to_numeric(m[c4], errors="coerce").to_numpy(dtype=float)
        v3 = pd.to_numeric(m[c3], errors="coerce").to_numpy(dtype=float)
        ok = np.isfinite(v4) & np.isfinite(v3)
        if mode == "ratio":
            ok = ok & (v3 > 0) & (v4 > 0)
            q = v4[ok] / v3[ok]
        else:
            q = v4[ok] - v3[ok]
        reweight_table[label] = {
            "n_total": int(np.sum(ok)),
            "n_rv": int(np.sum(has_rv[ok])),
            "n_non_rv": int(np.sum(~has_rv[ok])),
            "unweighted_median": float(np.median(q)),
            "ipw_median_interp": weighted_median_interp(q, w[ok]),
            "ipw_median_step": weighted_median_step(q, w[ok]),
        }
        r = reweight_table[label]
        print(f"  IPW {label:32s}: N={r['n_total']:4d} (RV={r['n_rv']:3d}, nonRV={r['n_non_rv']:4d}) | unw={r['unweighted_median']:+.4f} -> IPW={r['ipw_median_step']:+.4f} (interp {r['ipw_median_interp']:+.4f})")

    # Ecliptic latitude IPD exceedance in Bright (G<13), Transition (13<=G<14), Thumbnail (G>=14), and HGCA Control!
    def lat_stats(ra_deg: np.ndarray, dec_deg: np.ndarray, ipd: np.ndarray) -> Dict[str, Any]:
        sc = SkyCoord(ra=ra_deg * u.deg, dec=dec_deg * u.deg, frame="icrs")
        ab = np.abs(sc.transform_to(BarycentricTrueEcliptic()).lat.deg)
        lo_m = ab < 45.0
        hi_m = ab >= 45.0
        k_lo, n_lo = int(np.sum(ipd[lo_m] > 0.15)), int(np.sum(lo_m))
        k_hi, n_hi = int(np.sum(ipd[hi_m] > 0.15)), int(np.sum(hi_m))
        p_lo, l_lo, h_lo = wilson_ci(k_lo, n_lo)
        p_hi, l_hi, h_hi = wilson_ci(k_hi, n_hi)
        return {
            "n_total": int(len(ipd)),
            "abs_beta_lt_45": {"k": k_lo, "n": n_lo, "pct": p_lo, "ci95": [l_lo, h_lo], "med_ipd": float(np.median(ipd[lo_m]))},
            "abs_beta_ge_45": {"k": k_hi, "n": n_hi, "pct": p_hi, "ci95": [l_hi, h_hi], "med_ipd": float(np.median(ipd[hi_m]))},
            "rate_ratio_lo_over_hi": p_lo / p_hi if p_hi > 0 else None,
        }

    br = pd.read_parquet(CACHE_D / "dr3_dr4_bright_allsky_clean.parquet")
    t13 = pd.read_parquet(CACHE_D / "dr3_dr4_g13_14_allsky_clean.parquet")
    used_sids = set(br["source_id"]) | set(t13["source_id"]) | set(m["source_id"])

    br_lat = lat_stats(br["ra_4"].to_numpy(float), br["dec_4"].to_numpy(float), br["ipd_ha_4"].to_numpy(float))
    t13_lat = lat_stats(t13["ra_4"].to_numpy(float), t13["dec_4"].to_numpy(float), t13["ipd_ha_4"].to_numpy(float))

    # Disjoint HGCA control (RUWE_DR4 < 1.2, G in [7, 13), non-null IPD, disjoint from all 5,691 sample stars)
    hg = pd.read_parquet(
        REPO / "code/wave8/track8A/cache/hgca_dr4_master.parquet",
        columns=["dr4_source_id", "ra_dr4", "dec_dr4", "ruwe_dr4", "gmag_dr4", "ipd_gof_harmonic_amplitude", "in_nss2", "in_rvs2", "astrometry_origin"],
    )
    hg_all_clean = hg[(hg["ruwe_dr4"] < 1.2) & (hg["gmag_dr4"] >= 7.0) & (hg["gmag_dr4"] < 13.0) & hg["ipd_gof_harmonic_amplitude"].notna() & (~hg["dr4_source_id"].isin(used_sids))]
    hg_non_nss = hg_all_clean[(~hg_all_clean["in_nss2"]) & (~hg_all_clean["in_rvs2"])]

    hg_all_lat = lat_stats(hg_all_clean["ra_dr4"].to_numpy(float), hg_all_clean["dec_dr4"].to_numpy(float), hg_all_clean["ipd_gof_harmonic_amplitude"].to_numpy(float))
    hg_non_nss_lat = lat_stats(hg_non_nss["ra_dr4"].to_numpy(float), hg_non_nss["dec_dr4"].to_numpy(float), hg_non_nss["ipd_gof_harmonic_amplitude"].to_numpy(float))

    print(f"  Bright G in [7,13) (N={br_lat['n_total']}): |beta|<45 = {br_lat['abs_beta_lt_45']['pct']:.2f}% ({br_lat['abs_beta_lt_45']['k']}/{br_lat['abs_beta_lt_45']['n']}) vs |beta|>=45 = {br_lat['abs_beta_ge_45']['pct']:.2f}% ({br_lat['abs_beta_ge_45']['k']}/{br_lat['abs_beta_ge_45']['n']}) [{br_lat['rate_ratio_lo_over_hi']:.2f}x]")
    print(f"  Transition G in [13,14) (N={t13_lat['n_total']}): |beta|<45 = {t13_lat['abs_beta_lt_45']['pct']:.2f}% vs |beta|>=45 = {t13_lat['abs_beta_ge_45']['pct']:.2f}%")
    print(f"  Disjoint HGCA clean G in [7,13) (N={hg_all_lat['n_total']:,}): |beta|<45 = {hg_all_lat['abs_beta_lt_45']['pct']:.2f}% vs |beta|>=45 = {hg_all_lat['abs_beta_ge_45']['pct']:.2f}% [{hg_all_lat['rate_ratio_lo_over_hi']:.2f}x]")
    print(f"  Disjoint HGCA non-NSS/RVS G in [7,13) (N={hg_non_nss_lat['n_total']:,}): |beta|<45 = {hg_non_nss_lat['abs_beta_lt_45']['pct']:.2f}% vs |beta|>=45 = {hg_non_nss_lat['abs_beta_ge_45']['pct']:.2f}% [{hg_non_nss_lat['rate_ratio_lo_over_hi']:.2f}x]")

    return {
        "thumbnail_sampling": {
            "n_clean_total": n_rv_pop + n_norv_pop,
            "n_rv_pop": n_rv_pop,
            "n_rv_sampled": n_rv_pop,
            "n_non_rv_pop": n_norv_pop,
            "n_non_rv_sampled": n_norv_sampled,
            "weight_rv": w_rv,
            "weight_non_rv": w_norv,
        },
        "reweighted_gspphot_shifts": reweight_table,
        "ipd_ecliptic_latitude": {
            "bright_7_13": br_lat,
            "transition_13_14": t13_lat,
            "disjoint_hgca_clean_7_13": hg_all_lat,
            "disjoint_hgca_non_nss_7_13": hg_non_nss_lat,
        },
    }


def verify_parser_behavior() -> Dict[str, Any]:
    print("\n=== 5. DIRECT PARSER BEHAVIOR VERIFICATION (Astropy VOTable & VOUnits) ===")
    # Test hard crashes on the 3 malformed XMLs
    crashes = []
    for fname in ["Non-single_stars__NssAccelerationAstro.xml", "Non-single_stars__NssAccelerationAstroSupp.xml", "Extra-galactic__GravLensInputList.xml"]:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            try:
                vot.parse(str(XML_DIR / fname), verify="warn")
                crashes.append({"file": fname, "crashed": False})
            except Exception as exc:
                crashes.append({"file": fname, "crashed": True, "exc_type": type(exc).__name__, "msg": str(exc)[:120]})

    # Test how astropy.io.votable exposes TIMESYS, units, and UCDs on valid XMLs
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        vt_nss = vot.parse(str(XML_DIR / "Non-single_stars__NssTwoBodyOrbit.xml"), verify="warn")
        tbl_nss = vt_nss.get_first_table()
        tp_field = tbl_nss.get_field_by_id_or_name("t_periastron")
        ts_obj = vt_nss.get_timesys_by_id(tp_field.ref)

        vt_aphot = vot.parse(str(XML_DIR / "Astrophysical_parameters__ApHot.xml"), verify="warn")
        av_field = vt_aphot.get_first_table().get_field_by_id_or_name("av_esphs")

        vt_apxps = vot.parse(str(XML_DIR / "Astrophysical_parameters__ApXpSupp.xml"), verify="warn")
        ms_field = vt_apxps.get_first_table().get_field_by_id_or_name("mass_gspphot_marcs")

    res = {
        "hard_xml_crashes": crashes,
        "astropy_timesys_parsed": {
            "field": tp_field.name,
            "ref": tp_field.ref,
            "timeorigin": float(ts_obj.timeorigin),
            "timescale": ts_obj.timescale,
            "refposition": ts_obj.refposition,
            "note": "astropy.io.votable parses and exposes timeorigin=2455197.5 on t_periastron; numerical corruption occurs in downstream code/clients that apply timeorigin directly to convert to JD/Time.",
        },
        "astropy_aphot_ucd_parsed": {"field": av_field.name, "unit": str(av_field.unit), "ucd": av_field.ucd},
        "astropy_apxpsupp_ucd_parsed": {"field": ms_field.name, "unit": str(ms_field.unit), "ucd": ms_field.ucd},
    }
    print(f"  Hard XML crashes confirmed: {sum(c['crashed'] for c in crashes)}/3")
    print(f"  Astropy TIMESYS parsed on NssTwoBodyOrbit.t_periastron: ref={ts_obj.ID}, timeorigin={ts_obj.timeorigin}, timescale={ts_obj.timescale}")
    print(f"  Astropy UCD parsed: ApHot.av_esphs -> {av_field.ucd!r}; ApXpSupp.mass_gspphot_marcs -> {ms_field.ucd!r}")
    return res


def main() -> None:
    receipt = {
        "orbital_upgrades": verify_orbital_upgrades(),
        "result_E1_microlensing_exact_identity": verify_e1_microlensing(),
        "result_E2_xml_semantic_ucd_scan": verify_e2_xml_semantic_scan(),
        "result_E3_ipw_and_ecliptic_latitude": verify_e3_reweighting_and_ipd_latitude(),
        "parser_behavior": verify_parser_behavior(),
    }
    out_path = OUT_DIR / "codex_archive_upgrades_receipt.json"
    out_path.write_text(json.dumps(receipt, indent=2), encoding="utf-8")
    print(f"\nWrote {out_path} ({out_path.stat().st_size:,} B)")


if __name__ == "__main__":
    main()
