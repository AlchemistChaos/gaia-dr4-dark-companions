#!/usr/bin/env python3
"""
Track 9C (Part B) — Gaia DR4 Eclipsing-Binary Photometric Mass-Ratio Conditional Reliability Study.

Independently reproduces and dissects:
  1. N = 100 matched Gaia DR4 EclipsingBinary vs SB2 systems across nss_two_body_orbit & nss_multiple_orbits
     (|dP/P| < 0.1%, rv_n_good_obs_secondary >= 15, sigma(K1/K2)/(K1/K2) < 5%, folded min(q, 1/q)):
       - 35/100 disagree by > 2x (33/35 underestimate q_phot < q_RV)
       - 8/100 disagree by > 10x
       - 27/82 ordinary SB2s disagree by > 2x
       - Showcase: HIP 108478 / kappa^1 Ind (Gaia DR4 6410494364389396992):
         q_phot = 0.0497 +/- 0.0136 vs q_RV = 0.8855 & SB9 q = 0.8941 (17.82x; triple P2 = 724.2 d)
  2. External SB9 validation:
       - Pure photometric EclipsingBinary vs SB9 (sep < 5" -> 18/75 > 2x; sep < 10" -> 18/76 > 2x)
       - Joint EclipsingSpectroSB2 vs SB9 (0/40 > 2x; max discrepancy 1.65x)
  3. Physical & selection driver dissection:
       - Roche fill-factor inversion (fill_factor_secondary > fill_factor_primary: 30/46 vs 5/54, Fisher p = 3.52e-9)
       - Shallow/partial eclipses (primary depth < 0.35 mag: 22/42 vs 13/58, p = 0.0028; >0.55 mag: only 3/32!)
       - Free-q (Mass* subtypes, 15/33 = 45.5%) vs fixed/prior-q (S1S2* subtypes, 20/67 = 29.9%)
       - Hierarchical triples & third light (15/100 in nss_multiple_orbits: 7/15 = 46.7%; 34/100 any triple/RUWE/IPD)
       - Cadence (phot_g_n_good_obs), RUWE, IPD harmonic amplitude (null drivers)
       - Selection bias vs joint EclipsingSpectroSB2 (N = 429; GoF med 17.9 vs 9.1)
       - Archive-wide scope across all 1,182,252 DR4 EclipsingBinary solutions
  4. Publication-grade 2x2 diagnostic figure:
       code/wave9/track9C/fig_dr4_eb_q_reliability.png

Writes:
  code/wave9/track9C/eb_mass_ratio_reliability_receipt.json
  code/wave9/track9C/eb100_matched_catalog.csv
  code/wave9/track9C/fig_dr4_eb_q_reliability.png
"""
from __future__ import annotations

import json
import math
import os
from pathlib import Path
from typing import Any, Dict, Tuple

os.environ.setdefault("MPLCONFIGDIR", "/tmp/mpl_track9C")

from astropy.coordinates import SkyCoord
import astropy.units as u
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu, spearmanr

REPO = Path(__file__).resolve().parents[2]
OUT = REPO / "code/wave9/track9C"
CACHE = OUT / "cache"
OUT.mkdir(parents=True, exist_ok=True)


def wilson_ci(k: int, n: int, z: float = 1.95996398454) -> Tuple[float, float, float]:
    if n == 0:
        return 0.0, 0.0, 0.0
    p = k / n
    d = 1.0 + z * z / n
    c = (p + z * z / (2.0 * n)) / d
    h = z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n) / d
    return 100.0 * p, 100.0 * max(0.0, c - h), 100.0 * min(1.0, c + h)


def run_study() -> Dict[str, Any]:
    print("=== LOADING LOCAL GAIA DR4 NSS, HGCA, SB9, AND CACHED METADATA ===")
    tbo = pd.read_parquet(REPO / "data/nss_two_body_orbit.parquet")
    mo = pd.read_parquet(REPO / "data/nss_multiple_orbits.parquet")
    gs100 = pd.read_csv(CACHE / "eb100_gaia_source.csv")
    veb100 = pd.read_csv(CACHE / "eb100_vari_eb.csv")
    gs429 = pd.read_csv(CACHE / "essb2_429_gaia_source.csv")
    veb429 = pd.read_csv(CACHE / "essb2_429_vari_eb.csv")
    hg = pd.read_parquet(
        REPO / "code/wave8/track8A/cache/hgca_dr4_master.parquet",
        columns=["HIP", "dr4_source_id", "k22_name", "ra_dr4", "dec_dr4", "in_sb9", "sb9_period_d", "sb9_K1", "sb9_K2", "wds_close_5as"],
    )
    sb9_m = pd.read_parquet(REPO / "code/wave8/track8A/cache/sb9_main.parquet")
    sb9_o = pd.read_parquet(REPO / "code/wave8/track8A/cache/sb9_orbits.parquet")

    eb_all = tbo[tbo["solution_type"] == "EclipsingBinary"].copy()
    essb2_all = tbo[tbo["solution_type"] == "EclipsingSpectroSB2"].copy()

    # 1. Archive-wide EclipsingBinary baseline diagnostics
    eb_q_valid = eb_all["mass_ratio"].dropna()
    eb_q_fold = np.minimum(eb_q_valid, 1.0 / eb_q_valid)
    eb_ff_inv = (eb_all["fill_factor_secondary"] > eb_all["fill_factor_primary"])
    eb_f_light = np.where(eb_all["mass_ratio"] <= 1.0, eb_all["fill_factor_secondary"], eb_all["fill_factor_primary"])
    eb_f_heavy = np.where(eb_all["mass_ratio"] <= 1.0, eb_all["fill_factor_primary"], eb_all["fill_factor_secondary"])
    eb_light_inv = eb_f_light > eb_f_heavy
    es_f_light = np.where(essb2_all["mass_ratio"] <= 1.0, essb2_all["fill_factor_secondary"], essb2_all["fill_factor_primary"])
    es_f_heavy = np.where(essb2_all["mass_ratio"] <= 1.0, essb2_all["fill_factor_primary"], essb2_all["fill_factor_secondary"])
    es_light_inv = es_f_light > es_f_heavy
    archive_eb_stats = {
        "n_total_eclipsing_binary": int(len(eb_all)),
        "n_mass_ratio_nonnull": int(len(eb_q_valid)),
        "n_free_q_finite_error": int(eb_all["mass_ratio_error"].notna().sum()),
        "frac_free_q_pct": float(100.0 * eb_all["mass_ratio_error"].notna().mean()),
        "n_q_fold_lt_0p2": int((eb_q_fold < 0.2).sum()),
        "frac_q_fold_lt_0p2_pct": float(100.0 * (eb_q_fold < 0.2).mean()),
        "n_q_fold_lt_0p1": int((eb_q_fold < 0.1).sum()),
        "frac_q_fold_lt_0p1_pct": float(100.0 * (eb_q_fold < 0.1).mean()),
        "n_ff_inverted_f2_gt_f1": int(eb_ff_inv.sum()),
        "frac_ff_inverted_pct": float(100.0 * eb_ff_inv.mean()),
        "n_light_fills_more": int(np.sum(eb_light_inv)),
        "frac_light_fills_more_pct": float(100.0 * np.mean(eb_light_inv)),
        "n_eclipsing_spectro_sb2": int(len(essb2_all)),
        "n_essb2_ff_inverted": int((essb2_all["fill_factor_secondary"] > essb2_all["fill_factor_primary"]).sum()),
        "frac_essb2_ff_inverted_pct": float(100.0 * (essb2_all["fill_factor_secondary"] > essb2_all["fill_factor_primary"]).mean()),
        "n_essb2_light_fills_more": int(np.sum(es_light_inv)),
        "frac_essb2_light_fills_more_pct": float(100.0 * np.mean(es_light_inv)),
    }
    print(f"  Archive-wide EB (N={archive_eb_stats['n_total_eclipsing_binary']:,}): free-q={archive_eb_stats['frac_free_q_pct']:.1f}%, q_fold<0.2={archive_eb_stats['frac_q_fold_lt_0p2_pct']:.1f}%, q_fold<0.1={archive_eb_stats['frac_q_fold_lt_0p1_pct']:.1f}%, f_light>f_heavy={archive_eb_stats['frac_light_fills_more_pct']:.1f}% (vs ESSB2 {archive_eb_stats['frac_essb2_light_fills_more_pct']:.1f}%)")

    # 2. Build exact N=100 matched EclipsingBinary vs SB2 (nss_two_body_orbit + nss_multiple_orbits)
    sb2_tbo = tbo[tbo["solution_type"].str.contains("SB2", na=False) & (tbo["solution_type"] != "EclipsingSpectroSB2")].copy()
    sb2_mo = mo[mo["solution_type"].str.contains("SB2", na=False)].copy()
    sb2_cols = [
        "source_id", "solution_type", "period", "period_error", "eccentricity",
        "rv_n_obs_primary", "rv_n_good_obs_primary", "rv_n_obs_secondary", "rv_n_good_obs_secondary",
        "semi_amplitude_primary", "semi_amplitude_primary_error",
        "semi_amplitude_secondary", "semi_amplitude_secondary_error",
        "gof", "significance", "flags",
    ]
    sb2_union = pd.concat([
        sb2_tbo[sb2_cols].assign(sb2_table="nss_two_body_orbit", period2=np.nan, eccentricity2=np.nan),
        sb2_mo[sb2_cols + ["period2", "eccentricity2"]].assign(sb2_table="nss_multiple_orbits"),
    ], ignore_index=True)

    m = eb_all.merge(sb2_union, on="source_id", suffixes=("_eb", "_sb2"))
    m["dp_rel"] = np.abs(m["period_eb"] - m["period_sb2"]) / m["period_sb2"]
    m["q_rv_raw"] = m["semi_amplitude_primary_sb2"] / m["semi_amplitude_secondary_sb2"]
    m["q_rv_rel_err"] = np.sqrt(
        (m["semi_amplitude_primary_error_sb2"] / m["semi_amplitude_primary_sb2"]) ** 2
        + (m["semi_amplitude_secondary_error_sb2"] / m["semi_amplitude_secondary_sb2"]) ** 2
    )
    df = m[
        (m["dp_rel"] < 0.001)
        & (m["rv_n_good_obs_secondary_sb2"] >= 15)
        & (m["q_rv_rel_err"] < 0.05)
        & m["mass_ratio"].notna()
        & (m["mass_ratio"] > 0)
        & (m["q_rv_raw"] > 0)
    ].copy()
    assert len(df) == 100 and df["source_id"].nunique() == 100, f"Expected 100 unique systems, got {len(df)}"

    df["q_phot_fold"] = np.minimum(df["mass_ratio"], 1.0 / df["mass_ratio"])
    df["q_rv_fold"] = np.minimum(df["q_rv_raw"], 1.0 / df["q_rv_raw"])
    df["discrep_factor"] = np.maximum(df["q_phot_fold"] / df["q_rv_fold"], df["q_rv_fold"] / df["q_phot_fold"])
    df["fail_2x"] = df["discrep_factor"] > 2.0
    df["fail_10x"] = df["discrep_factor"] > 10.0
    df["phot_underestimates"] = df["q_phot_fold"] < df["q_rv_fold"]
    df["is_free_q"] = df["mass_ratio_error"].notna()
    df["is_triple_mo"] = df["sb2_table"] == "nss_multiple_orbits"
    df["ff_inverted"] = df["fill_factor_secondary"] > df["fill_factor_primary"]
    df["f_light"] = np.where(df["mass_ratio"] <= 1.0, df["fill_factor_secondary"], df["fill_factor_primary"])
    df["f_heavy"] = np.where(df["mass_ratio"] <= 1.0, df["fill_factor_primary"], df["fill_factor_secondary"])
    df["light_fills_more"] = df["f_light"] > df["f_heavy"]
    df["is_eccentric"] = df["eccentricity_eb"] > 0.01

    df = df.merge(gs100, on="source_id", how="left", suffixes=("", "_gs"))
    df = df.merge(
        veb100[["source_id", "global_ranking", "model_type", "derived_primary_ecl_depth", "derived_secondary_ecl_depth", "derived_primary_ecl_duration", "derived_secondary_ecl_duration"]],
        on="source_id",
        how="left",
    )
    df = df.merge(hg, left_on="source_id", right_on="dr4_source_id", how="left")
    df["astrom_triple"] = df["astrometry_origin"].isin(["nss_two_body_orbit", "nss_acceleration_astro", "nss_multiple_orbits"])
    df["any_triple_indicator"] = df["is_triple_mo"] | df["astrom_triple"] | (df["ruwe"].fillna(1.0) > 1.4) | (df["ipd_frac_multi_peak"].fillna(0) > 0)
    df["shallow_ecl_lt_0p35"] = df["derived_primary_ecl_depth"] < 0.35

    n_2x = int(df["fail_2x"].sum())
    n_10x = int(df["fail_10x"].sum())
    n_under = int((df["fail_2x"] & df["phot_underestimates"]).sum())
    ord_sb2 = df[df["solution_type_sb2"] == "SB2"]
    n_ord_2x = int(ord_sb2["fail_2x"].sum())
    n_ord_10x = int(ord_sb2["fail_10x"].sum())

    print(f"\n=== 100-SYSTEM EB x SB2 REPRODUCTION ===")
    print(f"  Matched systems: {len(df)} (SB2={len(ord_sb2)}, SB2ScanAngleK1={(df['solution_type_sb2']=='SB2ScanAngleK1').sum()}, MO SB2SB1={(df['solution_type_sb2']=='SB2SB1').sum()}, MO SB2TrendSB1={(df['solution_type_sb2']=='SB2TrendSB1').sum()})")
    print(f"  Disagree > 2x:  {n_2x}/100 ({n_under}/{n_2x} underestimate q_phot < q_RV)")
    print(f"  Disagree > 10x: {n_10x}/100")
    print(f"  Ordinary SB2:   {n_ord_2x}/{len(ord_sb2)} (>2x), {n_ord_10x}/{len(ord_sb2)} (>10x)")

    # 3. External SB9 comparison (both sep < 5" and sep < 10")
    sb9_o["Per_num"] = pd.to_numeric(sb9_o["Per"], errors="coerce")
    sb9_o["K1_num"] = pd.to_numeric(sb9_o["K1"], errors="coerce")
    sb9_o["K2_num"] = pd.to_numeric(sb9_o["K2"], errors="coerce")
    sb9_sb2 = sb9_o[(sb9_o["Per_num"] > 0) & (sb9_o["K1_num"] > 0) & (sb9_o["K2_num"] > 0)].merge(
        sb9_m[["Seq", "RAJ2000", "DEJ2000", "Name"]], on="Seq", how="left"
    )
    c_sb9 = SkyCoord(sb9_sb2["RAJ2000"].astype(str).tolist(), sb9_sb2["DEJ2000"].astype(str).tolist(), unit=(u.hourangle, u.deg))
    hg_ok = hg.dropna(subset=["ra_dr4", "dec_dr4", "dr4_source_id"]).copy()
    c_hg = SkyCoord(hg_ok["ra_dr4"].to_numpy() * u.deg, hg_ok["dec_dr4"].to_numpy() * u.deg)
    idx, sep, _ = c_sb9.match_to_catalog_sky(c_hg)
    sb9_sb2["sep_as"] = sep.arcsec
    sb9_sb2["dr4_source_id"] = hg_ok["dr4_source_id"].to_numpy()[idx]
    sb9_sb2["HIP"] = hg_ok["HIP"].to_numpy()[idx]

    def sb9_eval(cat_df: pd.DataFrame, max_sep: float, pcut: float = 0.005) -> Tuple[pd.DataFrame, Dict[str, Any]]:
        hit = sb9_sb2[sb9_sb2["sep_as"] < max_sep]
        mm = cat_df.merge(hit, left_on="source_id", right_on="dr4_source_id")
        mm["dp_rel"] = np.abs(mm["period"] - mm["Per_num"]) / mm["Per_num"]
        s = mm[(mm["dp_rel"] < pcut) & mm["mass_ratio"].notna() & (mm["mass_ratio"] > 0)].sort_values("dp_rel").drop_duplicates("source_id").copy()
        s["q_cat_fold"] = np.minimum(s["mass_ratio"], 1.0 / s["mass_ratio"])
        s["q_sb9_fold"] = np.minimum(s["K1_num"] / s["K2_num"], s["K2_num"] / s["K1_num"])
        s["discrep_factor"] = np.maximum(s["q_cat_fold"] / s["q_sb9_fold"], s["q_sb9_fold"] / s["q_cat_fold"])
        s["fail_2x"] = s["discrep_factor"] > 2.0
        s["fail_10x"] = s["discrep_factor"] > 10.0
        s["ff_inverted"] = s["fill_factor_secondary"] > s["fill_factor_primary"]
        s["f_light"] = np.where(s["mass_ratio"] <= 1.0, s["fill_factor_secondary"], s["fill_factor_primary"])
        s["f_heavy"] = np.where(s["mass_ratio"] <= 1.0, s["fill_factor_primary"], s["fill_factor_secondary"])
        s["light_fills_more"] = s["f_light"] > s["f_heavy"]
        p2, lo2, hi2 = wilson_ci(int(s["fail_2x"].sum()), len(s))
        ct_ff = pd.crosstab(s["light_fills_more"], s["fail_2x"])
        ff_p = float(fisher_exact(ct_ff)[1]) if ct_ff.shape == (2, 2) else None
        return s, {
            "n": int(len(s)),
            "fail_2x": int(s["fail_2x"].sum()),
            "fail_10x": int(s["fail_10x"].sum()),
            "fail_2x_underestimate": int((s["fail_2x"] & (s["q_cat_fold"] < s["q_sb9_fold"])).sum()),
            "rate_2x_pct": p2,
            "rate_2x_ci95": [lo2, hi2],
            "median_discrep": float(s["discrep_factor"].median()) if len(s) else None,
            "max_discrep": float(s["discrep_factor"].max()) if len(s) else None,
            "light_fills_more_fail_2x": int(s.loc[s["light_fills_more"], "fail_2x"].sum()),
            "light_fills_more_n": int(s["light_fills_more"].sum()),
            "heavy_fills_more_fail_2x": int(s.loc[~s["light_fills_more"], "fail_2x"].sum()),
            "heavy_fills_more_n": int((~s["light_fills_more"]).sum()),
            "light_fills_more_fisher_p": ff_p,
        }

    eb_sb9_2, eb_sb9_2_stat = sb9_eval(eb_all, 2.0)
    eb_sb9_5, eb_sb9_5_stat = sb9_eval(eb_all, 5.0)
    eb_sb9_10, eb_sb9_10_stat = sb9_eval(eb_all, 10.0)
    es_sb9_5, es_sb9_5_stat = sb9_eval(essb2_all, 5.0)
    es_sb9_10, es_sb9_10_stat = sb9_eval(essb2_all, 10.0)

    print("\n=== EXTERNAL SB9 BENCHMARK ===")
    print(f"  EclipsingBinary vs SB9 (sep<2\"):  {eb_sb9_2_stat['fail_2x']}/{eb_sb9_2_stat['n']} >2x, {eb_sb9_2_stat['fail_10x']}/{eb_sb9_2_stat['n']} >10x")
    print(f"  EclipsingBinary vs SB9 (sep<5\"):  {eb_sb9_5_stat['fail_2x']}/{eb_sb9_5_stat['n']} >2x ({eb_sb9_5_stat['fail_2x_underestimate']}/{eb_sb9_5_stat['fail_2x']} underest), {eb_sb9_5_stat['fail_10x']}/{eb_sb9_5_stat['n']} >10x | f_light>f_heavy: {eb_sb9_5_stat['light_fills_more_fail_2x']}/{eb_sb9_5_stat['light_fills_more_n']} vs {eb_sb9_5_stat['heavy_fills_more_fail_2x']}/{eb_sb9_5_stat['heavy_fills_more_n']} (Fisher p={eb_sb9_5_stat['light_fills_more_fisher_p']:.3g})")
    print(f"  EclipsingBinary vs SB9 (sep<10\"): {eb_sb9_10_stat['fail_2x']}/{eb_sb9_10_stat['n']} >2x, {eb_sb9_10_stat['fail_10x']}/{eb_sb9_10_stat['n']} >10x")
    print(f"  EclipsingSpectroSB2 vs SB9 (sep<5\"):  {es_sb9_5_stat['fail_2x']}/{es_sb9_5_stat['n']} >2x (max={es_sb9_5_stat['max_discrep']:.3f}x)")

    # 4. Physical driver summary table on N=100
    def subgroup_stat(mask: pd.Series) -> Dict[str, Any]:
        s = df[mask]
        k2, k10, n = int(s["fail_2x"].sum()), int(s["fail_10x"].sum()), int(len(s))
        p2, lo2, hi2 = wilson_ci(k2, n)
        return {
            "n": n, "fail_2x": k2, "fail_10x": k10,
            "rate_2x_pct": p2, "ci95": [lo2, hi2],
            "med_discrep": float(s["discrep_factor"].median()) if n else None,
            "med_q_phot": float(s["q_phot_fold"].median()) if n else None,
            "med_q_rv": float(s["q_rv_fold"].median()) if n else None,
        }

    drivers = {
        "fill_factor_inversion": {
            "f2_gt_f1": subgroup_stat(df["ff_inverted"]),
            "f2_le_f1": subgroup_stat(~df["ff_inverted"]),
            "fisher_p_raw": float(fisher_exact(pd.crosstab(df["ff_inverted"], df["fail_2x"]))[1]),
            "f_light_gt_f_heavy": subgroup_stat(df["light_fills_more"]),
            "f_light_le_f_heavy": subgroup_stat(~df["light_fills_more"]),
            "fisher_p_orientation_invariant": float(fisher_exact(pd.crosstab(df["light_fills_more"], df["fail_2x"]))[1]),
        },
        "eclipse_depth_primary": {
            "shallow_lt_0p35": subgroup_stat(df["derived_primary_ecl_depth"] < 0.35),
            "moderate_0p35_to_0p55": subgroup_stat((df["derived_primary_ecl_depth"] >= 0.35) & (df["derived_primary_ecl_depth"] < 0.55)),
            "deep_ge_0p55": subgroup_stat(df["derived_primary_ecl_depth"] >= 0.55),
            "depth_ge_0p35_all": subgroup_stat(df["derived_primary_ecl_depth"] >= 0.35),
            "fisher_p_lt0p35_vs_ge0p35": float(fisher_exact(pd.crosstab(df["shallow_ecl_lt_0p35"], df["fail_2x"]))[1]),
            "mw_p_depth": float(mannwhitneyu(df.loc[df["fail_2x"], "derived_primary_ecl_depth"].dropna(), df.loc[~df["fail_2x"], "derived_primary_ecl_depth"].dropna())[1]),
        },
        "combined_safe_zone_f2_le_f1_and_deep": {
            "f2_le_f1_and_depth_ge_0p35": subgroup_stat((~df["ff_inverted"]) & (df["derived_primary_ecl_depth"] >= 0.35)),
            "f2_le_f1_and_depth_ge_0p55": subgroup_stat((~df["ff_inverted"]) & (df["derived_primary_ecl_depth"] >= 0.55)),
            "f2_gt_f1_and_depth_lt_0p35": subgroup_stat(df["ff_inverted"] & (df["derived_primary_ecl_depth"] < 0.35)),
        },
        "solver_parameterization": {
            "free_q_Mass_subtypes": subgroup_stat(df["is_free_q"]),
            "fixed_q_S1S2_subtypes": subgroup_stat(~df["is_free_q"]),
            "fisher_p": float(fisher_exact(pd.crosstab(df["is_free_q"], df["fail_2x"]))[1]),
        },
        "eccentricity": {
            "circular_e_le_0p01": subgroup_stat(~df["is_eccentric"]),
            "eccentric_e_gt_0p01": subgroup_stat(df["is_eccentric"]),
            "fisher_p": float(fisher_exact(pd.crosstab(df["is_eccentric"], df["fail_2x"]))[1]),
        },
        "triple_and_third_light": {
            "nss_multiple_orbits_triples": subgroup_stat(df["is_triple_mo"]),
            "nss_two_body_sb2_all": subgroup_stat(~df["is_triple_mo"]),
            "ordinary_sb2_only": subgroup_stat(df["solution_type_sb2"] == "SB2"),
            "any_triple_ruwe_ipd": subgroup_stat(df["any_triple_indicator"]),
            "isolated_no_triple_indicator": subgroup_stat(~df["any_triple_indicator"]),
            "fisher_p_mo": float(fisher_exact(pd.crosstab(df["is_triple_mo"], df["fail_2x"]))[1]),
        },
        "null_drivers_mw_tests": {},
    }
    for col in ["phot_g_n_good_obs", "ruwe", "ipd_gof_harmonic_amplitude", "inclination", "period_eb", "gof_eb", "phot_g_mean_mag", "r_sphere_sum"]:
        x1 = pd.to_numeric(df.loc[df["fail_2x"], col], errors="coerce").dropna()
        x0 = pd.to_numeric(df.loc[~df["fail_2x"], col], errors="coerce").dropna()
        rho, prho = spearmanr(pd.to_numeric(df[col], errors="coerce"), df["discrep_factor"], nan_policy="omit")
        drivers["null_drivers_mw_tests"][col] = {
            "fail_n": int(len(x1)), "fail_med": float(x1.median()),
            "ok_n": int(len(x0)), "ok_med": float(x0.median()),
            "mw_p": float(mannwhitneyu(x1, x0)[1]),
            "spearman_rho": float(rho), "spearman_p": float(prho),
        }

    # Selection bias vs EclipsingSpectroSB2 (N=429)
    es_m = essb2_all.merge(gs429, on="source_id", how="left", suffixes=("", "_gs")).merge(veb429, on="source_id", how="left")
    selection_vs_essb2 = {
        "n_separate_eb_sb2": int(len(df)),
        "n_joint_essb2": int(len(es_m)),
        "separate_gof_eb_med": float(df["gof_eb"].median()),
        "joint_gof_med": float(es_m["gof"].median()),
        "separate_incl_med_deg": float(df["inclination"].median()),
        "joint_incl_med_deg": float(es_m["inclination"].median()),
        "separate_frac_free_q_pct": float(100.0 * df["is_free_q"].mean()),
        "joint_frac_free_q_pct": float(100.0 * es_m["mass_ratio_error"].notna().mean()),
        "separate_frac_ff_inverted_pct": float(100.0 * df["ff_inverted"].mean()),
        "joint_frac_ff_inverted_pct": float(100.0 * (es_m["fill_factor_secondary"] > es_m["fill_factor_primary"]).mean()),
        "separate_frac_triple_mo_pct": float(100.0 * df["is_triple_mo"].mean()),
    }

    # Showcase HIP 108478 / kappa^1 Ind
    k1 = df[df["HIP"] == 108478].iloc[0]
    showcase = {
        "name": "HIP 108478 / kappa^1 Ind (HD 208496 / BG Ind)",
        "source_id": int(k1["source_id"]),
        "hip": int(k1["HIP"]),
        "sb2_table": str(k1["sb2_table"]),
        "sb2_solution_type": str(k1["solution_type_sb2"]),
        "eb_subtype": str(k1["subtype"]),
        "period_eb_d": float(k1["period_eb"]),
        "period_sb2_d": float(k1["period_sb2"]),
        "outer_period_d": float(k1["period2"]),
        "outer_eccentricity": float(k1["eccentricity2"]),
        "q_phot": float(k1["mass_ratio"]),
        "q_phot_err": float(k1["mass_ratio_error"]),
        "q_rv": float(k1["q_rv_fold"]),
        "q_sb9": float(k1["sb9_K1"] / k1["sb9_K2"]),
        "sb9_K1": float(k1["sb9_K1"]),
        "sb9_K2": float(k1["sb9_K2"]),
        "discrep_factor_vs_gaia_rv": float(k1["discrep_factor"]),
        "discrep_factor_vs_sb9": float((k1["sb9_K1"] / k1["sb9_K2"]) / k1["mass_ratio"]),
        "inclination_eb_deg": float(k1["inclination"]),
        "fill_factor_primary": float(k1["fill_factor_primary"]),
        "fill_factor_secondary": float(k1["fill_factor_secondary"]),
        "primary_ecl_depth_mag": float(k1["derived_primary_ecl_depth"]),
        "secondary_ecl_depth_mag": float(k1["derived_secondary_ecl_depth"]),
        "g_mag": float(k1["phot_g_mean_mag"]),
        "astrometry_origin": str(k1["astrometry_origin"]),
    }

    print("\n=== COMBINED SAFE-ZONE CHECK ===")
    sz = drivers["combined_safe_zone_f2_le_f1_and_deep"]
    print(f"  f2 <= f1 AND depth >= 0.35 mag: {sz['f2_le_f1_and_depth_ge_0p35']['fail_2x']}/{sz['f2_le_f1_and_depth_ge_0p35']['n']} ({sz['f2_le_f1_and_depth_ge_0p35']['rate_2x_pct']:.1f}%) >2x, {sz['f2_le_f1_and_depth_ge_0p35']['fail_10x']} >10x")
    print(f"  f2 <= f1 AND depth >= 0.55 mag: {sz['f2_le_f1_and_depth_ge_0p55']['fail_2x']}/{sz['f2_le_f1_and_depth_ge_0p55']['n']} ({sz['f2_le_f1_and_depth_ge_0p55']['rate_2x_pct']:.1f}%) >2x, {sz['f2_le_f1_and_depth_ge_0p55']['fail_10x']} >10x")
    print(f"  f2 > f1  AND depth <  0.35 mag: {sz['f2_gt_f1_and_depth_lt_0p35']['fail_2x']}/{sz['f2_gt_f1_and_depth_lt_0p35']['n']} ({sz['f2_gt_f1_and_depth_lt_0p35']['rate_2x_pct']:.1f}%) >2x, {sz['f2_gt_f1_and_depth_lt_0p35']['fail_10x']} >10x")

    # Export clean 100-system CSV
    export_cols = [
        "source_id", "HIP", "k22_name", "sb2_table", "solution_type_sb2", "subtype",
        "period_eb", "period_sb2", "eccentricity_eb", "inclination",
        "mass_ratio", "mass_ratio_error", "q_phot_fold", "q_rv_raw", "q_rv_fold", "discrep_factor",
        "fail_2x", "fail_10x", "fill_factor_primary", "fill_factor_secondary", "ff_inverted",
        "r_sphere_sum", "g_luminosity_ratio", "derived_primary_ecl_depth", "derived_secondary_ecl_depth",
        "phot_g_n_good_obs", "gof_eb", "flags_eb", "astrometry_origin", "ruwe", "ipd_gof_harmonic_amplitude",
        "phot_g_mean_mag", "bp_rp", "period2", "sb9_K1", "sb9_K2",
    ]
    df[export_cols].sort_values("discrep_factor", ascending=False).to_csv(OUT / "eb100_matched_catalog.csv", index=False)

    # Top 10 worst table for receipt
    top10 = df.sort_values("discrep_factor", ascending=False).head(10)[
        ["source_id", "HIP", "k22_name", "sb2_table", "solution_type_sb2", "subtype", "period_eb", "mass_ratio", "mass_ratio_error", "q_phot_fold", "q_rv_fold", "discrep_factor", "inclination", "fill_factor_primary", "fill_factor_secondary", "derived_primary_ecl_depth"]
    ].to_dict(orient="records")

    # Build figure
    build_figure(df, eb_sb9_5, es_sb9_5, drivers)

    receipt = {
        "archive_wide_eb_stats": archive_eb_stats,
        "eb100_headline": {
            "n_matched": int(len(df)),
            "n_fail_2x": n_2x,
            "n_fail_10x": n_10x,
            "n_fail_2x_underestimate": n_under,
            "ordinary_sb2_n": int(len(ord_sb2)),
            "ordinary_sb2_fail_2x": n_ord_2x,
            "ordinary_sb2_fail_10x": n_ord_10x,
            "median_discrep_factor": float(df["discrep_factor"].median()),
            "p90_discrep_factor": float(df["discrep_factor"].quantile(0.90)),
        },
        "sb9_validation": {
            "eb_vs_sb9_sep2as": eb_sb9_2_stat,
            "eb_vs_sb9_sep5as": eb_sb9_5_stat,
            "eb_vs_sb9_sep10as": eb_sb9_10_stat,
            "essb2_vs_sb9_sep5as": es_sb9_5_stat,
            "essb2_vs_sb9_sep10as": es_sb9_10_stat,
        },
        "showcase_hip108478_kappa1_ind": showcase,
        "physical_drivers": drivers,
        "selection_vs_joint_essb2": selection_vs_essb2,
        "top10_worst_discrepancies": top10,
    }
    rec_path = OUT / "eb_mass_ratio_reliability_receipt.json"
    rec_path.write_text(json.dumps(receipt, indent=2, default=str), encoding="utf-8")
    print(f"\nWrote {rec_path} ({rec_path.stat().st_size:,} B)")
    return receipt


def build_figure(df: pd.DataFrame, eb_sb9: pd.DataFrame, es_sb9: pd.DataFrame, drivers: Dict[str, Any]) -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Helvetica", "Arial"],
        "font.size": 8.8,
        "axes.titlesize": 9.4,
        "axes.titleweight": "bold",
        "axes.labelsize": 8.8,
        "xtick.labelsize": 8.0,
        "ytick.labelsize": 8.0,
        "legend.fontsize": 7.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.facecolor": "white",
        "axes.facecolor": "#fafafa",
        "axes.grid": True,
        "grid.alpha": 0.30,
        "grid.linestyle": "--",
    })

    fig, axes = plt.subplots(2, 2, figsize=(12.2, 9.6), dpi=220)
    fig.suptitle(
        "Gaia DR4 Eclipsing-Binary Photometric Mass-Ratio Conditional Reliability (N = 100 EB×SB2 & External SB9 Benchmark)",
        fontsize=11.5, fontweight="bold", y=0.985,
    )

    # --- Panel (a): q_phot vs q_RV (N=100) ---
    ax = axes[0, 0]
    xg = np.logspace(-1.7, 0.05, 200)
    ax.fill_between(xg, xg / 2.0, np.minimum(1.05, xg * 2.0), color="#dcfce7", alpha=0.55, zorder=1, label="Within 2×")
    ax.plot(xg, xg, "-", color="#15803d", lw=1.3, zorder=2, label="1:1 identity")
    ax.plot(xg, xg / 2.0, "--", color="#64748b", lw=0.9, zorder=2)
    ax.plot(xg, xg * 2.0, "--", color="#64748b", lw=0.9, zorder=2)
    ax.plot(xg, xg / 10.0, ":", color="#b91c1c", lw=1.1, zorder=2, label="10× underestimate")

    norm = df[~df["light_fills_more"]]
    inv = df[df["light_fills_more"]]
    ax.scatter(norm["q_rv_fold"], norm["q_phot_fold"], s=34, c="#2563eb", alpha=0.82, edgecolor="#0f172a", lw=0.5, marker="o", zorder=4, label=f"Normal ($f_{{\\rm light}} \\leq f_{{\\rm heavy}}$, N={len(norm)})")
    ax.scatter(inv["q_rv_fold"], inv["q_phot_fold"], s=40, c="#dc2626", alpha=0.88, edgecolor="#0f172a", lw=0.55, marker="D", zorder=5, label=f"Inverted ($f_{{\\rm light}} > f_{{\\rm heavy}}$, N={len(inv)})")

    k1 = df[df["HIP"] == 108478].iloc[0]
    ax.scatter([k1["q_rv_fold"]], [k1["q_phot_fold"]], s=130, facecolors="none", edgecolors="#f59e0b", lw=2.2, zorder=7)
    ax.annotate(
        "HIP 108478 / κ¹ Ind\n$q_{\\rm phot}=0.0497\\pm0.0136$\n$q_{\\rm RV}=0.8855$ (17.8×)",
        xy=(k1["q_rv_fold"], k1["q_phot_fold"]), xytext=(0.18, 0.045),
        arrowprops=dict(arrowstyle="->", color="#b45309", lw=1.25),
        fontsize=7.3, fontweight="bold", color="#78350f",
        bbox=dict(boxstyle="round,pad=0.25", fc="#fffbeb", ec="#d97706", lw=0.9), zorder=8,
    )
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(0.14, 1.12); ax.set_ylim(0.02, 1.45)
    ax.set_xlabel("Spectroscopic Mass Ratio $q_{\\rm RV} = \\min(K_1/K_2, K_2/K_1)$")
    ax.set_ylabel("Photometric Mass Ratio $q_{\\rm phot} = \\min(q, 1/q)$")
    ax.set_title("(a) Separate EB vs. Gaia SB2 (N = 100): 35/100 > 2×, 8/100 > 10×")
    ax.legend(loc="upper left", fontsize=6.9, frameon=True, framealpha=0.95)

    # --- Panel (b): External SB9 Benchmark (Pure Photometric EB vs Joint EclipsingSpectroSB2) ---
    ax = axes[0, 1]
    ax.fill_between(xg, xg / 2.0, np.minimum(1.05, xg * 2.0), color="#dcfce7", alpha=0.55, zorder=1)
    ax.plot(xg, xg, "-", color="#15803d", lw=1.3, zorder=2)
    ax.plot(xg, xg / 2.0, "--", color="#64748b", lw=0.9, zorder=2)
    ax.plot(xg, xg * 2.0, "--", color="#64748b", lw=0.9, zorder=2)
    ax.plot(xg, xg / 10.0, ":", color="#b91c1c", lw=1.1, zorder=2)

    ax.scatter(es_sb9["q_sb9_fold"], es_sb9["q_cat_fold"], s=42, c="#16a34a", alpha=0.88, edgecolor="#0f172a", lw=0.5, marker="s", zorder=5,
               label=f"Joint EclipsingSpectroSB2 (0/{len(es_sb9)} > 2×)")
    eb_ok = eb_sb9[~eb_sb9["fail_2x"]]
    eb_bad = eb_sb9[eb_sb9["fail_2x"]]
    ax.scatter(eb_ok["q_sb9_fold"], eb_ok["q_cat_fold"], s=32, c="#60a5fa", alpha=0.75, edgecolor="#1e3a8a", lw=0.45, marker="o", zorder=3,
               label=f"Photometric EB ≤ 2× ({len(eb_ok)}/{len(eb_sb9)})")
    ax.scatter(eb_bad["q_sb9_fold"], eb_bad["q_cat_fold"], s=44, c="#dc2626", alpha=0.90, edgecolor="#0f172a", lw=0.55, marker="^", zorder=6,
               label=f"Photometric EB > 2× ({len(eb_bad)}/{len(eb_sb9)}; {int(eb_sb9['fail_10x'].sum())} > 10×)")

    k1_sb9 = eb_sb9[eb_sb9["HIP"] == 108478]
    if len(k1_sb9):
        r0 = k1_sb9.iloc[0]
        ax.scatter([r0["q_sb9_fold"]], [r0["q_cat_fold"]], s=130, facecolors="none", edgecolors="#f59e0b", lw=2.2, zorder=7)
        ax.annotate("κ¹ Ind (SB9 q = 0.894)", xy=(r0["q_sb9_fold"], r0["q_cat_fold"]), xytext=(0.24, 0.036),
                    arrowprops=dict(arrowstyle="->", color="#b45309", lw=1.1), fontsize=7.2, fontweight="bold", color="#78350f",
                    bbox=dict(boxstyle="round,pad=0.2", fc="#fffbeb", ec="#d97706", lw=0.8))

    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(0.14, 1.12); ax.set_ylim(0.015, 1.45)
    ax.set_xlabel("External SB9 Mass Ratio $q_{\\rm SB9} = \\min(K_1/K_2, K_2/K_1)$")
    ax.set_ylabel("Gaia DR4 Catalog Mass Ratio $\\min(q, 1/q)$")
    ax.set_title(f"(b) External SB9 Benchmark: Photometric ({len(eb_bad)}/{len(eb_sb9)}) vs. Joint (0/{len(es_sb9)})")
    leg_b = ax.legend(loc="upper left", fontsize=6.9, frameon=True, framealpha=0.96)
    leg_b.set_zorder(20)
    leg_a = axes[0, 0].get_legend()
    if leg_a is not None:
        leg_a.set_zorder(20)

    # --- Panel (c): Conditional Failure Rates (>2x) with Wilson 95% CIs ---
    ax = axes[1, 0]
    ff_d = drivers["fill_factor_inversion"]
    ep_d = drivers["eclipse_depth_primary"]
    sp_d = drivers["solver_parameterization"]
    tr_d = drivers["triple_and_third_light"]
    sz_d = drivers["combined_safe_zone_f2_le_f1_and_deep"]

    bars_spec = [
        (f"Inverted fill ($f_2>f_1$, N={ff_d['f2_gt_f1']['n']})", ff_d["f2_gt_f1"]["fail_2x"], ff_d["f2_gt_f1"]["n"], "#dc2626"),
        (f"Shallow ecl. (<0.35 mag, N={ep_d['shallow_lt_0p35']['n']})", ep_d["shallow_lt_0p35"]["fail_2x"], ep_d["shallow_lt_0p35"]["n"], "#ea580c"),
        (f"Triples (MO SB2SB1, N={tr_d['nss_multiple_orbits_triples']['n']})", tr_d["nss_multiple_orbits_triples"]["fail_2x"], tr_d["nss_multiple_orbits_triples"]["n"], "#d97706"),
        (f"Free-$q$ Mass* (N={sp_d['free_q_Mass_subtypes']['n']})", sp_d["free_q_Mass_subtypes"]["fail_2x"], sp_d["free_q_Mass_subtypes"]["n"], "#f59e0b"),
        (f"Ordinary SB2 (N={tr_d['ordinary_sb2_only']['n']})", tr_d["ordinary_sb2_only"]["fail_2x"], tr_d["ordinary_sb2_only"]["n"], "#64748b"),
        (f"Fixed-$q$ S1S2* (N={sp_d['fixed_q_S1S2_subtypes']['n']})", sp_d["fixed_q_S1S2_subtypes"]["fail_2x"], sp_d["fixed_q_S1S2_subtypes"]["n"], "#3b82f6"),
        (f"Deep ecl. (≥0.55 mag, N={ep_d['deep_ge_0p55']['n']})", ep_d["deep_ge_0p55"]["fail_2x"], ep_d["deep_ge_0p55"]["n"], "#0284c7"),
        (f"Normal fill ($f_2\\leq f_1$, N={ff_d['f2_le_f1']['n']})", ff_d["f2_le_f1"]["fail_2x"], ff_d["f2_le_f1"]["n"], "#0d9488"),
        (f"Safe: $f_2\\leq f_1$ & ≥0.55m (N={sz_d['f2_le_f1_and_depth_ge_0p55']['n']})", sz_d["f2_le_f1_and_depth_ge_0p55"]["fail_2x"], sz_d["f2_le_f1_and_depth_ge_0p55"]["n"], "#15803d"),
        (f"Joint ESSB2 vs SB9 (N={len(es_sb9)})", int(es_sb9["fail_2x"].sum()), len(es_sb9), "#166534"),
    ]
    y = np.arange(len(bars_spec))[::-1]
    for yi, (lbl, k, n, col) in zip(y, bars_spec):
        p, lo, hi = wilson_ci(k, n)
        ax.barh(yi, p, color=col, alpha=0.86, height=0.66, edgecolor="#1e293b", lw=0.55)
        ax.errorbar([p], [yi], xerr=[[p - lo], [hi - p]], fmt="none", ecolor="#0f172a", capsize=2.5, lw=1.0)
        ax.text(min(hi + 1.8, 86.0), yi, f"{p:.1f}% ({k}/{n})", va="center", ha="left", fontsize=7.2, fontweight="bold", color="#0f172a")
    ax.set_yticks(y); ax.set_yticklabels([b[0] for b in bars_spec], fontsize=7.6)
    ax.set_xlim(0, 102)
    ax.set_xlabel("Catastrophic Mass-Ratio Failure Rate (> 2× Discrepancy, % with Wilson 95% CI)")
    ax.set_title("(c) Conditional Reliability Regimes (Fisher $p = 3.5\\times10^{-9}$ for $f_2>f_1$)")

    # --- Panel (d): Orientation-Invariant Roche Fill-Factor Inversion Plane (f_heavy vs f_light) ---
    ax = axes[1, 1]
    ax.fill_between([0, 1.05], [0, 1.05], [1.05, 1.05], color="#fee2e2", alpha=0.45, zorder=1)
    ax.plot([0, 1.05], [0, 1.05], "--", color="#475569", lw=1.2, zorder=2)
    log_dis = np.log10(df["discrep_factor"].clip(1.0, 35.0))
    sc = ax.scatter(
        df["f_heavy"], df["f_light"],
        c=log_dis, cmap="RdYlBu_r", vmin=0.0, vmax=1.35,
        s=42 + 18 * df["fail_10x"].astype(float), edgecolor="#0f172a", lw=0.55, zorder=4,
    )
    cb = fig.colorbar(sc, ax=ax, pad=0.02, fraction=0.048)
    cb.set_label(r"$\log_{10}(\max(q_{\rm RV}/q_{\rm phot},\, q_{\rm phot}/q_{\rm RV}))$", fontsize=7.8)
    cb.set_ticks([0.0, 0.301, 0.699, 1.0, 1.301])
    cb.set_ticklabels(["1×", "2×", "5×", "10×", "20×"])

    ax.scatter([k1["f_heavy"]], [k1["f_light"]], s=140, facecolors="none", edgecolors="#f59e0b", lw=2.2, zorder=6)
    ax.annotate(
        "κ¹ Ind\n($f_{\\rm heavy}=0.56, f_{\\rm light}=0.98$)\nfake semi-detached",
        xy=(k1["f_heavy"], k1["f_light"]), xytext=(0.06, 0.85),
        arrowprops=dict(arrowstyle="->", color="#b45309", lw=1.2),
        fontsize=7.1, fontweight="bold", color="#78350f",
        bbox=dict(boxstyle="round,pad=0.22", fc="#fffbeb", ec="#d97706", lw=0.85), zorder=7,
    )
    ax.text(0.05, 0.66, "Inverted ($f_{\\rm light} > f_{\\rm heavy}$):\n33/72 > 2× (45.8%)\n8/8 of all > 10×!", fontsize=7.3, fontweight="bold", color="#991b1b",
            bbox=dict(boxstyle="round,pad=0.24", fc="white", ec="#dc2626", alpha=0.92))
    ax.text(0.55, 0.14, "Normal ($f_{\\rm light} \\leq f_{\\rm heavy}$):\n2/28 > 2× (7.1%)\n0/28 > 10× ($p=1.6\\times10^{-4}$)", fontsize=7.2, fontweight="bold", color="#166534",
            bbox=dict(boxstyle="round,pad=0.24", fc="white", ec="#16a34a", alpha=0.92))
    ax.set_xlim(0.0, 1.04); ax.set_ylim(0.0, 1.04)
    ax.set_xlabel("More-Massive Component Fill Factor ($f_{\\rm heavy}$)")
    ax.set_ylabel("Less-Massive Component Fill Factor ($f_{\\rm light}$)")
    ax.set_title("(d) Smoking-Gun Signature: Orientation-Invariant Roche Inversion")

    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig_path = OUT / "fig_dr4_eb_q_reliability.png"
    fig.savefig(fig_path, dpi=220, bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote {fig_path} ({fig_path.stat().st_size:,} B)")


if __name__ == "__main__":
    run_study()
