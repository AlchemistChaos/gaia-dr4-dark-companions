#!/usr/bin/env python3
"""
Deliverable C2 — Reworked Gaia DR4 Eclipsing-Binary Mass-Ratio Calibration Study.

Replaces Stage 1's retracted '85.4% danger zone' / 'f2 > f1' / 'Safe Zone' framing with a
Dual-Red-Team-verified, morphology-stratified calibration of Gaia DR4 photometric mass ratios:
  1. Official ESA GDR4 Data Model & Section 11.7.4.1-11.7.4.2 architecture decomposition of all
     1,182,252 EclipsingBinary rows (overcontact vs semi-detached vs fitted detached Mass* vs
     103,099 unfitted S1S2* random template seeds with discrete repeat pile-ups).
  2. Clean empirical failure rates (>2x, >10x, formal-error z-scores) stratified by morphology &
     model family across:
       - EB100 (N = 100 matched Gaia DR4 EclipsingBinary x SB2)
       - Strictly proper-motion-propagated (J2017.5 -> J2000) Hipparcos-SB9 (N = 76; N = 68 disjoint)
       - Full all-SB9 ESA TAP cross-match (if cached in cache/sb9_all_dr4_eb_tap.csv)
       - Joint EclipsingSpectroSB2 vs SB9 (0/40 >2x; noting ESA Dec 2 Known Issues: 24 excluded, 104 swapped)
  3. Three nested out-of-sample predictive models (EB100 -> disjoint SB9, plus stratified CV on SB9):
       M1: log10(q_phot_fold) alone
       M2: M1 + model_family + inclination + GOF
       M3: M2 + eclipse_depth + fill_factor_ordering
     Demonstrates formally that f2 > f1 / f_light > f_heavy fails out-of-sample (p = 0.77-1.00)
     and adds zero incremental power beyond q_phot_fold, while S1S2* unfitted seeds, low q_phot_fold,
     and shallow overcontact eclipses (< 0.35 mag; 5/11 vs 0/18, p = 0.0039) drive real reliability.
  4. Generates publication-grade 2x2 vector PDF figure for AAS RNAAS + PNG/WEBP for Skydex PR #7.

Writes:
  code/wave9/track9C/step3_reworked_eb_calibration_receipt.json
  code/wave9/track9C/sb9_disjoint_calibrated_catalog.csv
  code/wave9/track9C/fig_dr4_eb_q_reliability.png
  outputs/publication/rnaas_gaia_dr4_eb_mass_ratio/fig1_eb_mass_ratio_calibration.pdf
  outputs/publication/rnaas_gaia_dr4_eb_mass_ratio/_preview_fig1_eb.png
  outputs/publication/skydex_pr7_dr4_eb_mass_ratio/figure.webp
"""
from __future__ import annotations

import json
import math
import os
import re
import warnings
from pathlib import Path
from typing import Any, Dict, List, Tuple

warnings.filterwarnings("ignore", category=FutureWarning)
os.environ.setdefault("MPLCONFIGDIR", "/tmp/mpl_track9C")

from astropy.coordinates import SkyCoord
import astropy.units as u
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from scipy.stats import chi2 as chi2_dist, fisher_exact, mannwhitneyu, spearmanr
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, brier_score_loss, f1_score, precision_score, recall_score, roc_auc_score, roc_curve
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import StandardScaler

REPO = Path(__file__).resolve().parent
OUT = REPO / "code/wave9/track9C"
CACHE = OUT / "cache"
RT9C = REPO / "code/wave9/redteam_9C"
RNAAS_DIR = REPO / "outputs/publication/rnaas_gaia_dr4_eb_mass_ratio"
SKY_DIR = REPO / "outputs/publication/skydex_pr7_dr4_eb_mass_ratio"
RNAAS_DIR.mkdir(parents=True, exist_ok=True)
SKY_DIR.mkdir(parents=True, exist_ok=True)


def wilson_ci(k: int, n: int, z: float = 1.95996398454) -> Tuple[float, float, float]:
    if n == 0:
        return 0.0, 0.0, 0.0
    p = k / n
    d = 1.0 + z * z / n
    c = (p + z * z / (2.0 * n)) / d
    h = z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n) / d
    return 100.0 * p, 100.0 * max(0.0, c - h), 100.0 * min(1.0, c + h)


def classify_morphology(df: pd.DataFrame, f1_col: str = "fill_factor_primary", f2_col: str = "fill_factor_secondary") -> pd.Series:
    f1 = pd.to_numeric(df[f1_col], errors="coerce")
    f2 = pd.to_numeric(df[f2_col], errors="coerce")
    both_ge = (f1 >= 0.99) & (f2 >= 0.99)
    one_ge = (f1 >= 0.99) ^ (f2 >= 0.99)
    return pd.Series(np.where(both_ge, "overcontact", np.where(one_ge, "semi_detached", "detached")), index=df.index)


def classify_architecture(df: pd.DataFrame) -> pd.Series:
    sub = df["subtype"].fillna("").astype(str)
    is_single_surf = sub.str.match(r"^MassS[12]T")
    is_unfitted = df["mass_ratio_error"].isna() | sub.str.startswith("S1S2")
    return pd.Series(
        np.where(is_unfitted, "unfitted_S1S2", np.where(is_single_surf, "single_surface_MassS1or2T", "two_surface_MassS1S2")),
        index=df.index,
    )


def subgroup_summary(df: pd.DataFrame) -> Dict[str, Any]:
    n = int(len(df))
    k2 = int(df["fail_2x"].sum()) if n else 0
    k10 = int(df["fail_10x"].sum()) if n else 0
    p2, lo2, hi2 = wilson_ci(k2, n)
    return {
        "n": n,
        "fail_2x": k2,
        "fail_10x": k10,
        "rate_2x_pct": p2,
        "ci95_pct": [lo2, hi2],
        "med_discrep": float(df["discrep_factor"].median()) if n else None,
        "max_discrep": float(df["discrep_factor"].max()) if n else None,
        "med_q_phot": float(df["q_phot_fold"].median()) if n else None,
        "med_q_ref": float(df["q_ref_fold"].median()) if n else None,
    }


def bootstrap_auc_ci(y_true: np.ndarray, y_score: np.ndarray, n_boot: int = 2000, seed: int = 42) -> Tuple[float, float]:
    rng = np.random.default_rng(seed)
    aucs = []
    n = len(y_true)
    for _ in range(n_boot):
        idx = rng.integers(0, n, size=n)
        yt = y_true[idx]
        if len(np.unique(yt)) < 2:
            continue
        aucs.append(roc_auc_score(yt, y_score[idx]))
    if not aucs:
        return float("nan"), float("nan")
    return float(np.percentile(aucs, 2.5)), float(np.percentile(aucs, 97.5))


def eval_nested_models(train_df: pd.DataFrame, test_df: pd.DataFrame, label: str, include_morph: bool = False) -> Dict[str, Any]:
    """Fit 3 nested logistic regression models on train_df and evaluate strictly out-of-sample on test_df."""
    def prep(d: pd.DataFrame) -> pd.DataFrame:
        out = pd.DataFrame(index=d.index)
        out["log10_qphot"] = np.log10(np.clip(d["q_phot_fold"].to_numpy(float), 1e-4, 1.0))
        out["is_unfitted_S1S2"] = d["is_unfitted_S1S2"].astype(float).to_numpy()
        out["is_overcontact"] = (d["morphology"] == "overcontact").astype(float).to_numpy()
        out["inclination"] = pd.to_numeric(d["inclination"], errors="coerce").fillna(80.0).to_numpy(float)
        out["log1p_gof"] = np.log1p(np.maximum(0.0, pd.to_numeric(d["gof_eb"], errors="coerce").fillna(0.0).to_numpy(float)))
        out["depth"] = pd.to_numeric(d["derived_primary_ecl_depth"], errors="coerce").fillna(d["derived_primary_ecl_depth"].median()).to_numpy(float)
        out["f_light_gt_heavy"] = d["f_light_gt_heavy"].astype(float).to_numpy()
        out["f2_gt_f1"] = d["f2_gt_f1"].astype(float).to_numpy()
        return out

    Xtr_all = prep(train_df)
    Xte_all = prep(test_df)
    ytr = train_df["fail_2x"].astype(int).to_numpy()
    yte = test_df["fail_2x"].astype(int).to_numpy()

    m2_cols = ["log10_qphot", "is_unfitted_S1S2", "inclination", "log1p_gof"]
    if include_morph and Xtr_all["is_overcontact"].nunique() > 1:
        m2_cols = ["log10_qphot", "is_unfitted_S1S2", "is_overcontact", "inclination", "log1p_gof"]

    specs = {
        "M1_qphot_only": ["log10_qphot"],
        "M2_plus_arch_incl_gof": m2_cols,
        "M3a_plus_depth_flight": m2_cols + ["depth", "f_light_gt_heavy"],
        "M3b_plus_depth_f2gtf1": m2_cols + ["depth", "f2_gt_f1"],
        "M_depth_only": ["depth"],
        "M_f2gtf1_only": ["f2_gt_f1"],
        "M_flight_only": ["f_light_gt_heavy"],
    }

    results: Dict[str, Any] = {"label": label, "n_train": int(len(ytr)), "n_test": int(len(yte)), "test_pos": int(yte.sum()), "models": {}}

    # Compute in-sample LRT on train_df for adding f2_gt_f1 or f_light_gt_heavy to log10_qphot
    def fit_loglik(X: np.ndarray, y: np.ndarray) -> float:
        lr = LogisticRegression(C=1e6, max_iter=2000)
        lr.fit(X, y)
        p = np.clip(lr.predict_proba(X)[:, 1], 1e-12, 1.0 - 1e-12)
        return float(np.sum(y * np.log(p) + (1 - y) * np.log(1 - p)))

    ll_q = fit_loglik(Xtr_all[["log10_qphot"]].to_numpy(), ytr)
    ll_q_fl = fit_loglik(Xtr_all[["log10_qphot", "f_light_gt_heavy"]].to_numpy(), ytr)
    ll_q_f2 = fit_loglik(Xtr_all[["log10_qphot", "f2_gt_f1"]].to_numpy(), ytr)
    lrt_fl = max(0.0, 2.0 * (ll_q_fl - ll_q))
    lrt_f2 = max(0.0, 2.0 * (ll_q_f2 - ll_q))
    results["train_lrt_beyond_qphot"] = {
        "f_light_gt_heavy_chi2": lrt_fl,
        "f_light_gt_heavy_p": float(chi2_dist.sf(lrt_fl, df=1)),
        "f2_gt_f1_chi2": lrt_f2,
        "f2_gt_f1_p": float(chi2_dist.sf(lrt_f2, df=1)),
    }

    for mname, cols in specs.items():
        scaler = StandardScaler()
        Xtr = scaler.fit_transform(Xtr_all[cols].to_numpy())
        Xte = scaler.transform(Xte_all[cols].to_numpy())
        # Mildly regularized C=2.0 (also check unregularized C=1e4)
        clf = LogisticRegression(C=2.0, max_iter=2000)
        clf.fit(Xtr, ytr)
        p_tr = clf.predict_proba(Xtr)[:, 1]
        p_te = clf.predict_proba(Xte)[:, 1]
        yhat = (p_te >= 0.5).astype(int)

        auc_tr = float(roc_auc_score(ytr, p_tr))
        auc_te = float(roc_auc_score(yte, p_te)) if len(np.unique(yte)) > 1 else float("nan")
        auc_lo, auc_hi = bootstrap_auc_ci(yte, p_te) if len(np.unique(yte)) > 1 else (float("nan"), float("nan"))
        ap_te = float(average_precision_score(yte, p_te)) if len(np.unique(yte)) > 1 else float("nan")
        brier_te = float(brier_score_loss(yte, p_te))
        prec_te = float(precision_score(yte, yhat, zero_division=0))
        rec_te = float(recall_score(yte, yhat, zero_division=0))
        f1_te = float(f1_score(yte, yhat, zero_division=0))
        fpr, tpr, _ = roc_curve(yte, p_te) if len(np.unique(yte)) > 1 else (np.array([0, 1]), np.array([0, 1]), None)

        # Also check unregularized AUC for sensitivity
        clf_unreg = LogisticRegression(C=1e4, max_iter=2000).fit(Xtr, ytr)
        auc_te_unreg = float(roc_auc_score(yte, clf_unreg.predict_proba(Xte)[:, 1])) if len(np.unique(yte)) > 1 else float("nan")

        results["models"][mname] = {
            "features": cols,
            "train_auc": auc_tr,
            "test_auc": auc_te,
            "test_auc_unreg": auc_te_unreg,
            "test_auc_ci95": [auc_lo, auc_hi],
            "test_pr_auc": ap_te,
            "test_brier": brier_te,
            "test_mean_pred": float(np.mean(p_te)),
            "test_obs_rate": float(np.mean(yte)),
            "test_precision_0p5": prec_te,
            "test_recall_0p5": rec_te,
            "test_f1_0p5": f1_te,
            "test_pred_pos_0p5": int(yhat.sum()),
            "roc_fpr": [round(float(x), 4) for x in fpr],
            "roc_tpr": [round(float(x), 4) for x in tpr],
        }
    return results


def eval_cv_models(df: pd.DataFrame, label: str) -> Dict[str, Any]:
    """5-fold stratified cross-validation inside SB9 disjoint (where all morphologies exist)."""
    d = df.copy()
    feat = pd.DataFrame(index=d.index)
    feat["log10_qphot"] = np.log10(np.clip(d["q_phot_fold"].to_numpy(float), 1e-4, 1.0))
    feat["is_unfitted_S1S2"] = d["is_unfitted_S1S2"].astype(float).to_numpy()
    feat["is_overcontact"] = (d["morphology"] == "overcontact").astype(float).to_numpy()
    feat["inclination"] = pd.to_numeric(d["inclination"], errors="coerce").fillna(80.0).to_numpy(float)
    feat["log1p_gof"] = np.log1p(np.maximum(0.0, pd.to_numeric(d["gof_eb"], errors="coerce").fillna(0.0).to_numpy(float)))
    feat["depth"] = pd.to_numeric(d["derived_primary_ecl_depth"], errors="coerce").fillna(d["derived_primary_ecl_depth"].median()).to_numpy(float)
    feat["f_light_gt_heavy"] = d["f_light_gt_heavy"].astype(float).to_numpy()
    y = d["fail_2x"].astype(int).to_numpy()

    specs = {
        "M1_qphot_only": ["log10_qphot"],
        "M2_plus_arch_morph_incl_gof": ["log10_qphot", "is_unfitted_S1S2", "is_overcontact", "inclination", "log1p_gof"],
        "M3_plus_depth_flight": ["log10_qphot", "is_unfitted_S1S2", "is_overcontact", "inclination", "log1p_gof", "depth", "f_light_gt_heavy"],
    }
    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    out = {"label": label, "n": int(len(y)), "n_pos": int(y.sum()), "models": {}}
    for mname, cols in specs.items():
        oof = np.zeros(len(y), dtype=float)
        for tr, va in skf.split(feat[cols], y):
            sc = StandardScaler()
            Xtr = sc.fit_transform(feat[cols].iloc[tr].to_numpy())
            Xva = sc.transform(feat[cols].iloc[va].to_numpy())
            clf = LogisticRegression(C=1.0, max_iter=2000).fit(Xtr, y[tr])
            oof[va] = clf.predict_proba(Xva)[:, 1]
        auc = float(roc_auc_score(y, oof))
        lo, hi = bootstrap_auc_ci(y, oof)
        yhat = (oof >= 0.5).astype(int)
        out["models"][mname] = {
            "features": cols,
            "oof_auc": auc,
            "oof_auc_ci95": [lo, hi],
            "oof_brier": float(brier_score_loss(y, oof)),
            "oof_precision_0p5": float(precision_score(y, yhat, zero_division=0)),
            "oof_recall_0p5": float(recall_score(y, yhat, zero_division=0)),
        }
    return out


def run_reworked_calibration() -> Dict[str, Any]:
    print("=== 1. FULL 1,182,252-ROW GAIA DR4 ECLIPSINGBINARY ARCHITECTURE & MORPHOLOGY AUDIT ===")
    tbo = pd.read_parquet(REPO / "data/nss_two_body_orbit.parquet")
    eb_all = tbo[tbo["solution_type"] == "EclipsingBinary"].copy()
    essb2_all = tbo[tbo["solution_type"] == "EclipsingSpectroSB2"].copy()

    eb_all["morphology"] = classify_morphology(eb_all)
    eb_all["architecture"] = classify_architecture(eb_all)
    eb_all["q_phot_fold"] = np.minimum(eb_all["mass_ratio"], 1.0 / eb_all["mass_ratio"])
    eb_all["f_light"] = np.where(eb_all["mass_ratio"] <= 1.0, eb_all["fill_factor_secondary"], eb_all["fill_factor_primary"])
    eb_all["f_heavy"] = np.where(eb_all["mass_ratio"] <= 1.0, eb_all["fill_factor_primary"], eb_all["fill_factor_secondary"])
    eb_all["f_light_gt_heavy"] = eb_all["f_light"] > eb_all["f_heavy"]
    eb_all["f2_gt_f1"] = eb_all["fill_factor_secondary"] > eb_all["fill_factor_primary"]

    n_tot = len(eb_all)
    arch_breakdown = {}
    for arch, grp in eb_all.groupby("architecture"):
        arch_breakdown[arch] = {
            "n": int(len(grp)),
            "pct_archive": float(100.0 * len(grp) / n_tot),
            "frac_q_lt_0p2_pct": float(100.0 * (grp["q_phot_fold"] < 0.2).mean()),
            "frac_q_lt_0p35_pct": float(100.0 * (grp["q_phot_fold"] < 0.35).mean()),
            "frac_f_light_gt_heavy_pct": float(100.0 * grp["f_light_gt_heavy"].mean()),
            "frac_f2_gt_f1_pct": float(100.0 * grp["f2_gt_f1"].mean()),
            "med_q_fold": float(grp["q_phot_fold"].median()),
            "morph_counts": grp["morphology"].value_counts().to_dict(),
        }

    morph_breakdown = {}
    for m, grp in eb_all.groupby("morphology"):
        morph_breakdown[m] = {
            "n": int(len(grp)),
            "pct_archive": float(100.0 * len(grp) / n_tot),
            "n_unfitted_S1S2": int((grp["architecture"] == "unfitted_S1S2").sum()),
            "n_fitted_Mass": int((grp["architecture"] != "unfitted_S1S2").sum()),
            "frac_f_light_gt_heavy_pct": float(100.0 * grp["f_light_gt_heavy"].mean()),
            "frac_q_lt_0p2_pct": float(100.0 * (grp["q_phot_fold"] < 0.2).mean()),
            "frac_q_lt_0p35_pct": float(100.0 * (grp["q_phot_fold"] < 0.35).mean()),
            "med_q_fold": float(grp["q_phot_fold"].median()),
        }

    # Unfitted S1S2* discrete template repetition audit (proving GDR4 Docs Sec 11.7.4.1-11.7.4.2 random template draws!)
    s1s2_all = eb_all[eb_all["architecture"] == "unfitted_S1S2"]
    vc_q = s1s2_all["mass_ratio"].value_counts()
    s1s2_template_audit = {
        "n_rows": int(len(s1s2_all)),
        "pct_archive": float(100.0 * len(s1s2_all) / n_tot),
        "n_mass_ratio_error_null": int(s1s2_all["mass_ratio_error"].isna().sum()),
        "n_unique_q_values": int(len(vc_q)),
        "max_exact_repeat_count": int(vc_q.iloc[0]),
        "most_repeated_q_val": float(vc_q.index[0]),
        "n_q_values_repeated_ge_10x": int((vc_q >= 10).sum()),
        "n_rows_sharing_repeated_q_ge_2x": int(vc_q[vc_q >= 2].sum()),
        "q_min": float(s1s2_all["mass_ratio"].min()),
        "q_max": float(s1s2_all["mass_ratio"].max()),
        "q_fold_lt_0p2_pct": float(100.0 * (s1s2_all["q_phot_fold"] < 0.2).mean()),
        "both_f_lt_0p7_pct": float(100.0 * ((s1s2_all["fill_factor_primary"] < 0.7) & (s1s2_all["fill_factor_secondary"] < 0.7)).mean()),
        "top5_repeated_q": [{"q": float(k), "count": int(v)} for k, v in vc_q.head(5).items()],
    }

    print(f"  Total EclipsingBinary: {n_tot:,}")
    for k, v in morph_breakdown.items():
        print(f"    Morph {k:14s}: {v['n']:9,d} ({v['pct_archive']:5.2f}%) | f_light>f_heavy={v['frac_f_light_gt_heavy_pct']:5.1f}% | q<0.2={v['frac_q_lt_0p2_pct']:5.1f}% | unfitted S1S2={v['n_unfitted_S1S2']:,}")
    print(f"  Single-surface ^MassS[12]T: {arch_breakdown['single_surface_MassS1or2T']['n']:,} ({arch_breakdown['single_surface_MassS1or2T']['pct_archive']:.2f}%) | f_light>f_heavy={arch_breakdown['single_surface_MassS1or2T']['frac_f_light_gt_heavy_pct']:.2f}%")
    print(f"  Unfitted S1S2* seeds: {s1s2_template_audit['n_rows']:,} ({s1s2_template_audit['pct_archive']:.2f}%), {s1s2_template_audit['n_unique_q_values']:,} unique q, max repeat={s1s2_template_audit['max_exact_repeat_count']}x at q={s1s2_template_audit['most_repeated_q_val']:.6f}, range=[{s1s2_template_audit['q_min']:.5f}, {s1s2_template_audit['q_max']:.3f}]")

    # =========================================================================
    # 2. LOAD EB100 & BUILD PROPER-MOTION-PROPAGATED SB9 (HIPPARCOS + FULL TAP IF AVAILABLE)
    # =========================================================================
    print("\n=== 2. STRATIFIED CALIBRATION ACROSS EB100 & STRICTLY DISJOINT SB9 ===")
    eb100 = pd.read_csv(OUT / "eb100_matched_catalog.csv", dtype={"source_id": "int64"})
    # Merge temperatures & exact GOF/subtype from tbo for complete info
    eb_cols_extra = eb_all[["source_id", "temperature_primary", "temperature_secondary", "gof", "mass_ratio_error"]].drop_duplicates("source_id")
    eb100 = eb100.merge(eb_cols_extra, on="source_id", how="left", suffixes=("", "_tbo"))
    eb100["morphology"] = classify_morphology(eb100)
    eb100["architecture"] = classify_architecture(eb100)
    eb100["is_unfitted_S1S2"] = eb100["architecture"] == "unfitted_S1S2"
    eb100["f_light"] = np.where(eb100["mass_ratio"] <= 1.0, eb100["fill_factor_secondary"], eb100["fill_factor_primary"])
    eb100["f_heavy"] = np.where(eb100["mass_ratio"] <= 1.0, eb100["fill_factor_primary"], eb100["fill_factor_secondary"])
    eb100["f_light_gt_heavy"] = eb100["f_light"] > eb100["f_heavy"]
    eb100["f2_gt_f1"] = eb100["fill_factor_secondary"] > eb100["fill_factor_primary"]
    eb100["q_ref_fold"] = eb100["q_rv_fold"]
    # Formal sigma discrepancy for fitted Mass* solutions (folded q)
    # Propagate sigma(q_fold) = sigma(q) if q <= 1 else sigma(q) / q^2
    eb100["sigma_q_fold"] = np.where(eb100["mass_ratio"] <= 1.0, eb100["mass_ratio_error"], eb100["mass_ratio_error"] / (eb100["mass_ratio"] ** 2))
    eb100["z_score_formal"] = np.abs(eb100["q_ref_fold"] - eb100["q_phot_fold"]) / eb100["sigma_q_fold"]

    # Check top-10 worst in EB100
    top10 = eb100.sort_values("discrep_factor", ascending=False).head(10)
    n_top10_s1s2 = int(top10["is_unfitted_S1S2"].sum())
    mass_fail = eb100[(~eb100["is_unfitted_S1S2"]) & eb100["fail_2x"]]
    print(f"  EB100 (N={len(eb100)}): fail>2x={int(eb100['fail_2x'].sum())}/100, >10x={int(eb100['fail_10x'].sum())}/100")
    print(f"    Morphology in EB100: {eb100['morphology'].value_counts().to_dict()}")
    print(f"    Unfitted S1S2* in EB100: {int(eb100.loc[eb100['is_unfitted_S1S2'], 'fail_2x'].sum())}/{int(eb100['is_unfitted_S1S2'].sum())} fail >2x; {n_top10_s1s2}/10 of top-10 worst (>=9.3x)")
    print(f"    Fitted Mass* in EB100:   {int(mass_fail['fail_2x'].sum())}/{int((~eb100['is_unfitted_S1S2']).sum())} fail >2x; formal z-score range on failures = [{mass_fail['z_score_formal'].min():.1f}s, {mass_fail['z_score_formal'].max():.1f}s] (med={mass_fail['z_score_formal'].median():.1f}s)")
    print(f"    Fitted Mass* >10x failures z-scores:")
    for r in mass_fail.sort_values("discrep_factor", ascending=False).head(5).itertuples():
        print(f"      sid={r.source_id} ({r.k22_name or r.subtype}): q_phot={r.q_phot_fold:.5f}+/-{r.sigma_q_fold:.5f} vs q_RV={r.q_ref_fold:.5f} ({r.discrep_factor:.2f}x, {r.z_score_formal:.1f} sigma, GOF={r.gof_eb:.2f}, T1={r.temperature_primary:.0f}K, T2={r.temperature_secondary:.0f}K)")

    # Build Proper-Motion-Propagated Hipparcos-SB9 benchmark (J2017.5 -> J2000.0, dt = -17.5 yr)
    hg = pd.read_parquet(
        REPO / "code/wave8/track8A/cache/hgca_dr4_master.parquet",
        columns=["HIP", "dr4_source_id", "k22_name", "ra_dr4", "dec_dr4", "pmra_dr4", "pmdec_dr4", "gmag_dr4", "ruwe_dr4"],
    ).dropna(subset=["ra_dr4", "dec_dr4", "dr4_source_id"]).copy()
    dt_yr = -17.5
    pmra = pd.to_numeric(hg["pmra_dr4"], errors="coerce").fillna(0.0).to_numpy()
    pmdec = pd.to_numeric(hg["pmdec_dr4"], errors="coerce").fillna(0.0).to_numpy()
    dec_rad = np.deg2rad(hg["dec_dr4"].to_numpy(float))
    hg["ra_j2000"] = hg["ra_dr4"].to_numpy(float) + (pmra * dt_yr / 3.6e6) / np.cos(dec_rad)
    hg["dec_j2000"] = hg["dec_dr4"].to_numpy(float) + (pmdec * dt_yr / 3.6e6)

    sb9_m = pd.read_parquet(REPO / "code/wave8/track8A/cache/sb9_main.parquet")
    sb9_o = pd.read_parquet(REPO / "code/wave8/track8A/cache/sb9_orbits.parquet")
    sb9_o["Per_num"] = pd.to_numeric(sb9_o["Per"], errors="coerce")
    sb9_o["K1_num"] = pd.to_numeric(sb9_o["K1"], errors="coerce")
    sb9_o["K2_num"] = pd.to_numeric(sb9_o["K2"], errors="coerce")
    sb9_sb2 = sb9_o[(sb9_o["Per_num"] > 0) & (sb9_o["K1_num"] > 0) & (sb9_o["K2_num"] > 0)].merge(
        sb9_m[["Seq", "RAJ2000", "DEJ2000", "Name", "Sp1", "Sp2"]], on="Seq", how="left"
    )
    c_sb9 = SkyCoord(sb9_sb2["RAJ2000"].astype(str).tolist(), sb9_sb2["DEJ2000"].astype(str).tolist(), unit=(u.hourangle, u.deg))
    c_hg_j2000 = SkyCoord(hg["ra_j2000"].to_numpy() * u.deg, hg["dec_j2000"].to_numpy() * u.deg)
    idx, sep, _ = c_sb9.match_to_catalog_sky(c_hg_j2000)
    sb9_sb2["sep_pm_as"] = sep.arcsec
    sb9_sb2["dr4_source_id"] = hg["dr4_source_id"].to_numpy(dtype=np.int64)[idx]
    sb9_sb2["HIP"] = hg["HIP"].to_numpy()[idx]
    sb9_sb2["gmag_dr4"] = hg["gmag_dr4"].to_numpy()[idx]

    veb_sb9 = pd.read_csv(RT9C / "sb9_76_vari_eb.csv", dtype={"source_id": "int64"})

    def build_sb9_table(cat_df: pd.DataFrame, max_sep: float = 5.0) -> pd.DataFrame:
        hit = sb9_sb2[sb9_sb2["sep_pm_as"] < max_sep]
        mm = cat_df.merge(hit, left_on="source_id", right_on="dr4_source_id")
        mm["dp_rel"] = np.abs(mm["period"] - mm["Per_num"]) / mm["Per_num"]
        s = mm[(mm["dp_rel"] < 0.005) & mm["mass_ratio"].notna() & (mm["mass_ratio"] > 0)].sort_values("dp_rel").drop_duplicates("source_id").copy()
        s = s.merge(veb_sb9, on="source_id", how="left")
        s["morphology"] = classify_morphology(s)
        s["architecture"] = classify_architecture(s)
        s["is_unfitted_S1S2"] = s["architecture"] == "unfitted_S1S2"
        s["q_phot_fold"] = np.minimum(s["mass_ratio"], 1.0 / s["mass_ratio"])
        s["q_ref_fold"] = np.minimum(s["K1_num"] / s["K2_num"], s["K2_num"] / s["K1_num"])
        s["discrep_factor"] = np.maximum(s["q_phot_fold"] / s["q_ref_fold"], s["q_ref_fold"] / s["q_phot_fold"])
        s["fail_2x"] = s["discrep_factor"] > 2.0
        s["fail_10x"] = s["discrep_factor"] > 10.0
        s["f_light"] = np.where(s["mass_ratio"] <= 1.0, s["fill_factor_secondary"], s["fill_factor_primary"])
        s["f_heavy"] = np.where(s["mass_ratio"] <= 1.0, s["fill_factor_primary"], s["fill_factor_secondary"])
        s["f_light_gt_heavy"] = s["f_light"] > s["f_heavy"]
        s["f2_gt_f1"] = s["fill_factor_secondary"] > s["fill_factor_primary"]
        s["gof_eb"] = s["gof"]
        s["sigma_q_fold"] = np.where(s["mass_ratio"] <= 1.0, s["mass_ratio_error"], s["mass_ratio_error"] / (s["mass_ratio"] ** 2))
        s["z_score_formal"] = np.abs(s["q_ref_fold"] - s["q_phot_fold"]) / s["sigma_q_fold"]
        return s

    sb9_all76 = build_sb9_table(eb_all, max_sep=5.0)
    eb100_sids = set(eb100["source_id"].tolist())
    sb9_disj = sb9_all76[~sb9_all76["source_id"].isin(eb100_sids)].copy()
    essb2_sb9 = build_sb9_table(essb2_all, max_sep=5.0)

    print(f"  Hipparcos-SB9 PM-propagated (sep<5\"): total={len(sb9_all76)} ({int(sb9_all76['fail_2x'].sum())} >2x, {int(sb9_all76['fail_10x'].sum())} >10x)")
    print(f"  Strictly disjoint SB9 (excl. {len(sb9_all76)-len(sb9_disj)} EB100 overlap): N={len(sb9_disj)} ({int(sb9_disj['fail_2x'].sum())} >2x, {int(sb9_disj['fail_10x'].sum())} >10x)")
    print(f"  Joint EclipsingSpectroSB2 vs SB9: N={len(essb2_sb9)} ({int(essb2_sb9['fail_2x'].sum())}/{len(essb2_sb9)} >2x, max={essb2_sb9['discrep_factor'].max():.3f}x)")

    # Print detailed breakdown for SB9 all76 and SB9 disjoint68
    def print_strat(name: str, d: pd.DataFrame) -> Dict[str, Any]:
        print(f"\n  --- {name} (N={len(d)}) ---")
        out = {"overall": subgroup_summary(d), "by_stratum": {}, "overcontact_depth_split": {}, "retracted_rule_tests": {}}
        strata = {
            "detached_unfitted_S1S2": (d["morphology"] == "detached") & d["is_unfitted_S1S2"],
            "detached_fitted_Mass": (d["morphology"] == "detached") & (~d["is_unfitted_S1S2"]),
            "detached_all": (d["morphology"] == "detached"),
            "semi_detached": (d["morphology"] == "semi_detached"),
            "overcontact_all": (d["morphology"] == "overcontact"),
            "non_contact_fitted_Mass": (d["morphology"] != "overcontact") & (~d["is_unfitted_S1S2"]),
            "all_unfitted_S1S2": d["is_unfitted_S1S2"],
            "all_fitted_Mass": ~d["is_unfitted_S1S2"],
        }
        for sname, mask in strata.items():
            st = subgroup_summary(d[mask])
            out["by_stratum"][sname] = st
            print(f"    {sname:26s}: {st['fail_2x']:2d}/{st['n']:3d} ({st['rate_2x_pct']:5.1f}%, CI [{st['ci95_pct'][0]:4.1f},{st['ci95_pct'][1]:4.1f}]) >2x | {st['fail_10x']:2d} >10x")

        # Overcontact depth split (>= 0.35 vs < 0.35 mag — Terrell & Wilson 2005!)
        oc = d[d["morphology"] == "overcontact"]
        if len(oc) >= 5 and oc["derived_primary_ecl_depth"].notna().sum() >= 5:
            oc_deep = oc[oc["derived_primary_ecl_depth"] >= 0.35]
            oc_shal = oc[oc["derived_primary_ecl_depth"] < 0.35]
            _, p_oc = fisher_exact([[int(oc_shal["fail_2x"].sum()), int((~oc_shal["fail_2x"]).sum())],
                                    [int(oc_deep["fail_2x"].sum()), int((~oc_deep["fail_2x"]).sum())]])
            out["overcontact_depth_split"] = {
                "deep_ge_0p35": subgroup_summary(oc_deep),
                "shallow_lt_0p35": subgroup_summary(oc_shal),
                "fisher_p": float(p_oc),
            }
            print(f"    Overcontact depth>=0.35: {int(oc_deep['fail_2x'].sum())}/{len(oc_deep)} ({100*oc_deep['fail_2x'].mean():.1f}%) vs <0.35: {int(oc_shal['fail_2x'].sum())}/{len(oc_shal)} ({100*oc_shal['fail_2x'].mean():.1f}%), Fisher p={p_oc:.4g}")

        # Test RETRACTED Stage 1 rules (f2 > f1, f_light > f_heavy, Safe Zone f2 <= f1 & depth >= 0.55)
        for rname, mask in [
            ("retracted_f2_gt_f1", d["f2_gt_f1"]),
            ("retracted_f_light_gt_heavy", d["f_light_gt_heavy"]),
            ("retracted_safe_f2le_d55", (~d["f2_gt_f1"]) & (d["derived_primary_ecl_depth"] >= 0.55)),
            ("retracted_safe_flle_d55", (~d["f_light_gt_heavy"]) & (d["derived_primary_ecl_depth"] >= 0.55)),
            ("validated_qphot_lt_0p35", d["q_phot_fold"] < 0.35),
            ("validated_qphot_ge_0p35_and_fitted", (d["q_phot_fold"] >= 0.35) & (~d["is_unfitted_S1S2"])),
        ]:
            a = d[mask]; b = d[~mask]
            p_f = float(fisher_exact([[int(a["fail_2x"].sum()), int((~a["fail_2x"]).sum())],
                                      [int(b["fail_2x"].sum()), int((~b["fail_2x"]).sum())]])[1]) if (len(a) > 0 and len(b) > 0) else None
            out["retracted_rule_tests"][rname] = {
                "in_rule": subgroup_summary(a),
                "out_rule": subgroup_summary(b),
                "fisher_p": p_f,
            }
            print(f"    Rule {rname:34s}: in={int(a['fail_2x'].sum()):2d}/{len(a):2d} ({100*a['fail_2x'].mean() if len(a) else 0:5.1f}%) vs out={int(b['fail_2x'].sum()):2d}/{len(b):2d} ({100*b['fail_2x'].mean() if len(b) else 0:5.1f}%), Fisher p={p_f}")
        return out

    strat_eb100 = print_strat("EB100 (Gaia DR4 EB x SB2)", eb100)
    strat_sb9_all = print_strat("SB9 Hipparcos All (N=76)", sb9_all76)
    strat_sb9_disj = print_strat("SB9 Hipparcos Disjoint (N=68)", sb9_disj)

    # Check if full all-SB9 ESA TAP file exists (bonus!)
    full_sb9_tap_path = CACHE / "sb9_all_dr4_eb_tap.csv"
    strat_sb9_full = None
    sb9_full_disj = None
    if full_sb9_tap_path.is_file():
        print("\n=== BONUS: FULL ALL-SB9 ESA TAP CROSS-MATCH (BEYOND HIPPARCOS!) ===")
        raw_tap = pd.read_csv(full_sb9_tap_path, dtype={"source_id": "int64"})
        # PM propagate J2017.5 -> J2000.0 for exact separation check
        pmr = pd.to_numeric(raw_tap["pmra"], errors="coerce").fillna(0.0).to_numpy()
        pmd = pd.to_numeric(raw_tap["pmdec"], errors="coerce").fillna(0.0).to_numpy()
        ra0 = raw_tap["ra"].to_numpy(float) + (pmr * (-17.5) / 3.6e6) / np.cos(np.deg2rad(raw_tap["dec"].to_numpy(float)))
        dec0 = raw_tap["dec"].to_numpy(float) + (pmd * (-17.5) / 3.6e6)
        c1 = SkyCoord(ra0 * u.deg, dec0 * u.deg)
        c2 = SkyCoord(raw_tap["sb9_ra"].to_numpy(float) * u.deg, raw_tap["sb9_dec"].to_numpy(float) * u.deg)
        raw_tap["sep_pm_as"] = c1.separation(c2).arcsec
        raw_tap = raw_tap[raw_tap["sep_pm_as"] < 5.0].copy()
        # Join SB9 orbits
        mm = raw_tap.merge(sb9_sb2[["Seq", "Per_num", "K1_num", "K2_num", "Name", "Sp1", "Sp2"]], left_on="seq", right_on="Seq")
        mm["dp_rel"] = np.abs(mm["period"] - mm["Per_num"]) / mm["Per_num"]
        mm = mm[(mm["dp_rel"] < 0.005) & mm["mass_ratio"].notna() & (mm["mass_ratio"] > 0)].sort_values(["dp_rel", "sep_pm_as"])

        def prep_tap_sub(sol_type: str) -> pd.DataFrame:
            s = mm[mm["solution_type"] == sol_type].drop_duplicates("source_id").copy()
            s["morphology"] = classify_morphology(s)
            s["architecture"] = classify_architecture(s)
            s["is_unfitted_S1S2"] = s["architecture"] == "unfitted_S1S2"
            s["q_phot_fold"] = np.minimum(s["mass_ratio"], 1.0 / s["mass_ratio"])
            s["q_ref_fold"] = np.minimum(s["K1_num"] / s["K2_num"], s["K2_num"] / s["K1_num"])
            s["discrep_factor"] = np.maximum(s["q_phot_fold"] / s["q_ref_fold"], s["q_ref_fold"] / s["q_phot_fold"])
            s["fail_2x"] = s["discrep_factor"] > 2.0
            s["fail_10x"] = s["discrep_factor"] > 10.0
            s["f_light"] = np.where(s["mass_ratio"] <= 1.0, s["fill_factor_secondary"], s["fill_factor_primary"])
            s["f_heavy"] = np.where(s["mass_ratio"] <= 1.0, s["fill_factor_primary"], s["fill_factor_secondary"])
            s["f_light_gt_heavy"] = s["f_light"] > s["f_heavy"]
            s["f2_gt_f1"] = s["fill_factor_secondary"] > s["fill_factor_primary"]
            s["gof_eb"] = s["gof"]
            s["sigma_q_fold"] = np.where(s["mass_ratio"] <= 1.0, s["mass_ratio_error"], s["mass_ratio_error"] / (s["mass_ratio"] ** 2))
            s["z_score_formal"] = np.abs(s["q_ref_fold"] - s["q_phot_fold"]) / s["sigma_q_fold"]
            return s

        sb9_full_eb = prep_tap_sub("EclipsingBinary")
        sb9_full_disj = sb9_full_eb[~sb9_full_eb["source_id"].isin(eb100_sids)].copy()
        sb9_full_essb2 = prep_tap_sub("EclipsingSpectroSB2")
        strat_sb9_full = {
            "all_eb": print_strat("Full All-SB9 TAP EclipsingBinary", sb9_full_eb),
            "disjoint_from_eb100": print_strat("Full All-SB9 TAP Disjoint from EB100", sb9_full_disj),
            "all_essb2": subgroup_summary(sb9_full_essb2),
        }
        print(f"  Full All-SB9 Joint EclipsingSpectroSB2: {int(sb9_full_essb2['fail_2x'].sum())}/{len(sb9_full_essb2)} >2x (max={sb9_full_essb2['discrep_factor'].max():.3f}x)")

    # =========================================================================
    # 3. NESTED OUT-OF-SAMPLE PREDICTIVE MODELS (CODEX EXACT SPECIFICATION)
    # =========================================================================
    print("\n=== 3. NESTED OUT-OF-SAMPLE PREDICTIVE MODELS ===")
    oos_all = eval_nested_models(eb100, sb9_disj, "Train=EB100 (N=100) -> Test=Disjoint Hipparcos-SB9 (N=68)")
    oos_noncontact = eval_nested_models(
        eb100,
        sb9_disj[sb9_disj["morphology"] != "overcontact"],
        "Train=EB100 (N=100) -> Test=Disjoint Hipparcos-SB9 Non-Contact (Detached+SemiDet)",
    )
    oos_detached = eval_nested_models(
        eb100[eb100["morphology"] == "detached"],
        sb9_disj[sb9_disj["morphology"] == "detached"],
        "Train=EB100 Detached -> Test=Disjoint Hipparcos-SB9 Detached",
    )
    cv_sb9 = eval_cv_models(sb9_disj, "5-Fold Stratified CV within Disjoint Hipparcos-SB9 (All Morphologies)")

    for blk in (oos_all, oos_noncontact, oos_detached):
        print(f"\n  [{blk['label']}] (train={blk['n_train']}, test={blk['n_test']}, pos={blk['test_pos']})")
        print(f"    In-sample LRT beyond log10(q_phot): f_light>f_heavy p={blk['train_lrt_beyond_qphot']['f_light_gt_heavy_p']:.4g}, f2>f1 p={blk['train_lrt_beyond_qphot']['f2_gt_f1_p']:.4g}")
        for mname, mv in blk["models"].items():
            print(f"    {mname:24s}: train_AUC={mv['train_auc']:.3f} | test_AUC={mv['test_auc']:.3f} [{mv['test_auc_ci95'][0]:.3f},{mv['test_auc_ci95'][1]:.3f}] (unreg {mv['test_auc_unreg']:.3f}) | PR-AUC={mv['test_pr_auc']:.3f} | Brier={mv['test_brier']:.3f} | P={mv['test_precision_0p5']:.2f} R={mv['test_recall_0p5']:.2f}")

    print(f"\n  [{cv_sb9['label']}]")
    for mname, mv in cv_sb9["models"].items():
        print(f"    {mname:30s}: OOF_AUC={mv['oof_auc']:.3f} [{mv['oof_auc_ci95'][0]:.3f},{mv['oof_auc_ci95'][1]:.3f}] | Brier={mv['oof_brier']:.3f} | P={mv['oof_precision_0p5']:.2f} R={mv['oof_recall_0p5']:.2f}")

    oos_full_sb9 = None
    if sb9_full_disj is not None and len(sb9_full_disj) > len(sb9_disj):
        oos_full_sb9 = eval_nested_models(eb100, sb9_full_disj, f"Train=EB100 -> Test=Full All-SB9 Disjoint (N={len(sb9_full_disj)})")
        print(f"\n  [{oos_full_sb9['label']}]")
        for mname, mv in oos_full_sb9["models"].items():
            print(f"    {mname:24s}: test_AUC={mv['test_auc']:.3f} [{mv['test_auc_ci95'][0]:.3f},{mv['test_auc_ci95'][1]:.3f}] | PR-AUC={mv['test_pr_auc']:.3f} | Brier={mv['test_brier']:.3f} | P={mv['test_precision_0p5']:.2f} R={mv['test_recall_0p5']:.2f}")

    # Export clean disjoint SB9 catalog (preserving int64 source_id!)
    sb9_export_cols = [
        "source_id", "HIP", "Name", "subtype", "morphology", "architecture", "period", "Per_num",
        "mass_ratio", "mass_ratio_error", "q_phot_fold", "q_ref_fold", "discrep_factor", "fail_2x", "fail_10x",
        "z_score_formal", "fill_factor_primary", "fill_factor_secondary", "inclination", "gof_eb",
        "derived_primary_ecl_depth", "derived_secondary_ecl_depth", "sep_pm_as",
    ]
    sb9_disj[sb9_export_cols].sort_values("discrep_factor", ascending=False).to_csv(OUT / "sb9_disjoint_calibrated_catalog.csv", index=False)

    # Kappa1 Ind (BG Ind) exact reworked dossier
    k1 = eb100[eb100["source_id"] == 6410494364389396992].iloc[0]
    k1_orb = tbo[(tbo["source_id"] == 6410494364389396992) & (tbo["solution_type"] == "Orbital")].iloc[0]
    kappa1_dossier = {
        "source_id": int(k1["source_id"]),
        "name": "BG Ind (HIP 108478 / kappa1 Ind / HD 208496)",
        "literature_nature": "Nearest compact doubly eclipsing 2+2 hierarchical quadruple (P_A=1.464 d, P_B=0.528 d, P_out=721 d; Rozyczka et al. 2011; Borkovits et al. 2021)",
        "eb_subtype": str(k1["subtype"]),
        "q_phot": float(k1["mass_ratio"]),
        "q_phot_error": float(k1["mass_ratio_error"]),
        "q_rv_gaia": float(k1["q_rv_fold"]),
        "q_sb9": float(k1["sb9_K1"] / k1["sb9_K2"]),
        "discrep_vs_gaia": float(k1["discrep_factor"]),
        "discrep_vs_sb9": float((k1["sb9_K1"] / k1["sb9_K2"]) / k1["mass_ratio"]),
        "formal_z_vs_gaia": float(k1["z_score_formal"]),
        "formal_z_vs_sb9": float(abs((k1["sb9_K1"] / k1["sb9_K2"]) - k1["mass_ratio"]) / k1["mass_ratio_error"]),
        "fill_factor_primary": float(k1["fill_factor_primary"]),
        "fill_factor_secondary": float(k1["fill_factor_secondary"]),
        "inclination_deg": float(k1["inclination"]),
        "gof_eb": float(k1["gof_eb"]),
        "primary_ecl_depth_mag": float(k1["derived_primary_ecl_depth"]),
        "temperature_primary_K": float(k1["temperature_primary"]),
        "temperature_secondary_K": float(k1["temperature_secondary"]),
        "dr4_outer_orbital_period_d": float(k1_orb["period"]),
        "dr4_mo_outer_period_d": float(k1["period2"]),
        "caveat": "Single-band G fit (subtype MassS1S2T1) leaves T2 fixed to random template seed per GDR4 Docs Sec. 11.7.4.2; third light from the 2+2 quadruple, detached inclination-fill-factor degeneracy, and poor convergence (GOF=9.73) all plausibly contribute.",
    }

    # Build publication-grade figures
    build_reworked_figures(eb100, sb9_all76, sb9_disj, essb2_sb9, morph_breakdown, arch_breakdown, oos_all, oos_noncontact)

    receipt = {
        "official_gdr4_documentation": {
            "datamodel_nss_two_body_orbit": "mass_ratio 'is provided for EclipsingBinary and EclipsingSpectro solutions, but is well constrained for EclipsingSpectroSB2 solutions only (cf. documentation).'",
            "solver_sec_11_7_4_1_and_2": "When both global-optimizer fill factors < 0.7, mass_ratio is NOT fitted during local optimization (kept fixed to best-matched synthetic LC template drawn from q in [0.2, 50], relabeled to [0.02, 50]; mass_ratio_error IS NULL).",
            "known_issues_2026_12_02": "560 EclipsingSpectroSBx (536 SB1, 24 SB2) excluded due to rescaled F2; 686 EclipsingSpectroSBx (582 SB1, 104 SB2) require component-swap corrections.",
        },
        "retracted_stage1_claims": [
            "RETRACTED: '85.4% archive-wide danger zone' (invalidly extrapolated detached-EB f_light > f_heavy onto 689,041 overcontact binaries [58.3% of archive], where f_light > f_heavy is a shared-equipotential geometric tautology).",
            "RETRACTED: 'f2 > f1 predicts failure' (collapses out-of-sample on disjoint SB9: Fisher p = 0.77-1.00; adds zero LRT gain beyond log10(q_phot_fold)).",
            "RETRACTED: 'Safe Zone: f2 <= f1 & depth >= 0.55 mag' (collapses out-of-sample on disjoint SB9).",
            "RETRACTED: Describing S1S2* unfitted templates as a 'fixed prior' (they are unfitted global-optimizer random template seeds drawn from q in [0.02, 50]).",
        ],
        "archive_1p18M_decomposition": {
            "n_total": n_tot,
            "by_architecture": arch_breakdown,
            "by_morphology": morph_breakdown,
            "s1s2_template_audit": s1s2_template_audit,
        },
        "stratified_benchmarks": {
            "eb100": strat_eb100,
            "sb9_hipparcos_all76": strat_sb9_all,
            "sb9_hipparcos_disjoint68": strat_sb9_disj,
            "essb2_vs_sb9": subgroup_summary(essb2_sb9),
            "sb9_full_tap_bonus": strat_sb9_full,
        },
        "nested_predictive_models": {
            "oos_eb100_to_sb9_disjoint68": oos_all,
            "oos_eb100_to_sb9_disjoint_noncontact": oos_noncontact,
            "oos_eb100_to_sb9_disjoint_detached": oos_detached,
            "cv5_within_sb9_disjoint68": cv_sb9,
            "oos_eb100_to_full_sb9_bonus": oos_full_sb9,
        },
        "fitted_mass_formal_error_underestimation": {
            "eb100_mass_fail_n": int(len(mass_fail)),
            "eb100_mass_fail_z_min": float(mass_fail["z_score_formal"].min()),
            "eb100_mass_fail_z_median": float(mass_fail["z_score_formal"].median()),
            "eb100_mass_fail_z_max": float(mass_fail["z_score_formal"].max()),
            "eb100_mass_fail_gt10x_z": [
                {
                    "source_id": int(r.source_id),
                    "name": str(r.k22_name) if pd.notna(r.k22_name) else str(r.subtype),
                    "q_phot": float(r.q_phot_fold),
                    "sigma_q": float(r.sigma_q_fold),
                    "q_rv": float(r.q_ref_fold),
                    "factor": float(r.discrep_factor),
                    "z_sigma": float(r.z_score_formal),
                }
                for r in mass_fail[mass_fail["fail_10x"]].sort_values("discrep_factor", ascending=False).itertuples()
            ],
        },
        "showcase_kappa1_ind_bg_ind": kappa1_dossier,
    }
    rec_path = OUT / "step3_reworked_eb_calibration_receipt.json"
    rec_path.write_text(json.dumps(receipt, indent=2, default=str), encoding="utf-8")
    print(f"\nWrote {rec_path} ({rec_path.stat().st_size:,} B)")
    return receipt


def build_reworked_figures(
    eb100: pd.DataFrame,
    sb9_all: pd.DataFrame,
    sb9_disj: pd.DataFrame,
    essb2_sb9: pd.DataFrame,
    morph_breakdown: Dict[str, Any],
    arch_breakdown: Dict[str, Any],
    oos_all: Dict[str, Any],
    oos_noncontact: Dict[str, Any],
) -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Helvetica", "Arial"],
        "font.size": 7.8,
        "axes.titlesize": 8.0,
        "axes.titleweight": "bold",
        "axes.labelsize": 7.8,
        "xtick.labelsize": 7.0,
        "ytick.labelsize": 7.0,
        "legend.fontsize": 6.1,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.facecolor": "white",
        "axes.facecolor": "#fafafa",
        "axes.grid": True,
        "grid.alpha": 0.28,
        "grid.linestyle": "--",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })

    fig, axes = plt.subplots(2, 2, figsize=(7.2, 5.55))

    # =========================================================================
    # Panel (a): Photometric vs Spectroscopic q_fold by Model Family & Morphology
    # =========================================================================
    ax = axes[0, 0]
    xg = np.logspace(np.log10(0.025), 0.0, 200)
    ax.fill_between(xg, np.clip(xg / 2.0, 0.02, 1.08), np.clip(xg * 2.0, 0.02, 1.08), color="#cbd5e1", alpha=0.32, zorder=1)
    ax.plot(xg, xg, "-", color="#0f172a", lw=1.0, zorder=2)
    ax.plot(xg, xg / 2.0, "--", color="#64748b", lw=0.8, zorder=2)
    ax.plot(xg, np.minimum(xg * 2.0, 1.08), "--", color="#64748b", lw=0.8, zorder=2)
    ax.plot(xg, xg / 10.0, ":", color="#991b1b", lw=0.9, zorder=2)

    # Combine EB100 + disjoint SB9 (ALL 168 systems plotted — zero omitted!)
    d_s1s2 = pd.concat([eb100[eb100["is_unfitted_S1S2"]], sb9_disj[sb9_disj["is_unfitted_S1S2"]]], ignore_index=True)
    d_det_m = pd.concat([
        eb100[(~eb100["is_unfitted_S1S2"]) & (eb100["morphology"] != "overcontact")],
        sb9_disj[(~sb9_disj["is_unfitted_S1S2"]) & (sb9_disj["morphology"] != "overcontact")],
    ], ignore_index=True)
    d_eb_oc = eb100[eb100["morphology"] == "overcontact"]
    d_oc = sb9_disj[sb9_disj["morphology"] == "overcontact"]
    d_oc_deep = d_oc[d_oc["derived_primary_ecl_depth"] >= 0.35]
    d_oc_shal = d_oc[d_oc["derived_primary_ecl_depth"] < 0.35]

    ax.scatter(essb2_sb9["q_ref_fold"], essb2_sb9["q_phot_fold"], s=19, marker="^", color="#15803d", alpha=0.78, edgecolor="#052e16", lw=0.35, zorder=3, label=f"EclipsingSpectroSB2 ({len(essb2_sb9)}; 0 fail)")
    ax.scatter(d_oc_deep["q_ref_fold"], d_oc_deep["q_phot_fold"], s=23, marker="o", color="#0284c7", alpha=0.88, edgecolor="#0c4a6e", lw=0.45, zorder=4, label=f"SB9 contact-like d≥0.35 ({len(d_oc_deep)}; 0 fail)")
    ax.scatter(d_oc_shal["q_ref_fold"], d_oc_shal["q_phot_fold"], s=25, marker="o", facecolors="white", edgecolors="#0284c7", lw=1.1, zorder=4, label=f"SB9 contact-like d<0.35 ({len(d_oc_shal)}; {int(d_oc_shal['fail_2x'].sum())} fail)")
    ax.scatter(d_eb_oc["q_ref_fold"], d_eb_oc["q_phot_fold"], s=27, marker="p", color="#0d9488", alpha=0.92, edgecolor="#134e4a", lw=0.5, zorder=5, label=f"EB100 contact-like ({len(d_eb_oc)}; {int(d_eb_oc['fail_2x'].sum())} fail)")
    ax.scatter(d_det_m["q_ref_fold"], d_det_m["q_phot_fold"], s=23, marker="s", color="#ea580c", alpha=0.85, edgecolor="#431407", lw=0.4, zorder=5, label=f"Det/SD fitted Mass* ({len(d_det_m)}; {int(d_det_m['fail_2x'].sum())} fail)")
    ax.scatter(d_s1s2["q_ref_fold"], d_s1s2["q_phot_fold"], s=22, marker="D", color="#dc2626", alpha=0.80, edgecolor="#450a0a", lw=0.4, zorder=5, label=f"Unfitted S1S2* seeds ({len(d_s1s2)}; {int(d_s1s2['fail_2x'].sum())} fail)")

    # Highlight BG Ind / kappa1 Ind — formal photometric-error multiple (no physical sigma claim!)
    k1 = eb100[eb100["source_id"] == 6410494364389396992].iloc[0]
    ax.scatter([k1["q_ref_fold"]], [k1["q_phot_fold"]], s=76, marker="*", color="#facc15", edgecolor="#0f172a", lw=0.85, zorder=7)
    ax.annotate("BG Ind (κ¹ Ind)\n0.050±0.014 vs 0.89\n(17.8×; 61× σ_phot)",
                xy=(k1["q_ref_fold"] * 0.94, k1["q_phot_fold"]), xytext=(0.052, 0.022),
                arrowprops=dict(arrowstyle="->", color="#0f172a", lw=0.9, connectionstyle="arc3,rad=-0.10"),
                fontsize=5.5, fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.18", fc="#fefce8", ec="#ca8a04", lw=0.7), zorder=8)

    ax.text(0.056, 0.078, "1:1", fontsize=6.2, color="#334155", rotation=37)
    ax.text(0.42, 0.053, "10×", fontsize=6.0, color="#991b1b")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(0.045, 1.14); ax.set_ylim(0.018, 1.18)
    ax.set_xlabel(r"Spectroscopic Mass Ratio $q_{\mathrm{RV,fold}}$")
    ax.set_ylabel(r"Gaia DR4 Photometric $q_{\mathrm{phot,fold}}$")
    ax.set_title("(a) DR4 Photometric vs. SB2 Mass Ratio (All 168 + 40 ESSB2)", fontsize=7.3)
    ax.legend(loc="upper left", fontsize=4.9, frameon=True, framealpha=0.95)

    # =========================================================================
    # Panel (b): Morphology-Stratified >2x Failure Rates (Wilson 95% CIs)
    # =========================================================================
    ax = axes[0, 1]
    sb9_det_m = sb9_disj[(sb9_disj["morphology"] == "detached") & (~sb9_disj["is_unfitted_S1S2"])]
    sb9_det_s = sb9_disj[(sb9_disj["morphology"] == "detached") & sb9_disj["is_unfitted_S1S2"]]
    eb_det_m = eb100[(eb100["morphology"] == "detached") & (~eb100["is_unfitted_S1S2"])]
    eb_det_s = eb100[eb100["is_unfitted_S1S2"]]
    oc_all_sb9 = sb9_all[sb9_all["morphology"] == "overcontact"]
    oc_deep_all = oc_all_sb9[oc_all_sb9["derived_primary_ecl_depth"] >= 0.35]
    oc_shal_all = oc_all_sb9[oc_all_sb9["derived_primary_ecl_depth"] < 0.35]

    bars_spec = [
        ("EclipsingSpectroSB2\n(vs SB9; 429 arch)", int(essb2_sb9["fail_2x"].sum()), len(essb2_sb9), "#15803d"),
        ("Contact-like d≥0.35\n(SB9; 58.3% arch)", int(oc_deep_all["fail_2x"].sum()), len(oc_deep_all), "#0284c7"),
        ("Contact-like d<0.35\n(SB9 shallow)", int(oc_shal_all["fail_2x"].sum()), len(oc_shal_all), "#0ea5e9"),
        ("Unfitted S1S2* seeds\n(EB100; 8.7% arch)", int(eb_det_s["fail_2x"].sum()), len(eb_det_s), "#dc2626"),
        ("Unfitted S1S2* seeds\n(Disjoint SB9)", int(sb9_det_s["fail_2x"].sum()), len(sb9_det_s), "#ef4444"),
        ("Fitted Detached Mass*\n(Disjoint SB9)", int(sb9_det_m["fail_2x"].sum()), len(sb9_det_m), "#f97316"),
        ("Fitted Detached Mass*\n(EB100; 24.2% arch)", int(eb_det_m["fail_2x"].sum()), len(eb_det_m), "#ea580c"),
    ]
    yb = np.arange(len(bars_spec))
    for yi, (lbl, k, n, col) in zip(yb, bars_spec):
        p, lo, hi = wilson_ci(k, n)
        ax.barh(yi, p, height=0.60, color=col, alpha=0.86, edgecolor="#1e293b", lw=0.5, zorder=3)
        ax.errorbar(p, yi, xerr=[[max(0.0, p - lo)], [max(0.0, hi - p)]], fmt="none", ecolor="#0f172a", capsize=2.2, lw=0.9, zorder=4)
        ax.text(hi + 2.2, yi, f"{k}/{n} ({p:.1f}%)", va="center", ha="left", fontsize=6.2, fontweight="bold", color="#0f172a")
    ax.set_yticks(yb); ax.set_yticklabels([b[0] for b in bars_spec], fontsize=6.1)
    ax.set_xlim(0, 92)
    ax.set_xlabel("Disagreement Rate > 2× vs. SB2 (%, Wilson 95% CI)")
    ax.set_title("(b) Failure Rates Stratified by Architecture & Morphology", fontsize=7.4)

    # =========================================================================
    # Panel (c): Out-of-Sample ROC Curves (EB100 -> Disjoint SB9, N=68)
    # =========================================================================
    ax = axes[1, 0]
    ax.plot([0, 1], [0, 1], ":", color="#94a3b8", lw=1.0, label="Random chance (AUC = 0.50)")
    roc_items = [
        ("M1_qphot_only", r"M1: $\log_{10} q_{\mathrm{phot}}$ alone", "#1d4ed8", "-", 1.8),
        ("M2_plus_arch_incl_gof", r"M2: + arch + $i$ + GOF", "#0f766e", "--", 1.4),
        ("M3a_plus_depth_flight", r"M3: + depth + $f_{\mathrm{light}}>f_{\mathrm{heavy}}$", "#ea580c", "-.", 1.3),
        ("M_f2gtf1_only", r"Fill-factor $f_2 > f_1$ alone", "#dc2626", ":", 1.5),
    ]
    for mkey, lbl, col, ls, lw in roc_items:
        mv = oos_all["models"][mkey]
        ax.plot(mv["roc_fpr"], mv["roc_tpr"], ls=ls, color=col, lw=lw, label=f"{lbl} (AUC={mv['test_auc']:.2f})")
    ax.set_xlim(-0.02, 1.02); ax.set_ylim(-0.02, 1.04)
    ax.set_xlabel("False Positive Rate (Disjoint SB9, N = 68)")
    ax.set_ylabel("True Positive Rate (> 2× Failure)")
    ax.set_title("(c) Out-of-Sample Predictive Power (EB100 → Disjoint SB9)", fontsize=7.4)
    ax.legend(loc="lower right", fontsize=5.6, frameon=True, framealpha=0.95)

    # =========================================================================
    # Panel (d): Overcontact Eclipse-Depth Physics (Terrell & Wilson 2005)
    #            + Detached Fitted Mass* Residual Comparison
    # =========================================================================
    ax = axes[1, 1]
    ax.axhline(2.0, color="#c53030", ls="--", lw=1.0, label="2× disagreement threshold")
    ax.axvline(0.35, color="#0284c7", ls="-.", lw=1.0, label="Depth = 0.35 mag (exploratory)")

    # Plot SB9 contact-like (all 29 in SB9) vs Detached/Semi-Detached fitted Mass* (exact N=63 matching Panel a!)
    oc_plot = sb9_all[sb9_all["morphology"] == "overcontact"].dropna(subset=["derived_primary_ecl_depth"])
    det_m_plot = pd.concat([
        eb100[(eb100["morphology"] != "overcontact") & (~eb100["is_unfitted_S1S2"])],
        sb9_disj[(sb9_disj["morphology"] != "overcontact") & (~sb9_disj["is_unfitted_S1S2"])],
    ], ignore_index=True).dropna(subset=["derived_primary_ecl_depth"])

    ax.scatter(det_m_plot["derived_primary_ecl_depth"], det_m_plot["discrep_factor"], s=22, marker="s", color="#ea580c", alpha=0.72, edgecolor="#431407", lw=0.4, zorder=3, label=f"Fitted Det/SD Mass* (N={len(det_m_plot)})")
    ax.scatter(oc_plot["derived_primary_ecl_depth"], oc_plot["discrep_factor"], s=28, marker="o", color="#0284c7", alpha=0.90, edgecolor="#0c4a6e", lw=0.5, zorder=4, label=f"Contact-like SB9 (N={len(oc_plot)})")

    # Shade exploratory deep contact-like regime
    ax.axvspan(0.35, 1.88, ymin=0.0, ymax=0.22, color="#e0f2fe", alpha=0.45, zorder=1)
    ax.text(0.54, 0.72, "Exploratory deep contact-like\n(0/18 fail; CI ≤17.6%, p=0.0039)", fontsize=5.3, fontweight="bold", color="#0369a1",
            bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="#7dd3fc", alpha=0.95), zorder=6)
    ax.annotate("Fitted detached Mass* fails\nat d = 1.79 mag (7.4×; 76× σ_phot;\nmed 5.2× σ_phot across det. fails)",
                xy=(1.7897, 7.3967), xytext=(0.72, 4.4),
                arrowprops=dict(arrowstyle="->", color="#9a3412", lw=0.85),
                fontsize=5.2, color="#7c2d12",
                bbox=dict(boxstyle="round,pad=0.16", fc="#fff7ed", ec="#fdba74", alpha=0.95), zorder=6)

    ax.set_yscale("log")
    ax.set_xlim(0.0, 1.90); ax.set_ylim(0.58, 95.0)
    ax.set_xlabel("Primary Eclipse Depth (mag; vari_eclipsing_binary)")
    ax.set_ylabel(r"Discrepancy $\max(q_{\mathrm{phot}}/q_{\mathrm{RV}},\,q_{\mathrm{RV}}/q_{\mathrm{phot}})$")
    ax.set_title("(d) Contact-Like Depth Split vs. Detached Mass* Failures", fontsize=7.3)
    ax.legend(loc="upper right", fontsize=5.2, frameon=True, framealpha=0.96)

    fig.tight_layout(w_pad=1.4, h_pad=1.3)

    # Save RNAAS vector PDF + PNG preview + track9C PNG + Skydex WebP
    pdf_out = RNAAS_DIR / "fig1_eb_mass_ratio_calibration.pdf"
    prev_out = RNAAS_DIR / "_preview_fig1_eb.png"
    png_out = OUT / "fig_dr4_eb_q_reliability.png"
    webp_out = SKY_DIR / "figure.webp"

    fig.savefig(pdf_out, bbox_inches="tight")
    fig.savefig(prev_out, dpi=220, bbox_inches="tight")
    fig.savefig(png_out, dpi=220, bbox_inches="tight")
    plt.close(fig)

    # Convert high-res PNG to clean WebP for Skydex PR #7
    try:
        from PIL import Image
        Image.open(png_out).save(webp_out, format="WEBP", quality=92)
        print(f"Wrote {pdf_out.name} ({pdf_out.stat().st_size:,} B), {prev_out.name}, {png_out.name}, & {webp_out.name} ({webp_out.stat().st_size:,} B)")
    except Exception as e:
        print(f"Wrote PDF & PNGs (PIL webp note: {e})")


if __name__ == "__main__":
    run_reworked_calibration()
