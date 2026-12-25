#!/usr/bin/env python3
"""
Wave 12 Track 2 — Exclusion-Aware Gaia DR4 Eclipsing-Binary Mass-Ratio Calibration
& RNAAS Figure Builder.

Addresses every P0 and P1 finding from the Codex portfolio deep audit:
  1. Applies ESA's official Gaia DR4 Known Issues (2 Dec 2026) CSV archives directly from
     local verified copies in code/wave9/track9C/:
       - gaia-dr4-known-issue-NSSEclipsingSpectroSBxExcludedSrcs.zip (560 unique source_ids)
       - gaia-dr4-known-issue-NSSEclipsingSpectroSBxComponentSwap.zip (686 unique source_ids)
     Verifies archive-wide overlap with the 429 EclipsingSpectroSB2 rows (24 excluded, 104 swapped)
     and exact overlap with the 40 raw EclipsingSpectroSB2 x SB9 matches:
       - 5 excluded IDs removed -> cleaned 0/35 >2x failures (max 1.60814x, two-sided Wilson 95% upper 9.89%)
       - 7 component-swapped IDs retained with label caveat (pure component exchange maps q -> 1/q,
         preserving q_fold = min(q, 1/q)); also logs 0/28 sensitivity excluding both lists.
  2. Verifies all 1,182,252 archive morphology & architecture counts, explicitly confirming
     104,589 / 1,182,252 = 8.8466% -> 8.8% (fixing prior 8.9% rounding typo).
  3. Explicitly implements and documents folded error propagation:
       sigma(q_fold) = sigma(q)          for q <= 1
       sigma(q_fold) = sigma(q) / q^2    for q > 1   (local first-order derivative of 1/q)
     and contrasts it against unpropagated raw sigma(q) and interval-endpoint transforms.
     Computes unconditional formal-error miscoverage across ALL 27 fitted detached EB100 rows
     (11/27 exceed 3 * sigma_{q,phot,fold}, before adding RV uncertainties).
  4. Computes the exact look-elsewhere permutation p-value across all C(29, 5) = 118,755
     placements of 5 failures among 29 ordered SB9 contact-like depths (exact 1,950/118,755 = 1.64%),
     plus the exact depth gap (0.32885 to 0.37049 mag) and single-surface MassS[12]T split (0/17 vs 3/7).
  5. Verifies the q_phot,fold < 0.35 triage screen (13/28 vs 3/40, p = 3.17e-4, ROC AUC = 0.8089,
     Brier 0.244 vs 0.193 constant EB100-prevalence baseline).
  6. Rebuilds outputs/publication/rnaas_gaia_dr4_eb_mass_ratio/fig1_eb_mass_ratio_calibration.pdf
     with cleaned 0/35 joint control sample and enlarged, print-legible panel annotations and legends.
"""
from __future__ import annotations

import hashlib
import io
import itertools
import json
import math
import os
import warnings
import zipfile
from pathlib import Path
from typing import Any, Dict, List, Tuple

warnings.filterwarnings("ignore", category=FutureWarning)
os.environ.setdefault("MPLCONFIGDIR", "/tmp/mpl_track9C_w12")

from astropy.coordinates import SkyCoord
import astropy.units as u
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedFormatter, FixedLocator, NullFormatter
import numpy as np
import pandas as pd
from scipy.stats import chi2 as chi2_dist, fisher_exact, hypergeom
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    average_precision_score,
    brier_score_loss,
    f1_score,
    precision_score,
    recall_score,
    roc_auc_score,
    roc_curve,
)
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import StandardScaler

REPO = Path(__file__).resolve().parents[3]
OUT = REPO / "code/wave9/track9C"
RT9C = REPO / "code/wave9/redteam_9C"
RNAAS_DIR = REPO / "outputs/publication/rnaas_gaia_dr4_eb_mass_ratio"
RNAAS_DIR.mkdir(parents=True, exist_ok=True)

EXCL_ZIP = OUT / "gaia-dr4-known-issue-NSSEclipsingSpectroSBxExcludedSrcs.zip"
SWAP_ZIP = OUT / "gaia-dr4-known-issue-NSSEclipsingSpectroSBxComponentSwap.zip"
EXPECTED_5_EXCL = {
    1855066129714099840,
    4516549576568929408,
    5633777360297734016,
    457464770661735296,
    3249135719973670528,
}


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 16), b""):
            h.update(chunk)
    return h.hexdigest()


def wilson_ci(k: int, n: int, z: float = 1.959963984540054) -> Tuple[float, float, float]:
    if n == 0:
        return 0.0, 0.0, 0.0
    p = k / n
    d = 1.0 + z * z / n
    c = (p + z * z / (2.0 * n)) / d
    h = z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n) / d
    return 100.0 * p, 100.0 * max(0.0, c - h), 100.0 * min(1.0, c + h)


def classify_morphology(
    df: pd.DataFrame,
    f1_col: str = "fill_factor_primary",
    f2_col: str = "fill_factor_secondary",
) -> pd.Series:
    f1 = pd.to_numeric(df[f1_col], errors="coerce")
    f2 = pd.to_numeric(df[f2_col], errors="coerce")
    both_ge = (f1 >= 0.99) & (f2 >= 0.99)
    one_ge = (f1 >= 0.99) ^ (f2 >= 0.99)
    return pd.Series(
        np.where(both_ge, "overcontact", np.where(one_ge, "semi_detached", "detached")),
        index=df.index,
    )


def classify_architecture(df: pd.DataFrame) -> pd.Series:
    sub = df["subtype"].fillna("").astype(str)
    is_single_surf = sub.str.match(r"^MassS[12]T")
    is_unfitted = df["mass_ratio_error"].isna() | sub.str.startswith("S1S2")
    return pd.Series(
        np.where(
            is_unfitted,
            "unfitted_S1S2",
            np.where(is_single_surf, "single_surface_MassS1or2T", "two_surface_MassS1S2"),
        ),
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


def load_esa_id_list(zip_path: Path, csv_member: str) -> List[int]:
    with zipfile.ZipFile(zip_path, "r") as zf:
        raw = zf.read(csv_member)
    df = pd.read_csv(io.BytesIO(raw))
    col = df.columns[0]
    ids = pd.to_numeric(df[col], errors="raise").astype("int64").tolist()
    return ids


def exact_two_sided_fisher_p(a: int, b: int, c: int, d: int) -> float:
    """Fast exact two-sided Fisher p-value (matching scipy.stats.fisher_exact)."""
    n1 = a + b
    n2 = c + d
    k = a + c
    N = n1 + n2
    lo = max(0, k - n2)
    hi = min(n1, k)
    rv = hypergeom(N, k, n1)
    p_obs = rv.pmf(a)
    xs = np.arange(lo, hi + 1)
    pmfs = rv.pmf(xs)
    return float(pmfs[pmfs <= p_obs * (1.0 + 1e-12)].sum())


def exact_depth_look_elsewhere(n_total: int, n_fail: int, p_obs: float) -> Dict[str, Any]:
    """
    Exact enumeration over all C(n_total, n_fail) placements of n_fail failures among
    n_total ordered depths, checking whether ANY of the (n_total - 1) non-trivial
    threshold splits yields two-sided Fisher p <= p_obs.
    """
    # Precompute Fisher p(k_left, m) for each left-prefix size m in 1..n_total-1 and k_left in 0..min(m, n_fail)
    hit_table = np.zeros((n_total, n_fail + 1), dtype=bool)
    p_table = np.ones((n_total, n_fail + 1), dtype=float)
    tol = p_obs * (1.0 + 1e-9)
    for m in range(1, n_total):
        for kl in range(0, min(m, n_fail) + 1):
            kr = n_fail - kl
            if kr > (n_total - m):
                continue
            p_val = exact_two_sided_fisher_p(kl, m - kl, kr, (n_total - m) - kr)
            p_table[m, kl] = p_val
            if p_val <= tol:
                hit_table[m, kl] = True

    # Exact DP over ordered positions i = 1..n_total counting sequences that NEVER hit a split <= p_obs
    # State: number of failures placed so far (0..n_fail)
    # Wait: after placing position m (1..n_total-1), check hit_table[m, k_so_far].
    # We also cross-check by direct itertools.combinations enumeration since C(29,5)=118,755 is tiny!
    dp_safe = np.zeros(n_fail + 1, dtype=np.int64)
    dp_safe[0] = 1
    for m in range(1, n_total + 1):
        nxt = np.zeros(n_fail + 1, dtype=np.int64)
        for k in range(n_fail + 1):
            if dp_safe[k] == 0:
                continue
            # Option 0: position m is non-failure
            if m == n_total or not hit_table[m, k]:
                nxt[k] += dp_safe[k]
            # Option 1: position m is failure
            if k + 1 <= n_fail:
                if m == n_total or not hit_table[m, k + 1]:
                    nxt[k + 1] += dp_safe[k]
        dp_safe = nxt

    total_comb = math.comb(n_total, n_fail)
    n_hit_dp = int(total_comb - int(dp_safe[n_fail]))

    # Independent brute-force verification over all C(29, 5) = 118,755 placements
    n_hit_bf = 0
    for comb in itertools.combinations(range(n_total), n_fail):
        # comb are 0-based failure indices; after prefix m (1..n_total-1), k_left = count of idx < m
        # Only need to check split points (or all m=1..n_total-1)
        hit = False
        k_left = 0
        f_idx = 0
        for m in range(1, n_total):
            if f_idx < n_fail and comb[f_idx] == m - 1:
                k_left += 1
                f_idx += 1
            if hit_table[m, k_left]:
                hit = True
                break
        if hit:
            n_hit_bf += 1

    assert n_hit_dp == n_hit_bf, f"DP ({n_hit_dp}) != brute-force ({n_hit_bf})"
    return {
        "n_total": n_total,
        "n_fail": n_fail,
        "n_thresholds": n_total - 1,
        "total_placements": total_comb,
        "p_obs_threshold": p_obs,
        "n_placements_hitting": n_hit_bf,
        "look_elsewhere_p": n_hit_bf / total_comb,
        "look_elsewhere_pct": 100.0 * n_hit_bf / total_comb,
    }


def bootstrap_auc_ci(
    y_true: np.ndarray, y_score: np.ndarray, n_boot: int = 2000, seed: int = 42
) -> Tuple[float, float]:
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


def eval_nested_models(
    train_df: pd.DataFrame, test_df: pd.DataFrame, label: str
) -> Dict[str, Any]:
    def prep(d: pd.DataFrame) -> pd.DataFrame:
        out = pd.DataFrame(index=d.index)
        out["log10_qphot"] = np.log10(np.clip(d["q_phot_fold"].to_numpy(float), 1e-4, 1.0))
        out["is_unfitted_S1S2"] = d["is_unfitted_S1S2"].astype(float).to_numpy()
        out["inclination"] = pd.to_numeric(d["inclination"], errors="coerce").fillna(80.0).to_numpy(float)
        out["log1p_gof"] = np.log1p(
            np.maximum(0.0, pd.to_numeric(d["gof_eb"], errors="coerce").fillna(0.0).to_numpy(float))
        )
        out["depth"] = (
            pd.to_numeric(d["derived_primary_ecl_depth"], errors="coerce")
            .fillna(d["derived_primary_ecl_depth"].median())
            .to_numpy(float)
        )
        out["f_light_gt_heavy"] = d["f_light_gt_heavy"].astype(float).to_numpy()
        out["f2_gt_f1"] = d["f2_gt_f1"].astype(float).to_numpy()
        return out

    Xtr_all = prep(train_df)
    Xte_all = prep(test_df)
    ytr = train_df["fail_2x"].astype(int).to_numpy()
    yte = test_df["fail_2x"].astype(int).to_numpy()

    m2_cols = ["log10_qphot", "is_unfitted_S1S2", "inclination", "log1p_gof"]
    specs = {
        "M1_qphot_only": ["log10_qphot"],
        "M2_plus_arch_incl_gof": m2_cols,
        "M3a_plus_depth_flight": m2_cols + ["depth", "f_light_gt_heavy"],
        "M3b_plus_depth_f2gtf1": m2_cols + ["depth", "f2_gt_f1"],
        "M_f2gtf1_only": ["f2_gt_f1"],
    }

    const_p = float(np.mean(ytr))
    const_brier = float(brier_score_loss(yte, np.full_like(yte, const_p, dtype=float)))
    results: Dict[str, Any] = {
        "label": label,
        "n_train": int(len(ytr)),
        "n_test": int(len(yte)),
        "test_pos": int(yte.sum()),
        "const_train_prevalence": const_p,
        "const_baseline_brier": const_brier,
        "models": {},
    }

    for mname, cols in specs.items():
        scaler = StandardScaler()
        Xtr = scaler.fit_transform(Xtr_all[cols].to_numpy())
        Xte = scaler.transform(Xte_all[cols].to_numpy())
        clf = LogisticRegression(C=2.0, max_iter=2000).fit(Xtr, ytr)
        p_tr = clf.predict_proba(Xtr)[:, 1]
        p_te = clf.predict_proba(Xte)[:, 1]
        auc_tr = float(roc_auc_score(ytr, p_tr))
        auc_te = float(roc_auc_score(yte, p_te))
        auc_lo, auc_hi = bootstrap_auc_ci(yte, p_te)
        ap_te = float(average_precision_score(yte, p_te))
        brier_te = float(brier_score_loss(yte, p_te))
        fpr, tpr, _ = roc_curve(yte, p_te)
        results["models"][mname] = {
            "features": cols,
            "train_auc": auc_tr,
            "test_auc": auc_te,
            "test_auc_ci95": [auc_lo, auc_hi],
            "test_pr_auc": ap_te,
            "test_brier": brier_te,
            "test_mean_pred": float(np.mean(p_te)),
            "test_obs_rate": float(np.mean(yte)),
            "roc_fpr": [round(float(x), 4) for x in fpr],
            "roc_tpr": [round(float(x), 4) for x in tpr],
        }
    return results


def build_figure(
    eb100: pd.DataFrame,
    sb9_disj: pd.DataFrame,
    essb2_clean: pd.DataFrame,
    n_essb2_excl: int,
    n_essb2_swap: int,
    oos_all: Dict[str, Any],
    perm_res: Dict[str, Any],
    n_det_gt3sig: int,
    n_det_tot: int,
) -> None:
    """
    Build publication-grade 2x2 RNAAS vector PDF with cleaned 0/35 joint control sample
    and substantially enlarged panel annotations, tick labels, and legends for print legibility.
    """
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Helvetica", "Arial"],
        "font.size": 7.6,
        "axes.titlesize": 7.8,
        "axes.titleweight": "bold",
        "axes.labelsize": 7.5,
        "xtick.labelsize": 7.2,
        "ytick.labelsize": 7.2,
        "legend.fontsize": 7.0,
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

    fig, axes = plt.subplots(2, 2, figsize=(6.45, 4.62))

    # =========================================================================
    # Panel (a): Photometric vs Spectroscopic q_fold (168 EB + 35 Clean ESSB2)
    # =========================================================================
    ax = axes[0, 0]
    xg = np.logspace(np.log10(0.025), 0.0, 200)
    ax.fill_between(
        xg,
        np.clip(xg / 2.0, 0.02, 1.08),
        np.clip(xg * 2.0, 0.02, 1.08),
        color="#cbd5e1",
        alpha=0.32,
        zorder=1,
    )
    ax.plot(xg, xg, "-", color="#0f172a", lw=1.1, zorder=2)
    ax.plot(xg, xg / 2.0, "--", color="#64748b", lw=0.85, zorder=2)
    ax.plot(xg, np.minimum(xg * 2.0, 1.08), "--", color="#64748b", lw=0.85, zorder=2)
    ax.plot(xg, xg / 10.0, ":", color="#991b1b", lw=0.95, zorder=2)

    d_s1s2 = pd.concat(
        [eb100[eb100["is_unfitted_S1S2"]], sb9_disj[sb9_disj["is_unfitted_S1S2"]]],
        ignore_index=True,
    )
    d_det_m = pd.concat(
        [
            eb100[(~eb100["is_unfitted_S1S2"]) & (eb100["morphology"] != "overcontact")],
            sb9_disj[(~sb9_disj["is_unfitted_S1S2"]) & (sb9_disj["morphology"] != "overcontact")],
        ],
        ignore_index=True,
    )
    d_eb_oc = eb100[eb100["morphology"] == "overcontact"]
    d_oc = sb9_disj[sb9_disj["morphology"] == "overcontact"]
    d_oc_deep = d_oc[d_oc["derived_primary_ecl_depth"] >= 0.35]
    d_oc_shal = d_oc[d_oc["derived_primary_ecl_depth"] < 0.35]

    ax.scatter(
        essb2_clean["q_ref_fold"],
        essb2_clean["q_phot_fold"],
        s=24,
        marker="^",
        color="#15803d",
        alpha=0.82,
        edgecolor="#052e16",
        lw=0.4,
        zorder=3,
        label=f"ESSB2 clean ({len(essb2_clean)}; 0 fail)",
    )
    ax.scatter(
        d_oc_deep["q_ref_fold"],
        d_oc_deep["q_phot_fold"],
        s=26,
        marker="o",
        color="#0284c7",
        alpha=0.88,
        edgecolor="#0c4a6e",
        lw=0.45,
        zorder=4,
        label=f"Contact d≥0.35 ({len(d_oc_deep)}; 0 fail)",
    )
    ax.scatter(
        d_oc_shal["q_ref_fold"],
        d_oc_shal["q_phot_fold"],
        s=28,
        marker="o",
        facecolors="white",
        edgecolors="#0284c7",
        lw=1.15,
        zorder=4,
        label=f"Contact d<0.35 ({len(d_oc_shal)}; {int(d_oc_shal['fail_2x'].sum())} fail)",
    )
    ax.scatter(
        d_eb_oc["q_ref_fold"],
        d_eb_oc["q_phot_fold"],
        s=28,
        marker="p",
        color="#0d9488",
        alpha=0.92,
        edgecolor="#134e4a",
        lw=0.5,
        zorder=5,
        label=f"EB100 contact ({len(d_eb_oc)}; {int(d_eb_oc['fail_2x'].sum())} fail)",
    )
    ax.scatter(
        d_det_m["q_ref_fold"],
        d_det_m["q_phot_fold"],
        s=24,
        marker="s",
        color="#ea580c",
        alpha=0.85,
        edgecolor="#431407",
        lw=0.4,
        zorder=5,
        label=f"Det/SD Mass* ({len(d_det_m)}; {int(d_det_m['fail_2x'].sum())} fail)",
    )
    ax.scatter(
        d_s1s2["q_ref_fold"],
        d_s1s2["q_phot_fold"],
        s=24,
        marker="D",
        color="#dc2626",
        alpha=0.80,
        edgecolor="#450a0a",
        lw=0.4,
        zorder=5,
        label=f"Unfitted S1S2* ({len(d_s1s2)}; {int(d_s1s2['fail_2x'].sum())} fail)",
    )

    # Highlight BG Ind / kappa1 Ind
    k1 = eb100[eb100["source_id"] == 6410494364389396992].iloc[0]
    ax.scatter(
        [k1["q_ref_fold"]],
        [k1["q_phot_fold"]],
        s=88,
        marker="*",
        color="#facc15",
        edgecolor="#0f172a",
        lw=0.9,
        zorder=7,
    )
    ax.annotate(
        "BG Ind (κ¹ Ind)\n0.050 ± 0.014 vs 0.89\n(17.8×; 61× σ(phot))",
        xy=(k1["q_ref_fold"] * 0.93, k1["q_phot_fold"]),
        xytext=(0.043, 0.019),
        arrowprops=dict(arrowstyle="->", color="#0f172a", lw=1.0, connectionstyle="arc3,rad=-0.10"),
        fontsize=7.0,
        fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.16", fc="#fefce8", ec="#ca8a04", lw=0.8),
        zorder=8,
    )

    ax.text(0.052, 0.078, "1:1", fontsize=7.2, color="#334155", rotation=36)
    ax.text(0.41, 0.055, "10×", fontsize=7.2, color="#991b1b")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(0.040, 1.16)
    ax.set_ylim(0.016, 1.25)
    ax.xaxis.set_major_locator(FixedLocator([0.05, 0.1, 0.2, 0.5, 1.0]))
    ax.xaxis.set_major_formatter(FixedFormatter(["0.05", "0.1", "0.2", "0.5", "1"]))
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.yaxis.set_major_locator(FixedLocator([0.02, 0.05, 0.1, 0.2, 0.5, 1.0]))
    ax.yaxis.set_major_formatter(FixedFormatter(["0.02", "0.05", "0.1", "0.2", "0.5", "1"]))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel(r"Spectroscopic Mass Ratio $q$(RV, fold)")
    ax.set_ylabel(r"Gaia DR4 Photometric $q$(phot, fold)")
    ax.set_title("(a) DR4 vs. SB2 (168 EB + 35 Clean ESSB2)", fontsize=7.7)
    ax.legend(loc="upper left", fontsize=7.0, frameon=True, framealpha=0.93, handletextpad=0.22, borderpad=0.20, labelspacing=0.15, markerscale=0.85)

    # =========================================================================
    # Panel (b): Morphology-Stratified >2x Failure Rates (Wilson 95% CIs)
    # =========================================================================
    ax = axes[0, 1]
    sb9_det_m = sb9_disj[(sb9_disj["morphology"] == "detached") & (~sb9_disj["is_unfitted_S1S2"])]
    sb9_det_s = sb9_disj[(sb9_disj["morphology"] == "detached") & sb9_disj["is_unfitted_S1S2"]]
    eb_det_m = eb100[(eb100["morphology"] == "detached") & (~eb100["is_unfitted_S1S2"])]
    eb_det_s = eb100[eb100["is_unfitted_S1S2"]]

    bars_spec = [
        (f"ESSB2 clean vs SB9\n({n_essb2_excl} excl., {n_essb2_swap} swap)", int(essb2_clean["fail_2x"].sum()), len(essb2_clean), "#15803d"),
        ("Contact d≥0.35 mag\n(SB9; 58.3% arch)", int(d_oc_deep["fail_2x"].sum()), len(d_oc_deep), "#0284c7"),
        ("Contact d<0.35 mag\n(SB9 shallow)", int(d_oc_shal["fail_2x"].sum()), len(d_oc_shal), "#0ea5e9"),
        ("Unfitted S1S2* seeds\n(EB100; 8.7% arch)", int(eb_det_s["fail_2x"].sum()), len(eb_det_s), "#dc2626"),
        ("Unfitted S1S2* seeds\n(Disjoint SB9)", int(sb9_det_s["fail_2x"].sum()), len(sb9_det_s), "#ef4444"),
        ("Fitted Detached Mass*\n(Disjoint SB9)", int(sb9_det_m["fail_2x"].sum()), len(sb9_det_m), "#f97316"),
        ("Fitted Detached Mass*\n(EB100; 24.2% arch)", int(eb_det_m["fail_2x"].sum()), len(eb_det_m), "#ea580c"),
    ]
    yb = np.arange(len(bars_spec))
    for yi, (lbl, k, n, col) in zip(yb, bars_spec):
        p, lo, hi = wilson_ci(k, n)
        ax.barh(yi, p, height=0.60, color=col, alpha=0.86, edgecolor="#1e293b", lw=0.55, zorder=3)
        ax.errorbar(
            p,
            yi,
            xerr=[[max(0.0, p - lo)], [max(0.0, hi - p)]],
            fmt="none",
            ecolor="#0f172a",
            capsize=2.5,
            lw=1.0,
            zorder=4,
        )
        ax.text(
            hi + 2.0,
            yi,
            f"{k}/{n} ({p:.1f}%)",
            va="center",
            ha="left",
            fontsize=7.0,
            fontweight="bold",
            color="#0f172a",
        )
    ax.set_yticks(yb)
    ax.set_yticklabels([b[0] for b in bars_spec], fontsize=7.0)
    ax.set_xlim(0, 114)
    ax.set_xlabel("Disagreement Rate > 2× vs. SB2 (%, Wilson 95% CI)")
    ax.set_title("(b) Failure Rates by Architecture & Morphology", fontsize=7.7)

    # =========================================================================
    # Panel (c): Out-of-Sample ROC Curves (EB100 -> Disjoint SB9, N=68)
    # =========================================================================
    ax = axes[1, 0]
    ax.plot([0, 1], [0, 1], ":", color="#94a3b8", lw=1.1, label="Random chance (AUC=0.50)")
    roc_items = [
        ("M1_qphot_only", "M1: log₁₀ q(phot) alone", "#1d4ed8", "-", 1.9),
        ("M2_plus_arch_incl_gof", r"M2: + arch + $i$ + GOF", "#0f766e", "--", 1.5),
        ("M3a_plus_depth_flight", "M3: + depth + f(lt) > f(hv)", "#ea580c", "-.", 1.4),
        ("M_f2gtf1_only", "f₂ > f₁ alone", "#dc2626", ":", 1.6),
    ]
    for mkey, lbl, col, ls, lw in roc_items:
        mv = oos_all["models"][mkey]
        ax.plot(
            mv["roc_fpr"],
            mv["roc_tpr"],
            ls=ls,
            color=col,
            lw=lw,
            label=f"{lbl} ({mv['test_auc']:.2f})",
        )
    ax.set_xlim(-0.02, 1.02)
    ax.set_ylim(-0.02, 1.04)
    ax.set_xlabel("False Positive Rate (Disjoint SB9, N = 68)")
    ax.set_ylabel("True Positive Rate (> 2× Failure)")
    ax.set_title("(c) Out-of-Sample Ranking (EB100 → Disjoint SB9)", fontsize=7.7)
    ax.legend(loc="lower right", fontsize=7.0, frameon=True, framealpha=0.96, handlelength=1.7, borderpad=0.24, labelspacing=0.18)

    # =========================================================================
    # Panel (d): Contact-Like Depth Split vs. Detached Mass* Failures
    # =========================================================================
    ax = axes[1, 1]
    ax.axhline(2.0, color="#c53030", ls="--", lw=1.05, label="2× failure threshold")
    ax.axvspan(0.32885, 0.37049, color="#bae6fd", alpha=0.55, zorder=1)
    ax.axvline(0.35, color="#0284c7", ls="-.", lw=1.05, label="Split ~0.35 (gap 0.33–0.37)")

    oc_plot = d_oc.dropna(subset=["derived_primary_ecl_depth"])
    det_m_plot = pd.concat(
        [
            eb100[(eb100["morphology"] != "overcontact") & (~eb100["is_unfitted_S1S2"])],
            sb9_disj[(sb9_disj["morphology"] != "overcontact") & (~sb9_disj["is_unfitted_S1S2"])],
        ],
        ignore_index=True,
    ).dropna(subset=["derived_primary_ecl_depth"])

    ax.scatter(
        det_m_plot["derived_primary_ecl_depth"],
        det_m_plot["discrep_factor"],
        s=24,
        marker="s",
        color="#ea580c",
        alpha=0.72,
        edgecolor="#431407",
        lw=0.4,
        zorder=3,
        label=f"Fitted Det/SD Mass* (N={len(det_m_plot)})",
    )
    ax.scatter(
        oc_plot["derived_primary_ecl_depth"],
        oc_plot["discrep_factor"],
        s=30,
        marker="o",
        color="#0284c7",
        alpha=0.90,
        edgecolor="#0c4a6e",
        lw=0.5,
        zorder=4,
        label=f"Contact-like SB9 (N={len(oc_plot)})",
    )

    ax.axvspan(0.37049, 1.98, ymin=0.0, ymax=0.25, color="#e0f2fe", alpha=0.42, zorder=1)
    ax.text(
        0.39,
        0.27,
        f"Deep contact: 0/18 fail\nCI≤17.6%, p=0.0039, perm {perm_res['look_elsewhere_pct']:.2f}%",
        va="bottom",
        ha="left",
        fontsize=7.0,
        fontweight="bold",
        color="#0369a1",
        bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="#7dd3fc", alpha=0.96),
        zorder=6,
    )
    ax.annotate(
        f"Detached Mass* fails\nd=1.79 (7.4×, 76σ(phot))\n{n_det_gt3sig}/{n_det_tot} > 3σ(phot)",
        xy=(1.745, 7.3967),
        xytext=(0.44, 3.35),
        arrowprops=dict(arrowstyle="->", color="#9a3412", lw=0.95, connectionstyle="arc3,rad=-0.10"),
        fontsize=7.0,
        linespacing=1.08,
        color="#7c2d12",
        bbox=dict(boxstyle="round,pad=0.14", fc="#fff7ed", ec="#fdba74", alpha=0.96),
        zorder=6,
    )

    ax.set_yscale("log")
    ax.set_xlim(0.0, 2.02)
    ax.set_ylim(0.22, 210.0)
    ax.yaxis.set_major_locator(FixedLocator([0.5, 1, 2, 5, 10, 50, 100]))
    ax.yaxis.set_major_formatter(FixedFormatter(["0.5", "1", "2", "5", "10", "50", "100"]))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel("Primary Eclipse Depth (mag; vari_eclipsing_binary)")
    ax.set_ylabel(r"Discrepancy $D$ (photometric vs. RV $q$)", fontsize=7.5)
    ax.set_title("(d) Contact Depth Split vs. Detached Failures", fontsize=7.7)
    ax.legend(loc="upper right", fontsize=7.0, frameon=True, framealpha=0.96, handletextpad=0.25, borderpad=0.22, labelspacing=0.15)

    fig.tight_layout(w_pad=0.85, h_pad=0.80)

    pdf_out = RNAAS_DIR / "fig1_eb_mass_ratio_calibration.pdf"
    prev_out = RNAAS_DIR / "_preview_fig1_eb.png"
    png_out = OUT / "fig_dr4_eb_q_reliability.png"

    fig.savefig(pdf_out, bbox_inches="tight", pad_inches=0.03, metadata={"CreationDate": None})
    fig.savefig(prev_out, dpi=240, bbox_inches="tight", pad_inches=0.03)
    fig.savefig(png_out, dpi=240, bbox_inches="tight", pad_inches=0.03)
    plt.close(fig)
    print(f"Wrote {pdf_out} ({pdf_out.stat().st_size:,} B) & {prev_out}")


def main() -> None:
    print("=== 1. LOAD ESA OFFICIAL DR4 KNOWN-ISSUES EXCLUSION & SWAP ARCHIVES ===")
    excl_ids = load_esa_id_list(EXCL_ZIP, "gaia-dr4-known-issue-NSSEclipsingSpectroSBxExcludedSrcs/esbxtoReject.csv")
    swap_ids = load_esa_id_list(SWAP_ZIP, "gaia-dr4-known-issue-NSSEclipsingSpectroSBxComponentSwap/esbxtoSwap.csv")
    excl_set = set(excl_ids)
    swap_set = set(swap_ids)
    assert len(excl_set) == 560, f"Expected 560 unique excludes, got {len(excl_set)}"
    assert len(swap_set) == 686, f"Expected 686 unique swaps, got {len(swap_set)}"
    print(f"  ESA Exclude list: {len(excl_set)} unique source_ids (zip sha256={sha256_file(EXCL_ZIP)[:16]})")
    print(f"  ESA Swap list:    {len(swap_set)} unique source_ids (zip sha256={sha256_file(SWAP_ZIP)[:16]})")

    print("\n=== 2. VERIFY FULL 1,182,252 ARCHIVE COUNTS & 429 ESSB2 OVERLAP ===")
    tbo = pd.read_parquet(REPO / "data/nss_two_body_orbit.parquet")
    eb_all = tbo[tbo["solution_type"] == "EclipsingBinary"].copy()
    essb2_all = tbo[tbo["solution_type"] == "EclipsingSpectroSB2"].copy()

    n_tot = len(eb_all)
    assert n_tot == 1_182_252
    assert len(essb2_all) == 429
    essb2_sids = set(essb2_all["source_id"].astype("int64").tolist())
    n_essb2_arch_excl = len(essb2_sids & excl_set)
    n_essb2_arch_swap = len(essb2_sids & swap_set)
    n_essb2_arch_both = len(essb2_sids & excl_set & swap_set)
    print(f"  429 EclipsingSpectroSB2 archive overlap: {n_essb2_arch_excl} excluded, {n_essb2_arch_swap} swapped, {n_essb2_arch_both} in both")
    assert n_essb2_arch_excl == 24 and n_essb2_arch_swap == 104

    eb_all["morphology"] = classify_morphology(eb_all)
    eb_all["architecture"] = classify_architecture(eb_all)
    morph_counts = {}
    for m, grp in eb_all.groupby("morphology"):
        morph_counts[m] = {
            "n": int(len(grp)),
            "pct_exact": float(100.0 * len(grp) / n_tot),
            "pct_1dp": round(100.0 * len(grp) / n_tot, 1),
            "n_unfitted_S1S2": int((grp["architecture"] == "unfitted_S1S2").sum()),
            "n_fitted_Mass": int((grp["architecture"] != "unfitted_S1S2").sum()),
        }
    print(f"  Semi-detached exact: {morph_counts['semi_detached']['n']:,} / {n_tot:,} = {morph_counts['semi_detached']['pct_exact']:.4f}% -> {morph_counts['semi_detached']['pct_1dp']:.1f}%")
    print(f"  Overcontact exact:   {morph_counts['overcontact']['n']:,} / {n_tot:,} = {morph_counts['overcontact']['pct_exact']:.4f}% -> {morph_counts['overcontact']['pct_1dp']:.1f}%")
    print(f"  Detached exact:      {morph_counts['detached']['n']:,} / {n_tot:,} = {morph_counts['detached']['pct_exact']:.4f}% -> {morph_counts['detached']['pct_1dp']:.1f}%")

    s1s2_all = eb_all[eb_all["architecture"] == "unfitted_S1S2"]
    vc_q = s1s2_all["mass_ratio"].value_counts()
    assert len(s1s2_all) == 103_099
    assert int(s1s2_all["mass_ratio_error"].isna().sum()) == 103_099
    assert int(vc_q.iloc[0]) == 394

    print("\n=== 3. REBUILD EB100 & DISJOINT SB9 & EXCLUSION-AWARE ESSB2 CONTROL ===")
    eb100 = pd.read_csv(OUT / "eb100_matched_catalog.csv", dtype={"source_id": "int64"})
    eb_extra = eb_all[["source_id", "temperature_primary", "temperature_secondary", "gof", "mass_ratio_error"]].drop_duplicates("source_id")
    eb100 = eb100.merge(eb_extra, on="source_id", how="left", suffixes=("", "_tbo"))
    eb100["morphology"] = classify_morphology(eb100)
    eb100["architecture"] = classify_architecture(eb100)
    eb100["is_unfitted_S1S2"] = eb100["architecture"] == "unfitted_S1S2"
    eb100["f_light"] = np.where(eb100["mass_ratio"] <= 1.0, eb100["fill_factor_secondary"], eb100["fill_factor_primary"])
    eb100["f_heavy"] = np.where(eb100["mass_ratio"] <= 1.0, eb100["fill_factor_primary"], eb100["fill_factor_secondary"])
    eb100["f_light_gt_heavy"] = eb100["f_light"] > eb100["f_heavy"]
    eb100["f2_gt_f1"] = eb100["fill_factor_secondary"] > eb100["fill_factor_primary"]
    eb100["q_ref_fold"] = eb100["q_rv_fold"]
    # Explicit folded error propagation: sigma(q_fold) = sigma(q) for q <= 1, sigma(q)/q^2 for q > 1
    eb100["sigma_q_fold"] = np.where(
        eb100["mass_ratio"] <= 1.0,
        eb100["mass_ratio_error"],
        eb100["mass_ratio_error"] / (eb100["mass_ratio"] ** 2),
    )
    eb100["z_score_folded"] = np.abs(eb100["q_ref_fold"] - eb100["q_phot_fold"]) / eb100["sigma_q_fold"]
    eb100["z_score_raw_err"] = np.abs(eb100["q_ref_fold"] - eb100["q_phot_fold"]) / eb100["mass_ratio_error"]

    # Unconditional & conditional error miscoverage diagnostics on EB100
    fit_det_all = eb100[(eb100["morphology"] == "detached") & (~eb100["is_unfitted_S1S2"])].copy()
    fit_det_fail = fit_det_all[fit_det_all["fail_2x"]].copy()
    fit_all = eb100[~eb100["is_unfitted_S1S2"]].copy()
    fit_all_fail = fit_all[fit_all["fail_2x"]].copy()

    n_det_gt3 = int((fit_det_all["z_score_folded"] > 3.0).sum())
    n_all_gt3 = int((fit_all["z_score_folded"] > 3.0).sum())
    # Interval-endpoint sensitivity for 3-sigma check (transform [q - 3*sigma, q + 3*sigma] via min(x, 1/x))
    def outside_3sig_endpoint(row: pd.Series) -> bool:
        q = float(row["mass_ratio"])
        s = float(row["mass_ratio_error"])
        qref = float(row["q_ref_fold"])
        lo_raw = max(1e-9, q - 3.0 * s)
        hi_raw = q + 3.0 * s
        # Image of [lo_raw, hi_raw] under f(x) = min(x, 1/x)
        # If 1.0 in [lo_raw, hi_raw], max is 1.0; min is min(f(lo_raw), f(hi_raw))
        f_lo = min(lo_raw, 1.0 / lo_raw)
        f_hi = min(hi_raw, 1.0 / hi_raw)
        img_lo = min(f_lo, f_hi)
        img_hi = 1.0 if (lo_raw <= 1.0 <= hi_raw) else max(f_lo, f_hi)
        return not (img_lo <= qref <= img_hi)

    n_det_gt3_endpoint = int(fit_det_all.apply(outside_3sig_endpoint, axis=1).sum())

    print(f"  EB100 fitted detached (N={len(fit_det_all)}):")
    print(f"    Unconditional >3*sigma_q_fold: {n_det_gt3}/{len(fit_det_all)} ({100*n_det_gt3/len(fit_det_all):.1f}%) [endpoint transform: {n_det_gt3_endpoint}/{len(fit_det_all)}]")
    print(f"    Conditional on >2x fail (N={len(fit_det_fail)}): folded med={fit_det_fail['z_score_folded'].median():.2f}x (range {fit_det_fail['z_score_folded'].min():.2f}-{fit_det_fail['z_score_folded'].max():.2f}x) | raw-err med={fit_det_fail['z_score_raw_err'].median():.2f}x")
    print(f"  EB100 all fitted (N={len(fit_all)}):")
    print(f"    Unconditional >3*sigma_q_fold: {n_all_gt3}/{len(fit_all)} ({100*n_all_gt3/len(fit_all):.1f}%)")
    print(f"    Conditional on >2x fail (N={len(fit_all_fail)}): folded med={fit_all_fail['z_score_folded'].median():.2f}x (max={fit_all_fail['z_score_folded'].max():.1f}x) | raw-err med={fit_all_fail['z_score_raw_err'].median():.2f}x")
    assert len(fit_det_all) == 27 and n_det_gt3 == 11

    # Proper-motion propagated Hipparcos-SB9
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
        s = (
            mm[(mm["dp_rel"] < 0.005) & mm["mass_ratio"].notna() & (mm["mass_ratio"] > 0)]
            .sort_values("dp_rel")
            .drop_duplicates("source_id")
            .copy()
        )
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
        s["sigma_q_fold"] = np.where(
            s["mass_ratio"] <= 1.0, s["mass_ratio_error"], s["mass_ratio_error"] / (s["mass_ratio"] ** 2)
        )
        s["z_score_folded"] = np.abs(s["q_ref_fold"] - s["q_phot_fold"]) / s["sigma_q_fold"]
        return s

    sb9_all76 = build_sb9_table(eb_all, max_sep=5.0)
    eb100_sids = set(eb100["source_id"].tolist())
    sb9_disj = sb9_all76[~sb9_all76["source_id"].isin(eb100_sids)].copy()
    essb2_raw40 = build_sb9_table(essb2_all, max_sep=5.0)

    # Apply ESA DR4 Known-Issues Exclusions and Component-Swap flags to ESSB2 x SB9
    essb2_raw40["esa_excluded"] = essb2_raw40["source_id"].isin(excl_set)
    essb2_raw40["esa_component_swap"] = essb2_raw40["source_id"].isin(swap_set)

    found_excl_ids = set(essb2_raw40.loc[essb2_raw40["esa_excluded"], "source_id"].astype("int64").tolist())
    found_swap_ids = sorted(essb2_raw40.loc[essb2_raw40["esa_component_swap"], "source_id"].astype("int64").tolist())
    assert found_excl_ids == EXPECTED_5_EXCL, f"Excluded ID mismatch: {found_excl_ids} vs {EXPECTED_5_EXCL}"
    assert len(found_swap_ids) == 7, f"Expected 7 swapped IDs, got {len(found_swap_ids)}"
    assert len(found_excl_ids & set(found_swap_ids)) == 0, "Expected excluded & swapped to be disjoint in the 40!"

    essb2_clean35 = essb2_raw40[~essb2_raw40["esa_excluded"]].copy()
    essb2_strict28 = essb2_raw40[(~essb2_raw40["esa_excluded"]) & (~essb2_raw40["esa_component_swap"])].copy()

    # Verify component swap invariance of min(q, 1/q)
    swp_rows = essb2_clean35[essb2_clean35["esa_component_swap"]]
    q_inv_fold = np.minimum(1.0 / swp_rows["mass_ratio"], swp_rows["mass_ratio"])
    assert np.allclose(swp_rows["q_phot_fold"], q_inv_fold, rtol=0, atol=1e-15)

    raw40_sum = subgroup_summary(essb2_raw40)
    clean35_sum = subgroup_summary(essb2_clean35)
    strict28_sum = subgroup_summary(essb2_strict28)

    print(f"\n=== 4. EXCLUSION-AWARE JOINT ESSB2 CONTROL SAMPLE VERIFICATION ===")
    print(f"  Raw ESSB2 vs SB9:     {raw40_sum['fail_2x']}/{raw40_sum['n']} fail (CI [{raw40_sum['ci95_pct'][0]:.2f}, {raw40_sum['ci95_pct'][1]:.2f}]%), max={raw40_sum['max_discrep']:.5f}x")
    print(f"  5 ESA-excluded IDs:   {sorted(found_excl_ids)}")
    print(f"  7 ESA-swapped IDs:    {found_swap_ids}")
    print(f"  Cleaned ESSB2 (35):   {clean35_sum['fail_2x']}/{clean35_sum['n']} fail (CI [{clean35_sum['ci95_pct'][0]:.2f}, {clean35_sum['ci95_pct'][1]:.2f}]%), max={clean35_sum['max_discrep']:.5f}x")
    print(f"  Strict unflagged (28):{strict28_sum['fail_2x']}/{strict28_sum['n']} fail (CI [{strict28_sum['ci95_pct'][0]:.2f}, {strict28_sum['ci95_pct'][1]:.2f}]%), max={strict28_sum['max_discrep']:.5f}x")

    # Export clean ESSB2 control CSV
    essb2_cols = [
        "source_id", "HIP", "Name", "subtype", "period", "Per_num",
        "mass_ratio", "mass_ratio_error", "q_phot_fold", "q_ref_fold",
        "discrep_factor", "fail_2x", "esa_excluded", "esa_component_swap", "sep_pm_as",
    ]
    essb2_raw40[essb2_cols].sort_values(["esa_excluded", "discrep_factor"], ascending=[False, False]).to_csv(
        OUT / "essb2_sb9_exclusion_audited_catalog.csv", index=False
    )

    print("\n=== 5. CONTACT-LIKE DEPTH SPLIT, GAP & LOOK-ELSEWHERE PERMUTATION CHECK ===")
    oc_disj = sb9_disj[sb9_disj["morphology"] == "overcontact"].copy()
    oc_all = sb9_all76[sb9_all76["morphology"] == "overcontact"].copy()
    assert len(oc_disj) == 29 and len(oc_all) == 29, "SB9 overcontact should be 29 in both disjoint and all"
    depths_sorted = np.sort(oc_disj["derived_primary_ecl_depth"].to_numpy(float))
    d_below = float(depths_sorted[depths_sorted < 0.35].max())
    d_above = float(depths_sorted[depths_sorted >= 0.35].min())
    oc_deep = oc_disj[oc_disj["derived_primary_ecl_depth"] >= 0.35]
    oc_shal = oc_disj[oc_disj["derived_primary_ecl_depth"] < 0.35]
    _, p_oc = fisher_exact([
        [int(oc_shal["fail_2x"].sum()), int((~oc_shal["fail_2x"]).sum())],
        [int(oc_deep["fail_2x"].sum()), int((~oc_deep["fail_2x"]).sum())],
    ])
    oc_ss = oc_disj[oc_disj["architecture"] == "single_surface_MassS1or2T"]
    oc_ss_deep = oc_ss[oc_ss["derived_primary_ecl_depth"] >= 0.35]
    oc_ss_shal = oc_ss[oc_ss["derived_primary_ecl_depth"] < 0.35]
    _, p_oc_ss = fisher_exact([
        [int(oc_ss_shal["fail_2x"].sum()), int((~oc_ss_shal["fail_2x"]).sum())],
        [int(oc_ss_deep["fail_2x"].sum()), int((~oc_ss_deep["fail_2x"]).sum())],
    ])
    perm_res = exact_depth_look_elsewhere(29, 5, float(p_oc))
    print(f"  Contact-like SB9 (N=29): depth gap around 0.35 = [{d_below:.5f}, {d_above:.5f}] mag")
    print(f"  All contact-like split:  0/{len(oc_deep)} vs {int(oc_shal['fail_2x'].sum())}/{len(oc_shal)}, Fisher p = {p_oc:.8f}")
    print(f"  Single-surface MassS[12]T ({len(oc_ss)}/29): {int(oc_ss_deep['fail_2x'].sum())}/{len(oc_ss_deep)} vs {int(oc_ss_shal['fail_2x'].sum())}/{len(oc_ss_shal)}, Fisher p = {p_oc_ss:.8f}")
    print(f"  Exact look-elsewhere permutation over 28 splits: {perm_res['n_placements_hitting']:,}/{perm_res['total_placements']:,} = {perm_res['look_elsewhere_pct']:.4f}%")
    assert perm_res["n_placements_hitting"] == 1950 and perm_res["total_placements"] == 118755

    print("\n=== 6. OUT-OF-SAMPLE MODELS & q < 0.35 TRIAGE SCREEN ===")
    oos_all = eval_nested_models(eb100, sb9_disj, "Train=EB100 (N=100) -> Test=Disjoint SB9 (N=68)")
    qlt = sb9_disj[sb9_disj["q_phot_fold"] < 0.35]
    qge = sb9_disj[sb9_disj["q_phot_fold"] >= 0.35]
    _, p_q35 = fisher_exact([
        [int(qlt["fail_2x"].sum()), int((~qlt["fail_2x"]).sum())],
        [int(qge["fail_2x"].sum()), int((~qge["fail_2x"]).sum())],
    ])
    m1 = oos_all["models"]["M1_qphot_only"]
    print(f"  q_phot_fold < 0.35 screen: {int(qlt['fail_2x'].sum())}/{len(qlt)} ({100*qlt['fail_2x'].mean():.1f}%) vs {int(qge['fail_2x'].sum())}/{len(qge)} ({100*qge['fail_2x'].mean():.1f}%), Fisher p = {p_q35:.6g}")
    print(f"  OOS M1 ROC AUC = {m1['test_auc']:.4f} (CI [{m1['test_auc_ci95'][0]:.3f}, {m1['test_auc_ci95'][1]:.3f}]), Brier = {m1['test_brier']:.4f} vs const baseline {oos_all['const_baseline_brier']:.4f}")

    # Verify disjoint SB9 fitted detached & semi-detached counts
    sb9_det_all = sb9_disj[sb9_disj["morphology"] == "detached"]
    sb9_det_fit = sb9_det_all[~sb9_det_all["is_unfitted_S1S2"]]
    sb9_det_gt3 = int((sb9_det_fit["z_score_folded"] > 3.0).sum())
    print(f"  Disjoint SB9 fitted detached >3*sigma_q_fold (unconditional): {sb9_det_gt3}/{len(sb9_det_fit)}")

    # Check if any EB100 or SB9 disjoint EclipsingBinary IDs appear in ESA SBx lists
    eb100_in_excl = sorted(set(eb100["source_id"]) & excl_set)
    sb9_in_excl = sorted(set(sb9_disj["source_id"]) & excl_set)
    print(f"  Sanity check (EB phot rows in SBx reject list): EB100={len(eb100_in_excl)}, SB9_disj={len(sb9_in_excl)}")

    print("\n=== 7. REBUILD RNAAS FIGURE 1 (CLEANED 0/35 + ENLARGED PRINT FONTS) ===")
    build_figure(
        eb100=eb100,
        sb9_disj=sb9_disj,
        essb2_clean=essb2_clean35,
        n_essb2_excl=len(found_excl_ids),
        n_essb2_swap=len(found_swap_ids),
        oos_all=oos_all,
        perm_res=perm_res,
        n_det_gt3sig=n_det_gt3,
        n_det_tot=len(fit_det_all),
    )

    # Save complete verification JSON receipt
    receipt = {
        "audit_wave": "Wave 12 Track 2 (P0/P1 Scientific Fix Verification)",
        "esa_known_issues_archives": {
            "excluded_zip": str(EXCL_ZIP.name),
            "excluded_zip_sha256": sha256_file(EXCL_ZIP),
            "excluded_unique_count": len(excl_set),
            "swap_zip": str(SWAP_ZIP.name),
            "swap_zip_sha256": sha256_file(SWAP_ZIP),
            "swap_unique_count": len(swap_set),
            "archive_429_essb2_excluded": n_essb2_arch_excl,
            "archive_429_essb2_swapped": n_essb2_arch_swap,
            "archive_429_essb2_both": n_essb2_arch_both,
        },
        "archive_1p18M_morphology_verification": {
            "n_total": n_tot,
            "by_morphology": morph_counts,
            "s1s2_unfitted_count": int(len(s1s2_all)),
            "s1s2_unique_q": int(len(vc_q)),
            "s1s2_max_repeat": int(vc_q.iloc[0]),
            "s1s2_most_repeated_q": float(vc_q.index[0]),
        },
        "essb2_joint_control_sample": {
            "raw_40": raw40_sum,
            "excluded_5_source_ids": sorted(found_excl_ids),
            "excluded_5_rows": [
                {
                    "source_id": int(r.source_id),
                    "HIP": int(r.HIP) if pd.notna(r.HIP) else None,
                    "Name": str(r.Name),
                    "q_phot_fold": float(r.q_phot_fold),
                    "q_ref_fold": float(r.q_ref_fold),
                    "discrep_factor": float(r.discrep_factor),
                }
                for r in essb2_raw40[essb2_raw40["esa_excluded"]].sort_values("source_id").itertuples()
            ],
            "swapped_7_source_ids": found_swap_ids,
            "swap_invariance_verified_min_q_1_over_q": True,
            "cleaned_35": clean35_sum,
            "strict_unflagged_28": strict28_sum,
        },
        "folded_error_propagation_and_miscoverage": {
            "formula": "sigma(q_fold) = sigma(q) for q <= 1; sigma(q)/q^2 for q > 1",
            "eb100_fitted_detached_all_n": int(len(fit_det_all)),
            "eb100_fitted_detached_unconditional_gt3sig": n_det_gt3,
            "eb100_fitted_detached_unconditional_gt3sig_pct": 100.0 * n_det_gt3 / len(fit_det_all),
            "eb100_fitted_detached_endpoint_gt3sig": n_det_gt3_endpoint,
            "eb100_fitted_detached_fail_n": int(len(fit_det_fail)),
            "eb100_fitted_detached_fail_folded_median": float(fit_det_fail["z_score_folded"].median()),
            "eb100_fitted_detached_fail_folded_range": [
                float(fit_det_fail["z_score_folded"].min()),
                float(fit_det_fail["z_score_folded"].max()),
            ],
            "eb100_fitted_detached_fail_raw_err_median": float(fit_det_fail["z_score_raw_err"].median()),
            "eb100_fitted_all_n": int(len(fit_all)),
            "eb100_fitted_all_unconditional_gt3sig": n_all_gt3,
            "eb100_fitted_all_fail_n": int(len(fit_all_fail)),
            "eb100_fitted_all_fail_folded_median": float(fit_all_fail["z_score_folded"].median()),
            "eb100_fitted_all_fail_folded_max": float(fit_all_fail["z_score_folded"].max()),
            "eb100_fitted_all_fail_raw_err_median": float(fit_all_fail["z_score_raw_err"].median()),
            "sb9_disjoint_fitted_detached_all_n": int(len(sb9_det_fit)),
            "sb9_disjoint_fitted_detached_unconditional_gt3sig": sb9_det_gt3,
        },
        "contact_like_depth_split_and_look_elsewhere": {
            "n_contact_sb9": int(len(oc_disj)),
            "depth_gap_mag": [d_below, d_above],
            "deep_ge_0p35": subgroup_summary(oc_deep),
            "shallow_lt_0p35": subgroup_summary(oc_shal),
            "two_sided_fisher_p": float(p_oc),
            "single_surface_MassS12T_n": int(len(oc_ss)),
            "single_surface_deep": subgroup_summary(oc_ss_deep),
            "single_surface_shallow": subgroup_summary(oc_ss_shal),
            "single_surface_fisher_p": float(p_oc_ss),
            "exact_look_elsewhere_permutation": perm_res,
        },
        "q_lt_0p35_triage_screen": {
            "below_0p35": subgroup_summary(qlt),
            "ge_0p35": subgroup_summary(qge),
            "two_sided_fisher_p": float(p_q35),
            "oos_m1_roc_auc": m1["test_auc"],
            "oos_m1_roc_auc_ci95": m1["test_auc_ci95"],
            "oos_m1_brier": m1["test_brier"],
            "const_baseline_brier": oos_all["const_baseline_brier"],
            "recommendation": "triage_only_pending_low_q_sb2_validation",
        },
        "figure_outputs": {
            "pdf": str((RNAAS_DIR / "fig1_eb_mass_ratio_calibration.pdf").relative_to(REPO)),
            "pdf_sha256_16": sha256_file(RNAAS_DIR / "fig1_eb_mass_ratio_calibration.pdf")[:16],
            "preview_png": str((RNAAS_DIR / "_preview_fig1_eb.png").relative_to(REPO)),
        },
    }
    rec_path = OUT / "step4_exclusion_aware_eb_calibration_receipt.json"
    rec_path.write_text(json.dumps(receipt, indent=2), encoding="utf-8")
    print(f"\nWrote {rec_path} ({rec_path.stat().st_size:,} B)")


if __name__ == "__main__":
    main()
