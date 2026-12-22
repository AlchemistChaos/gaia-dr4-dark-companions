#!/usr/bin/env python3
"""Build ApJS / arXiv 7.0-in print-width vector PDF figures for main.tex (zero clipping, Wilson 95% CIs, uniform (a)-(d) labels)."""
from __future__ import annotations

import json
import math
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "outputs/publication/arxiv_gaia_dr4_audit"
TRACKD = ROOT / "code/wave6/trackD"
CACHE = TRACKD / "cache"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Helvetica", "Arial"],
    "font.size": 8.0,
    "axes.titlesize": 8.2,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.0,
    "xtick.labelsize": 7.3,
    "ytick.labelsize": 7.3,
    "legend.fontsize": 6.8,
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


def solve_kepler_vec(M: np.ndarray, e: float) -> np.ndarray:
    E = M.copy()
    for _ in range(12):
        E = E - (E - e * np.sin(E) - M) / (1.0 - e * np.cos(E))
    return E


def rv_model(t_j10: np.ndarray, origin_shift: float, P: float, tperi: float, e: float, om_deg: float, K1: float, gamma: float) -> np.ndarray:
    # t_j10 is obs_time_rv (JD - 2455197.5). Periastron epoch in J2010.0 coords = origin_shift + tperi
    M = 2.0 * np.pi * ((t_j10 - (origin_shift + tperi)) / P)
    M = (M + np.pi) % (2.0 * np.pi) - np.pi
    E = solve_kepler_vec(M, e)
    nu = 2.0 * np.arctan2(np.sqrt(1.0 + e) * np.sin(E / 2.0), np.sqrt(1.0 - e) * np.cos(E / 2.0))
    om = math.radians(om_deg)
    return gamma + K1 * (np.cos(nu + om) + e * np.cos(om))


def wilson_ci(k: int, n: int, z: float = 1.95996398454) -> tuple[float, float, float]:
    p = k / n
    d = 1.0 + z * z / n
    c = (p + z * z / (2.0 * n)) / d
    h = z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n) / d
    return 100.0 * p, 100.0 * max(0.0, c - h), 100.0 * min(1.0, c + h)


def save_both(fig: plt.Figure, stem: str) -> None:
    pdf_path = OUT / f"{stem}.pdf"
    png_path = OUT / f"_preview_{stem}.png"
    fig.savefig(pdf_path, bbox_inches="tight")
    fig.savefig(png_path, dpi=220, bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote {pdf_path.name} ({pdf_path.stat().st_size:,} B) & {png_path.name}")


def build_fig1_tperi() -> None:
    tc = pd.read_parquet(ROOT / "outputs/data_release/esa_bug_evidence/targets_catalog.parquet").set_index("source_id")
    rv = pd.read_parquet(ROOT / "outputs/data_release/esa_bug_evidence/raw_epoch_rv.parquet")
    g4 = json.loads((ROOT / "outputs/data_release/esa_bug_evidence/gate4_empirical_results.json").read_text())
    rep = json.loads((ROOT / "outputs/data_release/esa_bug_evidence/repro_results.json").read_text())
    g4_map = {int(r["source_id"]): r for r in g4["check2_per_star_rv_results"]}
    c3a_map = {int(r["source_id"]): r for r in g4["check3a_single_star_nonmodular_gt2739d"]}
    rep_map = {int(r["source_id"]): r for r in rep["primary_8_orbits"]}

    panels = [
        (2107161743410940672, "(a) SB1 2107161743410940672 (P = 21.0 d)"),
        (6425795958477665280, "(b) AS-SB1 6425795958477665280 (P = 726.2 d)"),
        (520352128482187136,  "(c) RVS 520352128482187136 (P = 3,598 d)"),
        (4318465066420528000, "(d) Gaia BH3 (P = 4,400 d > 2,739 d)"),
    ]

    fig, axes = plt.subplots(2, 2, figsize=(7.0, 4.9))
    for ax, (sid, title) in zip(axes.flat, panels):
        row = tc.loc[sid]
        sub = rv[rv["source_id"] == sid].copy()
        if "valid_flag" in sub.columns:
            sub = sub[sub["valid_flag"] == True]
        elif "outlier_status" in sub.columns:
            sub = sub[sub["outlier_status"] == 0]
        sub = sub.dropna(subset=["obs_time_rv", "radial_velocity", "radial_velocity_error"])
        sub = sub[sub["radial_velocity_error"] > 0]
        t = sub["obs_time_rv"].to_numpy(float)
        v = sub["radial_velocity"].to_numpy(float)
        ve = sub["radial_velocity_error"].to_numpy(float)

        P = float(row["period"])
        tp = float(row["t_periastron"])
        e = float(row["eccentricity"])
        om = float(row["arg_periastron"])
        K1 = float(row["semi_amplitude_primary"])
        gam = float(row["center_of_mass_velocity"])

        phi_obs = ((t - (2739.375 + tp)) / P) % 1.0
        phi_grid = np.linspace(0.0, 1.0, 400)
        t_grid = 2739.375 + tp + phi_grid * P
        v_j175 = rv_model(t_grid, 2739.375, P, tp, e, om, K1, gam)
        v_j100 = rv_model(t_grid, 0.0, P, tp, e, om, K1, gam)

        r4 = g4_map[sid]
        rms_100 = float(r4["rms_A_kms"])
        rms_175 = float(r4["rms_B_kms"])
        n_clean = int(r4["n_rv_clean"])

        ax.plot(phi_grid, v_j100, "--", color="#c53030", lw=1.15, alpha=0.9, label="XML J2010.0 (2455197.5)")
        ax.plot(phi_grid, v_j175, "-", color="#1d4ed8", lw=1.4, label="True J2017.5 (2457936.875)")
        ax.errorbar(phi_obs, v, yerr=ve, fmt="o", color="#0f172a", ms=2.6, elinewidth=0.7, capsize=1.5, zorder=4, label=f"DR4 RVS (N={n_clean})")

        ax.set_title(title, fontsize=7.5)
        ax.set_xlim(0.0, 1.0)
        ax.set_ylabel("RV (km/s)")
        if ax in axes[1]:
            ax.set_xlabel("Orbital Phase (J2017.5 periastron = 0)")

        info = f"N = {n_clean} RVs (e = {e:.2f})\nRMS(J2010.0) = {rms_100:.2f} km/s\nRMS(J2017.5) = {rms_175:.2f} km/s"
        if sid == 4318465066420528000:
            dt0 = rep_map[sid]["delta_t0_best_d"]
            seff = rep_map[sid]["delta_t0_sigma_eff_d"]
            info += f"\nFit Δt₀ = +{dt0:.1f} ± {seff:.1f} d"
        elif sid in c3a_map:
            dt0 = c3a_map[sid]["direct_nonmodular_delta_t0_d"]
            sig = c3a_map[sid]["sigma_d"]
            info += f"\nFit Δt₀ = +{dt0:.1f} ± {sig:.1f} d"
        else:
            dchi2 = r4["chi2_A"] - r4["chi2_B"]
            info += f"\nΔχ² = +{dchi2:,.0f}"

        loc_map = {
            2107161743410940672: (0.97, 0.04, "right", "bottom"),
            6425795958477665280: (0.97, 0.04, "right", "bottom"),
            520352128482187136:  (0.50, 0.96, "center", "top"),
            4318465066420528000: (0.03, 0.96, "left", "top"),
        }
        # Add generous top headroom on (c) and (d) so stats boxes have ZERO overlap with curves or error bars
        if sid in (520352128482187136, 4318465066420528000):
            y_lo = float(min(np.min(v_j100), np.min(v_j175), np.min(v - ve)))
            y_hi = float(max(np.max(v_j100), np.max(v_j175), np.max(v + ve)))
            span = y_hi - y_lo
            ax.set_ylim(y_lo - 0.08 * span, y_hi + 0.62 * span)
        loc_x, loc_y, ha, va = loc_map[sid]
        ax.text(loc_x, loc_y, info, transform=ax.transAxes, ha=ha, va=va, fontsize=6.5,
                bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#cbd5e1", alpha=0.96), zorder=6)

    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles[:2] + [Line2D([0], [0], marker="o", color="#0f172a", lw=0, ms=3.5)],
               ["XML J2010.0 (2455197.5)", "True J2017.5 (2457936.875)", "Gaia DR4 RVS epochs"],
               loc="upper center", ncol=3, frameon=True, fontsize=7.4, bbox_to_anchor=(0.5, 1.02))
    fig.tight_layout(rect=[0, 0, 1, 0.955], w_pad=1.6, h_pad=1.2)
    save_both(fig, "fig1_tperi_proof")


def build_fig2_defects() -> None:
    emp2 = json.loads((TRACKD / "empirical_verification_part2.json").read_text())
    esa2 = json.loads((TRACKD / "esa_tap_bright_and_rpo.json").read_text())

    fig, axes = plt.subplots(2, 2, figsize=(7.0, 5.4))

    # (a) ApEmission
    ax = axes[0, 0]
    ap = emp2["results"]["ApEmission"]["sampled_stats"]
    labels = ["t1_spec\n(nm)", "t2_spec\n(mm)", "t3_spec\n(nm)", "t1_phot\n(nm)", "t2_phot\n(mm)", "t3_phot\n(nm)"]
    keys = ["activityindex_t1_spec_uncertainty", "activityindex_t2_spec_uncertainty", "activityindex_t3_spec_uncertainty",
            "activityindex_t1_phot_uncertainty", "activityindex_t2_phot_uncertainty", "activityindex_t3_phot_uncertainty"]
    meds = [ap[k]["median"] for k in keys]
    p05s = [ap[k]["p05"] for k in keys]
    p95s = [ap[k]["p95"] for k in keys]
    colors = ["#2b6cb0", "#c53030", "#2b6cb0", "#2f855a", "#c53030", "#2f855a"]
    x = np.arange(len(labels))
    ax.bar(x, meds, color=colors, alpha=0.88, width=0.58, edgecolor="#1e293b", lw=0.6)
    ax.errorbar(x, meds, yerr=[[max(0, m - lo) for m, lo in zip(meds, p05s)], [max(0, hi - m) for m, hi in zip(meds, p95s)]],
                fmt="none", ecolor="#111", capsize=2.2, lw=0.9)
    ax.set_yscale("log")
    ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=6.8)
    ax.set_ylabel("Raw Value (med & 5–95%)")
    ax.set_title("(a) NEW-02: ApEmission t2 Typo (spec & phot)", fontsize=7.6)
    for xi, mv, hi in zip(x, meds, p95s):
        ax.text(xi, hi * 1.15, f"{mv:.4f}", ha="center", va="bottom", fontsize=6.3, fontweight="bold")
    ax.set_ylim(2.5e-4, max(p95s) * 2.4)

    # (b) ResolvedPairOrbit (astronomically exact JD labels!)
    ax = axes[0, 1]
    rpo_pairs = esa2["resolved_pair_orbit_dr4_proof"]["pairs"]
    orig_order = ["J2017.5_2457936.875", "J2016.0_2457388.5", "J2010.0_2455197.5", "J2000.0_2451544.5"]
    orig_labels = ["J2017.5\n2457936.875", "2016 Jan 1.0\n2457388.5", "XML J2010.0\n2455197.5", "2000 Jan 1.0\n2451544.5"]
    box_data = [[p["residuals_mas"][k] for p in rpo_pairs] for k in orig_order]
    bp = ax.boxplot(box_data, tick_labels=orig_labels, patch_artist=True, showfliers=True, widths=0.5,
                    flierprops=dict(markersize=3.2))
    for patch, col in zip(bp["boxes"], ["#2f855a", "#94a3b8", "#c53030", "#94a3b8"]):
        patch.set_facecolor(col); patch.set_alpha(0.78)
    for med in bp["medians"]:
        med.set_color("#111"); med.set_linewidth(1.5)
    ax.set_yscale("log"); ax.set_ylim(1.0, 5200.0)
    ax.tick_params(axis="x", labelsize=6.5)
    ax.set_ylabel("J2017.5 Sky Residual (mas)")
    ax.set_title("(b) NEW-04a: ResolvedPairOrbit (21 Pairs)", fontsize=7.6)
    for i, vals in enumerate(box_data, 1):
        ax.text(i, np.max(vals) * 1.28, f"{np.median(vals):.2f}", ha="center", va="bottom", fontsize=6.6, fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="#cbd5e1", alpha=0.9))

    # (c) RvConstrainedSingleSystems
    ax = axes[1, 0]
    rcs = pd.read_parquet(CACHE / "RvConstrainedSingleSystems.parquet")
    sub = rcs[["period", "t_periastron", "t0_rv"]].dropna()
    sub = sub[(sub["t0_rv"] > 2.4e6) & (sub["t_periastron"].abs() < 1e6)]
    p_arr = sub["period"].to_numpy()
    d_2017 = np.abs(((sub["t0_rv"].to_numpy() - (sub["t_periastron"].to_numpy() + 2457936.875)) / p_arr + 0.5) % 1.0 - 0.5)
    d_2010 = np.abs(((sub["t0_rv"].to_numpy() - (sub["t_periastron"].to_numpy() + 2455197.5)) / p_arr + 0.5) % 1.0 - 0.5)
    bins_p = np.linspace(0, 0.5, 26)
    ax.hist(d_2017, bins=bins_p, color="#2f855a", alpha=0.80, label=f"J2017.5 + Full JD (med={np.median(d_2017):.4f})")
    ax.hist(d_2010, bins=bins_p, color="#c53030", alpha=0.55, label=f"XML J2010.0 (med={np.median(d_2010):.4f})")
    ax.set_xlabel("Phase Residual |Δφ| (cycles)")
    ax.set_ylabel("Solutions (N = 387)")
    ax.set_title("(c) NEW-04a/b: RvConstrainedSingleSystems", fontsize=7.6)
    ax.legend(fontsize=6.5, loc="upper right")

    # (d) VariMicrolensing — EXACT level-0 identity across ALL 1,360 archive events (max |resid| = 2.33e-10 d = 20.12 us!)
    ax = axes[1, 1]
    df_ml = pd.read_parquet(CACHE / "vari_microlensing_all_1360.parquet").dropna(subset=["paczynski0_tmax", "paczynski2_tmax", "paczynski2_t0_parallax"])
    xg = np.linspace(1480, 4050, 100)
    ax.plot(xg, xg, "--", color="#64748b", lw=1.1, label="1:1 (both BJD − 2455197.5)")
    ax.plot(xg, xg + 5197.5, "-", color="#c53030", lw=1.4, zorder=4, label="+5,197.500000 d (exact level-0)")
    ax.scatter(df_ml["paczynski2_tmax"], df_ml["paczynski2_t0_parallax"], s=5.5, color="#94a3b8", alpha=0.30, edgecolors="none", zorder=2,
               label=r"vs. paczynski2_tmax (blending/$\pi_{\mathrm{E}}$ drift)")
    ax.scatter(df_ml["paczynski0_tmax"], df_ml["paczynski2_t0_parallax"], s=8.0, color="#9b2c2c", alpha=0.65, edgecolors="none", zorder=3,
               label=f"vs. paczynski0_tmax (all N = {len(df_ml):,})")
    ax.set_xlim(1450, 4080); ax.set_ylim(1350, 9600)
    ax.set_xlabel("paczynski{0,2}_tmax (d; BJD − 2455197.5)")
    ax.set_ylabel("paczynski2_t0_parallax (d)")
    ax.set_title("(d) NEW-03: Exact +5,197.5 d Microlensing Identity", fontsize=7.5)
    ax.annotate("Exact across 1,360/1,360 rows:\nt0_parallax − p0_tmax = +5,197.500000 d\n(max |resid| = 2.33×10⁻¹⁰ d = 20.12 μs)",
                xy=(2661, 7859), xytext=(1520, 4650),
                arrowprops=dict(arrowstyle="->", color="#9b2c2c", lw=1.0),
                fontsize=6.2, bbox=dict(boxstyle="round,pad=0.22", fc="#fff5f5", ec="#c53030", lw=0.7))
    ax.legend(fontsize=5.8, loc="lower right")

    fig.tight_layout()
    save_both(fig, "fig2_archive_defects_overview")


def build_fig3_scales() -> None:
    pv = json.loads((TRACKD / "pv_and_dr3_dr4_scale_audit.json").read_text())
    br = json.loads((TRACKD / "allsky_bright_dr3_dr4_patch.json").read_text())
    b = pd.read_parquet(CACHE / "dr3_dr4_bright_allsky_clean.parquet")
    t = pd.read_parquet(CACHE / "dr3_dr4_g13_14_allsky_clean.parquet")
    a = pd.read_parquet(CACHE / "dr3_dr4_clean_matched.parquet")

    all_map = {r["dr4_col"]: r for r in pv["dr3_dr4_scale_audit"]["column_stats"]}
    br_map = {r["column"]: r for r in br["stats_7_13"]}
    aen_npos = br_map["astrometric_excess_noise"]["n_pos"]
    aen_ntot = br_map["astrometric_excess_noise"]["n"]

    show_cols = [
        ("ipd_gof_harmonic_amp (G<13)", br_map["ipd_gof_harmonic_amplitude"]["pw_med_ratio"], br_map["ipd_gof_harmonic_amplitude"]["pw_iqr"], "#c53030"),
        ("ipd_gof_harmonic_amp (All-Sky)", all_map["ipd_gof_harmonic_amplitude"]["pw_med_ratio_dr4_over_dr3"], all_map["ipd_gof_harmonic_amplitude"]["pw_iqr_ratio"], "#c53030"),
        ("ag (GSP-Phot, N=1492)", all_map["ag"]["pw_med_ratio_dr4_over_dr3"], all_map["ag"]["pw_iqr_ratio"], "#dd6b20"),
        ("astrometric_n_obs_al", all_map["astrometric_n_obs_al"]["pw_med_ratio_dr4_over_dr3"], all_map["astrometric_n_obs_al"]["pw_iqr_ratio"], "#2563eb"),
        ("ebpminrp (GSP-Phot)", all_map["ebpminrp"]["pw_med_ratio_dr4_over_dr3"], all_map["ebpminrp"]["pw_iqr_ratio"], "#dd6b20"),
        ("distance_gspphot", all_map["distance_gspphot"]["pw_med_ratio_dr4_over_dr3"], all_map["distance_gspphot"]["pw_iqr_ratio"], "#dd6b20"),
        ("phot_g_mean_flux_over_err", all_map["phot_g_mean_flux_over_error"]["pw_med_ratio_dr4_over_dr3"], all_map["phot_g_mean_flux_over_error"]["pw_iqr_ratio"], "#2563eb"),
        ("rv_amplitude_robust (G<13)", br_map["rv_amplitude_robust"]["pw_med_ratio"], br_map["rv_amplitude_robust"]["pw_iqr"], "#15803d"),
        ("rv_chisq_pvalue (G<13)", br_map["rv_chisq_pvalue"]["pw_med_ratio"], br_map["rv_chisq_pvalue"]["pw_iqr"], "#15803d"),
        ("ruwe (All-Sky)", all_map["ruwe"]["pw_med_ratio_dr4_over_dr3"], all_map["ruwe"]["pw_iqr_ratio"], "#15803d"),
        ("vbroad (G<13, N=355)", br_map["vbroad"]["pw_med_ratio"], br_map["vbroad"]["pw_iqr"], "#15803d"),
        ("mass_flame (G<13)", br_map["mass_flame"]["pw_med_ratio"], br_map["mass_flame"]["pw_iqr"], "#15803d"),
        ("radius_flame (G<13)", br_map["radius_flame"]["pw_med_ratio"], br_map["radius_flame"]["pw_iqr"], "#15803d"),
        ("parallax_error (All-Sky)", all_map["parallax_error"]["pw_med_ratio_dr4_over_dr3"], all_map["parallax_error"]["pw_iqr_ratio"], "#2563eb"),
        ("radial_velocity_error", all_map["radial_velocity_error"]["pw_med_ratio_dr4_over_dr3"], all_map["radial_velocity_error"]["pw_iqr_ratio"], "#2563eb"),
        ("pmra_error", all_map["pmra_error"]["pw_med_ratio_dr4_over_dr3"], all_map["pmra_error"]["pw_iqr_ratio"], "#2563eb"),
        ("vbroad_error (G<13)", br_map["vbroad_error"]["pw_med_ratio"], br_map["vbroad_error"]["pw_iqr"], "#7c3aed"),
        (f"astrom_excess_noise ({aen_npos}/{aen_ntot})", br_map["astrometric_excess_noise"]["pw_med_ratio"], br_map["astrometric_excess_noise"]["pw_iqr"], "#7c3aed"),
    ]

    # Use 2 columns: Left (a) horizontal scale ratios; Right (b) 2 stacked clean subpanels (no dual-y collision!)
    fig = plt.figure(figsize=(7.0, 4.35))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.25, 1.05], height_ratios=[1.0, 1.0], wspace=0.28, hspace=0.14)
    ax1 = fig.add_subplot(gs[:, 0])
    ax2_top = fig.add_subplot(gs[0, 1])
    ax2_bot = fig.add_subplot(gs[1, 1], sharex=ax2_top)

    y = np.arange(len(show_cols))[::-1]
    ax1.axvline(1.0, color="#111", lw=0.9, ls="-", zorder=1)
    ax1.axvline(66.0 / 34.0, color="#2563eb", lw=0.85, ls=":", zorder=1)
    ax1.axvline((66.0 / 34.0) ** -1.5, color="#2563eb", lw=0.85, ls="-.", zorder=1)
    ax1.text(66.0 / 34.0 * 1.15, 0.2, "1.94×", fontsize=5.9, color="#2563eb", rotation=90, va="bottom")
    ax1.text((66.0 / 34.0) ** -1.5 * 0.80, 12.6, "0.37×", fontsize=5.9, color="#2563eb", rotation=90, va="center", ha="right")

    for yi, (lbl, rat, iqr, col) in zip(y, show_cols):
        ax1.plot([iqr[0], iqr[1]], [yi, yi], color=col, lw=1.7, alpha=0.55, zorder=3)
        ax1.scatter([rat], [yi], color=col, s=26, zorder=4, edgecolor="#111", lw=0.45)
        # Place labels cleanly with zero line or legend collisions
        if lbl in ("pmra_error", "vbroad_error (G<13)", f"astrom_excess_noise ({aen_npos}/{aen_ntot})"):
            x_txt = min(iqr[0], rat) * 0.82
            ha_txt = "right"
        elif lbl in ("parallax_error (All-Sky)", "radial_velocity_error"):
            x_txt = max(1.16, max(iqr[1], rat) * 1.25)
            ha_txt = "left"
        else:
            x_txt = max(iqr[1], rat) * 1.18
            ha_txt = "left"
        ax1.text(x_txt, yi, f"{rat:.2f}×", va="center", ha=ha_txt, fontsize=6.1, color=col, fontweight="bold",
                 bbox=dict(boxstyle="round,pad=0.05", fc="white", ec="none", alpha=0.92), zorder=5)
    ax1.set_xscale("log"); ax1.set_xlim(0.032, 260.0)
    ax1.set_yticks(y); ax1.set_yticklabels([c[0] for c in show_cols], fontsize=6.5)
    ax1.set_xlabel("Pairwise Median Ratio (DR4 / DR3) & IQR")
    ax1.set_title("(a) DR4 / DR3 Scale Shifts (N = 5,691)", fontsize=7.6)
    handles = [
        Line2D([0], [0], marker="o", color="#c53030", lw=1.5, ms=4, label="DR3→DR4 IPD fix"),
        Line2D([0], [0], marker="o", color="#dd6b20", lw=1.5, ms=4, label="GSP-Phot recal."),
        Line2D([0], [0], marker="o", color="#2563eb", lw=1.5, ms=4, label="66/34-mo scaling"),
        Line2D([0], [0], marker="o", color="#15803d", lw=1.5, ms=4, label="Scale-stable (~1×)"),
        Line2D([0], [0], marker="o", color="#7c3aed", lw=1.5, ms=4, label="Bright error drop"),
    ]
    ax1.legend(handles=handles, loc="lower right", bbox_to_anchor=(0.99, 0.04), fontsize=5.5, frameon=True, framealpha=0.96)

    # Panel (b) top: % > 0.15 with exact Wilson 95% binomial error bars!
    # Panel (b) bottom: Pairwise Median DR4/DR3 ratio with IQR shading!
    bins_spec = [
        (8.5,  b[b["g4_mag"] < 10], "ipd_ha_3", "ipd_ha_4"),
        (10.75, b[(b["g4_mag"] >= 10) & (b["g4_mag"] < 11.5)], "ipd_ha_3", "ipd_ha_4"),
        (12.0, b[(b["g4_mag"] >= 11.5) & (b["g4_mag"] < 12.5)], "ipd_ha_3", "ipd_ha_4"),
        (12.75, b[b["g4_mag"] >= 12.5], "ipd_ha_3", "ipd_ha_4"),
        (13.5, t, "ipd_ha_3", "ipd_ha_4"),
        (15.0, a[(a["phot_g_mean_mag_dr4"] >= 14) & (a["phot_g_mean_mag_dr4"] < 16)], "ipd_gof_harmonic_amplitude_dr3", "ipd_gof_harmonic_amplitude_dr4"),
        (17.0, a[(a["phot_g_mean_mag_dr4"] >= 16) & (a["phot_g_mean_mag_dr4"] < 18)], "ipd_gof_harmonic_amplitude_dr3", "ipd_gof_harmonic_amplitude_dr4"),
        (18.75, a[(a["phot_g_mean_mag_dr4"] >= 18) & (a["phot_g_mean_mag_dr4"] < 19.5)], "ipd_gof_harmonic_amplitude_dr3", "ipd_gof_harmonic_amplitude_dr4"),
        (20.5, a[a["phot_g_mean_mag_dr4"] >= 19.5], "ipd_gof_harmonic_amplitude_dr3", "ipd_gof_harmonic_amplitude_dr4"),
    ]
    gx, p4s, lo4s, hi4s, p3s, lo3s, hi3s, rats, q25s, q75s = [], [], [], [], [], [], [], [], [], []
    for xc, sub, c3, c4 in bins_spec:
        gx.append(xc)
        p4, l4, h4 = wilson_ci(int((sub[c4] > 0.15).sum()), len(sub))
        p3, l3, h3 = wilson_ci(int((sub[c3] > 0.15).sum()), len(sub))
        r = (sub[c4] / sub[c3]).replace([np.inf, -np.inf], np.nan).dropna()
        p4s.append(p4); lo4s.append(p4 - l4); hi4s.append(h4 - p4)
        p3s.append(p3); lo3s.append(p3 - l3); hi3s.append(h3 - p3)
        rats.append(float(r.median())); q25s.append(float(r.quantile(0.25))); q75s.append(float(r.quantile(0.75)))

    ax2_top.axvline(13.0, color="#1e293b", ls="-.", lw=1.0)
    ax2_top.errorbar(gx, p4s, yerr=[lo4s, hi4s], fmt="-s", color="#1d4ed8", ms=3.5, lw=1.3, capsize=2.0, label="DR4 > 0.15 (95% CI)")
    ax2_top.errorbar(gx, p3s, yerr=[lo3s, hi3s], fmt=":^", color="#64748b", ms=3.2, lw=1.0, capsize=1.5, label="DR3 > 0.15")
    ax2_top.text(13.35, 31.0, "G = 13 transition\n[12.5, 13.0): 47.8%\n[13.0, 14.0): 15.2%", fontsize=5.6, fontweight="bold", color="#0f172a",
                 bbox=dict(boxstyle="round,pad=0.18", fc="#f8fafc", ec="#94a3b8", lw=0.7))
    ax2_top.set_ylim(-4, 65); ax2_top.set_ylabel("Clean Stars > 0.15 (%)")
    ax2_top.set_title("(b) G-Mag Profile of ipd_gof_harmonic_amplitude", fontsize=7.6)
    ax2_top.legend(loc="upper right", fontsize=5.6, frameon=True, framealpha=0.95)
    plt.setp(ax2_top.get_xticklabels(), visible=False)

    ax2_bot.axvline(13.0, color="#1e293b", ls="-.", lw=1.0)
    ax2_bot.axhline(1.0, color="#475569", ls="--", lw=0.8)
    ax2_bot.fill_between(gx, q25s, q75s, color="#c53030", alpha=0.18, label="Pairwise IQR (25–75%)")
    ax2_bot.plot(gx, rats, "-o", color="#c53030", ms=3.6, lw=1.35, label="Median DR4 / DR3 ratio")
    ax2_bot.set_xlim(7.8, 21.3); ax2_bot.set_ylim(0, 21.5)
    ax2_bot.set_xlabel("Gaia DR4 G Magnitude (mag)")
    ax2_bot.set_ylabel("DR4 / DR3 Ratio")
    ax2_bot.legend(loc="upper right", fontsize=5.9, frameon=True)

    fig.subplots_adjust(left=0.25, right=0.98, top=0.92, bottom=0.11)
    save_both(fig, "fig3_dr3_dr4_scale_shifts")


if __name__ == "__main__":
    build_fig1_tperi()
    build_fig2_defects()
    build_fig3_scales()
    print("ALL 3 PRINT-WIDTH VECTOR PDF FIGURES GENERATED!")
