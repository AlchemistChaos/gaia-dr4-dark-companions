#!/usr/bin/env python3
"""Build all 5 ApJS/A&A 7.0-in print-width vector PDF figures for main.tex.

Pure-white 4-sided boxed axes with inward ticks, Okabe-Ito colorblind-safe
palettes, compact 6.0-8.2 pt ApJS typography, Wilson 95% binomial CIs, runtime
assertions on cached inputs, and zero hardcoded home paths.
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.lines import Line2D

JD_J2010_0 = 2455197.5
JD_J2017_5 = 2457936.875
OFFSET_J2017_5 = 2739.375
JULIAN_YEAR_D = 365.25
OBLIQUITY_DEG = 23.4392911

# Okabe-Ito colorblind-safe palette
OI_BLUE = "#0072B2"
OI_VERM = "#D55E00"
OI_GREEN = "#009E73"
OI_ORANGE = "#E69F00"
OI_PURPLE = "#CC79A7"
OI_SKY = "#56B4E9"
OI_DARK = "#111827"
OI_SLATE = "#64748b"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Helvetica", "Arial"],
    "mathtext.fontset": "dejavusans",
    "font.size": 8.0,
    "axes.titlesize": 8.2,
    "axes.titleweight": "normal",
    "axes.labelsize": 8.0,
    "axes.linewidth": 0.75,
    "xtick.labelsize": 7.4,
    "ytick.labelsize": 7.4,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.top": True,
    "ytick.right": True,
    "xtick.minor.visible": True,
    "ytick.minor.visible": True,
    "legend.fontsize": 7.0,
    "axes.spines.top": True,
    "axes.spines.right": True,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "axes.grid": True,
    "grid.color": "#cbd5e1",
    "grid.alpha": 0.35,
    "grid.linestyle": ":",
    "grid.linewidth": 0.6,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})


def solve_kepler_vec(M: np.ndarray, e: float) -> np.ndarray:
    Mw = np.arctan2(np.sin(M), np.cos(M))
    E = np.where(e < 0.8, Mw + e * np.sin(Mw), np.where(Mw >= 0, np.pi * 0.9, -np.pi * 0.9))
    for _ in range(12):
        f = E - e * np.sin(E) - Mw
        fp = np.maximum(1.0 - e * np.cos(E), 1e-12)
        E = E - f / fp
    return E


def rv_model(t_j10: np.ndarray, origin_shift: float, P: float, tperi: float, e: float, om_deg: float, K1: float, gamma: float) -> np.ndarray:
    M = 2.0 * np.pi * ((t_j10 - (origin_shift + tperi)) / P)
    E = solve_kepler_vec(M, e)
    nu = 2.0 * np.arctan2(np.sqrt(1.0 + e) * np.sin(E / 2.0), np.sqrt(1.0 - e) * np.cos(E / 2.0))
    om = math.radians(om_deg)
    return gamma + K1 * (np.cos(nu + om) + e * np.cos(om))


def wilson_ci(k: int, n: int, z: float = 1.95996398454) -> tuple[float, float, float]:
    if n <= 0:
        raise ValueError(f"Zero or negative denominator in Wilson CI: k={k}, n={n}")
    p = k / n
    d = 1.0 + z * z / n
    c = (p + z * z / (2.0 * n)) / d
    h = z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n) / d
    return 100.0 * p, 100.0 * max(0.0, c - h), 100.0 * min(1.0, c + h)


def ra_dec_to_ecl_lat_deg(ra_deg: np.ndarray, dec_deg: np.ndarray) -> np.ndarray:
    eps = np.radians(OBLIQUITY_DEG)
    ra = np.radians(ra_deg)
    dec = np.radians(dec_deg)
    sinb = np.sin(dec) * np.cos(eps) - np.cos(dec) * np.sin(eps) * np.sin(ra)
    return np.degrees(np.arcsin(np.clip(sinb, -1.0, 1.0)))


def save_both(fig: plt.Figure, out_dir: Path, stem: str) -> None:
    pdf_path = out_dir / f"{stem}.pdf"
    png_path = out_dir / f"_preview_{stem}.png"
    fig.savefig(pdf_path, bbox_inches="tight")
    fig.savefig(png_path, dpi=220, bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote {pdf_path.name} ({pdf_path.stat().st_size:,} B) & {png_path.name}")


# =============================================================================
# FIGURE 1: Phase-folded Gaia DR4 RVS radial velocities (4 benchmark orbits)
# =============================================================================
def build_fig1_tperi(evid: Path, out_dir: Path) -> None:
    tc = pd.read_parquet(evid / "targets_catalog.parquet").set_index("source_id")
    rv = pd.read_parquet(evid / "raw_epoch_rv.parquet")
    g4 = json.loads((evid / "gate4_empirical_results.json").read_text())
    g4_map = {int(r["source_id"]): r for r in g4["check2_per_star_rv_results"]}
    c3a_map = {int(r["source_id"]): r for r in g4["check3a_single_star_nonmodular_gt2739d"]}

    # Fail explicitly on unrecognized RV flag schema
    required_rv_cols = {"source_id", "obs_time_rv", "radial_velocity", "radial_velocity_error",
                        "rv_validity_flag", "rv_outlier_probability"}
    missing = required_rv_cols.difference(rv.columns)
    if missing:
        raise RuntimeError(f"Missing expected RV columns in raw_epoch_rv.parquet: {sorted(missing)}")

    panels = [
        (2107161743410940672, r"(a) SB1 2107161743410940672 ($P = 21.0\,$d)"),
        (6425795958477665280, r"(b) AS-SB1 6425795958477665280 ($P = 726.2\,$d)"),
        (520352128482187136,  r"(c) RVS 520352128482187136 ($P = 3{,}598\,$d)"),
        (4318465066420528000, r"(d) Gaia BH3 ($P = 4{,}400\,$d)"),
    ]

    fig, axes = plt.subplots(2, 2, figsize=(7.0, 5.15))
    for ax, (sid, title) in zip(axes.flat, panels):
        row = tc.loc[sid]
        sub = rv[rv["source_id"] == sid].copy()
        sub = sub[(sub["rv_validity_flag"] == True) & (sub["rv_outlier_probability"].fillna(0.0) < 0.25)]
        finite_mask = (
            np.isfinite(sub["obs_time_rv"])
            & np.isfinite(sub["radial_velocity"])
            & np.isfinite(sub["radial_velocity_error"])
            & (sub["radial_velocity_error"] > 0.0)
        )
        sub = sub[finite_mask]
        t = sub["obs_time_rv"].to_numpy(float)
        v = sub["radial_velocity"].to_numpy(float)
        ve = sub["radial_velocity_error"].to_numpy(float)

        P = float(row["period"])
        tp = float(row["t_periastron"])
        e = float(row["eccentricity"])
        om = float(row["arg_periastron"])
        K1 = float(row["semi_amplitude_primary"])
        gam = float(row["center_of_mass_velocity"])

        # Recompute N, RMS, and Delta chi2 directly from selected points & assert agreement with receipt
        v_pred_100 = rv_model(t, 0.0, P, tp, e, om, K1, gam)
        v_pred_175 = rv_model(t, OFFSET_J2017_5, P, tp, e, om, K1, gam)
        n_clean = int(len(t))
        rms_100 = float(np.sqrt(np.mean((v - v_pred_100) ** 2)))
        rms_175 = float(np.sqrt(np.mean((v - v_pred_175) ** 2)))
        chi2_100 = float(np.sum(((v - v_pred_100) / ve) ** 2))
        chi2_175 = float(np.sum(((v - v_pred_175) / ve) ** 2))
        dchi2 = chi2_100 - chi2_175

        r4 = g4_map[sid]
        assert n_clean == int(r4["n_rv_clean"]), f"{sid}: n mismatch {n_clean} vs {r4['n_rv_clean']}"
        assert abs(rms_100 - float(r4["rms_A_kms"])) < 1e-4, f"{sid}: rms_100 mismatch"
        assert abs(rms_175 - float(r4["rms_B_kms"])) < 1e-4, f"{sid}: rms_175 mismatch"

        phi_obs = ((t - (OFFSET_J2017_5 + tp)) / P) % 1.0
        phi_grid = np.linspace(0.0, 1.0, 450)
        t_grid = OFFSET_J2017_5 + tp + phi_grid * P
        v_j175 = rv_model(t_grid, OFFSET_J2017_5, P, tp, e, om, K1, gam)
        v_j100 = rv_model(t_grid, 0.0, P, tp, e, om, K1, gam)

        ax.plot(phi_grid, v_j100, "--", color=OI_VERM, lw=1.2, alpha=0.92, zorder=3)
        ax.plot(phi_grid, v_j175, "-", color=OI_BLUE, lw=1.45, zorder=4)
        ax.errorbar(phi_obs, v, yerr=ve, fmt="o", color=OI_DARK, ms=2.6, elinewidth=0.7, capsize=1.4, zorder=5)

        ax.set_title(title, fontsize=7.8, pad=4)
        ax.set_xlim(-0.025, 1.025)
        ax.set_ylabel(r"RV ($\mathrm{km\,s^{-1}}$)")
        if ax in axes[1]:
            ax.set_xlabel("Orbital Phase (J2017.5 periastron = 0)")

        info = (
            f"N = {n_clean} ($e = {e:.2f}$)\n"
            f"RMS: {rms_100:.2f} → {rms_175:.2f} km s$^{{-1}}$"
        )
        # Unify Panels (c) and (d) to the same formal error convention from the 14-orbit run
        if sid in c3a_map:
            dt0 = float(c3a_map[sid]["direct_nonmodular_delta_t0_d"])
            sig = float(c3a_map[sid]["sigma_d"])
            info += f"\nFit $\\Delta t_0$ = +{dt0:.1f} $\\pm$ {sig:.1f} d (formal)"
        else:
            info += f"\n$\\Delta\\chi^2$ = +{dchi2:,.0f}"

        y_lo = float(min(np.min(v_j100), np.min(v_j175), np.min(v - ve)))
        y_hi = float(max(np.max(v_j100), np.max(v_j175), np.max(v + ve)))
        span = y_hi - y_lo

        if sid == 2107161743410940672:
            # Reserve clean bottom margin so stats box covers ZERO model curve segments
            ax.set_ylim(y_lo - 0.36 * span, y_hi + 0.08 * span)
            loc_x, loc_y, ha, va = (0.97, 0.03, "right", "bottom")
        elif sid == 6425795958477665280:
            ax.set_ylim(y_lo - 0.14 * span, y_hi + 0.08 * span)
            loc_x, loc_y, ha, va = (0.88, 0.04, "right", "bottom")
        elif sid == 520352128482187136:
            ax.set_ylim(y_lo - 0.07 * span, y_hi + 0.50 * span)
            loc_x, loc_y, ha, va = (0.50, 0.96, "center", "top")
        else:
            ax.set_ylim(y_lo - 0.08 * span, y_hi + 0.48 * span)
            loc_x, loc_y, ha, va = (0.03, 0.96, "left", "top")

        ax.text(
            loc_x, loc_y, info, transform=ax.transAxes, ha=ha, va=va, fontsize=6.9,
            bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#94a3b8", lw=0.6, alpha=0.96), zorder=6,
        )

    leg_handles = [
        Line2D([0], [0], color=OI_VERM, ls="--", lw=1.3, label="XML J2010.0 (JD 2455197.5)"),
        Line2D([0], [0], color=OI_BLUE, ls="-", lw=1.5, label="Adopted J2017.5 (JD 2457936.875)"),
        Line2D([0], [0], marker="o", color=OI_DARK, lw=0, ms=3.5, label="Gaia DR4 RVS epochs"),
    ]
    fig.legend(handles=leg_handles, loc="upper center", ncol=3, frameon=True,
               edgecolor="#cbd5e1", facecolor="white", fontsize=7.2, bbox_to_anchor=(0.5, 1.015))
    fig.tight_layout(rect=[0, 0, 1, 0.955], w_pad=1.5, h_pad=1.15)
    save_both(fig, out_dir, "fig1_tperi_proof")


# =============================================================================
# FIGURE 2 (Printed Fig 2, Sec 3): Gaia BH1 1D AL Astrometry + 6.6M Phase CDF
# =============================================================================
def collapse_al_transits(df_ast: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for _, r in df_ast.iterrows():
        t_ns = np.asarray(r["obs_time_tcb"], dtype=np.float64)
        bc_ns = float(r["obs_time_bary_corr"]) if pd.notna(r["obs_time_bary_corr"]) else float("nan")
        plx_f = float(r["parallax_factor_al"]) if pd.notna(r["parallax_factor_al"]) else float("nan")
        if not (np.isfinite(bc_ns) and np.isfinite(plx_f)):
            continue
        psi_deg = np.asarray(r["scan_pos_angle"], dtype=np.float64)
        w = np.asarray(r["centroid_pos_al"], dtype=np.float64)
        e = np.asarray(r["centroid_pos_error_al"], dtype=np.float64)
        used = np.asarray(r["used_by_agis_al"], dtype=bool)
        if (bool(r["multipeak"]) if pd.notna(r["multipeak"]) else False) or (bool(r["blended"]) if pd.notna(r["blended"]) else False):
            continue
        m = used & np.isfinite(t_ns) & np.isfinite(w) & np.isfinite(e) & (e > 0) & np.isfinite(psi_deg)
        if m.sum() < 3:
            continue
        w_m, e_m, t_m, psi_m = w[m], e[m], t_ns[m], np.radians(psi_deg[m])
        med = np.median(w_m)
        mad = 1.4826 * np.median(np.abs(w_m - med))
        if mad > 0:
            keep = np.abs(w_m - med) <= max(4.0 * mad, 4.0 * np.median(e_m))
            if keep.sum() >= 3:
                w_m, e_m, t_m, psi_m = w_m[keep], e_m[keep], t_m[keep], psi_m[keep]
        iv = 1.0 / (e_m ** 2)
        w_tr = float(np.sum(w_m * iv) / np.sum(iv))
        e_tr = float(1.0 / math.sqrt(np.sum(iv)))
        t_j2010_d = (float(np.mean(t_m)) + bc_ns) / 86400e9
        psi_tr = float(math.atan2(float(np.mean(np.sin(psi_m))), float(np.mean(np.cos(psi_m)))))
        rows.append({
            "t_bjd": JD_J2010_0 + t_j2010_d,
            "psi_rad": psi_tr,
            "plx_fac": plx_f,
            "w_al_mas": w_tr,
            "w_err_mas": e_tr,
        })
    return pd.DataFrame(rows).sort_values("t_bjd").reset_index(drop=True)


def build_fig2_bh1_and_phase_cdf(evid: Path, out_dir: Path, audit_dir: Path | None = None) -> None:
    ast_raw = pd.read_parquet(evid / "raw_epoch_astrometry.parquet")
    ast_cat = pd.read_parquet(evid / "astrom_targets_catalog.parquet")
    bh1_sid = 4373465352415301632
    bh1_row = ast_cat[ast_cat["source_id"] == bh1_sid].iloc[0]
    tr = collapse_al_transits(ast_raw[ast_raw["source_id"] == bh1_sid])
    n_tr = int(len(tr))
    assert n_tr == 64, f"Expected 64 BH1 transits, got {n_tr}"

    t_bjd = tr["t_bjd"].to_numpy()
    t_yr = (t_bjd - JD_J2017_5) / JULIAN_YEAR_D
    psi = tr["psi_rad"].to_numpy()
    s_psi, c_psi = np.sin(psi), np.cos(psi)
    w_obs = tr["w_al_mas"].to_numpy()
    w_err = np.hypot(tr["w_err_mas"].to_numpy(), 0.05)

    X5 = np.column_stack([s_psi, c_psi, tr["plx_fac"].to_numpy(), t_yr * s_psi, t_yr * c_psi])
    inv_sig = 1.0 / w_err
    Q, _ = np.linalg.qr(X5 * inv_sig[:, None], mode="reduced")

    a0 = float(bh1_row["semi_major_axis"])
    inc = math.radians(float(bh1_row["inclination"]))
    om = math.radians(float(bh1_row["arg_periastron"]))
    Om = math.radians(float(bh1_row["pos_ascending_node"]))
    c_om, s_om, c_Om, s_Om, c_i = math.cos(om), math.sin(om), math.cos(Om), math.sin(Om), math.cos(inc)
    A = a0 * (c_om * c_Om - s_om * s_Om * c_i)
    B = a0 * (c_om * s_Om + s_om * c_Om * c_i)
    F = a0 * (-s_om * c_Om - c_om * s_Om * c_i)
    G = a0 * (-s_om * s_Om + c_om * c_Om * c_i)
    P = float(bh1_row["period"])
    ecc = float(bh1_row["eccentricity"])
    tp_cat = float(bh1_row["t_periastron"])

    def resid_mas_for(delta_t0: float) -> tuple[np.ndarray, float, float]:
        tp_bjd = JD_J2010_0 + tp_cat + delta_t0
        M = (2.0 * np.pi / P) * (t_bjd - tp_bjd)
        E = solve_kepler_vec(M, ecc)
        X_orb = np.cos(E) - ecc
        Y_orb = math.sqrt(1.0 - ecc ** 2) * np.sin(E)
        d_dec = A * X_orb + F * Y_orb
        d_ra_star = B * X_orb + G * Y_orb
        w_orb = d_ra_star * s_psi + d_dec * c_psi
        y = (w_obs - w_orb) * inv_sig
        r = y - Q @ (Q.T @ y)
        res_mas = r * w_err
        return res_mas, float(np.sqrt(np.mean(res_mas ** 2))), float(np.sum(r ** 2))

    res_j10, rms_j10, c2_j10 = resid_mas_for(0.0)
    res_j17, rms_j17, c2_j17 = resid_mas_for(OFFSET_J2017_5)
    rms_ratio = rms_j10 / rms_j17
    dchi2_al = c2_j10 - c2_j17
    phi_bh1 = ((t_bjd - (JD_J2017_5 + tp_cat)) / P) % 1.0
    print(f"Fig 2a BH1: N={n_tr}, RMS={rms_j10:.4f}->{rms_j17:.4f} mas ({rms_ratio:.2f}x), dchi2={dchi2_al:.1f}")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.0, 3.2))

    # Panel (a): Gaia BH1 AL residuals
    ax1.axhline(0.0, color=OI_SLATE, ls="--", lw=0.85, zorder=1)
    ax1.scatter(phi_bh1, res_j10, marker="^", s=22, facecolors="none", edgecolors=OI_VERM, lw=0.95,
                label=f"XML J2010.0 (RMS = {rms_j10:.3f} mas)", zorder=3)
    ax1.errorbar(phi_bh1, res_j17, yerr=w_err, fmt="o", color=OI_BLUE, ms=3.0, elinewidth=0.65, capsize=1.2,
                 label=f"Adopted J2017.5 (RMS = {rms_j17:.3f} mas)", zorder=4)
    ax1.set_xlim(-0.025, 1.025)
    y_max = max(float(np.max(np.abs(res_j10))) * 1.18, 3.8)
    ax1.set_ylim(-y_max * 1.04, y_max * 1.34)
    ax1.set_xlabel("Orbital Phase (J2017.5 periastron = 0)")
    ax1.set_ylabel("Along-Scan Residual (mas)")
    ax1.set_title(rf"(a) Gaia BH1 1D AL Astrometry ($N = {n_tr}$)", fontsize=7.8, pad=4)
    ax1.legend(loc="upper left", fontsize=6.9, frameon=True, facecolor="white", edgecolor="#cbd5e1", framealpha=0.96)
    dchi2_str = f"{dchi2_al:,.1f}".replace(",", "{,}")
    ax1.text(
        0.97, 0.04,
        f"$P = {P:.1f}\\,$d, $e = {ecc:.2f}$\n$\\Delta\\chi^2_{{\\mathrm{{AL}}}} = +{dchi2_str}$\n{rms_ratio:.1f}× RMS reduction",
        transform=ax1.transAxes, ha="right", va="bottom", fontsize=6.9,
        bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#94a3b8", lw=0.6, alpha=0.96), zorder=6,
    )

    # Panel (b): 6.60M-orbit cumulative wrapped phase-displacement survival curve
    read_dir = audit_dir if audit_dir is not None else out_dir
    cdf = json.loads((read_dir / "pass5_phase_cdf.json").read_text())
    x_cyc = np.asarray(cdf["x_cycles"], dtype=float)
    s_all = 100.0 * np.asarray(cdf["survival_all_solutions"], dtype=float)
    s_src = 100.0 * np.asarray(cdf["survival_unique_sources_max"], dtype=float)
    s_uni = 100.0 * np.asarray(cdf["uniform_reference"], dtype=float)
    n_sol = int(cdf["n_primary_solutions"])
    n_src = int(cdf["n_unique_sources"])
    assert n_sol == 6596994 and n_src == 5732880
    m10 = cdf["milestones"]["0.10"]
    m25 = cdf["milestones"]["0.25"]
    p10_all, p10_src = 100.0 * m10["all_frac"], 100.0 * m10["src_max_frac"]
    p25_all, p25_src = 100.0 * m25["all_frac"], 100.0 * m25["src_max_frac"]
    print(f"Fig 2b Phase CDF: N_sol={n_sol:,}, N_src={n_src:,}; >0.10: {p10_all:.2f}%/{p10_src:.2f}%; >0.25: {p25_all:.2f}%/{p25_src:.2f}%")

    ax2.axvline(0.10, color=OI_VERM, ls=":", lw=0.95, zorder=2)
    ax2.axvline(0.25, color=OI_VERM, ls=":", lw=0.95, zorder=2)
    ax2.plot(x_cyc, s_uni, ":", color=OI_SLATE, lw=1.2, zorder=2, label=r"Uniform phase ref. ($1 - 2x$)")
    ax2.plot(x_cyc, s_all, "-", color=OI_BLUE, lw=1.75, zorder=4, label=f"All primary sol. (N = {n_sol:,})")
    ax2.plot(x_cyc, s_src, "--", color=OI_GREEN, lw=1.5, zorder=5, label=f"Unique IDs, max (N = {n_src:,})")
    ax2.scatter([0.10, 0.25], [p10_all, p25_all], color=OI_VERM, edgecolor=OI_DARK, s=26, lw=0.6, zorder=6)

    ax2.annotate(
        f"$>0.10$ cyc:\n{p10_all:.1f}% sol. ({p10_src:.1f}% IDs)",
        xy=(0.10, p10_all), xytext=(0.025, 42.0),
        arrowprops=dict(arrowstyle="->", color=OI_DARK, lw=0.8),
        fontsize=6.6, color=OI_DARK,
        bbox=dict(boxstyle="round,pad=0.20", fc="white", ec="#94a3b8", lw=0.6, alpha=0.96), zorder=7,
    )
    ax2.annotate(
        f"$>0.25$ cyc:\n{p25_all:.1f}% sol. ({p25_src:.1f}% IDs)",
        xy=(0.25, p25_all), xytext=(0.025, 9.0),
        arrowprops=dict(arrowstyle="->", color=OI_DARK, lw=0.8),
        fontsize=6.6, color=OI_DARK,
        bbox=dict(boxstyle="round,pad=0.20", fc="white", ec="#94a3b8", lw=0.6, alpha=0.96), zorder=7,
    )

    ax2.set_xlim(0.0, 0.50)
    ax2.set_xticks([0.0, 0.1, 0.2, 0.3, 0.4, 0.5])
    ax2.set_ylim(-2, 105)
    ax2.set_xlabel(r"Wrapped Phase Displacement Threshold $x$ (cycles)")
    ax2.set_ylabel(r"Fraction with $|\Delta\phi_{\mathrm{XML}}| > x$ (%)")
    ax2.set_title("(b) 6.60M-Orbit XML Phase-Shift Survival", fontsize=7.8, pad=4)
    ax2.legend(loc="upper right", fontsize=6.4, frameon=True, facecolor="white", edgecolor="#cbd5e1", framealpha=0.97)

    fig.tight_layout(w_pad=1.6)
    save_both(fig, out_dir, "fig2_bh1_and_phase_cdf")


# =============================================================================
# FIGURE 3 (Printed Fig 3, Sec 5-6): Archive metadata defects overview
# =============================================================================
def build_fig3_defects(trackd: Path, cache: Path, out_dir: Path) -> None:
    emp2 = json.loads((trackd / "empirical_verification_part2.json").read_text())
    esa2 = json.loads((trackd / "esa_tap_bright_and_rpo.json").read_text())

    fig, axes = plt.subplots(2, 2, figsize=(7.0, 5.15))

    # (a) ApEmission — Point-and-whisker on log y-axis (NO fictitious zero baseline!)
    ax = axes[0, 0]
    ap = emp2["results"]["ApEmission"]["sampled_stats"]
    labels = ["t1_spec\n(nm)", "t2_spec\n(mm)", "t3_spec\n(nm)", "t1_phot\n(nm)", "t2_phot\n(mm)", "t3_phot\n(nm)"]
    keys = [
        "activityindex_t1_spec_uncertainty", "activityindex_t2_spec_uncertainty", "activityindex_t3_spec_uncertainty",
        "activityindex_t1_phot_uncertainty", "activityindex_t2_phot_uncertainty", "activityindex_t3_phot_uncertainty",
    ]
    meds = [float(ap[k]["median"]) for k in keys]
    p05s = [float(ap[k]["p05"]) for k in keys]
    p95s = [float(ap[k]["p95"]) for k in keys]
    colors = [OI_BLUE, OI_VERM, OI_BLUE, OI_SKY, OI_VERM, OI_SKY]
    markers = ["o", "D", "o", "s", "D", "s"]
    x = np.arange(len(labels))
    for xi, mv, lo, hi, col, mk in zip(x, meds, p05s, p95s, colors, markers):
        ax.errorbar(
            [xi], [mv], yerr=[[max(0.0, mv - lo)], [max(0.0, hi - mv)]],
            fmt=mk, color=col, markeredgecolor=OI_DARK, markeredgewidth=0.65,
            ms=6.0, ecolor=col, elinewidth=1.45, capsize=3.5, capthick=1.1, zorder=4,
        )
        ax.text(xi, hi * 1.18, f"{mv:.4f}", ha="center", va="bottom", fontsize=6.8)
    ax.set_yscale("log")
    ax.set_xlim(-0.55, len(labels) - 0.45)
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=7.0)
    ax.tick_params(axis="x", which="minor", bottom=False, top=False)
    ax.set_ylabel("Raw Value (median & 5–95%)")
    ax.set_title("(a) ApEmission Ca II IRT Uncertainties", fontsize=7.8, pad=4)
    ax.set_ylim(2.5e-4, max(p95s) * 2.55)
    leg_a = [
        Line2D([0], [0], marker="o", color=OI_BLUE, markeredgecolor=OI_DARK, lw=1.2, ms=5.0, label="spec (decl. nm)"),
        Line2D([0], [0], marker="s", color=OI_SKY, markeredgecolor=OI_DARK, lw=1.2, ms=5.0, label="phot (decl. nm)"),
        Line2D([0], [0], marker="D", color=OI_VERM, markeredgecolor=OI_DARK, lw=1.2, ms=5.0, label="t2 (decl. mm)"),
    ]
    ax.legend(handles=leg_a, loc="lower right", fontsize=6.6, frameon=True, facecolor="white", edgecolor="#cbd5e1", framealpha=0.96)

    # (b) ResolvedPairOrbit — Okabe-Ito boxplots with median labels beside median bars
    ax = axes[0, 1]
    rpo_pairs = esa2["resolved_pair_orbit_dr4_proof"]["pairs"]
    assert len(rpo_pairs) == 21
    orig_order = ["J2017.5_2457936.875", "J2016.0_2457388.5", "J2010.0_2455197.5", "J2000.0_2451544.5"]
    orig_labels = ["J2017.5\n2457936.875", "2016 Jan 1.0\n2457388.5", "XML J2010.0\n2455197.5", "2000 Jan 1.0\n2451544.5"]
    box_data = [[float(p["residuals_mas"][k]) for p in rpo_pairs] for k in orig_order]
    positions = [0.85, 1.85, 2.85, 3.85]
    bp = ax.boxplot(
        box_data, positions=positions, tick_labels=orig_labels, patch_artist=True, showfliers=True, widths=0.30,
        flierprops=dict(markersize=3.2, markeredgecolor=OI_DARK),
        whiskerprops=dict(color=OI_DARK, lw=0.8), capprops=dict(color=OI_DARK, lw=0.8),
    )
    for patch, col, h in zip(bp["boxes"], [OI_BLUE, "#cbd5e1", OI_VERM, "#cbd5e1"], ["", "", "///", ""]):
        patch.set_facecolor(col)
        patch.set_edgecolor(OI_DARK)
        patch.set_alpha(0.78)
        if h:
            patch.set_hatch(h)
    for med in bp["medians"]:
        med.set_color(OI_DARK)
        med.set_linewidth(1.5)
    ax.set_yscale("log")
    ax.set_xlim(0.46, 4.76)
    ax.set_ylim(1.0, 3200.0)
    ax.tick_params(axis="x", labelsize=6.6)
    ax.tick_params(axis="x", which="minor", bottom=False, top=False)
    ax.set_ylabel("Sky-Position Residual at J2017.5 (mas)")
    ax.set_title("(b) ResolvedPairOrbit Sky Residuals (21 Pairs)", fontsize=7.8, pad=4)
    for xpos, vals in zip(positions, box_data):
        med_val = float(np.median(vals))
        ax.text(
            xpos + 0.19, med_val, f"med.\n{med_val:.2f}", ha="left", va="center", fontsize=6.1,
            linespacing=1.05,
            bbox=dict(boxstyle="round,pad=0.13", fc="white", ec="#94a3b8", lw=0.5, alpha=0.96), zorder=6,
        )

    # (c) RvConstrainedSingleSystems — Clarified J2010.0 label
    ax = axes[1, 0]
    rcs = pd.read_parquet(cache / "RvConstrainedSingleSystems.parquet")
    sub = rcs[["period", "t_periastron", "t0_rv"]].dropna()
    sub = sub[(sub["t0_rv"] > 2.4e6) & (sub["t_periastron"].abs() < 1e6)]
    n_rcs = int(len(sub))
    assert n_rcs == 387
    p_arr = sub["period"].to_numpy()
    d_2017 = np.abs(((sub["t0_rv"].to_numpy() - (sub["t_periastron"].to_numpy() + JD_J2017_5)) / p_arr + 0.5) % 1.0 - 0.5)
    d_2010 = np.abs(((sub["t0_rv"].to_numpy() - (sub["t_periastron"].to_numpy() + JD_J2010_0)) / p_arr + 0.5) % 1.0 - 0.5)
    bins_p = np.linspace(0.0, 0.5, 26)
    c1, _, _ = ax.hist(d_2017, bins=bins_p, color=OI_BLUE, alpha=0.72, edgecolor=OI_DARK, lw=0.45,
                       label=f"J2017.5 periastron (med = {np.median(d_2017):.4f})", zorder=3)
    ax.hist(d_2010, bins=bins_p, histtype="stepfilled", facecolor=OI_VERM, alpha=0.18, edgecolor="none", zorder=4)
    c2, _, _ = ax.hist(d_2010, bins=bins_p, histtype="step", color=OI_VERM, lw=1.45, hatch="///",
                       label=f"J2010.0 periastron, full-JD RV ref. ({np.median(d_2010):.4f})", zorder=5)
    assert int(c1.sum()) == n_rcs and int(c2.sum()) == n_rcs
    ax.set_xlim(0.0, 0.5)
    ax.set_ylim(0, 285)
    ax.set_xlabel(r"Phase Residual $|\Delta\phi|$ (cycles)")
    ax.set_ylabel(f"Solutions ($N = {n_rcs}$)")
    ax.set_title("(c) RvConstrainedSingleSystems Phase Closure", fontsize=7.8, pad=4)
    ax.legend(fontsize=6.6, loc="upper right", frameon=True, facecolor="white", edgecolor="#cbd5e1", framealpha=0.96)

    # (d) VariMicrolensing — Darkened gray series, enlarged inset, computed 2^-32 d bound
    ax = axes[1, 1]
    df_ml = pd.read_parquet(cache / "vari_microlensing_all_1360.parquet").dropna(
        subset=["paczynski0_tmax", "paczynski2_tmax", "paczynski2_t0_parallax"]
    )
    n_ml = int(len(df_ml))
    assert n_ml == 1360
    bound_us = (2.0 ** -32) * 86400e6
    resid_us = ((df_ml["paczynski2_t0_parallax"] - df_ml["paczynski0_tmax"]) - 5197.5).to_numpy() * 86400e6
    assert float(np.max(np.abs(resid_us))) <= bound_us + 1e-9

    xg = np.linspace(1460, 4050, 120)
    ax.plot(xg, xg, "--", color=OI_SLATE, lw=1.1, label="expected if both used doc. origin", zorder=2)
    # Draw blue reference line UNDER the vermilion markers
    ax.plot(xg, xg + 5197.5, "-", color=OI_BLUE, lw=1.15, zorder=2, label="+5,197.5 d (level-0 offset)")
    ax.scatter(
        df_ml["paczynski2_tmax"], df_ml["paczynski2_t0_parallax"], s=7.0, color="#475569",
        alpha=0.58, edgecolors="none", zorder=3, label="vs. paczynski2_tmax (parallax fit)",
    )
    n_ml_str = f"{n_ml:,}".replace(",", "{,}")
    ax.scatter(
        df_ml["paczynski0_tmax"], df_ml["paczynski2_t0_parallax"], s=7.5, color=OI_VERM,
        alpha=0.78, edgecolors="none", zorder=4, label=f"vs. paczynski0_tmax ($N = {n_ml_str}$)",
    )
    ax.set_xlim(1450, 4080)
    ax.set_ylim(500, 12700)
    ax.set_xlabel("paczynski{0,2}_tmax (d; BJD $-$ 2455197.5)")
    ax.set_ylabel("paczynski2_t0_parallax (d)")
    ax.set_title("(d) VariMicrolensing +5,197.5 d Origin Shift", fontsize=7.8, pad=4)
    ax.legend(
        fontsize=6.1, loc="upper left", ncol=1, frameon=True,
        facecolor="white", edgecolor="#cbd5e1", framealpha=0.98,
        borderpad=0.30, labelspacing=0.22, handlelength=1.6, markerscale=1.2,
    )

    # Enlarged zoomed inset positioned in the central corridor with full clearance from both diagonal and scatter
    axins = ax.inset_axes([0.45, 0.38, 0.42, 0.172])
    axins.set_zorder(7)
    axins.set_facecolor("white")
    bins_us = np.linspace(-22.0, 22.0, 23)
    icounts, _, _ = axins.hist(resid_us, bins=bins_us, color=OI_BLUE, alpha=0.82, edgecolor=OI_DARK, lw=0.45)
    assert int(icounts.sum()) == n_ml
    axins.axvline(-bound_us, color=OI_VERM, ls="--", lw=1.0)
    axins.axvline(+bound_us, color=OI_VERM, ls="--", lw=1.0)
    axins.set_xlim(-24.5, 24.5)
    axins.set_xticks([-20, 0, 20])
    axins.tick_params(labelsize=6.7, length=2.2, pad=1.2)
    axins.minorticks_off()
    axins.grid(True, alpha=0.25)
    axins.set_xlabel(
        r"Resid. ($\mu$s; $\pm 2^{-32}\,$d)",
        fontsize=6.7, labelpad=1.2,
    )
    axins.set_ylabel("Rows", fontsize=6.7, labelpad=1.2)
    axins.set_title(
        r"$q - u - 5{,}197.5\,$d",
        fontsize=6.9, pad=2.2,
    )
    for sp in axins.spines.values():
        sp.set_edgecolor("#475569")
        sp.set_linewidth(0.75)

    ax.annotate(
        "", xy=(3580, 8777.5), xytext=(3660, 7480),
        arrowprops=dict(arrowstyle="->", color=OI_DARK, lw=0.9), zorder=6,
    )

    fig.tight_layout(w_pad=1.5, h_pad=1.25)
    save_both(fig, out_dir, "fig3_archive_defects_overview")


# =============================================================================
# FIGURE 4 (Printed Fig 4, Sec 7): DR3-to-DR4 scale shifts + G-mag profile
# =============================================================================
def build_fig4_scales(trackd: Path, cache: Path, out_dir: Path, audit_dir: Path | None = None) -> None:
    pv = json.loads((trackd / "pv_and_dr3_dr4_scale_audit.json").read_text())
    br = json.loads((trackd / "allsky_bright_dr3_dr4_patch.json").read_text())
    b = pd.read_parquet(cache / "dr3_dr4_bright_allsky_clean.parquet")
    t = pd.read_parquet(cache / "dr3_dr4_g13_14_allsky_clean.parquet")
    a = pd.read_parquet(cache / "dr3_dr4_clean_matched.parquet")

    # Assert exact sample sizes & zero pairwise overlap
    sb, st, sa = set(b["source_id"]), set(t["source_id"]), set(a["source_id"])
    assert len(b) == 1282 and len(t) == 745 and len(a) == 3664
    assert len(sb & st) == 0 and len(sb & sa) == 0 and len(st & sa) == 0
    assert float(a["phot_g_mean_mag_dr4"].max()) < 21.0

    all_map = {r["dr4_col"]: r for r in pv["dr3_dr4_scale_audit"]["column_stats"]}
    br_map = {r["column"]: r for r in br["stats_7_13"]}
    aen_npos = int(br_map["astrometric_excess_noise"]["n_pos"])
    aen_ntot = int(br_map["astrometric_excess_noise"]["n"])

    # Compact cohort tags [B] = Bright, [T] = Thumbnail; darkened text colors for gold & purple contrast
    OI_ORANGE_TXT = "#9A5B00"
    OI_PURPLE_TXT = "#8E3A6B"
    show_cols = [
        ("ipd_gof_harmonic_amp [B]", br_map["ipd_gof_harmonic_amplitude"]["pw_med_ratio"], br_map["ipd_gof_harmonic_amplitude"]["pw_iqr"], OI_VERM, OI_VERM, "D"),
        ("ipd_gof_harmonic_amp [T]", all_map["ipd_gof_harmonic_amplitude"]["pw_med_ratio_dr4_over_dr3"], all_map["ipd_gof_harmonic_amplitude"]["pw_iqr_ratio"], OI_VERM, OI_VERM, "D"),
        ("ag [T, pref. AP]", all_map["ag"]["pw_med_ratio_dr4_over_dr3"], all_map["ag"]["pw_iqr_ratio"], OI_ORANGE, OI_ORANGE_TXT, "s"),
        ("astrometric_n_obs_al [T]", all_map["astrometric_n_obs_al"]["pw_med_ratio_dr4_over_dr3"], all_map["astrometric_n_obs_al"]["pw_iqr_ratio"], OI_BLUE, OI_BLUE, "o"),
        ("ebpminrp [T, pref. AP]", all_map["ebpminrp"]["pw_med_ratio_dr4_over_dr3"], all_map["ebpminrp"]["pw_iqr_ratio"], OI_ORANGE, OI_ORANGE_TXT, "s"),
        ("distance_gspphot [T]", all_map["distance_gspphot"]["pw_med_ratio_dr4_over_dr3"], all_map["distance_gspphot"]["pw_iqr_ratio"], OI_ORANGE, OI_ORANGE_TXT, "s"),
        ("phot_g_flux_over_err [T]", all_map["phot_g_mean_flux_over_error"]["pw_med_ratio_dr4_over_dr3"], all_map["phot_g_mean_flux_over_error"]["pw_iqr_ratio"], OI_BLUE, OI_BLUE, "o"),
        ("rv_amplitude_robust [B]", br_map["rv_amplitude_robust"]["pw_med_ratio"], br_map["rv_amplitude_robust"]["pw_iqr"], OI_GREEN, OI_GREEN, "^"),
        ("rv_chisq_pvalue [B]", br_map["rv_chisq_pvalue"]["pw_med_ratio"], br_map["rv_chisq_pvalue"]["pw_iqr"], OI_GREEN, OI_GREEN, "^"),
        ("ruwe [T]", all_map["ruwe"]["pw_med_ratio_dr4_over_dr3"], all_map["ruwe"]["pw_iqr_ratio"], OI_GREEN, OI_GREEN, "^"),
        ("vbroad [B, n=355]", br_map["vbroad"]["pw_med_ratio"], br_map["vbroad"]["pw_iqr"], OI_GREEN, OI_GREEN, "^"),
        ("mass_flame [B]", br_map["mass_flame"]["pw_med_ratio"], br_map["mass_flame"]["pw_iqr"], OI_GREEN, OI_GREEN, "^"),
        ("radius_flame [B]", br_map["radius_flame"]["pw_med_ratio"], br_map["radius_flame"]["pw_iqr"], OI_GREEN, OI_GREEN, "^"),
        ("parallax_error [T]", all_map["parallax_error"]["pw_med_ratio_dr4_over_dr3"], all_map["parallax_error"]["pw_iqr_ratio"], OI_BLUE, OI_BLUE, "o"),
        ("radial_velocity_error [T]", all_map["radial_velocity_error"]["pw_med_ratio_dr4_over_dr3"], all_map["radial_velocity_error"]["pw_iqr_ratio"], OI_BLUE, OI_BLUE, "o"),
        ("pmra_error [T]", all_map["pmra_error"]["pw_med_ratio_dr4_over_dr3"], all_map["pmra_error"]["pw_iqr_ratio"], OI_BLUE, OI_BLUE, "o"),
        ("vbroad_error [B]", br_map["vbroad_error"]["pw_med_ratio"], br_map["vbroad_error"]["pw_iqr"], OI_PURPLE, OI_PURPLE_TXT, "v"),
        (f"astrom_excess_noise [B, n={aen_npos}]", br_map["astrometric_excess_noise"]["pw_med_ratio"], br_map["astrometric_excess_noise"]["pw_iqr"], OI_PURPLE, OI_PURPLE_TXT, "v"),
    ]

    fig = plt.figure(figsize=(7.0, 5.45))
    gs_outer = fig.add_gridspec(1, 2, width_ratios=[1.24, 1.06], wspace=0.44)
    ax1 = fig.add_subplot(gs_outer[0, 0])
    gs_right = gs_outer[0, 1].subgridspec(2, 1, height_ratios=[2.15, 0.90], hspace=0.42)
    gs_b = gs_right[0, 0].subgridspec(2, 1, height_ratios=[1.05, 0.95], hspace=0.12)
    ax2_top = fig.add_subplot(gs_b[0, 0])
    ax2_bot = fig.add_subplot(gs_b[1, 0], sharex=ax2_top)
    ax2_rr = fig.add_subplot(gs_right[1, 0])

    y = np.arange(len(show_cols))[::-1]
    ax1.axvline(1.0, color=OI_DARK, lw=0.85, ls="-", zorder=1)
    ax1.axvline(66.0 / 34.0, color=OI_BLUE, lw=0.85, ls=":", zorder=1)
    ax1.axvline((66.0 / 34.0) ** -1.5, color=OI_BLUE, lw=0.85, ls="-.", zorder=1)
    ax1.text(66.0 / 34.0 * 0.88, 1.75, "1.94×", fontsize=6.2, color=OI_BLUE, rotation=90, va="center", ha="right")
    ax1.text((66.0 / 34.0) ** -1.5 * 0.78, 12.6, "0.37×", fontsize=6.5, color=OI_BLUE, rotation=90, va="center", ha="right")

    for yi, (lbl, rat, iqr, col, txt_col, mk) in zip(y, show_cols):
        ax1.plot([iqr[0], iqr[1]], [yi, yi], color=col, lw=1.6, alpha=0.60, zorder=3)
        ax1.scatter([rat], [yi], color=col, marker=mk, s=26, zorder=4, edgecolor=OI_DARK, lw=0.45)
        if lbl in ("radial_velocity_error [T]", "pmra_error [T]", "vbroad_error [B]", f"astrom_excess_noise [B, n={aen_npos}]"):
            x_txt = min(iqr[0], rat) * 0.78
            ha_txt = "right"
        elif lbl in ("parallax_error [T]",):
            x_txt = max(1.18, max(iqr[1], rat) * 1.25)
            ha_txt = "left"
        else:
            x_txt = max(iqr[1], rat) * 1.20
            ha_txt = "left"
        ax1.text(
            x_txt, yi, f"{rat:.2f}×", va="center", ha=ha_txt, fontsize=6.7, color=txt_col, fontweight="bold",
            path_effects=[pe.withStroke(linewidth=2.2, foreground="white")],
            bbox=dict(boxstyle="round,pad=0.05", fc="white", ec="none", alpha=0.98), zorder=5,
        )
    ax1.set_xscale("log")
    ax1.set_xlim(0.010, 420.0)
    ax1.set_yticks(y)
    ax1.set_yticklabels([c[0] for c in show_cols], fontsize=7.0)
    ax1.tick_params(axis="y", which="minor", left=False, right=False)
    ax1.set_xlabel("Pairwise Median Ratio (DR4 / DR3) & IQR")
    ax1.set_title("(a) Paired Ratios ([B] Bright, [T] Thumb.)", fontsize=7.8, pad=4)

    handles = [
        Line2D([0], [0], marker="D", color=OI_VERM, markeredgecolor=OI_DARK, markeredgewidth=0.4, lw=1.3, ms=3.8, label="IPD GoF fix"),
        Line2D([0], [0], marker="s", color=OI_ORANGE, markeredgecolor=OI_DARK, markeredgewidth=0.4, lw=1.3, ms=3.8, label="Pref. APs/dist."),
        Line2D([0], [0], marker="o", color=OI_BLUE, markeredgecolor=OI_DARK, markeredgewidth=0.4, lw=1.3, ms=3.8, label="66/34-mo scale"),
        Line2D([0], [0], marker="^", color=OI_GREEN, markeredgecolor=OI_DARK, markeredgewidth=0.4, lw=1.3, ms=4.0, label="Scale-stable (~1×)"),
        Line2D([0], [0], marker="v", color=OI_PURPLE, markeredgecolor=OI_DARK, markeredgewidth=0.4, lw=1.3, ms=4.0, label="Bright err. drop"),
    ]
    ax1.legend(handles=handles, loc="lower right", bbox_to_anchor=(0.99, 0.012), fontsize=5.8,
               frameon=True, facecolor="white", edgecolor="#cbd5e1", framealpha=0.98,
               borderpad=0.26, labelspacing=0.20, handlelength=1.1, handletextpad=0.4)

    # Explicit two-sided bin edges; [19.5, 21.0) centered at 20.25 (max G = 20.990)
    bins_spec = [
        (8.5,   b[(b["g4_mag"] >= 7.0) & (b["g4_mag"] < 10.0)], "ipd_ha_3", "ipd_ha_4"),
        (10.75, b[(b["g4_mag"] >= 10.0) & (b["g4_mag"] < 11.5)], "ipd_ha_3", "ipd_ha_4"),
        (12.0,  b[(b["g4_mag"] >= 11.5) & (b["g4_mag"] < 12.5)], "ipd_ha_3", "ipd_ha_4"),
        (12.75, b[(b["g4_mag"] >= 12.5) & (b["g4_mag"] < 13.0)], "ipd_ha_3", "ipd_ha_4"),
        (13.5,  t[(t["g4_mag"] >= 13.0) & (t["g4_mag"] < 14.0)], "ipd_ha_3", "ipd_ha_4"),
        (15.0,  a[(a["phot_g_mean_mag_dr4"] >= 14.0) & (a["phot_g_mean_mag_dr4"] < 16.0)], "ipd_gof_harmonic_amplitude_dr3", "ipd_gof_harmonic_amplitude_dr4"),
        (17.0,  a[(a["phot_g_mean_mag_dr4"] >= 16.0) & (a["phot_g_mean_mag_dr4"] < 18.0)], "ipd_gof_harmonic_amplitude_dr3", "ipd_gof_harmonic_amplitude_dr4"),
        (18.75, a[(a["phot_g_mean_mag_dr4"] >= 18.0) & (a["phot_g_mean_mag_dr4"] < 19.5)], "ipd_gof_harmonic_amplitude_dr3", "ipd_gof_harmonic_amplitude_dr4"),
        (20.25, a[(a["phot_g_mean_mag_dr4"] >= 19.5) & (a["phot_g_mean_mag_dr4"] < 21.0)], "ipd_gof_harmonic_amplitude_dr3", "ipd_gof_harmonic_amplitude_dr4"),
    ]
    assert sum(len(s[1]) for s in bins_spec) == 5581

    gx, p4s, lo4s, hi4s, p3s, lo3s, hi3s, rats, q25s, q75s = [], [], [], [], [], [], [], [], [], []
    for xc, sub, c3, c4 in bins_spec:
        gx.append(xc)
        p4, l4, h4 = wilson_ci(int((sub[c4] > 0.15).sum()), len(sub))
        p3, l3, h3 = wilson_ci(int((sub[c3] > 0.15).sum()), len(sub))
        r = (sub[c4] / sub[c3]).replace([np.inf, -np.inf], np.nan).dropna()
        p4s.append(p4); lo4s.append(p4 - l4); hi4s.append(h4 - p4)
        p3s.append(p3); lo3s.append(p3 - l3); hi3s.append(h3 - p3)
        rats.append(float(r.median())); q25s.append(float(r.quantile(0.25))); q75s.append(float(r.quantile(0.75)))

    # Break connecting line cleanly across the G = 14.0 24-window -> Thumbnail sampling seam
    ax2_top.axvline(13.0, color=OI_DARK, ls="-.", lw=0.95)
    ax2_top.axvline(14.0, color=OI_SLATE, ls=":", lw=0.95)
    ax2_top.errorbar(gx[:5], p4s[:5], yerr=[lo4s[:5], hi4s[:5]], fmt="-s", color=OI_BLUE, ms=3.6, lw=1.3, capsize=2.0, label="DR4 > 0.15")
    ax2_top.errorbar(gx[5:], p4s[5:], yerr=[lo4s[5:], hi4s[5:]], fmt="-s", color=OI_BLUE, ms=3.6, lw=1.3, capsize=2.0)
    ax2_top.errorbar(gx[:5], p3s[:5], yerr=[lo3s[:5], hi3s[:5]], fmt=":^", color=OI_SLATE, ms=3.2, lw=1.0, capsize=1.5, label="DR3 > 0.15")
    ax2_top.errorbar(gx[5:], p3s[5:], yerr=[lo3s[5:], hi3s[5:]], fmt=":^", color=OI_SLATE, ms=3.2, lw=1.0, capsize=1.5)
    ax2_top.text(12.75, 73.0, "13", fontsize=6.5, color=OI_DARK, ha="right", va="top")
    ax2_top.text(14.22, 73.0, "14", fontsize=6.5, color=OI_SLATE, ha="left", va="top")
    ax2_top.text(14.3, 6.5, "Thumbnail (G≥14)", fontsize=6.2, color=OI_SLATE, ha="left", va="bottom")
    ax2_top.text(
        14.35, 31.0, f"[12.5,13): {p4s[3]:.1f}%\n[13,14): {p4s[4]:.1f}%",
        fontsize=6.5, color=OI_DARK,
        bbox=dict(boxstyle="round,pad=0.20", fc="white", ec="#94a3b8", lw=0.65),
    )
    ax2_top.set_ylim(-4, 77)
    ax2_top.set_ylabel("IPD > 0.15 (%)")
    ax2_top.set_title("(b) $G$-Mag Profile (IPD Harmonic)", fontsize=7.8, pad=4)
    ax2_top.legend(loc="upper right", fontsize=6.1, frameon=True, facecolor="white", edgecolor="#cbd5e1", framealpha=0.96,
                   borderpad=0.25, labelspacing=0.20, handlelength=1.4)
    plt.setp(ax2_top.get_xticklabels(), visible=False)

    ax2_bot.axvline(13.0, color=OI_DARK, ls="-.", lw=0.95)
    ax2_bot.axvline(14.0, color=OI_SLATE, ls=":", lw=0.95)
    ax2_bot.axhline(1.0, color=OI_SLATE, ls="--", lw=0.8)
    ax2_bot.fill_between(gx[:5], q25s[:5], q75s[:5], color=OI_VERM, alpha=0.18, label="IQR (25–75%)")
    ax2_bot.fill_between(gx[5:], q25s[5:], q75s[5:], color=OI_VERM, alpha=0.18)
    ax2_bot.plot(gx[:5], rats[:5], "-o", color=OI_VERM, ms=3.6, lw=1.35, label="Median ratio")
    ax2_bot.plot(gx[5:], rats[5:], "-o", color=OI_VERM, ms=3.6, lw=1.35)
    ax2_bot.text(12.75, 21.8, "13", fontsize=6.4, color=OI_DARK, ha="right", va="top")
    ax2_bot.text(14.22, 12.6, "14", fontsize=6.4, color=OI_SLATE, ha="left", va="center")
    ax2_bot.set_xlim(7.8, 21.1)
    ax2_bot.set_ylim(0, 23.0)
    ax2_bot.set_xlabel(r"Gaia DR4 $G$ Magnitude (mag)")
    ax2_bot.set_ylabel("DR4 / DR3 Ratio")
    ax2_bot.legend(loc="upper right", fontsize=6.1, frameon=True, facecolor="white", edgecolor="#cbd5e1", framealpha=0.96,
                   borderpad=0.25, labelspacing=0.20, handlelength=1.4)

    # Panel (c): Disjoint |G - 13.0| distance-band Risk Ratios (computed directly from b & t and asserted against pass5_receipts.json)
    read_dir = audit_dir if audit_dir is not None else out_dir
    p5 = json.loads((read_dir / "pass5_receipts.json").read_text())
    rr_specs = [(0.0, 0.10, "0–0.10"), (0.10, 0.25, "0.10–0.25"), (0.25, 0.50, "0.25–0.50")]
    y_rr = np.arange(len(rr_specs))
    ax2_rr.axvline(1.0, color=OI_SLATE, ls="--", lw=0.9, zorder=1)
    for yi, (lo, hi, lbl), ref_row in zip(y_rr, rr_specs, p5["g13_disjoint_risk_ratios"]):
        d_b = 13.0 - b["g4_mag"]
        d_t = t["g4_mag"] - 13.0
        sb_d = b[(d_b >= lo) & (d_b < hi)]
        st_d = t[(d_t >= lo) & (d_t < hi)]
        kb, nb = int((sb_d["ipd_ha_4"] > 0.15).sum()), len(sb_d)
        kt, nt = int((st_d["ipd_ha_4"] > 0.15).sum()), len(st_d)
        pb, pt = kb / nb, kt / nt
        rr = pb / pt
        se_ln = math.sqrt((1.0 - pb) / kb + (1.0 - pt) / kt)
        ci_lo = math.exp(math.log(rr) - 1.95996398454 * se_ln)
        ci_hi = math.exp(math.log(rr) + 1.95996398454 * se_ln)
        assert abs(rr - ref_row["rr"]) < 1e-9
        ax2_rr.errorbar(
            [rr], [yi], xerr=[[rr - ci_lo], [ci_hi - rr]],
            fmt="D", color=OI_BLUE, markeredgecolor=OI_DARK, markeredgewidth=0.55,
            ms=4.5, ecolor=OI_BLUE, elinewidth=1.3, capsize=2.8, zorder=4,
        )
        ax2_rr.text(
            ci_hi * 1.10, yi, f"{rr:.2f}× [{ci_lo:.2f}, {ci_hi:.2f}]",
            va="center", ha="left", fontsize=6.2, color=OI_DARK,
        )
    ax2_rr.set_xscale("log")
    ax2_rr.set_xlim(0.58, 68.0)
    ax2_rr.set_xticks([1, 2, 5, 10, 20])
    ax2_rr.set_xticklabels(["1×", "2×", "5×", "10×", "20×"])
    ax2_rr.set_ylim(-0.55, 2.55)
    ax2_rr.set_yticks(y_rr)
    ax2_rr.set_yticklabels([s[2] for s in rr_specs], fontsize=6.5)
    ax2_rr.tick_params(axis="y", which="minor", left=False, right=False)
    ax2_rr.tick_params(axis="y", which="major", right=False)
    ax2_rr.set_xlabel(r"Bright / Faint Risk Ratio (DR4 $>0.15$; 95% CI)")
    ax2_rr.set_ylabel(r"$|G-13|$ (mag)", fontsize=7.2, labelpad=2)
    ax2_rr.set_title("(c) Disjoint Bands Around $G = 13.0$", fontsize=7.6, pad=3)

    fig.subplots_adjust(left=0.295, right=0.985, top=0.935, bottom=0.095)
    save_both(fig, out_dir, "fig4_dr3_dr4_scale_shifts")


# =============================================================================
# FIGURE 5 (Printed Fig 5, Sec 7.2): Ecliptic-latitude |beta| + HGCA control
# =============================================================================
def build_fig5_ecliptic_and_hgca(cache: Path, hgca_path: Path, out_dir: Path) -> None:
    b = pd.read_parquet(cache / "dr3_dr4_bright_allsky_clean.parquet").copy()
    t = pd.read_parquet(cache / "dr3_dr4_g13_14_allsky_clean.parquet").copy()
    a = pd.read_parquet(cache / "dr3_dr4_clean_matched.parquet")
    hg = pd.read_parquet(hgca_path)

    b["abs_beta"] = np.abs(ra_dec_to_ecl_lat_deg(b["ra_4"].to_numpy(), b["dec_4"].to_numpy()))
    t["abs_beta"] = np.abs(ra_dec_to_ecl_lat_deg(t["ra_4"].to_numpy(), t["dec_4"].to_numpy()))

    sids_excl = set(b["source_id"]).union(set(t["source_id"])).union(set(a["source_id"]))
    hsub = hg[
        (hg["ruwe_dr4"] < 1.2)
        & (hg["gmag_dr4"] >= 7.0)
        & (hg["gmag_dr4"] < 13.0)
        & (~hg["dr4_source_id"].isin(sids_excl))
    ].dropna(subset=["ipd_gof_harmonic_amplitude", "ra_dr4", "dec_dr4"]).copy()
    hsub["abs_beta"] = np.abs(ra_dec_to_ecl_lat_deg(hsub["ra_dr4"].to_numpy(), hsub["dec_dr4"].to_numpy()))
    assert len(hsub) == 66689

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.0, 3.35))

    # Panel (a): Ecliptic-latitude bins bounded at |beta|=45 deg (pooled cap [60, 90])
    beta_edges = [0.0, 15.0, 30.0, 45.0, 60.0, 90.001]
    beta_centers = [7.5, 22.5, 37.5, 52.5, 75.0]

    def binned_beta(df: pd.DataFrame, col: str) -> tuple[list[float], list[float], list[float]]:
        ys, lo, hi = [], [], []
        n_sum = 0
        for b0, b1 in zip(beta_edges[:-1], beta_edges[1:]):
            s = df[(df["abs_beta"] >= b0) & (df["abs_beta"] < b1)]
            n_sum += len(s)
            p, l, h = wilson_ci(int((s[col] > 0.15).sum()), len(s))
            ys.append(p); lo.append(p - l); hi.append(h - p)
        assert n_sum == len(df)
        return ys, lo, hi

    yb, lob, hib = binned_beta(b, "ipd_ha_4")
    yh, loh, hih = binned_beta(hsub, "ipd_gof_harmonic_amplitude")
    yt, lot, hit = binned_beta(t, "ipd_ha_4")

    b_lo_p = 100.0 * (b.loc[b["abs_beta"] < 45, "ipd_ha_4"] > 0.15).mean()
    b_hi_p = 100.0 * (b.loc[b["abs_beta"] >= 45, "ipd_ha_4"] > 0.15).mean()
    h_lo_p = 100.0 * (hsub.loc[hsub["abs_beta"] < 45, "ipd_gof_harmonic_amplitude"] > 0.15).mean()
    h_hi_p = 100.0 * (hsub.loc[hsub["abs_beta"] >= 45, "ipd_gof_harmonic_amplitude"] > 0.15).mean()

    ax1.axvline(45.0, color=OI_DARK, ls="-.", lw=0.95, zorder=2)
    ax1.errorbar(beta_centers, yb, yerr=[lob, hib], fmt="-o", color=OI_BLUE, ms=4.0, lw=1.35, capsize=2.0,
                 label=f"24-window Bright, G∈[7,13) (N={len(b):,})", zorder=4)
    ax1.errorbar(beta_centers, yh, yerr=[loh, hih], fmt="--s", color=OI_VERM, ms=3.8, lw=1.25, capsize=1.8,
                 label=f"HGCA DR4-RUWE (N={len(hsub):,})", zorder=3)
    ax1.errorbar(beta_centers, yt, yerr=[lot, hit], fmt=":^", color=OI_GREEN, ms=3.8, lw=1.15, capsize=1.8,
                 label=f"24-window Trans., G∈[13,14) (N={len(t):,})", zorder=3)

    ax1.text(
        46.5, 43.0,
        f"|β|=45° reporting split\n(bins: 95% Wilson CIs)\nBright: {b_lo_p:.1f}%→{b_hi_p:.1f}% ({b_lo_p/b_hi_p:.2f}×)\nHGCA: {h_lo_p:.1f}%→{h_hi_p:.1f}% ({h_lo_p/h_hi_p:.2f}×)",
        fontsize=6.1, color=OI_DARK,
        bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#94a3b8", lw=0.65),
    )
    ax1.set_xlim(0, 90)
    ax1.set_xticks([0, 15, 30, 45, 60, 75, 90])
    ax1.set_ylim(-3, 102)
    ax1.set_xlabel("Absolute Ecliptic Latitude |β| (deg)")
    ax1.set_ylabel("IPD > 0.15 (%)")
    ax1.set_title("(a) Ecliptic-Latitude Dependence (|β| = 45°)", fontsize=7.8, pad=4)
    ax1.legend(loc="upper right", fontsize=6.2, frameon=True, facecolor="white", edgecolor="#cbd5e1", framealpha=0.97)

    # Panel (b): 4 DISTINCT horizontal offsets per G bin (ZERO error-bar overlap!), ylim(0, 104)!
    g_bins = [(7.0, 9.0, "[7,9)"), (9.0, 10.0, "[9,10)"), (10.0, 11.0, "[10,11)"), (11.0, 12.0, "[11,12)"), (12.0, 13.0, "[12,13)")]
    b_lo = b[b["abs_beta"] < 45]; b_hi = b[b["abs_beta"] >= 45]
    h_lo = hsub[hsub["abs_beta"] < 45]; h_hi = hsub[hsub["abs_beta"] >= 45]

    def g_profile(df: pd.DataFrame, gcol: str, icol: str):
        ys, lo, hi, ns = [], [], [], []
        for g0, g1, _ in g_bins:
            s = df[(df[gcol] >= g0) & (df[gcol] < g1)]
            p, l, h = wilson_ci(int((s[icol] > 0.15).sum()), len(s))
            ys.append(p); lo.append(p - l); hi.append(h - p); ns.append(len(s))
        assert sum(ns) == len(df)
        return np.array(ys), np.array(lo), np.array(hi), ns

    y_bl, lo_bl, hi_bl, n_bl = g_profile(b_lo, "g4_mag", "ipd_ha_4")
    y_hl, lo_hl, hi_hl, n_hl = g_profile(h_lo, "gmag_dr4", "ipd_gof_harmonic_amplitude")
    y_bh, lo_bh, hi_bh, n_bh = g_profile(b_hi, "g4_mag", "ipd_ha_4")
    y_hh, lo_hh, hi_hh, n_hh = g_profile(h_hi, "gmag_dr4", "ipd_gof_harmonic_amplitude")
    max_low_pp = float(np.max(np.abs(y_bl - y_hl)))
    w_bl = np.asarray(n_bl, dtype=float) / float(sum(n_bl))
    p_bl_frac = y_bl / 100.0
    p_hl_frac = y_hl / 100.0
    n_bl_arr = np.asarray(n_bl, dtype=float)
    n_hl_arr = np.asarray(n_hl, dtype=float)
    std_diff_pp = float(np.sum(w_bl * (y_hl - y_bl)))
    var_diff = float(
        np.sum((w_bl ** 2) * (p_hl_frac * (1.0 - p_hl_frac) / n_hl_arr + p_bl_frac * (1.0 - p_bl_frac) / n_bl_arr))
    )
    std_se_pp = 100.0 * math.sqrt(var_diff)
    print(
        f"Fig 5b max low-|beta| diff = {max_low_pp:.2f} pp; std diff = {std_diff_pp:+.3f} ± {std_se_pp:.3f} pp "
        f"(counts B_lo={n_bl}, H_lo={n_hl}, B_hi={n_bh}, H_hi={n_hh})"
    )

    idx = np.arange(len(g_bins), dtype=float)
    ax2.errorbar(idx - 0.18, y_bl, yerr=[lo_bl, hi_bl], fmt="-o", color=OI_BLUE, ms=4.0, lw=1.35, capsize=2.0,
                 label="24-window Bright (|β|<45°)", zorder=4)
    ax2.errorbar(idx - 0.06, y_hl, yerr=[lo_hl, hi_hl], fmt="--s", color=OI_VERM, ms=3.8, lw=1.25, capsize=2.0,
                 label="HGCA DR4-RUWE (|β|<45°)", zorder=4)
    ax2.errorbar(idx + 0.06, y_bh, yerr=[lo_bh, hi_bh], fmt="-^", color=OI_SKY, ms=3.8, lw=1.15, capsize=1.8,
                 label="24-window Bright (|β|≥45°)", zorder=3)
    ax2.errorbar(idx + 0.18, y_hh, yerr=[lo_hh, hi_hh], fmt="--v", color=OI_PURPLE, ms=3.8, lw=1.15, capsize=1.8,
                 label="HGCA DR4-RUWE (|β|≥45°)", zorder=3)

    ax2.set_xlim(-0.48, len(g_bins) - 0.52)
    ax2.set_xticks(idx)
    ax2.set_xticklabels([g[2] for g in g_bins], fontsize=7.0)
    ax2.tick_params(axis="x", which="minor", bottom=False, top=False)
    ax2.set_ylim(-3, 108)
    ax2.set_xlabel(r"Gaia DR4 $G$-Magnitude Bin (mag)")
    ax2.set_ylabel("IPD > 0.15 (%)")
    ax2.set_title(rf"(b) Bright and HGCA by $G$ Bin ($N_{{\mathrm{{HGCA}}}}$ = {len(hsub):,})", fontsize=7.8, pad=4)
    ax2.legend(loc="upper left", ncol=1, fontsize=6.4, frameon=True, facecolor="white", edgecolor="#cbd5e1", framealpha=0.97)
    ax2.text(
        0.975, 0.365,
        f"Low |β| (<45°):\n|Δ| ≤ {max_low_pp:.1f} pp (5 bins)\nHGCA−Bright (std.):\n{std_diff_pp:+.1f} ± {std_se_pp:.1f} pp (±1 SE)",
        transform=ax2.transAxes, ha="right", va="center", fontsize=6.0, color=OI_DARK,
        bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#94a3b8", lw=0.6),
    )

    fig.tight_layout(w_pad=1.6)
    save_both(fig, out_dir, "fig5_g13_ecliptic_and_hgca")


def main() -> None:
    parser = argparse.ArgumentParser(description="Build all 5 ApJS vector PDF figures for the Gaia DR4 metadata audit.")
    parser.add_argument(
        "--root",
        type=Path,
        default=Path(__file__).resolve().parents[3],
        help="Workspace repository root containing code/ and outputs/ (default: auto-detected from script location).",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=None,
        help="Output directory for generated PDF figures and preview PNGs (default: <root>/outputs/publication/arxiv_gaia_dr4_audit).",
    )
    args = parser.parse_args()
    root = args.root.resolve()
    audit_dir = root / "outputs/publication/arxiv_gaia_dr4_audit"
    out_dir = args.out_dir.resolve() if args.out_dir is not None else audit_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    trackd = root / "code/wave6/trackD"
    cache = trackd / "cache"
    evid = root / "outputs/data_release/esa_bug_evidence"
    hgca_path = root / "code/wave8/track8A/cache/hgca_dr4_master.parquet"

    build_fig1_tperi(evid, out_dir)
    build_fig2_bh1_and_phase_cdf(evid, out_dir, audit_dir=audit_dir)
    build_fig3_defects(trackd, cache, out_dir)
    build_fig4_scales(trackd, cache, out_dir, audit_dir=audit_dir)
    build_fig5_ecliptic_and_hgca(cache, hgca_path, out_dir)
    print("ALL 5 ApJS VECTOR PDF FIGURES GENERATED!")


if __name__ == "__main__":
    main()
