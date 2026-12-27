#!/usr/bin/env python3
"""Build all 5 publication-grade vector PDF figures for the TIC 34040424 v3 OJAp paper.

Reads exclusively from the verified Wave 10A & Wave 14 receipts, NPZ caches, FITS
cutouts, and CSV/parquet inputs without modifying any fitted parameters. Uses
Okabe-Ito colorblind-safe palettes, pure-white 4-sided boxed axes with inward ticks,
exact aastex631 print widths, and strict compliance with all dual-verifier audits
(Codex-Verify-1, Codex-Verify-2, AGY-Verify-2).
"""
from __future__ import annotations

import json
import os
import sys
import warnings
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["VECLIB_MAXIMUM_THREADS"] = "1"

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from astropy.io import fits
from astropy.wcs import WCS

warnings.filterwarnings("ignore")

REPO = Path(__file__).resolve().parents[3]
SURV = REPO / "code/wave10/tess_precessing_triples_survey"
PKG = SURV / "tic34040424_package"
LC_PATH = SURV / "tess_lcs/tic_34040424_spoc2min_homogeneous.parquet"
K2A0_PATH = REPO / "code/agy_gamma/staging/pv/NssOrbitalAlternativeValidationCriteriaK2A0__NssOrbitalAlternativeValidationCriteriaK2A0.parquet"

W14_SPEC = REPO / "outputs/wave14/tic34040424_harps_nirps"
W14_PD = REPO / "outputs/wave14/tic34040424_joint_photodyn"
W14_CM1 = REPO / "outputs/wave14/codex_tic34040424_math"
W14_IMG = REPO / "outputs/wave14/tic34040424_euclid"
CODE_PD = REPO / "code/wave14/tic34040424_joint_photodyn"

OUT_DIR = Path(__file__).resolve().parent

sys.path.insert(0, str(SURV))
sys.path.insert(0, str(CODE_PD))
import s6c_tic34040424_photodyn_fit as s6c_mod
import photodyn_19yr_engine as eng

# Okabe-Ito colorblind-safe palette
OI_BLUE = "#0072B2"
OI_GREEN = "#009E73"
OI_VERM = "#D55E00"
OI_PURPLE = "#CC79A7"
OI_ORANGE = "#E69F00"
OI_SKY = "#56B4E9"
OI_DARK = "#111827"
OI_SLATE = "#64748b"

COLS5 = {
    2: OI_BLUE,
    29: OI_GREEN,
    69: OI_VERM,
    96: OI_PURPLE,
    107: OI_ORANGE,
}

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Helvetica", "Arial"],
    "mathtext.fontset": "dejavusans",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "font.size": 7.6,
    "axes.titlesize": 7.8,
    "axes.titleweight": "normal",
    "axes.titlepad": 5.0,
    "axes.labelsize": 7.5,
    "axes.linewidth": 0.75,
    "xtick.labelsize": 6.8,
    "ytick.labelsize": 6.8,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.top": True,
    "ytick.right": True,
    "xtick.minor.visible": True,
    "ytick.minor.visible": True,
    "legend.fontsize": 5.8,
    "axes.spines.top": True,
    "axes.spines.right": True,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "axes.grid": True,
    "grid.color": "#e2e8f0",
    "grid.linewidth": 0.45,
    "grid.alpha": 0.75,
})


def _bin_curve(dt_h: np.ndarray, fl_ppt: np.ndarray, lo: float, hi: float, nbins: int):
    edges = np.linspace(lo, hi, nbins + 1)
    bx, by = [], []
    for j in range(nbins):
        m = (dt_h >= edges[j]) & (dt_h < edges[j + 1])
        if np.sum(m) >= 2:
            bx.append(0.5 * (edges[j] + edges[j + 1]))
            by.append(float(np.median(fl_ppt[m])))
        else:
            bx.append(np.nan)
            by.append(np.nan)
    return np.array(bx), np.array(by)


def _break_gaps(x: np.ndarray, y: np.ndarray, max_dx: float = 0.35):
    order = np.argsort(x)
    xo, yo = x[order].copy(), y[order].copy()
    gaps = np.where(np.diff(xo) > max_dx)[0]
    for gi in gaps[::-1]:
        xo = np.insert(xo, gi + 1, np.nan)
        yo = np.insert(yo, gi + 1, np.nan)
    return xo, yo


def _save_pdf_and_png(fig: plt.Figure, stem: str):
    pdf_path = OUT_DIR / f"{stem}.pdf"
    png_path = OUT_DIR / f"_preview_{stem}.png"
    fig.savefig(pdf_path, bbox_inches="tight", pad_inches=0.05)
    fig.savefig(png_path, dpi=220, bbox_inches="tight", pad_inches=0.05)
    plt.close(fig)
    print(f"Saved {pdf_path.name} ({pdf_path.stat().st_size / 1024:.1f} KiB)")


def build_fig1(s6b: dict, ld_npz, df_lc: pd.DataFrame):
    """Figure 1 (7.1 x 5.20 in): TESS primaries, secondaries, TPF localization & S69 stamp."""
    fig, axes = plt.subplots(2, 2, figsize=(7.1, 5.20))
    fig.subplots_adjust(left=0.082, right=0.985, bottom=0.082, top=0.948, wspace=0.26, hspace=0.38)

    # --- Panel (a): 5 homogeneous 2-min SPOC primary transits + LD fits ---
    ax = axes[0, 0]
    secs = s6b["ld_primary_fits"]["pdc_free_ld"]["sectors"]
    for s in secs:
        sec = s["sector"]
        dt = ld_npz[f"s{sec}_dt"]
        fl = ld_npz[f"s{sec}_fl"]
        md = ld_npz[f"s{sec}_mod"]
        c = COLS5[sec]
        if sec == 96:
            ax.plot(dt, fl, ".", ms=1.35, alpha=0.38, color=c, rasterized=True)
            dt_o, md_o = _break_gaps(dt, md, max_dx=0.35)
            ax.plot(dt_o, md_o, ":", lw=1.45, color=c,
                    label=f"S96 (2025.7, gap): $b/R_1$={s['b_over_R1']:.2f}")
        elif sec == 107:
            bx, by = _bin_curve(dt, fl, -5.8, 5.8, 70)
            ax.plot(bx, by, "-", lw=1.45, color=c, alpha=0.95,
                    label=f"S107 (2026.7, gap): $b/R_1$={s['b_over_R1']:.2f}")
            order = np.argsort(dt)
            ax.plot(dt[order], md[order], "--", lw=0.85, color=c, alpha=0.75)
        else:
            bx, by = _bin_curve(dt, fl, -5.8, 5.8, 70)
            ax.plot(bx, by, "-", lw=1.45, color=c, alpha=0.95,
                    label=f"S{sec} ({s['year']:.1f}): $b/R_1$={s['b_over_R1']:.2f}")
            order = np.argsort(dt)
            ax.plot(dt[order], md[order], "--", lw=0.75, color=c, alpha=0.60)

    ax.annotate("S96 gap (5.2 h)", xy=(-2.20, -68), xytext=(-5.55, -83),
                fontsize=5.35, color=OI_PURPLE,
                arrowprops=dict(arrowstyle="->", color=OI_PURPLE, lw=0.75),
                bbox=dict(boxstyle="round,pad=0.14", fc="white", ec=OI_PURPLE, lw=0.5, alpha=0.92))
    ax.annotate("S107 egress\ngap (1.4 h)", xy=(1.00, -89.5), xytext=(2.85, -92),
                fontsize=5.35, color="#b45309",
                arrowprops=dict(arrowstyle="->", color=OI_ORANGE, lw=0.8),
                bbox=dict(boxstyle="round,pad=0.14", fc="white", ec=OI_ORANGE, lw=0.5, alpha=0.92))

    ax.axhline(-40.0, color=OI_SLATE, lw=0.65, ls=":")
    ax.text(5.60, -36.5, "40 ppt level", fontsize=5.8, color=OI_SLATE, ha="right")
    ax.axhline(0.0, color="#94a3b8", lw=0.6, ls="--")
    ax.set_xlim(-5.8, 5.8)
    ax.set_ylim(-152, 11)
    ax.set_xlabel("Time from Primary Mid-Transit (h)")
    ax.set_ylabel("Relative PDCSAP Flux (ppt)")
    ax.set_title("(a) Primary Transits and LD Fits ($\\chi^2_\\nu = 0.98$)")
    h_leg, l_leg = ax.get_legend_handles_labels()
    h_leg.append(Line2D([0], [0], color=OI_SLATE, lw=0.9, ls="--"))
    l_leg.append("Dashed: LD model")
    ax.legend(h_leg, l_leg, loc="lower center", ncol=2, fontsize=5.35, framealpha=0.95,
              columnspacing=0.65, handlelength=1.25, handletextpad=0.35, borderpad=0.28, labelspacing=0.20)

    # --- Panel (b): 5 periastron secondary occultations ---
    ax = axes[0, 1]
    sec_info = s6b["secondary_occultations"]
    for s in sec_info["sectors"]:
        sec = s["sector"]
        tm = s["t_mid"]
        g = df_lc[(df_lc["sector"] == sec) & (df_lc["quality"] == 0) & np.isfinite(df_lc["btjd"]) & np.isfinite(df_lc["pdc_norm"])].sort_values("btjd")
        t, y = g["btjd"].to_numpy(), g["pdc_norm"].to_numpy()
        mw = np.abs(t - tm) <= 0.25
        m_oot = (np.abs(t - tm) >= 0.14) & (np.abs(t - tm) <= 0.45)
        base = np.polyval(np.polyfit(t[m_oot] - tm, y[m_oot], 1), t[mw] - tm)
        bx, by = _bin_curve((t[mw] - tm) * 24.0, (y[mw] / base - 1.0) * 1000.0, -4.1, 4.1, 42)
        ax.plot(bx, by, "-", lw=1.3, color=COLS5[sec],
                label=f"S{sec} ({s['year']:.1f}): {s['depth_ppt']:.2f} $\\pm$ {s['depth_err_ppt']:.2f} ppt")
    ax.axhline(0.0, color="#94a3b8", lw=0.6, ls="--")
    ax.axhline(-sec_info["weighted_mean_depth_ppt"], color=OI_DARK, lw=0.85, ls=":")
    ax.text(-3.92, 1.65, f"Mean = {sec_info['weighted_mean_depth_ppt']:.3f} $\\pm$ {sec_info['weighted_mean_err_ppt']:.3f} ppt ($\\chi^2$ = {sec_info['const_chi2_4dof']:.2f} / 4 dof)",
            fontsize=5.9, color=OI_DARK)
    ax.set_xlim(-4.1, 4.1)
    ax.set_ylim(-12.2, 2.8)
    ax.set_xlabel("Time from Secondary Mid-Occultation (h)")
    ax.set_ylabel("Relative PDCSAP Flux (ppt)")
    ax.set_title("(b) Periastron Secondary Occultations (Constant 7.05 ppt Depth)")
    ax.legend(loc="lower center", fontsize=5.25, framealpha=0.95, ncol=2,
              columnspacing=0.55, handlelength=1.05, handletextpad=0.35, borderpad=0.26, labelspacing=0.20)

    # --- Panel (c): Bryson-style TPF difference-image localization ---
    ax = axes[1, 0]
    tpf = s6b["tpf_difference_image_localization"]
    ax.axhline(0, color="#94a3b8", lw=0.65, ls="--")
    ax.axvline(0, color="#94a3b8", lw=0.65, ls="--")
    ax.add_patch(patches.Circle((0, 0), 13.34, fill=False, edgecolor=OI_VERM, lw=1.0, ls=":"))
    st13 = [st for st in tpf["sec69_sec"]["stamp_stars"] if abs(st["sep_as"] - 13.34) < 0.5][0]
    ax.plot(st13["dra_as"], st13["ddec_as"], marker="^", ms=6.2, color=OI_VERM, mec=OI_DARK, mew=0.6, zorder=10)
    ax.annotate("13.34\" ($G$=21.01)\n$\\Delta\\chi^2 > 146$ (SEC)",
                xy=(st13["dra_as"], st13["ddec_as"]), xytext=(-16.8, 1.8),
                fontsize=5.3, color="#9a3412",
                bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="none", alpha=0.88),
                arrowprops=dict(arrowstyle="->", color=OI_VERM, lw=0.8))

    for sec, mk in [(2, "o"), (69, "s"), (107, "D")]:
        ep = tpf[f"sec{sec}_pri"]["empirical_shifted_template_diff_minus_oot"]
        es = tpf[f"sec{sec}_sec"]["empirical_shifted_template_diff_minus_oot"]
        c = COLS5[sec]
        ax.errorbar(ep["dra_as"], ep["ddec_as"],
                    xerr=ep["adopted_internal_1sig_ra_dec"][0], yerr=ep["adopted_internal_1sig_ra_dec"][1],
                    fmt=mk, ms=4.5, color=c, mec=OI_DARK, mew=0.5, capsize=1.8, elinewidth=0.9, zorder=11)
        ax.errorbar(es["dra_as"], es["ddec_as"],
                    xerr=es["adopted_internal_1sig_ra_dec"][0], yerr=es["adopted_internal_1sig_ra_dec"][1],
                    fmt=mk, ms=4.5, mfc="white", mec=c, mew=1.2, ecolor=c, capsize=1.8, elinewidth=0.9, zorder=9)
    ax.plot(0, 0, marker="*", ms=8.5, color="#facc15", mec=OI_DARK, mew=0.5, zorder=12)

    leg_c = [
        Line2D([0], [0], marker="*", ms=7.2, color="none", mfc="#facc15", mec=OI_DARK, mew=0.5, label="TIC 34040424 (OOT)"),
        Line2D([0], [0], marker="o", ms=4.2, color="none", mfc=OI_BLUE, mec=OI_DARK, mew=0.5, label="S2 (CCD 2)"),
        Line2D([0], [0], marker="s", ms=4.2, color="none", mfc=OI_VERM, mec=OI_DARK, mew=0.5, label="S69 (CCD 2)"),
        Line2D([0], [0], marker="D", ms=4.2, color="none", mfc=OI_ORANGE, mec=OI_DARK, mew=0.5, label="S107 (CCD 4)"),
        Line2D([0], [0], marker="o", ms=4.2, color="none", mfc="white", mec=OI_DARK, mew=1.0, label="Filled: PRI | Open: SEC"),
    ]
    ax.legend(handles=leg_c, loc="upper right", fontsize=5.2, framealpha=0.95,
              handlelength=1.0, handletextpad=0.35, borderpad=0.25, labelspacing=0.18)

    ax.text(0.03, 0.025,
            "SEC offset PA: 132$^\\circ$ (CCD 2) $\\rightarrow$ 242$^\\circ$ (CCD 4)\n($\\approx$110$^\\circ$ PA shift; $\\approx$139$^\\circ$ CCD axis rot.)",
            transform=ax.transAxes, va="bottom", ha="left", fontsize=4.9,
            bbox=dict(boxstyle="round,pad=0.18", fc="#f8fafc", ec="#94a3b8", lw=0.55, alpha=0.95))
    ax.set_xlim(-18.6, 22.0)
    ax.set_ylim(-17.8, 17.6)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("Differential $\\Delta\\alpha^*$ [arcsec]")
    ax.set_ylabel("Differential $\\Delta\\delta$ [arcsec]")
    ax.set_title("(c) TPF Difference-Image Offsets (Diff $-$ Clean OOT)")

    # --- Panel (d): Sector 69 Primary TPF Difference-Image Stamp ---
    ax = axes[1, 1]
    tpf69 = np.load(PKG / "tpf_diff_sec69_pri.npz")
    img = tpf69["img_diff"]
    ap = tpf69["ap_bool"].astype(bool)
    xg, yg = float(tpf69["x_gaia"]), float(tpf69["y_gaia"])
    ep69 = tpf["sec69_pri"]["empirical_shifted_template_diff_minus_oot"]
    xd = xg + ep69["dx_px"]
    yd = yg + ep69["dy_px"]

    ax.grid(False)
    vmin = np.nanpercentile(img, 5)
    vmax = np.nanmax(img)
    im = ax.imshow(img, origin="lower", cmap="viridis", vmin=vmin, vmax=vmax, interpolation="nearest", aspect="equal")
    ny, nx = ap.shape
    for r in range(ny):
        for c_idx in range(nx):
            if ap[r, c_idx]:
                for dr, dc, x0, y0, x1, y1 in [
                    (-1, 0, c_idx - 0.5, r - 0.5, c_idx + 0.5, r - 0.5),
                    (1, 0, c_idx - 0.5, r + 0.5, c_idx + 0.5, r + 0.5),
                    (0, -1, c_idx - 0.5, r - 0.5, c_idx - 0.5, r + 0.5),
                    (0, 1, c_idx + 0.5, r - 0.5, c_idx + 0.5, r + 0.5),
                ]:
                    rr, cc = r + dr, c_idx + dc
                    if rr < 0 or rr >= ny or cc < 0 or cc >= nx or (not ap[rr, cc]):
                        ax.plot([x0, x1], [y0, y1], color="white", lw=1.15)
    ax.plot(xg, yg, marker="*", ms=9.0, color="#facc15", mec=OI_DARK, mew=0.55, zorder=10, label="Gaia DR4 target")
    ax.plot(xd, yd, marker="+", ms=7.0, color="#fb7185", mew=1.35, zorder=11, label="Diff$-$OOT (0.065\", coin.)")
    for st in tpf["sec69_pri"]["stamp_stars"]:
        if st["is_target"]:
            continue
        sx, sy = st["x_px"], st["y_px"]
        if 0.0 <= sx <= 10.0 and 0.0 <= sy <= 10.0:
            if abs(st["sep_as"] - 13.34) < 0.5:
                ax.plot(sx, sy, marker="^", ms=5.5, color="#f97316", mec="white", mew=0.5, zorder=9, label="13.34\" ($G$=21.01)")
            elif abs(st["sep_as"] - 65.36) < 0.5:
                ax.plot(sx, sy, marker="s", ms=5.0, color="#38bdf8", mec="white", mew=0.5, zorder=9, label="65.36\" ($G$=16.26)")
            else:
                ax.plot(sx, sy, marker=".", ms=3.5, color="#e2e8f0", alpha=0.85, zorder=8)
    cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.025)
    cb.ax.tick_params(labelsize=6.2, direction="out")
    cb.set_label("Diff. Flux ($\\mathrm{e^-\\,s^{-1}}$)", fontsize=6.5)
    ax.set_xlim(0.2, 8.8)
    ax.set_ylim(-0.5, 8.5)
    ax.set_xlabel("TESS Column Offset (px; 21.0\"/px)")
    ax.set_ylabel("TESS Row Offset (px)")
    ax.set_title("(d) Sector 69 Primary Difference Image (SPOC Aperture)")
    ax.legend(loc="lower center", ncol=2, fontsize=5.15, framealpha=0.94,
              columnspacing=0.55, handlelength=1.0, handletextpad=0.35, borderpad=0.25, labelspacing=0.18)

    _save_pdf_and_png(fig, "fig1_tess_eclipses_and_tpf")


def build_fig2(sol14: dict, cm1: dict, blind: dict, curves14, spec_cut, data16: dict):
    """Figure 2 (7.15 x 5.35 in): 16 HARPS + 3 NIRPS 3-body RV decomposition, residuals, Li I & Ca II K."""
    fig = plt.figure(figsize=(7.15, 5.35))
    gs = GridSpec(2, 2, figure=fig, left=0.080, right=0.982, bottom=0.080, top=0.946, wspace=0.27, hspace=0.37)

    bf = sol14["best_fit_16H"]
    eps = bf["harps_epochs"]
    h16 = data16["harps"]
    nir = data16["nirps"]

    t_h = np.array([e["bjd_tdb"] for e in eps], dtype=float)
    yr_h = 2000.0 + (t_h - 2451545.0) / 365.25
    rv_h = np.array([e["rv_obs_kms"] for e in eps], dtype=float)
    err_h_ms = np.array([e["rv_err_ms"] for e in eps], dtype=float)
    res_h_ms = np.array([e["res_ms"] for e in eps], dtype=float)
    vz_in_h = np.array([e["vz1_in_kms"] for e in eps], dtype=float)
    jit_h_ms = float(bf["rv_jit_harps_ms"])
    gamma_h = float(bf["gamma_harps_kms"])
    res_cm1_ms = np.array(cm1["fit"]["oc_ms"], dtype=float)

    m_rvcat = np.array([m == "HARPS_DRS_3.8_RVCAT" for m in h16["method"]])
    m_tar = np.array([m == "HARPS_DRS_3.8_TAR_CCF" for m in h16["method"]])
    m_resc = np.array([m == "HARPS_S1D_TEMPLATE_RESCUE" for m in h16["method"]])

    t_d = curves14["t_rv_dense_bjd"]
    yr_d = 2000.0 + (t_d - 2451545.0) / 365.25
    v_tot_d = curves14["v_tot_dense_kms"]
    v_out_d = curves14["vz_out_dense_kms"]

    # --- Panel (a): Full 1,068-day (3.51 outer orbits) 3-body RV curve ---
    ax = fig.add_subplot(gs[0, 0])
    ax.plot(yr_d, v_tot_d, color=OI_BLUE, lw=0.72, alpha=0.85, label="3-body model (16 HARPS)")
    ax.plot(yr_d, v_out_d + gamma_h, color=OI_VERM, lw=1.35, ls="--", alpha=0.92, label="Outer reflex ($P_{\\rm out}=304.61$ d)")
    ax.scatter(yr_h[m_rvcat], rv_h[m_rvcat], s=18, color=OI_DARK, zorder=5, label="HARPS RVCAT (12 ep.)")
    ax.scatter(yr_h[m_tar], rv_h[m_tar], s=26, marker="s", color=OI_GREEN, edgecolor=OI_DARK, lw=0.5, zorder=6, label="HARPS DRS TAR (Ep. 13)")
    ax.scatter(yr_h[m_resc], rv_h[m_resc], s=30, marker="^", color=OI_ORANGE, edgecolor=OI_DARK, lw=0.5, zorder=6, label="HARPS S1D rescue (14$-$16)")

    yr_n = 2000.0 + (nir["bjd_tdb"] - 2451545.0) / 365.25
    nir_off = float(sol14["nirps_3epoch_crosscheck"]["offset_vs_16H_ms"]) * 1e-3
    ax.scatter(yr_n, nir["v_rv"] - nir_off, s=26, marker="D", facecolors="none", edgecolors=OI_PURPLE, lw=1.1, zorder=7,
               label="NIRPS ($-$334 m s$^{-1}$ off.)")

    ax.annotate("Ep. 14 (twilight)", xy=(yr_h[13], rv_h[13]), xytext=(2022.38, -30.5),
                fontsize=4.85, color="#9a3412", zorder=10,
                arrowprops=dict(arrowstyle="->", color=OI_ORANGE, lw=0.7, zorder=9),
                bbox=dict(boxstyle="round,pad=0.14", fc="white", ec=OI_ORANGE, lw=0.5, alpha=0.96))
    ax.annotate("Ep. 16 ($h$=0.88)", xy=(yr_h[15], rv_h[15]), xytext=(2022.55, -42.5),
                fontsize=4.85, color=OI_DARK, zorder=10,
                arrowprops=dict(arrowstyle="->", color=OI_DARK, lw=0.7, zorder=9),
                bbox=dict(boxstyle="round,pad=0.14", fc="#fff7ed", ec=OI_VERM, lw=0.5, alpha=0.96))

    ax.set_xlim(2020.75, 2023.95)
    ax.set_ylim(-50.5, 22.5)
    ax.set_xlabel("Calendar Year (TDB)")
    ax.set_ylabel("Barycentric RV ($\\mathrm{km\\,s^{-1}}$)")
    ax.set_title("(a) 1,068 d (3.51 Outer Orbits) HARPS+NIRPS RVs")
    ax.legend(loc="upper center", ncol=2, fontsize=4.85, framealpha=0.95,
              columnspacing=0.55, handlelength=1.15, handletextpad=0.30, borderpad=0.22, labelspacing=0.16)

    # --- Panel (b): Outer reflex RV (2014.5-2024.0: Gaia RVS + 16 HARPS) ---
    ax = fig.add_subplot(gs[0, 1])
    best_x = np.array(bf["p_vec_float64"], dtype=float)
    sb, sf, m1, m2, m3, _ = eng.integrate_3body(best_x, (2014.4 - 2017.5) * 365.25, (2024.0 - 2017.5) * 365.25, rtol=1e-12, atol=1e-14)
    tg_out = np.linspace((2014.5 - 2017.5) * 365.25, (2024.0 - 2017.5) * 365.25, 1400)
    Yo = eng._eval_Y_vec(sb, sf, tg_out)
    v12_o = (m1 * Yo[9:12] + m2 * Yo[12:15]) / (m1 + m2)
    yr_o = 2017.5 + tg_out / 365.25
    ax.plot(yr_o, v12_o[2] * eng.AU_PER_DAY_TO_KMS, color=OI_VERM, lw=1.25, label="3-body outer reflex ($m_3=0.1644\\,M_\\odot$)")

    t_g = data16["t_rv"]
    _, Yg, _ = eng.eval_star1_rv(sb, sf, t_g, m1, m2, m3, include_ltte=True, include_rel=True)
    v12_g = (m1 * Yg[9:12] + m2 * Yg[12:15]) / (m1 + m2)
    vin_g = (Yg[11] - v12_g[2]) * eng.AU_PER_DAY_TO_KMS
    obs_out_g = data16["v_rv"] - float(bf["gamma_gaia_kms"]) - vin_g
    ax.errorbar(2017.5 + t_g / 365.25, obs_out_g, yerr=data16["e_rv_raw"], fmt="o", ms=2.5,
                color=OI_SLATE, alpha=0.58, elinewidth=0.65, capsize=1.0, zorder=3,
                label="Gaia DR4 RVS ($N$=36; RMS 0.93 $\\mathrm{km\\,s^{-1}}$)")

    obs_out_h = rv_h - gamma_h - vz_in_h
    ax.scatter(yr_h[m_rvcat], obs_out_h[m_rvcat], s=20, color=OI_DARK, zorder=6, label="HARPS 2020$-$2021 (12 ep.)")
    ax.scatter(yr_h[~m_rvcat], obs_out_h[~m_rvcat], s=26, marker="^", color=OI_ORANGE, edgecolor=OI_DARK, lw=0.45, zorder=7,
               label="HARPS 2022$-$2023 (4 ep.)")
    ax.axhline(0.0, color="#94a3b8", lw=0.55, ls=":")
    ax.set_xlim(2014.35, 2024.15)
    ax.set_ylim(-5.6, 8.6)
    ax.set_xlabel("Calendar Year (TDB)")
    ax.set_ylabel("Outer Reflex $v_{z,12,\\mathrm{out}}$ ($\\mathrm{km\\,s^{-1}}$)")
    ax.set_title("(b) Outer-Orbit Reflex Across Gaia RVS and HARPS")
    ax.legend(loc="upper center", ncol=2, fontsize=4.8, framealpha=0.95,
              columnspacing=0.55, handlelength=1.15, handletextpad=0.30, borderpad=0.22, labelspacing=0.16)

    # --- Panel (c): Dual-stack HARPS O-C (top: blind v2.2 vs joint; bottom: zoomed m/s for 14-B & CM1) ---
    sub_c = GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[1, 0], height_ratios=[0.88, 1.25], hspace=0.14)
    ax_bl = fig.add_subplot(sub_c[0])
    ax_zm = fig.add_subplot(sub_c[1], sharex=ax_bl)

    blind_res = np.array(blind["ablation_v22_preferred"]["TDB + LTTE + Rel(TD+GR)"]["res_free_ms"], dtype=float)
    ax_bl.axhline(0.0, color="#94a3b8", lw=0.6, ls="--")
    ax_bl.scatter(yr_h[:12], blind_res, s=16, color=OI_VERM, marker="x", lw=1.1, zorder=5,
                  label="Blind v2.2 (RMS 248.2 m s$^{-1}$)")
    ax_bl.scatter(yr_h, res_h_ms, s=12, color=OI_BLUE, zorder=6, label="16-HARPS summary fit (4.78 m s$^{-1}$)")
    ax_bl.set_ylim(-480, 560)
    ax_bl.set_yticks([-400, 0, 400])
    ax_bl.set_ylabel("$O-C$ ($\\mathrm{m\\,s^{-1}}$)", fontsize=6.9)
    ax_bl.tick_params(labelbottom=False)
    ax_bl.set_title("(c) Blind v2.2 Collapse and Dual-Solver Residuals")
    ax_bl.legend(loc="upper right", fontsize=4.8, framealpha=0.95, handlelength=1.0, borderpad=0.20, labelspacing=0.14)

    ax_zm.axhline(0.0, color="#94a3b8", lw=0.6, ls="--")
    ax_zm.axhspan(-jit_h_ms, jit_h_ms, color=OI_SKY, alpha=0.16, label=f"Summary jitter $\\pm${jit_h_ms:.2f} m s$^{{-1}}$")
    ax_zm.errorbar(yr_h[m_rvcat], res_h_ms[m_rvcat], yerr=err_h_ms[m_rvcat], fmt="o", ms=3.2,
                   color=OI_DARK, elinewidth=0.75, capsize=1.3, zorder=6, label="Summary fit (RMS 4.78 m s$^{-1}$)")
    ax_zm.errorbar(yr_h[~m_rvcat], res_h_ms[~m_rvcat], yerr=err_h_ms[~m_rvcat], fmt="^", ms=3.8,
                   color=OI_ORANGE, mec=OI_DARK, mew=0.4, elinewidth=0.75, capsize=1.3, zorder=7)
    ax_zm.scatter(yr_h, res_cm1_ms, s=15, marker="s", facecolors="none", edgecolors=OI_BLUE, lw=0.9, zorder=8,
                  label="Full-cadence fit (RMS 7.29 m s$^{-1}$)")
    ax_zm.set_xlim(2020.75, 2023.95)
    ax_zm.set_ylim(-24, 29)
    ax_zm.set_yticks([-20, -10, 0, 10, 20])
    ax_zm.set_xlabel("Calendar Year (TDB)")
    ax_zm.set_ylabel("Zoom $O-C$ ($\\mathrm{m\\,s^{-1}}$)", fontsize=6.9)
    ax_zm.legend(loc="lower center", ncol=2, fontsize=4.75, framealpha=0.95,
                 columnspacing=0.45, handlelength=1.0, handletextpad=0.28, borderpad=0.20, labelspacing=0.14)

    # --- Panel (d): 15-epoch dark-sky stacked Li I 6707.8 A + Ca II K core inset ---
    ax = fig.add_subplot(gs[1, 1])
    w_li = spec_cut["w_li"]
    f_li = spec_cut["f_li"]
    p_li = spec_cut["p_li_fit"]
    p_null = spec_cut["p_li_null"]
    sig_ref = float(spec_cut["sig_ref_A"])
    sig_li = float(spec_cut["sig_li_A"])

    m_w = (w_li >= 6706.85) & (w_li <= 6708.65)
    ww, ff = w_li[m_w], f_li[m_w]
    w_grid = np.linspace(6706.85, 6708.65, 400)
    mod_both = p_li[0] - p_li[1] * np.exp(-0.5 * ((w_grid - 6707.433) / sig_ref) ** 2) - p_li[2] * np.exp(-0.5 * ((w_grid - 6707.812) / sig_li) ** 2)
    mod_fe = p_null[0] - p_null[1] * np.exp(-0.5 * ((w_grid - 6707.433) / sig_ref) ** 2)

    ax.step(ww, ff, where="mid", color=OI_DARK, lw=0.75, alpha=0.88, label="15-epoch dark-sky HARPS stack")
    ax.plot(w_grid, mod_fe, color=OI_SLATE, lw=1.05, ls="--", label="Fe I 6707.43 $\\mathrm{\\AA}$ only")
    ax.plot(w_grid, mod_both, color=OI_VERM, lw=1.35, label="Fe I + Li I (EW $\\approx 9.3\\pm1.0$ m$\\mathrm{\\AA}$)")
    ax.axvline(6707.433, color=OI_SLATE, lw=0.6, ls=":")
    ax.axvline(6707.812, color=OI_VERM, lw=0.6, ls=":")
    ax.text(6707.40, 0.920, "Fe I", fontsize=5.2, color=OI_SLATE, ha="right")
    ax.text(6707.84, 0.920, "Li I 6707.8", fontsize=5.2, color=OI_VERM, ha="left")

    ax.set_xlim(6706.90, 6708.60)
    ax.set_xticks([6707.0, 6707.4, 6707.8, 6708.2, 6708.6])
    ax.set_ylim(0.875, 1.085)
    ax.set_xlabel("Rest-Frame Air Wavelength ($\\mathrm{\\AA}$)")
    ax.set_ylabel("Normalized Flux")
    ax.set_title("(d) Primary Li I 6707.8 $\\mathrm{\\AA}$ and Basal Ca II K")
    ax.legend(loc="lower right", fontsize=4.75, framealpha=0.96, handlelength=1.15, borderpad=0.20, labelspacing=0.14)

    # Clean Ca II K inset in upper-right whitespace cleanly above continuum
    ax_in = ax.inset_axes([0.545, 0.640, 0.430, 0.330])
    ax_in.set_facecolor("white")
    w_ck = spec_cut["w_ca_k"]
    f_ck = spec_cut["f_ca_k"]
    m_ck = (w_ck >= 3931.5) & (w_ck <= 3935.8)
    ax_in.plot(w_ck[m_ck], f_ck[m_ck] / np.nanpercentile(f_ck[m_ck], 95), color=OI_BLUE, lw=0.8)
    ax_in.axvline(3933.66, color=OI_SLATE, lw=0.55, ls=":")
    ax_in.set_xlim(3931.6, 3935.7)
    ax_in.set_ylim(-0.05, 1.18)
    ax_in.set_xticks([3932, 3933.7, 3935])
    ax_in.set_xticklabels(["3932", "3933.7", "3935"], fontsize=4.35)
    ax_in.set_yticks([0.0, 0.5, 1.0])
    ax_in.tick_params(labelsize=4.4, length=1.8, pad=1.2)
    ax_in.text(0.50, 0.92, "Ca II K ($\\log R'_{\\rm HK}\\approx-5.13$)", transform=ax_in.transAxes,
               ha="center", va="top", fontsize=4.55, color=OI_DARK,
               bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.85))
    ax_in.grid(alpha=0.35, lw=0.35)
    for sp in ax_in.spines.values():
        sp.set_linewidth(0.55)
        sp.set_edgecolor("#94a3b8")

    _save_pdf_and_png(fig, "fig3_harps_nirps_rv_and_spectra")


def build_fig3(sol14: dict, cm1: dict, s6c_v22: dict, curves14, sw2007_df: pd.DataFrame):
    """Figure 3 (7.15 x 5.55 in): 26-yr inclination, SuperWASP/ASAS-SN, prior-free m1 lock, 2028 turn-off."""
    fig = plt.figure(figsize=(7.15, 5.55))
    gs = GridSpec(2, 2, figure=fig, left=0.078, right=0.978, bottom=0.076, top=0.948, wspace=0.35, hspace=0.37)

    bf = sol14["best_fit_16H"]
    yrs = curves14["yrs"]
    bp = curves14["b_pri"]
    bs = curves14["b_sec"]
    i_in = curves14["i_in"]

    # --- Panel (a): 26-Year Three-Body Geometry (2006-2033) ---
    ax = fig.add_subplot(gs[0, 0])
    ax.plot(yrs, bp, color=OI_VERM, lw=1.4, label="$b_{\\rm pri}/R_1$")
    ax.plot(yrs, bs, color=OI_BLUE, lw=1.15, ls="--", label="$b_{\\rm sec}/R_1$")
    ax.axhline(1.0 + 0.29821, color=OI_SLATE, lw=0.75, ls=":", label="Contact $1+k=1.298$")
    ax.scatter([2006.501], [bf["superwasp_pred"]["null2006_b_norm_pred"]], marker="v", s=24,
               color=OI_SLATE, edgecolor=OI_DARK, lw=0.5, zorder=7, label="WASP 2006 (no dip)")
    ax.errorbar([2007.757], [0.9929], yerr=[0.030], fmt="s", ms=3.8, color=OI_ORANGE,
                mec=OI_DARK, mew=0.45, capsize=1.4, elinewidth=0.8, zorder=8, label="WASP 2007 Oct 4")
    t_yr_tess = [x["year"] for x in bf["pri_pred"]]
    b_obs_tess = [x["b_norm_obs"] for x in bf["pri_pred"]]
    ax.errorbar(t_yr_tess, b_obs_tess, yerr=[0.018, 0.018, 0.018, 0.039, 0.018], fmt="o", ms=3.8,
                color=OI_VERM, mec=OI_DARK, mew=0.45, capsize=1.4, elinewidth=0.8, zorder=9, label="TESS 2-min (5 sec.)")

    ax_r = ax.twinx()
    ax_r.grid(False)
    ax_r.plot(yrs, i_in, color=OI_GREEN, lw=1.05, alpha=0.78, label="$i_{\\rm in}(t)$ [right]")
    ax_r.axhline(90.0, color=OI_GREEN, lw=0.55, ls=":", alpha=0.55)
    ax_r.set_ylabel("Inner Inclination $i_{\\rm in}$ (deg)", color=OI_GREEN, fontsize=6.9)
    ax_r.tick_params(axis="y", labelcolor=OI_GREEN, labelsize=6.5, direction="in")
    ax_r.set_ylim(88.2, 93.4)

    ax.annotate("2011 & 2024\n$90^\\circ$ crossings", xy=(2011.14, 0.05), xytext=(2016.2, 1.08),
                fontsize=4.8, color=OI_GREEN, ha="center",
                arrowprops=dict(arrowstyle="->", color=OI_GREEN, lw=0.65, connectionstyle="arc3,rad=0.15"),
                bbox=dict(boxstyle="round,pad=0.14", fc="white", ec=OI_GREEN, lw=0.45, alpha=0.95))
    ax.annotate("Turn-off:\nPRI Dec 2028\nSEC Jan$-$May 2031", xy=(2028.94, 1.28), xytext=(2023.4, 1.62),
                fontsize=4.75, color=OI_DARK,
                arrowprops=dict(arrowstyle="->", color=OI_DARK, lw=0.65),
                bbox=dict(boxstyle="round,pad=0.15", fc="#fff7ed", ec=OI_ORANGE, lw=0.5, alpha=0.95))

    ax.set_xlim(2005.6, 2033.2)
    ax.set_ylim(0.0, 2.02)
    ax.set_xlabel("Calendar Year (TDB)")
    ax.set_ylabel("Impact Parameter $b/R_1$")
    ax.set_title("(a) 26-Year Precession Trajectory (16-HARPS)")
    l1, lb1 = ax.get_legend_handles_labels()
    l2, lb2 = ax_r.get_legend_handles_labels()
    ax.legend(l1 + l2, lb1 + lb2, loc="upper left", ncol=2, fontsize=4.65, framealpha=0.95,
              columnspacing=0.45, handlelength=1.05, handletextpad=0.25, borderpad=0.20, labelspacing=0.14)

    # --- Panel (b): Stacked Archival Photometry (Top: 2007 Oct 4 SuperWASP; Bottom: 19-Yr Depth Curve) ---
    sub_b = GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[0, 1], height_ratios=[0.92, 1.18], hspace=0.36)
    ax_sw = fig.add_subplot(sub_b[0])
    ax_dp = fig.add_subplot(sub_b[1])

    t0_sw = float(bf["superwasp_pred"]["pri2007_bjd_pred"])
    dt_sw = (sw2007_df["bjd_tdb"].to_numpy(dtype=float) - t0_sw) * 24.0
    tam = sw2007_df["TAMFLUX2"].to_numpy(dtype=float)
    tam_err = sw2007_df["TAMFLUX2_ERR"].to_numpy(dtype=float)
    # Simultaneous weighted linear baseline alongside grazing eclipse model (b/R1=0.9928) across all 93 points
    b_pts = np.hypot(0.9928, (dt_sw / 24.0) * 6.93332)
    f_mod_pts = 1.0 - eng.ld_transit_loss_vec(b_pts, 0.29821, 0.45, 0.25, 0.986754)
    w_pts = 1.0 / np.maximum(tam_err, 0.00753 * np.median(tam))
    X_sw = np.column_stack([f_mod_pts, f_mod_pts * dt_sw])
    c_sw = np.linalg.lstsq(X_sw * w_pts[:, None], tam * w_pts, rcond=None)[0]
    base_sw = c_sw[0] + c_sw[1] * dt_sw
    fl_ppt = (tam / base_sw - 1.0) * 1000.0
    efl_ppt = np.maximum((tam_err / base_sw) * 1000.0, 7.53)

    ax_sw.axhline(0.0, color="#94a3b8", lw=0.55, ls="--")
    ax_sw.errorbar(dt_sw, fl_ppt, yerr=efl_ppt, fmt="o", ms=2.1, color=OI_ORANGE, mec=OI_DARK, mew=0.25,
                   alpha=0.78, elinewidth=0.45, zorder=4, label="WASP 2007 Oct 4 TAM ($N$=93)")
    # Exact limb-darkened grazing profile at b/R1 = 0.9928, v = 6.933 R1/d, k = 0.29821, (u1,u2)=(0.45,0.25)
    t_grid_h = np.linspace(-3.3, 5.4, 240)
    b_t = np.hypot(0.9928, (t_grid_h / 24.0) * 6.93332)
    mod_sw_ppt = -eng.ld_transit_loss_vec(b_t, 0.29821, 0.45, 0.25, 0.986754) * 1000.0
    ax_sw.plot(t_grid_h, mod_sw_ppt, color=OI_DARK, lw=1.2, zorder=6, label="Joint-fit model (35 ppt)")
    ax_sw.axvline(-2.76, color=OI_SLATE, lw=0.65, ls=":")
    ax_sw.text(-2.70, -47, "~1.6 min\npre-ingr.", fontsize=4.6, color=OI_SLATE, ha="left", va="bottom")
    ax_sw.set_xlim(-3.2, 5.4)
    ax_sw.set_ylim(-55, 22)
    ax_sw.set_yticks([-40, -20, 0])
    ax_sw.set_xlabel("Hours from 2007 Oct 4 Mid-Transit", fontsize=6.6, labelpad=1.5)
    ax_sw.set_ylabel("Rel. Flux (ppt)", fontsize=6.6)
    ax_sw.set_title("(b) SuperWASP 2007 & 19-Yr Multi-Band Depths", fontsize=7.6)
    ax_sw.legend(loc="lower right", fontsize=4.65, framealpha=0.95, handlelength=1.1, borderpad=0.18, labelspacing=0.12)

    ax_dp.plot(yrs, curves14["dp_tess_ppt"], color=OI_VERM, lw=1.15, label="TESS model")
    ax_dp.plot(yrs, curves14["dp_V_ppt"], color=OI_GREEN, lw=0.95, ls="--", label="ASAS-SN $V$ / WASP")
    ax_dp.plot(yrs, curves14["dp_g_ppt"], color=OI_BLUE, lw=0.95, ls="-.", label="ASAS-SN $g$")

    as_bins = bf["asassn_pred"]
    for bnd, col, mk, lbl in [("V", OI_GREEN, "s", "ASAS-SN $V$"), ("g", OI_BLUE, "D", "ASAS-SN $g$")]:
        sub = [a for a in as_bins if a["band"] == bnd]
        ys = [a["year_int"] + 0.5 for a in sub]
        dp_o = [(1.0 - 10.0 ** (-0.4 * a["dmag_obs"])) * 1000.0 for a in sub]
        dp_e = [a["dmag_sig"] / 1.0857 * 1000.0 for a in sub]
        ax_dp.errorbar(ys, dp_o, yerr=dp_e, fmt=mk, ms=3.2, color=col, mec=OI_DARK, mew=0.35, lw=0.7, capsize=1.2, zorder=6, label=lbl)
    ax_dp.errorbar([2007.757], [35.18], yerr=[3.5], fmt="s", ms=3.6, color=OI_ORANGE, mec=OI_DARK, mew=0.4, capsize=1.3, zorder=7)
    ax_dp.scatter(t_yr_tess, [62.71, 86.51, 100.76, 99.85, 94.77], s=20, color=OI_VERM, edgecolor=OI_DARK, lw=0.45, zorder=8)
    ax_dp.set_xlim(2005.8, 2029.8)
    ax_dp.set_ylim(-4, 152)
    ax_dp.set_yticks([0, 50, 100, 150])
    ax_dp.set_xlabel("Calendar Year (TDB)", fontsize=6.6, labelpad=1.5)
    ax_dp.set_ylabel("Depth (ppt)", fontsize=6.6)
    ax_dp.legend(loc="upper left", ncol=2, fontsize=4.45, framealpha=0.94,
                 columnspacing=0.40, handlelength=1.0, handletextpad=0.25, borderpad=0.16, labelspacing=0.12)

    # --- Panel (c): Prior-Free Dynamical Mass Lock on m1 ---
    ax = fig.add_subplot(gs[1, 0])
    m1_v22 = np.array([r["m1_fixed"] for r in s6c_v22["m1_profile_likelihood_scan"]])
    c2_v22 = np.array([r["chi2_data"] for r in s6c_v22["m1_profile_likelihood_scan"]])
    ax.plot(m1_v22, c2_v22 - np.min(c2_v22), color=OI_SLATE, ls="--", lw=1.2, marker="o", ms=2.4,
            label="v2.2 Gaia+TESS only (open valley)")

    p_sh = sol14["profile_likelihood_scans_12H"]["m1_space_harps"]
    ax.plot([r["fixed_val"] for r in p_sh], [r["delta_neg2lnL"] for r in p_sh], color=OI_GREEN, ls="-.", lw=1.2, marker="s", ms=2.6,
            label="Space + 12 HARPS")
    p_12 = sol14["profile_likelihood_scans_12H"]["m1_full19yr"]
    ax.plot([r["fixed_val"] for r in p_12], [r["delta_neg2lnL"] for r in p_12], color=OI_BLUE, ls="-", lw=1.35, marker="^", ms=3.0,
            label="19-Yr + 12 HARPS ($1.073\\pm0.017$)")
    p_16 = sol14["profile_scans_16H"]["m1_16H"]
    ax.plot([r["fixed_val"] for r in p_16], [r["delta_neg2lnL"] for r in p_16], color=OI_VERM, ls="-", lw=1.8, marker="D", ms=3.4,
            label="19-Yr + 16 HARPS ($1.065\\pm0.011$)")

    # Planning allowance band + CM1 full-cadence + Ep. 16 nonlinear deletion markers
    ax.axvspan(1.0654 - 0.0129, 1.0654 + 0.0129, color=OI_VERM, alpha=0.12, label="Allowance $1.065\\pm0.013\\,M_\\odot$")
    ax.axvline(1.07037, color=OI_PURPLE, lw=1.1, ls=":", label="Full-cadence CM1 (1.0704)")
    ax.axvline(1.05730, color=OI_ORANGE, lw=1.1, ls="--", label="Drop HARPS_16 (1.0573)")

    ax.axhline(1.0, color=OI_DARK, ls=":", lw=0.65, alpha=0.6)
    ax.axhline(9.0, color=OI_DARK, ls=":", lw=0.65, alpha=0.6)
    ax.text(1.225, 1.3, "$\\Delta=1$", ha="right", fontsize=5.2, color=OI_DARK)
    ax.text(1.225, 9.4, "$\\Delta=9$", ha="right", fontsize=5.2, color=OI_DARK)
    ax.set_xlim(0.93, 1.23)
    ax.set_ylim(-0.6, 26.5)
    ax.set_xlabel("Primary Mass $m_1$ ($M_\\odot$; Zero Stellar-Model Prior)")
    ax.set_ylabel("$\\Delta(-2\\ln\\mathcal{L}_{\\rm data})$")
    ax.set_title("(c) Prior-Free Mass Lock & Sensitivity Checks")
    ax.legend(loc="upper right", fontsize=4.7, framealpha=0.95, handlelength=1.25, borderpad=0.22, labelspacing=0.14)

    # --- Panel (d): 2028 Primary Turn-Off & Nutation Rebound (14-B vs CM1 vs Claret) ---
    ax = fig.add_subplot(gs[1, 1])
    psched = sol14["turnoff_forecast_map"]["pri_schedule"]
    ev28 = [e for e in psched if "2028-08-01" <= e["date_tdb"] <= "2029-01-05"]
    x_28 = np.array([2000.0 + (e["jd_bary_tdb"] - 2451545.0) / 365.25 for e in ev28])
    y_14b = np.array([e["depth_ppt"] for e in ev28])

    cm1_sched = [r for r in cm1["forecast"]["schedule"] if r["kind"] == "P" and "2028-08-01" <= r["iso_tdb"][:10] <= "2029-01-05"]
    x_cm1 = np.array([2000.0 + (r["t_bjd"] - 2451545.0) / 365.25 for r in cm1_sched])
    y_cm1 = np.array([r["depth_ppt"] for r in cm1_sched])

    cl_keys = ["pri_2028_08_07", "pri_2028_09_18", "pri_2028_10_08", "pri_2028_10_29", "pri_2028_11_19", "pri_2028_12_10", "pri_2028_12_31"]
    cl_map = sol14["turnoff_forecast_claret"]
    x_cl = np.array([2000.0 + (cl_map[k]["jd_bary_tdb"] - 2451545.0) / 365.25 for k in cl_keys])
    y_cl = np.array([cl_map[k]["depth_ppt"] for k in cl_keys])

    ax.plot(x_cm1, y_cm1, "-s", color=OI_BLUE, lw=1.15, ms=3.8, mec=OI_DARK, mew=0.4, zorder=5,
            label="Full-cadence CM1 (free LD)")
    ax.plot(x_28, y_14b, "-o", color=OI_VERM, lw=1.45, ms=4.2, mec=OI_DARK, mew=0.45, zorder=6,
            label="Summary 14-B (free LD)")
    ax.plot(x_cl, y_cl, ":^", color=OI_GREEN, lw=1.1, ms=3.6, mec=OI_DARK, mew=0.35, zorder=4,
            label="Summary 14-B (Claret LD)")

    # Clean non-overlapping event callouts
    notes = [
        ("2028-08-07", "Aug 7\nChile", (2028.602, 19.3), "bottom"),
        ("2028-09-18", "Sep 18\nmin.\nChile/SA", (2028.716, 1.3), "bottom"),
        ("2028-10-29", "Oct 29\nrebound\nW.Aus", (2028.823, 12.8), "bottom"),
        ("2028-11-19", "Nov 19\n5.3$-$6.5 ppt\nW./E.Aus", (2028.894, 8.8), "bottom"),
        ("2028-12-10", "Dec 10\n0.7$-$1.2 ppt\nE.Aus", (2028.962, 3.8), "bottom"),
        ("2028-12-31", "Dec 31\nmiss", (2029.018, 1.7), "bottom"),
    ]
    e_by_d = {e["date_tdb"]: e for e in ev28}
    for dt_k, txt, (tx, ty), va_k in notes:
        e0 = e_by_d[dt_k]
        ex = 2000.0 + (e0["jd_bary_tdb"] - 2451545.0) / 365.25
        ey = e0["depth_ppt"]
        if dt_k == "2028-09-18":
            ax.annotate(txt, xy=(ex, ey), xytext=(tx, ty), ha="center", va="top", fontsize=4.5,
                        arrowprops=dict(arrowstyle="->", color=OI_SLATE, lw=0.55),
                        bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="#cbd5e1", lw=0.45, alpha=0.94))
        else:
            ax.annotate(txt, xy=(ex, ey), xytext=(tx, ty), ha="center", va=va_k, fontsize=4.5,
                        arrowprops=dict(arrowstyle="->", color=OI_SLATE, lw=0.55),
                        bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="#cbd5e1", lw=0.45, alpha=0.94))

    ax.axhline(5.0, color=OI_BLUE, lw=0.75, ls="--", alpha=0.65)
    ax.text(2028.555, 5.3, "5 ppt", fontsize=4.9, color=OI_BLUE, ha="left")
    ax.axhline(1.0, color=OI_SLATE, lw=0.65, ls=":", alpha=0.75)
    ax.text(2028.555, 1.3, "1 ppt", fontsize=4.9, color=OI_SLATE, ha="left")

    ax.set_xlim(2028.545, 2029.075)
    ax.set_xticks([2028.583, 2028.668, 2028.750, 2028.835, 2028.917, 2029.002])
    ax.set_xticklabels(["Aug", "Sep", "Oct", "Nov", "Dec", "Jan'29"], fontsize=6.2)
    ax.set_ylim(-4.5, 24.5)
    ax.set_xlabel("2028 Primary Turn-Off Season (TDB)")
    ax.set_ylabel("Predicted TESS Depth (ppt)")
    ax.set_title("(d) 2028 Primary Turn-Off & Nutation Rebound")
    ax.legend(loc="upper right", fontsize=4.8, framealpha=0.95, handlelength=1.2, borderpad=0.22, labelspacing=0.15)

    _save_pdf_and_png(fig, "fig4_19yr_photodyn_and_turnoff")


def _make_northup_residual(fn: Path, half: float = 25.0, npix: int = 321):
    ra0, dec0 = 358.817805, -27.861579
    cos_dec = np.cos(np.deg2rad(dec0))
    with fits.open(fn) as hdul:
        hdu = hdul[0] if hdul[0].data is not None else hdul[1]
        h = hdu.header
        d = hdu.data.astype(float)
        w = WCS(h)
    ny, nx = d.shape
    g = np.linspace(-half, half, npix)
    dra_grid, ddec_grid = np.meshgrid(-g, g)
    ra_map = ra0 + (dra_grid / 3600.0) / cos_dec
    dec_map = dec0 + (ddec_grid / 3600.0)
    px, py = w.world_to_pixel_values(ra_map, dec_map)
    ix = np.clip(np.round(px).astype(int), 0, nx - 1)
    iy = np.clip(np.round(py).astype(int), 0, ny - 1)
    img = d[iy, ix]

    rr = np.hypot(dra_grid, ddec_grid)
    vals = img[(rr >= 16.5) & (rr <= 24.5) & np.isfinite(img)]
    med = np.nanmedian(vals)
    mad = 1.4826 * np.nanmedian(np.abs(vals - med))
    clean = vals[np.abs(vals - med) < 3.0 * mad]
    sky = np.median(clean)
    rms = 1.4826 * np.median(np.abs(clean - sky))
    sub = img - sky

    r_bins = np.arange(0.0, half * 1.45, 0.35)
    rc, rmed = [], []
    for r1, r2 in zip(r_bins[:-1], r_bins[1:]):
        m = (rr >= r1) & (rr < r2) & np.isfinite(sub)
        if m.sum() >= 5:
            rc.append(0.5 * (r1 + r2))
            rmed.append(float(np.nanmedian(sub[m])))
    resid = sub - np.interp(rr, rc, rmed, left=rmed[0], right=0.0)
    return resid, rms


def build_fig4(img_sum: dict):
    """Figure 4 (7.15 x 2.65 in): KiDS r cutout, VIKING Ks cutout, and honest 5-sigma contrast curves."""
    fig = plt.figure(figsize=(7.15, 2.68))
    gs = GridSpec(1, 3, figure=fig, width_ratios=[1.0, 1.0, 1.30],
                  left=0.058, right=0.988, bottom=0.165, top=0.885, wspace=0.25)

    ra0, dec0 = 358.817805, -27.861579
    cos_dec = np.cos(np.deg2rad(dec0))
    half = 24.5
    real_sources = [
        ("S1", 358.815047, -27.858777, "S1 (13.4\")", (0.5, 3.0), "#f59e0b"),
        ("S2", 358.816611, -27.865327, "S2", (2.8, -2.2), "#f59e0b"),
        ("S3", 358.812415, -27.861085, "S3", (0.5, 2.8), "#f59e0b"),
        ("S4", 358.818587, -27.867074, "S4", (3.6, 1.6), "#f59e0b"),
        ("G22", 358.811343, -27.863799, "G22", (0.8, 3.1), "#a855f7"),
    ]

    for idx, (fn, ttl, sub_txt, r_sat) in enumerate([
        (W14_IMG / "kids_dr5_r_cutout.fits", "(a) KiDS DR5 $r$ (0.72\" FWHM)", "N$-$S bleed; $r_{\\rm sat}=2.5$\"", 2.5),
        (W14_IMG / "viking_ks_cutout.fits", "(b) VISTA VIKING $K_s$ (0.82\")", "Zero bleed; $r_{\\rm sat}=1.15$\"", 1.15),
    ]):
        ax = fig.add_subplot(gs[0, idx])
        ax.grid(False)
        resid, rms = _make_northup_residual(fn, half=half, npix=281)
        shown = np.arcsinh(resid / (2.8 * rms))
        ax.imshow(shown, origin="lower", extent=[half, -half, -half, half], cmap="gray_r",
                  vmin=np.arcsinh(-1.2), vmax=np.arcsinh(12.0), interpolation="nearest")
        ax.add_patch(patches.Circle((0, 0), r_sat, fill=False, ls="-", lw=0.8, ec=OI_SKY, zorder=4))
        ax.add_patch(patches.Circle((0, 0), 10.0, fill=False, ls=":", lw=0.75, ec=OI_GREEN, zorder=4))
        ax.add_patch(patches.Circle((0, 0), 21.0, fill=False, ls="--", lw=1.1, ec=OI_VERM, zorder=5))
        for code, rs, ds, lbl, (ox, oy), col in real_sources:
            dra = (rs - ra0) * cos_dec * 3600.0
            ddec = (ds - dec0) * 3600.0
            ax.add_patch(patches.Circle((dra, ddec), 1.4, fill=False, lw=0.95, ec=col, zorder=6))
            ax.text(dra + ox, ddec + oy, lbl, color=col, fontsize=4.8, ha="center", va="center", weight="bold",
                    bbox=dict(boxstyle="round,pad=0.08", fc="#111827", ec="none", alpha=0.65), zorder=7)
        ax.text(0.03, 0.96, sub_txt, transform=ax.transAxes, fontsize=4.8, va="top", ha="left",
                color="white", bbox=dict(boxstyle="round,pad=0.14", fc="#111827", ec="none", alpha=0.72), zorder=8)
        ax.text(14.0, 17.0, "21\" px", color=OI_VERM, fontsize=4.7, weight="bold", ha="center",
                bbox=dict(boxstyle="round,pad=0.08", fc="white", ec="none", alpha=0.78), zorder=7)
        ax.set_xlim(half, -half)
        ax.set_ylim(-half, half)
        ax.set_xticks([20, 10, 0, -10, -20])
        ax.set_yticks([-20, -10, 0, 10, 20])
        ax.set_xlabel("$\\Delta\\alpha^*$ (arcsec, E $\\leftarrow$)", fontsize=6.7)
        if idx == 0:
            ax.set_ylabel("$\\Delta\\delta$ (arcsec, N $\\uparrow$)", fontsize=6.7)
        else:
            ax.tick_params(labelleft=False)
        ax.set_title(ttl, fontsize=7.2)

    # --- Panel (c): Honest local 5-sigma contrast curves & HBL clearance at r >= 5" ---
    ax = fig.add_subplot(gs[0, 2])
    curves = img_sum["contrast_curves_5sigma"]
    styles = [
        ("VIKING_Ks", "VIKING $K_s$ (2.15 $\\mu$m)", OI_VERM, "-", "o", 1.55),
        ("VIKING_H",  "VIKING $H$ (1.65 $\\mu$m)",  OI_ORANGE, "--", "s", 1.05),
        ("VIKING_J",  "VIKING $J$ (1.25 $\\mu$m)",  OI_GREEN, "-.", "^", 1.05),
        ("KiDS_i1",   "KiDS $i_1$ (0.75 $\\mu$m)",  OI_BLUE, "--", "D", 1.10),
        ("KiDS_r",    "KiDS $r$ (0.63 $\\mu$m)",    OI_DARK, "-", "P", 1.25),
    ]
    for key, lbl, col, ls, mk, lw in styles:
        pts = curves.get(key, [])
        if not pts:
            continue
        rs = [p["r_arcsec"] for p in pts]
        dm = [p["dmag_5sig"] for p in pts]
        if key == "VIKING_Ks":
            # Replace the small-sample n_ap=6 optimistic 3.0" point with the conservative verified 6.60 value
            # while plotting the 6.4-7.3 uncertainty bar across 3"-4" per AGY-Verify-2 & Codex-Verify-2
            dm_honest = [6.60 if abs(r - 3.0) < 0.05 else d for r, d in zip(rs, dm)]
            ax.plot(rs, dm_honest, ls=ls, color=col, lw=lw, marker=mk, ms=3.0, label=lbl, zorder=5)
            ax.errorbar([3.0], [6.60], yerr=[[0.21], [0.70]], fmt="none", ecolor=col, elinewidth=1.0, capsize=2.0, zorder=6)
        else:
            ax.plot(rs, dm, ls=ls, color=col, lw=lw, marker=mk, ms=2.6, label=lbl, zorder=4)

    ax.axvspan(0.0, 1.15, color="#e2e8f0", alpha=0.80, zorder=1)
    ax.text(0.58, 7.2, "Sat. (<1.15\") | IPD=0%", fontsize=4.35, ha="center", va="center", rotation=90, color=OI_DARK)
    ax.axvline(5.0, color=OI_VERM, lw=0.75, ls=":", alpha=0.75)
    ax.axhline(7.86, color="#991b1b", lw=0.75, ls=":", alpha=0.72)
    ax.text(19.8, 7.65, "HBL 0.075 $M_\\odot$ ($K_s$, $r\\geq5$\" / 920 AU)", color="#7f1d1d", fontsize=4.65, ha="right", va="bottom")

    inner_pts = [(13.37, 17.37 - 9.242), (14.02, 20.12 - 9.242), (17.25, 20.74 - 9.242), (19.94, 20.39 - 9.242)]
    ax.scatter([p[0] for p in inner_pts], [p[1] for p in inner_pts], s=18, c="#facc15",
               edgecolors=OI_DARK, lw=0.55, marker="s", zorder=7, label="<21\" bg. galaxies ($\\Delta K_s$)")

    ax.text(0.97, 0.96, "$C_{\\rm TESS}$: 190 ppm (<21\")\n401$-$569 ppm PRF (<42\")",
            transform=ax.transAxes, ha="right", va="top", fontsize=4.65, color=OI_DARK,
            bbox=dict(boxstyle="round,pad=0.16", fc="#f8fafc", ec="#94a3b8", lw=0.5, alpha=0.95), zorder=8)

    ax.invert_yaxis()
    ax.set_xlim(0.0, 20.6)
    ax.set_ylim(14.3, 1.8)
    ax.set_yticks([2, 4, 6, 8, 10, 12, 14])
    ax.set_xlabel("Angular Separation $r$ (arcsec)", fontsize=6.7)
    ax.set_ylabel("Local 5$\\sigma$ Contrast $\\Delta$mag", fontsize=6.7)
    ax.set_title("(c) Local Off-Spike Contrast & $C_{\\rm TESS}$", fontsize=7.2)
    ax.legend(loc="lower left", ncol=2, fontsize=4.25, framealpha=0.95,
              columnspacing=0.38, handlelength=1.0, handletextpad=0.25, borderpad=0.18, labelspacing=0.14)

    _save_pdf_and_png(fig, "fig2_imaging_cutouts_and_contrast")


def build_fig5():
    """Figure 5 (3.45 x 3.65 in, single column): Full 241/241 Gaia DR4 OAM survey + dedicated zoom panel."""
    fig = plt.figure(figsize=(3.45, 3.65))
    gs = GridSpec(2, 1, figure=fig, height_ratios=[1.62, 0.92], hspace=0.42,
                  left=0.185, right=0.975, bottom=0.095, top=0.885)
    ax = fig.add_subplot(gs[0])
    ax_z = fig.add_subplot(gs[1])

    df_nb = pd.read_parquet(SURV / "oam_nbody_ranked_candidates.parquet")
    s3 = json.loads((SURV / "s3_eclipse_evolution_results.json").read_text())
    tested_sids = {str(r["source_id"]) for r in s3["results"]}
    sids_str = df_nb["source_id"].astype(str)
    m_test = sids_str.isin(tested_sids)
    x_all = df_nb["P_in"].to_numpy(dtype=float)
    y_all = df_nb["nb_didt_degyr"].abs().to_numpy(dtype=float)

    xlim_main = (1.45, 145.0)
    ylim_main = (0.0015, 55.0)
    n_oob = int(np.sum((x_all < xlim_main[0]) | (x_all > xlim_main[1]) | (y_all < ylim_main[0]) | (y_all > ylim_main[1])))
    assert n_oob == 0, f"Figure 5 truncates {n_oob} of {len(df_nb)} OAM integrations!"

    RED_STAR = "#dc2626"
    highlight_specs = [
        ("2334050846881528576", OI_GREEN, "D", 40, 12),
        ("5407740790666066816", RED_STAR, "*", 88, 11),
        ("5376714217486454016", OI_PURPLE, "^", 38, 12),
        ("2007620000826008320", OI_ORANGE, "s", 34, 10),
    ]
    hl_sids = {h[0] for h in highlight_specs}
    m_hl = sids_str.isin(hl_sids)

    ax.scatter(df_nb.loc[(~m_test) & (~m_hl), "P_in"], df_nb.loc[(~m_test) & (~m_hl), "nb_didt_degyr"].abs(),
               s=10, color="#94a3b8", alpha=0.65, edgecolors="none",
               label=f"Other OAM ({int((~m_test).sum())}; 241 total)", zorder=2)
    ax.scatter(df_nb.loc[m_test & (~m_hl), "P_in"], df_nb.loc[m_test & (~m_hl), "nb_didt_degyr"].abs(),
               s=19, color=OI_BLUE, edgecolor=OI_DARK, lw=0.45,
               label=f"TESS-vetted subset ({int(m_test.sum())})", zorder=5)

    pts = {}
    for hsid, hcol, hmk, hsz, hz in highlight_specs:
        rr = df_nb[sids_str == hsid]
        if len(rr) > 0:
            x0, y0 = float(rr["P_in"].iloc[0]), abs(float(rr["nb_didt_degyr"].iloc[0]))
            pts[hsid] = (x0, y0)
            ax.scatter([x0], [y0], s=hsz, facecolor=hcol, marker=hmk, edgecolor=OI_DARK, lw=0.6, zorder=hz)

    x34, y34 = pts["2334050846881528576"]
    ax.annotate("TIC 34040424\n(this work)", xy=(x34, y34), xytext=(45.5, 0.0018),
                fontsize=4.75, color=OI_DARK, va="bottom", ha="left", zorder=15,
                bbox=dict(boxstyle="round,pad=0.13", fc="white", ec=OI_GREEN, lw=0.75, alpha=0.96),
                arrowprops=dict(arrowstyle="->", color=OI_GREEN, lw=0.85, connectionstyle="arc3,rad=-0.16", zorder=14))

    zx0, zx1, zy0, zy1 = 37.5, 45.8, 0.295, 0.465
    rect = patches.Rectangle((zx0, zy0), zx1 - zx0, zy1 - zy0,
                             fill=False, edgecolor=OI_DARK, lw=0.85, ls="--", zorder=9)
    ax.add_patch(rect)
    ax.annotate("Zoom (b)", xy=(45.8, 0.465), xytext=(55.0, 14.0),
                fontsize=5.2, color=OI_DARK, va="center", ha="left", zorder=14,
                bbox=dict(boxstyle="round,pad=0.15", fc="white", ec=OI_SLATE, lw=0.55, alpha=0.96),
                arrowprops=dict(arrowstyle="->", color=OI_SLATE, lw=0.75, ls="--", connectionstyle="arc3,rad=0.10"))

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(*xlim_main)
    ax.set_ylim(*ylim_main)
    ax.set_xlabel("Inner Binary Period $P_{\\rm in}$ (d)", fontsize=7.2)
    ax.set_ylabel("Catalog-OAM $|di_{\\rm in}/dt|_{\\rm OAM}$\n[$\\mathrm{deg\\,yr^{-1}}$]", fontsize=6.7)
    ax.set_title("(a) Full Gaia DR4 OAM Sample (241/241 Integrated)", fontsize=6.9, pad=16.5)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.005), ncol=2, fontsize=5.15,
              framealpha=0.95, columnspacing=0.65, handletextpad=0.25, borderpad=0.22)

    m_zoom = (x_all >= zx0) & (x_all <= zx1) & (y_all >= zy0) & (y_all <= zy1)
    ax_z.scatter(df_nb.loc[m_zoom & (~m_test) & (~m_hl), "P_in"],
                 df_nb.loc[m_zoom & (~m_test) & (~m_hl), "nb_didt_degyr"].abs(),
                 s=11, color="#94a3b8", alpha=0.70, edgecolors="none", zorder=2)
    for hsid, hcol, hmk, hsz, hz in highlight_specs[1:]:
        x0, y0 = pts[hsid]
        ax_z.scatter([x0], [y0], s=hsz * 1.12, facecolor=hcol, marker=hmk, edgecolor=OI_DARK, lw=0.6, zorder=hz)

    ax_z.annotate("TIC 134100174 (prior, Rk 35)", xy=pts["5407740790666066816"],
                  xytext=(37.60, 0.474), fontsize=5.15, color=OI_DARK, va="center", ha="left",
                  bbox=dict(boxstyle="round,pad=0.14", fc="white", ec=RED_STAR, lw=0.6, alpha=0.96),
                  arrowprops=dict(arrowstyle="->", color=RED_STAR, lw=0.75))
    ax_z.annotate("TIC 162208751\n(known EB)", xy=pts["5376714217486454016"],
                  xytext=(43.15, 0.432), fontsize=5.15, color=OI_DARK, va="center", ha="left",
                  bbox=dict(boxstyle="round,pad=0.14", fc="white", ec=OI_PURPLE, lw=0.6, alpha=0.96),
                  arrowprops=dict(arrowstyle="->", color=OI_PURPLE, lw=0.75))
    ax_z.annotate("TIC 415469752 (known EB, unconf.)", xy=pts["2007620000826008320"],
                  xytext=(37.60, 0.302), fontsize=5.1, color=OI_DARK, va="bottom", ha="left",
                  bbox=dict(boxstyle="round,pad=0.14", fc="white", ec=OI_ORANGE, lw=0.6, alpha=0.96),
                  arrowprops=dict(arrowstyle="->", color=OI_ORANGE, lw=0.75))

    ax_z.set_xlim(37.4, 46.8)
    ax_z.set_ylim(0.285, 0.508)
    ax_z.set_xticks([38, 40, 42, 44, 46])
    ax_z.set_yticks([0.32, 0.38, 0.44, 0.50])
    ax_z.set_xlabel("Zoomed Inner Period $P_{\\rm in}$ (d)", fontsize=7.2)
    ax_z.set_ylabel("$|di_{\\rm in}/dt|_{\\rm OAM}$\n[$\\mathrm{deg\\,yr^{-1}}$]", fontsize=6.7)
    ax_z.set_title("(b) Zoomed 40$-$43 d Comparison Cluster", fontsize=6.9, pad=3.5)

    _save_pdf_and_png(fig, "fig5_survey_context")


def main():
    s6b = json.loads((PKG / "s6b_tpf_and_ld_eclipses.json").read_text())
    s6c_v22 = json.loads((PKG / "s6c_photodyn_converged_rtol1e12.json").read_text())
    ld_npz = np.load(PKG / "ld_eclipse_profiles_pdc.npz")
    df_lc = pd.read_parquet(LC_PATH)

    sol14 = json.loads((W14_PD / "joint_solution_rtol1e12.json").read_text())
    cm1 = json.loads((W14_CM1 / "codex_joint_16harps_solution.json").read_text())
    blind = json.loads((W14_PD / "stage1_blind_harps_results.json").read_text())
    curves14 = np.load(W14_PD / "joint_curves_rtol1e12.npz")
    spec_cut = np.load(W14_SPEC / "primary_forensics_cutouts.npz")
    sw2007_df = pd.read_csv(W14_PD / "superwasp_2007oct04_clean.csv")
    img_sum = json.loads((W14_IMG / "tic34040424_imaging_forensics_summary.json").read_text())
    data16 = eng.load_joint_dataset(use_all_agis_al=False, superwasp_mode="tamflux2_cons", harps_mode="16_all")

    build_fig1(s6b, ld_npz, df_lc)
    build_fig2(sol14, cm1, blind, curves14, spec_cut, data16)
    build_fig3(sol14, cm1, s6c_v22, curves14, sw2007_df)
    build_fig4(img_sum)
    build_fig5()


if __name__ == "__main__":
    main()
