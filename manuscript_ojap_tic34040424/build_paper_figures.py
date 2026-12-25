#!/usr/bin/env python3
"""Build all 3 publication-grade vector PDF figures for the TIC 34040424 OJAp paper.

Reads exclusively from the verified Wave 10A receipts, NPZ caches, and parquet inputs
without modifying any fitted parameters. Uses Okabe-Ito colorblind-safe palettes,
pure-white 4-sided boxed axes with inward ticks, and exact aastex631 print widths.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[3]
SURV = REPO / "code/wave10/tess_precessing_triples_survey"
PKG = SURV / "tic34040424_package"
LC_PATH = SURV / "tess_lcs/tic_34040424_spoc2min_homogeneous.parquet"
K2A0_PATH = REPO / "code/agy_gamma/staging/pv/NssOrbitalAlternativeValidationCriteriaK2A0__NssOrbitalAlternativeValidationCriteriaK2A0.parquet"
OUT_DIR = Path(__file__).resolve().parent

sys.path.insert(0, str(SURV))
import s6c_tic34040424_photodyn_fit as s6c_mod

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
    "font.size": 7.8,
    "axes.titlesize": 8.0,
    "axes.titleweight": "normal",
    "axes.labelsize": 7.8,
    "axes.linewidth": 0.75,
    "xtick.labelsize": 7.1,
    "ytick.labelsize": 7.1,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.top": True,
    "ytick.right": True,
    "xtick.minor.visible": True,
    "ytick.minor.visible": True,
    "legend.fontsize": 6.3,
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


def _save_pdf_and_png(fig: plt.Figure, stem: str):
    pdf_path = OUT_DIR / f"{stem}.pdf"
    png_path = OUT_DIR / f"_preview_{stem}.png"
    fig.savefig(pdf_path, bbox_inches="tight", pad_inches=0.04)
    fig.savefig(png_path, dpi=220, bbox_inches="tight", pad_inches=0.04)
    plt.close(fig)
    print(f"Saved {pdf_path.name} ({pdf_path.stat().st_size / 1024:.1f} KiB)")


def build_fig1(s6b: dict, ld_npz, df_lc: pd.DataFrame):
    """Figure 1 (7.0 x 4.95 in): TESS primaries, secondaries, TPF localization & S69 stamp."""
    fig, axes = plt.subplots(2, 2, figsize=(7.0, 4.95))
    fig.subplots_adjust(left=0.085, right=0.985, bottom=0.088, top=0.952, wspace=0.25, hspace=0.33)

    # --- Panel (a): 5 homogeneous 2-min SPOC primary transits + LD fits ---
    ax = axes[0, 0]
    secs = s6b["ld_primary_fits"]["pdc_free_ld"]["sectors"]
    for s in secs:
        sec = s["sector"]
        dt = ld_npz[f"s{sec}_dt"]
        fl = ld_npz[f"s{sec}_fl"]
        md = ld_npz[f"s{sec}_mod"]
        w40 = s["w40_raw"]["width_hr"]
        c = COLS5[sec]
        if sec == 96:
            ax.plot(dt, fl, ".", ms=1.4, alpha=0.38, color=c, rasterized=True)
            order = np.argsort(dt)
            dt_o, md_o = dt[order].copy(), md[order].copy()
            gaps = np.where(np.diff(dt_o) > 0.25)[0]
            for gi in gaps[::-1]:
                dt_o = np.insert(dt_o, gi + 1, np.nan)
                md_o = np.insert(md_o, gi + 1, np.nan)
            ax.plot(dt_o, md_o, ":", lw=1.45, color=c,
                    label=f"S{sec} ({s['year']:.1f}, gap): $b/R_1$={s['b_over_R1']:.2f}, $w_{{40}}$={w40:.2f} h")
        else:
            bx, by = _bin_curve(dt, fl, -5.8, 5.8, 70)
            ax.plot(bx, by, "-", lw=1.45, color=c, alpha=0.95,
                    label=f"S{sec} ({s['year']:.1f}): $b/R_1$={s['b_over_R1']:.2f}, $w_{{40}}$={w40:.2f} h")
            order = np.argsort(dt)
            ax.plot(dt[order], md[order], "--", lw=0.75, color=c, alpha=0.65)
    ax.axhline(-40.0, color=OI_SLATE, lw=0.7, ls=":")
    ax.text(5.58, -36.5, "40 ppt level", fontsize=6.0, color=OI_SLATE, ha="right")
    ax.axhline(0.0, color="#94a3b8", lw=0.6, ls="--")
    ax.set_xlim(-5.8, 5.8)
    ax.set_ylim(-148, 10)
    ax.set_xlabel("Time from Primary Mid-Transit (h)")
    ax.set_ylabel("Relative PDCSAP Flux (ppt)")
    ax.set_title("(a) 2-min SPOC Primary Transits and LD Fits ($\\chi^2_\\nu = 0.98$)")
    ax.legend(loc="lower center", fontsize=5.75, framealpha=0.94, handlelength=1.6, borderpad=0.35, labelspacing=0.22)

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
    ax.text(-3.95, 1.55, f"Mean = {sec_info['weighted_mean_depth_ppt']:.3f} $\\pm$ {sec_info['weighted_mean_err_ppt']:.3f} ppt ($\\chi^2$ = {sec_info['const_chi2_4dof']:.2f} / 4 dof)",
            fontsize=6.1, color=OI_DARK)
    ax.set_xlim(-4.1, 4.1)
    ax.set_ylim(-11.8, 2.7)
    ax.set_xlabel("Time from Secondary Mid-Occultation (h)")
    ax.set_ylabel("Relative PDCSAP Flux (ppt)")
    ax.set_title("(b) Periastron Secondary Occultations (Constant Calibrator)")
    ax.legend(loc="lower center", fontsize=5.35, framealpha=0.94, ncol=2, columnspacing=0.55, handlelength=1.05, handletextpad=0.35, borderpad=0.28, labelspacing=0.20)

    # --- Panel (c): Bryson-style TPF difference-image localization ---
    ax = axes[1, 0]
    tpf = s6b["tpf_difference_image_localization"]
    ax.axhline(0, color="#94a3b8", lw=0.65, ls="--")
    ax.axvline(0, color="#94a3b8", lw=0.65, ls="--")
    ax.add_patch(patches.Circle((0, 0), 13.34, fill=False, edgecolor=OI_VERM, lw=1.0, ls=":",
                                label="Nearest Gaia star (13.34\", $G$=21.01)"))
    st13 = [st for st in tpf["sec69_sec"]["stamp_stars"] if abs(st["sep_as"] - 13.34) < 0.5][0]
    ax.plot(st13["dra_as"], st13["ddec_as"], marker="^", ms=6.2, color=OI_VERM, mec=OI_DARK, mew=0.6, zorder=10)
    ax.annotate("13.34\" ($G$=21.01)\n$\\Delta\\chi^2$=+147 to +579",
                xy=(st13["dra_as"], st13["ddec_as"]), xytext=(-16.8, 2.2),
                fontsize=5.35, color="#9a3412",
                bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="none", alpha=0.88),
                arrowprops=dict(arrowstyle="->", color=OI_VERM, lw=0.8))

    for sec, mk in [(2, "o"), (69, "s"), (107, "D")]:
        ep = tpf[f"sec{sec}_pri"]["empirical_shifted_template_diff_minus_oot"]
        es = tpf[f"sec{sec}_sec"]["empirical_shifted_template_diff_minus_oot"]
        c = COLS5[sec]
        ax.errorbar(ep["dra_as"], ep["ddec_as"],
                    xerr=ep["adopted_internal_1sig_ra_dec"][0], yerr=ep["adopted_internal_1sig_ra_dec"][1],
                    fmt=mk, ms=4.5, color=c, mec=OI_DARK, mew=0.5, capsize=1.8, elinewidth=0.9, zorder=11,
                    label=f"S{sec} PRI: $r$={ep['r_as']:.2f}\" (3$\\sigma$<{ep['internal_radial_3sig_UL_as']:.2f}\")")
        ax.errorbar(es["dra_as"], es["ddec_as"],
                    xerr=es["adopted_internal_1sig_ra_dec"][0], yerr=es["adopted_internal_1sig_ra_dec"][1],
                    fmt=mk, ms=4.5, mfc="white", mec=c, mew=1.2, ecolor=c, capsize=1.8, elinewidth=0.9, zorder=9,
                    label=f"S{sec} SEC: $r$={es['r_as']:.2f}\" (CCD {tpf[f'sec{sec}_sec']['ccd']})")
    ax.plot(0, 0, marker="*", ms=8.5, color="#facc15", mec=OI_DARK, mew=0.5, zorder=12, label="TIC 34040424 (OOT)")
    ax.text(0.03, 0.03,
            "SEC offset rotates ~110 deg (CCD 2 -> 4)\nsupporting ~0.1 px detector systematic;\n65.36\" ($G$=16.26) $\\Delta\\chi^2$=+197 to +784",
            transform=ax.transAxes, va="bottom", ha="left", fontsize=5.35,
            bbox=dict(boxstyle="round,pad=0.20", fc="#f8fafc", ec="#94a3b8", lw=0.6, alpha=0.95))
    ax.set_xlim(-18.2, 21.8)
    ax.set_ylim(-15.5, 16.5)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("Differential $\\Delta\\alpha^*$ (Diff $-$ Clean OOT) [arcsec]")
    ax.set_ylabel("Differential $\\Delta\\delta$ (Diff $-$ Clean OOT) [arcsec]")
    ax.set_title("(c) TPF Shifted-Template Localization (S2, S69, S107)")
    ax.legend(loc="upper right", fontsize=5.15, framealpha=0.94, handlelength=1.0, borderpad=0.25, labelspacing=0.16)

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
    # Draw SPOC photometric aperture boundary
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
    # Mark Gaia target & nearest resolved neighbors inside stamp
    ax.plot(xg, yg, marker="*", ms=9.0, color="#facc15", mec=OI_DARK, mew=0.55, zorder=10, label="Gaia DR4 target")
    ax.plot(xd, yd, marker="+", ms=7.0, color="#fb7185", mew=1.3, zorder=11, label="Diff-img fit ($r$=0.065\")")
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
    cb.ax.tick_params(labelsize=6.3, direction="out")
    cb.set_label("Diff. Flux ($\\mathrm{e^-\\,s^{-1}}$)", fontsize=6.6)
    ax.set_xlim(0.5, 8.5)
    ax.set_ylim(0.5, 8.5)
    ax.set_xlabel("TESS Column Offset (px; 21.0\"/px)")
    ax.set_ylabel("TESS Row Offset (px)")
    ax.set_title("(d) Sector 69 Primary Difference Image (SPOC Aperture)")
    ax.legend(loc="lower right", fontsize=5.55, framealpha=0.90, handlelength=1.1, borderpad=0.28, labelspacing=0.2)

    _save_pdf_and_png(fig, "fig1_tess_eclipses_and_tpf")


def build_fig2(s6b: dict, s6c: dict, pd_npz, k2_post: np.ndarray):
    """Figure 2 (7.0 x 5.25 in): Simultaneous 3-body photodynamical fit across all data channels."""
    fig = plt.figure(figsize=(7.0, 5.25))
    gs = GridSpec(2, 2, figure=fig, left=0.085, right=0.915, bottom=0.085, top=0.952, wspace=0.33, hspace=0.33)

    # --- Panel (a): 3-body impact parameter b/R1 & inclination i_in(t) ---
    ax = fig.add_subplot(gs[0, 0])
    yrs = pd_npz["yrs"]
    m = (yrs >= 2017.5) & (yrs <= 2035.5)
    ax.plot(yrs[m], pd_npz["b_pri"][m], color=OI_VERM, lw=1.6, label="$b_{\\rm pri}(t)/R_1$")
    ax.plot(yrs[m], pd_npz["b_sec"][m], color=OI_BLUE, lw=1.2, ls="--", label="$b_{\\rm sec}(t)/R_1$")
    k_rad = s6b["ld_primary_fits"]["pdc_free_ld"]["k_R2_over_R1"]
    ax.axhline(1.0 + k_rad, color=OI_SLATE, lw=0.9, ls=":", label=f"Limit $1+k={1+k_rad:.3f}$")
    for s in s6b["ld_primary_fits"]["pdc_free_ld"]["sectors"]:
        err_b = max(float(s.get("b_over_R1_err_total", s["b_over_R1_err"])), 0.018)
        ax.errorbar(s["year"], s["b_over_R1"], yerr=err_b, fmt="o", ms=4.8,
                    color=COLS5[s["sector"]], mec=OI_DARK, mew=0.55, elinewidth=0.9, capsize=1.5, zorder=10)
    ev = s6c["evolution_summary"]
    c90 = ev["instantaneous_90deg_crossings_2024"]
    ax.axvspan(min(c90), max(c90), color=OI_GREEN, alpha=0.18)
    ax.axvline(float(np.median(c90)), color=OI_GREEN, lw=0.95, ls="-.",
               label="Inferred 90$^\\circ$ roots (2024.60-2024.78)")

    ax2 = ax.twinx()
    ax2.grid(False)
    ax2.plot(yrs[m], pd_npz["i_in"][m], color=OI_GREEN, lw=1.15, alpha=0.72, label="$i_{\\rm in}(t)$ [right]")
    ax2.axhline(90.0, color=OI_GREEN, lw=0.6, ls=":", alpha=0.55)
    ax2.set_ylabel("Inner Inclination $i_{\\rm in}$ (deg)", color=OI_GREEN, fontsize=7.4)
    ax2.tick_params(axis="y", labelcolor=OI_GREEN, labelsize=6.9, direction="in")
    ax2.set_ylim(87.3, 93.1)

    ax.annotate("Conditional nominal:\nPRI late 2028 (Nov-Dec)\nSEC <1 ppt after Feb 2031", xy=(2028.94, 1.270), xytext=(2028.20, 0.24),
                fontsize=5.15, color=OI_DARK,
                arrowprops=dict(arrowstyle="->", color=OI_DARK, lw=0.75, connectionstyle="arc3,rad=-0.12"),
                bbox=dict(boxstyle="round,pad=0.2", fc="#fff7ed", ec=OI_ORANGE, lw=0.6))
    ax.set_xlim(2017.5, 2035.5)
    ax.set_xticks([2018, 2021, 2024, 2027, 2030, 2033])
    ax.set_ylim(0.0, 1.88)
    ax.set_xlabel("Calendar Year (TDB)")
    ax.set_ylabel("Impact Parameter $b/R_1$")
    ax.set_title("(a) 3-Body Geometry Fit and Turn-Off Forecast")
    l1, lb1 = ax.get_legend_handles_labels()
    l2, lb2 = ax2.get_legend_handles_labels()
    ax.legend(l1 + l2, lb1 + lb2, loc="upper left", fontsize=5.55, framealpha=0.93, handlelength=1.4, borderpad=0.3, labelspacing=0.2)

    # --- Panel (b): Dynamical ETVs (full unclipped range) + eclipse separation shift ---
    ax = fig.add_subplot(gs[0, 1])
    aps = s6b["ephemeris_and_apsidal"]["apsidal_table"]
    yrs_obs = np.array([x["year"] for x in aps])
    oc_p_obs = np.array([x["oc_pri_min"] for x in aps])
    oc_s_obs = np.array([x["oc_sec_min"] for x in aps])
    dt_sp_obs = np.array([x["dt_sec_minus_pri_d"] for x in aps])

    ax.plot(pd_npz["etv_yr"], pd_npz["etv_oc_min"], "-", color=OI_VERM, lw=0.95, alpha=0.80,
            label="DOP853 ($10^{-12}$) PRI ETV model")
    ax.plot(yrs_obs, oc_p_obs, "o", ms=5.0, color=OI_VERM, mec=OI_DARK, mew=0.55, zorder=10,
            label=f"Obs. PRI $O-C$ ({s6c['best_fit']['pri_rms_min']:.2f} min RMS)")
    ax.plot(yrs_obs, oc_s_obs, "s", ms=4.5, color=OI_BLUE, mec=OI_DARK, mew=0.55, zorder=10,
            label=f"Obs. SEC $O-C$ ({s6c['best_fit']['sec_rms_min']:.2f} min RMS)")
    ax.axhline(0.0, color="#94a3b8", lw=0.6, ls="--")

    ax2 = ax.twinx()
    ax2.grid(False)
    ax2.plot(yrs_obs, dt_sp_obs, "D--", ms=4.4, color=OI_GREEN, lw=1.25, mec=OI_DARK, mew=0.5,
             label="$(t_{\\rm sec}-t_{\\rm pri})\\,\\mathrm{mod}\\,P$ [right]")
    ax2.set_ylabel("$(t_{\\rm sec}-t_{\\rm pri})\\,\\mathrm{mod}\\,20.8561399\\,\\mathrm{d}$ (d)", color=OI_GREEN, fontsize=7.0)
    ax2.tick_params(axis="y", labelcolor=OI_GREEN, labelsize=6.9, direction="in")
    ax2.set_ylim(10.12, 12.22)

    etv_rng = ev["etv_model_min_max_min"]
    ax.text(0.03, 0.96,
            f"+1.217 d (+29.2 h) shift\nMean $d\\omega_1/dt = +{ev['mean_dw1_dt_s2_to_s107_deg_per_yr']:.3f}^\\circ\\,\\mathrm{{yr}}^{{-1}}$\nModel ETV: [$-${abs(etv_rng[0]):.1f}, +{etv_rng[1]:.1f}] min",
            transform=ax.transAxes, va="top", ha="left", fontsize=5.75,
            bbox=dict(boxstyle="round,pad=0.22", fc="#f0fdf4", ec=OI_GREEN, lw=0.6, alpha=0.94))
    ax.set_xlim(2018.0, 2027.4)
    ax.set_ylim(-152, 74)
    ax.set_xlabel("Calendar Year (TDB)")
    ax.set_ylabel("Eclipse Timing Variation $O-C$ (min)")
    ax.set_title("(b) Dynamical ETVs and Eclipse Separation Shift")
    l1, lb1 = ax.get_legend_handles_labels()
    l2, lb2 = ax2.get_legend_handles_labels()
    ax.legend(l1 + l2, lb1 + lb2, loc="lower left", fontsize=5.45, framealpha=0.94, handlelength=1.4, borderpad=0.28, labelspacing=0.18)

    # --- Panel (c): Gaia DR4 SB1SB1 RV Residuals (top) and OAM AL Residuals (bottom) ---
    sub_gs = GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[1, 0], height_ratios=[1.05, 1.0], hspace=0.14)
    ax_rv = fig.add_subplot(sub_gs[0])
    ax_al = fig.add_subplot(sub_gs[1], sharex=ax_rv)

    data = s6c_mod.load_all_data(use_all_agis_al=False)
    p_vec = np.array(s6c["best_fit"]["p_vec_float64"], dtype=float)
    jit_mle = float(s6c["rv_jit_mle_kms"])
    _, det = s6c_mod.eval_model(p_vec, data, rv_jit=jit_mle, geom_mode="cross_up", rtol=1e-12, atol=1e-14, return_detail=True)
    assert abs(det["chi2_data"] - s6c["best_fit"]["chi2_data"]) < 1e-4

    t_min = float(min(data["t_al"].min(), data["t_rv"].min()) - 15.0)
    t_max = float(max(data["t_al"].max(), data["t_rv"].max()) + 15.0)
    sol_b, sol_f, m1, m2, m3, _ = s6c_mod.integrate_window(p_vec, t_min, t_max, rtol=1e-12, atol=1e-14)

    def _eval_Y(ta):
        Y = np.zeros((18, len(ta)))
        ng = ta < 0.0
        if np.any(ng):
            Y[:, ng] = sol_b.sol(ta[ng])
        if np.any(~ng):
            Y[:, ~ng] = sol_f.sol(ta[~ng])
        return Y

    gamma = float(det["gamma_kms"])
    Y_rv = _eval_Y(data["t_rv"])
    res_rv = data["v_rv"] - (Y_rv[11] * s6c_mod.AU_PER_DAY_TO_KMS + gamma)
    Y_oos = _eval_Y(data["t_rv_oos"])
    res_oos = data["v_rv_oos"] - (Y_oos[11] * s6c_mod.AU_PER_DAY_TO_KMS + gamma)
    assert abs(np.std(res_rv) - det["rv_rms_kms"]) < 2e-3

    yr_rv = 2017.5 + data["t_rv"] / 365.25
    yr_oos = 2017.5 + data["t_rv_oos"] / 365.25
    ax_rv.axhline(0.0, color="#94a3b8", lw=0.65, ls="--")
    ax_rv.errorbar(yr_rv, res_rv, yerr=data["e_rv_raw"], fmt="o", ms=3.0,
                   color=OI_BLUE, mec=OI_DARK, mew=0.35, elinewidth=0.65, capsize=1.1, zorder=6,
                   label=f"SB1SB1 ($N$=36; RMS {det['rv_rms_kms']:.2f} km/s, $\\chi^2$={det['chi2_rv']:.1f})")
    ax_rv.errorbar(yr_oos, res_oos, yerr=data["e_rv_oos"], fmt="^", ms=3.5,
                   color=OI_ORANGE, mec=OI_DARK, mew=0.4, elinewidth=0.65, capsize=1.1, zorder=7,
                   label=f"Held-out ($N$=5; RMS {det['rv_oos_5_rms_kms']:.2f} km/s)")
    ax_rv.set_ylabel("RV Res. ($\\mathrm{km\\,s^{-1}}$)", fontsize=7.2)
    ax_rv.set_ylim(-4.6, 7.2)
    ax_rv.tick_params(labelbottom=False)
    ax_rv.set_title("(c) Gaia DR4 Radial-Velocity and AL Astrometric Residuals")
    ax_rv.legend(loc="upper left", fontsize=5.25, framealpha=0.93, ncol=1, handlelength=1.0, borderpad=0.22, labelspacing=0.15)

    # AL residuals (exact reproduction of hard-constrained astrometric solve)
    Y_al = _eval_Y(data["t_al"])
    m12, mtot = m1 + m2, m1 + m2 + m3
    r_in_al = Y_al[3:6] - Y_al[0:3]
    r_12_al = (m1 * Y_al[0:3] + m2 * Y_al[3:6]) / m12
    r_out_al = Y_al[6:9] - r_12_al
    u_out = (-r_out_al[1]) * data["sp"] + (-r_out_al[0]) * data["cp"]
    u_in = (-r_in_al[1]) * data["sp"] + (-r_in_al[0]) * data["cp"]
    t_yr_al = data["t_al"] / 365.25
    zp = float(data["zp_bias"])
    q_out, q_in = m3 / mtot, m2 / m12
    col_plx = data["pial"] + q_out * u_out + q_in * u_in
    col_F3 = -u_out - q_in * u_in
    col_F2 = -u_in
    # Reconstruct linear solution at active boundary f2=0
    X_sub = np.column_stack([data["sp"], data["cp"], data["sp"] * t_yr_al, data["cp"] * t_yr_al, col_plx, col_F3])
    y_adj = data["y_al"] + zp * (q_out * u_out + q_in * u_in)
    sw = 1.0 / data["e_al"]
    bf6 = np.linalg.lstsq(X_sub * sw[:, None], y_adj * sw, rcond=None)[0]
    res_al_uas = (y_adj - X_sub @ bf6) * 1000.0
    err_al_uas = data["e_al"] * 1000.0
    yr_al = 2017.5 + data["t_al"] / 365.25
    assert abs(np.std(res_al_uas) / 1000.0 - det["al_rms_mas"]) < 2e-4

    ax_al.axhline(0.0, color="#94a3b8", lw=0.65, ls="--")
    ax_al.errorbar(yr_al, res_al_uas, yerr=err_al_uas, fmt="o", ms=2.6,
                   color=OI_GREEN, mec=OI_DARK, mew=0.3, elinewidth=0.6, capsize=1.0, zorder=5)
    ax_al.text(0.03, 0.93, f"OAM AL ($N$=68): RMS = {det['al_rms_mas']*1000:.1f} $\\mu$as ($\\chi^2$ = {det['chi2_al']:.1f})",
               transform=ax_al.transAxes, va="top", ha="left", fontsize=5.5,
               bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="#cbd5e1", lw=0.5, alpha=0.94))
    ax_al.set_ylim(-145, 205)
    ax_al.set_xlim(2014.4, 2020.2)
    ax_al.set_xlabel("Calendar Year (TDB)")
    ax_al.set_ylabel("AL Res. ($\\mu$as)", fontsize=7.3)

    # --- Panel (d): Gaia DR4 K2A0 Mutual-Inclination Posterior vs Joint Fit & Branches ---
    ax = fig.add_subplot(gs[1, 1])
    bins = np.arange(len(k2_post)) + 0.5
    ax.bar(bins, k2_post, width=1.0, color=OI_BLUE, alpha=0.72, edgecolor="none",
           label="Gaia DR4 K2A0 posterior (row 719)")
    ax.axvline(90.0, color=OI_SLATE, lw=0.9, ls="--")
    im = s6c["best_fit"]["i_mut_deg"]
    im_e = s6c["param_1sig_calibrated"]["i_mut_deg"]
    ax.axvline(im, color=OI_VERM, lw=1.65, label=f"Joint fit: $i_{{\\rm mut}} = {im:.2f}^\\circ \\pm {im_e:.2f}^\\circ$")
    ax.axvspan(max(0, im - im_e), im + im_e, color=OI_VERM, alpha=0.22)

    br = s6c["all_branch_comparison"]
    p_pro = float(np.sum(k2_post[:90]) * 100.0)
    ret_min = min(br["M1_ret_flip_in"]["delta_neg2lnL_penalized_vs_best"],
                  br["M2_ret_flip_out"]["delta_neg2lnL_penalized_vs_best"])
    txt = (
        f"Gaia K2A0 (shared Gaia data):\n"
        f"  $\\Delta$BIC(K1$-$K2) = 65.32, mode 14$^\\circ$-15$^\\circ$\n"
        f"  $P$(prograde) = {p_pro:.2f}%\n"
        f"Retained branches ($10^{{-12}}$, $f_2,f_3 \\leq 0.15$):\n"
        f"  M3 cross (pref): $\\chi^2_d$={det['chi2_data']:.2f} ($\\chi^2_\\nu$={det['red_chi2_nominal']:.2f})\n"
        f"  M3 nocross >90$^\\circ$: $\\Delta(-2\\ln\\mathcal{{L}}_{{\\rm pen}})$=+{br['M3_pro_nocross_gt90']['delta_neg2lnL_penalized_vs_best']:.1f}\n"
        f"  M0 opp. quad: +{br['M0_pro_nominal']['delta_neg2lnL_penalized_vs_best']:.1f}\n"
        f"  M3 cross down: +{br['M3_pro_cross_gt90']['delta_neg2lnL_penalized_vs_best']:.1f}\n"
        f"  M3 nocross <90$^\\circ$: +{br['M3_pro_nocross_lt90']['delta_neg2lnL_penalized_vs_best']:.1f}\n"
        f"  Retrograde (M1/M2): $\\geq$+{ret_min:.1f}"
    )
    ax.text(0.97, 0.74, txt, transform=ax.transAxes, va="top", ha="right", fontsize=5.45,
            bbox=dict(boxstyle="round,pad=0.24", fc="#f8fafc", ec="#94a3b8", lw=0.6, alpha=0.95))
    ax.set_xlim(0, 180)
    ax.set_ylim(0, max(k2_post) * 1.46)
    ax.set_xlabel("Mutual Inclination $i_{\\rm mut}$ (deg; 180 bins of 1$^\\circ$)")
    ax.set_ylabel("K2A0 Posterior Probability")
    ax.set_title("(d) Gaia K2A0 Posterior vs. Dynamical Branch Comparison")
    ax.legend(loc="upper right", fontsize=5.8, framealpha=0.94, handlelength=1.4, borderpad=0.3, labelspacing=0.2)

    _save_pdf_and_png(fig, "fig2_photodyn_solution")


def build_fig3():
    """Figure 3 (3.35 x 2.35 in, single column): Gaia DR4 2,549-triple survey context."""
    fig, ax = plt.subplots(figsize=(3.35, 2.35))
    df_nb = pd.read_parquet(SURV / "oam_nbody_ranked_candidates.parquet")
    s3 = json.loads((SURV / "s3_eclipse_evolution_results.json").read_text())
    tested_sids = {str(r["source_id"]) for r in s3["results"]}
    sids_str = df_nb["source_id"].astype(str)
    m_test = sids_str.isin(tested_sids)

    ax.scatter(df_nb.loc[~m_test, "P_in"], df_nb.loc[~m_test, "nb_didt_degyr"].abs(),
               s=10, color="#cbd5e1", alpha=0.85, edgecolors="none",
               label=f"Integrated OAM ($N$={len(df_nb)})", zorder=2)
    ax.scatter(df_nb.loc[m_test, "P_in"], df_nb.loc[m_test, "nb_didt_degyr"].abs(),
               s=22, color=OI_BLUE, edgecolor=OI_DARK, lw=0.45,
               label=f"TESS-vetted ($N$={int(m_test.sum())})", zorder=5)

    highlights = [
        ("2334050846881528576", "TIC 34040424\n(this work)", OI_GREEN, "D", 44, (-52, -30)),
        ("5407740790666066816", "TIC 134100174\n(turn-off)", OI_VERM, "*", 95, (-84, 14)),
        ("2007620000826008320", "TIC 415469752\n(crowded cand.)", OI_ORANGE, "s", 38, (-4, -36)),
        ("5376714217486454016", "TIC 162208751\n(known EB)", OI_PURPLE, "^", 40, (6, 40)),
    ]
    for hsid, hlbl, hcol, hmk, hsz, offs in highlights:
        rr = df_nb[sids_str == hsid]
        if len(rr) > 0:
            x0, y0 = float(rr["P_in"].iloc[0]), abs(float(rr["nb_didt_degyr"].iloc[0]))
            ax.scatter([x0], [y0], s=hsz, color=hcol, marker=hmk, edgecolor=OI_DARK, lw=0.65, zorder=10)
            ax.annotate(hlbl, xy=(x0, y0), xytext=offs, textcoords="offset points",
                        fontsize=5.8, color=OI_DARK, zorder=15,
                        bbox=dict(boxstyle="round,pad=0.18", fc="white", ec=hcol, lw=0.75, alpha=0.95),
                        arrowprops=dict(arrowstyle="->", color=hcol, lw=0.8, zorder=14))

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(2.6, 135)
    ax.set_ylim(0.015, 32)
    ax.set_xlabel("Inner Binary Period $P_{\\rm in}$ (d)")
    ax.set_ylabel("N-Body Precession Rate $|di_{\\rm in}/dt|$ ($\\mathrm{deg\\,yr^{-1}}$)")
    ax.set_title("Gaia DR4 OAM Precession Survey ($2{,}549$ Screened)", fontsize=7.6)
    ax.legend(loc="upper left", fontsize=5.8, framealpha=0.94, borderpad=0.3, handletextpad=0.3)

    _save_pdf_and_png(fig, "fig3_survey_context")


def main():
    s6b = json.loads((PKG / "s6b_tpf_and_ld_eclipses.json").read_text())
    s6c = json.loads((PKG / "s6c_photodyn_converged_rtol1e12.json").read_text())
    ld_npz = np.load(PKG / "ld_eclipse_profiles_pdc.npz")
    pd_npz = np.load(PKG / "tic34040424_photodyn_curves_rtol1e12.npz")
    df_lc = pd.read_parquet(LC_PATH)
    k2 = pd.read_parquet(K2A0_PATH)
    k2_row = k2[k2["source_id"].astype(str) == "2334050846881528576"].iloc[0]
    k2_post = np.asarray(k2_row["mutual_inclination_posterior"], dtype=float)

    build_fig1(s6b, ld_npz, df_lc)
    build_fig2(s6b, s6c, pd_npz, k2_post)
    build_fig3()


if __name__ == "__main__":
    main()
