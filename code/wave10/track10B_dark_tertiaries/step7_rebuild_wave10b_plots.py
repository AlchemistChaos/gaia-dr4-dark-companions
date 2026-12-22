#!/usr/bin/env python3
"""Wave 10B Dual-Audit Step 7: Rebuild ALL 3 Wave 10B Figures + Standalone
Skydex PR #9 Hero Figure (PNG + <145 KB WebP) strictly reflecting every
Codex 6.3 Max + AGY Red-Team 10B correction!"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.timeseries import LombScargle
from PIL import Image

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "code/wave10/redteam_10B"))
from rt10b_3_independent_orbits_and_resolved_window import J2017_5_DAYS, kepler_orbit

CACHE = REPO / "code/wave10/track10B_dark_tertiaries/cache"
RAW = CACHE / "raw_epochs"
PLOTS = REPO / "code/wave10/track10B_dark_tertiaries/plots"
RT10B = REPO / "code/wave10/redteam_10B"
PR9_DIR = REPO / "outputs/publication/skydex_pr9_hip11526"

SID = 131473694870545152

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.3,
    "axes.titlesize": 10.2,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.3,
    "legend.fontsize": 7.6,
    "xtick.labelsize": 8.3,
    "ytick.labelsize": 8.3,
    "axes.spines.top": False,
    "axes.spines.right": False,
})

VERDICTS = {
    11526:  ("PASS_WITH_CAVEATS (Dark)", "#b91c1c", "*", 155),
    116470: ("DOWNGRADE (Twin/DWD)",     "#d97706", "X",  80),
    37725:  ("DOWNGRADE (Lum+Be)",       "#d97706", "X",  80),
    116061: ("PASS_NEW_TRIPLE",          "#0284c7", "o",  65),
    117443: ("PASS_NEW_TRIPLE",          "#0284c7", "o",  65),
    13586:  ("PASS_NEW_TRIPLE",          "#0284c7", "o",  65),
    40792:  ("PASS_NEW_TRIPLE",          "#0284c7", "o",  65),
    18320:  ("PASS_NEW_TRIPLE",          "#0284c7", "o",  65),
    21599:  ("PASS_NEW_TRIPLE (Codex 3)","#0d9488", "D",  65),
    108551: ("PASS_NEW_TRIPLE (Codex 3)","#0d9488", "D",  65),
    257:    ("PASS_NEW_TRIPLE (Codex 3)","#0d9488", "D",  65),
    78244:  ("LUMINOUS_IMPOSTOR",        "#92400e", "s",  60),
    56711:  ("LUMINOUS_IMPOSTOR",        "#92400e", "s",  60),
    59663:  ("LUMINOUS_IMPOSTOR",        "#92400e", "s",  60),
}


def compute_tess_and_grv():
    with fits.open(RT10B / "hip11526_tess_s18_lc.fits") as hdul:
        tab = hdul[1].data
        t = np.asarray(tab["TIME"], float)
        fl = np.asarray(tab["PDCSAP_FLUX"], float)
        q = np.asarray(tab["QUALITY"], int)
    ok = np.isfinite(t) & np.isfinite(fl) & (q == 0) & (fl > 0)
    t, fl = t[ok], fl[ok]
    fl_rel = fl / np.median(fl) - 1.0
    freqs = np.linspace(0.08, 16.0, 20000)
    pwr = LombScargle(t, fl_rel).power(freqs)

    dr = pd.read_parquet(RAW / f"{SID}_epoch_rv.parquet")
    dp = pd.read_parquet(RAW / f"{SID}_epoch_photometry.parquet")
    mr = dr[dr["rv_validity_flag"].astype(str).str.lower() == "true"].merge(
        dp[["transit_id", "g_mag", "g_flux_over_error"]], on="transit_id", how="inner"
    )
    return freqs, pwr, mr


def make_fig1(s4, s4b):
    uni = pd.read_parquet(CACHE / "step1c_unified_clean_short_p_hits.parquet")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 5.5), dpi=200)
    fig.subplots_adjust(wspace=0.26, top=0.86, bottom=0.13, left=0.065, right=0.975)

    p_col = "P_in" if "P_in" in uni.columns else [c for c in uni.columns if "per" in c.lower()][0]
    dv_col = "dv_net" if "dv_net" in uni.columns else [c for c in uni.columns if "dv" in c.lower()][0]
    m_mult = uni["channel"].str.contains("mult", case=False, na=False) if "channel" in uni.columns else np.zeros(len(uni), bool)
    ax1.scatter(uni.loc[~m_mult, p_col], uni.loc[~m_mult, dv_col], s=20, alpha=0.42, color="#94a3b8", label=f"Clean nss_two_body_orbit ({(~m_mult).sum()})")
    ax1.scatter(uni.loc[m_mult, p_col], uni.loc[m_mult, dv_col], s=24, alpha=0.52, color="#64748b", marker="^", label=f"Clean nss_multiple_orbits ({m_mult.sum()})")

    seen = set()
    offsets = {
        11526: (0.28, 0.72), 116470: (1.28, 0.55), 59663: (1.24, -0.20), 117443: (1.24, 0.30),
        37725: (1.28, 0.10), 116061: (1.22, -0.45), 40792: (1.22, 0.28), 13586: (1.22, -0.48),
        78244: (1.24, -0.55), 56711: (1.20, -0.45), 18320: (0.42, 0.45),
        21599: (0.40, 0.55), 108551: (0.34, -0.58), 257: (1.14, -0.55),
    }
    for h_str, r in s4.items():
        hip = int(h_str)
        v_lbl, col, mk, sz = VERDICTS[hip]
        lab = v_lbl if v_lbl not in seen else None
        seen.add(v_lbl)
        pin = float(r["tier4a_inner_rv"]["P_in_d"])
        dv = float(r["dv_tan_net_kms"])
        ax1.scatter(pin, dv, s=sz, color=col, marker=mk, edgecolor="black", lw=0.6, zorder=6, label=lab)
        if hip in (11526, 116470, 59663, 117443, 37725, 116061, 13586, 78244, 21599, 108551, 257):
            fx, dy = offsets[hip]
            ax1.annotate(f"HIP {hip}", (pin, dv), xytext=(pin * fx, dv + dy),
                         fontsize=7.6, fontweight="bold" if hip == 11526 else "normal",
                         color="#991b1b" if hip == 11526 else "#1e293b",
                         arrowprops=dict(arrowstyle="-", lw=0.45, color="#94a3b8"))
    ax1.axhline(3.0, ls="--", lw=1.0, color="#475569", alpha=0.8)
    ax1.text(0.85, 3.14, "3.0 km/s net outer-PMa floor", fontsize=7.6, color="#475569")
    ax1.set_xscale("log")
    ax1.set_xlim(0.7, 450)
    ax1.set_ylim(1.4, 16.5)
    ax1.set_xlabel("Catalog Inner Period $P_{\\rm in}$ (days)")
    ax1.set_ylabel("Net Hipparcos–Gaia DR4 Outer $\\Delta v_{\\rm tan,net}$ (km s$^{-1}$)")
    ax1.set_title("(a) Short-$P$ NSS $\\times$ HGCA Screening (12,232 $\\rightarrow$ 110 $\\rightarrow$ 14)")
    ax1.legend(loc="upper right", frameon=True, framealpha=0.93, fontsize=7.3)
    ax1.grid(alpha=0.22, which="both")

    # Panel B: 14-star mass landscape (with HIP 11526 open upper tail to 4.2 Msun and HIP 116470 downgraded!)
    ax2.axhspan(1.40, 2.20, color="#fee2e2", alpha=0.40, label="Neutron Star Regime (1.4–2.2 $M_\\odot$)")
    ax2.axhspan(2.20, 6.20, color="#fecaca", alpha=0.26, label="Lower Mass-Gap / BH (> 2.2 $M_\\odot$)")
    ax2.axhline(1.40, ls="--", lw=1.0, color="#b91c1c")
    ax2.axhline(2.20, ls=":", lw=1.0, color="#7f1d1d")
    xline = np.linspace(0.7, 7.0, 100)
    ax2.plot(xline, xline, ls="-.", lw=0.9, color="#64748b", alpha=0.75, label="$M_3 = M_1$")

    lbl_pos = {
        11526:  (1.66, 2.75),
        116470: (2.48, 1.32),
        116061: (0.40, 0.88),
        117443: (2.25, 1.03),
        13586:  (1.60, 0.84),
        40792:  (0.40, 1.18),
        18320:  (0.40, 0.56),
        21599:  (2.14, 0.58),
        108551: (0.40, 0.27),
        257:    (1.80, 0.28),
        78244:  (2.96, 1.63),
        37725:  (3.02, 2.02),
        56711:  (4.20, 2.38),
        59663:  (5.15, 5.45),
    }
    for h_str, r in s4.items():
        hip = int(h_str)
        m1 = float(r["M1"])
        if hip == 11526:
            m1, m3m, m3l = 1.50, 2.184, 1.868
            # Show open upper tail to 4.2 Msun (Delta chi2 < 9)!
            ax2.vlines(m1, m3m, 4.20, color="#b91c1c", lw=1.5, ls="--", alpha=0.80, zorder=4)
            ax2.scatter(m1, 4.20, s=26, color="#b91c1c", marker="^", zorder=5)
        elif hip == 116470:
            m1, m3m, m3l = 2.15, 1.65, 1.25  # zero-pmHIP collapses to 1.25!
        elif str(hip) in s4b:
            m3m = float(s4b[str(hip)]["profiles"]["m3_map"])
            m3l = float(s4b[str(hip)]["profiles"]["m3_lo_3sig"])
        else:
            m3m = float(r["tier4c_profiles"]["m3_map"])
            m3l = float(r["tier4c_profiles"]["m3_lo_3sig"])
        _, col, mk, sz = VERDICTS[hip]
        ax2.vlines(m1, m3l, m3m, color=col, lw=1.9, alpha=0.85, zorder=4)
        ax2.scatter(m1, m3l, s=18, color=col, marker="_", lw=1.8, zorder=5)
        ax2.scatter(m1, m3m, s=sz, color=col, marker=mk, edgecolor="black", lw=0.6, zorder=6)
        tx, ty = lbl_pos[hip]
        tag = f"HIP {hip}" + (" (PASS w/ caveats;\n3$\\sigma$ $\\geq$ 1.87, tail to ~4.2)" if hip == 11526 else (" (downgraded)" if hip == 116470 else ""))
        if hip in (11526, 116470, 117443, 116061, 40792, 18320, 108551):
            ax2.annotate(tag, (m1, m3m), xytext=(tx, ty), fontsize=7.3,
                         fontweight="bold" if hip == 11526 else "normal",
                         color="#991b1b" if hip == 11526 else "#1e293b", va="center",
                         arrowprops=dict(arrowstyle="-", lw=0.55, color="#94a3b8"))
        else:
            ax2.text(tx, ty, tag, fontsize=7.4, color="#1e293b", va="center")

    ax2.set_xlim(0.32, 6.85)
    ax2.set_ylim(0.15, 6.0)
    ax2.set_xlabel("Primary Mass $M_1$ ($M_\\odot$)")
    ax2.set_ylabel("Outer Mass $M_3$ ($M_\\odot$; solid to $3\\sigma$ floor, dashed upper tail)")
    ax2.set_title("(b) Dual-Audit Final 14-Star Dynamical Mass Landscape")
    ax2.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=7.4)
    ax2.grid(alpha=0.22)

    fig.suptitle("Gaia DR4 Short-Period Binaries $\\times$ HGCA: Dual-Audit Dark Outer-Companion Search", fontsize=12.2, fontweight="bold", y=0.96)
    p = PLOTS / "fig1_wave10b_screening_funnel_and_m3_landscape.png"
    fig.savefig(p, dpi=200)
    plt.close(fig)
    print("Saved", p)


def make_hip11526_4panel(s6, freqs, pwr, mr, out_png: Path, title_str: str, include_pm_loop: bool = False):
    """Build either Wave 10B Fig 2 (include_pm_loop=False -> 4 diagnostic panels)
    OR Skydex PR #9 Hero Figure (include_pm_loop=True -> PM Loop + Multi-Branch + AO/VIM + TESS/G-RV)."""
    fig, axes = plt.subplots(2, 2, figsize=(13.8, 9.8), dpi=200)
    fig.subplots_adjust(wspace=0.24, hspace=0.31, top=0.90, bottom=0.07, left=0.068, right=0.975)
    (ax1, ax2), (ax3, ax4) = axes

    ptab = s6["profile_tabulated_M1_1.50"]
    cmin = ptab["chi2_min"]
    m_all = [r["M3"] for r in ptab["envelope"]]
    dc_short = [ptab["short_branch"][str(m)]["chi2_tot"] - cmin for m in m_all]
    dc_long = [ptab["long_branch"][str(m)]["chi2_tot"] - cmin for m in m_all]
    sens = s6["sensitivity_matrix"]

    if include_pm_loop:
        # Panel (a): 100-yr Proper-Motion Loop (exact Tycho-favored 144 yr family + held-out/correlated checks!)
        o139 = s6["representative_families"]["tycho_139yr"]
        P_yr, e, w1 = o139["P_yr"], o139["e"], np.radians(o139["w1_deg"])
        tp_yr, inc, Om, M3 = o139["tp_yr_rel"], np.radians(o139["inc_deg"]), np.radians(o139["Om_deg"]), o139["M3"]
        plx_t, mua_s, mud_s = o139["plx_true"], o139["mua_sys"], o139["mud_sys"]
        t_grid = np.linspace(1980.0, 1980.0 + P_yr, 600)
        dt = 0.05
        dxp, dyp, _, _, _, _, _ = kepler_orbit(t_grid - 2017.5 + dt, P_yr, e, w1, tp_yr, inc, Om, 1.50, M3, alpha_override=1.0)
        dxm, dym, _, _, _, _, _ = kepler_orbit(t_grid - 2017.5 - dt, P_yr, e, w1, tp_yr, inc, Om, 1.50, M3, alpha_override=1.0)
        ax1.plot(mua_s + plx_t * (dxp - dxm) / (2 * dt), mud_s + plx_t * (dyp - dym) / (2 * dt),
                 color="#b91c1c", lw=2.1, label=f"Tycho-favored orbit ($P={P_yr:.0f}$ yr, $M_3={M3:.2f}\\,M_\\odot$)")
        ax1.scatter(mua_s, mud_s, s=85, marker="+", color="#b91c1c", lw=2.0, zorder=6, label="Orbit barycenter $\\mu_{\\rm sys}$")
        ax1.errorbar(0.4, 23.7, xerr=1.2, yerr=1.2, fmt="s", color="#7c3aed", ms=6.2, capsize=3, zorder=7, label="Tycho-2 approx. chord (~1905–1991)")
        ax1.errorbar(4.54, 15.39, xerr=1.56, yerr=0.95, fmt="o", color="#0284c7", ms=6.8, capsize=3, zorder=7, label="Hipparcos (1991.25; HIP1/2 agree)")
        hg4_pm = s6["identity"]["pm_hg4_tabulated_mas_yr"]
        hg4_dt = s6["identity"]["hg4_baselines_yr"]
        ax1.scatter(hg4_pm[0], hg4_pm[1], s=62, marker="D", color="#059669", edgecolor="black", lw=0.6, zorder=7, label=f"HG–DR4 mean ({hg4_dt[0]:.1f}/{hg4_dt[1]:.1f}-yr baselines)")
        ax1.scatter(5.743, 35.942, s=50, marker="^", color="#f59e0b", edgecolor="black", lw=0.5, zorder=8, label="DR2 (2015.5) / DR3 (2016.0) [correlated]")
        ax1.scatter(5.434, 35.950, s=50, marker="v", color="#ea580c", edgecolor="black", lw=0.5, zorder=8)
        ax1.scatter(4.648, 35.785, s=95, marker="*", color="#111827", zorder=9, label="Gaia DR4 (2017.5) + $53\\sigma$ AL accel")
        ax1.annotate("", xy=(4.648 - 0.521 * 8.0, 35.785 - 0.133 * 8.0), xytext=(4.648, 35.785),
                     arrowprops=dict(arrowstyle="->", lw=2.0, color="#111827"), zorder=9)
        ax1.annotate("1991.25", (4.54, 15.39), xytext=(-1.2, 13.6), fontsize=7.8, color="#0284c7", fontweight="bold")
        ax1.annotate("DR2/3/4 (2015.5–17.5)", (5.43, 35.95), xytext=(9.4, 37.3), fontsize=7.5, color="#111827",
                     arrowprops=dict(arrowstyle="->", lw=0.7, color="#475569"))
        ax1.set_xlim(-6.8, 22.0)
        ax1.set_ylim(11.5, 40.2)
        ax1.set_xlabel("$\\mu_{\\alpha*}$ (mas yr$^{-1}$)")
        ax1.set_ylabel("$\\mu_\\delta$ (mas yr$^{-1}$)")
        ax1.set_title("(a) 100-Yr Proper-Motion Arc (Hipparcos, Gaia DR4, Approx. Tycho-2)")
        ax1.legend(loc="lower right", fontsize=6.9, frameon=True, framealpha=0.92)
        ax1.grid(alpha=0.22)
        ax_like = ax2
        ax_like_title = "(b) Extended 0.8–6.0 $M_\\odot$ Multi-Branch Likelihood ($M_1=1.50\\,M_\\odot$)"
    else:
        ax_like = ax1
        ax_like_title = "(a) HIP 11526: Extended 0.8–6.0 $M_\\odot$ Multi-Branch Likelihood"

    # Extended 0.8 - 6.0 Msun Multi-Branch Likelihood Panel (R10-08 coordinate-corrected; minima floored cleanly at 0.15)!
    d_long3 = ptab["long_branch"]["3.0"]["chi2_tot"] - cmin
    d_zrv145 = sens["M1_1.50_zero_RV"]["dchi2_at_145"]
    m3_zrv = sens["M1_1.50_zero_RV"]["M3_3sig_continuous"]
    d_nh150 = sens["M1_1.50_no_pmHIP"]["dchi2_at_145"]
    d_nh139 = sens["M1_1.39_no_pmHIP_f"]["dchi2_at_145"]
    d_nhc = sens["M1_1.50_no_pmHIP_c"]["dchi2_at_145"]
    m3_3s = ptab["M3_3sig_continuous"]
    y_fl = 0.15

    ax_like.plot(m_all, np.maximum(dc_short, y_fl), "-o", color="#b91c1c", lw=2.1, ms=4.8, label="Short-P branch (15–95 yr search; full HGCA)")
    ax_like.plot(m_all, np.maximum(dc_long, y_fl), "-s", color="#1d4ed8", lw=2.1, ms=4.8, label=f"Long-P branch (95–520 yr search; $3.0\\,M_\\odot$: $\\Delta\\chi^2=+{d_long3:.2f}$)")
    # Zero-RV
    m_zrv = [r["M3"] for r in sens["M1_1.50_zero_RV"]["envelope"]]
    dc_zrv = [max(r["dchi2"], y_fl) for r in sens["M1_1.50_zero_RV"]["envelope"]]
    ax_like.plot(m_zrv, dc_zrv, ":^", color="#0f766e", lw=1.6, ms=4.2, label=f"ZERO RVs ($\\Delta\\chi^2(1.45)=+{d_zrv145:.1f}$, $3\\sigma\\geq {m3_zrv:.2f}$)")
    # Conditional zero-pmHIP curves (1.50 uncorr, 1.39 finer, 1.50 rho=0.25 corr!)
    m_nh = [r["M3"] for r in sens["M1_1.50_no_pmHIP"]["envelope"]]
    ax_like.plot(m_nh, [max(r["dchi2"], y_fl) for r in sens["M1_1.50_no_pmHIP"]["envelope"]], "--D", color="#7c3aed", lw=1.5, ms=4.0, label=f"ZERO $\\mu_{{\\rm HIP}}$ ($M_1=1.50$: $+{d_nh150:.1f}$, ${np.sqrt(d_nh150):.1f}\\sigma$)")
    ax_like.plot(m_nh, [max(r["dchi2"], y_fl) for r in sens["M1_1.39_no_pmHIP_f"]["envelope"]], "-.v", color="#a855f7", lw=1.3, ms=3.8, label=f"ZERO $\\mu_{{\\rm HIP}}$ ($M_1=1.39$ finer: $+{d_nh139:.1f}$, ${np.sqrt(d_nh139):.1f}\\sigma$)")
    ax_like.plot(m_nh, [max(r["dchi2"], y_fl) for r in sens["M1_1.50_no_pmHIP_c"]["envelope"]], ":p", color="#db2777", lw=1.3, ms=3.8, label=f"ZERO $\\mu_{{\\rm HIP}}$ ($\\rho_{{\\rm AL}}=0.25$: $+{d_nhc:.1f}$, ${np.sqrt(d_nhc):.1f}\\sigma$)")

    ax_like.axhline(y_fl, ls="--", lw=0.8, color="#94a3b8", alpha=0.8)
    ax_like.text(2.42, 0.11, "$\\Delta\\chi^2 < 0.15$ minima plotted at 0.15 floor", fontsize=6.6, color="#64748b", style="italic")
    ax_like.axhline(9.0, ls=":", lw=1.2, color="#111827")
    ax_like.text(2.48, 11.2, "$\\Delta\\chi^2=9$ ($3\\sigma$)", fontsize=7.8, fontweight="bold")
    ax_like.axvline(1.45, ls="--", lw=1.0, color="#475569")
    ax_like.axvline(m3_3s, ls="-", lw=1.0, color="#b91c1c", alpha=0.65)
    ax_like.text(1.47, 300, "$1.45\\,M_\\odot$", fontsize=7.4, color="#475569", fontweight="bold")
    ax_like.text(m3_3s + 0.03, 130, f"$3\\sigma\\geq {m3_3s:.2f}\\,M_\\odot$", fontsize=7.4, color="#b91c1c", fontweight="bold")
    ax_like.set_yscale("log")
    ax_like.set_xlim(0.75, 6.15)
    ax_like.set_ylim(0.095, 1400)
    ax_like.set_xlabel("Outer Companion Mass $M_3$ ($M_\\odot$)")
    ax_like.set_ylabel("$\\Delta\\chi^2$ vs Best Found (log scale)")
    ax_like.set_title(ax_like_title)
    ax_like.legend(loc="upper right", fontsize=6.4, frameon=True, framealpha=0.93)
    ax_like.grid(alpha=0.22, which="both")

    if not include_pm_loop:
        # Panel (b) for Fig 2: 2027.5 All-PA (0-360 deg) AO + Sub-0.10" Speckle Coverage Across All 4 Illustrative Families!
        ax_ao = ax2
        th = np.linspace(0, 2 * np.pi, 360)
        # Shaded 50-100 mas sub-0.10" speckle annulus (all PAs) & 100-500 mas AO annulus (all PAs)
        ax_ao.fill(np.concatenate([500 * np.sin(th), 100 * np.sin(th[::-1])]),
                   np.concatenate([500 * np.cos(th), 100 * np.cos(th[::-1])]),
                   color="#fef9c3", alpha=0.35, edgecolor="none", label="All-PA (0°–360°) NIR AO annulus (0.10\"–0.50\")")
        ax_ao.fill(np.concatenate([100 * np.sin(th), 50 * np.sin(th[::-1])]),
                   np.concatenate([100 * np.cos(th), 50 * np.cos(th[::-1])]),
                   color="#dbeafe", alpha=0.55, edgecolor="#3b82f6", lw=0.8, ls="--", label="All-PA sub-0.10\" speckle ring (50–100 mas)")
        for rr in (100, 200, 300, 400, 500):
            ax_ao.plot(rr * np.sin(th), rr * np.cos(th), ls=":", lw=0.75, color="#94a3b8")
            if rr == 100:
                ax_ao.text(-104, 32, "100", fontsize=6.4, color="#64748b")
            elif rr == 200:
                ax_ao.text(-196, 68, "200", fontsize=6.4, color="#64748b")
            elif rr == 300:
                ax_ao.text(-215, 138, "300", fontsize=6.4, color="#64748b")
            else:
                ax_ao.text(-rr * 0.89, -rr * 0.34, f"{rr} mas", fontsize=6.4, color="#64748b")
        # Gaia-era 2015-2020 arc (PA 248-264 deg, rho 224-269 mas)
        pa_g = np.radians(np.linspace(248.4, 264.3, 30))
        ax_ao.plot(247 * np.sin(pa_g), 247 * np.cos(pa_g), color="#0284c7", lw=3.0, label="Gaia-era arc (2015–2020: PA 248°–264°)")
        # Plot ALL FOUR illustrative orbital families' 2027.5 predicted locations!
        fams = s6["representative_families"]
        f52, fs3, f139, f292 = fams["short_52yr"], fams["short_3Msun_85mas"], fams["tycho_139yr"], fams["long_292yr_3Msun"]
        pts_fam = [
            (f"Short 3.0 $M_\\odot$ ({fs3['P_yr']:.0f} yr, $\\Delta\\chi^2=+5.6$)\n{fs3['rho_2027_5_mas']:.0f} mas, PA {fs3['pa_2027_5_deg']:.1f}°",
             fs3["rho_2027_5_mas"], fs3["pa_2027_5_deg"], "#dc2626", "^", (210, -212)),
            (f"Short best ({f52['P_yr']:.0f} yr, {f52['M3']:.2f} $M_\\odot$)\n{f52['rho_2027_5_mas']:.0f} mas, PA {f52['pa_2027_5_deg']:.0f}°",
             f52["rho_2027_5_mas"], f52["pa_2027_5_deg"], "#b91c1c", "o", (208, -328)),
            (f"Tycho-favored ({f139['P_yr']:.0f} yr, {f139['M3']:.2f} $M_\\odot$)\n{f139['rho_2027_5_mas']:.0f} mas, PA {f139['pa_2027_5_deg']:.0f}°",
             f139["rho_2027_5_mas"], f139["pa_2027_5_deg"], "#7c3aed", "D", (-15, -405)),
            (f"Long 3.0 $M_\\odot$ ({f292['P_yr']:.0f} yr, $\\Delta\\chi^2=+3.3$)\n{f292['rho_2027_5_mas']:.0f} mas, PA {f292['pa_2027_5_deg']:.0f}°",
             f292["rho_2027_5_mas"], f292["pa_2027_5_deg"], "#1d4ed8", "s", (-285, -80)),
        ]
        for plbl, rr, pa_d, col, mk, xy_t in pts_fam:
            ex = rr * np.sin(np.radians(pa_d))
            ny = rr * np.cos(np.radians(pa_d))
            ax_ao.scatter(ex, ny, s=78, color=col, marker=mk, edgecolor="black", lw=0.7, zorder=8)
            ax_ao.annotate(plbl, (ex, ny), xytext=xy_t, fontsize=6.7, color=col, fontweight="bold",
                           arrowprops=dict(arrowstyle="->", lw=0.8, color=col))
        ax_ao.scatter(0, 0, s=110, marker="*", color="#111827", zorder=9, label="HIP 11526 (F1–F2V primary)")
        ax_ao.set_xlim(215, -495)  # Sky convention: East left!
        ax_ao.set_ylim(-435, 165)
        ax_ao.set_aspect("equal", adjustable="box")
        ax_ao.set_xlabel("$\\Delta\\alpha*$ (mas; East $\\leftarrow$)")
        ax_ao.set_ylabel("$\\Delta\\delta$ (mas; North $\\uparrow$)")
        ax_ao.set_title("(b) 2027.5 All-PA Sky Coverage (Sub-0.10\" Speckle + 0.10\"–0.50\" AO)")
        ax_ao.legend(loc="upper left", fontsize=6.4, frameon=True, framealpha=0.92)
        ax_ao.grid(alpha=0.20)

    # Panel (c): Consistent MIST Companion Contrast (Delta K_s vs Delta G) + VIM 3-sigma Limit + 2027 AO Target!
    mist_arches = s6["consistent_mist_sed_and_lsf"]["architectures"]
    vim = s6["vim_test"]["families"]
    vim_u = vim["tycho_139yr"]["upper_3sig_l_unres"]
    vim_3s_dG = -2.5 * np.log10(vim_u)
    ax3.axvspan(0, vim_3s_dG, color="#fee2e2", alpha=0.35, label=f"VIM 3$\\sigma$ unresolved limit ($f_c<{vim_u:.4f}$, $\\Delta G\\gtrsim {vim_3s_dG:.1f}$)")
    ax3.axhspan(-1.5, 4.5, color="#fef3c7", alpha=0.45, label="Illustrative 2027 AO reach ($\\Delta K_s \\leq 4.5$ mag; needs contrast curve)")
    ax3.axvline(vim_3s_dG, ls="--", lw=1.2, color="#b91c1c")
    ax3.axhline(4.5, ls="--", lw=1.1, color="#d97706")

    hyb_row = [a for a in mist_arches if "WD" in a["name"]][0]
    short_names = {
        "2 x 0.85 Msun (1.70 Msun)": ("2×0.85 $M_\\odot$", (0.15, 0.28)),
        "2 x 0.95 Msun (1.90 Msun)": ("2×0.95 $M_\\odot$", (0.15, 0.25)),
        "2 x 1.00 Msun (2.00 Msun)": ("2×1.00 $M_\\odot$", (0.18, -0.25)),
        "3 x 0.75 Msun (2.25 Msun)": ("3×0.75 $M_\\odot$", (0.15, -0.35)),
        "4 x 0.55 Msun (2.20 Msun)": ("4×0.55 $M_\\odot$", (0.15, 0.22)),
        "6 x 0.367 Msun (2.20 Msun)": ("6×0.37 $M_\\odot$", (0.15, 0.22)),
        "Cool 1.30 WD + 2 x 0.45 Msun (2.20 Msun)": (f"1.30 WD + 2×0.45 $M_\\odot$\n(hybrid viable; $\\chi^2_{{\\rm tyc}}={hyb_row['mixed_alpha_tyc_chi2']:.1f}$)", (-2.25, 0.55)),
    }
    for ar in mist_arches:
        if ar["name"] not in short_names:
            continue
        lbl_s, (dx_t, dy_t) = short_names[ar["name"]]
        is_hyb = "WD" in ar["name"]
        col = "#7c3aed" if is_hyb else ("#b91c1c" if ar["mixed_alpha_dchi2"] > 10 else "#d97706")
        mk = "D" if is_hyb else "o"
        ax3.scatter(ar["dG_mag"], ar["dKs_mag"], s=75 if is_hyb else 55, color=col, marker=mk, edgecolor="black", lw=0.6, zorder=7)
        if is_hyb:
            ax3.annotate(lbl_s, (ar["dG_mag"], ar["dKs_mag"]), xytext=(5.00, 3.65),
                         ha="right", va="center", fontsize=7.3, fontweight="bold", color=col,
                         arrowprops=dict(arrowstyle="->", lw=0.9, color=col))
        else:
            ax3.text(ar["dG_mag"] + dx_t, ar["dKs_mag"] + dy_t, lbl_s, fontsize=7.3, color="#1e293b")
    # Mark Cool DWD / Single NS-BH region in upper right
    ax3.scatter(8.2, 7.6, s=110, marker="*", color="#111827", zorder=8)
    ax3.text(6.15, 7.25, "Cool DWD or Single\nNS / Mass-Gap BH\n($\\Delta G, \\Delta K_s > 7$)", fontsize=7.5, fontweight="bold", color="#111827")
    ax3.set_xlim(0.2, 9.0)
    ax3.set_ylim(-1.25, 8.8)
    ax3.set_xlabel("Consistent 3 Gyr MIST Companion $\\Delta G$ (mag)")
    ax3.set_ylabel("Consistent 3 Gyr MIST Companion $\\Delta K_s$ (mag)")
    ax3.set_title("(c) Companion Contrast Matrix, VIM Limit ($N=48$), & 2027 AO Reach")
    ax3.legend(loc="lower right", fontsize=6.5, frameon=True, framealpha=0.92)
    ax3.grid(alpha=0.22)

    # Panel (d): TESS Sector 18 gamma Doradus Periodogram + Simultaneous Gaia G-RV Inset (ceiling > 0.3305!)
    ax4.plot(freqs, pwr, color="#0284c7", lw=1.0, label="TESS S18 2-min SPOC ($N=14,762$, 23.76 d)")
    ax4.axvline(1.0 / 2.887625, ls="--", lw=1.1, color="#dc2626", label="Gaia SB1 $f=0.3463$ c/d (unresolved vs 0.3504 c/d)")
    ax4.axvspan(5.0, 16.0, color="#f1f5f9", alpha=0.8, label="$\\delta$ Scuti band (>5 c/d): max power $1.8\\times 10^{-4}$")
    ax4.annotate("$f_1=0.5011$ c/d\n($P_1=1.996$ d, 14.8 mmag)", (0.5011, 0.3305), xytext=(1.75, 0.318),
                 fontsize=7.3, color="#0369a1", fontweight="bold", arrowprops=dict(arrowstyle="->", lw=0.7, color="#0369a1"))
    ax4.set_xlim(0.05, 10.5)
    ax4.set_ylim(0.0, 0.38)
    ax4.set_xlabel("Frequency (cycles day$^{-1}$)")
    ax4.set_ylabel("Lomb–Scargle Power")
    ax4.set_title("(d) TESS S18 $\\gamma$ Dor-like Pulsation & Simultaneous Gaia $G$–RV Coupling")
    ax4.legend(loc="upper right", fontsize=6.6, frameon=True, framealpha=0.92)
    ax4.grid(alpha=0.22)

    # Inset: Simultaneous Gaia G vs RV (Spearman = -0.908 / -0.916!)
    ax_in = ax4.inset_axes([0.52, 0.28, 0.44, 0.42])
    m_hi = mr["g_flux_over_error"] > 200.0
    ax_in.scatter(mr.loc[m_hi, "g_mag"], mr.loc[m_hi, "radial_velocity"], s=22, color="#b91c1c", edgecolor="black", lw=0.4, label="High-S/N (21)")
    ax_in.scatter(mr.loc[~m_hi, "g_mag"], mr.loc[~m_hi, "radial_velocity"], s=22, color="#94a3b8", marker="s", edgecolor="black", lw=0.4, label="Low-S/N (2)")
    ax_in.set_xlabel("Gaia $G$ (mag)", fontsize=7.2)
    ax_in.set_ylabel("RV (km/s)", fontsize=7.2)
    ax_in.tick_params(labelsize=6.8)
    ax_in.set_title("Gaia $G$–RV: $\\rho=-0.916$ (21)", fontsize=7.3, fontweight="bold", pad=2)
    ax_in.grid(alpha=0.25)

    fig.suptitle(title_str, fontsize=12.0, fontweight="bold", y=0.96)
    fig.savefig(out_png, dpi=200)
    plt.close(fig)
    print("Saved", out_png)


def make_fig3(s4, s4b):
    rt3b = json.loads((RT10B / "rt10b_3b_deep_checks.json").read_text())
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(15.2, 4.9), dpi=200)
    fig.subplots_adjust(wspace=0.26, top=0.85, bottom=0.14, left=0.055, right=0.98)

    # Panel (a): Codex 3 + Clean New Sub-Chandrasekhar Triples!
    triples_plot = [
        (257,    "HIP 257 (Codex, A0V)",    "#0d9488", "-"),
        (108551, "HIP 108551 (Codex, F5V)", "#14b8a6", "--"),
        (21599,  "HIP 21599 (Codex, B8/9V)","#0f766e", "-."),
        (18320,  "HIP 18320 (62pc G5III)",  "#2563eb", ":"),
        (116061, "HIP 116061 (F0V, 14.9y)", "#1d4ed8", "-"),
        (13586,  "HIP 13586 (F8, 12.3y)",   "#6366f1", "--"),
        (40792,  "HIP 40792 (F5, 46.7y)",   "#7c3aed", "-."),
        (117443, "HIP 117443 (A2, 9.9y)",   "#0284c7", "-"),
    ]
    for hip, lbl, col, ls in triples_plot:
        prof = s4b[str(hip)]["profiles"]["m3_profile"] if str(hip) in s4b else s4[str(hip)]["tier4c_profiles"]["m3_profile"]
        ax1.plot([p["M3"] for p in prof], [min(p["dchi2"], 45.0) for p in prof], ls=ls, color=col, lw=1.7, marker="o", ms=3.3, label=lbl)
    ax1.axhline(9.0, ls=":", lw=1.1, color="#111827")
    ax1.axvline(1.40, ls="--", lw=1.1, color="#b91c1c")
    ax1.text(1.42, 18.0, "1.4 $M_\\odot$", fontsize=7.6, color="#b91c1c", fontweight="bold")
    ax1.set_xlim(0.15, 1.85)
    ax1.set_ylim(-1.0, 42.0)
    ax1.set_xlabel("Outer Companion Mass $M_3$ ($M_\\odot$)")
    ax1.set_ylabel("$\\Delta\\chi^2$ vs Best Dark Orbit")
    ax1.set_title("(a) Codex 3 & New Triples: All Sub-Chandrasekhar")
    ax1.legend(loc="upper right", fontsize=6.7, frameon=True, framealpha=0.90)
    ax1.grid(alpha=0.22)

    # Panel (b): HIP 116470 Downgrade Forensics (Full HGCA vs ZERO-pm_HIP collapse to 1.25 Msun + G8V+G8V twin!)
    h116 = rt3b["HIP116470_fixed_j2017"]
    p_full = h116["full_Min2.15_dark"]
    p_nh = h116["noPMHIP_Min2.15_dark"]
    p_tw = h116["full_Min2.15_twin0.02"]
    cf = min(x["chi2_tot"] for x in p_full)
    cn = min(x["chi2_tot"] for x in p_nh)
    ax2.plot([x["M3"] for x in p_full], [x["chi2_tot"] - cf for x in p_full], "-o", color="#dc2626", lw=2.0, ms=4.8, label="Full HGCA ($M_{\\rm in}=2.15$, dark)")
    ax2.plot([x["M3"] for x in p_nh], [x["chi2_tot"] - cn for x in p_nh], "--s", color="#d97706", lw=2.0, ms=4.8, label="ZERO $\\mu_{\\rm HIP}$ (DE collapses to $1.25\\,M_\\odot$!)")
    ax2.plot([x["M3"] for x in p_tw], [x["chi2_tot"] - cf for x in p_tw], "-^", color="#7c3aed", lw=1.8, ms=4.8, label="G8V+G8V twin ($l_G=0.019$: $\\Delta\\chi^2=+1.63$ at 1.80)")
    ax2.axhline(9.0, ls=":", lw=1.1, color="#111827")
    ax2.axvline(1.40, ls="--", lw=1.1, color="#0284c7")
    ax2.text(1.42, 34, "$1.40\\,M_\\odot$", fontsize=7.6, color="#0284c7", fontweight="bold")
    ax2.set_xlim(0.95, 2.10)
    ax2.set_ylim(-1.0, 42.0)
    ax2.set_xlabel("Outer Mass $M_3$ ($M_\\odot$)")
    ax2.set_ylabel("$\\Delta\\chi^2$ vs Branch Minimum")
    ax2.set_title("(b) HIP 116470 Downgrade: No-$\\mu_{\\rm HIP}$ Collapse & G8V Twin")
    ax2.legend(loc="upper right", fontsize=6.7, frameon=True, framealpha=0.92)
    ax2.grid(alpha=0.22)

    # Panel (c): Photocenter Dilution (HIP 116061 dark WD/K1V vs HIP 78244 / HIP 37725 luminous kills!)
    for hip, lbl, col, fmt in [
        (116061, "HIP 116061 (CO WD/K1V: +36 at l=0.2)", "#1d4ed8", "-o"),
        (37725,  "HIP 37725 (Lum. B9/A0V outer: $-10.9$)", "#d97706", "-D"),
        (78244,  "HIP 78244 (Hot Impostor + FUV: $-41.0$)", "#92400e", "-X"),
    ]:
        lp = s4b[str(hip)]["profiles"]["l3_profile"] if str(hip) in s4b else s4[str(hip)]["tier4c_profiles"]["l3_profile"]
        ax3.plot([float(k) for k in lp.keys()], [np.clip(float(v["dchi2_vs_dark"]), -52, 72) for v in lp.values()], fmt, color=col, lw=1.9, ms=5.0, label=lbl)
    ax3.axhline(0.0, ls="-", lw=0.8, color="#475569")
    ax3.axhline(9.0, ls=":", lw=1.0, color="#111827")
    ax3.axhline(-9.0, ls=":", lw=1.0, color="#92400e")
    ax3.set_xlim(-0.02, 0.52)
    ax3.set_ylim(-52, 78)
    ax3.set_xlabel("Outer-to-Inner Flux Ratio $l_3 = F_3 / F_{\\rm in}$")
    ax3.set_ylabel("$\\Delta\\chi^2(l_3) - \\Delta\\chi^2(0)$")
    ax3.set_title("(c) Photocenter Dilution: Dark WD vs Luminous Kills")
    ax3.legend(loc="upper left", fontsize=6.9, frameon=True, framealpha=0.92)
    ax3.grid(alpha=0.22)

    fig.suptitle("Dual-Audit Verification: Sub-Chandrasekhar Triples, HIP 116470 Downgrade, and Luminous Impostor Kills", fontsize=11.8, fontweight="bold", y=0.96)
    p = PLOTS / "fig3_wave10b_new_triples_codex3_and_impostors.png"
    fig.savefig(p, dpi=200)
    plt.close(fig)
    print("Saved", p)


def main():
    PLOTS.mkdir(parents=True, exist_ok=True)
    PR9_DIR.mkdir(parents=True, exist_ok=True)
    s4 = json.loads((CACHE / "step4_joint_murder_board_results.json").read_text())["targets"]
    s4b = json.loads((CACHE / "step4b_deep_forensics_top7.json").read_text())["targets"]
    s6 = json.loads((CACHE / "step6_hip11526_dual_audit_rebuild.json").read_text())
    freqs, pwr, mr = compute_tess_and_grv()

    make_fig1(s4, s4b)
    make_hip11526_4panel(
        s6, freqs, pwr, mr,
        PLOTS / "fig2_wave10b_flagship_dark_candidates_hip11526_hip116470.png",
        "HIP 11526 (HD 15305 / BD+29 419): Extended 0.8–6.0 $M_\\odot$ Likelihood, 2027.5 AO Box, VIM Constraint, & $\\gamma$ Dor Audit",
        include_pm_loop=False,
    )
    make_fig3(s4, s4b)

    # Standalone Skydex PR #9 Hero Figure (ZERO internal wave jargon!) + <145 KB WebP!
    pr9_png = PR9_DIR / "figure.png"
    make_hip11526_4panel(
        s6, freqs, pwr, mr,
        pr9_png,
        "HIP 11526 (HD 15305 / Gaia DR4 131473694870545152): Nearby F-Type Pulsator with a Dynamically Massive, Optically Faint Companion System",
        include_pm_loop=True,
    )
    # Encode crisp WebP strictly under 145 KB!
    im = Image.open(pr9_png).convert("RGB")
    im_s = im.resize((1600, int(1600 * im.height / im.width)), Image.Resampling.LANCZOS)
    pr9_webp = PR9_DIR / "figure.webp"
    for q in (84, 78, 72, 65, 58):
        im_s.save(pr9_webp, "WEBP", quality=q, method=6)
        kb = pr9_webp.stat().st_size / 1024.0
        if kb < 142.0:
            print(f"Saved {pr9_webp} ({kb:.1f} KB, q={q})")
            break


if __name__ == "__main__":
    main()
