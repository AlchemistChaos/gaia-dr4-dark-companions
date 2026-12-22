#!/usr/bin/env python3
"""Wave 10B — Step 6: Generate 3 Publication-Grade Multi-Panel Diagnostic Figures
for the Wave 10B Dark Massive Outer-Tertiary Audit (14 Finalists from 12,232
Short-Period Gaia DR4 NSS x HGCA-DR4 Binaries)."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "code/wave9/track9A"))
sys.path.insert(0, str(REPO / "code/wave10/track10B_dark_tertiaries"))

from step3a_orbits_spectroscopic import kepler_unit_plx
from step3d_xp_sampled_blue_excess import load_dr4_xp_calibrator
from step4_joint_inner_outer_murder_board import fit_inner_rv_and_drift, inner_orbit_basis, load_rv_clean

CACHE = REPO / "code/wave10/track10B_dark_tertiaries/cache"
RAW = CACHE / "raw_epochs"
XP_DIR = CACHE / "xp_dr4_cdn"
PLOTS = REPO / "code/wave10/track10B_dark_tertiaries/plots"
PLOTS.mkdir(parents=True, exist_ok=True)
W8A = REPO / "code/wave8/track8A/cache"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.0,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
})

VERDICTS = {
    11526:  ("PASS_DARK_CANDIDATE", "#b91c1c", "*",  140),
    116470: ("PASS_DARK_CANDIDATE", "#dc2626", "*",  140),
    116061: ("PASS_NEW_TRIPLE",     "#0284c7", "o",   65),
    117443: ("PASS_NEW_TRIPLE",     "#0284c7", "o",   65),
    13586:  ("PASS_NEW_TRIPLE",     "#0284c7", "o",   65),
    40792:  ("PASS_NEW_TRIPLE",     "#0284c7", "o",   65),
    18320:  ("PASS_NEW_TRIPLE",     "#0284c7", "o",   65),
    21599:  ("PASS_NEW_TRIPLE",     "#0d9488", "D",   65),
    108551: ("PASS_NEW_TRIPLE",     "#0d9488", "D",   65),
    257:    ("PASS_NEW_TRIPLE",     "#0d9488", "D",   65),
    78244:  ("LUMINOUS_IMPOSTOR",   "#d97706", "X",   75),
    37725:  ("LUMINOUS_IMPOSTOR",   "#d97706", "X",   75),
    56711:  ("LUMINOUS_IMPOSTOR",   "#92400e", "s",   55),
    59663:  ("LUMINOUS_IMPOSTOR",   "#92400e", "s",   55),
}


def make_fig1(s4, s4b, s4d):
    uni = pd.read_parquet(CACHE / "step1c_unified_clean_short_p_hits.parquet")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.4), dpi=200)
    fig.subplots_adjust(wspace=0.25, top=0.86, bottom=0.13, left=0.07, right=0.97)

    # Panel A: Screening plane (dv_tan_net vs P_in)
    p_col = "P_in" if "P_in" in uni.columns else ("period" if "period" in uni.columns else [c for c in uni.columns if "per" in c.lower()][0])
    dv_col = "dv_net" if "dv_net" in uni.columns else [c for c in uni.columns if "dv" in c.lower()][0]
    m_mult = uni["channel"].str.contains("mult", case=False, na=False) if "channel" in uni.columns else np.zeros(len(uni), dtype=bool)
    ax1.scatter(uni.loc[~m_mult, p_col], uni.loc[~m_mult, dv_col], s=22, alpha=0.45, color="#94a3b8", label=f"Clean nss_two_body_orbit ({(~m_mult).sum()})")
    ax1.scatter(uni.loc[m_mult, p_col], uni.loc[m_mult, dv_col], s=26, alpha=0.55, color="#64748b", marker="^", label=f"Clean nss_multiple_orbits ({m_mult.sum()})")

    # Overlay 14 audited finalists
    seen_lbl = set()
    offsets = {
        11526: (0.28, 0.55), 116470: (1.25, 0.55), 59663: (1.22, -0.25), 117443: (1.22, 0.30),
        37725: (1.28, 0.15), 116061: (1.22, -0.45), 40792: (1.20, 0.25), 13586: (1.22, -0.45),
        78244: (1.24, -0.55), 56711: (1.18, -0.45), 18320: (0.45, 0.45),
        21599: (0.42, 0.55), 108551: (0.36, -0.58), 257: (1.12, -0.55),
    }
    for h_str, r in s4.items():
        hip = int(h_str)
        v_name, col, mk, sz = VERDICTS[hip]
        lbl = v_name.replace("_", " ")
        if hip in (21599, 108551, 257):
            lbl = "PASS NEW TRIPLE (Codex 3)"
        lab_use = lbl if lbl not in seen_lbl else None
        seen_lbl.add(lbl)
        pin = float(r["tier4a_inner_rv"]["P_in_d"])
        dv = float(r["dv_tan_net_kms"])
        ax1.scatter(pin, dv, s=sz, color=col, marker=mk, edgecolor="black", linewidth=0.6, zorder=6, label=lab_use)
        if hip in (11526, 116470, 59663, 117443, 37725, 116061, 13586, 78244, 21599, 108551, 257):
            fx, dy = offsets.get(hip, (1.15, 0.25))
            ax1.annotate(f"HIP {hip}", (pin, dv), xytext=(pin * fx, dv + dy),
                         fontsize=7.6, fontweight="bold" if hip in (11526, 116470) else "normal",
                         color="#991b1b" if hip in (11526, 116470) else "#1e293b",
                         arrowprops=dict(arrowstyle="-", lw=0.45, color="#94a3b8"))

    ax1.axhline(3.0, ls="--", lw=1.0, color="#475569", alpha=0.8)
    ax1.text(0.85, 3.12, "3.0 km/s outer-PMa floor", fontsize=7.8, color="#475569")
    ax1.set_xscale("log")
    ax1.set_xlim(0.7, 450)
    ax1.set_ylim(1.4, 16.5)
    ax1.set_xlabel("Inner Binary Period $P_{\\rm in}$ (days)")
    ax1.set_ylabel("Net Hipparcos–Gaia DR4 Outer $\\Delta v_{\\rm tan,net}$ (km s$^{-1}$)")
    ax1.set_title("(a) All-Sky Short-$P$ NSS $\\times$ HGCA Screening (12,232 $\\rightarrow$ 110 $\\rightarrow$ 14)")
    ax1.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.5)
    ax1.grid(alpha=0.22, which="both")

    # Panel B: M3_MAP & 3-sigma lower floor vs M1 (14 finalists!)
    # Use repaired values from s4b / s4d where updated!
    m1_list, m3_map_list, m3_lo_list, hips_ord = [], [], [], []
    for h_str, r in s4.items():
        hip = int(h_str)
        m1 = float(r["M1"])
        if hip == 11526:
            m1, m3m, m3l = 1.50, 2.30, 1.94
        elif hip == 116470:
            m1, m3m, m3l = 2.15, 1.65, 1.39
        elif str(hip) in s4b:
            m3m = float(s4b[str(hip)]["profiles"]["m3_map"])
            m3l = float(s4b[str(hip)]["profiles"]["m3_lo_3sig"])
        else:
            m3m = float(r["tier4c_profiles"]["m3_map"])
            m3l = float(r["tier4c_profiles"]["m3_lo_3sig"])
        hips_ord.append(hip)
        m1_list.append(m1)
        m3_map_list.append(m3m)
        m3_lo_list.append(m3l)

    ax2.axhspan(1.40, 2.20, color="#fee2e2", alpha=0.45, label="Neutron Star Regime (1.4–2.2 $M_\\odot$)")
    ax2.axhspan(2.20, 6.20, color="#fecaca", alpha=0.30, label="Lower Mass-Gap / BH (> 2.2 $M_\\odot$)")
    ax2.axhline(1.40, ls="--", lw=1.0, color="#b91c1c")
    ax2.axhline(2.20, ls=":", lw=1.0, color="#7f1d1d")
    xline = np.linspace(0.7, 7.0, 100)
    ax2.plot(xline, xline, ls="-.", lw=0.9, color="#64748b", alpha=0.75, label="$M_3 = M_1$ (outshines MS primary)")

    lbl_pos = {
        11526:  (1.62, 2.52),
        116470: (1.00, 1.82),
        116061: (0.78, 0.85),
        117443: (2.02, 1.24),
        13586:  (1.56, 0.90),
        40792:  (1.48, 1.12),
        18320:  (0.78, 0.50),
        21599:  (2.10, 0.58),
        108551: (0.80, 0.26),
        257:    (1.80, 0.28),
        78244:  (2.96, 1.63),
        37725:  (3.00, 2.02),
        56711:  (4.18, 2.38),
        59663:  (5.20, 5.45),
    }
    for hip, m1, m3m, m3l in zip(hips_ord, m1_list, m3_map_list, m3_lo_list):
        _, col, mk, sz = VERDICTS[hip]
        ax2.vlines(m1, m3l, m3m, color=col, lw=1.8, alpha=0.85, zorder=4)
        ax2.scatter(m1, m3l, s=16, color=col, marker="_", lw=1.8, zorder=5)
        ax2.scatter(m1, m3m, s=sz, color=col, marker=mk, edgecolor="black", lw=0.6, zorder=6)
        tx, ty = lbl_pos[hip]
        tag = f"HIP {hip}" + (" (DARK)" if hip in (11526, 116470) else "")
        if hip in (116470, 116061, 108551):
            ax2.annotate(tag, (m1, m3m), xytext=(tx, ty), fontsize=7.6,
                         fontweight="bold" if hip == 116470 else "normal",
                         color="#991b1b" if hip == 116470 else "#1e293b", va="center",
                         arrowprops=dict(arrowstyle="-", lw=0.5, color="#94a3b8"))
        else:
            ax2.text(tx, ty, tag, fontsize=7.6, fontweight="bold" if hip in (11526, 116470) else "normal",
                     color="#991b1b" if hip in (11526, 116470) else "#1e293b", va="center")

    ax2.set_xlim(0.75, 6.85)
    ax2.set_ylim(0.15, 6.0)
    ax2.set_xlabel("Primary Stellar Mass $M_1$ ($M_\\odot$)")
    ax2.set_ylabel("Outer Companion Mass $M_3$ ($M_\\odot$, bars to $3\\sigma$ floor)")
    ax2.set_title("(b) Final 14-Star Dynamical Mass & Dark-Companion Landscape")
    ax2.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=7.5)
    ax2.grid(alpha=0.22)

    fig.suptitle("Gaia DR4 Short-Period Binaries $\\times$ HGCA: All-Sky Dark Outer-Tertiary Search", fontsize=12.5, fontweight="bold", y=0.96)
    p = PLOTS / "fig1_wave10b_screening_funnel_and_m3_landscape.png"
    fig.savefig(p, dpi=200)
    plt.close(fig)
    print("Saved", p)


def make_fig2(s4d, s4g, s4f):
    fig, axes = plt.subplots(2, 2, figsize=(13.6, 9.8), dpi=200)
    fig.subplots_adjust(wspace=0.24, hspace=0.30, top=0.90, bottom=0.07, left=0.07, right=0.97)
    (ax1, ax2), (ax3, ax4) = axes

    # --- Panel (a): HIP 11526 100-year Proper Motion Loop! ---
    ep = s4g["HIP11526_ephem"]
    b = ep["best"]
    P_yr, e, w1 = b["P_yr"], b["e"], np.radians(b["w1_deg"])
    tp_yr, inc, Om, M3 = b["tp_yr_rel"], np.radians(b["inc_deg"]), np.radians(b["Om_deg"]), b["M3"]
    M_in, plx_t = 1.50, ep["plx_true"]
    mua_sys, mud_sys = ep["mua_sys"], ep["mud_sys"]

    # Dense 1-period PM loop
    t_grid = np.linspace(1985.0, 1985.0 + P_yr, 600)
    dt = 0.05
    dx_p, dy_p, _, _, _ = kepler_unit_plx(t_grid - 2017.5 + dt, P_yr, e, w1, tp_yr, inc, Om, M_in, M3, 0.0)
    dx_m, dy_m, _, _, _ = kepler_unit_plx(t_grid - 2017.5 - dt, P_yr, e, w1, tp_yr, inc, Om, M_in, M3, 0.0)
    pm_ra_curve = mua_sys + plx_t * (dx_p - dx_m) / (2 * dt)
    pm_de_curve = mud_sys + plx_t * (dy_p - dy_m) / (2 * dt)

    ax1.plot(pm_ra_curve, pm_de_curve, color="#b91c1c", lw=2.0, alpha=0.85, label=f"Dark Orbit ($P={P_yr:.0f}$ yr, $M_3={M3:.2f}\\,M_\\odot$)")
    # Barycenter + Held-out Tycho-2!
    ax1.scatter(mua_sys, mud_sys, s=90, marker="+", color="#b91c1c", lw=2.0, zorder=6, label="Orbit Barycenter $\\mu_{\\rm sys}$")
    ax1.errorbar(0.4, 23.7, xerr=1.2, yerr=1.2, fmt="s", color="#7c3aed", ms=6.5, capsize=3, zorder=7, label="Tycho-2 (~1900–1991, held out)")
    # Hipparcos 1991.25
    ax1.errorbar(4.54, 15.39, xerr=1.56, yerr=0.95, fmt="o", color="#0284c7", ms=7, capsize=3, zorder=7, label="Hipparcos (1991.25)")
    # HG 1991-2017.5 mean
    ax1.scatter(11.82, 26.73, s=65, marker="D", color="#059669", edgecolor="black", lw=0.6, zorder=7, label="HG 26.7-yr mean (1991–2017.5)")
    # Held-out DR2 (2015.5) & DR3 (2016.0) & DR4 (2017.5)
    ax1.scatter(5.743, 35.942, s=55, marker="^", color="#f59e0b", edgecolor="black", lw=0.6, zorder=8, label="Gaia DR2 (2015.5, held out)")
    ax1.scatter(5.434, 35.950, s=55, marker="v", color="#ea580c", edgecolor="black", lw=0.6, zorder=8, label="Gaia DR3 (2016.0, held out)")
    ax1.scatter(4.648, 35.785, s=95, marker="*", color="#111827", zorder=9, label="Gaia DR4 (2017.5) + $53\\sigma$ AL accel")
    # 10-yr acceleration arrow from DR4
    ax1.annotate("", xy=(4.648 - 0.521 * 8.0, 35.785 - 0.133 * 8.0), xytext=(4.648, 35.785),
                 arrowprops=dict(arrowstyle="->", lw=2.0, color="#111827"), zorder=9)
    # 2027.5 predicted position
    ax1.scatter(ep["ephem"]["2027.5"]["pmRA_pred"], ep["ephem"]["2027.5"]["pmDE_pred"], s=55, marker="P", color="#b91c1c", zorder=8)
    ax1.annotate("2027.5 pred\n($\\rho\\approx 346$ mas)", (ep["ephem"]["2027.5"]["pmRA_pred"], ep["ephem"]["2027.5"]["pmDE_pred"]),
                 xytext=(-6.1, 35.8), fontsize=7.5, color="#991b1b", fontweight="bold",
                 arrowprops=dict(arrowstyle="->", lw=0.8, color="#991b1b"))
    ax1.annotate("1991.25", (4.54, 15.39), xytext=(7.2, 14.1), fontsize=7.8, color="#0284c7", fontweight="bold")
    ax1.annotate("DR2/3/4 (2015.5–17.5)", (5.43, 35.95), xytext=(9.6, 37.3), fontsize=7.6, color="#111827",
                 arrowprops=dict(arrowstyle="->", lw=0.7, color="#475569"))

    ax1.set_xlim(-6.8, 22.0)
    ax1.set_ylim(11.5, 40.2)
    ax1.set_xlabel("$\\mu_{\\alpha*}$ (mas yr$^{-1}$)")
    ax1.set_ylabel("$\\mu_\\delta$ (mas yr$^{-1}$)")
    ax1.set_title("(a) HIP 11526 (HD 15305): 100-Yr Proper-Motion Loop & Held-Out Catalogs")
    ax1.legend(loc="lower right", fontsize=7.0, frameon=True, framealpha=0.92)
    ax1.grid(alpha=0.22)

    # --- Panel (b): HIP 11526 Untrapped Global Delta-chi2(M3) Murder Board ---
    d115 = s4d["11526"]
    cmin = d115["cmin_dark"]
    m_dk = [r["M3"] for r in d115["dark_profile"]]
    dc_dk = [r["chi2"] - cmin for r in d115["dark_profile"]]
    m_tw = [r["M3"] for r in d115["twin_ms_profile"] if r["chi2"] is not None]
    dc_tw = [r["chi2"] - cmin for r in d115["twin_ms_profile"] if r["chi2"] is not None]
    m_ms = [r["M3"] for r in d115["single_ms_profile"] if r["chi2"] is not None]
    dc_ms = [r["chi2"] - cmin for r in d115["single_ms_profile"] if r["chi2"] is not None]

    # Also load NO-pm_HIP (hg_pos_only) from step4g at M1=1.50
    hg_only = s4g["HIP11526_M1_1.50_hg_pos_only"]
    m_nohip = [r["M3"] for r in hg_only]
    dc_nohip = [r["dchi2"] for r in hg_only]

    ax2.plot(m_dk, np.maximum(dc_dk, 0.08), "-o", color="#b91c1c", lw=2.2, ms=5.5, label="Dark ($l_3=0$), Full HGCA ($M_{\\rm in}=1.42$)")
    ax2.plot(m_nohip, np.maximum(dc_nohip, 0.08), "--s", color="#7f1d1d", lw=1.7, ms=4.8, label="Dark ($l_3=0$), ZERO $\\mu_{\\rm HIP}$ ($M_1=1.50$)")
    ax2.plot(m_tw, dc_tw, "-^", color="#d97706", lw=2.0, ms=5.5, label="Equal-mass MS+MS Twin ($2\\times M_3/2$: $>12.8\\sigma$ killed)")
    ax2.plot(m_ms, dc_ms, "-X", color="#475569", lw=1.8, ms=6.0, label="Single MS Star ($>55\\sigma$ killed; outshines $>1.4\\,M_\\odot$)")
    ax2.axhline(9.0, ls=":", lw=1.2, color="#111827")
    ax2.text(2.75, 10.5, "$\\Delta\\chi^2=9$ ($3\\sigma$)", fontsize=8.0, color="#111827")
    ax2.axvline(1.40, ls="--", lw=1.1, color="#0284c7")
    ax2.text(1.43, 1800, "Chandrasekhar\n$1.40\\,M_\\odot$", fontsize=7.6, color="#0284c7", fontweight="bold")
    ax2.set_yscale("log")
    ax2.set_xlim(0.55, 3.35)
    ax2.set_ylim(0.15, 120000)
    ax2.set_xlabel("Outer Companion Mass $M_3$ ($M_\\odot$)")
    ax2.set_ylabel("$\\Delta\\chi^2$ vs Global Dark Minimum (log scale)")
    ax2.set_title("(b) HIP 11526: Dark Companion vs Luminous Single-MS & MS+MS Twin")
    ax2.legend(loc="upper right", fontsize=7.1, frameon=True, framealpha=0.92)
    ax2.grid(alpha=0.22, which="both")

    # --- Panel (c): HIP 116470 Raw Inner-Subtracted Outer RV Trajectory ---
    sid116 = "2438803793560274432"
    t_r, v_r, e_r, _ = load_rv_clean(sid116)
    nssm = pd.read_parquet(REPO / "data/nss_multiple_orbits.parquet")
    r0 = nssm[nssm["source_id"] == int(sid116)].iloc[0]
    rvf = fit_inner_rv_and_drift(t_r, v_r, e_r, float(r0["period"]), float(r0["eccentricity"]), float(r0["t_periastron"]), 2.05)
    _, _, cnu, snu = inner_orbit_basis(t_r, rvf["P_in_d"], rvf["e_in"], rvf["tp_in_j2010"])
    wr = np.radians(rvf["w_in_deg"])
    v_in = rvf["K1_in_kms"] * (np.cos(wr) * cnu - np.sin(wr) * snu)
    v_out_obs = v_r - v_in

    # Best 28.5 yr dark orbit RV curve!
    b116 = s4g["HIP116470_ephem"]["best"]
    t_yr_plot = np.linspace(2014.0, 2030.0, 400)
    _, _, rv_28, _, _ = kepler_unit_plx(t_yr_plot - 2017.5, b116["P_yr"], b116["e"], np.radians(b116["w1_deg"]),
                                        b116["tp_yr_rel"], np.radians(b116["inc_deg"]), np.radians(b116["Om_deg"]), 2.15, b116["M3"], 0.0)
    _, _, rv_28_at_obs, _, _ = kepler_unit_plx(t_r, b116["P_yr"], b116["e"], np.radians(b116["w1_deg"]),
                                               b116["tp_yr_rel"], np.radians(b116["inc_deg"]), np.radians(b116["Om_deg"]), 2.15, b116["M3"], 0.0)
    gamma_28 = float(np.average(v_out_obs - rv_28_at_obs, weights=1.0 / e_r**2))

    # Gaia SB1SB1 wrapped P2 = 2037.6 d curve for direct visual comparison!
    P2_y = float(r0["period2"]) / 365.25
    e2 = float(r0["eccentricity2"])
    w2 = np.radians(float(r0["arg_periastron2"]))
    tp2_y = (float(r0["t_periastron2"]) - 2739.375) / 365.25
    K2 = float(r0["semi_amplitude_primary2"])
    from step3a_orbits_spectroscopic import solve_kepler
    E2 = solve_kepler((2 * np.pi / P2_y) * ((t_yr_plot - 2017.5) - tp2_y), e2)
    nu2 = 2 * np.arctan2(np.sqrt(1 + e2) * np.sin(0.5 * E2), np.sqrt(1 - e2) * np.cos(0.5 * E2))
    rv_gaia_wrap = K2 * (np.cos(nu2 + w2) + e2 * np.cos(w2))
    E2o = solve_kepler((2 * np.pi / P2_y) * (t_r - tp2_y), e2)
    nu2o = 2 * np.arctan2(np.sqrt(1 + e2) * np.sin(0.5 * E2o), np.sqrt(1 - e2) * np.cos(0.5 * E2o))
    g_w = float(np.average(v_out_obs - K2 * (np.cos(nu2o + w2) + e2 * np.cos(w2)), weights=1.0 / e_r**2))

    ax3.errorbar(2017.5 + t_r, v_out_obs, yerr=1.97 * e_r, fmt="o", color="#111827", ms=4.5, elinewidth=0.9, capsize=2, label="Raw DR4 RVs (32.87 d inner subtracted)")
    ax3.plot(t_yr_plot, gamma_28 + rv_28, color="#dc2626", lw=2.2, label=f"Joint AL+RV+HGCA ($P={b116['P_yr']:.1f}$ yr, $M_3={b116['M3']:.2f}\\,M_\\odot$)")
    ax3.plot(t_yr_plot, g_w + rv_gaia_wrap, ls="--", color="#64748b", lw=1.4, label="Gaia SB1SB1 $P_2=5.58$ yr wrap ($\\Delta\\chi^2=+23,000$!)")
    ax3.axvspan(2027.2, 2028.0, color="#fef3c7", alpha=0.65, label="2027 Follow-Up Window (RV turnaround + $\\rho=78$ mas)")
    ax3.set_xlim(2014.0, 2029.5)
    ax3.set_xlabel("Epoch (Julian Year)")
    ax3.set_ylabel("Inner-Subtracted Center-of-Mass RV (km s$^{-1}$)")
    ax3.set_title("(c) HIP 116470 (HD 221890): True 28.5-Yr Orbit vs Gaia 5.58-Yr Wrap")
    ax3.legend(loc="lower left", fontsize=7.2, frameon=True, framealpha=0.92)
    ax3.grid(alpha=0.22)

    # --- Panel (d): HIP 116470 Untrapped Global Delta-chi2(M3) ---
    d116 = s4d["116470"]
    cmin6 = d116["cmin_dark"]
    ax4.plot([r["M3"] for r in d116["dark_profile"]], [max(r["chi2"] - cmin6, 0.08) for r in d116["dark_profile"]],
             "-o", color="#dc2626", lw=2.2, ms=5.5, label="Dark ($l_3=0$, $M_{\\rm in}=2.31$, $3\\sigma\\geq 1.39\\,M_\\odot$)")
    ax4.plot([r["M3"] for r in d116["twin_ms_profile"] if r["chi2"] is not None],
             [max(r["chi2"] - cmin6, 0.08) for r in d116["twin_ms_profile"] if r["chi2"] is not None],
             "-^", color="#d97706", lw=2.0, ms=5.5, label="Equal-mass MS+MS Twin ($0.82+0.82\\,M_\\odot$: $\\Delta\\chi^2=+3.1$, open)")
    ax4.plot([r["M3"] for r in d116["single_ms_profile"] if r["chi2"] is not None],
             [r["chi2"] - cmin6 for r in d116["single_ms_profile"] if r["chi2"] is not None],
             "-X", color="#475569", lw=1.8, ms=6.0, label="Single MS Star ($>14\\sigma$ killed at ALL masses)")
    ax4.axhline(9.0, ls=":", lw=1.2, color="#111827")
    ax4.text(2.65, 10.5, "$\\Delta\\chi^2=9$ ($3\\sigma$)", fontsize=8.0)
    ax4.axvline(1.40, ls="--", lw=1.1, color="#0284c7")
    ax4.text(1.43, 3000, "Chandrasekhar\n$1.40\\,M_\\odot$", fontsize=7.6, color="#0284c7", fontweight="bold")
    ax4.set_yscale("log")
    ax4.set_xlim(0.75, 3.25)
    ax4.set_ylim(0.2, 25000)
    ax4.set_xlabel("Outer Companion Mass $M_3$ ($M_\\odot$)")
    ax4.set_ylabel("$\\Delta\\chi^2$ vs Global Dark Minimum (log scale)")
    ax4.set_title("(d) HIP 116470: Single-MS Killed ($>14\\sigma$); Dark NS/DWD vs G+G Twin")
    ax4.legend(loc="lower right", fontsize=7.2, frameon=True, framealpha=0.92)
    ax4.grid(alpha=0.22, which="both")

    fig.suptitle("Wave 10B Flagship Dark Massive-Companion Candidates: HIP 11526 (HD 15305) & HIP 116470 (HD 221890)", fontsize=12.5, fontweight="bold", y=0.96)
    p = PLOTS / "fig2_wave10b_flagship_dark_candidates_hip11526_hip116470.png"
    fig.savefig(p, dpi=200)
    plt.close(fig)
    print("Saved", p)


def make_fig3(s4, s4b, s5):
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(15.2, 4.9), dpi=200)
    fig.subplots_adjust(wspace=0.25, top=0.85, bottom=0.14, left=0.055, right=0.98)

    # Panel A: Codex 3 + Clean New Hierarchical Triples M3 profiles!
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
        xs = [p["M3"] for p in prof]
        ys = [min(p["dchi2"], 45.0) for p in prof]
        ax1.plot(xs, ys, ls=ls, color=col, lw=1.7, marker="o", ms=3.5, label=lbl)
    ax1.axhline(9.0, ls=":", lw=1.1, color="#111827")
    ax1.axvline(1.40, ls="--", lw=1.1, color="#b91c1c")
    ax1.text(1.42, 18.5, "1.4 $M_\\odot$", fontsize=7.8, color="#b91c1c", fontweight="bold")
    ax1.set_xlim(0.15, 1.85)
    ax1.set_ylim(-1.0, 42.0)
    ax1.set_xlabel("Outer Companion Mass $M_3$ ($M_\\odot$)")
    ax1.set_ylabel("$\\Delta\\chi^2$ vs Best Dark Orbit")
    ax1.set_title("(a) Codex 3 & New Triples: All Sub-Chandrasekhar")
    ax1.legend(loc="upper right", fontsize=6.8, frameon=True, framealpha=0.90)
    ax1.grid(alpha=0.22)

    # Panel B: Photocenter dilution Delta-chi2(l3) — Dark vs Luminous Impostors!
    l_targets = [
        (116061, "HIP 116061 (dark WD/K1V: +36 at l=0.2)", "#1d4ed8", "-o"),
        (116470, "HIP 116470 (dark NS/twin: +27 at l=0.2)", "#dc2626", "-s"),
        (11526,  "HIP 11526 (dark: M3 jumps 2.2$\\rightarrow$6.0)", "#991b1b", "--^"),
        (37725,  "HIP 37725 (Luminous B9/A0V: $-10.9$)",   "#d97706", "-D"),
        (78244,  "HIP 78244 (Hot Impostor + FUV: $-41.0$)", "#b45309", "-X"),
    ]
    for hip, lbl, col, fmt in l_targets:
        lp = s4b[str(hip)]["profiles"]["l3_profile"] if str(hip) in s4b else s4[str(hip)]["tier4c_profiles"]["l3_profile"]
        xs = [float(k) for k in lp.keys()]
        ys = [np.clip(float(v["dchi2_vs_dark"]), -55.0, 65.0) for v in lp.values()]
        ax2.plot(xs, ys, fmt, color=col, lw=1.9, ms=5.0, label=lbl)
    ax2.axhline(0.0, ls="-", lw=0.8, color="#475569")
    ax2.axhline(9.0, ls=":", lw=1.0, color="#111827")
    ax2.axhline(-9.0, ls=":", lw=1.0, color="#b45309")
    ax2.set_xlim(-0.02, 0.52)
    ax2.set_ylim(-52, 82)
    ax2.set_xlabel("Outer-to-Inner Flux Ratio $l_3 = F_3 / F_{\\rm in}$")
    ax2.set_ylabel("$\\Delta\\chi^2(l_3) - \\Delta\\chi^2(0)$ (clipped at $\\pm 60$)")
    ax2.set_title("(b) Photocenter Dilution: Dark vs Luminous Kills")
    ax2.legend(loc="upper left", fontsize=6.7, frameon=True, framealpha=0.92)
    ax2.grid(alpha=0.22)

    # Panel C: Direct CDN77 Gaia DR4 XpContinuousMeanSpectrum (405-950 nm)
    cal = load_dr4_xp_calibrator()
    wl, wb, wr, Bb, Br = cal
    m_pl = (wl >= 405.0) & (wl <= 950.0)
    m_550 = (wl >= 540.0) & (wl <= 560.0)
    xp_list = [
        (11526,  "131473694870545152",  "HIP 11526 (F0, $T\\approx 7350$ K)", "#b91c1c"),
        (116470, "2438803793560274432", "HIP 116470 (F5II, $T\\approx 6470$ K)", "#dc2626"),
        (116061, "2392304793986446336", "HIP 116061 (F0V, $T\\approx 6975$ K)", "#1d4ed8"),
        (117443, "1940801270443114880", "HIP 117443 (A2, $T\\approx 7435$ K)", "#0284c7"),
        (78244,  "4347709876652734464", "HIP 78244 (K-giant + FUV 15.9)", "#d97706"),
    ]
    for hip, sid_s, lbl, col in xp_list:
        row = pd.read_parquet(XP_DIR / f"{sid_s}_dr4_xpcont.parquet").iloc[0]
        fl = wb * (Bb @ np.asarray(row["bp_coefficients"], float)) + wr * (Br @ np.asarray(row["rp_coefficients"], float))
        fn = fl / float(np.median(fl[m_550]))
        ax3.plot(wl[m_pl], fn[m_pl], lw=1.6, color=col, label=lbl)
    ax3.axvspan(405, 460, color="#dbeafe", alpha=0.5, label="Clean 405–460 nm band (0/14 neg)")
    ax3.set_xlim(405, 950)
    ax3.set_ylim(0.0, 2.05)
    ax3.set_xlabel("Wavelength (nm)")
    ax3.set_ylabel("Normalized $F_\\lambda / F_{550\\,\\mathrm{nm}}$")
    ax3.set_title("(c) Direct CDN77 Gaia DR4 XP Continua (405–950 nm)")
    ax3.legend(loc="upper right", fontsize=6.9, frameon=True, framealpha=0.92)
    ax3.grid(alpha=0.22)

    fig.suptitle("Codex 3 Audit, New Hierarchical Triples, Luminous Impostor Kills, and Direct DR4 XP Verification", fontsize=12.0, fontweight="bold", y=0.96)
    p = PLOTS / "fig3_wave10b_new_triples_codex3_and_impostors.png"
    fig.savefig(p, dpi=200)
    plt.close(fig)
    print("Saved", p)


def main():
    s4 = json.loads((CACHE / "step4_joint_murder_board_results.json").read_text())["targets"]
    s4b = json.loads((CACHE / "step4b_deep_forensics_top7.json").read_text())["targets"]
    s4d = json.loads((CACHE / "step4d_hostile_redteam_results.json").read_text())
    s4f = json.loads((CACHE / "step4f_pm_history_and_flags.json").read_text())
    s4g = json.loads((CACHE / "step4g_barycenter_and_ephem.json").read_text())
    s5 = json.loads((CACHE / "step5_xp_sed_luminous_audit.json").read_text())
    make_fig1(s4, s4b, s4d)
    make_fig2(s4d, s4g, s4f)
    make_fig3(s4, s4b, s5)


if __name__ == "__main__":
    main()
