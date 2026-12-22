#!/usr/bin/env python3
"""
Part 1.3 v3 (100% Local Sandboxed — Dual-Audit Fixed!):
Rebuild BOTH publication-grade ApJL Revision-1 referee-defense figures for TIC 134100174
inside `code/wave10/tic134100174_referee_prep/` (preserving `outputs/publication/letter_tic134100174/` untouched!):

  1. fig_defense_1_prf_wcs.png:
     - Cleanly SEPARATES differential empirical shifted-template localization (`diff - clean_OOT`,
       origin = clean OOT target PSF) from absolute 3x3 core Gaussian WCS (`diff - Gaia DR4`,
       origin = proper-motion-propagated Gaia DR4 position)!
     - Plots ACTUAL 3x3 core peak (`x_g3, y_g3`) on Panels (b)/(e) (NO Moffat origin mismatch!).
     - Includes the omitted `8.34"` `G = 18.67` neighbor (`Gaia DR3 5407740893733361664`) on
       Panels (a)/(b)/(c)/(d)/(e)/(f) AND explicitly annotates the forced-position template
       chi^2 exclusion (Sec 63: target `21.1` vs `8.34"` star `427.5` vs `53.66"` star `1,491.0`!).
     - Labels internal precision honestly as "Bryson-style empirical shifted-template localization"
       and retains the unresolved sub-arcsec blend caveat!

  2. fig_defense_2_photodyn_reemergence.png:
     - Built from uniform `rtol=1e-10, atol=1e-12` calibrated rebuild (`p3c_calibrated_photodyn_rebuild.json`
       + `photodyn_calibrated_1e10_80draws.npz`) with exact TCB->TDB & 2-component RV jitter!
     - Panel (a): Joint 128-DOF M0 vs M2 mirror comparison (hard `f3>=0` inside solve) separated
       from static RV-only M1/M3 checks (no joint deltas added to RV-only scores).
     - Panel (b): Out-of-sample Sector 10 timing (`80` local Gaussian draws, median half-duration
       `0.16267 d`, threshold `BTJD 1581.93717`, `80/80` concealed in gap).
     - Panel (c): Clean 2000-2030 geometry verification (`ASAS-3` `679` Grade A/B obs + TESS `2019–2026`).
     - Panel (d): 320-yr sampled search (`2000-2320` at `0.1-yr` grid, local Gaussian draws around `M0_A`):
       possible grazing eclipse return in early 2070s and approximately edge-on configuration in mid-2070s.
"""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import numpy as np

REPO = Path(__file__).resolve().parents[3]
OUT = REPO / "code/wave10/tic134100174_referee_prep"
CACHE = OUT / "cache"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.3,
    "axes.titlesize": 10.2,
    "axes.labelsize": 9.2,
    "xtick.labelsize": 8.2,
    "ytick.labelsize": 8.2,
    "legend.fontsize": 7.6,
    "axes.linewidth": 0.9,
})


def make_fig1_prf():
    p2 = json.loads((CACHE / "p2_diff_img_prf_and_asas.json").read_text())
    fig, axes = plt.subplots(2, 3, figsize=(13.8, 8.5), constrained_layout=True)

    for row_i, (sec, lbl_e) in enumerate([
        (9, "Sec 9 Primary (45.1%, J2019.20, 1800 s)"),
        (63, "Sec 63 Secondary (0.92%, J2023.25, 200 s)"),
    ]):
        s_info = p2["sectors"][f"sec{sec}"]
        npz = np.load(CACHE / f"diff_img_prf_sec{sec}.npz")
        oot = npz["img_oot"]
        dif = npz["img_diff"]
        xg, yg = float(npz["x_gaia"]), float(npz["y_gaia"])
        x3, y3 = float(npz["x_diff_3"]), float(npz["y_diff_3"])
        ap = npz["ap_bool"]
        boot_emp = npz["boot_emp"]
        inj_emp = npz["inj_emp"]
        emp = s_info["empirical_shifted_template_diff_minus_oot"]
        g3 = s_info["core_3x3_gaussian_abs_wcs_diff_minus_gaia"]
        fc = s_info["forced_position_template_chi2"]

        # Panel (a)/(d): Direct OOT Image + SPOC Aperture + Gaia DR3/DR4 Stars (incl. 8.34" star!)
        ax0 = axes[row_i, 0]
        vmin_o = max(np.percentile(oot[oot > 0], 5), 5.0)
        ax0.imshow(np.log10(np.maximum(oot, vmin_o)), origin="lower", cmap="viridis", aspect="equal")
        yy, xx = np.where(ap)
        for yk, xk in zip(yy, xx):
            ax0.add_patch(patches.Rectangle((xk - 0.5, yk - 0.5), 1, 1, fill=False, edgecolor="white", lw=0.9, alpha=0.82))
        lbl_8_added, lbl_53_added = False, False
        for st in s_info["stamp_stars"]:
            if st["is_target"]:
                ax0.plot(st["x_px"], st["y_px"], marker="*", ms=11, color="#ffdd00", mec="k", mew=0.6, zorder=11,
                         label="TIC 134100174 (Gaia DR4)")
            elif abs(st["sep_as"] - 8.34) < 0.5:
                ax0.plot(st["x_px"], st["y_px"], marker="^", ms=6.8, color="#ff00ff", mec="k", mew=0.6, zorder=10,
                         label='8.34" G=18.67 star' if not lbl_8_added else None)
                lbl_8_added = True
            elif abs(st["sep_as"] - 53.66) < 1.0:
                ax0.plot(st["x_px"], st["y_px"], marker="o", ms=6.2, color="#ff5555", mec="k", mew=0.6, zorder=10,
                         label='53.66" G=14.89 star' if not lbl_53_added else None)
                lbl_53_added = True
            elif st["sep_as"] < 75.0:
                ax0.plot(st["x_px"], st["y_px"], marker="o", ms=4.5, color="#66d9ff", mec="k", mew=0.4, zorder=9)
        ax0.set_title(f"{'(a)' if row_i==0 else '(d)'} {lbl_e}\nDirect OOT (log₁₀ e⁻/s) + SPOC Aperture", fontweight="bold")
        ax0.set_xlabel("TPF Column (x px)")
        ax0.set_ylabel("TPF Row (y px)")
        ax0.set_xlim(-0.5, 10.5)
        ax0.set_ylim(-0.5, 10.5)
        ax0.legend(loc="upper right", framealpha=0.88, fontsize=7.1)

        # Panel (b)/(e): Difference Image with ACTUAL 3x3 Gaussian Core Peak (NO Moffat mismatch!)
        ax1 = axes[row_i, 1]
        vmax_d = np.max(dif[3:8, 3:8])
        vmin_d = -0.05 * vmax_d
        im1 = ax1.imshow(dif, origin="lower", cmap="inferno", vmin=vmin_d, vmax=vmax_d, aspect="equal")
        plt.colorbar(im1, ax=ax1, fraction=0.046, pad=0.03, label="Lost Flux (e⁻/s)")
        ax1.plot(xg, yg, marker="+", ms=12, mew=2.0, color="#00ffcc", label="Gaia DR4 WCS", zorder=10)
        ax1.plot(x3, y3, marker="x", ms=9.5, mew=1.8, color="#ffdd00", label="Diff 3×3 Core Peak", zorder=11)
        for st in s_info["stamp_stars"]:
            if abs(st["sep_as"] - 8.34) < 0.5:
                ax1.plot(st["x_px"], st["y_px"], marker="^", ms=6.8, mfc="none", mec="#ff66ff", mew=1.4, label='8.34" G=18.67 star', zorder=10)
            elif abs(st["sep_as"] - 53.66) < 1.0:
                ax1.plot(st["x_px"], st["y_px"], marker="o", ms=7.2, mfc="none", mec="#66d9ff", mew=1.5, label='53.66" G=14.89 star', zorder=10)
        ax1.set_title(f"{'(b)' if row_i==0 else '(e)'} Difference Image (OOT − In-Eclipse)\nPeak SNR={s_info['peak_pix_snr']:.1f}, Ap-Sum SNR={s_info['aperture_sum_snr']:.1f}", fontweight="bold")
        ax1.set_xlabel("TPF Column (x px)")
        ax1.set_ylabel("TPF Row (y px)")
        ax1.set_xlim(-0.5, 10.5)
        ax1.set_ylim(-0.5, 10.5)
        ax1.legend(loc="upper right", framealpha=0.88, fontsize=7.1)

        # Panel (c)/(f): Cleanly Separated Differential Empirical Shifted-Template Frame (origin = Clean OOT!)
        # + Explicit Annotation Box for Separate Absolute 3x3 WCS & Forced-Position Template chi^2!
        ax2 = axes[row_i, 2]
        ax2.axhline(0, color="0.75", lw=0.8, ls="--")
        ax2.axvline(0, color="0.75", lw=0.8, ls="--")
        ax2.scatter(boot_emp[:, 0], boot_emp[:, 1], s=10, alpha=0.28, color="#1f77b4", label="200× Cadence Bootstrap")
        ax2.scatter(inj_emp[:, 0], inj_emp[:, 1], s=8, alpha=0.22, color="#2ca02c", label="100× OOT Null+Inj Control")
        ul3 = emp["internal_radial_3sig_UL_as"]
        ax2.add_patch(patches.Circle((0, 0), ul3, fill=False, edgecolor="#1f77b4", lw=1.6, ls="--",
                                     label=f"Internal 3σ UL < {ul3:.2f}\""))
        # Plot actual 8.34" cat (propagated 8.58" S9 / 8.88" S63) star sky position relative to target!
        st8 = [st for st in s_info["stamp_stars"] if abs(st["sep_as"] - 8.34) < 0.5][0]
        p_8 = fc["neighbor_8p34as_G18p67"]["prop_sep_as"]
        p_53 = fc["neighbor_53p66as_G14p89"]["prop_sep_as"]
        ax2.plot(st8["dra_as"], st8["ddec_as"], marker="^", ms=8.5, color="#ff00ff", mec="k", mew=0.7, zorder=11,
                 label=f'8.34" cat ({p_8:.2f}" prop) G=18.67')
        ax2.add_patch(patches.Circle((0, 0), p_8, fill=False, edgecolor="#ff00ff", lw=1.1, ls=":", alpha=0.75))
        ax2.errorbar(emp["dra_as"], emp["ddec_as"],
                     xerr=emp["adopted_internal_1sig_ra_dec"][0], yerr=emp["adopted_internal_1sig_ra_dec"][1],
                     fmt="o", ms=7.2, color="#1f77b4", mec="k", capsize=3, zorder=10,
                     label=f"Diff − CleanOOT: r={emp['r_as']:.2f}\"")
        ax2.plot(0, 0, marker="*", ms=12, color="#ffdd00", mec="k", mew=0.7, zorder=12, label="Clean OOT Target PSF (0,0)")

        # Separate box reporting Absolute 3x3 WCS (diff - Gaia) & Forced-Position 5x5 Template chi^2 (R10-03)!
        c_t = fc["target_TIC134100174"]["chi2_5x5"]
        rc_t = fc["target_TIC134100174"]["rchi2_5x5"]
        c_8 = fc["neighbor_8p34as_G18p67"]["chi2_5x5"]
        c_53 = fc["neighbor_53p66as_G14p89"]["chi2_5x5"]
        if sec == 9:
            box_txt = (f"Separate Abs. 3×3 WCS (Diff−Gaia):\n"
                       f"  r = {g3['r_as']:.2f}\" (CleanOOT−Gaia: {g3['clean_oot_vs_gaia_r_as']:.2f}\")\n"
                       f"Free-shift rχ² = {emp['red_chi2']:.0f} | +50% sub check: r = {emp['neighbor_sub_plus50pct_r_as']:.2f}\"\n"
                       f"Forced 5×5 χ² (2 primary neighbors, prop sep):\n"
                       f"  Tgt: {c_t:,.0f} | {p_8:.2f}\" (8.34\" cat): {c_8:,.0f}\n"
                       f"  {p_53:.2f}\" (53.66\" cat): {c_53:,.0f}")
        else:
            box_txt = (f"Separate Abs. 3×3 WCS (Diff−Gaia):\n"
                       f"  r = {g3['r_as']:.2f}\" (CleanOOT−Gaia: {g3['clean_oot_vs_gaia_r_as']:.2f}\")\n"
                       f"Free-shift rχ² = {emp['red_chi2']:.2f} | Forced tgt rχ² = {rc_t:.2f}\n"
                       f"Forced 5×5 χ² (2 primary neighbors, prop sep):\n"
                       f"  Tgt: {c_t:.1f} | {p_8:.2f}\" (8.34\" cat): {c_8:.1f}\n"
                       f"  {p_53:.2f}\" (53.66\" cat): {c_53:,.1f}")
        ax2.text(0.03, 0.98, box_txt, transform=ax2.transAxes, va="top", ha="left", fontsize=6.2,
                 bbox=dict(boxstyle="round,pad=0.25", fc="#f8f9fc", ec="0.55", alpha=0.95))

        ax2.set_xlim(-13.8, 13.8)
        ax2.set_ylim(-12.5, 16.0)
        ax2.set_aspect("equal")
        ax2.set_xlabel("Differential Δα* (Diff − Clean OOT)  [arcsec]")
        ax2.set_ylabel("Differential Δδ (Diff − Clean OOT)  [arcsec]")
        ax2.set_title(f"{'(c)' if row_i==0 else '(f)'} Differential Shifted-Template Offset\nDiff−OOT r={emp['r_as']:.2f}\" (int. 3σ<{ul3:.2f}\") | {p_8:.2f}\" & {p_53:.2f}\" prop disfavored", fontweight="bold")
        ax2.legend(loc="lower left", fontsize=6.5, framealpha=0.94, ncol=1)

    fig.suptitle("TIC 134100174 — Bryson-Style Empirical Shifted-Template Localization (Separated from Abs. 3×3 WCS; Unresolved Blends Require AO)", fontsize=11.6, fontweight="bold")
    out_png = OUT / "fig_defense_1_prf_wcs.png"
    fig.savefig(out_png, dpi=180, bbox_inches="tight")
    plt.close(fig)
    print("Saved", out_png)


def make_fig2_photodyn():
    p3 = json.loads((CACHE / "p3c_calibrated_photodyn_rebuild.json").read_text())
    mc = np.load(CACHE / "photodyn_calibrated_1e10_80draws.npz")

    fig, axes = plt.subplots(2, 2, figsize=(13.6, 9.2), constrained_layout=True)

    # Panel (a): Joint 128-DOF M0 vs M2 Comparison SEPARATED from Static RV-Only M1/M3 Reference!
    ax = axes[0, 0]
    mb = p3["mirror_branch_audit_physical_f3_nonneg"]
    m0 = p3["preferred_prograde_M0"]
    alt = p3["alternative_prograde_mode"]
    c_m0 = mb["M0_chi2_data_fixed_jit"]
    c_m2 = mb["M2_f3_nonneg_chi2_data_fixed_jit"]
    c_m1_rv = mb["M1_static_bestlabel_chi2_rv_only"]
    c_m3_rv = mb["M3_static_bestlabel_chi2_rv_only"]
    imut_m0 = mb["M0_i_mut_deg"]

    xs_bars = [0.0, 1.0, 2.35, 3.35]
    labels = [
        f"M0 Prograde\n(i_mut={imut_m0:.2f}°)\n[f₃=+0.014]",
        "M2 Flip-Out\n(reopt, HARD f₃=0)\n[Joint 128 DOF]",
        "M1 Flip-In\n(static best-lbl)\n[RV-ONLY]",
        "M3 Flip-Both\n(static best-lbl)\n[RV-ONLY]",
    ]
    vals = [c_m0, c_m2, c_m1_rv, c_m3_rv]
    colors = ["#2ca02c", "#d62728", "#e08214", "#e08214"]
    hatches = ["", "", "//", "//"]
    ax.axvspan(1.68, 4.05, color="#fff4e6", alpha=0.65, zorder=0)
    ax.axvline(1.68, color="0.45", lw=1.2, ls="--", zorder=2)
    bars = ax.bar(xs_bars, vals, color=colors, edgecolor="k", width=0.58, alpha=0.88, zorder=3)
    for b, ht in zip(bars, hatches):
        if ht:
            b.set_hatch(ht)
    ax.set_yscale("log")
    ax.set_ylim(60, 42000)
    ax.set_xlim(-0.55, 3.95)
    ax.set_xticks(xs_bars)
    ax.set_xticklabels(labels, fontsize=7.6)
    ax.set_ylabel("χ² (Joint 128 DOF Left | Static RV-Only Right)")
    ax.set_title("(a) Mirror Audit: Joint M0 vs M2 (f₃ ≥ 0) | Static RV-Only M1/M3", fontweight="bold")
    ax.text(2.85, 19500, "Static RV-Only Checks\n(38 SB2 RVs; NO Joint Δ)", ha="center", va="center", fontsize=7.2,
            color="#8a4100", fontweight="bold", bbox=dict(boxstyle="round,pad=0.24", fc="#fff0db", ec="#cc7a00", alpha=0.95))

    dnll_alt = mb["M2_alternating_delta_neg2lnL"]
    dnll_2s = mb["M2_two_stage_delta_neg2lnL"]
    lbl_vs = [
        f"χ²={c_m0:.1f}\n(rχ²={m0['detail_1e10']['red_chi2']:.2f})",
        f"χ²={c_m2:,.0f} (Δχ²=+{c_m2-c_m0:,.0f})\nFree-jit Δ(−2lnL)=+{dnll_alt:.2f}\n(2-stage: +{dnll_2s:.2f})",
        f"χ²_RV={c_m1_rv:,.1f}\n(RV-only)",
        f"χ²_RV={c_m3_rv:,.1f}\n(RV-only)",
    ]
    for b, v, lv in zip(bars, vals, lbl_vs):
        ax.text(b.get_x() + b.get_width() / 2.0, v * 1.14, lv, ha="center", va="bottom", fontsize=6.9, fontweight="bold")

    cal = m0["calibrated_hessian_1sig"]
    jit = p3["calibrated_rv_jitters_kms"]
    txt = (f"Uniform rtol=10⁻¹⁰ Calibrated Fit (128 DOF, Δχ²₁₁=0.00):\n"
           f"• RV jitter MLE: σ₁={jit['jit_pri']:.2f}, σ₂={jit['jit_sec']:.2f} km/s (rχ²_RV≈1.0)\n"
           f"• m₁/m₂/m₃ = {cal['m1']['med']:.3f}±{cal['m1']['std']:.3f} / {cal['m2']['med']:.3f}±{cal['m2']['std']:.3f} / {cal['m3']['med']:.3f}±{cal['m3']['std']:.3f} M☉\n"
           f"• ω_in = {cal['w_in_deg']['med']:.2f}±{cal['w_in_deg']['std']:.2f}°, e_in = {cal['e_in']['med']:.4f}±{cal['e_in']['std']:.4f}\n"
           f"• i_in(2017.5) = {cal['i_in_deg']['med']:.3f}±{cal['i_in_deg']['std']:.3f}° (alt {alt['i0_deg']:.3f}°, Δχ²={alt['delta_chi2']:.2f})")
    ax.text(0.02, 0.97, txt, transform=ax.transAxes, va="top", ha="left", fontsize=6.8,
            bbox=dict(boxstyle="round,pad=0.28", fc="#f7f9fc", ec="0.55", alpha=0.95))

    # Panel (b): Calibrated Out-of-Sample Sector 10 Downlink Gap Timing Test!
    ax = axes[0, 1]
    s10 = mc["sec10_t"]
    s10_info = p3["oos_sec10_80draws_1e10"]
    gap_lo_end = s10_info["last_pregap_exp_end"]  # 1581.7745
    med_hdur = s10_info["med_half_dur_d"]         # 0.16267 d
    ing_thr = s10_info["zero_pregap_ingress_thr_btjd"]  # 1581.93717
    ax.axvspan(gap_lo_end, 1584.7431, color="#ffcccc", alpha=0.55, label="Sec 10 QUALITY==0 Gap (>1581.7745)")
    ax.axvline(gap_lo_end, color="#d62728", lw=1.6, ls="-")
    ax.axvline(ing_thr, color="#d62728", lw=1.2, ls="--",
               label=f"0 pre-gap ingress thr ({ing_thr:.5f}; +{med_hdur:.5f} d)")
    ax.hlines(2.2, 1581.253, 1581.976, color="0.35", lw=2.8,
              label="Pre-photodyn 3-anchor spread (0.723 d)")
    ax.plot([1581.253, 1581.551, 1581.976], [2.2, 2.2, 2.2], "o", color="0.25", ms=5.5, zorder=8)
    ax.hist(s10, bins=18, color="#0055cc", edgecolor="#002b66", lw=0.7, alpha=0.92,
            label=(f"10⁻¹⁰ OOS Pred. (80 local Gaussian draws)\n"
                   f"{s10_info['btjd_med']:.4f} ± {s10_info['std_min']:.1f} min "
                   f"({s10_info['n_fully_concealed_of_80']}/80 in gap;\n"
                   f"min ingress clearance ≥ {s10_info['ingress_clearance_min_hr']:.2f} h)"))
    ax.set_xlim(1581.05, 1582.38)
    ax.set_ylim(0, 17.5)
    ax.set_xlabel("Sector 10 Secondary Mid-Eclipse Time (BTJD, BJD_TDB − 2457000)")
    ax.set_ylabel("Local Gaussian Draws (N=80)")
    ax.set_title("(b) Out-of-Sample Sector 10 Downlink-Gap Concealment", fontweight="bold")
    ax.legend(loc="upper left", fontsize=7.0, framealpha=0.95)

    # Panel (c): Clean 2000-2030 Geometry Verification (ASAS-3 + TESS 2019-2026; NO invalid Gaia 2014.998 point!)
    ax = axes[1, 0]
    yrs_m = mc["yrs"]
    bp_med = np.median(mc["bp_curves"], axis=0)
    bs_med = np.median(mc["bs_curves"], axis=0)
    bp_lo, bp_hi = np.percentile(mc["bp_curves"], [16, 84], axis=0)
    bs_lo, bs_hi = np.percentile(mc["bs_curves"], [16, 84], axis=0)
    m_z = (yrs_m >= 2000.0) & (yrs_m <= 2030.0)
    ax.plot(yrs_m[m_z], bp_med[m_z], color="#1f77b4", lw=2.0, label="Primary impact param b_pri(t) [med ± 1σ]")
    ax.fill_between(yrs_m[m_z], bp_lo[m_z], bp_hi[m_z], color="#1f77b4", alpha=0.18)
    ax.plot(yrs_m[m_z], bs_med[m_z], color="#ff7f0e", lw=2.0, ls="--", label="Secondary impact param b_sec(t)")
    ax.fill_between(yrs_m[m_z], bs_lo[m_z], bs_hi[m_z], color="#ff7f0e", alpha=0.15)
    ax.axhline(1.794, color="#2ca02c", lw=1.6, ls=":", label="Adopted R₁+R₂ = 1.794 R☉")
    ax.fill_between(yrs_m[m_z], 0, 1.794, color="#d9f2d9", alpha=0.35)
    ax.axvspan(2000.89, 2009.92, color="#e6e6fa", alpha=0.55, label="ASAS-3 (679 Grade A/B: 0/11 dips)")
    ax.errorbar([2019.21, 2021.20], [0.063, 1.018], yerr=[0.045, 0.060], fmt="o", ms=7, color="#1f77b4", mec="k", zorder=10,
                label="TESS PRI (Sec 9, 36)")
    ax.errorbar([2023.25], [1.622], yerr=[0.050], fmt="s", ms=7, color="#ff7f0e", mec="k", zorder=10,
                label="TESS SEC (Sec 63)")
    b25 = p3["reemergence_sampled_320yr_80draws_1e10"]["b_2025_2026_range_rsun"]
    ax.axvspan(2025.1, 2026.3, color="#ffe8cc", alpha=0.45,
               label=f"TESS 2025–26 Nondetections (b={b25[0]:.1f}–{b25[1]:.1f} R☉)")
    ax.set_xlim(2000, 2030)
    ax.set_ylim(0, 6.2)
    ax.set_xlabel("Calendar Year")
    ax.set_ylabel("Sky-Plane Impact Parameter b (R☉)")
    ax.set_title("(c) 2000–2030 Geometry Check (ASAS-3 Archival + TESS 2019–2026)", fontweight="bold")
    ax.legend(loc="upper right", fontsize=7.1, framealpha=0.93, ncol=1)

    # Panel (d): 320-Year Sampled Forecast (2000-2320, 0.1-yr grid)
    ax = axes[1, 1]
    lt_yrs = mc["yrs"]
    lt_i = mc["i_curves"]
    m_lt = lt_yrs <= 2320.0
    for k in range(len(lt_i)):
        ax.plot(lt_yrs[m_lt], lt_i[k, m_lt], color="#1f77b4", alpha=0.09, lw=0.8)
    med_i = np.median(lt_i[:, m_lt], axis=0)
    p16_i = np.percentile(lt_i[:, m_lt], 16, axis=0)
    p84_i = np.percentile(lt_i[:, m_lt], 84, axis=0)
    ax.plot(lt_yrs[m_lt], med_i, color="#0b3c70", lw=2.0, label="Median i_in(t) (80 local Gaussian draws, 10⁻¹⁰)")
    ax.fill_between(lt_yrs[m_lt], p16_i, p84_i, color="#1f77b4", alpha=0.24, label="16–84% Band")
    ax.axhspan(90.0 - 2.03, 90.0 + 2.03, color="#2ca02c", alpha=0.25, label="Eclipsing Corridor (|90°−i| ≲ 2.0°)")
    ax.axhline(90.0, color="#2ca02c", lw=1.2, ls="--")

    re = p3["reemergence_sampled_320yr_80draws_1e10"]
    yr_on = re["first_grazing_secondary_yr"]
    yr_pr = re["first_returning_primary_yr"]
    yr_90 = re["central_90deg_crossing_yr"]
    yr_off = re["last_returning_secondary_yr"]
    yr_c2 = re["cycle2_90deg_yr"]

    ax.annotate("Current TESS\nEpisode", xy=(2019.2, 90.0), xytext=(2008, 60),
                arrowprops=dict(arrowstyle="->", color="k", lw=1.0), fontsize=7.9, fontweight="bold", ha="left")
    ax.annotate(
        (f"Possible Early/Mid-2070s Return\n"
         f"(conditional on M0_A & radii)\n"
         f"1st grazing: {yr_on['med']:.1f}±{yr_on['std']:.1f}\n"
         f"Central ~90°: {yr_90['med']:.1f}±{yr_90['std']:.1f}\n"
         f"Turn-off: {yr_off['med']:.1f}±{yr_off['std']:.1f}"),
        xy=(yr_90["med"], 90.0), xytext=(2122, 72),
        arrowprops=dict(arrowstyle="->", color="#d62728", lw=1.5), fontsize=7.4, fontweight="bold", color="#b2182b",
        bbox=dict(boxstyle="round,pad=0.3", fc="#fff5f5", ec="#d62728", alpha=0.96),
    )
    ax.annotate(f"Cycle-2 Return\n~{yr_c2['med']:.0f}±{yr_c2['std']:.0f}",
                xy=(yr_c2["med"], 90.0), xytext=(2265, 43),
                arrowprops=dict(arrowstyle="->", color="0.3", lw=1.0), fontsize=7.6, ha="center",
                bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="0.7", alpha=0.9))
    ax.set_xlim(2000, 2320)
    ax.set_ylim(22, 105)
    ax.set_xlabel("Calendar Year")
    ax.set_ylabel("Inner Binary Inclination i_in (deg)")
    ax.set_title("(d) 320-yr Sampled Forecast (2000–2320, 0.1-yr Grid; Local Gaussian Draws)", fontweight="bold")
    ax.legend(loc="lower left", fontsize=7.3, framealpha=0.94)

    fig.suptitle("TIC 134100174 — Calibrated Uniform rtol=10⁻¹⁰ Photodynamical Defense (107 AL + 38 SB2 RVs + 3 TESS)", fontsize=12.0, fontweight="bold")
    out_png = OUT / "fig_defense_2_photodyn_reemergence.png"
    fig.savefig(out_png, dpi=180, bbox_inches="tight")
    plt.close(fig)
    print("Saved", out_png)


if __name__ == "__main__":
    make_fig1_prf()
    make_fig2_photodyn()
