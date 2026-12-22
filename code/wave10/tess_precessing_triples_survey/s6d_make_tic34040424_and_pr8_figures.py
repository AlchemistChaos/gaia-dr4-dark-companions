#!/usr/bin/env python3
"""
Part 2.6d (100% Local Sandboxed):
Build TWO publication-grade figures for TIC 34040424 (TYC 6988-542-1 / Gaia DR4 2334050846881528576):
  1. code/wave10/tess_precessing_triples_survey/fig_tic34040424_photodyn_tpf.png (2x3 Paper #2 dossier figure)
  2. outputs/publication/skydex_pr8_tic34040424/figure.webp (< 145 KB!) + _preview_figure.png (2x2 Skydex PR #8 figure)
"""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import numpy as np
import pandas as pd
from PIL import Image

REPO = Path(__file__).resolve().parents[3]
SURV = REPO / "code/wave10/tess_precessing_triples_survey"
PKG = SURV / "tic34040424_package"
LC_PATH = SURV / "tess_lcs/tic_34040424_spoc2min_homogeneous.parquet"
K2A0_PATH = REPO / "code/agy_gamma/staging/pv/NssOrbitalAlternativeValidationCriteriaK2A0__NssOrbitalAlternativeValidationCriteriaK2A0.parquet"
PR8_DIR = REPO / "outputs/publication/skydex_pr8_tic34040424"
PR8_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.2,
    "axes.titlesize": 10.1,
    "axes.labelsize": 9.1,
    "xtick.labelsize": 8.2,
    "ytick.labelsize": 8.2,
    "legend.fontsize": 7.3,
    "axes.linewidth": 0.9,
})

COLS5 = {2: "#1f77b4", 29: "#2ca02c", 69: "#d62728", 96: "#9467bd", 107: "#ff7f0e"}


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


def load_bundle():
    s6b = json.loads((PKG / "s6b_tpf_and_ld_eclipses.json").read_text())
    s6c = json.loads((PKG / "s6c_photodyn_fit.json").read_text())
    ld_npz = np.load(PKG / "ld_eclipse_profiles_pdc.npz")
    pd_npz = np.load(PKG / "tic34040424_photodyn_curves.npz")
    df_lc = pd.read_parquet(LC_PATH)
    k2 = pd.read_parquet(K2A0_PATH)
    k2_row = k2[k2["source_id"] == 2334050846881528576].iloc[0]
    k2_post = np.asarray(k2_row["mutual_inclination_posterior"], dtype=float)
    return s6b, s6c, ld_npz, pd_npz, df_lc, k2_row, k2_post


def plot_primary_panel(ax, s6b, ld_npz, title_prefix="(a)"):
    secs = s6b["ld_primary_fits"]["pdc_free_ld"]["sectors"]
    for s in secs:
        sec = s["sector"]
        dt = ld_npz[f"s{sec}_dt"]
        fl = ld_npz[f"s{sec}_fl"]
        md = ld_npz[f"s{sec}_mod"]
        w40 = s["w40_raw"]["width_hr"]
        if sec == 96:
            ax.plot(dt, fl, ".", ms=1.8, alpha=0.35, color=COLS5[sec])
            order = np.argsort(dt)
            dt_o, md_o = dt[order].copy(), md[order].copy()
            gaps = np.where(np.diff(dt_o) > 0.25)[0]
            for gi in gaps[::-1]:
                dt_o = np.insert(dt_o, gi + 1, np.nan)
                md_o = np.insert(md_o, gi + 1, np.nan)
            ax.plot(dt_o, md_o, ":", lw=1.7, color=COLS5[sec],
                    label=f"S{sec} ({s['year']:.1f}, gap): b/R₁={s['b_over_R1']:.2f}, w₄₀={w40:.2f}h")
        else:
            bx, by = _bin_curve(dt, fl, -5.8, 5.8, 70)
            ax.plot(bx, by, "-", lw=1.9, color=COLS5[sec], alpha=0.92,
                    label=f"S{sec} ({s['year']:.1f}): {s['model_depth_ppt']:.1f} ppt, b/R₁={s['b_over_R1']:.2f}, w₄₀={w40:.2f}h")
            order = np.argsort(dt)
            ax.plot(dt[order], md[order], "--", lw=1.0, color=COLS5[sec], alpha=0.65)
    ax.axhline(-40.0, color="0.55", lw=0.8, ls=":")
    ax.text(-5.6, -37.2, "40-ppt width threshold", fontsize=7.0, color="0.4")
    ax.axhline(0.0, color="0.75", lw=0.7, ls="--")
    ax.set_xlim(-5.8, 5.8)
    ax.set_ylim(-146, 10)
    ax.set_xlabel("Time from Primary Mid-Transit (hours)")
    ax.set_ylabel("Relative PDCSAP Flux (ppt)")
    ax.set_title(f"{title_prefix} 2-min SPOC Primary Transits + LD Fits (rχ²={s6b['ld_primary_fits']['pdc_free_ld']['red_chi2']:.2f})\nRise → Peak (S69) → Turnaround (S96 CCD2 → S107 CCD4)", fontweight="bold")
    ax.legend(loc="lower center", fontsize=6.5, framealpha=0.95)


def plot_secondary_panel(ax, s6b, df_lc, title_prefix="(b)"):
    sec_info = s6b["secondary_occultations"]
    for s in sec_info["sectors"]:
        sec = s["sector"]
        tm = s["t_mid"]
        g = df_lc[(df_lc["sector"] == sec) & (df_lc["quality"] == 0) & np.isfinite(df_lc["btjd"]) & np.isfinite(df_lc["pdc_norm"])].sort_values("btjd")
        t, y = g["btjd"].to_numpy(), g["pdc_norm"].to_numpy()
        mw = np.abs(t - tm) <= 0.25
        m_oot = (np.abs(t - tm) >= 0.14) & (np.abs(t - tm) <= 0.45)
        base = np.polyval(np.polyfit(t[m_oot] - tm, y[m_oot], 1), t[mw] - tm)
        bx, by = _bin_curve((t[mw] - tm) * 24.0, (y[mw] / base - 1.0) * 1000.0, -4.2, 4.2, 42)
        ax.plot(bx, by, "-", lw=1.7, color=COLS5[sec],
                label=f"S{sec} ({s['year']:.1f}): {s['depth_ppt']:.2f}±{s['depth_err_ppt']:.2f} ppt")
    ax.axhline(0.0, color="0.75", lw=0.7, ls="--")
    ax.axhline(-sec_info["weighted_mean_depth_ppt"], color="0.3", lw=1.0, ls=":")
    ax.set_xlim(-4.2, 4.2)
    ax.set_ylim(-10.8, 3.0)
    ax.set_xlabel("Time from Secondary Mid-Occultation (hours)")
    ax.set_ylabel("Relative PDCSAP Flux (ppt)")
    ax.set_title(f"{title_prefix} Periastron Secondary Occultations (Constant Calibrator)\nMean = {sec_info['weighted_mean_depth_ppt']:.2f}±{sec_info['weighted_mean_err_ppt']:.2f} ppt (χ²={sec_info['const_chi2_4dof']:.2f}/4 dof; 0 Dilution Drift)", fontweight="bold")
    ax.legend(loc="lower center", fontsize=6.9, framealpha=0.94)


def plot_tpf_localization_panel(ax, s6b, title_prefix="(c)"):
    tpf = s6b["tpf_difference_image_localization"]
    ax.axhline(0, color="0.75", lw=0.8, ls="--")
    ax.axvline(0, color="0.75", lw=0.8, ls="--")
    ax.add_patch(patches.Circle((0, 0), 13.34, fill=False, edgecolor="#d62728", lw=1.3, ls=":",
                                label='Nearest Gaia star (13.34", G=21.01)'))
    # Plot nearest 13.34" star exact sky position from Sec 69 stamp
    st13 = [st for st in tpf["sec69_sec"]["stamp_stars"] if abs(st["sep_as"] - 13.34) < 0.5][0]
    ax.plot(st13["dra_as"], st13["ddec_as"], marker="^", ms=8.5, color="#d62728", mec="k", mew=0.7, zorder=10)
    ax.annotate('13.34" G=21.01\n(Δχ²=+147 to +579)', xy=(st13["dra_as"], st13["ddec_as"]),
                xytext=(-14.5, 4.8), fontsize=6.8, color="#b2182b", fontweight="bold",
                arrowprops=dict(arrowstyle="->", color="#d62728", lw=1.0))

    for sec, mk in [(2, "o"), (69, "s"), (107, "D")]:
        ep = tpf[f"sec{sec}_pri"]["empirical_shifted_template_diff_minus_oot"]
        es = tpf[f"sec{sec}_sec"]["empirical_shifted_template_diff_minus_oot"]
        ax.errorbar(ep["dra_as"], ep["ddec_as"], xerr=ep["adopted_internal_1sig_ra_dec"][0], yerr=ep["adopted_internal_1sig_ra_dec"][1],
                    fmt=mk, ms=6.2, color=COLS5[sec], mec="k", capsize=2.5, zorder=11,
                    label=f"S{sec} PRI: r={ep['r_as']:.2f}\" (3σ<{ep['internal_radial_3sig_UL_as']:.2f}\")")
        ax.errorbar(es["dra_as"], es["ddec_as"], xerr=es["adopted_internal_1sig_ra_dec"][0], yerr=es["adopted_internal_1sig_ra_dec"][1],
                    fmt=mk, ms=6.2, mfc="white", mec=COLS5[sec], mew=1.6, ecolor=COLS5[sec], capsize=2.5, zorder=9,
                    label=f"S{sec} SEC: r={es['r_as']:.2f}\" (CCD {tpf[f'sec{sec}_sec']['ccd']})")
    ax.plot(0, 0, marker="*", ms=12, color="#ffdd00", mec="k", mew=0.7, zorder=12, label="TIC 34040424 (OOT PSF)")
    ax.text(0.03, 0.03, "CCD 2 (S2,69) vs CCD 4 (S107)\nSEC offset rotates ≈110° -> supports\n~0.1 px systematic (unresolved blends\npossible); 65.4\" star Δχ²=+197..+784",
            transform=ax.transAxes, va="bottom", ha="left", fontsize=6.4,
            bbox=dict(boxstyle="round,pad=0.25", fc="#f8f9fc", ec="0.55", alpha=0.94))
    ax.set_xlim(-15.5, 15.5)
    ax.set_ylim(-14.5, 15.8)
    ax.set_aspect("equal")
    ax.set_xlabel("Differential Δα* (Diff − Clean OOT)  [arcsec]")
    ax.set_ylabel("Differential Δδ (Diff − Clean OOT)  [arcsec]")
    ax.set_title(f"{title_prefix} TPF Difference-Image Localization (S2, S69, S107)\n2 Primary Neighbors Strongly Disfavored (AO Needed for Blends)", fontweight="bold")
    ax.legend(loc="upper right", fontsize=6.4, framealpha=0.93)


def plot_b_and_inc_panel(ax, s6b, s6c, pd_npz, title_prefix="(d)"):
    yrs = pd_npz["yrs"]
    m = (yrs >= 2017.5) & (yrs <= 2036.0)
    ax.plot(yrs[m], pd_npz["b_pri"][m], color="#d62728", lw=2.2, label="3-Body DOP853 b_pri(t)/R₁")
    ax.plot(yrs[m], pd_npz["b_sec"][m], color="#1f77b4", lw=1.6, ls="--", label="3-Body DOP853 b_sec(t)/R₁")
    k_rad = s6b["ld_primary_fits"]["pdc_free_ld"]["k_R2_over_R1"]
    ax.axhline(1.0 + k_rad, color="0.4", lw=1.2, ls=":", label=f"Eclipse limit 1+k = {1+k_rad:.3f}")

    # Plot observed LD b/R1 across all 5 sectors (using exact total uncertainty incl. S96 SAP-PDC sys 0.0392!)
    for s in s6b["ld_primary_fits"]["pdc_free_ld"]["sectors"]:
        err_b = max(float(s.get("b_over_R1_err_total", s["b_over_R1_err"])), 0.015)
        ax.errorbar(s["year"], s["b_over_R1"], yerr=err_b, fmt="o", ms=7.2, color=COLS5[s["sector"]], mec="k", zorder=10)

    ev = s6c["evolution_summary"]
    c90 = ev["instantaneous_90deg_crossings_2024"]
    if len(c90) > 0:
        ax.axvspan(min(c90), max(c90), color="#2ca02c", alpha=0.18)
        ax.axvline(float(np.median(c90)), color="#2ca02c", lw=1.3, ls="-.",
                   label=f"90° crossings ({min(c90):.2f}–{max(c90):.2f}, N={len(c90)})")

    ax2 = ax.twinx()
    ax2.plot(yrs[m], pd_npz["i_in"][m], color="#2ca02c", lw=1.5, alpha=0.65, label="i_in(t) [deg, right]")
    ax2.axhline(90.0, color="#2ca02c", lw=0.7, ls=":", alpha=0.6)
    ax2.set_ylabel("Inner Inclination i_in (deg)", color="#2ca02c")
    ax2.tick_params(axis="y", labelcolor="#2ca02c")
    ax2.set_ylim(87.2, 93.2)

    bf = s6c["best_fit"]
    p = bf["params_dict"]
    pe = s6c["param_1sig_calibrated"]
    br = s6c["all_branch_comparison"]
    nc_vals = [br[k]["delta_neg2lnL_penalized_vs_best"] for k in ("M3_pro_nocross_lt90", "M3_pro_nocross_gt90")
               if isinstance(br.get(k), dict) and "delta_neg2lnL_penalized_vs_best" in br[k]]
    nc_dnll = min(nc_vals) if nc_vals else np.nan
    txt = (f"Preferred {s6c['best_branch']} (rχ²={bf['red_chi2_nominal']:.2f}, {bf['dof_nominal']} nom dof):\n"
           f"• Hard f₁/f₂/f₃ = {bf['f1_phys']:.3f}/{bf['f2_phys']:.4f}/{bf['f3_phys']:.4f} (cap ≤0.15)\n"
           f"• m₁/m₂/m₃ = {p['m1']:.2f}/{p['m2']:.3f}/{p['m3']:.3f} M☉ | i_mut={bf['i_mut_deg']:.1f}±{pe['i_mut_deg']:.1f}°\n"
           f"• R₁={p['R1_rsun']:.3f}±{pe['R1_rsun']:.3f}, R₂={p['R2_rsun']:.3f}±{pe['R2_rsun']:.3f} R☉\n"
           f"• Non-crossing >90° rival Δ(−2lnL_pen) = +{nc_dnll:.1f}")
    ax.text(0.03, 0.97, txt, transform=ax.transAxes, va="top", ha="left", fontsize=6.4,
            bbox=dict(boxstyle="round,pad=0.26", fc="#f7f9fc", ec="0.55", alpha=0.95))

    de_dir = ev["delta_e_in_s2_to_s107_direct"]
    toff_lbl = "Intermittent Turn-Off ~2029" if ev.get("has_intermittent_pri_return") else f"Last Grazing Primary ~{ev['last_pri_grazing_tdb'][:7]}"
    ax.set_xlim(2017.5, 2035.5)
    ax.set_ylim(0.0, 1.85)
    ax.set_xlabel("Calendar Year")
    ax.set_ylabel("Impact Parameter b / R₁")
    ax.set_title(f"{title_prefix} Hard-Constrained DOP853 (10⁻¹⁰) Geometry Fit\n{toff_lbl} | Δe(S2→S107) = {de_dir:+.4f}", fontweight="bold")
    l1, lb1 = ax.get_legend_handles_labels()
    l2, lb2 = ax2.get_legend_handles_labels()
    ax.legend(l1 + l2, lb1 + lb2, loc="lower right", fontsize=6.4, framealpha=0.93)


def plot_etv_apsidal_panel(ax, s6b, s6c, pd_npz, title_prefix="(e)"):
    # Primary & Secondary O-C (non-linear ETVs!) vs simultaneous 3-body DOP853 prediction!
    aps = s6b["ephemeris_and_apsidal"]["apsidal_table"]
    yrs_obs = np.array([x["year"] for x in aps])
    oc_p_obs = np.array([x["oc_pri_min"] for x in aps])
    oc_s_obs = np.array([x["oc_sec_min"] for x in aps])
    dt_sp_obs = np.array([x["dt_sec_minus_pri_d"] for x in aps])

    # Continuous DOP853 primary O-C curve!
    ax.plot(pd_npz["etv_yr"], pd_npz["etv_oc_min"], "-", color="#d62728", lw=1.35, alpha=0.78,
            label="DOP853 3-Body Primary ETV Model")
    ax.plot(yrs_obs, oc_p_obs, "o", ms=7.2, color="#d62728", mec="k", zorder=10,
            label=f"Obs. Primary O−C (ptp={s6b['ephemeris_and_apsidal']['oc_pri_ptp_min']:.1f} min)")
    ax.plot(yrs_obs, oc_s_obs, "s", ms=6.5, color="#1f77b4", mec="k", zorder=10,
            label=f"Obs. Secondary O−C (ptp={s6b['ephemeris_and_apsidal']['oc_sec_ptp_min']:.1f} min)")

    # Show RMS residual of 3-body fit (exact Obs - Pred)!
    bf = s6c["best_fit"]
    rms_p = bf["pri_rms_min"]
    rms_s = bf["sec_rms_min"]

    p_lin_pri = s6b["ephemeris_and_apsidal"]["P_lin_pri_d"]
    ax2 = ax.twinx()
    ax2.plot(yrs_obs, dt_sp_obs, "D--", ms=6.0, color="#2ca02c", lw=1.7, mec="k",
             label=f"(t_sec − t_pri) mod {p_lin_pri:.7f} d [right]")
    ax2.set_ylabel(f"(t_sec − t_pri) mod {p_lin_pri:.7f} d  [days]", color="#2ca02c")
    ax2.tick_params(axis="y", labelcolor="#2ca02c")
    ax2.set_ylim(10.50, 12.25)

    ev = s6c["evolution_summary"]
    ax.text(0.03, 0.97,
            (f"3-Body Fit Accounts for 66-min ETVs:\n"
             f"• PRI RMS = {rms_p:.2f} min | SEC RMS = {rms_s:.2f} min\n"
             f"• +1.217 d (+29.2 h) separation shift\n"
             f"• Mean dω₁/dt = {ev['mean_dw1_dt_s2_to_s107_deg_per_yr']:+.2f}°/yr (305 d M5V)"),
            transform=ax.transAxes, va="top", ha="left", fontsize=6.5,
            bbox=dict(boxstyle="round,pad=0.25", fc="#f4fbf4", ec="#2ca02c", alpha=0.95))

    ax.axhline(0.0, color="0.75", lw=0.7, ls="--")
    ax.set_xlim(2018.0, 2027.4)
    # Full unclipped ETV model range (shows all 145 model points down to ~-96 min with clean air-gap above legend!)
    ymin_etv = min(-124.0, float(np.min(pd_npz["etv_oc_min"])) - 28.0)
    ymax_etv = max(68.0, float(np.max(pd_npz["etv_oc_min"])) + 28.0)
    ax.set_ylim(ymin_etv, ymax_etv)
    ax.set_xlabel("Calendar Year")
    ax.set_ylabel("Eclipse Timing Variation O−C (minutes)")
    ax.set_title(f"{title_prefix} Dynamical ETVs (Full Model Range) & +1.217 d Shift\nSimultaneous 3-Body Fit: PRI/SEC RMS = {rms_p:.2f}/{rms_s:.2f} min", fontweight="bold")
    l1, lb1 = ax.get_legend_handles_labels()
    l2, lb2 = ax2.get_legend_handles_labels()
    ax.legend(l1 + l2, lb1 + lb2, loc="lower left", fontsize=6.1, framealpha=0.94, ncol=2)


def plot_k2a0_and_branches_panel(ax, s6c, k2_post, title_prefix="(f)"):
    bins = np.arange(len(k2_post)) + 0.5
    ax.bar(bins, k2_post, width=1.0, color="#4c78a8", alpha=0.80, label="Gaia DR4 K2A0 Posterior (row 719)")
    ax.axvline(90.0, color="0.45", lw=1.1, ls="--")
    im = s6c["best_fit"]["i_mut_deg"]
    im_e = s6c["param_1sig_calibrated"]["i_mut_deg"]
    ax.axvline(im, color="#d62728", lw=2.2, label=f"Joint DOP853 Fit: i_mut = {im:.1f}±{im_e:.1f}°")
    ax.axvspan(max(0, im - im_e), im + im_e, color="#d62728", alpha=0.18)

    # Annotate K2A0 stats + Symmetric Hard-Constrained Free-Jitter Δ(-2 ln L) Branch Table!
    br = s6c["all_branch_comparison"]
    p_pro = float(np.sum(k2_post[:90]) * 100.0)
    mode_b = int(np.argmax(k2_post))
    def _fmt_br(k, lbl):
        d = br.get(k, {})
        if not isinstance(d, dict) or "delta_neg2lnL_penalized_vs_best" not in d:
            return f"• {lbl}: no feasible fit"
        return f"• {lbl}: Δ(−2lnL_pen)={d['delta_neg2lnL_penalized_vs_best']:+.1f} (χ²_d={d['chi2_data']:.0f})"
    txt = (f"Gaia DR4 K2A0 Validation (strict=True, shared data):\n"
           f"• ΔBIC(K2−K1) = 65.32 | Mode bin = {mode_b}°–{mode_b+1}°\n"
           f"• P(prograde, <90°) = {p_pro:.2f}%\n"
           f"Converged Family Fits (π>0, 0≤f₂,f₃≤0.15):\n"
           f"• M3 Pro cross (pref): χ²_d={s6c['best_fit']['chi2_data']:.1f} (rχ²={s6c['best_fit']['red_chi2_nominal']:.2f})\n"
           f"{_fmt_br('M3_pro_nocross_gt90', 'M3 nocross >90°')}\n"
           f"{_fmt_br('M3_pro_nocross_lt90', 'M3 nocross <90°')}\n"
           f"{_fmt_br('M0_pro_nominal', 'M0 Pro flip')}\n"
           f"{_fmt_br('M2_ret_flip_out', 'M2 Ret')} | {_fmt_br('M1_ret_flip_in', 'M1 Ret').replace('• ', '')}")
    ax.text(0.98, 0.72, txt, transform=ax.transAxes, va="top", ha="right", fontsize=6.0,
            bbox=dict(boxstyle="round,pad=0.25", fc="#f7f9fc", ec="0.55", alpha=0.95))

    ax.set_xlim(0, 180)
    ax.set_ylim(0, max(k2_post) * 1.42)
    ax.set_xlabel("Mutual Inclination i_mut (deg; 180 1°-bins)")
    ax.set_ylabel("Gaia DR4 K2A0 Posterior Probability")
    ax.set_title(f"{title_prefix} Gaia DR4 K2A0 Prograde Posterior vs Joint DOP853 Fit\nConsistent Prograde Architecture (Shared Gaia Data Noted)", fontweight="bold")
    ax.legend(loc="upper right", fontsize=6.9, framealpha=0.94)


def main():
    s6b, s6c, ld_npz, pd_npz, df_lc, k2_row, k2_post = load_bundle()

    # 1. Paper #2 2x3 Comprehensive Figure
    fig, axes = plt.subplots(2, 3, figsize=(15.0, 9.2), constrained_layout=True)
    plot_primary_panel(axes[0, 0], s6b, ld_npz, "(a)")
    plot_secondary_panel(axes[0, 1], s6b, df_lc, "(b)")
    plot_tpf_localization_panel(axes[0, 2], s6b, "(c)")
    plot_b_and_inc_panel(axes[1, 0], s6b, s6c, pd_npz, "(d)")
    plot_etv_apsidal_panel(axes[1, 1], s6b, s6c, pd_npz, "(e)")
    plot_k2a0_and_branches_panel(axes[1, 2], s6c, k2_post, "(f)")

    fig.suptitle("TIC 34040424 (TYC 6988-542-1 / Gaia DR4 2334050846881528576) — TPF Localization, Limb-Darkened Turnaround & Simultaneous 3-Body Photodynamics",
                 fontsize=11.8, fontweight="bold")
    out_p2 = SURV / "fig_tic34040424_photodyn_tpf.png"
    fig.savefig(out_p2, dpi=180, bbox_inches="tight")
    plt.close(fig)
    print("Saved Paper #2 figure:", out_p2)

    # 2. Skydex PR #8 Clean 2x2 Figure (< 145 KB WebP + PNG preview!)
    fig, axes = plt.subplots(2, 2, figsize=(12.6, 8.6), constrained_layout=True)
    plot_primary_panel(axes[0, 0], s6b, ld_npz, "(a)")
    plot_tpf_localization_panel(axes[0, 1], s6b, "(b)")
    plot_etv_apsidal_panel(axes[1, 0], s6b, s6c, pd_npz, "(c)")
    plot_b_and_inc_panel(axes[1, 1], s6b, s6c, pd_npz, "(d)")
    # Add compact Gaia DR4 K2A0 prograde inset in Panel (d) upper right (clean opaque card on top)!
    axes[1, 1].set_ylim(0.0, 2.35)
    ins = axes[1, 1].inset_axes([0.63, 0.66, 0.34, 0.27], zorder=20)
    bins = np.arange(len(k2_post)) + 0.5
    ins.bar(bins[:60], k2_post[:60], width=1.0, color="#4c78a8", alpha=0.85, zorder=21)
    ins.axvline(s6c["best_fit"]["i_mut_deg"], color="#d62728", lw=1.6, zorder=22)
    ins.set_xlim(0, 60)
    ins.set_ylim(0, max(k2_post) * 1.15)
    ins.set_title("Gaia K2A0 (98.1% Prograde)", fontsize=6.5, fontweight="bold", pad=2,
                  bbox=dict(boxstyle="square,pad=0.12", fc="white", ec="none", alpha=0.95))
    ins.set_xlabel("i_mut (deg)", fontsize=6.2, labelpad=1,
                   bbox=dict(boxstyle="square,pad=0.08", fc="white", ec="none", alpha=0.92))
    ins.set_yticks([])
    ins.tick_params(axis="x", labelsize=6.1, pad=1)
    ins.set_facecolor("white")
    ins.patch.set_alpha(0.98)

    fig.suptitle("TIC 34040424 (Gaia DR4 2334050846881528576) — 8-Year Eclipse Turnaround, Changing Eclipse Separation & 3-Body Photodynamics",
                 fontsize=11.0, fontweight="bold")
    prev_png = PR8_DIR / "_preview_figure.png"
    fig.savefig(prev_png, dpi=165, bbox_inches="tight")
    plt.close(fig)

    # Export < 145 KB crisp WebP!
    webp_out = PR8_DIR / "figure.webp"
    im = Image.open(prev_png).convert("RGB")
    # Resize to ~1500 px width for crisp, fast Skydex web rendering under 145 KB
    max_w = 1500
    if im.width > max_w:
        nh = int(round(im.height * (max_w / im.width)))
        im = im.resize((max_w, nh), Image.Resampling.LANCZOS)
    for q in [86, 80, 74, 68, 62, 55, 48]:
        im.save(webp_out, "WEBP", quality=q, method=6)
        sz_kb = webp_out.stat().st_size / 1024.0
        if sz_kb <= 142.0:
            print(f"Saved Skydex PR #8 figure: {webp_out} ({sz_kb:.1f} KB, q={q}, {im.width}x{im.height})")
            break
    else:
        print(f"WARNING: WebP size {webp_out.stat().st_size/1024.0:.1f} KB")


if __name__ == "__main__":
    main()
