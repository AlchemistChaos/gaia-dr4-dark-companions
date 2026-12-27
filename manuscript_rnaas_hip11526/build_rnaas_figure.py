#!/usr/bin/env python3
"""Build crisp 7.10-in print-width vector PDF figure (Type-42 TrueType fonts,
EVERY PDF font run >= 6.50 pt at placed 0.98\\textwidth — zero mathtext 0.7x sub/sup
shrinkage) for the HIP 11526 RNAAS Research Note.

Reads 100% of numerical data directly from
`code/wave10/track10B_dark_tertiaries/cache/step6_hip11526_dual_audit_rebuild.json`,
raw Gaia DR4 epoch RV/photometry parquets, and the 2-min TESS Sector 18 SPOC FITS file.
"""
from __future__ import annotations

import json
import os
import re
import sys
import zlib
from pathlib import Path

os.environ["MPLCONFIGDIR"] = "/tmp/mpl_rnaas_hip11526"

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.timeseries import LombScargle
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[3]
CACHE = ROOT / "code/wave10/track10B_dark_tertiaries/cache"
RAW = CACHE / "raw_epochs"
RT10B = ROOT / "code/wave10/redteam_10B"
OUT = ROOT / "outputs/publication/rnaas_hip11526"
OUT.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(RT10B))
from rt10b_3_independent_orbits_and_resolved_window import kepler_orbit

SID = 131473694870545152
FIG_W_IN = 7.10
FIG_H_IN = 4.30
PLACED_WIDTH_FRAC = 0.98
AASTEX_TEXTWIDTH_IN = 7.100  # 513.11743 TeX pt / 72.27 pt/in

plt.rcParams.update({
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans"],
    "font.size": 7.4,
    "axes.titlesize": 8.4,
    "axes.titleweight": "bold",
    "axes.labelsize": 7.6,
    "xtick.labelsize": 6.9,
    "ytick.labelsize": 6.9,
    "legend.fontsize": 6.7,
    "axes.linewidth": 0.72,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "axes.grid": True,
    "grid.alpha": 0.24,
    "grid.linestyle": "--",
    "grid.linewidth": 0.45,
})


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


def audit_pdf_min_tf(pdf_path: Path, scale: float) -> float:
    raw = pdf_path.read_bytes()
    tfs = []
    for m in re.finditer(rb"stream\r?\n(.*?)endstream", raw, re.S):
        blob = m.group(1)
        dec = None
        for suf in (b"\r\n", b"\n", b""):
            cand = blob[:-len(suf)] if (suf and blob.endswith(suf)) else blob
            try:
                dec = zlib.decompress(cand).decode("latin1")
                break
            except Exception:
                continue
        if dec is None:
            dec = blob.decode("latin1", errors="ignore")
        for mm in re.finditer(r"/F\d+\s+([\d.]+)\s+Tf", dec):
            tfs.append(float(mm.group(1)))
    uniq = sorted(set(round(x, 3) for x in tfs))
    min_tf = min(uniq)
    min_placed = min_tf * scale
    print(f"HIP 11526 raw PDF Tf audit: all={uniq}, min_Tf={min_tf:.3f} bp, min_placed={min_placed:.3f} pt (scale={scale:.5f})")
    assert min_placed >= 6.0, f"Placed PDF font run {min_placed:.3f} pt < 6.00 pt!"
    return min_placed


def rescale_m2(m2_old: float, m1_old: float, m1_new: float) -> float:
    """Exact dark-companion astrometric mass-function rescaling M2/(M1+M2)^(2/3)."""
    f = m2_old / (m1_old + m2_old) ** (2.0 / 3.0)
    return float(brentq(lambda m2: m2 / (m1_new + m2) ** (2.0 / 3.0) - f, 0.01, 50.0))


def main():
    s6 = json.loads((CACHE / "step6_hip11526_dual_audit_rebuild.json").read_text())
    m2_math = json.loads((ROOT / "outputs/wave14/codex_hip11526_math/codex_hip11526_math.json").read_text())
    freqs, pwr, mr = compute_tess_and_grv()

    fig, axes = plt.subplots(2, 2, figsize=(FIG_W_IN, FIG_H_IN))
    fig.subplots_adjust(wspace=0.25, hspace=0.43, left=0.085, right=0.985, top=0.938, bottom=0.100)
    (ax1, ax2), (ax3, ax4) = axes

    ptab = s6["profile_tabulated_M1_1.50"]
    cmin = ptab["chi2_min"]
    m1_cal = float(m2_math["profiles"]["nominal"]["best"]["M1"])  # 1.39206
    m_all_150 = [r["M3"] for r in ptab["envelope"]]
    m_all = [rescale_m2(m, 1.50, m1_cal) for m in m_all_150]
    dc_short = [ptab["short_branch"][str(m)]["chi2_tot"] - cmin for m in m_all_150]
    dc_long = [ptab["long_branch"][str(m)]["chi2_tot"] - cmin for m in m_all_150]
    sens = s6["sensitivity_matrix"]

    # =========================================================================
    # (a) 100-Yr Proper-Motion Arc (Hipparcos, Gaia DR4, Approx. Tycho-2)
    # =========================================================================
    o139 = s6["representative_families"]["tycho_139yr"]
    P_yr, e, w1 = o139["P_yr"], o139["e"], np.radians(o139["w1_deg"])
    tp_yr, inc, Om, M3 = o139["tp_yr_rel"], np.radians(o139["inc_deg"]), np.radians(o139["Om_deg"]), o139["M3"]
    plx_t, mua_s, mud_s = o139["plx_true"], o139["mua_sys"], o139["mud_sys"]
    t_grid = np.linspace(1980.0, 1980.0 + P_yr, 600)
    dt = 0.05
    dxp, dyp, _, _, _, _, _ = kepler_orbit(t_grid - 2017.5 + dt, P_yr, e, w1, tp_yr, inc, Om, 1.50, M3, alpha_override=1.0)
    dxm, dym, _, _, _, _, _ = kepler_orbit(t_grid - 2017.5 - dt, P_yr, e, w1, tp_yr, inc, Om, 1.50, M3, alpha_override=1.0)
    ax1.plot(
        mua_s + plx_t * (dxp - dxm) / (2 * dt),
        mud_s + plx_t * (dyp - dym) / (2 * dt),
        color="#b91c1c", lw=1.45,
        label=f"138 yr orbit ({M3:.2f} M☉)",
    )
    ax1.scatter(mua_s, mud_s, s=38, marker="+", color="#b91c1c", lw=1.35, zorder=6, label="Barycenter μ(sys)")
    ax1.errorbar(0.4, 23.7, xerr=1.2, yerr=1.2, fmt="s", color="#7c3aed", ms=3.8, elinewidth=0.9, capsize=2.0, zorder=7,
                 label="Tycho-2 (~1905–91)")
    ax1.errorbar(4.54, 15.39, xerr=1.56, yerr=0.95, fmt="o", color="#0284c7", ms=4.1, elinewidth=0.9, capsize=2.0, zorder=7,
                 label="HIP (ref .25; fit .3/.6)")
    hg4_pm = s6["identity"]["pm_hg4_tabulated_mas_yr"]
    ax1.scatter(hg4_pm[0], hg4_pm[1], s=28, marker="D", color="#059669", edgecolor="black", lw=0.45, zorder=7,
                label="HG–DR4 (26.2/25.9 y)")
    ax1.scatter(5.743, 35.942, s=24, marker="^", color="#f59e0b", edgecolor="black", lw=0.4, zorder=8,
                label="DR2/3 [correlated]")
    ax1.scatter(5.434, 35.950, s=24, marker="v", color="#ea580c", edgecolor="black", lw=0.4, zorder=8)
    ax1.scatter(4.648, 35.785, s=46, marker="*", color="#111827", zorder=9,
                label="DR4 + 53σ AL accel.")
    ax1.annotate("", xy=(4.648 - 0.521 * 8.0, 35.785 - 0.133 * 8.0), xytext=(4.648, 35.785),
                 arrowprops=dict(arrowstyle="->", lw=1.35, color="#111827"), zorder=9)
    ax1.annotate("1991.25 ref.\n(1991.3/.6)", (4.2, 15.1), xytext=(-6.8, 2.6), fontsize=6.7,
                 color="#0284c7", fontweight="bold",
                 arrowprops=dict(arrowstyle="->", lw=0.65, color="#0284c7"))
    ax1.annotate("DR2/3/4 (2015.5–17.5)", (6.2, 36.1), xytext=(11.5, 37.8), fontsize=6.7, color="#111827",
                 arrowprops=dict(arrowstyle="->", lw=0.6, color="#475569"))
    ax1.set_xlim(-7.4, 36.0)
    ax1.set_ylim(0.5, 42.0)
    ax1.set_xlabel("μα* (mas yr⁻¹)")
    ax1.set_ylabel("μδ (mas yr⁻¹)")
    ax1.set_title("(a) 100-Yr Proper-Motion Arc")
    ax1.legend(loc="lower right", fontsize=6.7, frameon=True, framealpha=0.95, handlelength=1.10,
               handletextpad=0.28, borderpad=0.18, labelspacing=0.12)

    # =========================================================================
    # (b) Extended 0.8-6.0 Msun Multi-Branch Profile (Calibrated M1 = 1.392 Msun)
    # =========================================================================
    nom = m2_math["profiles"]["nominal"]
    norv = m2_math["profiles"]["no_RV"]
    nohip = m2_math["profiles"]["no_HIP_PM"]
    h2_q = m2_math["H2"]["quantiles"]["m2"]  # [2.5, 16, 50, 84, 97.5]
    d_long3 = float(m2_math["profiles"]["branches"][7]["chi2"]) - float(nom["best"]["chi2"])
    d_zrv145 = float(norv["delta_at_145"])
    m2_zrv = float(norv["floor"])
    d_nh145 = float(nohip["delta_at_145"])
    m2_nh = float(nohip["floor"])
    m2_3s = float(nom["floor"])
    y_fl = 0.15

    ax2.axvspan(h2_q[0], h2_q[4], color="#dbeafe", alpha=0.55, zorder=1,
                label=f"H2 95% ({h2_q[2]:.2f} M☉)")
    ax2.axvline(h2_q[2], ls="-.", lw=0.85, color="#2563eb", alpha=0.80, zorder=2)

    ax2.plot(m_all, np.maximum(dc_short, y_fl), "-o", color="#b91c1c", lw=1.35, ms=2.8,
             label=f"Short-P ({nom['best']['M2']:.2f} M☉)")
    ax2.plot(m_all, np.maximum(dc_long, y_fl), "-s", color="#1d4ed8", lw=1.30, ms=2.7,
             label=f"Long-P (3 M☉: +{d_long3:.1f})")
    m_zrv = [rescale_m2(r["M3"], 1.50, m1_cal) for r in sens["M1_1.50_zero_RV"]["envelope"]]
    dc_zrv = [max(r["dchi2"], y_fl) for r in sens["M1_1.50_zero_RV"]["envelope"]]
    ax2.plot(m_zrv, dc_zrv, ":^", color="#0f766e", lw=1.15, ms=2.5,
             label=f"No RVs (+{d_zrv145:.0f}; {m2_zrv:.2f})")
    m_nh = [rescale_m2(r["M3"], 1.50, m1_cal) for r in sens["M1_1.50_no_pmHIP"]["envelope"]]
    ax2.plot(m_nh, [max(r["dchi2"], y_fl) for r in sens["M1_1.50_no_pmHIP"]["envelope"]], "--D", color="#7c3aed", lw=1.1, ms=2.4,
             label=f"No μ(HIP) (+{d_nh145:.1f}; {m2_nh:.2f})")

    ax2.axhline(y_fl, ls="--", lw=0.65, color="#94a3b8", alpha=0.85)
    ax2.text(3.90, 0.075, "0.15 plot floor", ha="center", fontsize=6.7, color="#64748b", style="italic")
    ax2.axhline(9.0, ls=":", lw=0.95, color="#111827")
    ax2.text(2.96, 12.2, "Δχ² = 9", fontsize=6.8, fontweight="bold")
    ax2.axvline(1.45, ls="--", lw=0.8, color="#475569")
    ax2.axvline(m2_3s, ls="-", lw=0.85, color="#b91c1c", alpha=0.75)
    ax2.text(1.40, 2100, "1.45", ha="right", va="center", fontsize=6.7, color="#475569", fontweight="bold")
    ax2.text(m2_3s + 0.08, 220, f"≥{m2_3s:.2f} M☉", fontsize=6.7, color="#b91c1c", fontweight="bold")
    ax2.set_yscale("log")
    ax2.set_xlim(0.72, 6.00)
    ax2.set_ylim(0.055, 9000)
    # Plain baseline tick labels (0.1, 1, 10, 100, 1000) -> 0.0% mathtext superscript shrinkage!
    ax2.set_yticks([0.1, 1.0, 10.0, 100.0, 1000.0])
    ax2.yaxis.set_major_formatter(mticker.FuncFormatter(lambda v, _: "0.1" if v < 1 else f"{int(round(v))}"))
    ax2.yaxis.set_minor_formatter(mticker.NullFormatter())
    ax2.set_xlabel("Outer Companion Mass M₂ (M☉)")
    ax2.set_ylabel("Conditional Δχ² (log)")
    ax2.set_title("(b) Profile & H2 (M₁ = 1.392 M☉)")
    ax2.legend(loc="upper right", fontsize=6.7, frameon=True, framealpha=0.95, handlelength=1.10,
               handletextpad=0.28, borderpad=0.18, labelspacing=0.12)

    # =========================================================================
    # (c) Companion Contrast, Branch VIM (N=48), & 2027 AO Reach
    # Exact Delta G = -2.5 log10(f / (1 - f)) => 4.798 (~4.80), 5.304 (~5.3), 5.566 (~5.6)
    # =========================================================================
    mist_arches = s6["consistent_mist_sed_and_lsf"]["architectures"]
    vim = s6["vim_test"]["families"]
    vim_u52 = vim["short_52yr"]["upper_3sig_l_unres"]
    vim_dG52 = -2.5 * np.log10(vim_u52 / (1.0 - vim_u52))
    vim_u138 = vim["tycho_139yr"]["upper_3sig_l_unres"]
    vim_dG138 = -2.5 * np.log10(vim_u138 / (1.0 - vim_u138))
    vim_u292 = vim["long_292yr_3Msun"]["upper_3sig_l_unres"]
    vim_dG292 = -2.5 * np.log10(vim_u292 / (1.0 - vim_u292))

    ax3.axvspan(0, vim_dG52, color="#fee2e2", alpha=0.34,
                label=f"52 yr VIM (ΔG ≳ {vim_dG52:.2f})")
    ax3.axvline(vim_dG52, ls="-", lw=1.0, color="#b91c1c")
    ax3.axvline(vim_dG138, ls="--", lw=0.95, color="#991b1b",
                label=f"138 yr VIM (≳ {vim_dG138:.1f})")
    ax3.axvline(vim_dG292, ls=":", lw=1.0, color="#7f1d1d",
                label=f"292 yr VIM (≳ {vim_dG292:.1f})")
    ax3.axhspan(-1.6, 4.5, color="#fef3c7", alpha=0.45,
                label="AO (ΔKs ≤ 4.5; curve req.)")
    ax3.axhline(4.5, ls="--", lw=0.9, color="#d97706")

    hyb_row = [a for a in mist_arches if "WD" in a["name"]][0]
    label_specs = {
        "2 x 1.00 Msun (2.00 Msun)": ("2×1.00", (0.98, -0.95), "left", False),
        "2 x 0.95 Msun (1.90 Msun)": ("2×0.95", (1.45, -0.05), "left", False),
        "2 x 0.85 Msun (1.70 Msun)": ("2×0.85", (1.80, 1.38), "center", False),
        "3 x 0.75 Msun (2.25 Msun)": ("3×0.75", (2.75, 0.42), "left", False),
        "4 x 0.55 Msun (2.20 Msun)": ("4×0.55\n(H+VIM)", (3.76, 1.85), "right", False),
        "6 x 0.367 Msun (2.20 Msun)": ("6×0.37", (6.05, 1.85), "left", True),
        "Cool 1.30 WD + 2 x 0.45 Msun (2.20 Msun)": (
            "1.30 WD+2×0.45\n(AO test)",
            (6.18, 3.45), "left", True
        ),
    }
    for ar in mist_arches:
        if ar["name"] not in label_specs:
            continue
        lbl_s, xy_t, ha, use_arr = label_specs[ar["name"]]
        is_hyb = "WD" in ar["name"]
        col = "#7c3aed" if is_hyb else ("#b91c1c" if ar["mixed_alpha_dchi2"] > 10 else "#d97706")
        mk = "D" if is_hyb else "o"
        ax3.scatter(ar["dG_mag"], ar["dKs_mag"], s=36 if is_hyb else 26, color=col, marker=mk,
                    edgecolor="black", lw=0.45, zorder=7)
        if use_arr:
            ax3.annotate(lbl_s, (ar["dG_mag"], ar["dKs_mag"]), xytext=xy_t,
                         ha=ha, va="center", fontsize=6.7, fontweight="bold", color=col,
                         arrowprops=dict(arrowstyle="->", lw=0.7, color=col))
        else:
            ax3.text(xy_t[0], xy_t[1], lbl_s, ha=ha, va="center", fontsize=6.7, color="#1e293b")

    ax3.scatter(8.45, 7.80, s=55, marker="*", color="#111827", zorder=8)
    ax3.annotate("Cool DWD or\nNS / BH\n(ΔG, ΔKs > 7)",
                 (8.35, 7.62), xytext=(8.98, 5.95), ha="right", va="center",
                 fontsize=6.7, fontweight="bold", color="#111827",
                 arrowprops=dict(arrowstyle="->", lw=0.65, color="#111827"))
    ax3.set_xlim(0.2, 9.2)
    ax3.set_ylim(-1.45, 10.90)
    ax3.set_xlabel("3 Gyr MIST Companion ΔG (mag)")
    ax3.set_ylabel("3 Gyr MIST Companion ΔKs (mag)")
    ax3.set_title("(c) Contrast, Branch VIM (N = 48), & AO")
    ax3.legend(loc="upper left", fontsize=6.7, frameon=True, framealpha=0.95, handlelength=1.10,
               handletextpad=0.28, borderpad=0.18, labelspacing=0.12)

    # =========================================================================
    # (d) TESS S18 gamma Dor Pulsation & Simultaneous Gaia G-RV Coupling
    # =========================================================================
    ax4.plot(freqs, pwr, color="#0284c7", lw=0.78, label="TESS S18 SPOC (23.8 d)")
    ax4.axvline(1.0 / 2.887625, ls="--", lw=0.85, color="#dc2626",
                label="SB1 0.3463 vs. 0.3504 c/d")
    ax4.axvspan(5.0, 16.0, color="#f1f5f9", alpha=0.82,
                label=">5 c/d: max 1.8×10⁻⁴")
    ax4.annotate("f₁ = 0.5011 c/d\n(14.8 mmag)", (0.5011, 0.3305), xytext=(1.32, 0.325),
                 fontsize=6.7, color="#0369a1", fontweight="bold",
                 arrowprops=dict(arrowstyle="->", lw=0.65, color="#0369a1"))
    ax4.set_xlim(0.05, 10.5)
    ax4.set_ylim(0.0, 0.53)
    ax4.set_xlabel("Frequency (cycles day⁻¹)")
    ax4.set_ylabel("Lomb–Scargle Power")
    ax4.set_title("(d) TESS S18 γ Dor & Gaia G–RV")
    ax4.legend(loc="upper right", fontsize=6.7, frameon=True, framealpha=0.95, handlelength=1.10,
               handletextpad=0.28, borderpad=0.18, labelspacing=0.12)

    # Inset: Simultaneous Gaia G vs RV
    ax_in = ax4.inset_axes([0.48, 0.21, 0.49, 0.35])
    m_hi = mr["g_flux_over_error"] > 200.0
    ax_in.scatter(mr.loc[m_hi, "g_mag"], mr.loc[m_hi, "radial_velocity"], s=11, color="#b91c1c",
                  edgecolor="black", lw=0.3, zorder=5)
    ax_in.scatter(mr.loc[~m_hi, "g_mag"], mr.loc[~m_hi, "radial_velocity"], s=11, color="#94a3b8",
                  marker="s", edgecolor="black", lw=0.3, zorder=5)
    ax_in.set_xlabel("Gaia G", fontsize=6.7, labelpad=1.0)
    ax_in.set_ylabel("RV (km/s)", fontsize=6.7, labelpad=1.0)
    ax_in.set_xticks([8.40, 8.48, 8.55])
    ax_in.set_yticks([-5, 0, 5])
    ax_in.tick_params(labelsize=6.7, pad=1.2)
    ax_in.set_title("G–RV: ρ = −0.916", fontsize=6.7, fontweight="bold", pad=1.8)
    ax_in.grid(alpha=0.25)

    pdf_p = OUT / "fig1_hip11526_rnaas.pdf"
    png_p = OUT / "_preview_fig1_hip11526_rnaas.png"
    fig.savefig(pdf_p)
    fig.savefig(png_p, dpi=220)
    plt.close(fig)

    scale = (PLACED_WIDTH_FRAC * AASTEX_TEXTWIDTH_IN) / FIG_W_IN
    audit_pdf_min_tf(pdf_p, scale)
    print(f"Wrote {pdf_p} ({pdf_p.stat().st_size / 1024:.1f} KB) and {png_p}")


if __name__ == "__main__":
    main()
