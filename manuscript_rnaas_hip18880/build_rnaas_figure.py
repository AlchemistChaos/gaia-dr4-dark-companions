#!/usr/bin/env python3
"""Build single 7.0-in print-width vector PDF figure (Type-42 fonts) for HIP 18880 RNAAS manuscript.
Updated post-independent audit (rt7_verify_codex_hip18880.json):
- Panel (a): Undated CORAVEL horizontal constraint band (NO fabricated dates!) + zero-cross-block
  Gaia-only, CORAVEL rising/falling branches, and P=68 yr branch spanning -30 to -55 km/s at 2027.0.
- Panel (b): Zero-cross-block conditional profile-likelihood Delta-chi2(M2) with continuous 3-sigma
  floors (4.33 / 4.47 / 4.71 Msun at M1 = 5.10 / 5.43 / 6.00 Msun).
- Panel (c): Direct Gaia DR3 XP_SAMPLED (336-700 nm) vs 15 matched singles, showing single B7V
  exclusion alongside coeval 80 Myr near-ZAMS late-B twins (viable at Delta-chi2 = 2.2-7.2).
- Panel (d): Official MIST v1.2 HRD with self-consistent (Teff, Av) Ks/V locus and DR4 XP ringing.
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

os.environ["MPLCONFIGDIR"] = "/tmp/mpl_rnaas_hip18880"

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
RT8A = ROOT / "code/wave8/redteam_8A"
OUT = ROOT / "outputs/publication/rnaas_hip18880"
OUT.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(RT8A))
import rt3b_xp_spectrum_mist_and_coupled_kill as m3b
from rt4b_independent_orbit_audit import SID as HIP18880_SID, kepler_xy_rv

plt.rcParams.update({
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Helvetica", "Arial"],
    "font.size": 7.3,
    "axes.titlesize": 7.7,
    "axes.titleweight": "bold",
    "axes.labelsize": 7.1,
    "xtick.labelsize": 6.5,
    "ytick.labelsize": 6.5,
    "legend.fontsize": 5.3,
    "axes.linewidth": 0.7,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "axes.grid": True,
    "grid.alpha": 0.24,
    "grid.linestyle": "--",
    "grid.linewidth": 0.5,
})

rt7 = json.loads((RT8A / "rt7_verify_codex_hip18880.json").read_text())

fig, axes = plt.subplots(2, 2, figsize=(7.0, 5.55))
plt.subplots_adjust(wspace=0.28, hspace=0.35, left=0.085, right=0.985, top=0.95, bottom=0.085)

# =========================================================================
# (a) 45-Yr RV Branches, Undated CORAVEL Constraint Band & 2027.0 RV Spread
# =========================================================================
ax = axes[0, 0]
df_rv = pd.read_parquet(RT8A / f"raw_epochs/{HIP18880_SID}_rv_single_cdn77.parquet")
rv_g = df_rv[(df_rv["rv_validity_flag"].astype(str).str.lower() == "true") & np.isfinite(df_rv["radial_velocity"])].sort_values("obs_time_rv")
t_rvs = 2010.0 + rv_g["obs_time_rv"].to_numpy(dtype=float) / 365.25
v_rvs = rv_g["radial_velocity"].to_numpy(dtype=float)
e_rvs = rv_g["radial_velocity_error"].to_numpy(dtype=float)

yrs = np.linspace(1980.0, 2030.0, 1000)
t_rel = yrs - 2017.5


def eval_rv(m):
    _, _, rv = kepler_xy_rv(
        t_rel, m["P"], m["e"], np.radians(m["w1_deg"]), m["tp_yr"] - 2017.5,
        np.radians(m["inc_deg"]), np.radians(m["Om_deg"]), m["M1"], m["M2"], m["plx_zp"],
    )
    return rv + m["gamma"]


m36 = rt7["A3_coravel_and_2027_spread"]["gaia_only_branches"]["gaia_only_35p9"]
m68 = rt7["A3_coravel_and_2027_spread"]["gaia_only_branches"]["gaia_only_P68"]
cor_tbl = rt7["A3_coravel_and_2027_spread"]["coravel_joint_table"]
m_rise = [r["fit"] for r in cor_tbl if r["t_mid"] == 1987.0 and r["ordering"] == "rising"][0]
m_fall = [r["fit"] for r in cor_tbl if r["t_mid"] == 1987.0 and r["ordering"] == "falling"][0]

# Undated 1982-1996 OHP CORAVEL velocity constraint band (NO fabricated dates!)
ax.fill_between([1982.0, 1996.0], -47.12 - 2.42, -47.12 + 2.42, color="#f59e0b", alpha=0.26, edgecolor="#d97706", lw=0.7,
                label="Undated CORAVEL band (-47.1±2.4 km/s; Δt=314 d)")
ax.hlines(-47.12, 1982.0, 1996.0, color="#b45309", lw=1.0, ls=":")
ax.annotate("Undated 1980s–90s CORAVEL\n|dRV/dt|=3.98 km/s/yr (JDs unknown)",
            xy=(1993.5, -47.12), xytext=(2000.5, -51.8), ha="center", va="center",
            fontsize=4.6, color="#92400e", fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.17", facecolor="#fffbeb", edgecolor="#d97706", lw=0.5, alpha=0.94),
            arrowprops=dict(arrowstyle="->", color="#d97706", lw=0.75))

ax.plot(yrs, eval_rv(m36), color="#1d4ed8", lw=1.35, label=f"Gaia+Hip only (P={m36['P']:.1f} y, M₂={m36['M2']:.2f} M☉)")
ax.plot(yrs, eval_rv(m_rise), color="#15803d", lw=1.15, ls="-.", label=f"CORAVEL rising (P={m_rise['P']:.1f} y, RV₂₇={m_rise['rv_2027p0']:.1f})")
ax.plot(yrs, eval_rv(m_fall), color="#0891b2", lw=1.15, ls=":", label=f"CORAVEL falling (P={m_fall['P']:.1f} y, RV₂₇={m_fall['rv_2027p0']:.1f})")
ax.plot(yrs, eval_rv(m68), color="#dc2626", lw=1.15, ls="--", label=f"P=68 y branch (disfavored; RV₂₇={m68['rv_2027p0']:.1f})")
ax.errorbar(t_rvs, v_rvs, yerr=e_rvs, fmt="o", ms=2.0, color="black", elinewidth=0.55, zorder=6, label="Gaia DR4 RVS (N=39, CCF=0.981)")

# 2027.0 full predicted RV spread (-30.1 to -54.7 km/s, highlighting -30.1 to -41.3 CORAVEL-consistent core)
ax.axvline(2027.0, color="#7c3aed", lw=0.8, ls=":")
ax.plot([2027.0, 2027.0], [-41.32, -30.10], color="#7c3aed", lw=3.0, solid_capstyle="round", alpha=0.85, zorder=5)
ax.annotate("", xy=(2027.0, -30.1), xytext=(2027.0, -54.7), arrowprops=dict(arrowstyle="<->", color="#7c3aed", lw=0.95))
ax.annotate("2027.0 RV:\n-30 to -41 km/s\n(-55 if P=68 y)", xy=(2026.7, -45.5), xytext=(2014.2, -46.8), ha="center", va="center",
            fontsize=4.9, color="#5b21b6", fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="#7c3aed", lw=0.55, alpha=0.94),
            arrowprops=dict(arrowstyle="->", color="#7c3aed", lw=0.8))

ax.set_xlim(1980, 2030)
ax.set_ylim(-69.5, -26.0)
ax.set_xlabel("Epoch (Julian Year)")
ax.set_ylabel("Radial Velocity (km s$^{-1}$)")
ax.set_title("(a) 45-Yr RV Branches & Undated CORAVEL Constraint")
ax.legend(loc="lower center", bbox_to_anchor=(0.455, 0.01), framealpha=0.94, handlelength=1.4, handletextpad=0.35, borderpad=0.22, labelspacing=0.24, fontsize=4.5)

# =========================================================================
# (b) Conditional Dark Mass Floors (Zero-Cross-Block HGCA + AL + RVS)
# =========================================================================
ax = axes[0, 1]
profs = rt7["A2_continuous_floors_and_k35"]["profile_curves_zero_cross"]
p_cols = {"2.50": "#94a3b8", "3.50": "#64748b", "4.50": "#3b82f6", "5.10": "#0d9488", "5.43": "#ea580c", "6.00": "#b91c1c"}
for m1k in ["2.50", "3.50", "4.50", "5.10", "5.43", "6.00"]:
    prof = profs[m1k]
    xs = np.array(sorted(float(k) for k in prof["grid"].keys()))
    ys = np.array([prof["grid"][f"{x:.2f}"]["dchi2"] for x in xs])
    lw = 1.45 if m1k in ["5.10", "5.43", "6.00"] else 0.85
    ls = "-" if m1k in ["5.10", "5.43", "6.00"] else "--"
    m1_lbl = {"2.50": "2.5", "3.50": "3.5", "4.50": "4.5", "5.10": "5.1", "5.43": "5.43", "6.00": "6.0"}[m1k]
    tag = f"M₁={m1_lbl} M☉ (Δχ²=9: ≥{prof['floor_3s']:.2f})" + (" [MIST]" if m1k in ["5.43", "6.00"] else "")
    ax.plot(xs, ys, color=p_cols[m1k], lw=lw, ls=ls, label=tag)
ax.axhline(4.0, color="#334155", lw=0.75, ls="--")
ax.axhline(9.0, color="#b91c1c", lw=0.85, ls="--")
ax.text(8.15, 4.5, "Δχ²=4", ha="right", va="bottom", fontsize=5.6, color="#334155")
ax.text(8.15, 9.5, "Δχ²=9", ha="right", va="bottom", fontsize=5.6, color="#b91c1c")
ax.axvspan(1.4, 2.2, color="#e2e8f0", alpha=0.6)
ax.text(1.80, 31, "WD/NS", ha="center", va="center", fontsize=5.8, color="#475569", fontweight="bold")
ax.set_xlim(1.4, 8.3)
ax.set_ylim(-1, 44)
ax.set_xlabel("Dark Companion Mass $M_2$ ($M_\\odot$)")
ax.set_ylabel("Conditional Profile $\\Delta\\chi^2$")
ax.set_title("(b) Conditional Dark Mass Floors (Zero-Cross)")
ax.legend(loc="upper right", framealpha=0.92, handlelength=1.55, borderpad=0.28, fontsize=5.0)

# =========================================================================
# (c) Direct Gaia DR3 XP_SAMPLED (336-700 nm): Single B vs Coeval Twins
# =========================================================================
ax = axes[1, 0]
xp_dir = RT8A / "xp_dr3_sampled"
giants = pd.read_parquet(RT8A / "matched_reddening_single_giants_dr3.parquet")
gm_sids = set(giants["source_id"].astype("int64").tolist())
specs = {}
wl = None
for p in sorted(xp_dir.glob("*_dr3_xpsamp.csv")):
    sid = int(p.name.split("_")[0])
    df = pd.read_csv(p).sort_values("wavelength")
    if wl is None:
        wl = df["wavelength"].to_numpy(dtype=float)
    specs[sid] = df["flux"].to_numpy(dtype=float)


def norm_nir(f):
    return f / m3b.band_flux(wl, f, 750.0, 950.0)


fn_hip = norm_nir(specs[HIP18880_SID])
fn_singles = np.array([norm_nir(specs[s]) for s in specs if s in gm_sids and s != HIP18880_SID])
med_s = np.median(fn_singles, axis=0)
p16_s = np.percentile(fn_singles, 16, axis=0)
p84_s = np.percentile(fn_singles, 84, axis=0)
f_nir_hip = m3b.band_flux(wl, specs[HIP18880_SID], 750.0, 950.0)
f_g_base = med_s * f_nir_hip
d_pc = 1000.0 / 0.9198


def ratio_inj(cms, av, rv=3.1, mv_offset=0.0):
    fc = np.zeros_like(wl)
    for cm in cms:
        fc += m3b.ms_spectrum_flux(wl, cm, d_pc, av, rv=rv) * (10.0 ** (-0.4 * mv_offset))
    sc = max((f_nir_hip - m3b.band_flux(wl, fc, 750.0, 950.0)) / f_nir_hip, 0.1)
    return norm_nir(sc * f_g_base + fc) / med_s


m_plot = (wl >= 336) & (wl <= 700)
ax.fill_between(wl[m_plot], p16_s[m_plot] / med_s[m_plot], p84_s[m_plot] / med_s[m_plot], color="#93c5fd", alpha=0.42, label="15 matched singles (16–84%)")
ax.axhline(1.0, color="#1e3a8a", lw=0.7, ls=":")
ax.plot(wl[m_plot], (fn_hip / med_s)[m_plot], color="black", lw=1.45, label="HIP 18880 (DR3 XP, rχ²=1.28)", zorder=5)
if 5517806921119004928 in specs:
    ax.plot(wl[m_plot], (norm_nir(specs[5517806921119004928]) / med_s)[m_plot], color="#7c3aed", lw=0.95, ls="-.", label="Control: HIP 39076 (G/K+A0)")
ax.plot(wl[m_plot], ratio_inj([4.0], 1.60, 3.1, 0.55)[m_plot], color="#dc2626", lw=1.1, ls="--", label="Single B7V (4.0 M☉, coeval; disfavored)")
ax.plot(wl[m_plot], ratio_inj([2.75, 2.75], 1.50, 3.1, 0.80)[m_plot], color="#ea580c", lw=1.1, ls="-", label="Coeval 2×2.75 M☉ (Av=1.50, Δχ²=6.2)")
ax.plot(wl[m_plot], ratio_inj([2.75, 2.75], 1.85, 2.8, 0.80)[m_plot], color="#15803d", lw=1.1, ls=":", label="Coeval 2×2.75 M☉ (Av=1.85, Δχ²=2.2)")
ax.axvspan(336, 365, color="#e0f2fe", alpha=0.42)
ax.axvspan(365, 405, color="#ffedd5", alpha=0.35)
ax.text(350, 0.59, "Balmer\nCont.", ha="center", va="bottom", fontsize=4.7, color="#0369a1", fontweight="bold")
ax.text(385, 0.59, "Balmer\nJump", ha="center", va="bottom", fontsize=4.7, color="#9a3412", fontweight="bold")
ax.set_xlim(335, 700)
ax.set_ylim(0.57, 2.55)
ax.set_xlabel("Wavelength (nm)")
ax.set_ylabel("Flux Ratio $f_\\lambda / f_{\\lambda,\\mathrm{med}}$")
ax.set_title("(c) Direct DR3 XP: Single B vs Coeval Twins")
ax.legend(loc="upper right", framealpha=0.93, handlelength=1.55, borderpad=0.25, fontsize=4.9)

# =========================================================================
# (d) Official MIST v1.2 HRD & DR4 XP Ringing Pathology
# =========================================================================
ax = axes[1, 1]
mdir = RT8A / "mist_iso"
tcols = {2.0: "#94a3b8", 3.0: "#64748b", 4.0: "#2563eb", 5.0: "#0d9488", 6.0: "#d97706", 7.0: "#dc2626", 8.0: "#7c3aed"}
for m0 in [2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0]:
    p = mdir / f"00{int(m0*100):03d}M.track.eep"
    lines = p.read_text().splitlines()
    cols = lines[11].lstrip("#").split()
    df = pd.DataFrame(np.loadtxt(lines[12:]), columns=cols)
    evo = df[(df["phase"] >= 2) & (df["phase"] <= 4)]
    lw = 1.35 if m0 in [5.0, 6.0] else 0.75
    ax.plot(10.0 ** evo["log_Teff"].to_numpy(), evo["log_L"].to_numpy(), color=tcols[m0], lw=lw, label=f"MIST {m0:.0f} M☉")

# Self-consistent (Teff, Av) locus from 4850-5372 K (L_Ks == L_V)
sc = rt7["A4_extinction_and_sightline"]["self_consistent_grid"]
sc_T = [r["Teff"] for r in sc]
sc_logL = [np.log10(r["L_bol"]) for r in sc]
ax.plot(sc_T, sc_logL, color="#a16207", lw=2.2, zorder=8, label="V/Ks-consistent locus (Av=1.0–1.6)")
rect = plt.Rectangle((4850, 3.24), 5372 - 4850, 3.412 - 3.24, facecolor="#facc15", alpha=0.30, edgecolor="#a16207", lw=0.9, zorder=6,
                     label="HIP 18880 plausible M₁≈5.1–5.7 M☉")
ax.add_patch(rect)
ax.scatter([5033], [np.log10(1988)], s=52, marker="*", color="black", zorder=9, label="5033 K, Av=1.23 (L=1,988 L☉)")
ax.scatter([5372], [np.log10(2582)], s=26, marker="D", color="#1e293b", zorder=9, label="StarHorse 5372 K, Av=1.61")
ax.scatter([4549], [3.281], s=36, marker="X", color="#dc2626", zorder=9, label="DR4 ap_xp (29/276 neg. → 1.71)")
ax.scatter([4999], [3.172], s=28, marker="s", color="#f97316", edgecolor="black", lw=0.4, zorder=9, label="DR4 FLAME_SPEC (bad A_G)")
ax.set_xlim(6200, 3600)
ax.set_ylim(1.5, 4.15)
ax.set_xlabel("$T_{\\mathrm{eff}}$ (K)")
ax.set_ylabel("$\\log_{10}(L / L_\\odot)$")
ax.set_title("(d) Official MIST v1.2 HRD & DR4 XP Ringing")
ax.legend(loc="lower left", framealpha=0.92, ncol=2, columnspacing=0.55, handletextpad=0.3, borderpad=0.25, fontsize=4.7)

pdf_p = OUT / "fig1_hip18880_rnaas.pdf"
png_p = OUT / "_preview_fig1_rnaas.png"
fig.savefig(pdf_p)
fig.savefig(png_p, dpi=220)
plt.close(fig)
print(f"Wrote {pdf_p} ({pdf_p.stat().st_size/1024:.1f} KB) and {png_p}")
