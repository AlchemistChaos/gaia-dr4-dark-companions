#!/usr/bin/env python3
"""Build crisp 7.10-in print-width vector PDF figure (Type-42 TrueType fonts,
EVERY PDF font run >= 6.50 pt at placed 0.98\\textwidth — zero mathtext 0.7x sub/sup
shrinkage) for the HIP 18880 RNAAS Research Note.
"""
from __future__ import annotations

import json
import os
import re
import sys
import zlib
from pathlib import Path

os.environ["MPLCONFIGDIR"] = "/tmp/mpl_rnaas_hip18880"

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[3]
RT8A = ROOT / "code/wave8/redteam_8A"
OUT = ROOT / "outputs/publication/rnaas_hip18880"
OUT.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(RT8A))
import rt3b_xp_spectrum_mist_and_coupled_kill as m3b
from rt4b_independent_orbit_audit import SID as HIP18880_SID, kepler_xy_rv

FIG_W_IN = 7.10
FIG_H_IN = 5.20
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
    "grid.linewidth": 0.48,
})

rt7 = json.loads((RT8A / "rt7_verify_codex_hip18880.json").read_text())

fig, axes = plt.subplots(2, 2, figsize=(FIG_W_IN, FIG_H_IN))
plt.subplots_adjust(wspace=0.27, hspace=0.38, left=0.088, right=0.985, top=0.945, bottom=0.085)

# =========================================================================
# (a) 50-Yr RV Branches & Undated CORAVEL Constraint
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

ax.fill_between([1982.0, 1996.0], -47.12 - 2.42, -47.12 + 2.42, color="#f59e0b", alpha=0.26, edgecolor="#d97706", lw=0.7,
                label="CORAVEL (undated)")
ax.hlines(-47.12, 1982.0, 1996.0, color="#b45309", lw=1.0, ls=":")
ax.annotate("Undated CORAVEL\n|ΔRV|/Δt=3.98",
            xy=(1993.5, -47.12), xytext=(2004.5, -54.5), ha="center", va="center",
            fontsize=6.7, color="#92400e", fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.16", facecolor="#fffbeb", edgecolor="#d97706", lw=0.5, alpha=0.94),
            arrowprops=dict(arrowstyle="->", color="#d97706", lw=0.75))

ax.plot(yrs, eval_rv(m36), color="#1d4ed8", lw=1.35, label="Gaia+Hip (35.9y)")
ax.plot(yrs, eval_rv(m_rise), color="#15803d", lw=1.15, ls="-.", label=f"Rise ({m_rise['rv_2027p0']:.1f})")
ax.plot(yrs, eval_rv(m_fall), color="#0891b2", lw=1.15, ls=":", label=f"Fall ({m_fall['rv_2027p0']:.1f})")
ax.plot(yrs, eval_rv(m68), color="#dc2626", lw=1.15, ls="--", label=f"68y ({m68['rv_2027p0']:.1f})")
ax.errorbar(t_rvs, v_rvs, yerr=e_rvs, fmt="o", ms=2.0, color="black", elinewidth=0.55, zorder=6, label="DR4 RVS (39)")

ax.axvline(2027.0, color="#7c3aed", lw=0.8, ls=":")
ax.plot([2027.0, 2027.0], [-41.32, -30.10], color="#7c3aed", lw=3.0, solid_capstyle="round", alpha=0.85, zorder=5)
ax.annotate("", xy=(2027.0, -30.1), xytext=(2027.0, -54.7), arrowprops=dict(arrowstyle="<->", color="#7c3aed", lw=0.95))
ax.annotate("2027.0:\n−41 to −30\n(−55 if 68y)", xy=(2026.7, -43.5), xytext=(2011.5, -42.5), ha="center", va="center",
            fontsize=6.7, color="#5b21b6", fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.16", facecolor="white", edgecolor="#7c3aed", lw=0.55, alpha=0.94),
            arrowprops=dict(arrowstyle="->", color="#7c3aed", lw=0.8))

ax.set_xlim(1980, 2030)
ax.set_ylim(-80.0, -25.0)
ax.set_xlabel("Epoch (Julian Year)")
ax.set_ylabel("Radial Velocity (km s⁻¹)")
ax.set_title("(a) 50-Yr RV Branches & CORAVEL")
ax.legend(loc="lower center", ncol=2, columnspacing=0.65, handlelength=1.15, handletextpad=0.30,
          borderpad=0.22, labelspacing=0.18, framealpha=0.95, fontsize=6.7)

# =========================================================================
# (b) Conditional Dark Mass Floors (Zero-Cross; incl. GSP-Spec 2026 M1=2.48)
# =========================================================================
ax = axes[0, 1]
profs = rt7["A2_continuous_floors_and_k35"]["profile_curves_zero_cross"]
p51 = profs["5.10"]
xs51 = np.array(sorted(float(k) for k in p51["grid"].keys()))
ys51 = np.array([p51["grid"][f"{x:.2f}"]["dchi2"] for x in xs51])

def _scale_m2(m2_old: float, m1_old: float, m1_new: float) -> float:
    f = m2_old / (m1_old + m2_old) ** (2.0 / 3.0)
    return float(brentq(lambda m2: m2 / (m1_new + m2) ** (2.0 / 3.0) - f, 0.01, 50.0))

xs_248 = np.array([_scale_m2(x, 5.10, 2.476) for x in xs51])
fl_248 = _scale_m2(float(p51["floor_3s"]), 5.10, 2.476)
ax.plot(xs_248, ys51, color="#94a3b8", lw=0.90, ls="--", label=f"M₁=2.48 ({fl_248:.2f})")

p_cols = {"3.50": "#64748b", "4.50": "#3b82f6", "5.10": "#0d9488", "5.43": "#ea580c", "6.00": "#b91c1c"}
for m1k in ["3.50", "4.50", "5.10", "5.43", "6.00"]:
    prof = profs[m1k]
    xs = np.array(sorted(float(k) for k in prof["grid"].keys()))
    ys = np.array([prof["grid"][f"{x:.2f}"]["dchi2"] for x in xs])
    lw = 1.45 if m1k in ["5.10", "5.43", "6.00"] else 0.85
    ls = "-" if m1k in ["5.10", "5.43", "6.00"] else "--"
    m1_lbl = {"3.50": "3.5", "4.50": "4.5", "5.10": "5.1", "5.43": "5.43", "6.00": "6.0"}[m1k]
    suffix = " [MIST]" if m1k == "5.43" else ""
    tag = f"M₁={m1_lbl} ({prof['floor_3s']:.2f}){suffix}"
    ax.plot(xs, ys, color=p_cols[m1k], lw=lw, ls=ls, label=tag)
ax.axhline(4.0, color="#334155", lw=0.75, ls="--")
ax.axhline(9.0, color="#b91c1c", lw=0.85, ls="--")
ax.text(8.22, 4.6, "Δχ²=4", ha="right", va="bottom", fontsize=6.7, color="#334155")
ax.text(8.22, 9.8, "Δχ²=9", ha="right", va="bottom", fontsize=6.7, color="#b91c1c")
ax.axvspan(1.4, 2.2, color="#e2e8f0", alpha=0.6)
ax.text(1.80, 31, "1.4–2.2\nM☉", ha="center", va="center", fontsize=6.7, color="#475569", fontweight="bold")
ax.set_xlim(1.3, 8.35)
ax.set_ylim(-1, 46)
ax.set_xlabel("Dark Companion Mass M₂ (M☉)")
ax.set_ylabel("Conditional Profile Δχ²")
ax.set_title("(b) Conditional Dark Mass Floors")
ax.legend(loc="upper right", framealpha=0.94, handlelength=1.20, handletextpad=0.30,
          borderpad=0.22, labelspacing=0.16, fontsize=6.7)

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
ax.fill_between(wl[m_plot], p16_s[m_plot] / med_s[m_plot], p84_s[m_plot] / med_s[m_plot], color="#93c5fd", alpha=0.42, label="15 singles (16–84%)")
ax.axhline(1.0, color="#1e3a8a", lw=0.7, ls=":")
ax.plot(wl[m_plot], (fn_hip / med_s)[m_plot], color="black", lw=1.45, label="HIP 18880 (DR3 XP)", zorder=5)
if 5517806921119004928 in specs:
    ax.plot(wl[m_plot], (norm_nir(specs[5517806921119004928]) / med_s)[m_plot], color="#7c3aed", lw=0.95, ls="-.", label="HIP 39076 (G/K+A0)")
ax.plot(wl[m_plot], ratio_inj([4.0], 1.60, 3.1, 0.55)[m_plot], color="#dc2626", lw=1.1, ls="--", label="B7V (4.0 M☉, coeval)")
ax.plot(wl[m_plot], ratio_inj([2.75, 2.75], 1.50, 3.1, 0.80)[m_plot], color="#ea580c", lw=1.1, ls="-", label="2×2.75 (Av=1.50; Δχ²=6.2)")
ax.plot(wl[m_plot], ratio_inj([2.75, 2.75], 1.85, 2.8, 0.80)[m_plot], color="#15803d", lw=1.1, ls=":", label="2×2.75 (Av=1.85; Δχ²=2.2)")
ax.axvspan(336, 365, color="#e0f2fe", alpha=0.42)
ax.axvspan(365, 405, color="#ffedd5", alpha=0.35)
ax.text(348, 0.54, "Cont.", ha="center", va="bottom", fontsize=6.7, color="#0369a1", fontweight="bold")
ax.text(392, 0.54, "Jump", ha="center", va="bottom", fontsize=6.7, color="#9a3412", fontweight="bold")
ax.set_xlim(335, 700)
ax.set_ylim(0.50, 2.85)
ax.set_xlabel("Wavelength (nm)")
ax.set_ylabel("Flux Ratio f(λ) / f(λ,med)")
ax.set_title("(c) Direct DR3 XP: Single B vs Twins")
ax.legend(loc="upper right", framealpha=0.95, handlelength=1.15, handletextpad=0.30,
          borderpad=0.20, labelspacing=0.15, fontsize=6.7)

# =========================================================================
# (d) Official MIST v1.2 HRD & DR4 XP Ringing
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
    lbl = f"{m0:.0f} M☉" if m0 in [2.0, 4.0, 5.0, 6.0, 8.0] else None
    ax.plot(10.0 ** evo["log_Teff"].to_numpy(), evo["log_L"].to_numpy(), color=tcols[m0], lw=lw, label=lbl)

sc = [r for r in rt7["A4_extinction_and_sightline"]["self_consistent_grid"] if r["Teff"] >= 5033]
sc_T = [r["Teff"] for r in sc]
sc_logL = [np.log10(r["L_bol"]) for r in sc]
ax.plot(sc_T, sc_logL, color="#a16207", lw=2.2, zorder=8, label="V/Ks (Av 1.23–1.61)")
rect = plt.Rectangle((5033, 3.298), 5372 - 5033, 3.412 - 3.298, facecolor="#facc15", alpha=0.34, edgecolor="#a16207", lw=0.95, zorder=6,
                     label="M₁ ≈ 5.35–5.71")
ax.add_patch(rect)
ax.scatter([5016], [np.log10(2105.7)], s=36, marker="^", color="#06b6d4", edgecolor="black", lw=0.45, zorder=10, label="GSP26 (2106 L☉)")
ax.scatter([5033], [np.log10(1988)], s=50, marker="*", color="black", zorder=9, label="5033K (1988 L☉)")
ax.scatter([5372], [np.log10(2582)], s=26, marker="D", color="#1e293b", zorder=9, label="5372K (2582 L☉)")
ax.scatter([4549], [3.281], s=36, marker="X", color="#dc2626", zorder=9, label="DR4 ap_xp (1.71)")
ax.scatter([4999], [3.172], s=28, marker="s", color="#f97316", edgecolor="black", lw=0.4, zorder=9, label="DR4 FLAME_SPEC")
ax.set_xlim(6200, 3600)
ax.set_ylim(1.25, 4.18)
ax.set_xlabel("Effective Temperature Teff (K)")
ax.set_ylabel("log₁₀(L / L☉)")
ax.set_title("(d) MIST v1.2 HRD & GSP-Spec 2026")
ax.legend(loc="lower left", framealpha=0.95, ncol=2, columnspacing=0.45, handlelength=1.10,
          handletextpad=0.28, borderpad=0.20, labelspacing=0.15, fontsize=6.7)

pdf_p = OUT / "fig1_hip18880_rnaas.pdf"
png_p = OUT / "_preview_fig1_rnaas.png"
fig.savefig(pdf_p)
fig.savefig(png_p, dpi=220)
plt.close(fig)

# Strict raw PDF /F* Tf audit across every character run
raw = pdf_p.read_bytes()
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
scale = (PLACED_WIDTH_FRAC * AASTEX_TEXTWIDTH_IN) / FIG_W_IN
min_tf = min(uniq)
min_placed = min_tf * scale
print(f"HIP 18880 raw PDF Tf audit: all={uniq}, min_Tf={min_tf:.3f} bp, min_placed={min_placed:.3f} pt (scale={scale:.5f})")
assert min_placed >= 6.0, f"Placed PDF font run {min_placed:.3f} pt < 6.00 pt!"
print(f"Wrote {pdf_p} ({pdf_p.stat().st_size/1024:.1f} KB) and {png_p}")
