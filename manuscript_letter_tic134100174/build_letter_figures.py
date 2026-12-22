#!/usr/bin/env python3
"""
Generate 3 publication-grade vector PDF figures (+ 300-DPI PNG previews)
for the ApJL / arXiv Letter on TIC 134100174 (Gaia DR4 5407740790666066816):
  1. fig1_tess_eclipse_evolution.pdf
  2. fig2_centroids_and_quadruple.pdf
  3. fig3_nbody_dynamics_and_sec10.pdf
Incorporates every Final Dual Sign-Off catch (A1-A5): dynamic OOT neighbor centroid
(no hardcoded pixel coordinates), all 7 retrospective windows incl. S99 Pri, frozen OOT
conditional sensitivities, RP-band contaminant check, 0/2,357 empirical broad-box count
(no independence-product P_chance), J2017.5 i_mut=44.42 deg, linear vs N-body chi2
comparison, and all 3 Sector 10 anchor constructions (0.723 d spread).
"""
from __future__ import annotations

import json
import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/mpl_letter_tic134100174")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.patches import Circle, Rectangle
import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parent
CACHE = REPO / "code/wave9/track9B/cache"
LC = CACHE / "archival_lcs"
OUT = REPO / "outputs/publication/letter_tic134100174"
OUT.mkdir(parents=True, exist_ok=True)

SID = 5407740790666066816
SID_STAR4 = 5407740756303394560

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.5,
    "axes.titlesize": 8.9,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.4,
    "xtick.labelsize": 7.8,
    "ytick.labelsize": 7.8,
    "legend.fontsize": 6.6,
    "axes.linewidth": 0.85,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "axes.grid": True,
    "grid.alpha": 0.22,
    "grid.linestyle": "--",
    "grid.linewidth": 0.6,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})


def save_both(fig: plt.Figure, stem: str):
    pdf_p = OUT / f"{stem}.pdf"
    png_p = OUT / f"_preview_{stem}.png"
    fig.savefig(pdf_p, bbox_inches="tight", dpi=300)
    fig.savefig(png_p, bbox_inches="tight", dpi=240)
    plt.close(fig)
    print(f"Saved -> {pdf_p.name} ({pdf_p.stat().st_size/1024:.1f} KB) & {png_p.name}")


def despike_isolated(rel: np.ndarray, n_sig: float = 6.0) -> np.ndarray:
    s = pd.Series(rel)
    med = s.rolling(15, center=True, min_periods=5).median().to_numpy()
    diff = rel - med
    mad = float(1.4826 * np.median(np.abs(diff)))
    return np.abs(diff) <= max(n_sig * mad, 0.008)


# =============================================================================
# FIGURE 1: TESS ECLIPSE EVOLUTION (2019 -> 2021 -> 2023 -> ALL 7 2025-2026 WINDOWS)
# =============================================================================
def build_fig1():
    st2 = json.loads((CACHE / "t2_stage2_verified_rebuild.json").read_text())
    curves = np.load(CACHE / "t2_stage2_eclipse_curves.npz")
    tpf36 = np.load(CACHE / "t2_sec36_tpf_check.npz")
    df = pd.read_parquet(LC / f"tess_{SID}.parquet")

    fit = st2["eclipse_modeling_stage2"]["fit_nominal_integrated"]
    inj = st2["retrospective_injection_recovery"]

    fig = plt.figure(figsize=(8.3, 6.9))
    gs = gridspec.GridSpec(2, 2, hspace=0.36, wspace=0.30)

    # Panel (a): 2019-03-17 Sector 9 Primary (1800s SPOC) — "Near-Central" (A1)
    ax = fig.add_subplot(gs[0, 0])
    t9m = fit["sec9"]["t_mid"]
    dt9 = (curves["t9"] - t9m) * 24.0
    ax.scatter(dt9, curves["y9"], s=15, c="#0F172A", alpha=0.90, zorder=3, label="TESS-SPOC SAP (1800 s)")
    ax.plot(dt9, curves["m9"], color="#DC2626", lw=1.85, zorder=4, label=f"Integ. fit ($b={fit['sec9']['b_rsun']:.2f}\\,R_\\odot$, RMS 0.23 ppt)")
    ax.set_xlim(-12.5, 12.5)
    ax.set_ylim(0.41, 1.045)
    ax.set_xlabel("Hours from Mid-Eclipse (BTJD 1559.5123)")
    ax.set_ylabel("Normalized Flux")
    ax.set_title("(a) 2019 Mar 17 (Sec 9, Pri): Near-Central 45.1%")
    ax.text(0.035, 0.56, "Depth: $45.1\\%$\n$T_{14}=10.78\\,$h\n$|90^\\circ-i|=0.05^\\circ$",
            transform=ax.transAxes, fontsize=7.0, va="center",
            bbox=dict(boxstyle="round,pad=0.25", fc="#F8FAFC", ec="#94A3B8", lw=0.75))
    ax.legend(loc="lower center", frameon=True, framealpha=0.95, fontsize=6.7)

    # Panel (b): 2021-03-13 Sector 36 Primary (600s CCD-border rescue + dynamic OOT centroid!)
    ax = fig.add_subplot(gs[0, 1])
    t36m = fit["sec36"]["t_mid"]
    dt36 = (curves["t36"] - t36m) * 24.0
    ax.scatter(dt36, curves["y36"], s=7.5, c="#0284C7", alpha=0.58, zorder=2, label="Active edge $x=4$ (600 s)")
    ax.plot(dt36, curves["m36"], color="#DC2626", lw=1.85, zorder=4, label=f"Free-dil fit ($b=1.02\\,R_\\odot$, $f_{{\\rm dil}}=0.80$)")
    ax.plot(dt36, curves["m36_null"], color="#475569", ls="--", lw=1.4, zorder=3, label="Constant-$b$ null ($b_{36}=b_9$, $\\Delta\\chi^2=+1491$)")
    ax.set_xlim(-12.5, 12.5)
    ax.set_ylim(0.795, 1.022)
    ax.set_xlabel("Hours from Mid-Eclipse (BTJD 2287.2872)")
    ax.set_ylabel("Normalized Flux")
    ax.set_title("(b) 2021 Mar 13 (Sec 36, Pri): $T_{14}=8.88\\,$h")
    ax.text(0.965, 0.56, "$|90^\\circ-i|=0.85^\\circ$\nRMS $1.65\\,$ppt\n(null $4.13\\,$ppt)",
            transform=ax.transAxes, fontsize=6.7, ha="right", va="center",
            bbox=dict(boxstyle="round,pad=0.22", fc="#F8FAFC", ec="#94A3B8", lw=0.75))
    ax.legend(loc="lower center", frameon=True, framealpha=0.95, fontsize=6.4)

    # Compute neighbor PSF centroid dynamically from cached img_oot (NO hardcoded coordinates! A1)
    oot_img = tpf36["img_oot"]
    sub_nb = np.maximum(oot_img[3:8, 1:4] - 181.7, 0.0)
    yy_nb, xx_nb = np.mgrid[3:8, 1:4]
    cx_nb = float(np.sum(xx_nb * sub_nb) / np.sum(sub_nb))
    cy_nb = float(np.sum(yy_nb * sub_nb) / np.sum(sub_nb))

    ins = ax.inset_axes([0.04, 0.37, 0.25, 0.36])
    ins.imshow(tpf36["img_diff"], origin="lower", cmap="inferno", aspect="equal")
    ins.axvline(4.5, color="#22D3EE", ls="--", lw=1.0)
    ins.plot(tpf36["target_xy"][0], tpf36["target_xy"][1], "*", color="#22D3EE", ms=5.5)
    ins.plot(cx_nb, cy_nb, "+", color="#FDE047", ms=5.2, mew=1.15)
    ins.set_xlim(0.5, 8.5); ins.set_ylim(1.5, 9.5)
    ins.set_xticks([]); ins.set_yticks([])
    ins.set_title("Diff (1.48 px off)", fontsize=5.9, pad=1.8, color="#0F172A")

    # Panel (c): 2023 Sector 63 (Primary nondetection vs Secondary Grazing 9.2 ppt!)
    ax = fig.add_subplot(gs[1, 0])
    g63 = df[(df["sector"] == 63) & (df["quality"] == 0)].sort_values("btjd")
    t63p = inj["Sec63_2023_PRI"]["t_pred_btjd"]
    t63s = fit["sec63s"]["t_mid"]

    def bin_lc(g, tc, col="sap_flux", step_hr=0.25):
        w = g[np.abs(g["btjd"] - tc) <= 0.45]
        oot = np.abs(w["btjd"] - tc) > 0.20
        med_f = np.nanmedian(w.loc[oot, col]) if oot.sum() >= 5 else np.nanmedian(w[col])
        y = (w[col].to_numpy() / med_f - 1.0) * 1000.0
        dt = (w["btjd"].to_numpy() - tc) * 24.0
        bins = np.arange(-9.5, 9.75, step_hr)
        bx, by = [], []
        for b0, b1 in zip(bins[:-1], bins[1:]):
            m = (dt >= b0) & (dt < b1)
            if m.sum():
                bx.append(0.5 * (b0 + b1)); by.append(np.median(y[m]))
        return np.array(bx), np.array(by)

    bxp, byp = bin_lc(g63, t63p)
    bxs, bys = bin_lc(g63, t63s)
    dt63m = (curves["t63s"] - t63s) * 24.0
    ax.axhline(3.2, color="#94A3B8", ls=":", lw=0.8)
    ax.scatter(bxp, byp + 3.2, s=12, c="#64748B", alpha=0.85, label="Primary (Mar 11, +3.2 ppt): Nondet. (cond. 2.8 ppt)")
    ax.scatter(bxs, bys, s=14, c="#0F172A", alpha=0.92, zorder=3, label="Secondary (Apr 02, 15-min bin): 9.2 ppt")
    ax.plot(dt63m, (curves["m63s"] - 1.0) * 1000.0, color="#DC2626", lw=1.85, zorder=4, label=f"Integ. fit ($b=1.62\\,R_\\odot$, $T_{{14}}=3.38\\,$h)")
    ax.set_xlim(-8.8, 8.8)
    ax.set_ylim(-14.2, 5.8)
    ax.set_xlabel("Hours from Conjunction (2023)")
    ax.set_ylabel("$\\Delta$ Flux (ppt)")
    ax.set_title("(c) 2023 (Sec 63): Pri Nondet., Sec 9.2 ppt ($1.84^\\circ$)")
    ax.legend(loc="lower center", frameon=True, framealpha=0.95, fontsize=6.3)

    # Panel (d): ALL 7 Retrospective 2025-2026 Windows (INCLUDING S99 Pri! A4)
    ax = fig.add_subplot(gs[1, 1])
    stack = [
        ("S89 Sec (2025-02)", [89], inj["Sec89_2025_SEC"]["t_pred_btjd"], 13.5, "#1D4ED8", "sens 2.0"),
        ("S89 Pri (2025-03)", [89], inj["Sec89_2025_PRI"]["t_pred_btjd"], 9.0, "#0284C7", "sens 1.5"),
        ("S90 Sec (2025-03)", [90], inj["Sec90_2025_SEC"]["t_pred_btjd"], 4.5, "#0D9488", "sens 1.0"),
        ("S99 Sec (2026-01)†", [99], inj["Sec99_2026_SEC"]["t_pred_btjd"], 0.0, "#059669", "sens 0.4"),
        ("S99 Pri (2026-01)", [99], inj["Sec99_2026_PRI"]["t_pred_btjd"], -4.5, "#65A30D", "sens 5.6"),
        ("S110 Pri (2026-11)*", [110], inj["Sec110_2026_PRI"]["t_pred_btjd"], -9.0, "#D97706", "sens 1.2"),
        ("S110+111 Sec (2026-11)†", [110, 111], inj["Sec111_2026_SEC"]["t_pred_btjd"], -13.5, "#7C3AED", "cov 35/41"),
    ]
    for lbl, secs, tc, off, col, ustr in stack:
        for s in secs:
            g = df[(df["sector"] == s) & (df["quality"] == 0)].sort_values("btjd")
            w = g[np.abs(g["btjd"] - tc) <= 0.48].copy()
            if len(w) < 8:
                continue
            f_arr = w["flux"].to_numpy()
            t_arr = w["btjd"].to_numpy()
            ok_sp = despike_isolated(f_arr / np.nanmedian(f_arr) - 1.0)
            t_arr, f_arr = t_arr[ok_sp], f_arr[ok_sp]
            oot = np.abs(t_arr - tc) > 0.20
            med_f = np.nanmedian(f_arr[oot]) if oot.sum() >= 5 else np.nanmedian(f_arr)
            y = (f_arr / med_f - 1.0) * 1000.0
            dt = (t_arr - tc) * 24.0
            bins = np.arange(-9.6, 9.8, 0.45)
            bx, by = [], []
            for b0, b1 in zip(bins[:-1], bins[1:]):
                m = (dt >= b0) & (dt < b1)
                if m.sum():
                    bx.append(0.5 * (b0 + b1)); by.append(np.median(y[m]))
            ax.plot(bx, np.array(by) + off, ".-", ms=2.2, lw=0.8, color=col)
        ax.axhline(off, color="#CBD5E1", lw=0.55, zorder=0)
        ax.text(-9.2, off + 1.05, lbl, fontsize=5.8, color=col, fontweight="bold", va="bottom")
        ax.text(9.2, off + 1.05, ustr, fontsize=5.7, color="#334155", ha="right", va="bottom")

    t111 = inj["Sec111_2026_SEC"]["t_pred_btjd"]
    g_lo = (4370.6665 - t111) * 24.0
    g_hi = (4370.8862 - t111) * 24.0
    ax.add_patch(Rectangle((g_lo, -16.4), g_hi - g_lo, 4.4, fc="#FCA5A5", ec="none", alpha=0.45, zorder=1))
    ax.text(0.5 * (g_lo + g_hi), -16.2, "0.22d\ngap", fontsize=5.3, color="#991B1B", ha="center", va="bottom")

    ax.axvline(0.0, color="#DC2626", ls="--", lw=0.9, alpha=0.6)
    ax.set_xlim(-9.6, 9.6)
    ax.set_ylim(-16.8, 17.2)
    ax.set_xlabel("Hours from N-Body Predicted Conjunction")
    ax.set_ylabel("$\\Delta$ Flux + Offset (ppt)")
    ax.set_title("(d) 2025–2026 Retrospective: All 7 Windows")

    save_both(fig, "fig1_tess_eclipse_evolution")


# =============================================================================
# FIGURE 2: SPOC CENTROID OFFSETS & CANDIDATE WIDE FOURTH COMPANION (A2 & A3)
# =============================================================================
def build_fig2():
    st2 = json.loads((CACHE / "t2_stage2_verified_rebuild.json").read_text())
    field = pd.read_parquet(CACHE / "gaia_dr3_field_10arcmin_tic134100174.parquet")

    s4 = st2["star4_quadruple_dr4"]
    cent = st2["spoc_centroids_and_beb"]

    ra0, dec0 = 150.1604445, -48.9769995
    cosd = np.cos(np.radians(dec0))
    field["dra_as"] = (field["RA_ICRS"] - ra0) * cosd * 3600.0
    field["ddec_as"] = (field["DE_ICRS"] - dec0) * 3600.0
    g0_mag = 9.685
    field["max_beb_ppt"] = 1000.0 * 10.0 ** (-0.4 * (field["Gmag"] - g0_mag)) / (1.0 + 10.0 ** (-0.4 * (field["Gmag"] - g0_mag)))

    fig = plt.figure(figsize=(8.3, 6.9))
    gs = gridspec.GridSpec(2, 2, hspace=0.36, wspace=0.33)

    # Panel (a): 2' Sky Map — Field Contaminants & Cand. 4th Star (A2: RP-band 11.4 ppt noted; A3: Cand. 4th star!)
    ax = fig.add_subplot(gs[0, 0])
    nb = field[(field["Source"] != str(SID)) & (field["Source"] != str(SID_STAR4)) & (np.abs(field["dra_as"]) <= 66) & (np.abs(field["ddec_as"]) <= 66)]
    st4_row = field[field["Source"] == str(SID_STAR4)].iloc[0]

    ax.add_patch(Circle((0, 0), 15.24, fc="#DBEAFE", ec="#2563EB", ls="--", lw=1.0, alpha=0.45, zorder=1))
    ax.add_patch(Circle((0, 0), 21.0, fc="none", ec="#94A3B8", ls=":", lw=0.9, zorder=1))
    ax.scatter(nb["dra_as"], nb["ddec_as"], s=np.clip((19.5 - nb["Gmag"]) ** 2 * 2.1, 8, 85),
               c=np.log10(np.maximum(nb["max_beb_ppt"], 0.1)), cmap="viridis", vmin=-0.6, vmax=1.2,
               alpha=0.85, edgecolors="#1E293B", lw=0.35, zorder=3)
    ax.scatter([0], [0], marker="*", s=135, c="#DC2626", edgecolors="black", lw=0.6, zorder=6, label="TIC 134100174 (G=9.68)")
    ax.scatter([st4_row["dra_as"]], [st4_row["ddec_as"]], marker="D", s=55, c="#F59E0B", edgecolors="black", lw=0.7, zorder=6, label="Cand. 4th star (58.3\", 7210 AU)")

    ax.annotate("0 stars $<15.2$\"", xy=(11.0, 10.5), xytext=(62, 24),
                arrowprops=dict(arrowstyle="->", color="#1D4ED8", lw=0.9), fontsize=6.3, fontweight="bold", color="#1E3A8A",
                bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#2563EB", alpha=0.94))
    b60 = nb[nb["_r"] <= 60.0].sort_values("Gmag").iloc[0]
    ax.annotate("53.7\", G=14.9\n8.1 G / 11.4 RP ppt\n(>22x outside cent.)", xy=(b60["dra_as"], b60["ddec_as"]),
                xytext=(-13, 17), arrowprops=dict(arrowstyle="->", color="#334155", lw=0.9),
                fontsize=5.8, color="#0F172A", bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="#64748B", alpha=0.94))
    ax.annotate("Cand. wide M5V\n5407740756303394560", xy=(st4_row["dra_as"], st4_row["ddec_as"]),
                xytext=(58, -56), arrowprops=dict(arrowstyle="->", color="#B45309", lw=1.0),
                fontsize=6.1, fontweight="bold", color="#92400E",
                bbox=dict(boxstyle="round,pad=0.18", fc="#FEF3C7", ec="#D97706", alpha=0.95))

    ax.set_xlim(68, -68)
    ax.set_ylim(-68, 68)
    ax.set_aspect("equal")
    ax.set_xlabel("$\\Delta\\alpha\\cos\\delta$ (arcsec, East left)")
    ax.set_ylabel("$\\Delta\\delta$ (arcsec, North up)")
    ax.set_title("(a) 2' Field Map & Cand. 4th Star")
    ax.legend(loc="upper left", fontsize=5.9, framealpha=0.94)

    # Panel (b): TESS-SPOC Aperture-Photocenter Offsets (A2 precise wording!)
    ax = fig.add_subplot(gs[0, 1])
    c9 = cent["sectors"]["Sec9_Primary"]["regression_exact"]
    c63 = cent["sectors"]["Sec63_Secondary"]["regression_exact"]
    c63m = cent["sectors"]["Sec63_Secondary"]["mean_diff_exact"]

    ax.add_patch(Circle((0, 0), c63m["ul3_as"], fc="#DBEAFE", ec="#2563EB", ls=":", lw=1.1, alpha=0.30, label=f"Sec 63 mean-diff $3\\sigma$ (<{c63m['ul3_as']:.2f}\")"))
    ax.add_patch(Circle((0, 0), c63["ul3_as"], fc="#BFDBFE", ec="#1D4ED8", ls="--", lw=1.3, alpha=0.35, label=f"Sec 63 reg. $3\\sigma$ (<{c63['ul3_as']:.2f}\")"))
    ax.add_patch(Circle((0, 0), c9["ul3_as"], fc="#FECACA", ec="#DC2626", ls="-", lw=1.3, alpha=0.55, label=f"Sec 9 reg. $3\\sigma$ (<{c9['ul3_as']:.2f}\")"))

    ax.errorbar([c9["dx_as"]], [c9["dy_as"]], xerr=[c9["sdx_as"]], yerr=[c9["sdy_as"]],
                fmt="o", ms=5.5, color="#DC2626", ecolor="#DC2626", capsize=2.5, zorder=5, label=f"Sec 9 Pri ($r={c9['r_as']:.2f}$\")")
    ax.errorbar([c63["dx_as"]], [c63["dy_as"]], xerr=[c63["sdx_as"]], yerr=[c63["sdy_as"]],
                fmt="s", ms=5.5, color="#1D4ED8", ecolor="#1D4ED8", capsize=2.5, zorder=5, label=f"Sec 63 Sec ($r={c63['r_as']:.2f}$\")")
    ax.scatter([0], [0], marker="*", s=110, c="#0F172A", zorder=6)
    ax.axhline(0, color="#64748B", lw=0.6, ls=":")
    ax.axvline(0, color="#64748B", lw=0.6, ls=":")
    ax.set_xlim(-3.2, 3.2)
    ax.set_ylim(-2.5, 4.0)
    ax.set_aspect("equal")
    ax.set_xlabel("CCD Col Offset from OOE Photocenter ($''$)")
    ax.set_ylabel("CCD Row Offset from OOE Photocenter ($''$)")
    ax.set_title("(b) TESS-SPOC Lost-Light Offsets")
    ax.legend(loc="upper center", ncol=1, fontsize=6.0, framealpha=0.95)

    # Panel (c): DR4 Comoving Match — 0/2,357 Broad-Box Matches (NO P_chance! A3)
    ax = fig.add_subplot(gs[1, 0])
    bg = field[~field["Source"].isin([str(SID), str(SID_STAR4)])].dropna(subset=["Plx", "pmRA", "pmDE"])
    pm0_ra, pm0_de = s4["dr4_triple"]["pmra_masyr"], s4["dr4_triple"]["pmdec_masyr"]
    pm4_ra, pm4_de = s4["dr4_star4"]["pmra_masyr"], s4["dr4_star4"]["pmdec_masyr"]

    ax.scatter(bg["pmRA"], bg["pmDE"], s=4, c="#94A3B8", alpha=0.40, rasterized=True, label=f"10' field w/ 5p astrom. (N={len(bg)})")
    near = bg[np.abs(bg["Plx"] - 8.084) <= 2.0]
    ax.scatter(near["pmRA"], near["pmDE"], s=15, c="#0EA5E9", alpha=0.85, edgecolors="#0369A1", lw=0.35, label=f"Field $|\\Delta\\varpi|\\leq 2\\,$mas (n={len(near)})")
    ax.scatter([pm0_ra], [pm0_de], marker="*", s=120, c="#DC2626", edgecolors="black", lw=0.6, zorder=6, label="TIC 134100174 (DR4 NSS)")
    ax.scatter([pm4_ra], [pm4_de], marker="D", s=45, c="#F59E0B", edgecolors="black", lw=0.6, zorder=7, label="Cand. 4th star (DR4)")
    ax.set_xlim(-35, 44)
    ax.set_ylim(-84, 24)
    ax.set_xlabel("$\\mu_{\\alpha*}$ (mas yr$^{-1}$)")
    ax.set_ylabel("$\\mu_\\delta$ (mas yr$^{-1}$)")
    ax.set_title("(c) DR4 Comoving Match (0/2,357 Controls)")
    ax.legend(loc="lower left", fontsize=6.0, framealpha=0.94)

    ins_pm = ax.inset_axes([0.55, 0.36, 0.41, 0.42])
    r_esc = s4["kinematic_match_dr4"]["dpm_bound_cutoff_masyr"]
    ins_pm.add_patch(Circle((0, 0), r_esc, fc="#FEF3C7", ec="#D97706", ls="--", lw=1.0, alpha=0.6))
    ins_pm.scatter([0], [0], marker="*", s=70, c="#DC2626", edgecolors="black", lw=0.5, zorder=5)
    ins_pm.errorbar([pm4_ra - pm0_ra], [pm4_de - pm0_de], xerr=[0.028], yerr=[0.029], fmt="D", ms=4.5, c="#F59E0B", mec="black", mew=0.5, ecolor="#92400E", capsize=2, zorder=6)
    ins_pm.set_xlim(-1.65, 1.65); ins_pm.set_ylim(-1.65, 1.65)
    ins_pm.set_aspect("equal")
    ins_pm.tick_params(labelsize=5.8)
    ins_pm.set_title("$\\Delta v_{\\rm tan}=76\\pm17\\,$m/s\n($v_{\\rm esc,proj}=772\\,$m/s)", fontsize=5.6, pad=2.0)

    # Panel (d): Gaia CMD & Candidate (2+1)+1 Hierarchy (J2017.5 i_mut=44.4 deg! A3/A5)
    ax = fig.add_subplot(gs[1, 1])
    ms = bg[(bg["Plx"] > 1.2) & ((bg["Plx"] / bg["e_Plx"]) > 8.0) & np.isfinite(bg["BP-RP"])].copy()
    ms["MG"] = ms["Gmag"] + 5.0 * np.log10(ms["Plx"] / 100.0)
    ax.scatter(ms["BP-RP"], ms["MG"], s=10, c="#94A3B8", alpha=0.55, label="Nearby field (10' cone)")

    pm_bprp = np.array([0.75, 0.85, 0.98, 1.15, 1.45, 1.85, 2.25, 2.65, 3.05, 3.45, 3.85])
    pm_mg   = np.array([4.3,  4.8,  5.5,  6.2,  7.4,  8.7,  9.8,  11.0, 12.1, 13.1, 14.2])
    ax.plot(pm_bprp, pm_mg, color="#334155", ls="--", lw=1.2, alpha=0.85, label="Main sequence (PM13)")

    MG_tr = 9.685 + 5.0 * np.log10(8.0839 / 100.0)
    MG_s4 = s4["dr4_star4"]["M_G"]
    bprp_s4 = s4["dr4_star4"]["BP_RP"]
    ax.scatter([0.892], [MG_tr], marker="*", s=135, c="#DC2626", edgecolors="black", lw=0.6, zorder=6, label="Inner triple (0.96+0.81+0.50 $M_\\odot$)")
    ax.scatter([bprp_s4], [MG_s4], marker="D", s=55, c="#F59E0B", edgecolors="black", lw=0.7, zorder=6, label="Cand. 4th star (M4.5–5V, $\\sim0.15\\,M_\\odot$)")

    ax.annotate("Composite triple\n(0.45 mag above MS)", xy=(0.892, MG_tr + 0.25), xytext=(0.55, 7.6),
                arrowprops=dict(arrowstyle="->", color="#DC2626", lw=0.9), fontsize=6.2, color="#991B1B",
                bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="#FCA5A5", alpha=0.92))
    ax.annotate("Cand. 4th star on MS\n($\\Delta\\varpi_{\\rm corr}=+0.66\\sigma$)", xy=(bprp_s4, MG_s4 - 0.28), xytext=(2.18, 8.7),
                arrowprops=dict(arrowstyle="->", color="#B45309", lw=0.9), fontsize=6.2, fontweight="bold", color="#92400E",
                bbox=dict(boxstyle="round,pad=0.16", fc="#FEF3C7", ec="#D97706", alpha=0.94))

    ax.text(0.97, 0.96, "Cand. (2+1)+1 Hierarchy\nInner: $40.4\\,$d ($0.96+0.81\\,M_\\odot$)\nMid: $847\\,$d ($+0.50\\,M_\\odot$, $i_{\\rm mut}=44.4^\\circ$)\nCand. C: $7{,}210\\,$AU ($\\sim0.15\\,M_\\odot$)",
            transform=ax.transAxes, ha="right", va="top", fontsize=6.0,
            bbox=dict(boxstyle="round,pad=0.25", fc="#F8FAFC", ec="#475569", lw=0.75))

    ax.set_xlim(0.45, 3.85)
    ax.set_ylim(14.9, 2.4)
    ax.set_xlabel("$G_{\\rm BP} - G_{\\rm RP}$ (mag)")
    ax.set_ylabel("Absolute Magnitude $M_G$ (mag)")
    ax.set_title("(d) Gaia DR4 CMD & Cand. Hierarchy")
    ax.legend(loc="lower left", fontsize=5.9, framealpha=0.94)

    save_both(fig, "fig2_centroids_and_quadruple")


# =============================================================================
# FIGURE 3: FULL-COVARIANCE 3-BODY N-BODY DYNAMICS & ALL 3 SEC 10 ANCHORS (A5)
# =============================================================================
def build_fig3():
    st2 = json.loads((CACHE / "t2_stage2_verified_rebuild.json").read_text())
    mc = np.load(CACHE / "t2_stage2_nbody_mc200.npz")
    nb_cond = pd.read_parquet(CACHE / "t2_stage2_nbody_eclipse_conditioned.parquet")
    df = pd.read_parquet(LC / f"tess_{SID}.parquet")

    fit = st2["eclipse_modeling_stage2"]["fit_nominal_integrated"]
    ps = st2["eclipse_modeling_stage2"]["physical_scale"]
    dyn = st2["nbody_dynamics_stage2"]
    j17 = dyn["j2017p5_exact"]
    R1, R2 = fit["R1_rsun"], fit["R2_rsun"]
    r_pri, r_sec = ps["r_pri_rsun"], ps["r_sec_rsun"]
    di_lim_pri = np.degrees(np.arcsin((R1 + R2) / r_pri))
    di_lim_sec = np.degrees(np.arcsin((R1 + R2) / r_sec))

    fig = plt.figure(figsize=(8.3, 6.9))
    gs = gridspec.GridSpec(2, 2, height_ratios=[1.22, 1.0], hspace=0.38, wspace=0.30)

    # Top Panel (a)
    ax = fig.add_subplot(gs[0, :])
    yr_mc = mc["year"]
    i_med = np.percentile(mc["i_curves"], 50, axis=0)
    i_16 = np.percentile(mc["i_curves"], 16, axis=0)
    i_84 = np.percentile(mc["i_curves"], 84, axis=0)
    i_05 = np.percentile(mc["i_curves"], 5, axis=0)
    i_95 = np.percentile(mc["i_curves"], 95, axis=0)

    ax.axhspan(90.0 - di_lim_pri, 90.0 + di_lim_pri, color="#FEF3C7", alpha=0.52, zorder=0, label=f"Model Pri+Sec zone ($|90^\\circ-i|<{di_lim_pri:.2f}^\\circ$)")
    ax.axhspan(90.0 + di_lim_pri, 90.0 + di_lim_sec, color="#FEE2E2", alpha=0.45, zorder=0, label=f"Model Sec-only zone (${di_lim_pri:.2f}^\\circ$–${di_lim_sec:.2f}^\\circ$)")
    ax.axhspan(90.0 - di_lim_sec, 90.0 - di_lim_pri, color="#FEE2E2", alpha=0.45, zorder=0)
    ax.axhline(90.0, color="#64748B", ls=":", lw=0.9, zorder=1)
    ax.axvspan(2025.0, 2027.1, color="#D1FAE5", alpha=0.38, zorder=0)

    ax.fill_between(yr_mc, i_05, i_95, color="#BFDBFE", alpha=0.24, zorder=1)
    ax.fill_between(yr_mc, i_16, i_84, color="#60A5FA", alpha=0.32, zorder=2, label="DR4 MC200 (14×14 orb + corr. masses)")
    ax.plot(yr_mc, i_med, color="#1D4ED8", ls="--", lw=1.55, zorder=3, label="DR4 nominal ($di_{\\rm in}/dt=+0.445^\\circ\\,\\mathrm{yr}^{-1}$ at 3 ep.)")
    ax.plot(nb_cond["year"], nb_cond["i_in_deg"], color="#DC2626", lw=2.2, zorder=4, label="Conditioned N-body: $89.50^\\circ$ ($+1.51\\sigma$, $\\chi^2=0.14$)")

    ax.errorbar([2017.5], [87.723], yerr=[1.173], fmt="D", ms=6.2, color="#1D4ED8", ecolor="#1D4ED8", capsize=3, zorder=6, label="Gaia DR4 astrometry ($87.72^\\circ\\pm1.17^\\circ$)")
    ax.errorbar([2019.208, 2021.199, 2023.251], [90.052, 90.845, 91.840], yerr=[0.08, 0.12, 0.08],
                fmt="s", ms=6.2, color="#0F172A", ecolor="#0F172A", capsize=2.8, zorder=7, label="TESS eclipses (linear $\\chi^2=0.43$, $\\Delta\\chi^2=0.29$)")
    ax.scatter([2025.18, 2026.07, 2026.86], [90.0 + di_lim_sec] * 3, marker="^", s=54, color="#059669", edgecolors="#064E3B", lw=0.5, zorder=6, label="2025–2026 nondetections (model limit)")

    ax.text(2026.05, 94.15, "2025–2026 Retrospective\nNondetections", ha="center", va="top", fontsize=6.6, color="#065F46", fontweight="bold")
    ax.set_xlim(2015.0, 2028.0)
    ax.set_ylim(85.3, 94.5)
    ax.set_xlabel("Calendar Year")
    ax.set_ylabel("Inner Binary Inclination $i_{\\rm in}$ (deg)")
    ax.set_title("(a) Gaia DR4 3-Body Precession & Nutation vs. TESS Eclipse Inclinations")
    ax.legend(loc="lower right", ncol=2, fontsize=6.0, framealpha=0.95)

    # Bottom Left Panel (b): ALL THREE Conditioned Sector 10 Anchors (0.723 d spread! A5)
    ax = fig.add_subplot(gs[1, 0])
    g10 = df[(df["sector"] == 10) & (df["quality"] == 0)].sort_values("btjd")
    w10 = g10[(g10["btjd"] >= 1580.0) & (g10["btjd"] <= 1585.8)]
    y10 = (w10["sap_flux"].to_numpy() / np.nanmedian(w10["sap_flux"]) - 1.0) * 1000.0
    ax.scatter(w10["btjd"], y10, s=9, c="#0F172A", alpha=0.82, zorder=3, label="Sec 10 SAP (QUALITY=0)")
    ax.axvspan(1581.7640, 1584.7431, color="#FCA5A5", alpha=0.35, zorder=1, label="Downlink gap (2.98 d)")

    anch = j17["sec10_all_anchors_btjd"]
    t_23 = anch["conditioned_2023_anchored"]       # 1581.976
    t_dir = anch["conditioned_direct_nbody"]       # 1581.551
    t_19 = anch["conditioned_2019_primary_anchored"]  # 1581.253

    ax.axvspan(t_23 - 0.165, t_23 + 0.165, color="#10B981", alpha=0.25, zorder=2)
    ax.axvline(t_23, color="#059669", ls="-", lw=1.9, zorder=4, label=f"2023-anchored: {t_23:.3f} (in gap)")
    ax.axvline(t_dir, color="#7C3AED", ls="-.", lw=1.6, zorder=4, label=f"Direct N-body: {t_dir:.3f} (pre-gap)")
    ax.axvline(t_19, color="#D97706", ls=":", lw=1.7, zorder=4, label=f"2019-anchored: {t_19:.3f} (spread 0.72 d)")
    ax.errorbar([t_19], [1.95], xerr=[0.52], fmt="o", ms=3.5, color="#D97706", ecolor="#D97706", capsize=2.5, lw=1.2, zorder=5)

    ax.set_xlim(1580.2, 1585.6)
    ax.set_ylim(-3.6, 2.7)
    ax.set_xlabel("BTJD (BJD $-$ 2457000)")
    ax.set_ylabel("$\\Delta$ Flux (ppt)")
    ax.set_title("(b) Sec 10 (2019 Apr 08) Anchor Sensitivity")
    ax.legend(loc="lower right", fontsize=6.0, framealpha=0.95)

    # Bottom Right Panel (c): Inclination-Quadrant Scan + Linear Reference
    ax = fig.add_subplot(gs[1, 1])
    scan = dyn["inclination_scan_codex_a6"]["scan_table"]
    i0s = np.array([r["i0_2017p5_deg"] for r in scan])
    c2s = np.array([r["chi2_tess_3ep"] for r in scan])
    ax.plot(i0s, c2s, "o-", ms=3.6, lw=1.75, color="#0F172A", zorder=4, label="3-epoch TESS $|90^\\circ-i|$ $\\chi^2$")
    ax.axhline(0.433, color="#64748B", ls=":", lw=1.1, label="Linear model ($\\chi^2=0.43$, $\\Delta\\chi^2=0.29$)")
    ax.axvline(87.723, color="#2563EB", ls="--", lw=1.3, label="Gaia DR4 $87.72^\\circ$")
    ax.axvspan(87.723 - 1.173, 87.723 + 1.173, color="#93C5FD", alpha=0.28, label="Gaia $\\pm1\\sigma$ ($\\pm1.17^\\circ$)")
    ax.axvspan(87.723 + 1.173, 87.723 + 2.346, color="#DBEAFE", alpha=0.20, label="Gaia $+1\\sigma$ to $+2\\sigma$")
    ax.scatter([89.50], [0.14], s=80, marker="*", color="#DC2626", edgecolors="black", lw=0.6, zorder=6, label="Best: $89.50^\\circ$ ($+1.5\\sigma$)")
    ax.set_xlim(87.0, 90.35)
    ax.set_ylim(-8, 138)
    ax.set_xlabel("Initial Inclination $i_{\\rm in}(2017.5)$ (deg)")
    ax.set_ylabel("3-Epoch TESS Inclination $\\chi^2$")
    ax.set_title("(c) Initial-Inclination Conditioning")
    ax.legend(loc="upper left", fontsize=5.8, framealpha=0.95)

    save_both(fig, "fig3_nbody_dynamics_and_sec10")


if __name__ == "__main__":
    build_fig1()
    build_fig2()
    build_fig3()
    print("ALL 3 APJL LETTER FIGURES REBUILT WITH A1-A5 FIXES!")
