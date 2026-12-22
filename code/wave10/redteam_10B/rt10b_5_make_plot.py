#!/usr/bin/env python3
"""Red-Team Wave 10B — Step 5: Generate 2x2 Hostile Verification Diagnostic Figure:
  code/wave10/redteam_10B/plots/fig1_redteam_wave10b_hip11526_hip116470.png
"""
from __future__ import annotations

import json
import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/mpl_cache")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from astropy.timeseries import LombScargle

REPO = Path(__file__).resolve().parents[3]
OUT = REPO / "code/wave10/redteam_10B"
PLOTS = OUT / "plots"
PLOTS.mkdir(parents=True, exist_ok=True)


def main():
    r2 = json.loads((OUT / "rt10b_2_live_archives_antiscoop.json").read_text())
    r3 = json.loads((OUT / "rt10b_3_independent_orbits.json").read_text())
    r3b = json.loads((OUT / "rt10b_3b_deep_checks.json").read_text())

    fig, axs = plt.subplots(2, 2, figsize=(13.6, 9.6), dpi=160)
    plt.subplots_adjust(hspace=0.31, wspace=0.25, top=0.91, bottom=0.07, left=0.07, right=0.97)
    fig.suptitle(
        "HOSTILE RED-TEAM MURDER BOARD — WAVE 10B: HIP 11526 Survives Resolved-Window & SED (γ Dor + NS/BH/DWD); HIP 116470 Downgraded",
        fontsize=11.6, fontweight="bold", y=0.97,
    )

    # Panel A: HIP 11526 Global DE Profiles + Resolved-Window Mixed-Alpha Points
    ax = axs[0, 0]
    p115 = r3["HIP11526"]["global_profiles"]
    for key, lbl, col, ls, mk in [
        ("full_M1_1.50",    r"Full HGCA ($M_1=1.50$: $8.01\sigma > 1.45$)", "#c0392b", "-", "o"),
        ("full_M1_1.20",    r"Low $M_1=1.20$ ($5.84\sigma > 1.45$)",         "#e67e22", "-.", "^"),
        ("noRV_M1_1.50",    r"ZERO RVs ($8.06\sigma > 1.45$)",               "#2980b9", "--", "s"),
        ("noPMHIP_M1_1.50", r"ZERO pm$_{\rm HIP}$ ($3.23\sigma$ vs W10B $4.2\sigma$)", "#7f8c8d", ":", "d"),
    ]:
        rows = p115[key]
        ax.plot([r["M3"] for r in rows], [max(0.2, r["dchi2"]) for r in rows], color=col, ls=ls, marker=mk, ms=4.8, lw=1.9, label=lbl)
    # Plot Resolved-Window Mixed-Alpha (alpha_Gaia=1, alpha_HIP=unres) twin/triple kills!
    rw = r3["HIP11526"]["resolved_window_mixed_alpha"]
    ax.scatter([x["M3"] for x in rw[:3]], [x["dchi2_gaia_res_hip_unres"] for x in rw[:3]],
               s=85, marker="X", color="#8e44ad", edgecolor="black", zorder=6, label=r"MS+MS Twin ($\alpha_{\rm Gaia}=1$, $\alpha_{\rm HIP}$ unres: $>7.3\sigma$!)")
    ax.scatter([rw[3]["M3"]], [rw[3]["dchi2_gaia_res_hip_unres"]],
               s=85, marker="P", color="#16a085", edgecolor="black", zorder=6, label=r"3×0.75$M_\odot$ ($\alpha_{\rm Gaia}=1$: $3.7\sigma$ + SED kill!)")
    ax.axvline(1.45, color="#34495e", ls="--", lw=1.2)
    ax.axhline(9.0, color="#27ae60", ls=":", lw=1.2)
    ax.text(1.47, 500, "Chandrasekhar\n1.45 $M_\\odot$", fontsize=8, color="#34495e", fontweight="bold")
    ax.text(2.55, 11.0, r"$\Delta\chi^2=9$ ($3\sigma$)", fontsize=8, color="#1e8449", fontweight="bold")
    ax.set_yscale("log")
    ax.set_ylim(0.2, 2000)
    ax.set_xlim(0.75, 3.1)
    ax.set_xlabel("Outer Companion Mass $M_3$ ($M_\\odot$)")
    ax.set_ylabel(r"$\Delta\chi^2$ vs Global Dark Minimum (log)")
    ax.set_title("A. HIP 11526: Global DE & Mixed-Alpha Resolved-Window Test", fontweight="bold")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.1, loc="lower left")

    # Panel B: Empirical Gaia DR3 RUWE of N=19 Real 0.30" WDS Binaries vs HIP 11526!
    ax = axs[0, 1]
    wds = r2["esa_gaia"]["empirical_025arcsec_wds_binaries"]
    dm_ok, ru_ok, dm_fail = [], [], []
    for b in wds:
        if b["RUWE"] is not None:
            dm_ok.append(float(b["dmag"]))
            ru_ok.append(float(b["RUWE"]))
        else:
            dm_fail.append(float(b["dmag"]))
    ax.scatter(dm_ok, ru_ok, s=65, color="#c0392b", edgecolor="black", alpha=0.85, zorder=5, label=f"Real 0.30\" WDS Binaries w/ DR3 RUWE (N={len(dm_ok)})")
    ax.scatter(dm_fail, [26.5] * len(dm_fail), s=55, marker="^", color="#922b21", alpha=0.85, zorder=5, label=f"Failed 5-param DR3 solution (N={len(dm_fail)}, $\\Delta m < 0.9$)")
    ax.axhline(1.012, color="#27ae60", lw=2.2, ls="--", label="HIP 11526 Observed DR3 RUWE = 1.012 (IPDfmp = 0!)")
    ax.axvspan(0.0, 2.0, color="#e74c3c", alpha=0.10, label=r"MS+MS Twin ($\geq 1.7 M_\odot$) & 3×K2V $\Delta G$ zone")
    ax.annotate("100% of real 0.30\" binaries\nwith $\\Delta G \\leq 3.7$ have\nRUWE = 3.3–22.5!", xy=(1.92, 8.55), xytext=(2.15, 13.2),
                arrowprops=dict(arrowstyle="->", color="#922b21", lw=1.3), fontsize=8.4, fontweight="bold", color="#922b21")
    ax.set_xlabel(r"Companion Contrast $\Delta m$ (mag) at $\rho \approx 0.25''\text{–}0.30''$")
    ax.set_ylabel("Gaia DR3 RUWE")
    ax.set_title("B. Empirical 0.30\" WDS RUWE Kills Resolved Loophole", fontweight="bold", fontsize=10.8)
    ax.set_xlim(-0.2, 4.3)
    ax.set_ylim(0, 29.8)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.2, loc="upper right", framealpha=0.95)

    # Panel C: TESS Sector 18 2-min Periodogram proving γ Dor (0.35-1.5 c/d), NOT δ Scuti!
    ax = axs[1, 0]
    with fits.open(OUT / "hip11526_tess_s18_lc.fits") as hdul:
        tab = hdul[1].data
        t = np.asarray(tab["TIME"], float)
        fl = np.asarray(tab["PDCSAP_FLUX"], float)
        q = np.asarray(tab["QUALITY"], int)
    ok = np.isfinite(t) & np.isfinite(fl) & (q == 0) & (fl > 0)
    t, fl = t[ok], fl[ok]
    fl_rel = fl / np.median(fl) - 1.0
    freqs = np.linspace(0.05, 16.0, 12000)
    pwr = LombScargle(t, fl_rel).power(freqs)
    ax.plot(freqs, pwr, color="#2c3e50", lw=1.1)
    ax.axvspan(0.25, 1.8, color="#2980b9", alpha=0.14, label=r"$\gamma$ Doradus $g$-modes (0.35–1.5 c/d; $f_1=0.502$ c/d)")
    ax.axvspan(11.0, 14.0, color="#e74c3c", alpha=0.12, label=r"Wave 10B $\delta$ Scuti claim (11.7–13.5 c/d: ZERO power!)")
    ax.axvline(1.0 / 2.8876, color="#e67e22", ls="--", lw=1.5, label=r"Gaia SB1 2.888 d ($0.346$ c/d) $\approx f_6=0.351$ c/d!")
    ax.annotate("Dominant $\\gamma$ Dor mode\n$P=1.992$ d (14.7 mmag)", xy=(0.502, 0.33), xytext=(2.8, 0.27),
                arrowprops=dict(arrowstyle="->", color="#2980b9", lw=1.3), fontsize=8.5, fontweight="bold", color="#1b4f72")
    ax.set_xlabel("Frequency (cycles / day) — TESS Sector 18 2-min SPOC (N = 14,762)")
    ax.set_ylabel("Lomb-Scargle Power")
    ax.set_title("C. TESS S18 Reclassifies HIP 11526 as γ Dor (Fixes Gaia Alias!)", fontweight="bold")
    ax.set_xlim(0, 15.5)
    ax.set_ylim(0, 0.38)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.6, loc="center right")

    # Panel D: HIP 116470 Global DE (Fixed J2017.5 tp_in) showing Zero-pm_HIP Collapse & Twin Viability!
    ax = axs[1, 1]
    p116 = r3b["HIP116470_fixed_j2017"]
    cmin_base = min(r["chi2_tot"] for r in p116["full_Min2.15_dark"])
    for key, lbl, col, ls, mk, ref in [
        ("full_Min2.15_dark",     r"Full HGCA Dark ($M_{\rm in}=2.15$)", "#c0392b", "-", "o", cmin_base),
        ("full_Min1.85_dark",     r"Full HGCA Dark ($M_{\rm in}=1.85$: $1.35M_\odot$ $+3.0$)", "#e67e22", "-.", "^", min(r["chi2_tot"] for r in p116["full_Min1.85_dark"])),
        ("full_Min2.15_twin0.02", r"G8V+G8V Twin ($l_G=0.019$: $\Delta\chi^2=+1.6$!)", "#2980b9", "--", "s", cmin_base),
        ("noPMHIP_Min2.15_dark",  r"ZERO pm$_{\rm HIP}$ (collapses to $M_3=1.25 M_\odot$!)", "#27ae60", "-", "D", min(r["chi2_tot"] for r in p116["noPMHIP_Min2.15_dark"])),
    ]:
        rows = p116[key]
        ax.plot([r["M3"] for r in rows], [r["chi2_tot"] - ref for r in rows], color=col, ls=ls, marker=mk, ms=5.2, lw=2.0, label=lbl)
    ax.axvline(1.40, color="#34495e", ls="--", lw=1.2)
    ax.axhline(9.0, color="#7f8c8d", ls=":", lw=1.2)
    ax.text(1.415, 22.0, "Chandrasekhar\n1.40 $M_\\odot$", fontsize=8, color="#34495e", fontweight="bold")
    ax.text(1.11, 9.7, r"$\Delta\chi^2=9$ ($3\sigma$)", fontsize=8, color="#555")
    ax.set_xlabel("Outer Companion Mass $M_3$ ($M_\\odot$)")
    ax.set_ylabel(r"$\Delta\chi^2$ vs Mode Minimum (Empirical $r\chi^2=1$)")
    ax.set_title("D. HIP 116470: Zero-pmHIP Collapse & G8V+G8V Twin Open", fontweight="bold", fontsize=10.8)
    ax.set_xlim(1.08, 2.02)
    ax.set_ylim(-1.0, 32.0)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.6, loc="upper right")

    out_p = PLOTS / "fig1_redteam_wave10b_hip11526_hip116470.png"
    fig.savefig(out_p)
    plt.close(fig)
    print(f"Saved -> {out_p}")


if __name__ == "__main__":
    main()
