#!/usr/bin/env python3
"""Generate 2 publication-grade Red-Team diagnostic verification plots for peer_review/wave8_redteam_8A.md:
  1) plots/rt_fig1_xp_mist_tess_audit.png
  2) plots/rt_fig2_coravel_orbit_twins_funnel.png
"""
from __future__ import annotations

import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
from astropy.timeseries import LombScargle

REPO = Path(__file__).resolve().parents[2]
OUT = REPO / "code/wave8/redteam_8A"
PLOTS = OUT / "plots"
PLOTS.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(OUT))

import rt3b_xp_spectrum_mist_and_coupled_kill as m3b
from rt4b_independent_orbit_audit import SID, J2017_5_DAYS, kepler_xy_rv

plt.rcParams.update({
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.0,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "axes.grid": True,
    "grid.alpha": 0.25,
    "grid.linestyle": "--",
})


def make_fig1():
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 10.2), dpi=200)
    plt.subplots_adjust(wspace=0.25, hspace=0.30, left=0.07, right=0.97, top=0.93, bottom=0.07)
    fig.suptitle(
        "Red-Team Audit (Fig. 1): Gaia DR3 XP (336–700 nm), Matched-Reddening Locus (N=154), Official MIST v1.2 HRD & TESS S19/S59/S86",
        fontsize=10.6, fontweight="bold", y=0.975,
    )

    # ---------------------------------------------------------------
    # PANEL A: Direct Gaia DR3 XP_SAMPLED (336-1020 nm) NIR-Normalized Spectra
    # ---------------------------------------------------------------
    ax = axes[0, 0]
    xp_dir = OUT / "xp_dr3_sampled"
    giants = pd.read_parquet(OUT / "matched_reddening_single_giants_dr3.parquet")
    g4 = pd.read_parquet(OUT / "matched_giants_dr4_check.parquet")
    g2m = pd.read_parquet(OUT / "matched_giants_2mass.parquet")
    ctrls = pd.read_parquet(OUT / "composite_binary_controls_dr3.parquet")
    gm = giants.merge(g4, on="source_id", how="left").merge(g2m[["source_id", "j_m", "h_m", "ks_m"]], on="source_id", how="left")
    gm_sids = set(gm["source_id"].astype("int64").tolist())
    ctrl_sids = set(ctrls["source_id"].astype("int64").tolist())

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

    fn_hip = norm_nir(specs[SID])
    fn_singles = np.array([norm_nir(specs[s]) for s in specs if s in gm_sids and s != SID])
    med_s = np.median(fn_singles, axis=0)
    p16_s = np.percentile(fn_singles, 16, axis=0)
    p84_s = np.percentile(fn_singles, 84, axis=0)

    # Compute spectral ratio relative to median matched single giant!
    f_nir_hip = m3b.band_flux(wl, specs[SID], 750.0, 950.0)
    f_g_base = med_s * f_nir_hip
    d_pc = 1000.0 / 0.9198

    def ratio_inj(cms, av, rv=3.1):
        fc = np.zeros_like(wl)
        for cm in cms:
            fc += m3b.ms_spectrum_flux(wl, cm, d_pc, av, rv=rv)
        sc = max((f_nir_hip - m3b.band_flux(wl, fc, 750.0, 950.0)) / f_nir_hip, 0.1)
        return norm_nir(sc * f_g_base + fc) / med_s

    m_plot = (wl >= 336) & (wl <= 720)
    ax.fill_between(wl[m_plot], p16_s[m_plot] / med_s[m_plot], p84_s[m_plot] / med_s[m_plot], color="#8fa8c8", alpha=0.35, label="15 DR4-clean matched singles (16–84%)")
    ax.axhline(1.0, color="#2b4c7e", lw=1.0, ls=":")
    ax.plot(wl[m_plot], (fn_hip / med_s)[m_plot], color="black", lw=2.2, label="HIP 18880 (DR3 XP_SAMPLED, bp_rchi2=1.28)", zorder=5)
    # Known composite control HIP 39076 (G8/K0III+A0)
    if 5517806921119004928 in specs:
        fn_c = norm_nir(specs[5517806921119004928])
        ax.plot(wl[m_plot], (fn_c / med_s)[m_plot], color="#8e44ad", lw=1.4, ls="-.", label="Control: HIP 39076 (G8/K0III+A0)")
    ax.plot(wl[m_plot], ratio_inj([4.0], 1.50, 3.1)[m_plot], color="#d62728", lw=1.6, ls="--", label="Injected Single B7V (4.0 M☉, Av=1.5)")
    ax.plot(wl[m_plot], ratio_inj([2.5, 2.5], 1.50, 3.1)[m_plot], color="#e67e22", lw=1.6, ls="-", label="Injected Twin B9.5V+B9.5V (5.0 M☉, Av=1.5)")
    ax.plot(wl[m_plot], ratio_inj([2.75, 2.75], 1.85, 2.8)[m_plot], color="#27ae60", lw=1.5, ls=":", label="Injected Twin B9V+B9V (5.5 M☉, Av=1.85, Rv=2.8)")
    ax.axvspan(336, 365, color="#e8f4fd", alpha=0.45)
    ax.axvspan(365, 405, color="#fdf2e9", alpha=0.35)
    ax.text(350, 0.78, "Balmer\nCont.", ha="center", va="bottom", fontsize=7.5, color="#1f618d", fontweight="bold")
    ax.text(385, 0.78, "Balmer\nJump", ha="center", va="bottom", fontsize=7.5, color="#a04000", fontweight="bold")
    ax.set_xlim(335, 700)
    ax.set_ylim(0.75, 2.60)
    ax.set_xlabel("Wavelength (nm)")
    ax.set_ylabel("NIR-Normalized Flux Ratio  $f_\\lambda / f_{\\lambda,\\mathrm{med(singles)}}$")
    ax.set_title("(A) Direct Gaia DR3 XP Ratio vs Singles & Controls", fontsize=9.8)
    ax.legend(loc="upper right", framealpha=0.92, fontsize=7.3)

    # ---------------------------------------------------------------
    # PANEL B: Matched-Reddening (N=154) Pure-IR 2x2 (U-B, B-V) Residual Plane
    # ---------------------------------------------------------------
    ax = axes[0, 1]
    df154 = gm[(gm["astrometry_origin"] == "all_source_astrometry") & (gm["dr4_ruwe"] < 1.15)].dropna(
        subset=["u_jkc_mag", "b_jkc_mag", "v_jkc_mag", "r_sdss_mag", "z_sdss_mag", "i_jkc_mag", "j_m", "ks_m",
                "teff_gspspec_calib", "logg_gspspec_calib", "mh_gspspec_calib"]
    ).copy()
    df154["UB"] = df154["u_jkc_mag"] - df154["b_jkc_mag"]
    df154["BV"] = df154["b_jkc_mag"] - df154["v_jkc_mag"]
    df154["rz"] = df154["r_sdss_mag"] - df154["z_sdss_mag"]
    df154["IK"] = df154["i_jkc_mag"] - df154["ks_m"]
    df154["JK"] = df154["j_m"] - df154["ks_m"]
    X = np.column_stack([
        np.ones(len(df154)), df154["rz"], df154["IK"], df154["JK"],
        (df154["teff_gspspec_calib"] - 5000.0) / 500.0, df154["logg_gspspec_calib"] - 1.7, df154["mh_gspspec_calib"],
    ])
    bUB = np.linalg.lstsq(X, df154["UB"].to_numpy(), rcond=None)[0]
    bBV = np.linalg.lstsq(X, df154["BV"].to_numpy(), rcond=None)[0]
    rUB = df154["UB"].to_numpy() - X @ bUB
    rBV = df154["BV"].to_numpy() - X @ bBV
    C2 = np.cov(np.vstack([rBV, rUB]))

    ax.scatter(rBV, rUB, s=18, color="#5d8aa8", alpha=0.55, edgecolor="none", label=f"N={len(df154)} DR4-clean matched singles (g–z=1.78–2.22)")
    vals, vecs = np.linalg.eigh(C2)
    ang = np.degrees(np.arctan2(vecs[1, 1], vecs[0, 1]))
    for nsig, ls, col in [(1, "-", "#2b4c7e"), (2, "--", "#2b4c7e"), (3, ":", "#2b4c7e")]:
        ell = Ellipse((0, 0), 2 * nsig * np.sqrt(vals[1]), 2 * nsig * np.sqrt(vals[0]), angle=ang, fill=False, lw=1.1, ls=ls, edgecolor=col)
        ax.add_patch(ell)

    # HIP 18880 at consistent DR4_calib (5033 K, logg 1.87, +0.01) AND at Teff=4950 K
    hip_x = np.array([1.0, 7.6781 - 6.8285, 6.6574 - 4.905, 5.571 - 4.905, (5033.1 - 5000.0) / 500.0, 1.869 - 1.7, 0.011])
    h_dUB = (10.4535 - 9.4444) - float(hip_x @ bUB)
    h_dBV = (9.4444 - 8.1440) - float(hip_x @ bBV)
    ax.scatter([h_dBV], [h_dUB], s=140, marker="*", color="#111111", zorder=8, label=f"HIP 18880 (DR4 5033K: ΔBV={h_dBV:+.3f}, ΔUB={h_dUB:+.3f})")

    # Plot predicted companion positions (relative to single giant at 0,0!)
    DM = 10.181
    def cshift(cms, av, rv=3.1):
        al = m3b.ccm89_al_av(np.array([360., 440., 550.]), rv)
        fUt, fBt, fVt = 10**(-0.4*10.4535), 10**(-0.4*9.4444), 10**(-0.4*8.1440)
        fU = sum(10**(-0.4*(m3b.ms_props(c)["M_U"]+DM+av*al[0])) for c in cms)
        fB = sum(10**(-0.4*(m3b.ms_props(c)["M_B"]+DM+av*al[1])) for c in cms)
        fV = sum(10**(-0.4*(m3b.ms_props(c)["M_V"]+DM+av*al[2])) for c in cms)
        dU = -2.5*np.log10(fUt/(fUt-fU)); dB = -2.5*np.log10(fBt/(fBt-fB)); dV = -2.5*np.log10(fVt/(fVt-fV))
        return dB - dV, dU - dB

    pts = [
        ("Twin A0V+A0V (4.6, Av=1.5)", [2.3, 2.3], 1.50, 3.1, "#16a085", "s"),
        ("Twin B9.5V+B9.5V (5.0, Av=1.5)", [2.5, 2.5], 1.50, 3.1, "#e67e22", "D"),
        ("Twin B9.5V+B9.5V (5.0, Av=1.85)", [2.5, 2.5], 1.85, 2.8, "#f39c12", "^"),
        ("Twin B9V+B9V (5.5, Av=1.5)", [2.75, 2.75], 1.50, 3.1, "#c0392b", "o"),
        ("Twin B9V+B9V (5.5, Av=1.85)", [2.75, 2.75], 1.85, 2.8, "#e74c3c", "v"),
    ]
    for lbl, cms, av, rv, col, mk in pts:
        sbv, sub = cshift(cms, av, rv)
        ax.scatter([sbv], [sub], s=65, marker=mk, color=col, edgecolor="black", lw=0.6, zorder=7, label=lbl)
    ax.annotate("Single B7V (4.0 M☉)\noff-plot (ΔU–B < –0.60!)", xy=(-0.155, -0.40), xytext=(-0.145, -0.32),
                arrowprops=dict(arrowstyle="->", color="#8b0000", lw=1.2), fontsize=7.8, color="#8b0000", fontweight="bold")
    ax.set_xlim(-0.18, 0.12)
    ax.set_ylim(-0.44, 0.26)
    ax.set_xlabel("Pure-IR Predicted Residual  $\\Delta(B-V)$ (mag)  [← Bluer / Companion]")
    ax.set_ylabel("Pure-IR Predicted Residual  $\\Delta(U-B)$ (mag)  [↓ Bluer / Companion]")
    ax.set_title("(B) Matched-Reddening (N=154) Pure-IR Plane (Zero B–V Leakage)", fontsize=9.8)
    ax.legend(loc="lower right", framealpha=0.92, fontsize=6.9)

    # ---------------------------------------------------------------
    # PANEL C: Official MIST v1.2 [Fe/H]=0.00 Evolutionary Tracks (1.5-8.0 Msun)
    # ---------------------------------------------------------------
    ax = axes[1, 0]
    mdir = OUT / "mist_iso"
    track_cols = {
        2.0: "#95a5a6", 3.0: "#7f8c8d", 4.0: "#2980b9", 5.0: "#16a085",
        6.0: "#d35400", 7.0: "#c0392b", 8.0: "#8e44ad",
    }
    for m0 in [2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0]:
        p = mdir / f"00{int(m0*100):03d}M.track.eep"
        lines = p.read_text().splitlines()
        cols = lines[11].lstrip("#").split()
        df = pd.DataFrame(np.loadtxt(lines[12:]), columns=cols)
        evo = df[(df["phase"] >= 2) & (df["phase"] <= 4)]  # HG, RGB, CHeB, EAGB (exclude post-AGB WD)
        teff = 10.0 ** evo["log_Teff"].to_numpy()
        logL = evo["log_L"].to_numpy()
        lw = 2.0 if m0 in [5.0, 6.0] else 1.2
        ax.plot(teff, logL, color=track_cols[m0], lw=lw, label=f"MIST {m0:.0f} M☉ ([Fe/H]=0)")
        # Mark CHeB blue loop peak
        cheb = evo[evo["phase"] == 3]
        if len(cheb) > 0:
            idx_max = cheb["log_Teff"].idxmax()
            ax.scatter([10**cheb.loc[idx_max, "log_Teff"]], [cheb.loc[idx_max, "log_L"]], s=18, color=track_cols[m0])

    # Plot HIP 18880 extinction-independent official AAA 2MASS Ks=4.905 box (Teff 4900-5372 K, logL 3.296-3.412 -> M1 = 5.3-5.7 Msun)
    rect = plt.Rectangle((4900, 3.296), 5372 - 4900, 3.412 - 3.296, facecolor="#f1c40f", alpha=0.35, edgecolor="#b7950b", lw=1.8, zorder=6, label="HIP 18880 (Ks=4.905, Av=1.35–1.80 → M₁=5.3–5.7 M☉)")
    ax.add_patch(rect)
    ax.scatter([5033], [3.311], s=110, marker="*", color="black", zorder=9, label="HIP 18880 (DR4 5033K, Ks L=2,046 L☉)")
    ax.scatter([5273], [3.413], s=55, marker="D", color="#2c3e50", zorder=9, label="DR3 FLAME_SPEC (2590 L☉, M₁=5.97 M☉)")
    # Corrupted DR4 ap_xp and poisoned DR4 FLAME_SPEC!
    ax.scatter([4549], [3.281], s=75, marker="X", color="#c0392b", zorder=9, label="Corrupted DR4 ap_xp (bp_χ²=663k → M₁=1.71!)")
    ax.scatter([4999], [3.172], s=65, marker="s", color="#e67e22", edgecolor="black", zorder=9, label="Poisoned DR4 FLAME_SPEC (1486 L☉, bad A_G=0.57)")
    ax.set_xlim(6200, 3600)  # HRD convention: hot left, cool right!
    ax.set_ylim(1.5, 4.15)
    ax.set_xlabel("$T_{\\mathrm{eff}}$ (K)  [Hot ←  |  → Cool]")
    ax.set_ylabel("$\\log_{10}(L / L_\\odot)$")
    ax.set_title("(C) Official MIST v1.2 HRD: M₁ ≤ 4.5 M☉ Escape Hatch Killed", fontsize=9.8)
    ax.legend(loc="lower left", framealpha=0.92, fontsize=6.9, ncol=1)

    # ---------------------------------------------------------------
    # PANEL D: TESS S19 vs S59 vs S86 Pipeline Audit & Combined SPOC PSD
    # ---------------------------------------------------------------
    ax = axes[1, 1]
    tdir = OUT / "tess_lc"
    s59 = pd.read_parquet(tdir / "SPOC_S59.parquet")
    s86 = pd.read_parquet(tdir / "SPOC_S86.parquet")
    freqs_d = np.linspace(0.05, 2.5, 2000)  # cycles/day (0.58 - 28.9 uHz)
    freqs_uhz = freqs_d * (1e6 / 86400.0)

    def get_psd(df, col):
        tcol = "TIME" if "TIME" in df.columns else "time"
        ok = np.isfinite(df[tcol]) & np.isfinite(df[col]) & (df[col] > 0)
        if "QUALITY" in df.columns:
            ok = ok & (df["QUALITY"] == 0)
        t = df[tcol].to_numpy(dtype=float)[ok]
        y = df[col].to_numpy(dtype=float)[ok]
        y = (y / np.median(y) - 1.0) * 1e6  # ppm
        p = LombScargle(t, y).power(freqs_d, normalization="psd")
        # Normalize to amplitude spectrum (ppm)
        amp = np.sqrt(4.0 * p / len(t))
        return amp

    amp59 = get_psd(s59, "PDCSAP_FLUX")
    amp86 = get_psd(s86, "PDCSAP_FLUX")
    amp_comb = 0.5 * (amp59 + amp86)

    ax.plot(freqs_uhz, amp59, color="#2980b9", alpha=0.55, lw=1.0, label="TESS SPOC S59 PDCSAP (RMS=804 ppm, CROWDSAP=0.989)")
    ax.plot(freqs_uhz, amp86, color="#27ae60", alpha=0.55, lw=1.0, label="TESS SPOC S86 PDCSAP (RMS=650 ppm, missed by W8A)")
    ax.plot(freqs_uhz, amp_comb, color="black", lw=1.8, label="Mean S59+S86 Amplitude Spectrum")
    ax.axvline(2.40, color="#c0392b", lw=1.3, ls="--", label="PSD peak = 2.40 μHz (4.83 d) / centroid = 3.98 μHz")
    ax.axvline(3.98, color="#c0392b", lw=1.1, ls=":")
    ax.axvline(0.24034 * 1e6 / 86400.0, color="#8e44ad", lw=1.3, ls="-.", label="Gaia DR4 spurious_signal = 2.78 μHz (4.16 d)")
    ax.axvspan(3.5, 5.2, color="#f1c40f", alpha=0.22, label="MIST 5.5–6.0 M☉ CHeB predicted ν_max (3.5–5.2 μHz)")

    # Inset text box showing QLP S19 KSPSAP (107 ppm) vs SAP (1305 ppm) resolution!
    ax.text(
        0.97, 0.55,
        "S19 vs S59 8× Jump Solved:\n"
        "• QLP S19 KSPSAP:  108 ppm (over-detrended)\n"
        "• QLP S19 SAP:    1305 ppm (matches giant!)\n"
        "• SPOC S59 PDCSAP: 804 ppm\n"
        "• SPOC S86 PDCSAP: 650 ppm\n"
        "• High-pass BLS max dip ≤ 250 ppm\n"
        "  (eclipsing A0V+A0V ~12,500 ppm ruled out)",
        transform=ax.transAxes, ha="right", va="top", fontsize=7.4,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#f8f9fa", edgecolor="#7f8c8d", alpha=0.95),
    )
    ax.set_xlim(0.5, 22.0)
    ax.set_ylim(0, max(float(amp59.max()), float(amp86.max())) * 1.12)
    ax.set_xlabel("Frequency ($\\mu$Hz)  [Period = 11.57 d / $\\nu(\\mu\\mathrm{Hz})$]")
    ax.set_ylabel("TESS Amplitude (ppm)")
    ax.set_title("(D) TESS S19/S59/S86 Audit: Oscillations Match MIST 5.5–6.0 M☉", fontsize=9.8)
    ax.legend(loc="upper right", framealpha=0.92, fontsize=6.9)

    out_path = PLOTS / "rt_fig1_xp_mist_tess_audit.png"
    fig.savefig(out_path, dpi=200)
    plt.close(fig)
    print(f"Saved {out_path} ({out_path.stat().st_size/1e3:.1f} KB)", flush=True)


def make_fig2():
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 10.2), dpi=200)
    plt.subplots_adjust(wspace=0.25, hspace=0.30, left=0.07, right=0.97, top=0.93, bottom=0.07)
    fig.suptitle(
        "Red-Team Audit (Fig. 2): CORAVEL 1980s RV Bombshell, Prior-Free M₂ Floors, Coupled Twin Kill-Test & Stage-4 Regex Bug",
        fontsize=10.6, fontweight="bold", y=0.975,
    )

    rt4b = json.loads((OUT / "rt4b_independent_orbit_audit.json").read_text())
    rt4c = json.loads((OUT / "rt4c_coravel_joint_orbit.json").read_text())
    rt3d = json.loads((OUT / "rt3d_physically_coupled_2x2.json").read_text())

    # ---------------------------------------------------------------
    # PANEL A: 45-Year RV Curve + de Medeiros & Mayor (1999) CORAVEL + 2027 Test
    # ---------------------------------------------------------------
    ax = axes[0, 0]
    df_rv = pd.read_parquet(OUT / f"raw_epochs/{SID}_rv_single_cdn77.parquet")
    rv_g = df_rv[(df_rv["rv_validity_flag"].astype(str).str.lower() == "true") & np.isfinite(df_rv["radial_velocity"])].sort_values("obs_time_rv")
    t_rvs = 2010.0 + rv_g["obs_time_rv"].to_numpy(dtype=float) / 365.25
    v_rvs = rv_g["radial_velocity"].to_numpy(dtype=float)
    e_rvs = rv_g["radial_velocity_error"].to_numpy(dtype=float)

    yrs = np.linspace(1980.0, 2030.0, 1200)
    t_rel = yrs - 2017.5

    def eval_rv_curve(m):
        _, _, rv = kepler_xy_rv(t_rel, m["P"], m["e"], np.radians(m["w1_deg"]), m["tp_yr"] - 2017.5,
                                np.radians(m["inc_deg"]), np.radians(m["Om_deg"]), m["M1"], m["M2"], m["plx_zp"])
        return rv + m["gamma"]

    m36 = rt4c["gaia_only"]["M1_5.10_free"]
    m68 = rt4c["gaia_only"]["M1_5.10_P68"]
    m_cor87 = rt4c["coravel_joint_scan_M1_5p10"]["1987"]["rising"]["free"]

    ax.plot(yrs, eval_rv_curve(m36), color="#1f77b4", lw=2.0, label=f"Gaia-only MAP (P={m36['P']:.1f}y, e={m36['e']:.2f}, M₂={m36['M2']:.2f} M☉)")
    ax.plot(yrs, eval_rv_curve(m_cor87), color="#27ae60", lw=1.7, ls="-.", label=f"Gaia+CORAVEL (1987 rise: P={m_cor87['P']:.1f}y, e={m_cor87['e']:.2f}, M₂={m_cor87['M2']:.2f})")
    ax.plot(yrs, eval_rv_curve(m68), color="#d62728", lw=1.8, ls="--", label=f"Long-P Branch (P=68y, e={m68['e']:.2f}, M₂={m68['M2']:.1f} — KILLED >6σ!)")
    ax.errorbar(t_rvs, v_rvs, yerr=e_rvs, fmt="o", ms=3.5, color="black", elinewidth=0.9, zorder=6, label="Gaia DR4 RVS (N=39, 2014–2020)")

    # Shade OHP CORAVEL survey window (1986-1995) and plot the 2-epoch CORAVEL pair at 1987.0 (dt=314d, v=-48.83 -> -45.41)
    ax.axvspan(1986.0, 1995.0, color="#f1c40f", alpha=0.14, label="OHP CORAVEL survey window (1986–1995)")
    ax.errorbar([1986.57, 1987.43], [-48.83, -45.41], yerr=0.46, fmt="s", ms=5.5, color="#e67e22", markeredgecolor="black", zorder=7,
                label="de Medeiros+99 CORAVEL (N=2, Δt=314d, |dRV/dt|=4.0 km/s/yr)")
    ax.plot([1986.57, 1987.43], [-48.83, -45.41], color="#e67e22", lw=2.0, zorder=6)

    # Highlight 2027.0 19.0 km/s decisive follow-up test!
    ax.axvline(2027.0, color="#8e44ad", lw=1.2, ls=":")
    ax.annotate("", xy=(2027.0, -35.5), xytext=(2027.0, -54.5), arrowprops=dict(arrowstyle="<->", color="#8e44ad", lw=1.6))
    ax.text(2026.5, -45.0, "2027.0 Test:\nΔRV = 19.0 km/s\n(>100σ!)", ha="right", va="center", fontsize=7.8, color="#6c3483", fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="#8e44ad", alpha=0.9))

    ax.set_xlim(1980, 2030)
    ax.set_ylim(-60, -29)
    ax.set_xlabel("Year")
    ax.set_ylabel("Radial Velocity (km s$^{-1}$)")
    ax.set_title("(A) 45-Yr RV Curve: CORAVEL (1999) Kills P=68 yr (>6σ)", fontsize=9.8)
    ax.legend(loc="lower left", framealpha=0.92, fontsize=6.7)

    # ---------------------------------------------------------------
    # PANEL B: Independent Prior-Free Profile-Likelihood M2 Curves (M1=2.5..6.0)
    # ---------------------------------------------------------------
    ax = axes[0, 1]
    p_cols = {"2.5": "#95a5a6", "3.5": "#7f8c8d", "4.5": "#3498db", "5.1": "#16a085", "5.43": "#e67e22", "6.0": "#c0392b"}
    for m1k in ["2.5", "3.5", "4.5", "5.1", "5.43", "6.0"]:
        prof = rt4b["profiles_dark"][m1k]
        xs = np.array(sorted(float(k) for k in prof["grid"].keys()))
        ys = np.array([prof["grid"][str(x)]["dchi2"] for x in xs])
        lw = 2.2 if m1k in ["5.1", "5.43", "6.0"] else 1.1
        ls = "-" if m1k in ["5.1", "5.43", "6.0"] else "--"
        tag = f"M₁={m1k} M☉ (3σ ≥ {prof['floor_3s']:.2f} M☉)"
        if m1k in ["5.43", "6.0"]:
            tag += " [MIST]"
        ax.plot(xs, ys, color=p_cols[m1k], lw=lw, ls=ls, label=tag)
    ax.axhline(4.0, color="#34495e", lw=1.0, ls="--")
    ax.axhline(9.0, color="#c0392b", lw=1.1, ls="--")
    ax.text(8.3, 4.5, "2σ (Δχ²=4)", ha="right", va="bottom", fontsize=7.8, color="#34495e")
    ax.text(8.3, 9.5, "3σ (Δχ²=9)", ha="right", va="bottom", fontsize=7.8, color="#c0392b")
    ax.axvspan(1.4, 2.2, color="#dfe6e9", alpha=0.55)
    ax.text(1.80, 32, "WD / NS\nMass\nRegime", ha="center", va="center", fontsize=7.6, color="#4b5563", fontweight="bold")
    ax.set_xlim(1.4, 8.5)
    ax.set_ylim(-1, 45)
    ax.set_xlabel("Dark Companion Mass $M_2$ ($M_\\odot$)  [Prior-Free, $e < 0.96, P \\leq 250$ yr]")
    ax.set_ylabel("Profile $\\Delta\\chi^2$ (Exact 4×4 HGCA + AL + RVS)")
    ax.set_title("(B) Independent Profile Likelihood: 3σ Floor ≥ 4.37–4.76 M☉", fontsize=9.8)
    ax.legend(loc="upper right", framealpha=0.92, fontsize=7.3)

    # ---------------------------------------------------------------
    # PANEL C: Physically Coupled (Dynamics + 2x2 U-B, B-V) Companion Murder Board
    # ---------------------------------------------------------------
    ax = axes[1, 0]
    cats = [
        ("Single B7V\n(4.0 M☉)", "Single B7V (4.0)"),
        ("WD1.2+B9V\n(4.2 M☉)", "WD1.2+B9V (4.2)"),
        ("Twin A0V+A0V\n(4.6 M☉)", "Twin A0V+A0V (4.6)"),
        ("Twin B9.5V²\n(5.0 M☉)", "Twin B9.5V+B9.5V (5.0)"),
        ("Twin B9V²\n(5.5 M☉)", "Twin B9V+B9V (5.5)"),
        ("NS2.0+B9.5V\n(4.5 M☉)", "NS2.0+B9.5V (4.5)"),
        ("Triple 3×1.75\n(5.25 M☉)", "Triple 3x1.75 (5.25)"),
    ]
    x = np.arange(len(cats))
    w = 0.25
    db51 = rt3d["Dark BH"]["5.1_T150"]["tot"]
    db54 = rt3d["Dark BH"]["5.43_T150"]["tot"]
    db60 = rt3d["Dark BH"]["6.0_T150"]["tot"]
    sig51 = [np.sqrt(max(rt3d[k]["5.1_T150"]["tot"] - db51, 0)) for _, k in cats]
    sig54 = [np.sqrt(max(rt3d[k]["5.43_T150"]["tot"] - db54, 0)) for _, k in cats]
    sig60 = [np.sqrt(max(rt3d[k]["6.0_T150"]["tot"] - db60, 0)) for _, k in cats]

    b1 = ax.bar(x - w, sig51, width=w, color="#16a085", edgecolor="black", lw=0.5, label="M₁=5.10 M☉ (Wave 8A StarHorse)")
    b2 = ax.bar(x, sig54, width=w, color="#e67e22", edgecolor="black", lw=0.5, label="M₁=5.43 M☉ (MIST lower CHeB)")
    b3 = ax.bar(x + w, sig60, width=w, color="#c0392b", edgecolor="black", lw=0.5, label="M₁=6.00 M☉ (MIST upper CHeB)")

    ax.axhline(5.9, color="#8e44ad", lw=1.4, ls="-.", label="Wave 8A Claimed Floor (≥ 5.9σ)")
    ax.axhline(5.0, color="#2c3e50", lw=1.0, ls="--", label="5σ Discovery Threshold")
    ax.axhline(3.0, color="#7f8c8d", lw=1.0, ls=":", label="3σ Exclusion Threshold")

    for bars in [b1, b2, b3]:
        for idx_b, bar in enumerate(bars):
            if idx_b == 0:
                continue  # annotate Single B7V cleanly as one unified box below
            h = bar.get_height()
            ax.text(bar.get_x() + bar.get_width()/2, h + 0.16, f"{h:.1f}", ha="center", va="bottom", fontsize=6.8)
    ax.text(0.0, 11.2, "17.1–19.3σ\n(off-scale)", ha="center", va="center", fontsize=7.3, fontweight="bold", color="#7b241c",
            bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#c0392b", alpha=0.95))

    ax.set_xticks(x)
    ax.set_xticklabels([c[0] for c in cats], fontsize=7.5)
    ax.set_ylim(0, 12.6)
    ax.set_ylabel("Coupled Exclusion Significance $\\sqrt{\\Delta\\chi^2}$ ($\\sigma$)")
    ax.set_title("(C) Coupled Kill-Test: Twins Drop from 5.9–6.3σ → 3.8–4.9σ", fontsize=9.8)
    ax.legend(loc="upper right", framealpha=0.92, fontsize=6.9)

    # ---------------------------------------------------------------
    # PANEL D: Stage-4 Regex Bug II(?!I) Impact on Wave 8A's 0/21 Low-Mass Null
    # ---------------------------------------------------------------
    ax = axes[1, 1]
    master = pd.read_parquet(REPO / "code/wave8/track8A/cache/hgca_dr4_master.parquet")
    m1 = (master["plx_corr"] > 0) & (master["plx_snr"] >= 5.0) & master["snr_pma_dr4"].notna() & master["dv_tan"].notna()
    m3 = m1 & (master["snr_pma_dr4"] >= 10.0) & (master["dv_tan"] >= 3.0) & (master["m2_min_pma"] >= 1.5)
    spt = master["k22_sptype"].fillna("").astype(str)
    ob = spt.str.match(r"^\s*(O|B[0-9]|WN|WC)", case=False)
    sg_bug = ob | spt.str.contains(r"Ia|Ib|Iab|II(?!I)", regex=True)
    sg_fix = ob | spt.str.contains(r"(?<!I)(?:Ia|Ib|Iab|II)(?!I)", regex=True)
    short_nss2 = master["in_nss2"] & (master["nss2_period_d"].fillna(9999) < 1826.25)
    short_sb9 = master["in_sb9"] & (master["sb9_period_d"].fillna(9999) < 1826.25)
    is_sb2 = (master["rv_assumed_sb2"].astype(str).str.lower() == "true") | (master["fraction_double_lined"].fillna(0) > 0.1) | (master["sb9_K2"].notna())
    clean567 = (~master["wds_close_5as"]) & (~master["in_res_pair_supp"]) & (master["astrometry_origin"] != "gaia_source_environment") & (master["nss_mult_pairs"].isna()) & (master["ipd_frac_multi_peak"].fillna(0) <= 5) & (master["ipd_gof_harmonic_amplitude"].fillna(0) < 0.20) & (~short_nss2) & (~master["in_nss2_supp"]) & (~short_sb9) & (~is_sb2) & (~master["in_nss_mult_orb"]) & (~master["in_bh_pv"]) & (~master["in_pub_excl"]) & (~master["in_known_compact"])

    s7_bug = master[m3 & (master["m1_best"] <= 3.0) & (~sg_bug) & clean567]
    s7_omit = master[m3 & (master["m1_best"] <= 3.0) & (~sg_fix) & sg_bug & clean567]

    ax.scatter(s7_bug["m1_best"], s7_bug["m2_min_pma"], s=45, color="#3498db", edgecolor="black", lw=0.6, alpha=0.8, label=f"Wave 8A Stage-7 Audited (N={len(s7_bug)}, non-III)")
    ax.scatter(s7_omit["m1_best"], s7_omit["m2_min_pma"], s=75, marker="D", color="#e74c3c", edgecolor="black", lw=0.7, zorder=6, label=f"WRONGLY DELETED Class III Giants (N={len(s7_omit)}, +74%!)")

    # Annotate top omitted III giants with zero overlap!
    ann = [
        (58578, "HIP 58578 (K1/2III)\nM₂,min=4.15 M☉\nRVS amp=15.9 km/s", (0.76, 3.88)),
        (24708, "HIP 24708 (M0III)\nM₂,min=2.75 M☉", (1.30, 3.22)),
        (40348, "HIP 40348 (G9III)\nM₂,min=2.62 M☉", (2.34, 3.04)),
        (83714, "HIP 83714 = V934 Her\n(4U 1700+24 NS Binary!)", (0.76, 2.74)),
    ]
    for hip_id, txt, (tx, ty) in ann:
        rr = s7_omit[s7_omit["HIP"] == hip_id].iloc[0]
        ax.annotate(txt, xy=(rr["m1_best"], rr["m2_min_pma"]), xytext=(tx, ty),
                    arrowprops=dict(arrowstyle="->", color="#922b21", lw=1.0), fontsize=6.9, color="#7b241c", fontweight="bold")

    ax.text(
        0.98, 0.97,
        "Regex Bug (step3_screen_candidates.py:70)\n"
        " Buggy: r\"Ia|Ib|Iab|II(?!I)\"\n"
        " Fixed: r\"(?<!I)(?:Ia|Ib|Iab|II)(?!I)\"\n"
        "• 25,622 / 115,167 (22.25%) III giants\n"
        "  silently deleted across Hipparcos–DR4!\n"
        "• Stage-7 low-mass: 23 → 40 (+74%)\n"
        "• INVALIDATES 0/21 All-Sky Null!",
        transform=ax.transAxes, ha="right", va="top", fontsize=6.9,
        bbox=dict(boxstyle="round,pad=0.30", facecolor="#fdedec", edgecolor="#c0392b", alpha=0.95),
    )
    ax.set_xlim(0.70, 3.15)
    ax.set_ylim(1.35, 4.55)
    ax.set_xlabel("Primary Mass $M_1$ ($M_\\odot$)  [Wave 8A Cut: $M_1 \\leq 3.0\\,M_\\odot$]")
    ax.set_ylabel("PMa Minimum Companion Mass $M_{2,\\min}$ ($M_\\odot$)")
    ax.set_title("(D) Stage-4 Regex Bug Destroys 0/21 Low-Mass Null", fontsize=9.8)
    ax.legend(loc="lower right", framealpha=0.92, fontsize=7.3)

    out_path = PLOTS / "rt_fig2_coravel_orbit_twins_funnel.png"
    fig.savefig(out_path, dpi=200)
    plt.close(fig)
    print(f"Saved {out_path} ({out_path.stat().st_size/1e3:.1f} KB)", flush=True)


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    print("DONE rt6_make_plots", flush=True)
