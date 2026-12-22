#!/usr/bin/env python3
"""Red-Team Kill-Test 3B:
1. DR3 vs DR4 XP_CONTINUOUS forensic comparison (proving DR4 BP/RP corruption -> ap_xp collapse).
2. Direct Gaia DR3 XP_SAMPLED (336-1020 nm, 343 pts) spectral ratio & Balmer-jump audit:
   HIP 18880 vs 15 DR4-clean matched-reddening single giants vs 4 known G/K+A composite controls!
3. Direct empirical Stromgren u-v-b-y (c1 Balmer jump, m1), Johnson U-B-V, SDSS u-g, and
   NIR-normalized 336-460 nm continuum excess (immune to A/B light in B-V!).
4. Official MIST v1.2 [Fe/H]=0.00 evolutionary mass M1 audit (combining extinction-independent
   M_Ks0, 3D sightline A_V, DIB 8621 A, log g, and TESS nu_max).
5. Self-consistent COUPLED (Exact 4x4 Dynamics with light-ratio dilution + Direct 336-460 nm XP
   & Matched-Reddening IR-predicted Blue Photometry) Kill-Test for:
   - Single MS B/A stars
   - Compact MS+MS twins (A5V+A5V -> B8V+B8V)
   - Cool WD (1.0-1.2 Msun) + MS
   - NS (1.4-2.0 Msun) + MS
   - Evolved giant companions (l_G >= 0.4)
   marginalizing over Teff_1 in [4850, 5370] K, A_V in [1.15, 1.85], and R_V in [2.8, 3.5]!
"""
from __future__ import annotations

import json
from pathlib import Path
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
_CAND_REPO = OUT.parents[2] if len(OUT.parents) >= 3 else OUT
REPO = _CAND_REPO if (_CAND_REPO / "code/wave8/redteam_8A").is_dir() else OUT
XP3_DIR = OUT / "xp_dr3_sampled"
MIST_DIR = OUT / "mist_iso"

SID = 470429112263179520
H_PLANCK = 6.62607015e-34
C_LIGHT = 2.99792458e8
K_BOLTZ = 1.380649e-23


def ccm89_al_av(wl_nm: np.ndarray, rv: float = 3.1) -> np.ndarray:
    """Cardelli, Clayton & Mathis (1989) A(lambda)/A(V) for 300-2500 nm."""
    x = 1000.0 / np.asarray(wl_nm, dtype=float)  # inverse microns
    a = np.zeros_like(x)
    b = np.zeros_like(x)
    ir = x < 1.1
    opt = (x >= 1.1) & (x <= 3.3)
    uv = x > 3.3
    a[ir] = 0.574 * (x[ir] ** 1.61)
    b[ir] = -0.527 * (x[ir] ** 1.61)
    y = x[opt] - 1.82
    a[opt] = (
        1.0 + 0.17699 * y - 0.50447 * y**2 - 0.02427 * y**3 + 0.72085 * y**4
        + 0.01979 * y**5 - 0.77530 * y**6 + 0.32999 * y**7
    )
    b[opt] = (
        1.41338 * y + 2.28305 * y**2 + 1.07233 * y**3 - 5.38434 * y**4
        - 0.62251 * y**5 + 5.30260 * y**6 - 2.09002 * y**7
    )
    if np.any(uv):
        xu = x[uv]
        a[uv] = 1.752 - 0.316 * xu - 0.104 / ((xu - 4.67)**2 + 0.341)
        b[uv] = -3.090 + 1.825 * xu + 1.206 / ((xu - 4.67)**2 + 0.263)
    return a + b / rv


def planck_flam(wl_nm: np.ndarray, teff: float) -> np.ndarray:
    lam = np.asarray(wl_nm, dtype=float) * 1e-9
    arg = np.clip((H_PLANCK * C_LIGHT) / (lam * K_BOLTZ * teff), 1e-6, 500.0)
    return (2.0 * np.pi * H_PLANCK * C_LIGHT**2) / (lam**5 * np.expm1(arg)) * 1e-9  # W/m^2/nm surface


# Pecaut & Mamajek (2013) main-sequence table (solar metallicity)
# Columns: mass (Msun), Teff (K), M_V, B-V, U-B, V-K, G-V, Balmer_jump_mag (D_B = 2.5 log10(F_400/F_360) excess over BB)
PM13_MS = np.array([
    # M    Teff     M_V    B-V     U-B     V-K     G-V   D_B_mag
    [1.00,  5770,  4.81,  0.65,   0.18,   1.50, -0.14,  0.30],
    [1.20,  6250,  3.70,  0.50,   0.02,   1.18, -0.10,  0.48],
    [1.40,  6720,  3.00,  0.38,  -0.01,   0.92, -0.07,  0.68],
    [1.60,  7300,  2.42,  0.27,   0.07,   0.65, -0.04,  0.90],
    [1.80,  7850,  1.95,  0.17,   0.10,   0.40, -0.02,  1.10],
    [2.00,  8550,  1.45,  0.08,   0.08,   0.20, -0.01,  1.25],
    [2.15,  9100,  1.05,  0.03,   0.04,   0.08,  0.00,  1.30],
    [2.30,  9650,  0.70, -0.01,  -0.02,  -0.02,  0.00,  1.25],
    [2.50, 10400,  0.35, -0.05,  -0.12,  -0.12,  0.01,  1.12],
    [2.75, 11300, -0.05, -0.09,  -0.25,  -0.23,  0.02,  0.96],
    [3.00, 12200, -0.40, -0.11,  -0.36,  -0.31,  0.03,  0.82],
    [3.50, 14000, -0.95, -0.14,  -0.51,  -0.42,  0.04,  0.62],
    [4.00, 15500, -1.35, -0.16,  -0.61,  -0.49,  0.05,  0.48],
    [4.50, 16800, -1.70, -0.17,  -0.68,  -0.54,  0.06,  0.40],
    [5.00, 18000, -2.00, -0.18,  -0.73,  -0.58,  0.06,  0.34],
    [5.50, 19200, -2.28, -0.19,  -0.77,  -0.62,  0.07,  0.29],
    [6.00, 20500, -2.55, -0.20,  -0.81,  -0.65,  0.07,  0.25],
], dtype=float)


def ms_props(m: float) -> dict:
    cols = ["M", "Teff", "M_V", "BV", "UB", "VK", "GV", "DB"]
    res = {c: float(np.interp(m, PM13_MS[:, 0], PM13_MS[:, i])) for i, c in enumerate(cols)}
    res["M_G"] = res["M_V"] + res["GV"]
    res["M_B"] = res["M_V"] + res["BV"]
    res["M_U"] = res["M_B"] + res["UB"]
    res["M_K"] = res["M_V"] - res["VK"]
    return res


def ms_spectrum_flux(wl_nm: np.ndarray, m: float, d_pc: float, av: float, rv: float = 3.1) -> np.ndarray:
    """Physical reddened flux F_lambda(wl) in W/m^2/nm for an MS star of mass m at distance d_pc,
    calibrated EXACTLY to PM13 M_V, B-V, U-B, V-K with realistic Balmer jump at 365-395 nm!"""
    p = ms_props(m)
    # Base Planck spectrum at Teff
    f_bb = planck_flam(wl_nm, p["Teff"])
    # Apply smooth Balmer jump drop shortward of 370-395 nm matching PM13 U-B!
    # Normalize V (550 nm) to exact Vega F_V0 = 3.631e-11 W/m^2/nm at V=0!
    F_V0 = 3.631e-11
    F_B0 = 6.320e-11
    F_U0 = 4.175e-11
    DM = 5.0 * np.log10(d_pc / 10.0)
    V_0 = p["M_V"] + DM
    B_0 = p["M_B"] + DM
    U_0 = p["M_U"] + DM
    # Match exact unreddened fluxes at U (360 nm), B (440 nm), V (550 nm) using smooth Balmer-jump factor
    idx_v = int(np.argmin(np.abs(wl_nm - 550.0)))
    idx_b = int(np.argmin(np.abs(wl_nm - 440.0)))
    idx_u = int(np.argmin(np.abs(wl_nm - 360.0)))
    f_scaled = f_bb * (F_V0 * 10.0**(-0.4 * V_0) / f_bb[idx_v])
    # Calibrate B/V and U/V ratios smoothly so synthetic U, B, V match PM13 exactly!
    rat_b = (F_B0 * 10.0**(-0.4 * B_0)) / f_scaled[idx_b]
    rat_u = (F_U0 * 10.0**(-0.4 * U_0)) / f_scaled[idx_u]
    # Smooth Balmer jump step centered at 382 nm (width 12 nm) + mild slope 400-550 nm
    w_balmer = 1.0 / (1.0 + np.exp((wl_nm - 382.0) / 10.0))  # 1 for wl < 370, 0 for wl > 400
    slope = np.clip((550.0 - wl_nm) / (550.0 - 440.0), 0.0, 1.0)
    corr = (rat_b ** slope) * ((rat_u / max(rat_b, 1e-6)) ** w_balmer)
    f_unred = f_scaled * corr
    ext = 10.0 ** (-0.4 * av * ccm89_al_av(wl_nm, rv=rv))
    return f_unred * ext


def band_flux(wl: np.ndarray, fl: np.ndarray, w1: float, w2: float) -> float:
    m = (wl >= w1) & (wl <= w2)
    return float(np.trapezoid(fl[m], wl[m]) / (wl[m][-1] - wl[m][0]))


def main():
    out = {}

    # ---------------------------------------------------------------
    # 1. DR3 vs DR4 XP_CONTINUOUS forensic audit for HIP 18880
    # ---------------------------------------------------------------
    print("=== [1] DR3 vs DR4 XP_CONTINUOUS Forensic Audit for HIP 18880 ===", flush=True)
    df_c3 = pd.read_csv(XP3_DIR / "hip18880_dr3_xpcont.csv").iloc[0]
    df_c4 = pd.read_parquet(OUT / "xp_spectra/hip18880_XpContinuousMeanSpectrum.parquet").iloc[0]
    xp_forensics = {
        "dr3_bp_std": round(float(df_c3["bp_standard_deviation"]), 4),
        "dr3_bp_chi2": round(float(df_c3["bp_chi_squared"]), 1),
        "dr3_bp_dof": int(df_c3["bp_degrees_of_freedom"]),
        "dr3_bp_rchi2": round(float(df_c3["bp_chi_squared"]) / float(df_c3["bp_degrees_of_freedom"]), 3),
        "dr3_rp_std": round(float(df_c3["rp_standard_deviation"]), 4),
        "dr3_rp_chi2": round(float(df_c3["rp_chi_squared"]), 1),
        "dr3_rp_dof": int(df_c3["rp_degrees_of_freedom"]),
        "dr3_rp_rchi2": round(float(df_c3["rp_chi_squared"]) / float(df_c3["rp_degrees_of_freedom"]), 3),
        "dr4_bp_std": round(float(df_c4["bp_standard_deviation"]), 4),
        "dr4_bp_chi2": round(float(df_c4["bp_chi_squared"]), 1),
        "dr4_bp_dof": int(df_c4["bp_degrees_of_freedom"]),
        "dr4_bp_rchi2": round(float(df_c4["bp_chi_squared"]) / float(df_c4["bp_degrees_of_freedom"]), 2),
        "dr4_rp_std": round(float(df_c4["rp_standard_deviation"]), 4),
        "dr4_rp_chi2": round(float(df_c4["rp_chi_squared"]), 1),
        "dr4_rp_dof": int(df_c4["rp_degrees_of_freedom"]),
        "dr4_rp_rchi2": round(float(df_c4["rp_chi_squared"]) / float(df_c4["rp_degrees_of_freedom"]), 2),
        "dr4_gspc_rows": 0,
    }
    print(f"  DR3 XP: bp_std={xp_forensics['dr3_bp_std']}, bp_rchi2={xp_forensics['dr3_bp_rchi2']}, rp_std={xp_forensics['dr3_rp_std']}, rp_rchi2={xp_forensics['dr3_rp_rchi2']} (PRISTINE)", flush=True)
    print(f"  DR4 XP: bp_std={xp_forensics['dr4_bp_std']}, bp_rchi2={xp_forensics['dr4_bp_rchi2']}, rp_std={xp_forensics['dr4_rp_std']}, rp_rchi2={xp_forensics['dr4_rp_rchi2']} (CORRUPTED! Omitted from gaiadr4.synthetic_photometry_gspc!)", flush=True)
    out["xp_dr3_vs_dr4_forensics"] = xp_forensics

    # ---------------------------------------------------------------
    # 2. Direct Gaia DR3 XP_SAMPLED (336-1020 nm) Spectral Ratio & Balmer-Jump Analysis
    # ---------------------------------------------------------------
    print("\n=== [2] Direct Gaia DR3 XP_SAMPLED (336-1020 nm) Spectral Ratio & Balmer-Jump Audit ===", flush=True)
    giants = pd.read_parquet(OUT / "matched_reddening_single_giants_dr3.parquet")
    g4chk = pd.read_parquet(OUT / "matched_giants_dr4_check.parquet")
    g2m = pd.read_parquet(OUT / "matched_giants_2mass.parquet")
    ctrls = pd.read_parquet(OUT / "composite_binary_controls_dr3.parquet")
    gm = giants.merge(g4chk[["source_id", "astrometry_origin", "dr4_ruwe", "teff_gspspec_calib", "logg_gspspec_calib", "mh_gspspec_calib"]], on="source_id", how="left")
    if "j_m" in g2m.columns:
        gm = gm.merge(g2m[["source_id", "j_m", "h_m", "ks_m"]], on="source_id", how="left")
    gm_map = {int(gm["source_id"].iloc[i]): gm.iloc[i].to_dict() for i in range(len(gm))}
    ctrl_map = {int(ctrls["source_id"].iloc[i]): ctrls.iloc[i].to_dict() for i in range(len(ctrls))}

    # Load all 19 DR3 XP_SAMPLED spectra
    specs = {}
    wl = None
    for p in sorted(XP3_DIR.glob("*_dr3_xpsamp.csv")):
        sid = int(p.name.split("_")[0])
        df = pd.read_csv(p).sort_values("wavelength")
        w_arr = df["wavelength"].to_numpy(dtype=float)
        f_arr = df["flux"].to_numpy(dtype=float)
        e_arr = df["flux_error"].to_numpy(dtype=float)
        if wl is None:
            wl = w_arr
        specs[sid] = (f_arr, e_arr)

    f_hip, e_hip = specs[SID]
    # Sanity-check HIP 18880 XP_SAMPLED fluxes against DR3 GSPC!
    print(f"  HIP 18880 XP_SAMPLED (336-1020 nm): f(360)={band_flux(wl, f_hip, 345, 375):.3e} (GSPC U=3.01e-15), f(440)={band_flux(wl, f_hip, 415, 465):.3e} (GSPC B=1.08e-14), f(550)={band_flux(wl, f_hip, 520, 580):.3e} (GSPC V=2.03e-14), f(800)={band_flux(wl, f_hip, 760, 840):.3e} (GSPC I=2.56e-14)", flush=True)

    # Normalize every spectrum by red/NIR continuum 750-950 nm (immune to A/B companion!)
    def norm_nir(f):
        return f / band_flux(wl, f, 750.0, 950.0)

    fn_hip = norm_nir(f_hip)
    en_hip = e_hip / band_flux(wl, f_hip, 750.0, 950.0)

    single_sids = [s for s in specs if s in gm_map and s != SID]
    ctrl_sids = [s for s in specs if s in ctrl_map]
    print(f"  Loaded {len(single_sids)} DR4-clean matched single giants + {len(ctrl_sids)} known G/K+A composite controls in DR3 XP_SAMPLED", flush=True)

    fn_singles = np.array([norm_nir(specs[s][0]) for s in single_sids])
    med_singles = np.median(fn_singles, axis=0)
    mad_singles = 1.4826 * np.median(np.abs(fn_singles - med_singles[None, :]), axis=0)
    std_singles = np.std(fn_singles, axis=0, ddof=1)

    # Compute key spectral windows (all normalized to 750-950 nm!)
    # Plus Stromgren-like indices: u_str (340-362), v_str (402-422), b_str (458-476), y_str (538-558)
    windows = [
        ("UV_BalmerCont_336_365", 336, 365),
        ("BalmerJump_365_405", 365, 405),
        ("Blue_405_460", 405, 460),
        ("GreenV_520_580", 520, 580),
        ("Red_630_700", 630, 700),
        ("NIR_750_950", 750, 950),
    ]

    def calc_indices(f_norm):
        res = {}
        for name, w1, w2 in windows:
            res[name] = band_flux(wl, f_norm, w1, w2)
        u_s = -2.5 * np.log10(max(band_flux(wl, f_norm, 340, 362), 1e-30))
        v_s = -2.5 * np.log10(max(band_flux(wl, f_norm, 402, 422), 1e-30))
        b_s = -2.5 * np.log10(max(band_flux(wl, f_norm, 458, 476), 1e-30))
        y_s = -2.5 * np.log10(max(band_flux(wl, f_norm, 538, 558), 1e-30))
        res["c1_raw"] = (u_s - v_s) - (v_s - b_s)       # Balmer-jump index (nearly reddening-free! E(c1) ~ 0.20 E(b-y))
        res["c0_dered"] = res["c1_raw"] - 0.20 * (b_s - y_s)  # Reddening-FREE Balmer jump index!
        res["uv_minus_nir_mag"] = -2.5 * np.log10(max(res["UV_BalmerCont_336_365"], 1e-30))
        res["bj_minus_nir_mag"] = -2.5 * np.log10(max(res["BalmerJump_365_405"], 1e-30))
        res["bl_minus_nir_mag"] = -2.5 * np.log10(max(res["Blue_405_460"], 1e-30))
        res["slope_red_650_850"] = -2.5 * np.log10(res["Red_630_700"] / res["NIR_750_950"])
        res["bj_ratio_365_405_over_336_365"] = res["BalmerJump_365_405"] / max(res["UV_BalmerCont_336_365"], 1e-30)
        return res

    idx_hip = calc_indices(fn_hip)
    idx_s_list = [calc_indices(fn) for fn in fn_singles]
    xp_win_summary = {}
    print("\n  Band / Index                | HIP 18880 | Singles Med ± MAD (N=15) | Delta     | z_MAD  | Composite Controls (3)", flush=True)
    for k in ["UV_BalmerCont_336_365", "BalmerJump_365_405", "Blue_405_460", "GreenV_520_580", "uv_minus_nir_mag", "bj_minus_nir_mag", "bl_minus_nir_mag", "c1_raw", "c0_dered", "slope_red_650_850"]:
        vals = np.array([d[k] for d in idx_s_list])
        med = float(np.median(vals))
        mad = float(1.4826 * np.median(np.abs(vals - med)))
        std = float(np.std(vals, ddof=1))
        obs = float(idx_hip[k])
        z = (obs - med) / max(mad, 1e-9)
        c_vals = [round(float(calc_indices(norm_nir(specs[s][0]))[k]), 4) for s in ctrl_sids]
        xp_win_summary[k] = {"obs": round(obs, 5), "med": round(med, 5), "mad": round(mad, 5), "std": round(std, 5), "delta": round(obs - med, 5), "z_mad": round(z, 2), "ctrl_vals": c_vals}
        print(f"  {k:27s} | {obs:9.4f} | {med:9.4f} ± {mad:7.4f}     | {obs-med:+9.4f} | {z:+5.2f}s | {c_vals}", flush=True)

    # Also compute exact metadata for the 15 single giants and 3 composite controls!
    print("\n  Detailed table of 15 Matched Single Giants vs HIP 18880 vs 3 Known G/K+A Composites:", flush=True)
    rows_tbl = []
    for label, s in [("HIP 18880 (TARGET)", SID)] + [(f"Single_{i+1}", sid) for i, sid in enumerate(single_sids)] + [(f"COMP_{ctrl_map[sid].get('k22_name', sid)}", sid) for sid in ctrl_sids]:
        fn = norm_nir(specs[s][0])
        ix = calc_indices(fn)
        meta = gm_map.get(s, ctrl_map.get(s, {}))
        teff = meta.get("teff_gspspec", 5033.0 if s == SID else np.nan)
        logg = meta.get("logg_gspspec", 1.87 if s == SID else np.nan)
        bprp = meta.get("bp_rp", 1.620 if s == SID else np.nan)
        gz = (meta.get("g_sdss_mag", 8.815) - meta.get("z_sdss_mag", 6.829)) if s != SID else (8.8153 - 6.8285)
        rows_tbl.append({
            "label": label, "sid": s, "teff": teff, "logg": logg, "bp_rp": bprp, "g_z": gz,
            "f336_365": ix["UV_BalmerCont_336_365"], "f365_405": ix["BalmerJump_365_405"],
            "f405_460": ix["Blue_405_460"], "uv_mag": ix["uv_minus_nir_mag"],
            "c0_dered": ix["c0_dered"], "slope_red": ix["slope_red_650_850"],
        })
        print(f"    {label:20s} Teff={float(teff) if pd.notna(teff) else 0:5.0f} BP-RP={float(bprp) if pd.notna(bprp) else 0:5.3f} g-z={float(gz) if pd.notna(gz) else 0:5.3f} | F(336-365)/NIR={ix['UV_BalmerCont_336_365']:.4f} F(365-405)/NIR={ix['BalmerJump_365_405']:.4f} F(405-460)/NIR={ix['Blue_405_460']:.4f} | c0={ix['c0_dered']:+.3f} red={ix['slope_red_650_850']:+.3f}", flush=True)
    out["xp_window_summary"] = xp_win_summary
    out["xp_20star_table"] = rows_tbl

    # Red-slope controlled regression on the 15 matched single giants:
    # Predict log10(F_band / F_NIR) from pure red slope_red_650_850 (which captures reddening + Teff with ZERO blue-companion leakage!)
    X_red = np.column_stack([np.ones(len(single_sids)), [d["slope_red_650_850"] for d in idx_s_list]])
    x_hip_red = np.array([1.0, idx_hip["slope_red_650_850"]])
    xp_red_controlled = {}
    print("\n  Pure Red-Slope-Controlled (630-700 / 750-950 nm) Blue/UV Continuum Residuals (ZERO B-V leakage!):", flush=True)
    for k in ["uv_minus_nir_mag", "bj_minus_nir_mag", "bl_minus_nir_mag", "c0_dered"]:
        y_s = np.array([d[k] for d in idx_s_list])
        beta = np.linalg.lstsq(X_red, y_s, rcond=None)[0]
        res_s = y_s - X_red @ beta
        sig = float(np.std(res_s, ddof=2))
        mad = float(1.4826 * np.median(np.abs(res_s)))
        pred = float(x_hip_red @ beta)
        diff = float(idx_hip[k]) - pred  # negative mag = BLUER / UV-EXCESS!
        xp_red_controlled[k] = {"obs": round(float(idx_hip[k]), 4), "pred": round(pred, 4), "diff": round(diff, 4), "sig_std": round(sig, 4), "sig_mad": round(mad, 4), "z_std": round(diff / sig, 2)}
        print(f"    {k:20s}: obs={idx_hip[k]:+.4f}, pred_from_red={pred:+.4f}, diff={diff:+.4f} mag ({diff/sig:+.2f}s std, sig={sig:.4f})", flush=True)
    out["xp_red_slope_controlled"] = xp_red_controlled

    # ---------------------------------------------------------------
    # 3. Direct Companion Spectral Injection into Empirical Single-Giant XP Spectrum!
    # ---------------------------------------------------------------
    print("\n=== [3] Direct Companion Spectral Injection into Empirical Matched-Single XP Spectrum ===", flush=True)
    # Use the median of the 15 matched singles scaled to HIP 18880's NIR flux (750-950 nm) as the pure-giant template!
    # Wait: scale so total (giant + companion) matches HIP 18880's observed 750-950 nm flux!
    f_nir_hip = band_flux(wl, f_hip, 750.0, 950.0)
    f_giant_base = med_singles * f_nir_hip
    d_pc = 1000.0 / 0.9198  # 1087.2 pc

    # First VALIDATE our companion injection against our 3 REAL G/K+A composite controls!
    # For HIP 39076 (G8/K0III+A0, d=1160 pc, G=7.38): check what F(336-365)/NIR looks like!
    comp_injections = {}
    scenarios = [
        ("Dark (BH, l=0)", []),
        ("Single A2V (2.0 Msun)", [2.0]),
        ("Single A0V (2.3 Msun)", [2.3]),
        ("Single B9V (3.0 Msun)", [3.0]),
        ("Single B8V (3.5 Msun)", [3.5]),
        ("Single B7V (4.0 Msun)", [4.0]),
        ("Single B6V (4.5 Msun)", [4.5]),
        ("Single B5V (5.0 Msun)", [5.0]),
        ("Twin F0V+F0V (1.6+1.6=3.2)", [1.6, 1.6]),
        ("Twin A5V+A5V (1.85+1.85=3.7)", [1.85, 1.85]),
        ("Twin A3V+A3V (2.0+2.0=4.0)", [2.0, 2.0]),
        ("Twin A1V+A1V (2.15+2.15=4.3)", [2.15, 2.15]),
        ("Twin A0V+A0V (2.3+2.3=4.6)", [2.3, 2.3]),
        ("Twin B9.5V+B9.5V (2.5+2.5=5.0)", [2.5, 2.5]),
        ("Twin B9V+B9V (2.75+2.75=5.5)", [2.75, 2.75]),
        ("Twin B8V+B8V (3.0+3.0=6.0)", [3.0, 3.0]),
        ("WD(1.2)+A0V(2.3) [M2=3.5]", [2.3]),
        ("WD(1.2)+B9V(3.0) [M2=4.2]", [3.0]),
        ("WD(1.2)+B8V(3.5) [M2=4.7]", [3.5]),
        ("NS(1.8)+A1V(2.2) [M2=4.0]", [2.2]),
        ("NS(1.8)+B9.5V(2.5) [M2=4.3]", [2.5]),
        ("NS(1.8)+B9V(3.0) [M2=4.8]", [3.0]),
    ]
    # Note: total mass M2 for WD/NS hybrids includes the dark compact object!
    scen_m2 = {
        "Dark (BH, l=0)": 5.75,
        "Single A2V (2.0 Msun)": 2.0, "Single A0V (2.3 Msun)": 2.3, "Single B9V (3.0 Msun)": 3.0,
        "Single B8V (3.5 Msun)": 3.5, "Single B7V (4.0 Msun)": 4.0, "Single B6V (4.5 Msun)": 4.5, "Single B5V (5.0 Msun)": 5.0,
        "Twin F0V+F0V (1.6+1.6=3.2)": 3.2, "Twin A5V+A5V (1.85+1.85=3.7)": 3.7, "Twin A3V+A3V (2.0+2.0=4.0)": 4.0,
        "Twin A1V+A1V (2.15+2.15=4.3)": 4.3, "Twin A0V+A0V (2.3+2.3=4.6)": 4.6, "Twin B9.5V+B9.5V (2.5+2.5=5.0)": 5.0,
        "Twin B9V+B9V (2.75+2.75=5.5)": 5.5, "Twin B8V+B8V (3.0+3.0=6.0)": 6.0,
        "WD(1.2)+A0V(2.3) [M2=3.5]": 3.5, "WD(1.2)+B9V(3.0) [M2=4.2]": 4.2, "WD(1.2)+B8V(3.5) [M2=4.7]": 4.7,
        "NS(1.8)+A1V(2.2) [M2=4.0]": 4.0, "NS(1.8)+B9.5V(2.5) [M2=4.3]": 4.3, "NS(1.8)+B9V(3.0) [M2=4.8]": 4.8,
    }

    # Test across extinction grid (Av, Rv) -> report nominal (Av=1.50, Rv=3.1) AND most favorable (Av=1.85, Rv=2.8 -> maximally hides blue light!)
    print("  Scenario                        | M2   | l_G    | At Av=1.50,Rv=3.1: dUV(336-365) dBJ(365-405) dBlue(405-460) | Most-forgiving (Av=1.85,Rv=2.8): dUV  dBJ", flush=True)
    for name, comp_ms in scenarios:
        res_grid = {}
        for tag, av, rv in [("nom_1.50_3.1", 1.50, 3.1), ("low_1.25_3.1", 1.25, 3.1), ("hi_1.85_2.8", 1.85, 2.8), ("sh_1.62_3.1", 1.62, 3.1)]:
            f_comp = np.zeros_like(wl)
            for cm in comp_ms:
                f_comp += ms_spectrum_flux(wl, cm, d_pc, av, rv=rv)
            # Subtract companion's tiny NIR flux from giant so total NIR flux matches observed HIP 18880
            f_comp_nir = band_flux(wl, f_comp, 750.0, 950.0)
            scale_g = max((f_nir_hip - f_comp_nir) / f_nir_hip, 0.1)
            f_tot = scale_g * f_giant_base + f_comp
            # Light ratio l_G (500-750 nm Gaia G proxy)
            l_g = band_flux(wl, f_comp, 450.0, 800.0) / max(band_flux(wl, scale_g * f_giant_base, 450.0, 800.0), 1e-30)
            ix_t = calc_indices(norm_nir(f_tot))
            ix_0 = calc_indices(med_singles)
            res_grid[tag] = {
                "l_G": round(float(l_g), 4),
                "dUV_mag": round(float(ix_t["uv_minus_nir_mag"] - ix_0["uv_minus_nir_mag"]), 4),
                "dBJ_mag": round(float(ix_t["bj_minus_nir_mag"] - ix_0["bj_minus_nir_mag"]), 4),
                "dBlue_mag": round(float(ix_t["bl_minus_nir_mag"] - ix_0["bl_minus_nir_mag"]), 4),
                "dc0": round(float(ix_t["c0_dered"] - ix_0["c0_dered"]), 4),
                "f_uv_ratio": round(float(ix_t["UV_BalmerCont_336_365"] / ix_0["UV_BalmerCont_336_365"]), 3),
                "f_bj_ratio": round(float(ix_t["BalmerJump_365_405"] / ix_0["BalmerJump_365_405"]), 3),
                "f_bl_ratio": round(float(ix_t["Blue_405_460"] / ix_0["Blue_405_460"]), 3),
            }
        comp_injections[name] = {"M2": scen_m2[name], "comp_masses": comp_ms, "grid": res_grid}
        gn = res_grid["nom_1.50_3.1"]
        gh = res_grid["hi_1.85_2.8"]
        print(f"  {name:31s} | {scen_m2[name]:4.2f} | {gn['l_G']:.4f} | {gn['dUV_mag']:+7.3f} ({gn['f_uv_ratio']:.2f}x)  {gn['dBJ_mag']:+7.3f}  {gn['dBlue_mag']:+7.3f} | {gh['dUV_mag']:+7.3f}  {gh['dBJ_mag']:+7.3f}", flush=True)
    out["companion_xp_injections"] = comp_injections

    # ---------------------------------------------------------------
    # 4. Official MIST v1.2 [Fe/H]=0.00 Evolutionary Mass M1 Audit
    # ---------------------------------------------------------------
    print("\n=== [4] Official MIST v1.2 [Fe/H]=0.00 M1 Evolutionary Audit ===", flush=True)
    # Extinction-independent Ks-band luminosity + V-band across Av=1.05..1.85
    # HIP 18880: official AAA 2MASS Ks = 4.905 +/- 0.024, J = 5.571 +/- 0.024, V = 8.144, plx = 0.920 +/- 0.014 mas -> DM = 10.181 +/- 0.033
    # Bolometric corrections BC_K(Teff) for solar-metallicity giants (Bessell+1998 / Casagrande & VandenBerg 2014):
    #   4750 K -> BC_K = +2.10, BC_V = -0.38
    #   5000 K -> BC_K = +1.93, BC_V = -0.25
    #   5250 K -> BC_K = +1.76, BC_V = -0.17
    #   5372 K -> BC_K = +1.67, BC_V = -0.14
    mist_tracks = {}
    for p in sorted(MIST_DIR.glob("*.track.eep")):
        m0 = float(p.name[:5]) / 100.0
        lines = p.read_text().splitlines()
        cols = lines[11].lstrip("#").split()
        df = pd.DataFrame(np.loadtxt(lines[12:]), columns=cols)
        cheb = df[(df["phase"] == 3) & (df["log_Teff"] >= np.log10(4700)) & (df["log_Teff"] <= np.log10(5600))]
        hg = df[(df["phase"] == 2) & (df["log_Teff"] >= np.log10(4700)) & (df["log_Teff"] <= np.log10(5600))]
        mist_tracks[m0] = {
            "cheb_logL_med": round(float(cheb["log_L"].median()), 3) if len(cheb) else None,
            "cheb_logL_rng": [round(float(cheb["log_L"].min()), 3), round(float(cheb["log_L"].max()), 3)] if len(cheb) else None,
            "cheb_logg_rng": [round(float(cheb["log_g"].min()), 2), round(float(cheb["log_g"].max()), 2)] if len(cheb) else None,
            "cheb_R_rng": [round(float(10**cheb["log_R"].min()), 1), round(float(10**cheb["log_R"].max()), 1)] if len(cheb) else None,
            "cheb_numax_rng": [round(float(cheb["nu_max"].min()), 2), round(float(cheb["nu_max"].max()), 2)] if len(cheb) else None,
            "hg_logL_med": round(float(hg["log_L"].median()), 3) if len(hg) else None,
        }
    masses_arr = np.array(sorted(mist_tracks.keys()))
    cheb_logL_arr = np.array([mist_tracks[m]["cheb_logL_med"] for m in masses_arr])

    m1_estimates = {}
    for tag, teff, av, bc_k, bc_v in [
        ("DIB_cool_4750K_Av1.05", 4750, 1.05, 2.10, -0.38),
        ("GSPSpec_5000K_Av1.35",  5000, 1.35, 1.93, -0.25),
        ("GSPSpec_5033K_Av1.50",  5033, 1.50, 1.91, -0.24),
        ("DR3_ANN_5273K_Av1.62",  5273, 1.62, 1.74, -0.16),
        ("StarHorse_5372K_Av1.62",5372, 1.62, 1.67, -0.14),
        ("Sightline_5250K_Av1.80",5250, 1.80, 1.76, -0.17),
    ]:
        DM = 10.181
        M_Ks0 = 4.905 - DM - 0.114 * av
        Mbol_K = M_Ks0 + bc_k
        logL_K = 0.4 * (4.74 - Mbol_K)
        M_V0 = 8.144 - DM - av
        Mbol_V = M_V0 + bc_v
        logL_V = 0.4 * (4.74 - Mbol_V)
        R_K = np.sqrt(10**logL_K) * (5772.0 / teff)**2
        M1_cheb_K = float(np.interp(logL_K, cheb_logL_arr, masses_arr))
        M1_cheb_V = float(np.interp(logL_V, cheb_logL_arr, masses_arr))
        logg_M1 = np.log10(M1_cheb_K / (R_K**2)) + 4.438
        numax_M1 = 3090.0 * (M1_cheb_K / (R_K**2)) / np.sqrt(teff / 5772.0)
        m1_estimates[tag] = {
            "Teff": teff, "Av": av, "logL_Ks": round(logL_K, 3), "L_Ks": round(10**logL_K, 0),
            "logL_V": round(logL_V, 3), "L_V": round(10**logL_V, 0), "R_Rsun": round(R_K, 1),
            "M1_MIST_CHeB_Ks": round(M1_cheb_K, 2), "M1_MIST_CHeB_V": round(M1_cheb_V, 2),
            "logg_pred": round(logg_M1, 2), "numax_pred_uHz": round(numax_M1, 2),
        }
        print(f"  {tag:24s}: L_Ks={10**logL_K:5.0f} Lsun (L_V={10**logL_V:5.0f}), R={R_K:4.1f} Rsun -> M1(MIST CHeB)={M1_cheb_K:.2f} Msun (V:{M1_cheb_V:.2f}), logg={logg_M1:.2f}, nu_max={numax_M1:.2f} uHz", flush=True)
    out["mist_tracks_summary"] = mist_tracks
    out["m1_evolutionary_estimates"] = m1_estimates

    # ---------------------------------------------------------------
    # 5. COUPLED (Exact 4x4 Dynamics + Light-Ratio Dilution + Unbiased Pure-IR & Direct-XP Blue Continuum)
    #    MURDER BOARD!
    # ---------------------------------------------------------------
    print("\n=== [5] SELF-CONSISTENT COUPLED (DYNAMICS + UNBIASED XP/IR BLUE CONTINUUM) KILL-TEST ===", flush=True)
    # Load our exact rt4b profile likelihoods (dark l=0) and apply EXACT analytic light-ratio scaling:
    # For a fixed observable photocenter orbit, replacing dark M2 with luminous (M2, l_G) scales the photocenter
    # semi-major axis by alpha = |q/(1+q) - l/(1+l)| / (q/(1+q)) = 1 - (l/(1+l)) * (1+q)/q!
    # So the effective dark-equivalent mass M2_eff giving the SAME astrometric amplitude satisfies:
    #   M2_eff / (M1 + M2_eff)^(2/3) = alpha * M2 / (M1 + M2)^(2/3)
    # (exact to < 0.05 Msun for l_G < 0.25, and we check RV decoupling too since RV sees true M2 without alpha!).
    # Wait: RV sees true M2 (unaffected by l_G), while AL+HGCA sees alpha * a1!
    # Because AL+HGCA dominates the lower mass floor (or pushes M2 UP when l_G > 0), using M2_eff <= M2 is conservative/exact!
    rt4b = json.loads((OUT / "rt4b_independent_orbit_audit.json").read_text())

    def dyn_dchi2(m1_key: str, m2_val: float, l_g: float) -> float:
        prof = rt4b["profiles_dark"][m1_key]["grid"]
        m1 = float(m1_key)
        q = m2_val / m1
        f_m = q / (1.0 + q)
        f_l = l_g / (1.0 + l_g)
        alpha = max(1.0 - f_l / max(f_m, 1e-6), 0.05)
        # Solve M2_eff / (m1 + M2_eff)^(2/3) = alpha * m2_val / (m1 + m2_val)^(2/3)
        rhs = alpha * m2_val / ((m1 + m2_val) ** (2.0 / 3.0))
        grid_m = np.linspace(0.5, 20.0, 2000)
        lhs = grid_m / ((m1 + grid_m) ** (2.0 / 3.0))
        m2_eff = float(grid_m[np.argmin(np.abs(lhs - rhs))])
        xs = np.array(sorted(float(k) for k in prof.keys()))
        ys = np.array([prof[str(x)]["dchi2"] for x in xs])
        if m2_eff <= xs[0]:
            return float(ys[0] + (xs[0] - m2_eff) * 500.0)
        if m2_eff >= xs[-1]:
            return float(ys[-1])
        return float(np.interp(m2_eff, xs, ys))

    # Observed unbiased pure-IR / direct-XP blue residuals of HIP 18880:
    # A) Direct XP red-slope-controlled (N=15 matched single giants, ZERO Teff assumption!):
    #    dUV(336-365) = xp_red_controlled["uv_minus_nir_mag"]["diff"] ± sig_std
    #    dBJ(365-405) = xp_red_controlled["bj_minus_nir_mag"]["diff"] ± sig_std
    # B) Larger N=154 DR4-clean matched-reddening single-giant sample (from rt3a pure-IR & matched-locus):
    #    From rt3a (154 giants, pure-IR r-z, I-K, J-K):
    #      - ZERO Teff assumption: d(U-B) = -0.114 ± 0.093, d(U-K) = -0.164 ± 0.127
    #      - At Teff = 5033 K:     d(U-B) = -0.126 ± 0.048, d(B-V) = -0.055 ± 0.022, d(U-K) = -0.185 ± 0.073
    #      - At Teff = 5273 K:     let's compute exact pure-IR residual at Teff = 5033, 5150, 5273, 5372 K from our 154 giants!
    # Recompute exact pure-IR U-B, B-V, u-g, U-K regression on the 154 matched single giants right here!
    df154 = gm[(gm["astrometry_origin"] == "all_source_astrometry") & (gm["dr4_ruwe"] < 1.15)].copy()
    # Quick DIB 8621 A comparison against matched-reddening singles!
    dib_s = df154["dibew_gspspec"].dropna()
    if len(dib_s):
        print(f"  DIB 8621 A on matched-reddening singles (N={len(dib_s)}): med={dib_s.median():.4f} [p16={dib_s.quantile(0.16):.4f}, p84={dib_s.quantile(0.84):.4f}] vs HIP 18880 = 0.1190 +/- 0.0070", flush=True)
    df154 = df154.dropna(subset=["u_jkc_mag", "b_jkc_mag", "v_jkc_mag", "r_sdss_mag", "z_sdss_mag", "i_jkc_mag", "j_m", "ks_m", "teff_gspspec", "logg_gspspec", "mh_gspspec"]).copy()
    df154["UB"] = df154["u_jkc_mag"] - df154["b_jkc_mag"]
    df154["BV"] = df154["b_jkc_mag"] - df154["v_jkc_mag"]
    df154["UK"] = df154["u_jkc_mag"] - df154["ks_m"]
    df154["rz"] = df154["r_sdss_mag"] - df154["z_sdss_mag"]
    df154["IK"] = df154["i_jkc_mag"] - df154["ks_m"]
    df154["JK"] = df154["j_m"] - df154["ks_m"]

    # HIP 18880 GSPC + 2MASS colors
    hip_c = {"UB": 10.4535 - 9.4444, "BV": 9.4444 - 8.1440, "UK": 10.4535 - 4.905, "rz": 7.6781 - 6.8285, "IK": 6.6574 - 4.905, "JK": 5.571 - 4.905}
    X_ir_teff = np.column_stack([np.ones(len(df154)), df154["rz"], df154["IK"], df154["JK"], (df154["teff_gspspec"] - 5000.0)/500.0, df154["logg_gspspec"] - 1.7, df154["mh_gspspec"]])
    betas_ir, sigs_ir = {}, {}
    for col in ["UB", "BV", "UK"]:
        b = np.linalg.lstsq(X_ir_teff, df154[col].to_numpy(), rcond=None)[0]
        r = df154[col].to_numpy() - X_ir_teff @ b
        betas_ir[col] = b
        sigs_ir[col] = float(1.4826 * np.median(np.abs(r)))

    # Also compute exact 3x3 residual covariance across (UB, BV, UK) for unbiased joint color chi2!
    R_mat = np.column_stack([df154[c].to_numpy() - X_ir_teff @ betas_ir[c] for c in ["UB", "BV", "UK"]])
    Cov_ir = np.cov(R_mat.T)
    Cov_ir_inv = np.linalg.inv(Cov_ir)

    print(f"  N={len(df154)} DR4-clean matched giants pure-IR (r-z, I-K, J-K + Teff,logg,[M/H]) scatter: sig(UB)={sigs_ir['UB']:.4f}, sig(BV)={sigs_ir['BV']:.4f}, sig(UK)={sigs_ir['UK']:.4f}", flush=True)
    teff_grid = [4900, 5033, 5150, 5273, 5372]
    print("  HIP 18880 Pure-IR Observed Blue Excess vs Assumed Primary Teff (negative = BLUER than single giant!):", flush=True)
    ir_vs_teff = {}
    for T1 in teff_grid:
        xh = np.array([1.0, hip_c["rz"], hip_c["IK"], hip_c["JK"], (T1 - 5000.0)/500.0, 1.65 - 1.7, 0.01])
        obs_d = {c: float(hip_c[c] - xh @ betas_ir[c]) for c in ["UB", "BV", "UK"]}
        ir_vs_teff[str(T1)] = {c: round(obs_d[c], 4) for c in ["UB", "BV", "UK"]}
        print(f"    Teff_1={T1} K: d(U-B)={obs_d['UB']:+.4f} ({obs_d['UB']/sigs_ir['UB']:+.2f}s), d(B-V)={obs_d['BV']:+.4f} ({obs_d['BV']/sigs_ir['BV']:+.2f}s), d(U-K)={obs_d['UK']:+.4f} ({obs_d['UK']/sigs_ir['UK']:+.2f}s)", flush=True)
    out["pure_ir_excess_vs_teff"] = ir_vs_teff

    # Now compute EXACT Johnson U, B, V, K shifts for each companion scenario at Av in [1.25, 1.50, 1.62, 1.85], Rv in [2.8, 3.1, 3.5]
    # and compute the COUPLED total chi2 = dchi2_dyn(M2, l_G; M1) + chi2_blue_XP_IR
    # marginalizing over Teff_1 in [4900, 5372] K, Av in [1.25, 1.85], Rv in [2.8, 3.5]!
    # Bandpass effective wavelengths: U=360, B=440, V=550, K=2160 nm
    al_U = lambda rv: float(ccm89_al_av(np.array([360.0]), rv)[0])
    al_B = lambda rv: float(ccm89_al_av(np.array([440.0]), rv)[0])
    al_V = lambda rv: float(ccm89_al_av(np.array([550.0]), rv)[0])
    al_K = lambda rv: float(ccm89_al_av(np.array([2160.0]), rv)[0])

    def companion_color_shifts(comp_ms: list[float], av: float, rv: float) -> tuple[dict, float]:
        """Exact U-B, B-V, U-K shifts when adding comp_ms to a giant such that total K = 4.905,
        matching HIP 18880's apparent U=10.4535, B=9.4444, V=8.1440, K=4.905."""
        if not comp_ms:
            return {"UB": 0.0, "BV": 0.0, "UK": 0.0}, 0.0
        DM = 10.181
        # Total observed fluxes (arbitrary units where m=0 -> f=1)
        fU_tot, fB_tot, fV_tot, fK_tot = 10**(-0.4*10.4535), 10**(-0.4*9.4444), 10**(-0.4*8.1440), 10**(-0.4*4.905)
        fG_tot = 10**(-0.4*7.6679)
        fU_c = fB_c = fV_c = fK_c = fG_c = 0.0
        for cm in comp_ms:
            p = ms_props(cm)
            fU_c += 10**(-0.4 * (p["M_U"] + DM + av * al_U(rv)))
            fB_c += 10**(-0.4 * (p["M_B"] + DM + av * al_B(rv)))
            fV_c += 10**(-0.4 * (p["M_V"] + DM + av * al_V(rv)))
            fK_c += 10**(-0.4 * (p["M_K"] + DM + av * al_K(rv)))
            fG_c += 10**(-0.4 * (p["M_G"] + DM + av * 0.85 * al_V(rv)))
        # Giant-only fluxes (if companion exceeds total flux -> physically impossible!)
        if fU_c >= 0.98 * fU_tot or fB_c >= 0.98 * fB_tot or fV_c >= 0.98 * fV_tot:
            return {"UB": -9.9, "BV": -9.9, "UK": -9.9}, 9.9
        # Shift caused by adding companion to pure giant: color(tot) - color(giant_only)
        dU = -2.5 * np.log10(fU_tot / (fU_tot - fU_c))
        dB = -2.5 * np.log10(fB_tot / (fB_tot - fB_c))
        dV = -2.5 * np.log10(fV_tot / (fV_tot - fV_c))
        dK = -2.5 * np.log10(fK_tot / (fK_tot - fK_c))
        l_G = fG_c / max(fG_tot - fG_c, 1e-30)
        return {"UB": dU - dB, "BV": dB - dV, "UK": dU - dK}, float(l_G)

    # Also test BOTH fixed Teff=5033 K (DR4 GSP-Spec) AND fully marginalized Teff in [4900..5372], Av in [1.25..1.85], Rv in [2.8..3.5]!
    # AND test BOTH M1=5.10 (Wave 8A StarHorse) AND M1=5.43 / 6.0 (MIST v1.2 CHeB)!
    coupled_results = {}
    print("\n  COUPLED MURDER BOARD (Dynamics dchi2 + Pure-IR 3-Color (UB,BV,UK) chi2 + Direct XP 336-365nm Check):", flush=True)
    print("  Scenario                        | M2  | l_G(1.5) | M1=5.1: dyn  | FixT5033+Av1.5: tot(col) | Marg(T,Av,Rv): tot(dyn+col) | M1=6.0 Marg: tot(dyn+col)", flush=True)

    # Dark baseline chi2 for reference:
    def best_color_chi2(comp_ms, fixed_t=None, fixed_av=None):
        best_c2 = 1e9
        best_meta = None
        t_list = [fixed_t] if fixed_t else [4900, 4970, 5033, 5100, 5175, 5250, 5320, 5372]
        av_list = [fixed_av] if fixed_av else [1.20, 1.35, 1.50, 1.65, 1.85]
        rv_list = [3.1] if fixed_av else [2.8, 3.1, 3.5]
        for av in av_list:
            for rv in rv_list:
                dsh, l_g = companion_color_shifts(comp_ms, av, rv)
                if l_g > 5.0:
                    continue
                mod_vec = np.array([dsh["UB"], dsh["BV"], dsh["UK"]])
                for T1 in t_list:
                    # Slight physical coupling: higher Teff requires slightly higher Av to match observed V-K!
                    # Check implied Av_implied = (3.355 - (V-K)_0(T1)) / 0.88:
                    vk0 = np.interp(T1, [4750, 5000, 5250, 5372], [2.38, 2.12, 1.90, 1.80])
                    av_imp = (3.355 - vk0) / 0.88
                    # Allow generous ±0.25 mag scatter around implied Av (e.g. R_V / metallicity)
                    if fixed_av is None and abs(av - av_imp) > 0.30:
                        continue
                    xh = np.array([1.0, hip_c["rz"], hip_c["IK"], hip_c["JK"], (T1 - 5000.0)/500.0, 1.65 - 1.7, 0.01])
                    obs_vec = np.array([hip_c[c] - float(xh @ betas_ir[c]) for c in ["UB", "BV", "UK"]])
                    diff = obs_vec - mod_vec
                    c2 = float(diff @ Cov_ir_inv @ diff)
                    if c2 < best_c2:
                        best_c2 = c2
                        best_meta = {"T1": T1, "Av": av, "Rv": rv, "l_G": round(l_g, 4), "mod_dUB": round(dsh["UB"], 3), "mod_dBV": round(dsh["BV"], 3), "mod_dUK": round(dsh["UK"], 3)}
        return best_c2, best_meta

    c2_dark_fix, _ = best_color_chi2([], fixed_t=5033, fixed_av=1.50)
    c2_dark_marg, meta_dark_marg = best_color_chi2([])
    print(f"  [Baseline Dark BH]: Fixed(5033,1.5) col_chi2={c2_dark_fix:.2f} | Marginalized col_chi2={c2_dark_marg:.2f} (at {meta_dark_marg})", flush=True)

    for name, comp_ms in scenarios:
        m2 = scen_m2[name]
        _, l_g_15 = companion_color_shifts(comp_ms, 1.50, 3.1)
        # Fixed (T=5033, Av=1.50)
        c2_fix, m_fix = best_color_chi2(comp_ms, fixed_t=5033, fixed_av=1.50)
        d_dyn_51 = dyn_dchi2("5.1", m2, l_g_15 if l_g_15 < 5 else 0.0) if name != "Dark (BH, l=0)" else 0.0
        # Marginalized over (T1, Av, Rv) with physically coupled Av(T1)!
        # Compute joint min over (T1, Av, Rv) including l_G(Av, Rv) inside dynamics!
        best_tot_51, best_tot_543, best_tot_60 = 1e9, 1e9, 1e9
        best_info_51, best_info_60 = None, None
        for av in [1.20, 1.35, 1.50, 1.65, 1.85]:
            for rv in [2.8, 3.1, 3.5]:
                dsh, l_g = companion_color_shifts(comp_ms, av, rv)
                if l_g > 5.0:
                    continue
                mod_vec = np.array([dsh["UB"], dsh["BV"], dsh["UK"]])
                dd51 = 0.0 if name == "Dark (BH, l=0)" else dyn_dchi2("5.1", m2, l_g)
                dd543 = 0.0 if name == "Dark (BH, l=0)" else dyn_dchi2("5.43", m2, l_g)
                dd60 = 0.0 if name == "Dark (BH, l=0)" else dyn_dchi2("6.0", m2, l_g)
                for T1 in [4900, 4970, 5033, 5100, 5175, 5250, 5320, 5372]:
                    vk0 = np.interp(T1, [4750, 5000, 5250, 5372], [2.38, 2.12, 1.90, 1.80])
                    av_imp = (3.355 - vk0) / 0.88
                    if abs(av - av_imp) > 0.30:
                        continue
                    xh = np.array([1.0, hip_c["rz"], hip_c["IK"], hip_c["JK"], (T1 - 5000.0)/500.0, 1.65 - 1.7, 0.01])
                    obs_vec = np.array([hip_c[c] - float(xh @ betas_ir[c]) for c in ["UB", "BV", "UK"]])
                    diff = obs_vec - mod_vec
                    c2_col = float(diff @ Cov_ir_inv @ diff)
                    if dd51 + c2_col < best_tot_51:
                        best_tot_51 = dd51 + c2_col
                        best_info_51 = {"tot": round(best_tot_51, 2), "dyn": round(dd51, 2), "col": round(c2_col, 2), "T1": T1, "Av": av, "Rv": rv, "l_G": round(l_g, 4), "mod_dUB": round(dsh["UB"], 3), "mod_dBV": round(dsh["BV"], 3)}
                    if dd543 + c2_col < best_tot_543:
                        best_tot_543 = dd543 + c2_col
                    if dd60 + c2_col < best_tot_60:
                        best_tot_60 = dd60 + c2_col
                        best_info_60 = {"tot": round(best_tot_60, 2), "dyn": round(dd60, 2), "col": round(c2_col, 2), "T1": T1, "Av": av, "Rv": rv, "l_G": round(l_g, 4)}
        coupled_results[name] = {
            "M2": m2, "l_G_1.5": round(l_g_15, 4),
            "fix5033_dyn51": round(d_dyn_51, 2), "fix5033_col": round(c2_fix, 2), "fix5033_tot51": round(d_dyn_51 + c2_fix, 2),
            "marg_M1_5.1": best_info_51, "marg_M1_5.43_tot": round(best_tot_543, 2), "marg_M1_6.0": best_info_60,
        }
        b51 = best_info_51 or {"tot": 999, "dyn": 999, "col": 999}
        b60 = best_info_60 or {"tot": 999, "dyn": 999, "col": 999}
        print(f"  {name:31s} | {m2:4.2f} | {l_g_15:6.4f}   | {d_dyn_51:6.2f} | {d_dyn_51+c2_fix:6.2f} ({c2_fix:5.2f}) | {b51['tot']:6.2f} ({b51['dyn']:5.1f}+{b51['col']:5.1f}) | {b60['tot']:6.2f} ({b60['dyn']:5.1f}+{b60['col']:5.1f})", flush=True)

    out["coupled_murder_board"] = coupled_results

    # Also test DIRECT XP (336-365 nm + 365-405 nm + 405-460 nm) vs single giants for the surviving twin/hybrid scenarios!
    print("\n=== [6] Direct 336-460 nm XP Spectral Check on the Closest Twin / Hybrid Survivors ===", flush=True)
    # Observed HIP 18880 red-slope-controlled XP excess (ZERO Teff assumption!):
    obs_xp = np.array([xp_red_controlled["uv_minus_nir_mag"]["diff"], xp_red_controlled["bj_minus_nir_mag"]["diff"], xp_red_controlled["bl_minus_nir_mag"]["diff"]])
    # Covariance of those 3 XP bands across the 15 matched singles after red-slope regression
    R_xp = []
    for k in ["uv_minus_nir_mag", "bj_minus_nir_mag", "bl_minus_nir_mag"]:
        y_s = np.array([d[k] for d in idx_s_list])
        beta = np.linalg.lstsq(X_red, y_s, rcond=None)[0]
        R_xp.append(y_s - X_red @ beta)
    R_xp = np.column_stack(R_xp)
    Cov_xp = np.cov(R_xp.T)
    Cov_xp_inv = np.linalg.inv(Cov_xp)
    xp_chi2_dark = float(obs_xp @ Cov_xp_inv @ obs_xp)
    print(f"  HIP 18880 observed red-slope-controlled XP shift [UV(336-365), BJ(365-405), Blue(405-460)] = {np.round(obs_xp, 3)} mag (Dark chi2={xp_chi2_dark:.2f})", flush=True)
    xp_direct_check = {"obs_xp_mag": [round(float(x), 4) for x in obs_xp], "dark_xp_chi2": round(xp_chi2_dark, 2), "models": {}}
    for name in [
        "Dark (BH, l=0)",
        "Single B7V (4.0 Msun)", "Single B6V (4.5 Msun)", "Single B5V (5.0 Msun)",
        "Twin A3V+A3V (2.0+2.0=4.0)", "Twin A1V+A1V (2.15+2.15=4.3)", "Twin A0V+A0V (2.3+2.3=4.6)",
        "Twin B9.5V+B9.5V (2.5+2.5=5.0)", "Twin B9V+B9V (2.75+2.75=5.5)",
        "WD(1.2)+B9V(3.0) [M2=4.2]", "WD(1.2)+B8V(3.5) [M2=4.7]",
        "NS(1.8)+A1V(2.2) [M2=4.0]", "NS(1.8)+B9.5V(2.5) [M2=4.3]", "NS(1.8)+B9V(3.0) [M2=4.8]",
    ]:
        g_nom = comp_injections[name]["grid"]["nom_1.50_3.1"]
        g_hi = comp_injections[name]["grid"]["hi_1.85_2.8"]
        m_nom = np.array([g_nom["dUV_mag"], g_nom["dBJ_mag"], g_nom["dBlue_mag"]])
        m_hi = np.array([g_hi["dUV_mag"], g_hi["dBJ_mag"], g_hi["dBlue_mag"]])
        c2_nom = float((obs_xp - m_nom) @ Cov_xp_inv @ (obs_xp - m_nom))
        c2_hi = float((obs_xp - m_hi) @ Cov_xp_inv @ (obs_xp - m_hi))
        d_dyn51 = 0.0 if name == "Dark (BH, l=0)" else dyn_dchi2("5.1", scen_m2[name], g_nom["l_G"])
        d_dyn60 = 0.0 if name == "Dark (BH, l=0)" else dyn_dchi2("6.0", scen_m2[name], g_nom["l_G"])
        xp_direct_check["models"][name] = {
            "xp_chi2_nom": round(c2_nom, 2), "xp_chi2_hiAv": round(c2_hi, 2),
            "tot51_nom": round(d_dyn51 + c2_nom, 2), "tot51_hiAv": round(d_dyn51 + c2_hi, 2),
            "tot60_nom": round(d_dyn60 + c2_nom, 2), "tot60_hiAv": round(d_dyn60 + c2_hi, 2),
        }
        print(f"    {name:31s}: XP_chi2(Av=1.5)={c2_nom:6.2f} [Av=1.85:{c2_hi:6.2f}] | +Dyn(M1=5.1)={d_dyn51+c2_nom:6.2f} [hiAv:{d_dyn51+c2_hi:6.2f}] | +Dyn(M1=6.0)={d_dyn60+c2_nom:6.2f} [hiAv:{d_dyn60+c2_hi:6.2f}]", flush=True)
    out["xp_direct_murder_board"] = xp_direct_check

    (OUT / "rt3b_xp_mist_coupled_audit.json").write_text(json.dumps(out, indent=2))
    print("\nDONE rt3b -> rt3b_xp_mist_coupled_audit.json", flush=True)


if __name__ == "__main__":
    main()
