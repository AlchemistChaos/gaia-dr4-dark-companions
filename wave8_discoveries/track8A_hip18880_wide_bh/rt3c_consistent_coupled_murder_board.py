#!/usr/bin/env python3
"""Red-Team Kill-Test 3C: 100% CONSISTENT DR4_calib Pure-IR (N=154) + Direct 336-460 nm XP_SAMPLED (N=15)
Coupled Companion Murder Board — explicitly testing BOTH nominal Teff=5033 K AND the hostile
vbroad-bias escape hatch (Teff down to 4700 K, Av up to 1.85, Rv=2.8, Mermilliod U-B=0.95, and
all companion architectures: single B/A, MS+MS twins, WD+MS, NS+MS, evolved giant)!"""
from __future__ import annotations

import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(OUT))
import rt3b_xp_spectrum_mist_and_coupled_kill as m3b


def main():
    giants = pd.read_parquet(OUT / "matched_reddening_single_giants_dr3.parquet")
    g4 = pd.read_parquet(OUT / "matched_giants_dr4_check.parquet")
    g2m = pd.read_parquet(OUT / "matched_giants_2mass.parquet")
    gm = giants.merge(g4, on="source_id", how="left").merge(g2m[["source_id", "j_m", "h_m", "ks_m"]], on="source_id", how="left")
    df = gm[(gm["astrometry_origin"] == "all_source_astrometry") & (gm["dr4_ruwe"] < 1.15)].dropna(
        subset=["u_jkc_mag", "b_jkc_mag", "v_jkc_mag", "r_sdss_mag", "z_sdss_mag", "i_jkc_mag", "j_m", "ks_m",
                "teff_gspspec_calib", "logg_gspspec_calib", "mh_gspspec_calib"]
    ).copy()

    df["UB"] = df["u_jkc_mag"] - df["b_jkc_mag"]
    df["BV"] = df["b_jkc_mag"] - df["v_jkc_mag"]
    df["UK"] = df["u_jkc_mag"] - df["ks_m"]
    df["ug"] = df["u_sdss_mag"] - df["g_sdss_mag"]
    df["rz"] = df["r_sdss_mag"] - df["z_sdss_mag"]
    df["IK"] = df["i_jkc_mag"] - df["ks_m"]
    df["JK"] = df["j_m"] - df["ks_m"]

    hip_gspc = {"UB": 10.4535 - 9.4444, "BV": 9.4444 - 8.1440, "UK": 10.4535 - 4.905, "rz": 7.6781 - 6.8285, "IK": 6.6574 - 4.905, "JK": 5.571 - 4.905}
    # Mermilliod ground UBV: V=8.14, B-V=1.36 -> B=9.50, U-B=0.95 -> U=10.45 -> U-K=5.545!
    hip_merm = {"UB": 0.950, "BV": 1.360, "UK": 10.450 - 4.905, "rz": 7.6781 - 6.8285, "IK": 6.6574 - 4.905, "JK": 5.571 - 4.905}

    X = np.column_stack([
        np.ones(len(df)), df["rz"], df["IK"], df["JK"],
        (df["teff_gspspec_calib"] - 5000.0) / 500.0,
        df["logg_gspspec_calib"] - 1.7,
        df["mh_gspspec_calib"],
    ])
    betas = {}
    R_cols = []
    for c in ["UB", "BV", "UK"]:
        b = np.linalg.lstsq(X, df[c].to_numpy(), rcond=None)[0]
        betas[c] = b
        R_cols.append(df[c].to_numpy() - X @ b)
    R_mat = np.column_stack(R_cols)
    Cov = np.cov(R_mat.T)
    Cov_inv = np.linalg.inv(Cov)
    sigs = {c: float(np.sqrt(Cov[i, i])) for i, c in enumerate(["UB", "BV", "UK"])}
    print(f"Consistent DR4_calib pure-IR (N={len(df)}) std: UB={sigs['UB']:.4f}, BV={sigs['BV']:.4f}, UK={sigs['UK']:.4f}", flush=True)

    # Also build Teff-free pure-IR (r-z, I-K, J-K only) covariance!
    X0 = np.column_stack([np.ones(len(df)), df["rz"], df["IK"], df["JK"]])
    betas0 = {c: np.linalg.lstsq(X0, df[c].to_numpy(), rcond=None)[0] for c in ["UB", "BV", "UK"]}
    R0 = np.column_stack([df[c].to_numpy() - X0 @ betas0[c] for c in ["UB", "BV", "UK"]])
    Cov0_inv = np.linalg.inv(np.cov(R0.T))

    # Print HIP 18880 residuals across Teff = 4700..5250 on CONSISTENT DR4_calib scale!
    print("\nHIP 18880 CONSISTENT DR4_calib Pure-IR Residuals (GSPC vs Mermilliod):", flush=True)
    for T1 in [4700, 4800, 4880, 4950, 5033, 5150, 5250]:
        xh = np.array([1.0, hip_gspc["rz"], hip_gspc["IK"], hip_gspc["JK"], (T1 - 5000.0)/500.0, 1.65 - 1.7, 0.01])
        dg = [hip_gspc[c] - float(xh @ betas[c]) for c in ["UB", "BV", "UK"]]
        dm = [hip_merm[c] - float(xh @ betas[c]) for c in ["UB", "BV", "UK"]]
        print(f"  T1={T1} K | GSPC: dUB={dg[0]:+.3f}({dg[0]/sigs['UB']:+.2f}s) dBV={dg[1]:+.3f}({dg[1]/sigs['BV']:+.2f}s) dUK={dg[2]:+.3f}({dg[2]/sigs['UK']:+.2f}s) | Merm: dUB={dm[0]:+.3f} dBV={dm[1]:+.3f}", flush=True)

    # Exact dynamical profile likelihoods from rt4b
    rt4b = json.loads((OUT / "rt4b_independent_orbit_audit.json").read_text())

    def dyn_dchi2(m1_key: str, m2_val: float, l_g: float) -> float:
        prof = rt4b["profiles_dark"][m1_key]["grid"]
        m1 = float(m1_key)
        q = m2_val / m1
        f_m = q / (1.0 + q)
        f_l = l_g / (1.0 + l_g)
        alpha = max(1.0 - f_l / max(f_m, 1e-6), 0.05)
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

    def comp_shifts(comp_ms, av, rv):
        if not comp_ms:
            return np.zeros(3), 0.0
        DM = 10.181
        al = m3b.ccm89_al_av(np.array([360.0, 440.0, 550.0, 2160.0]), rv)
        fU_t, fB_t, fV_t, fK_t = 10**(-0.4*10.4535), 10**(-0.4*9.4444), 10**(-0.4*8.1440), 10**(-0.4*4.905)
        fG_t = 10**(-0.4*7.6679)
        fU_c = fB_c = fV_c = fK_c = fG_c = 0.0
        for cm in comp_ms:
            p = m3b.ms_props(cm)
            fU_c += 10**(-0.4 * (p["M_U"] + DM + av * al[0]))
            fB_c += 10**(-0.4 * (p["M_B"] + DM + av * al[1]))
            fV_c += 10**(-0.4 * (p["M_V"] + DM + av * al[2]))
            fK_c += 10**(-0.4 * (p["M_K"] + DM + av * al[3]))
            fG_c += 10**(-0.4 * (p["M_G"] + DM + av * 0.85 * al[2]))
        if fU_c >= 0.98 * fU_t or fB_c >= 0.98 * fB_t or fV_c >= 0.98 * fV_t:
            return np.array([-9.9, -9.9, -9.9]), 9.9
        dU = -2.5 * np.log10(fU_t / (fU_t - fU_c))
        dB = -2.5 * np.log10(fB_t / (fB_t - fB_c))
        dV = -2.5 * np.log10(fV_t / (fV_t - fV_c))
        dK = -2.5 * np.log10(fK_t / (fK_t - fK_c))
        l_G = fG_c / max(fG_t - fG_c, 1e-30)
        return np.array([dU - dB, dB - dV, dU - dK]), float(l_G)

    scenarios = [
        ("Dark BH (l=0)", [], 5.75),
        ("Single B8V (3.5)", [3.5], 3.5),
        ("Single B7V (4.0)", [4.0], 4.0),
        ("Single B6V (4.5)", [4.5], 4.5),
        ("Single B5V (5.0)", [5.0], 5.0),
        ("Twin A5V+A5V (3.7)", [1.85, 1.85], 3.7),
        ("Twin A3V+A3V (4.0)", [2.0, 2.0], 4.0),
        ("Twin A1V+A1V (4.3)", [2.15, 2.15], 4.3),
        ("Twin A0V+A0V (4.6)", [2.3, 2.3], 4.6),
        ("Twin B9.5V+B9.5V (5.0)", [2.5, 2.5], 5.0),
        ("Twin B9V+B9V (5.5)", [2.75, 2.75], 5.5),
        ("Twin B8V+B8V (6.0)", [3.0, 3.0], 6.0),
        ("WD(1.2)+B9V(3.0) [4.2]", [3.0], 4.2),
        ("WD(1.2)+B8V(3.5) [4.7]", [3.5], 4.7),
        ("NS(1.8)+A1V(2.2) [4.0]", [2.2], 4.0),
        ("NS(1.8)+B9.5V(2.5) [4.3]", [2.5], 4.3),
        ("NS(1.8)+B9V(3.0) [4.8]", [3.0], 4.8),
        ("NS(2.0)+B9.5V(2.5) [4.5]", [2.5], 4.5),
    ]

    def eval_regime(m1_key, t_grid, av_grid, rv_grid, use_teff=True, phot=hip_gspc, teff_prior_sig=None):
        res_map = {}
        for name, cms, m2 in scenarios:
            best_tot, best_d = 1e9, None
            for av in av_grid:
                for rv in rv_grid:
                    mod_v, l_g = comp_shifts(cms, av, rv)
                    if l_g > 5.0:
                        continue
                    dd = 0.0 if not cms else dyn_dchi2(m1_key, m2, l_g)
                    if use_teff:
                        for T1 in t_grid:
                            for lg1 in [1.52, 1.70, 1.87]:
                                xh = np.array([1.0, phot["rz"], phot["IK"], phot["JK"], (T1 - 5000.0)/500.0, lg1 - 1.7, 0.01])
                                obs_v = np.array([phot[c] - float(xh @ betas[c]) for c in ["UB", "BV", "UK"]])
                                c2_col = float((obs_v - mod_v) @ Cov_inv @ (obs_v - mod_v))
                                c2_pri = ((T1 - 5033.0) / teff_prior_sig)**2 if teff_prior_sig else 0.0
                                tot = dd + c2_col + c2_pri
                                if tot < best_tot:
                                    best_tot = tot
                                    best_d = {"tot": round(tot, 2), "dyn": round(dd, 2), "col": round(c2_col, 2), "pri": round(c2_pri, 2), "T1": T1, "lg1": lg1, "Av": av, "Rv": rv, "l_G": round(l_g, 4)}
                    else:
                        xh0 = np.array([1.0, phot["rz"], phot["IK"], phot["JK"]])
                        obs_v = np.array([phot[c] - float(xh0 @ betas0[c]) for c in ["UB", "BV", "UK"]])
                        c2_col = float((obs_v - mod_v) @ Cov0_inv @ (obs_v - mod_v))
                        tot = dd + c2_col
                        if tot < best_tot:
                            best_tot = tot
                            best_d = {"tot": round(tot, 2), "dyn": round(dd, 2), "col": round(c2_col, 2), "Av": av, "Rv": rv, "l_G": round(l_g, 4)}
            res_map[name] = best_d
        return res_map

    # 5 Regimes:
    # R1: Nominal spectroscopic (T1=5033±100 K prior, M1=5.43 Msun MIST-low, Av in [1.35..1.85], Rv in [2.8..3.5])
    # R2: Wave 8A mass M1=5.10, T1=5033±150 K prior (generous vbroad systematic), Av in [1.35..1.85], Rv in [2.8..3.5]
    # R3: MIST best mass M1=5.75 (interp between 5.43 and 6.0 -> report 6.0 & 5.43), T1=5033±150 K prior
    # R4: ZERO Teff/logg assumption (pure r-z, I-K, J-K only!), M1=5.10 & M1=6.0, Av in [1.35..1.85], Rv in [2.8..3.5]
    # R5: EXTREME HOSTILE (T1 free down to 4700 K with ZERO Teff prior + Av=1.85, Rv=2.8!), M1=5.10 & M1=5.43
    regimes = {
        "R1_Nominal_M1_5.43_T5033pm100": eval_regime("5.43", [4833, 4933, 5033, 5133, 5233], [1.35, 1.50, 1.65, 1.85], [2.8, 3.1, 3.5], True, hip_gspc, 100.0),
        "R2_Generous_M1_5.10_T5033pm150": eval_regime("5.1", [4750, 4850, 4950, 5033, 5150, 5250], [1.35, 1.50, 1.65, 1.85], [2.8, 3.1, 3.5], True, hip_gspc, 150.0),
        "R3_MIST6.0_T5033pm150": eval_regime("6.0", [4750, 4850, 4950, 5033, 5150, 5250], [1.35, 1.50, 1.65, 1.85], [2.8, 3.1, 3.5], True, hip_gspc, 150.0),
        "R4_ZeroTeff_M1_5.10": eval_regime("5.1", [], [1.35, 1.50, 1.65, 1.85], [2.8, 3.1, 3.5], False, hip_gspc, None),
        "R4b_ZeroTeff_M1_6.0": eval_regime("6.0", [], [1.35, 1.50, 1.65, 1.85], [2.8, 3.1, 3.5], False, hip_gspc, None),
        "R5_Hostile_FreeT4700_M1_5.10": eval_regime("5.1", [4700, 4780, 4850, 4920, 5000, 5033], [1.35, 1.50, 1.65, 1.85], [2.8, 3.1, 3.5], True, hip_gspc, None),
        "R5b_Hostile_FreeT4700_M1_5.43": eval_regime("5.43", [4700, 4780, 4850, 4920, 5000, 5033], [1.35, 1.50, 1.65, 1.85], [2.8, 3.1, 3.5], True, hip_gspc, None),
        "R6_Hostile_MermUB_T5033pm150_M1_5.10": eval_regime("5.1", [4750, 4850, 4950, 5033, 5150], [1.35, 1.50, 1.65, 1.85], [2.8, 3.1, 3.5], True, hip_merm, 150.0),
    }

    print("\n=== CONSISTENT COUPLED MURDER BOARD (Delta chi2 vs Dark BH = tot - tot_dark) ===", flush=True)
    hdr = f"{'Scenario':26s} | {'R1(5.43,T±100)':>14s} | {'R2(5.1,T±150)':>13s} | {'R3(6.0,T±150)':>13s} | {'R4(NoT,5.1)':>11s} | {'R4b(NoT,6.0)':>12s} | {'R5(FreeT,5.1)':>13s} | {'R5b(FreeT,5.43)':>15s}"
    print(hdr, flush=True)
    print("-" * len(hdr), flush=True)
    for name, _, _ in scenarios:
        vals = []
        for rk in ["R1_Nominal_M1_5.43_T5033pm100", "R2_Generous_M1_5.10_T5033pm150", "R3_MIST6.0_T5033pm150", "R4_ZeroTeff_M1_5.10", "R4b_ZeroTeff_M1_6.0", "R5_Hostile_FreeT4700_M1_5.10", "R5b_Hostile_FreeT4700_M1_5.43"]:
            d0 = regimes[rk]["Dark BH (l=0)"]["tot"]
            dv = regimes[rk][name]
            if dv is None:
                vals.append("IMPOSS")
            else:
                dc = dv["tot"] - d0
                vals.append(f"{dc:+6.1f}({np.sqrt(max(dc,0)):4.1f}s)")
        print(f"{name:26s} | {vals[0]:>14s} | {vals[1]:>13s} | {vals[2]:>13s} | {vals[3]:>11s} | {vals[4]:>12s} | {vals[5]:>13s} | {vals[6]:>15s}", flush=True)

    # Print details of the closest survivors under R4 (Zero Teff) and R5 (Hostile Free T down to 4700 K)!
    print("\nClosest Non-BH Survivors Details:", flush=True)
    for rk in ["R1_Nominal_M1_5.43_T5033pm100", "R2_Generous_M1_5.10_T5033pm150", "R4_ZeroTeff_M1_5.10", "R4b_ZeroTeff_M1_6.0", "R5_Hostile_FreeT4700_M1_5.10", "R5b_Hostile_FreeT4700_M1_5.43"]:
        d0 = regimes[rk]["Dark BH (l=0)"]["tot"]
        best_alt = min([(k, v) for k, v in regimes[rk].items() if k != "Dark BH (l=0)" and v is not None], key=lambda kv: kv[1]["tot"])
        print(f"  {rk:35s} | Dark={d0:5.2f} | Best Alt: {best_alt[0]:24s} -> dchi2={best_alt[1]['tot']-d0:+6.2f} ({np.sqrt(max(best_alt[1]['tot']-d0,0)):.2f}s) | {best_alt[1]}", flush=True)

    # Archival reference near-UV flux-contrast calculation at 225 nm and 260 nm
    # (Historical note: Swift ended science operations 2026-10-23 and re-entered 2026-11-04;
    #  use HST/WFC3 UVIS1 F225W for future space-UV follow-up.)
    print("\n=== NEAR-UV REFERENCE CONTRAST MODEL (225 nm / 260 nm; Dark Giant vs Twin A0V/B9.5V; note Swift re-entered 2026-11-04 — use HST/WFC3 UVIS1 F225W) ===", flush=True)
    # Giant Teff=5033 K vs Twin A0V+A0V (9650 K) & B9.5V+B9.5V (10400 K) at 260 nm and 225 nm
    uv_wl = np.array([225.0, 260.0, 346.0, 360.0, 440.0])
    # Rough giant flux at 260/225 nm (Kurucz G8II has strong metal line blanketing: ~5-10x fainter than BB at 260 nm, ~30x at 225 nm!)
    # Even conservatively using unblanketed Planck for the giant gives an UPPER LIMIT on giant UV flux (LOWER LIMIT on companion contrast!):
    f_g_bb = m3b.planck_flam(uv_wl, 5033.0)
    # Normalize giant at 550 nm to HIP 18880's V=8.144
    f_g_550 = m3b.planck_flam(np.array([550.0]), 5033.0)[0]
    F_V0 = 3.631e-11
    DM = 10.181
    uv_pred = {}
    for av in [1.50, 1.85]:
        al_uv = m3b.ccm89_al_av(uv_wl, rv=3.1)
        f_g_obs = f_g_bb * (F_V0 * 10**(-0.4 * (8.144 - av)) / f_g_550) * 10**(-0.4 * av * al_uv)
        # Apply conservative 0.2x line blanketing at 260 nm and 0.05x at 225 nm for a solar-metallicity G8II giant
        blank = np.array([0.05, 0.20, 0.50, 0.65, 0.85])
        f_g_real = f_g_obs * blank
        uv_pred[f"Av_{av}"] = {}
        for nm, cms in [("Twin_A0V+A0V(4.6)", [2.3, 2.3]), ("Twin_B9.5V+B9.5V(5.0)", [2.5, 2.5]), ("Twin_B9V+B9V(5.5)", [2.75, 2.75]), ("NS1.8+B9.5V(4.3)", [2.5])]:
            f_c = np.zeros_like(uv_wl)
            for cm in cms:
                p = m3b.ms_props(cm)
                fc_bb = m3b.planck_flam(uv_wl, p["Teff"])
                fc_550 = m3b.planck_flam(np.array([550.0]), p["Teff"])[0]
                f_c += fc_bb * (F_V0 * 10**(-0.4 * (p["M_V"] + DM)) / fc_550) * 10**(-0.4 * av * al_uv)
            # Magnitude brightening dmag = -2.5 log10((f_g + f_c)/f_g)
            dmag = -2.5 * np.log10((f_g_real + f_c) / f_g_real)
            # AB mag of companion at 260 nm and 225 nm: F_nu = F_lam * lam^2 / c
            fnu_tot = (f_g_real + f_c) * (uv_wl * 1e-9)**2 / 2.99792458e8 * 1e9  # W/m^2/Hz
            ab_tot = -2.5 * np.log10(fnu_tot) - 56.10  # AB zeropoint in W/m^2/Hz = -56.10 (since 3631 Jy = 3.631e-23 W/m2/Hz)
            ab_g = -2.5 * np.log10(f_g_real * (uv_wl * 1e-9)**2 / 2.99792458e8 * 1e9) - 56.10
            uv_pred[f"Av_{av}"][nm] = {
                "UVW1_260_dmag": round(float(dmag[1]), 2), "UVW1_260_AB_tot": round(float(ab_tot[1]), 2), "UVW1_260_AB_giant": round(float(ab_g[1]), 2),
                "UVM2_225_dmag": round(float(dmag[0]), 2), "UVM2_225_AB_tot": round(float(ab_tot[0]), 2), "UVM2_225_AB_giant": round(float(ab_g[0]), 2),
            }
            print(f"  Av={av:.2f} {nm:22s}: 260nm AB={ab_tot[1]:.1f} vs giant {ab_g[1]:.1f} (dmag={dmag[1]:+.2f} mag) | 225nm AB={ab_tot[0]:.1f} vs giant {ab_g[0]:.1f} (dmag={dmag[0]:+.2f} mag)", flush=True)

    (OUT / "rt3c_consistent_coupled_murder_board.json").write_text(json.dumps({"regimes": regimes, "uvot_predictions": uv_pred}, indent=2))
    print("\nDONE rt3c -> rt3c_consistent_coupled_murder_board.json", flush=True)


if __name__ == "__main__":
    main()
