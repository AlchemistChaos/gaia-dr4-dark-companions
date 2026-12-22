#!/usr/bin/env python3
"""Red-Team Kill-Test 2+4C: Exact Joint Orbit Test with de Medeiros & Mayor (1999) OHP CORAVEL
observations (J/A+AS/139/433 recno 285: RV=-47.12 km/s, Disp=2.42 km/s, E/T=6.29, Nobs=2, DeltaT=314d,
Pr(cst)=0.000, Rem=SB -> v1, v2 = -45.41, -48.83 km/s, |dRV/dt| = 3.98 +/- 0.74 km/s/yr!).

Tests:
1. Predictions of Gaia-only MAP (P=35.8 yr) and P=68 yr orbits for (RV, dRV/dt) in 1980-1998 and 2024-2030.
2. Joint 4x4 + AL + RVS + exact 2-epoch CORAVEL fit across t_mid in [1980..1997] for BOTH signs
   (rising vs falling) and both M1=5.10 and M1=5.75 Msun!
"""
from __future__ import annotations

import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize

OUT = Path(__file__).resolve().parent
RAW = OUT / "raw_epochs"
_CAND_REPO = OUT.parents[2] if len(OUT.parents) >= 3 else OUT
REPO = _CAND_REPO if (_CAND_REPO / "code/wave8/track8A/cache").is_dir() else OUT
W8A = REPO / "code/wave8/track8A/cache"
sys.path.insert(0, str(OUT))

from rt4b_independent_orbit_audit import (
    SID, HIP, J2017_5_DAYS, independent_flatten_transits, kepler_xy_rv
)


def main():
    df_ast_raw = pd.read_parquet(RAW / f"{SID}_ast_raw_cdn77.parquet")
    df_rv_raw = pd.read_parquet(RAW / f"{SID}_rv_single_cdn77.parquet")
    gaia_all = json.loads((OUT / "hip18880_gaia_all_tables.json").read_text())
    rt1 = json.loads((OUT / "rt1_alias_literature_archival.json").read_text())

    tr = independent_flatten_transits(df_ast_raw)
    ra0, dec0 = float(tr["ra0"].iloc[0]), float(tr["dec0"].iloc[0])
    cosd = np.cos(np.radians(dec0))
    asa = gaia_all["gaiadr4.all_source_astrometry"]
    hgca = rt1["vizier_hits"]["Brandt_HGCA"]["rows"][0]

    ep_g_ra, ep_g_de = float(hgca["EpochRAgaia"]), float(hgca["EpochDEgaia"])
    ep_h_ra, ep_h_de = float(hgca["EpochRAhip"]), float(hgca["EpochDEhip"])
    dt_he3_ra, dt_he3_de = ep_g_ra - ep_h_ra, ep_g_de - ep_h_de
    dt_hd4_ra, dt_hd4_de = 2017.5 - ep_h_ra, 2017.5 - ep_h_de
    dx_43_mas = (ra0 - float(hgca["RA_ICRS"])) * cosd * 3.6e6
    dy_43_mas = (dec0 - float(hgca["DE_ICRS"])) * 3.6e6

    rt4b = json.loads((OUT / "rt4b_independent_orbit_audit.json").read_text())
    spin_global = np.array(rt4b["frame_spin"]["global_at_hip18880"], dtype=float)

    pm_hg4 = np.array([
        (dt_he3_ra * float(hgca["pmRAhg"]) + dx_43_mas) / dt_hd4_ra,
        (dt_he3_de * float(hgca["pmDEhg"]) + dy_43_mas) / dt_hd4_de,
    ]) + spin_global * (dt_he3_ra / dt_hd4_ra)
    pm_hip = np.array([float(hgca["pmRAhip"]), float(hgca["pmDEhip"])]) + spin_global
    y4_obs = np.concatenate([pm_hg4, pm_hip])

    s_hg_ra = float(hgca["e_pmRAhg"]) * (dt_he3_ra / dt_hd4_ra)
    s_hg_de = float(hgca["e_pmDEhg"]) * (dt_he3_de / dt_hd4_de)
    r_hg = float(hgca["pmRApmDEhg"])
    s_hp_ra, s_hp_de, r_hp = float(hgca["e_pmRAhip"]), float(hgca["e_pmDEhip"]), float(hgca["pmRApmDEhip"])
    r_cra, r_cde = float(hgca["pmRAhipcross"]), float(hgca["pmDEhipcross"])
    sys_fl = 0.015
    C4 = np.array([
        [s_hg_ra**2 + sys_fl**2, r_hg * s_hg_ra * s_hg_de, r_cra * s_hg_ra * s_hp_ra, 0.0],
        [r_hg * s_hg_ra * s_hg_de, s_hg_de**2 + sys_fl**2, 0.0, r_cde * s_hg_de * s_hp_de],
        [r_cra * s_hg_ra * s_hp_ra, 0.0, s_hp_ra**2, r_hp * s_hp_ra * s_hp_de],
        [0.0, r_cde * s_hg_de * s_hp_de, r_hp * s_hp_ra * s_hp_de, s_hp_de**2],
    ], dtype=float)
    L4_inv = np.linalg.inv(np.linalg.cholesky(C4))

    t_a = tr["t_yr_rel"].to_numpy(dtype=float)
    sp = np.sin(tr["psi_rad"].to_numpy(dtype=float))
    cp = np.cos(tr["psi_rad"].to_numpy(dtype=float))
    pial = tr["pi_al"].to_numpy(dtype=float)
    y_a = tr["al_mas"].to_numpy(dtype=float)
    e_a = np.maximum(tr["err_formal_mas"].to_numpy(dtype=float), 0.040)

    rv_g = df_rv_raw[(df_rv_raw["rv_validity_flag"].astype(str).str.lower() == "true") & np.isfinite(df_rv_raw["radial_velocity"])].sort_values("obs_time_rv")
    t_r = (rv_g["obs_time_rv"].to_numpy(dtype=float) - J2017_5_DAYS) / 365.25
    v_r = rv_g["radial_velocity"].to_numpy(dtype=float)
    e_r = np.hypot(rv_g["radial_velocity_error"].to_numpy(dtype=float), 0.30)

    zp_bias = float(asa["tentative_parallax_bias"])
    t_h_grid = np.linspace(-dt_hd4_ra - 1.6, -dt_hd4_ra + 1.6, 7)
    t_hc = t_h_grid - np.mean(t_h_grid)
    denom_h = float(np.sum(t_hc ** 2))

    X_al = np.column_stack([sp, cp, sp * t_a, cp * t_a, pial])
    X_4 = np.array([
        [-1.0 / dt_hd4_ra, 0.0, 1.0, 0.0, 0.0],
        [0.0, -1.0 / dt_hd4_de, 0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0, 0.0, 0.0],
        [0.0, 0.0, 0.0, 1.0, 0.0],
    ], dtype=float)
    X_ast_w = np.vstack([X_al / e_a[:, None], L4_inv @ X_4])
    XTX_inv = np.linalg.inv(X_ast_w.T @ X_ast_w)

    # CORAVEL exact 2-epoch covariance:
    # Single-epoch error: internal (2.42/6.29 = 0.385) + giant jitter (0.25) = 0.459 km/s
    # Shared CORAVEL-to-Gaia RVS zero-point uncertainty: 0.50 km/s
    sig_ep = np.hypot(2.42 / 6.29, 0.25)  # 0.459 km/s
    sig_zp = 0.50
    C_cor = np.array([[sig_ep**2 + sig_zp**2, sig_zp**2], [sig_zp**2, sig_ep**2 + sig_zp**2]])
    C_cor_inv = np.linalg.inv(C_cor)
    dt_cor_half = 314.0 / (2.0 * 365.25)  # 0.42984 yr
    dv_half = 2.42 / np.sqrt(2.0)         # 1.7112 km/s -> |v2 - v1| = 3.422 km/s
    # Note: sigma(v2 - v1) = sqrt(2)*sig_ep = 0.649 km/s -> 3.422 / 0.649 = 5.27 sigma!
    #       sigma(mean) = sqrt(sig_ep^2/2 + sig_zp^2) = 0.596 km/s

    def eval_fit(params, M1=5.10, cor_cfg=None, fixed_P=None):
        if fixed_P is not None:
            P = fixed_P
            log_M2, es, ec, tp_rel, inc, Om = params
        else:
            log_P, log_M2, es, ec, tp_rel, inc, Om = params
            P = float(np.exp(log_P))
        M2 = float(np.exp(log_M2))
        e = float(np.hypot(es, ec))
        if P < 8.0 or P > 250.0 or M2 < 0.5 or M2 > 40.0 or e >= 0.96 or inc < 0.02 or inc > np.pi - 0.02:
            return 1e12, None
        w1 = float(np.arctan2(es, ec))
        plx_zp = 0.922
        for _ in range(2):
            dx_a, dy_a, _ = kepler_xy_rv(t_a, P, e, w1, tp_rel, inc, Om, M1, M2, plx_zp, 1.0)
            dx_h, dy_h, _ = kepler_xy_rv(t_h_grid, P, e, w1, tp_rel, inc, Om, M1, M2, plx_zp, 1.0)
            x_h, y_h = float(np.mean(dx_h)), float(np.mean(dy_h))
            vx_h = float(np.sum(t_hc * (dx_h - x_h)) / denom_h)
            vy_h = float(np.sum(t_hc * (dy_h - y_h)) / denom_h)
            r_al = y_a - (dx_a * sp + dy_a * cp)
            r_4 = y4_obs - np.array([-x_h / dt_hd4_ra, -y_h / dt_hd4_de, vx_h, vy_h])
            rhs = np.concatenate([r_al / e_a, L4_inv @ r_4])
            theta = XTX_inv @ (X_ast_w.T @ rhs)
            plx_zp = max(float(theta[4]) - zp_bias, 0.2)
        res_ast = rhs - X_ast_w @ theta
        chi2_al = float(np.sum(res_ast[:len(t_a)]**2))
        chi2_h4 = float(np.sum(res_ast[len(t_a):]**2))

        _, _, rv_g_mod = kepler_xy_rv(t_r, P, e, w1, tp_rel, inc, Om, M1, M2, plx_zp, 1.0)
        w_r = 1.0 / (e_r**2)
        if cor_cfg is None:
            gamma = float(np.sum(w_r * (v_r - rv_g_mod)) / np.sum(w_r))
            chi2_rv = float(np.sum(((v_r - gamma - rv_g_mod) / e_r)**2))
            chi2_cor = 0.0
        else:
            t_mid_yr, sign = cor_cfg
            t_cor_rel = np.array([t_mid_yr - dt_cor_half - 2017.5, t_mid_yr + dt_cor_half - 2017.5])
            v_cor_obs = np.array([-47.12 - sign * dv_half, -47.12 + sign * dv_half])
            _, _, rv_c_mod = kepler_xy_rv(t_cor_rel, P, e, w1, tp_rel, inc, Om, M1, M2, plx_zp, 1.0)
            # Exact optimal gamma combining independent Gaia RVS + correlated 2x2 CORAVEL
            ones2 = np.ones(2)
            num_g = float(np.sum(w_r * (v_r - rv_g_mod)) + ones2 @ C_cor_inv @ (v_cor_obs - rv_c_mod))
            den_g = float(np.sum(w_r) + ones2 @ C_cor_inv @ ones2)
            gamma = num_g / den_g
            chi2_rv = float(np.sum(((v_r - gamma - rv_g_mod) / e_r)**2))
            dr_c = (v_cor_obs - gamma - rv_c_mod)
            chi2_cor = float(dr_c @ C_cor_inv @ dr_c)
        return chi2_al + chi2_h4 + chi2_rv + chi2_cor, {
            "chi2_tot": round(chi2_al + chi2_h4 + chi2_rv + chi2_cor, 3),
            "chi2_al": round(chi2_al, 3), "chi2_h4": round(chi2_h4, 3),
            "chi2_rv": round(chi2_rv, 3), "chi2_cor": round(chi2_cor, 3),
            "P": round(P, 3), "e": round(e, 4), "M1": M1, "M2": round(M2, 3),
            "inc_deg": round(float(np.degrees(inc)), 2), "Om_deg": round(float(np.degrees(Om) % 360), 2),
            "w1_deg": round(float(np.degrees(w1) % 360), 2), "tp_yr": round(2017.5 + tp_rel, 3),
            "gamma": round(gamma, 3), "plx_zp": round(plx_zp, 4),
        }

    # 1. Fit Gaia-only MAP (P free) and fixed P=68 yr (Wave 8A MCMC median) for M1=5.10 and M1=5.75
    def fit_model(M1=5.10, cor_cfg=None, fixed_P=None):
        best_val, best_info = 1e12, None
        starts = []
        if fixed_P is None:
            for P0 in [34.0, 36.5, 42.0, 55.0, 70.0]:
                for e0 in [0.55, 0.76]:
                    w0 = np.radians(172.0)
                    starts.append(np.array([np.log(P0), np.log(5.8), e0*np.sin(w0), e0*np.cos(w0), 4.6, np.radians(128.0), np.radians(228.0)]))
        else:
            for e0 in [0.45, 0.65, 0.78]:
                w0 = np.radians(170.0)
                starts.append(np.array([np.log(6.5 if fixed_P > 50 else 5.8), e0*np.sin(w0), e0*np.cos(w0), 4.6, np.radians(126.0), np.radians(227.0)]))
        for p0 in starts:
            res = minimize(lambda x: eval_fit(x, M1=M1, cor_cfg=cor_cfg, fixed_P=fixed_P)[0], p0, method="Nelder-Mead", options={"maxiter": 3500, "xatol": 1e-4, "fatol": 1e-4})
            res = minimize(lambda x: eval_fit(x, M1=M1, cor_cfg=cor_cfg, fixed_P=fixed_P)[0], res.x, method="Powell", options={"maxiter": 2500, "ftol": 1e-5})
            v, info = eval_fit(res.x, M1=M1, cor_cfg=cor_cfg, fixed_P=fixed_P)
            if v < best_val and info is not None:
                best_val, best_info = v, info
        return best_info

    out = {"coravel_obs": {"RV_mean": -47.12, "Disp": 2.42, "Nobs": 2, "DeltaT_d": 314, "v1_v2": [-48.83, -45.41], "abs_dRV_dt": 3.98, "sig_dRV_dt": round(float(np.sqrt(2)*sig_ep/(314/365.25)), 2)}}

    print("=== [1] Gaia-Only Orbits Predicted RV & dRV/dt in 1981-1997 AND 2024-2030 ===", flush=True)
    m_free_51 = fit_model(M1=5.10, cor_cfg=None, fixed_P=None)
    m_p68_51 = fit_model(M1=5.10, cor_cfg=None, fixed_P=68.0)
    m_free_575 = fit_model(M1=5.75, cor_cfg=None, fixed_P=None)
    out["gaia_only"] = {"M1_5.10_free": m_free_51, "M1_5.10_P68": m_p68_51, "M1_5.75_free": m_free_575}
    print(f"  Gaia-only MAP (M1=5.10): P={m_free_51['P']} yr, e={m_free_51['e']}, M2={m_free_51['M2']}, tp={m_free_51['tp_yr']}, tp-P={m_free_51['tp_yr']-m_free_51['P']:.2f}, chi2={m_free_51['chi2_tot']}", flush=True)
    print(f"  Gaia-only P68 (M1=5.10): P={m_p68_51['P']} yr, e={m_p68_51['e']}, M2={m_p68_51['M2']}, tp={m_p68_51['tp_yr']}, chi2={m_p68_51['chi2_tot']} (dchi2={m_p68_51['chi2_tot']-m_free_51['chi2_tot']:+.2f})", flush=True)
    print(f"  Gaia-only MAP (M1=5.75): P={m_free_575['P']} yr, e={m_free_575['e']}, M2={m_free_575['M2']}, tp={m_free_575['tp_yr']}, chi2={m_free_575['chi2_tot']}", flush=True)

    def pred_rv_and_slope(m, yrs):
        t_rel = np.asarray(yrs, dtype=float) - 2017.5
        eps = 0.05
        _, _, rv0 = kepler_xy_rv(t_rel, m["P"], m["e"], np.radians(m["w1_deg"]), m["tp_yr"] - 2017.5, np.radians(m["inc_deg"]), np.radians(m["Om_deg"]), m["M1"], m["M2"], m["plx_zp"])
        _, _, rvp = kepler_xy_rv(t_rel + eps, m["P"], m["e"], np.radians(m["w1_deg"]), m["tp_yr"] - 2017.5, np.radians(m["inc_deg"]), np.radians(m["Om_deg"]), m["M1"], m["M2"], m["plx_zp"])
        _, _, rvm = kepler_xy_rv(t_rel - eps, m["P"], m["e"], np.radians(m["w1_deg"]), m["tp_yr"] - 2017.5, np.radians(m["inc_deg"]), np.radians(m["Om_deg"]), m["M1"], m["M2"], m["plx_zp"])
        return rv0 + m["gamma"], (rvp - rvm) / (2 * eps)

    hist_yrs = np.arange(1981, 1998, 1.0)
    rv36_h, sl36_h = pred_rv_and_slope(m_free_51, hist_yrs)
    rv68_h, sl68_h = pred_rv_and_slope(m_p68_51, hist_yrs)
    print("\n  Year | MAP(P=35.8) RV & dRV/dt   | P=68 yr RV & dRV/dt", flush=True)
    hist_tbl = []
    for y, r36, s36, r68, s68 in zip(hist_yrs, rv36_h, sl36_h, rv68_h, sl68_h):
        print(f"  {int(y)} | {r36:+7.2f} km/s ({s36:+6.2f}/yr) | {r68:+7.2f} km/s ({s68:+6.2f}/yr)", flush=True)
        hist_tbl.append({"yr": int(y), "rv36": round(float(r36), 2), "sl36": round(float(s36), 2), "rv68": round(float(r68), 2), "sl68": round(float(s68), 2)})
    out["hist_predictions"] = hist_tbl

    fut_yrs = [2024.0, 2025.0, 2026.0, 2026.5, 2027.0, 2027.5, 2028.0, 2029.0, 2030.0]
    rv36_f, sl36_f = pred_rv_and_slope(m_free_51, fut_yrs)
    rv68_f, sl68_f = pred_rv_and_slope(m_p68_51, fut_yrs)
    print("\n  Future RV Predictions (2024-2030):", flush=True)
    fut_tbl = []
    for y, r36, s36, r68, s68 in zip(fut_yrs, rv36_f, sl36_f, rv68_f, sl68_f):
        print(f"  {y:6.1f} | MAP(P=35.8): {r36:+7.2f} ({s36:+5.2f}/yr) | P=68: {r68:+7.2f} ({s68:+5.2f}/yr) | diff={r36-r68:+.2f}", flush=True)
        fut_tbl.append({"yr": y, "rv36": round(float(r36), 2), "sl36": round(float(s36), 2), "rv68": round(float(r68), 2), "sl68": round(float(s68), 2)})
    out["future_predictions"] = fut_tbl

    # 2. Exact joint fit with CORAVEL (v1, v2) across t_mid in 1982..1996 for BOTH rising (+1) and falling (-1)!
    print("\n=== [2] Exact Joint Orbit Fit with de Medeiros & Mayor (1999) 2-Epoch CORAVEL ===", flush=True)
    cor_scan = {}
    chi2_base = m_free_51["chi2_tot"]
    for t_mid in [1982.0, 1984.0, 1985.0, 1986.0, 1987.0, 1988.0, 1989.0, 1990.0, 1991.0, 1992.0, 1994.0, 1996.0]:
        cor_scan[str(int(t_mid))] = {}
        for sname, sgn in [("falling", -1.0), ("rising", +1.0)]:
            mf = fit_model(M1=5.10, cor_cfg=(t_mid, sgn), fixed_P=None)
            m68 = fit_model(M1=5.10, cor_cfg=(t_mid, sgn), fixed_P=68.0)
            cor_scan[str(int(t_mid))][sname] = {
                "free": mf, "dchi2_free_vs_gaia": round(mf["chi2_tot"] - chi2_base, 2),
                "P68_chi2": m68["chi2_tot"], "dchi2_P68_vs_gaia": round(m68["chi2_tot"] - chi2_base, 2),
                "dchi2_P68_vs_free": round(m68["chi2_tot"] - mf["chi2_tot"], 2),
            }
        f_fall = cor_scan[str(int(t_mid))]["falling"]
        f_rise = cor_scan[str(int(t_mid))]["rising"]
        print(
            f"  t_mid={int(t_mid)} | FALLING: P={f_fall['free']['P']:5.1f} e={f_fall['free']['e']:.3f} M2={f_fall['free']['M2']:4.2f} dchi2={f_fall['dchi2_free_vs_gaia']:+6.2f} (P68 dchi2={f_fall['dchi2_P68_vs_gaia']:+6.1f})"
            f" | RISING: P={f_rise['free']['P']:5.1f} e={f_rise['free']['e']:.3f} M2={f_rise['free']['M2']:4.2f} dchi2={f_rise['dchi2_free_vs_gaia']:+6.2f} (P68 dchi2={f_rise['dchi2_P68_vs_gaia']:+6.1f})",
            flush=True,
        )
    out["coravel_joint_scan_M1_5p10"] = cor_scan

    # Also test M1=5.75 Msun at the best CORAVEL epochs (1985-1990)
    cor_575 = {}
    for t_mid in [1985.0, 1986.0, 1987.0, 1988.0, 1989.0, 1990.0]:
        mf_f = fit_model(M1=5.75, cor_cfg=(t_mid, -1.0), fixed_P=None)
        mf_r = fit_model(M1=5.75, cor_cfg=(t_mid, +1.0), fixed_P=None)
        cor_575[str(int(t_mid))] = {"falling": mf_f, "rising": mf_r}
        print(f"  M1=5.75 t_mid={int(t_mid)} | FALL: P={mf_f['P']} e={mf_f['e']} M2={mf_f['M2']} dchi2={mf_f['chi2_tot']-m_free_575['chi2_tot']:+.2f} | RISE: P={mf_r['P']} e={mf_r['e']} M2={mf_r['M2']} dchi2={mf_r['chi2_tot']-m_free_575['chi2_tot']:+.2f}", flush=True)
    out["coravel_joint_scan_M1_5p75"] = cor_575

    (OUT / "rt4c_coravel_joint_orbit.json").write_text(json.dumps(out, indent=2))
    print("DONE rt4c -> rt4c_coravel_joint_orbit.json", flush=True)


if __name__ == "__main__":
    main()
