#!/usr/bin/env python3
"""
Fast exact convergence polish (< 60s) on the winning M3_pro_cross_lt90 branch of TIC 34040424
at uniform rtol=1e-10, atol=1e-12 (verified at rtol=1e-11, atol=1e-13), updating
s6c_photodyn_fit.json and tic34040424_photodyn_curves.npz cleanly!
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar

sys.path.insert(0, str(Path(__file__).parent))
import s6c_tic34040424_photodyn_fit as s6c

PKG = s6c.PKG


def main():
    t0 = time.time()
    rec = json.loads((PKG / "s6c_photodyn_fit.json").read_text())
    npz = np.load(PKG / "tic34040424_photodyn_curves.npz")
    x_init = npz["best_x"].copy()
    data = s6c.load_all_data(use_all_agis_al=False)
    rv_jit = float(rec["rv_jit_mle_kms"])

    print(f"=== Polishing M3_pro_cross_lt90 to exact rtol=1e-10 convergence (start chi2={rec['best_fit']['chi2_data']}) ===", flush=True)
    # Two-stage polish: tighten to ftol=1e-10, xtol=1e-10, re-optimize RV jitter MLE, final polish!
    x1, d1, _ = s6c.fit_branch(x_init, data, rv_jit=rv_jit, enforce_phys_light=True, sign_mode="free", max_nfev=120, rtol=1e-10)
    print(f"  Pass 1: chi2_data={d1['chi2_data']:.2f} (rchi2={d1['red_chi2']:.4f}, AL={d1['chi2_al']:.1f}, RV={d1['chi2_rv']:.1f}, tP={d1['chi2_t_pri']:.2f}, bP={d1['chi2_b_pri']:.2f}, vP={d1['chi2_v_pri']:.2f}, tS={d1['chi2_t_sec']:.2f})", flush=True)

    opt_j = minimize_scalar(lambda j: s6c.eval_model(x1, data, rv_jit=float(j), rtol=1e-10, return_detail=True)[1]["rv_neg2lnL"],
                            bounds=(0.0, 2.0), method="bounded")
    rv_jit_new = float(opt_j.x)
    x2, d2, sol2 = s6c.fit_branch(x1, data, rv_jit=rv_jit_new, enforce_phys_light=True, sign_mode="free", max_nfev=120, rtol=1e-10)
    _, d2_1e11 = s6c.eval_model(x2, data, rv_jit=rv_jit_new, rtol=1e-11, atol=1e-13, return_detail=True)
    print(f"  Pass 2 (rv_jit={rv_jit_new:.3f} km/s): chi2(1e-10)={d2['chi2_data']:.3f} vs chi2(1e-11)={d2_1e11['chi2_data']:.3f} (rchi2={d2['red_chi2']:.4f}, dof={d2['dof']}, pen={d2['chi2_pen']:.2f})", flush=True)
    print(f"    Breakdown: AL={d2['chi2_al']:.1f} (rms={d2['al_rms_mas']:.4f}mas), RV={d2['chi2_rv']:.1f} (rms={d2['rv_rms_kms']:.3f}km/s, OOS5={d2['rv_oos_5_rms_kms']:.2f}km/s), tP={d2['chi2_t_pri']:.2f}, bP={d2['chi2_b_pri']:.2f}, vP={d2['chi2_v_pri']:.2f}, tS={d2['chi2_t_sec']:.2f}", flush=True)
    print(f"    Light fracs: f1={d2['f1_phys']:.4f}, f2={d2['f2_phys']:.4f}, f3={d2['f3_phys']:.4f}", flush=True)

    # Also test zero mass prior (purely dynamical m1!)
    _, d_noprior, _ = s6c.fit_branch(x2, data, rv_jit=rv_jit_new, m1_prior=None, enforce_phys_light=True, sign_mode="free", max_nfev=60, rtol=1e-10)
    print(f"  [No m1 prior check] m1={d_noprior['params_dict']['m1']}, m2={d_noprior['params_dict']['m2']}, m3={d_noprior['params_dict']['m3']}, R1={d_noprior['params_dict']['R1_rsun']}, i_mut={d_noprior['i_mut_deg']}°, chi2={d_noprior['chi2_data']}", flush=True)

    # Calibrated Jacobian covariance
    J = sol2.jac
    try:
        cov = np.linalg.inv(J.T @ J) * max(1.0, d2["red_chi2"])
    except Exception:
        cov = np.linalg.pinv(J.T @ J) * max(1.0, d2["red_chi2"])
    se = np.sqrt(np.maximum(np.diag(cov), 0.0))
    rng = np.random.default_rng(34040424)
    draws_lin = rng.multivariate_normal(x2, cov, size=1000)
    e_in_d = draws_lin[:, 5] ** 2 + draws_lin[:, 6] ** 2
    w_in_d = np.degrees(np.arctan2(draws_lin[:, 6], draws_lin[:, 5])) % 360.0
    e_out_d = draws_lin[:, 11] ** 2 + draws_lin[:, 12] ** 2
    w_out_d = np.degrees(np.arctan2(draws_lin[:, 12], draws_lin[:, 11])) % 360.0
    ii_d, io_d = np.radians(draws_lin[:, 7]), np.radians(draws_lin[:, 13])
    dO_d = np.radians(draws_lin[:, 8] - draws_lin[:, 14])
    imut_d = np.degrees(np.arccos(np.clip(np.cos(ii_d) * np.cos(io_d) + np.sin(ii_d) * np.sin(io_d) * np.cos(dO_d), -1.0, 1.0)))

    p_err = {
        "m1": round(float(se[0]), 4), "m2": round(float(se[1]), 4), "m3": round(float(se[2]), 4),
        "R1_rsun": round(float(se[3]), 4), "R2_rsun": round(float(se[3] * data["k_R2_over_R1"]), 4),
        "P_in": round(float(se[4]), 6), "e_in": round(float(np.std(e_in_d)), 5),
        "w1_in_deg": round(float(np.std(w_in_d)), 3), "i_in_deg": round(float(se[7]), 4),
        "Om_in_deg": round(float(se[8]), 3), "tp_in_d": round(float(se[9]), 4),
        "P_out": round(float(se[10]), 4), "e_out": round(float(np.std(e_out_d)), 5),
        "w12_out_deg": round(float(np.std(w_out_d)), 3), "i_out_deg": round(float(se[13]), 4),
        "Om_out_deg": round(float(se[14]), 3), "tp_out_d": round(float(se[15]), 3),
        "i_mut_deg": round(float(np.std(imut_d)), 3),
    }

    # Re-run sensitivity checks from polished x2!
    data_80 = s6c.load_all_data(use_all_agis_al=True)
    _, det_80, _ = s6c.fit_branch(x2, data_80, rv_jit=rv_jit_new, enforce_phys_light=True, sign_mode="free", max_nfev=40, rtol=1e-10)
    _, det_m1lo, _ = s6c.fit_branch(x2, data, rv_jit=rv_jit_new, m1_prior=(0.952, 0.005), enforce_phys_light=True, sign_mode="free", max_nfev=40, rtol=1e-10)
    _, det_m1hi, _ = s6c.fit_branch(x2, data, rv_jit=rv_jit_new, m1_prior=(1.116, 0.005), enforce_phys_light=True, sign_mode="free", max_nfev=40, rtol=1e-10)

    # Recompute exact trajectory (2014.5 -> 2064.5) and dense ETV curve!
    t_b_yr = (2014.0 - 2017.5) * 365.25
    t_f_yr = (2065.0 - 2017.5) * 365.25
    sol_b, sol_f, m1, m2, m3, R1 = s6c.integrate_window(x2, t_b_yr, t_f_yr, rtol=1e-10, atol=1e-12)
    mu_in = s6c.G_AU_MSUN_DAY * (m1 + m2)
    yrs_grid = np.linspace(2014.5, 2064.5, 1001)
    t_grid = (yrs_grid - 2017.5) * 365.25
    i_arr, e_arr, w_arr, b_pri_arr, b_sec_arr = [np.zeros_like(yrs_grid) for _ in range(5)]
    for idx_t, tt in enumerate(t_grid):
        yy = sol_b.sol(tt) if tt < 0.0 else sol_f.sol(tt)
        ri, vi = yy[3:6] - yy[0:3], yy[12:15] - yy[9:12]
        a, ecc, inc, Om, w1 = s6c.cartesian_to_elements(ri, vi, mu_in)
        i_arr[idx_t], e_arr[idx_t], w_arr[idx_t] = inc, ecc, w1
        w1_r = np.radians(w1)
        r_pri_rsun = a * (1.0 - ecc * ecc) / (1.0 + ecc * np.sin(w1_r)) * s6c.AU_TO_RSUN
        r_sec_rsun = a * (1.0 - ecc * ecc) / (1.0 - ecc * np.sin(w1_r)) * s6c.AU_TO_RSUN
        ci = abs(np.cos(np.radians(inc)))
        b_pri_arr[idx_t] = r_pri_rsun * ci / R1
        b_sec_arr[idx_t] = r_sec_rsun * ci / R1

    k_rad = data["k_R2_over_R1"]
    b_lim = 1.0 + k_rad
    m20 = (yrs_grid >= 2018.0) & (yrs_grid <= 2030.0)
    y20, i20 = yrs_grid[m20], i_arr[m20]
    s90 = np.where(np.diff(np.sign(i20 - 90.0)) != 0)[0]
    yr_90 = float(y20[s90[0]] + (90.0 - i20[s90[0]]) / (i20[s90[0] + 1] - i20[s90[0]]) * (y20[s90[0] + 1] - y20[s90[0]])) if len(s90) > 0 else None
    m_post = yrs_grid >= 2023.7
    off_idx = np.where(b_pri_arr[m_post] > b_lim)[0]
    yr_pri_off = float(yrs_grid[m_post][off_idx[0]]) if len(off_idx) > 0 else None
    off_s_idx = np.where(b_sec_arr[m_post] > b_lim)[0]
    yr_sec_off = float(yrs_grid[m_post][off_s_idx[0]]) if len(off_s_idx) > 0 else None
    # Also check when primary eclipses first turned ON prior to 2023.7!
    m_pre = yrs_grid <= 2023.7
    on_idx = np.where(b_pri_arr[m_pre] > b_lim)[0]
    yr_pri_on = float(yrs_grid[m_pre][on_idx[-1]]) if len(on_idx) > 0 else None

    e_2018 = float(np.interp(2018.66, yrs_grid, e_arr))
    e_2026 = float(np.interp(2026.66, yrs_grid, e_arr))
    w_2018 = float(np.interp(2018.66, yrs_grid, np.unwrap(np.radians(w_arr))) * 180.0 / np.pi)
    w_2026 = float(np.interp(2026.66, yrs_grid, np.unwrap(np.radians(w_arr))) * 180.0 / np.pi)
    dw_dyr = (w_2026 - w_2018) / 8.0

    t_obs_p = np.array([x["t_d"] for x in data["tess_pri"]])
    c_obs_p = np.round((t_obs_p - t_obs_p[0]) / 20.8565)
    P_lin_p, T0_lin_p = np.polyfit(c_obs_p, t_obs_p, 1)
    etv_cycs, etv_t_mod, etv_b_mod, etv_i_mod = [], [], [], []
    for k_c in range(-2, int(c_obs_p[-1]) + 3):
        tg = T0_lin_p + k_c * P_lin_p
        cc = s6c.find_conjunction_near(sol_f, tg, "PRI", m1, m2, search_hw=2.5)
        if cc is not None:
            etv_cycs.append(k_c); etv_t_mod.append(cc[0]); etv_b_mod.append(cc[1] / R1); etv_i_mod.append(cc[4])
    etv_cycs = np.array(etv_cycs, dtype=float)
    etv_t_mod = np.array(etv_t_mod)
    etv_oc_min = (etv_t_mod - (T0_lin_p + P_lin_p * etv_cycs)) * 1440.0
    etv_yr_mod = 2017.5 + etv_t_mod / 365.25

    np.savez_compressed(
        PKG / "tic34040424_photodyn_curves.npz",
        yrs=yrs_grid, i_in=i_arr, e_in=e_arr, w1_in=w_arr, b_pri=b_pri_arr, b_sec=b_sec_arr,
        etv_yr=etv_yr_mod, etv_oc_min=etv_oc_min, etv_b=np.array(etv_b_mod), etv_i=np.array(etv_i_mod),
        best_x=x2, cov=cov,
    )

    rec["rv_jit_mle_kms"] = round(rv_jit_new, 4)
    rec["best_fit"] = d2
    rec["param_1sig_calibrated"] = p_err
    rec["tol_check_1e11_chi2_data"] = d2_1e11["chi2_data"]
    rec["all_branch_comparison"]["M3_pro_cross_lt90"] = d2
    rec["sensitivity_checks"] = {
        "al_80_agis": {"chi2_data": det_80["chi2_data"], "params": det_80["params_dict"], "i_mut_deg": det_80["i_mut_deg"]},
        "m1_no_prior": {"chi2_data": d_noprior["chi2_data"], "params": d_noprior["params_dict"], "i_mut_deg": d_noprior["i_mut_deg"]},
        "m1_fixed_0p952": {"chi2_data": det_m1lo["chi2_data"], "params": det_m1lo["params_dict"], "i_mut_deg": det_m1lo["i_mut_deg"]},
        "m1_fixed_1p116": {"chi2_data": det_m1hi["chi2_data"], "params": det_m1hi["params_dict"], "i_mut_deg": det_m1hi["i_mut_deg"]},
    }
    rec["evolution_summary"] = {
        "pri_turnon_yr": round(yr_pri_on, 2) if yr_pri_on else None,
        "exact_90deg_crossing_yr": round(yr_90, 3) if yr_90 else None,
        "pri_turnoff_yr": round(yr_pri_off, 2) if yr_pri_off else None,
        "sec_turnoff_yr": round(yr_sec_off, 2) if yr_sec_off else None,
        "e_in_2018p66": round(e_2018, 5), "e_in_2026p66": round(e_2026, 5),
        "delta_e_in_8yr": round(e_2026 - e_2018, 5),
        "w1_in_2018p66_deg": round(w_2018 % 360.0, 2), "w1_in_2026p66_deg": round(w_2026 % 360.0, 2),
        "dw1_dt_deg_per_yr": round(dw_dyr, 3),
    }
    rec["polish_elapsed_s"] = round(time.time() - t0, 1)
    (PKG / "s6c_photodyn_fit.json").write_text(json.dumps(rec, indent=2, default=str))

    print(f"\n=== POLISHED TIC 34040424 SUMMARY ({rec['polish_elapsed_s']}s) ===", flush=True)
    p = d2["params_dict"]
    print(f"  m1={p['m1']}±{p_err['m1']}, m2={p['m2']}±{p_err['m2']}, m3={p['m3']}±{p_err['m3']} Msun | R1={p['R1_rsun']}±{p_err['R1_rsun']}, R2={p['R2_rsun']}±{p_err['R2_rsun']} Rsun", flush=True)
    print(f"  i_mut={d2['i_mut_deg']}±{p_err['i_mut_deg']}° | 90° crossing={yr_90:.3f} | PRI on~{yr_pri_on}, off~{yr_pri_off} | SEC off~{yr_sec_off}", flush=True)
    for pp, ss in zip(d2["pri_pred"], d2["sec_pred"]):
        print(f"    Sec {pp['sector']:3d}: PRI dt={pp['dt_min']:+5.2f}m, b/R1={pp['b_norm_obs']:.3f} vs {pp['b_norm_pred']:.3f}, i={pp['i_in_deg']:.3f}° | SEC dt={ss['dt_min']:+5.2f}m", flush=True)


if __name__ == "__main__":
    main()
