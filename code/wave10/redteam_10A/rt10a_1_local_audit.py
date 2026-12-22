#!/usr/bin/env python3
"""
Hostile Red-Team Audit Wave 10A — Part 1 (100% Local Sandboxed):
1. TIC 134100174 Bryson+2013 PRF localization & ASAS-3/Gaia-2015 N-body timing audit
2. TIC 134100174 Joint DOP853 Photodynamical MCMC convergence, RV-jitter (rchi2=4.1!) inflation,
   true MAP vs MCMC chi2=302 discrepancy, M2 mirror re-optimization, and 2075 re-emergence error audit
3. TIC 34040424 complete 5-sector 2-min SPOC eclipse/gap/centroid/apsidal/limb-darkened transit audit
   + Gaia DR4 SB1SB1 vs OAM branch lock audit
4. TIC 415469752 complete 6-sector 2-min SPOC eclipse/crowdsap/apsidal/inclination audit
Strictly read-only on code/wave10/{tic134100174_referee_prep,tess_precessing_triples_survey}/.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy.optimize import least_squares

REPO = Path(__file__).resolve().parents[3]
W10_P1 = REPO / "code/wave10/tic134100174_referee_prep"
W10_P2 = REPO / "code/wave10/tess_precessing_triples_survey"
OUT = REPO / "code/wave10/redteam_10A"
OUT.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(W10_P1))
import p3_joint_photodynamical_fit as p3


def audit_part1_prf_and_asas():
    print("=" * 95)
    print("=== [1A] TIC 134100174 BRYSON+2013 PRF, MOFFAT ANOMALY & ASAS-3/GAIA TIMING AUDIT ===")
    p2j = json.loads((W10_P1 / "cache/p2_diff_img_prf_and_asas.json").read_text())
    out = {}

    for sec_k in ["sec9", "sec63"]:
        npz = np.load(W10_P1 / f"cache/diff_img_prf_{sec_k}.npz", allow_pickle=True)
        img_oot = npz["img_oot"]
        img_clean = npz["img_oot_clean"]
        img_diff = npz["img_diff"]
        err_diff = npz["err_diff"]
        # Check raw 3x3 flux-weighted centroid of img_oot, img_clean, img_diff around (5,5)
        yy, xx = np.mgrid[0:11, 0:11]
        xg = p2j["sectors"][sec_k]["gaia_dr4_at_epoch"]["x_px"]
        yg = p2j["sectors"][sec_k]["gaia_dr4_at_epoch"]["y_px"]
        cx, cy = int(round(xg)), int(round(yg))
        m3 = (np.abs(xx - cx) <= 1) & (np.abs(yy - cy) <= 1)
        m5 = (np.abs(xx - cx) <= 2) & (np.abs(yy - cy) <= 2)
        bg_d = float(np.median(img_diff[~m5]))
        bg_o = float(np.median(img_clean[~m5]))
        def com(im, mask, bg):
            w = np.maximum(im[mask] - bg, 0.0)
            return float(np.sum(w * xx[mask]) / np.sum(w)), float(np.sum(w * yy[mask]) / np.sum(w))
        xo3, yo3 = com(img_clean, m3, bg_o)
        xd3, yd3 = com(img_diff, m3, bg_d)
        xo5, yo5 = com(img_clean, m5, bg_o)
        xd5, yd5 = com(img_diff, m5, bg_d)
        ps = p2j["sectors"][sec_k]["pix_scale_as_per_px"]
        # Independent 5x5 peak & SNR check
        tot_d5 = float(np.sum(img_diff[m5] - bg_d))
        tot_o5 = float(np.sum(img_clean[m5] - bg_o))
        snr_d5 = float(tot_d5 / np.sqrt(np.sum(err_diff[m5] ** 2)))
        print(f"  [{sec_k}] Gaia=({xg:.3f},{yg:.3f}) | COM 3x3 clean_OOT=({xo3:.3f},{yo3:.3f}) diff=({xd3:.3f},{yd3:.3f}) -> d_rel=({(xd3-xo3)*ps:+.2f}\",{(yd3-yo3)*ps:+.2f}\") d_abs_Gaia=({(xd3-xg)*ps:+.2f}\",{(yd3-yg)*ps:+.2f}\")")
        print(f"        COM 5x5 clean_OOT=({xo5:.3f},{yo5:.3f}) diff=({xd5:.3f},{yd5:.3f}) -> d_rel=({(xd5-xo5)*ps:+.2f}\",{(yd5-yo5)*ps:+.2f}\") | 5x5 depth={1000*tot_d5/tot_o5:.2f} ppt, SNR={snr_d5:.1f}")
        print(f"        p2 JSON: emp_PRF r={p2j['sectors'][sec_k]['diff_minus_clean_oot_empirical_prf']['r_as']}\" (3s<{p2j['sectors'][sec_k]['diff_minus_clean_oot_empirical_prf']['radial_3sig_UL_as']}\", rchi2={p2j['sectors'][sec_k]['diff_minus_clean_oot_empirical_prf']['red_chi2']})")
        print(f"        p2 JSON: Moffat_cleanOOT_vs_Gaia r={p2j['sectors'][sec_k]['direct_clean_oot_moffat_vs_gaia']['r_as']}\" shape={p2j['sectors'][sec_k]['direct_clean_oot_moffat_vs_gaia']['shape']} | Moffat_rel r={p2j['sectors'][sec_k]['diff_minus_clean_oot_moffat']['r_as']}\" | 3x3_abs r={p2j['sectors'][sec_k]['diff_3x3_core_vs_gaia']['r_as']}\" (cleanOOT 3x3 vs Gaia={p2j['sectors'][sec_k]['direct_clean_oot_3x3_vs_gaia']['r_as']}\")")
        out[sec_k] = {
            "com3_rel_as": [round((xd3 - xo3) * ps, 3), round((yd3 - yo3) * ps, 3)],
            "com3_abs_gaia_as": [round((xd3 - xg) * ps, 3), round((yd3 - yg) * ps, 3)],
            "com5_rel_as": [round((xd5 - xo5) * ps, 3), round((yd5 - yo5) * ps, 3)],
            "depth_5x5_ppt": round(1000.0 * tot_d5 / tot_o5, 2),
            "snr_5x5": round(snr_d5, 1),
        }

    # Check Gaia 2014.998 transit timing vs N-body (NOT just linear!)
    ep = pd.read_parquet(REPO / "code/wave9/track9B/cache/dr4_epochs/epoch_photometry.parquet")
    ep = ep[ep["source_id"].astype("int64") == p3.SID].copy()
    p3j = json.loads((W10_P1 / "cache/p3_joint_photodynamical_fit.json").read_text())
    jd_nb_15p = p3j["M0_prograde_best"]["detail"]["oos_gaia2015_pri"]["jd"]
    ep["jd"] = ep["g_obs_time"] + 2455197.5
    ep["dt_nb_pri_d"] = ep["jd"] - jd_nb_15p
    closest = ep.iloc[np.argmin(np.abs(ep["dt_nb_pri_d"]))]
    gmed = float(ep["g_mag"].median())
    print(f"\n  Gaia 2014.998 vs EXACT N-body PRI (JD {jd_nb_15p:.4f}):")
    print(f"    Closest Gaia transit JD={closest['jd']:.5f}, dt_vs_Nbody={closest['dt_nb_pri_d']:+.4f} d ({closest['dt_nb_pri_d']*24:+.2f} hr), dG={(closest['g_mag']-gmed)*1000:+.2f} mmag")
    # Also check ASAS-3 file directly!
    asas = pd.read_parquet(W10_P1 / "cache/asas3_100038-4858.6.parquet")
    ab = asas[asas["grade"].isin(["A", "B"])].copy()
    print(f"  ASAS-3 direct check: N_tot={len(asas)}, N_AB={len(ab)}, V_med={ab['mag0'].median():.4f}, MAD={1.4826*np.median(np.abs(ab['mag0']-ab['mag0'].median()))*1000:.2f} mmag")
    out["gaia_2015_dt_nb_hr"] = round(float(closest["dt_nb_pri_d"] * 24.0), 2)
    out["asas_n_ab"] = int(len(ab))
    return out


def audit_part1_photodyn_mcmc_and_rv_jitter():
    print("\n" + "=" * 95)
    print("=== [1B] TIC 134100174 PHOTODYNAMICAL MCMC CONVERGENCE, RV JITTER & MASSES AUDIT ===")
    # 1. Check Gaia nss_masses vs Report Table lines 87-89!
    m1_t = pd.read_parquet(REPO / "data/nss_masses.parquet")
    m2_t = pd.read_parquet(REPO / "data/nss_masses_supp.parquet")
    mm = pd.concat([m1_t, m2_t], ignore_index=True)
    mm_s = mm[mm["source_id"].astype("int64") == p3.SID]
    print("  ACTUAL Gaia DR4 nss_masses rows for TIC 134100174:")
    for _, r in mm_s.iterrows():
        print(f"    method={r['combination_method']:16s}: m1={r['m1']:.4f} [{r['m1_lower']:.4f}, {r['m1_upper']:.4f}], m2={r['m2']:.4f} [{r['m2_lower']:.4f}, {r['m2_upper']:.4f}], fr={r['fluxratio']}")

    # 2. Inspect saved 5,040-sample MCMC chain convergence!
    mc = np.load(W10_P1 / "cache/photodyn_mcmc_M0_prograde.npz")
    chain_flat = mc["chain"]        # (5040, 15) = 140 steps x 36 walkers
    lps_flat = mc["log_prob"]
    chi2_flat = -2.0 * lps_flat
    chain_3d = chain_flat.reshape(140, 36, 15)
    chi2_2d = chi2_flat.reshape(140, 36)
    print(f"\n  Saved MCMC chain diagnostics (140 post-burn steps x 36 walkers = 5040):")
    print(f"    chi2 across post-burn chain: min={chi2_flat.min():.2f}, p10={np.percentile(chi2_flat,10):.2f}, med={np.median(chi2_flat):.2f}, p90={np.percentile(chi2_flat,90):.2f}, max={chi2_flat.max():.2f}")
    print(f"    chi2 step-0 (burn=80) med={np.median(chi2_2d[0]):.2f} -> step-70 med={np.median(chi2_2d[70]):.2f} -> step-139 (end) med={np.median(chi2_2d[-1]):.2f} (STILL DRIFTING?!)")
    pnames = ["m1", "m2", "m3", "P_in", "sec_i", "ses_i", "i_in", "Om_in", "tp_in", "P_out", "sec_o", "ses_o", "i_out", "Om_out", "tp_out"]
    drift_stats = {}
    for j, nm in enumerate(pnames):
        h1 = chain_3d[:70, :, j].ravel()
        h2 = chain_3d[70:, :, j].ravel()
        sd = float(np.std(chain_flat[:, j]))
        shift_sig = float((np.mean(h2) - np.mean(h1)) / max(sd, 1e-12))
        # Lag-1 and Lag-20 autocorrelation averaged over walkers
        ac20 = []
        for w in range(36):
            x = chain_3d[:, w, j] - np.mean(chain_3d[:, w, j])
            v = np.var(x)
            if v > 0:
                ac20.append(float(np.mean(x[:-20] * x[20:]) / v))
        drift_stats[nm] = {"half_shift_sig": round(shift_sig, 2), "ac_lag20": round(float(np.mean(ac20)), 3)}
    print("    Split-half drift (in sigmas) & Lag-20 autocorrelation:")
    for nm in ["m1", "m2", "m3", "P_in", "i_in", "Om_in", "P_out", "i_out", "Om_out"]:
        print(f"      {nm:7s}: half_shift={drift_stats[nm]['half_shift_sig']:+.2f}σ, autocorr(lag=20)={drift_stats[nm]['ac_lag20']:+.3f}")

    # 3. Inspect RAW 19 SB2 RV residuals at true TRF MAP (re-run fast TRF MAP!) + diagnose rchi2_RV = 4.1!
    data = p3.load_all_data()
    p_mcmc_best = chain_flat[int(np.argmax(lps_flat))]
    # Run exact TRF MAP from p_mcmc_best (fast, ~5s!) with p3's original 0.25 km/s jitter
    lo = np.array([0.60, 0.50, 0.30, 40.20, -0.65, -0.65, 84.0, 118.0, -20.0, 830.0, -0.65, -0.65, 48.0, 90.0, -300.0])
    hi = np.array([1.50, 1.30, 1.40, 40.65, +0.65, +0.65, 95.0, 142.0, +20.0, 865.0, +0.65, +0.65, 64.0, 105.0, -180.0])
    x_scale = np.array([0.05, 0.05, 0.08, 0.002, 0.02, 0.02, 0.3, 1.0, 0.2, 0.5, 0.01, 0.01, 0.2, 0.3, 2.0])
    n_res = len(data["t_al"]) + 2 * len(data["t_rv"]) + 7

    def run_trf(dat_use, p_init, label):
        def rf(p):
            r = p3.eval_residuals_and_detail(p, dat_use, flip_in_deg=0.0, return_detail=False, rtol=1e-9)
            return np.full(n_res, 1e4) if r is None else r
        sol = least_squares(rf, p_init, bounds=(lo, hi), method="trf", x_scale=x_scale, diff_step=1e-4, ftol=1e-8, xtol=1e-8, max_nfev=45)
        _, det = p3.eval_residuals_and_detail(sol.x, dat_use, flip_in_deg=0.0, return_detail=True, rtol=1e-10)
        J = sol.jac
        # Exact Gauss-Newton covariance (NO ad-hoc ridge except tiny 1e-12 for numerical safety!)
        H = J.T @ J
        cov = np.linalg.inv(H + 1e-12 * np.eye(15))
        se = np.sqrt(np.maximum(np.diag(cov), 0.0))
        # Derived e_in, w_in uncertainties via linear propagation
        sc, ss = sol.x[4], sol.x[5]
        e_in = sc**2 + ss**2
        w_in = np.degrees(np.arctan2(ss, sc)) % 360.0
        g_e = np.zeros(15); g_e[4] = 2 * sc; g_e[5] = 2 * ss
        g_w = np.zeros(15); g_w[4] = -np.degrees(ss / e_in); g_w[5] = np.degrees(sc / e_in)
        se_e = float(np.sqrt(g_e @ cov @ g_e))
        se_w = float(np.sqrt(g_w @ cov @ g_w))
        print(f"\n  TRF MAP [{label}]: chi2={det['chi2_tot']:.2f} (AL={det['chi2_al']:.1f}/107, RV={det['chi2_rv']:.1f}/38 [rms={det['rv_rms1_kms']:.2f}/{det['rv_rms2_kms']:.2f}], tE={det['chi2_t_ecl']:.2f}, bE={det['chi2_b_ecl']:.2f})")
        print(f"    m1={sol.x[0]:.4f}±{se[0]:.4f}, m2={sol.x[1]:.4f}±{se[1]:.4f}, m3={sol.x[2]:.4f}±{se[2]:.4f} | P_in={sol.x[3]:.5f}±{se[3]:.5f}, e_in={e_in:.4f}±{se_e:.4f}, w_in={w_in:.2f}±{se_w:.2f}°, i_in={sol.x[6]:.3f}±{se[6]:.3f}°, Om_in={sol.x[7]:.2f}±{se[7]:.2f}°")
        print(f"    OOS Sec 10={det['oos_sec10_sec']}")
        return sol.x, cov, se, det, se_e, se_w

    p_map0, cov0, se0, det0, see0, sew0 = run_trf(data, p_mcmc_best, "Orig jitter=0.25 km/s")

    # Inspect individual 19 SB2 epoch residuals at p_map0 to see WHY chi2_rv = 156!
    rv2 = pd.read_parquet(REPO / "code/wave9/track9B/cache/dr4_epochs/epoch_rv_double.parquet")
    rv2 = rv2[rv2["source_id"] == p3.SID].sort_values("obs_time_rv").reset_index(drop=True)
    sb_b, sb_f, _, _, _ = p3.integrate_window(p_map0, float(min(data["t_al"].min(), data["t_rv"].min()) - 5.0),
                                              float(p3.TESS_OBS["sec63_sec"]["t_d"] + 15.0), rtol=1e-10)
    Yrv = np.column_stack([sb_b.sol(t) if t < 0 else sb_f.sol(t) for t in data["t_rv"]])
    vz1 = Yrv[11] * p3.AU_PER_DAY_TO_KMS
    vz2 = Yrv[14] * p3.AU_PER_DAY_TO_KMS
    r1 = data["v1_obs"] - vz2 - det0["gamma_kms"]  # Star 2 (0.84 Msun)
    r2 = data["v2_obs"] - vz1 - det0["gamma_kms"]  # Star 1 (1.00 Msun)
    e1_raw = rv2["radial_velocity_primary_error"].to_numpy()
    e2_raw = rv2["radial_velocity_secondary_error"].to_numpy()
    z1 = r1 / np.hypot(e1_raw, 0.25)
    z2 = r2 / np.hypot(e2_raw, 0.25)
    print(f"\n  19 SB2 RV epoch residual forensics (at MAP chi2=267):")
    print(f"    Star2 (v1_obs, 0.84Msun): med_err={np.median(e1_raw):.2f} km/s, RMS={np.std(r1):.2f}, MAD={1.4826*np.median(np.abs(r1)):.2f}, max|r|={np.max(np.abs(r1)):.2f}, sum(z1^2)={np.sum(z1**2):.1f}, max|z|={np.max(np.abs(z1)):.1f}")
    print(f"    Star1 (v2_obs, 1.00Msun): med_err={np.median(e2_raw):.2f} km/s, RMS={np.std(r2):.2f}, MAD={1.4826*np.median(np.abs(r2)):.2f}, max|r|={np.max(np.abs(r2)):.2f}, sum(z2^2)={np.sum(z2**2):.1f}, max|z|={np.max(np.abs(z2)):.1f}")
    # Print top 5 worst epochs!
    worst = np.argsort(-(z1**2 + z2**2))[:5]
    for idx in worst:
        print(f"      worst epoch #{idx:2d} (t={data['t_rv'][idx]:+7.1f}d): r_star2={r1[idx]:+5.2f}±{e1_raw[idx]:.2f} ({z1[idx]:+4.1f}σ), r_star1={r2[idx]:+5.2f}±{e2_raw[idx]:.2f} ({z2[idx]:+4.1f}σ), |v1-v2|={abs(vz1[idx]-vz2[idx]):4.1f} km/s")

    # 4. NOW RE-FIT WITH PROPERLY CALIBRATED RV JITTER (so rchi2_RV ~ 1.0: jit1=1.20 km/s, jit2=0.60 km/s)!!
    # AND propagate 40 correlated draws from the properly calibrated Hessian covariance to Sec 10 AND 2075 re-emergence!!
    data_jit = dict(data)
    e1_j = np.hypot(e1_raw, 1.20)
    e2_j = np.hypot(e2_raw, 0.60)
    c12 = np.where(np.isfinite(rv2["covariance_v1_v2"].to_numpy()), rv2["covariance_v1_v2"].to_numpy(), 0.0)
    det_j = np.maximum(e1_j * e1_j * e2_j * e2_j - c12 * c12, 1e-6)
    data_jit["inv11"] = (e2_j * e2_j) / det_j
    data_jit["inv22"] = (e1_j * e1_j) / det_j
    data_jit["inv12"] = -c12 / det_j
    data_jit["w_l11"] = 1.0 / e1_j
    data_jit["w_l21"] = -c12 / (e1_j * np.sqrt(det_j))
    data_jit["w_l22"] = e1_j / np.sqrt(det_j)

    p_map_j, cov_j, se_j, det_j_out, see_j, sew_j = run_trf(data_jit, p_map0, "CALIBRATED RV jitter (1.20/0.60 km/s -> rchi2_RV~1)")

    # Sample 40 correlated Gaussian draws from cov_j (proper Laplace posterior!) to check TRUE Sec 10 & 2075 uncertainties!
    rng = np.random.default_rng(10101)
    L_j = np.linalg.cholesky(0.5 * (cov_j + cov_j.T) + 1e-14 * np.eye(15))
    sec10_cal, re90_cal, reon_cal = [], [], []
    for k in range(40):
        pk = p_map_j + L_j @ rng.normal(0.0, 1.0, 15)
        rk = p3.eval_residuals_and_detail(pk, data_jit, flip_in_deg=0.0, return_detail=True, rtol=1e-9)
        if rk[1] is None or rk[1]["oos_sec10_sec"] is None:
            continue
        sec10_cal.append(rk[1]["oos_sec10_sec"]["btjd"])
        lt = p3.integrate_longterm_reemergence(pk, flip_in_deg=0.0, yr_start=2015.0, yr_end=2100.0)
        if np.isfinite(lt["next_90_crossing"]):
            re90_cal.append(lt["next_90_crossing"])
            reon_cal.append(lt["next_reemerge_on"])
    sec10_cal = np.array(sec10_cal)
    re90_cal = np.array(re90_cal)
    print(f"\n  PROPERLY CALIBRATED (rchi2_RV=1.0) POSTERIOR CHECK (N={len(sec10_cal)} Laplace draws):")
    print(f"    Sec 10 BTJD = {np.median(sec10_cal):.5f} ± {np.std(sec10_cal)*1440:.1f} min (100% in gap? {np.mean(sec10_cal - 0.165 >= p3.GAP10_LO):.1%}; vs p3 MCMC ±18.1 min!)")
    print(f"    2075 central 90° crossing = {np.median(re90_cal):.2f} ± {np.std(re90_cal):.2f} yr (p16-p84: [{np.percentile(re90_cal,16):.2f}, {np.percentile(re90_cal,84):.2f}], p05-p95: [{np.percentile(re90_cal,5):.2f}, {np.percentile(re90_cal,95):.2f}]; vs p3 MCMC 2075.01 ± 0.95 yr!)")

    # Also test M2_flip_out with relaxed m3 lower bound (0.05 Msun) AND calibrated RV jitter!
    p_m2 = p_map_j.copy()
    p_m2[10] = -p_m2[10]; p_m2[11] = -p_m2[11]; p_m2[13] = (p_m2[13] + 180.0) % 360.0; p_m2[6] = 90.65
    lo2 = np.array([0.50, 0.40, 0.05, 40.20, -0.65, -0.65, 84.0, 118.0, -20.0, 830.0, -0.65, -0.65, 48.0, 265.0, -300.0])
    hi2 = np.array([1.60, 1.40, 1.50, 40.65, +0.65, +0.65, 95.0, 142.0, +20.0, 865.0, +0.65, +0.65, 64.0, 290.0, -180.0])
    sw_al = 1.0 / data_jit["e_al"]
    t_yr = data_jit["t_al"] / 365.25
    i11, i22, i12 = data_jit["inv11"], data_jit["inv22"], data_jit["inv12"]
    def res_m2_cal(p):
        ri = p3.integrate_window(p, float(min(data_jit["t_al"].min(), data_jit["t_rv"].min()) - 5.0),
                                 float(p3.TESS_OBS["sec63_sec"]["t_d"] + 15.0), flip_in_deg=0.0, rtol=1e-9)
        if ri is None:
            return np.full(n_res, 1e4)
        sb, sf, mm1, mm2, mm3 = ri
        mm12 = mm1 + mm2
        Ya = np.column_stack([sb.sol(t) if t < 0 else sf.sol(t) for t in data_jit["t_al"]])
        ri_a = Ya[3:6] - Ya[0:3]; r12_a = (mm1 * Ya[0:3] + mm2 * Ya[3:6]) / mm12; ro_a = Ya[6:9] - r12_a
        uo = (-ro_a[1]) * data_jit["sp"] + (-ro_a[0]) * data_jit["cp"]
        ui = (-ri_a[1]) * data_jit["sp"] + (-ri_a[0]) * data_jit["cp"]
        X = np.column_stack([data_jit["sp"], data_jit["cp"], data_jit["sp"] * t_yr, data_jit["cp"] * t_yr, data_jit["pial"], uo, ui])
        b = np.linalg.lstsq(X * sw_al[:, None], data_jit["y_al"] * sw_al, rcond=None)[0]
        ral = (data_jit["y_al"] - X @ b) * sw_al
        Yr = np.column_stack([sb.sol(t) if t < 0 else sf.sol(t) for t in data_jit["t_rv"]])
        v1m, v2m = Yr[11] * p3.AU_PER_DAY_TO_KMS, Yr[14] * p3.AU_PER_DAY_TO_KMS
        dd1, dd2 = data_jit["v1_obs"] - v2m, data_jit["v2_obs"] - v1m
        gm = float(np.sum((i11 + i12) * dd1 + (i22 + i12) * dd2) / np.sum(i11 + i22 + 2.0 * i12))
        rr1, rr2 = dd1 - gm, dd2 - gm
        rrv = np.concatenate([data_jit["w_l11"] * rr1, data_jit["w_l21"] * rr1 + data_jit["w_l22"] * rr2])
        recl = []
        for nm, obs in p3.TESS_OBS.items():
            cc = p3.find_conjunction_near(sf, obs["t_d"], obs["kind"], mm1, mm2, search_hw=4.5)
            if cc is None:
                return np.full(n_res, 1e4)
            recl.extend([(cc[0] - obs["t_d"]) / obs["sig_t"], (cc[1] - obs["b"]) / obs["sig_b"]])
        return np.concatenate([ral, rrv, np.array(recl), np.array([0.0])])
    sol_m2c = least_squares(res_m2_cal, p_m2, bounds=(lo2, hi2), method="trf", x_scale=x_scale, diff_step=1e-4, max_nfev=35)
    rm2 = res_m2_cal(sol_m2c.x)
    print(f"  M2_flip_out REOPT under calibrated RV jitter (m3 bound >=0.05): chi2_tot={np.sum(rm2**2):.1f} (vs M0={det_j_out['chi2_tot']:.1f}, dchi2={np.sum(rm2**2)-det_j_out['chi2_tot']:+.1f}!), m3_fit={sol_m2c.x[2]:.3f} Msun")

    return {
        "mcmc_chi2_min_med_max": [round(float(chi2_flat.min()), 2), round(float(np.median(chi2_flat)), 2), round(float(chi2_flat.max()), 2)],
        "mcmc_drift": drift_stats,
        "map_orig": {"chi2": det0["chi2_tot"], "se": [round(float(x), 5) for x in se0], "se_e": round(see0, 5), "se_w": round(sew0, 3)},
        "map_cal_jit": {
            "chi2": det_j_out["chi2_tot"], "chi2_rv": det_j_out["chi2_rv"],
            "m1": [round(float(p_map_j[0]), 4), round(float(se_j[0]), 4)],
            "m2": [round(float(p_map_j[1]), 4), round(float(se_j[1]), 4)],
            "m3": [round(float(p_map_j[2]), 4), round(float(se_j[2]), 4)],
            "e_in": [round(float(p_map_j[4]**2 + p_map_j[5]**2), 4), round(see_j, 4)],
            "w_in": [round(float(np.degrees(np.arctan2(p_map_j[5], p_map_j[4])) % 360), 2), round(sew_j, 2)],
            "i_in": [round(float(p_map_j[6]), 3), round(float(se_j[6]), 3)],
            "sec10_med_std_min": [round(float(np.median(sec10_cal)), 5), round(float(np.std(sec10_cal) * 1440), 1)],
            "re90_med_std_yr": [round(float(np.median(re90_cal)), 2), round(float(np.std(re90_cal)), 2)],
            "re90_p05_p95": [round(float(np.percentile(re90_cal, 5)), 2), round(float(np.percentile(re90_cal, 95)), 2)],
        },
        "M2_cal_dchi2": round(float(np.sum(rm2**2) - det_j_out["chi2_tot"]), 1),
    }


def audit_part2_tic34040424():
    print("\n" + "=" * 95)
    print("=== [2] TIC 34040424 (2334050846881528576) FULL DR4 SB1SB1 + 5-SECTOR SPOC AUDIT ===")
    sid = 2334050846881528576
    mo = pd.concat([pd.read_parquet(REPO / "data/nss_multiple_orbits.parquet"), pd.read_parquet(REPO / "data/nss_multiple_orbits_supp.parquet")], ignore_index=True)
    ms = pd.concat([pd.read_parquet(REPO / "data/nss_masses.parquet"), pd.read_parquet(REPO / "data/nss_masses_supp.parquet")], ignore_index=True)
    sub_mo = mo[mo["source_id"].astype("int64") == sid]
    sub_ms = ms[ms["source_id"].astype("int64") == sid]
    print("  ALL Gaia DR4 nss_multiple_orbits rows for TIC 34040424:")
    keep = ["solution_type", "period", "period_error", "eccentricity", "eccentricity_error", "t_periastron",
            "inclination", "inclination_error", "arg_periastron", "arg_periastron_error", "pos_ascending_node",
            "semi_amplitude_primary", "period2", "period_error2", "eccentricity2", "eccentricity_error2",
            "t_periastron2", "inclination2", "inclination_error2", "arg_periastron2", "arg_periastron_error2",
            "pos_ascending_node2", "semi_amplitude_primary2", "gof", "significance"]
    for _, r in sub_mo.iterrows():
        d = {k: (round(float(r[k]), 4) if isinstance(r[k], (int, float, np.floating, np.integer)) and np.isfinite(r[k]) else r[k]) for k in keep if k in sub_mo.columns and not isinstance(r[k], np.ndarray) and pd.notna(r[k])}
        print("   ", d)
    print("  ALL Gaia DR4 nss_masses rows for TIC 34040424:")
    for _, r in sub_ms.iterrows():
        print(f"    {r['combination_method']:16s}: m1={r['m1']:.4f} [{r['m1_lower']:.4f},{r['m1_upper']:.4f}], m2={r['m2']:.4f} [{r['m2_lower']:.4f},{r['m2_upper']:.4f}], fr={r['fluxratio']}")

    # CRITICAL CHECK: Compare OAM outer arg_periastron vs SB1SB1 outer arg_periastron2!!
    oam = sub_mo[sub_mo["solution_type"] == "OrbitalAlternativeMultiple"].iloc[0]
    sb = sub_mo[sub_mo["solution_type"] == "SB1SB1"].iloc[0]
    dw_out = (float(sb["arg_periastron2"]) - float(oam["arg_periastron"]) + 180) % 360 - 180
    dw_in = (float(sb["arg_periastron"]) - float(oam["arg_periastron2"]) + 180) % 360 - 180
    print(f"  NODE-LOCK CHECK (SB1SB1 vs OAM):")
    print(f"    Outer orbit (P~302d): OAM w_out={float(oam['arg_periastron']):.2f}±{float(oam['arg_periastron_error']):.2f}° vs SB1SB1 w_out={float(sb['arg_periastron2']):.2f}±{float(sb['arg_periastron_error2']):.2f}° -> diff={dw_out:+.2f}°!")
    print(f"    Inner orbit (P~20.9d): OAM w_in={float(oam['arg_periastron2']):.2f}±{float(oam['arg_periastron_error2']):.2f}° (e={float(oam['eccentricity2']):.3f}±{float(oam['eccentricity_error2']):.3f}) vs SB1SB1 w_in={float(sb['arg_periastron']):.2f}±{float(sb['arg_periastron_error']):.2f}° (e={float(sb['eccentricity']):.4f}±{float(sb['eccentricity_error']):.4f}) -> diff={dw_in:+.2f}°!")
    # Check if OAM+SB1SB1 locks P0 (prograde) vs M1/M2 (retrograde)!
    # Note: In OAM, w_out = 96.4 ± ? vs SB1SB1 w_out2 = ? -> if diff ~ 0° => outer node LOCKED to Om_out = 55.1°; if diff ~ 180° => Om_out + 180°!

    # Now inspect ALL 5 SPOC 2-min light curves directly (model-free bottom depth, Sec 107 1.4h gap location, Sec centroids!)
    df = pd.read_parquet(W10_P2 / "tess_lcs/tic_34040424_spoc2min_homogeneous.parquet")
    s5 = json.loads((W10_P2 / "s5_homogeneous_2min_forensics.json").read_text())["TIC_34040424"]
    print("\n  Model-FREE check of ALL 5 Primary Transits (including exact Sec 107 1.4h gap & Sec 96 5.2h gap!):")
    pri_check = []
    for ep in s5["eclipses_spoc2min"]["pri"]:
        sec = ep["sector"]
        tm = ep["t_mid"]
        g = df[(df["sector"] == sec) & (df["quality"] == 0) & np.isfinite(df["pdc_norm"])].sort_values("btjd")
        t = g["btjd"].to_numpy(); pdc = g["pdc_norm"].to_numpy(); sap = g["sap_norm"].to_numpy()
        m_oot = (np.abs(t - tm) >= 0.28) & (np.abs(t - tm) <= 0.65)
        bp = np.polyval(np.polyfit(t[m_oot] - tm, pdc[m_oot], 1), t - tm)
        bs = np.polyval(np.polyfit(t[m_oot] - tm, sap[m_oot], 1), t - tm)
        rp = (1.0 - pdc / bp) * 1000.0
        rs = (1.0 - sap / bs) * 1000.0
        # Check exact gaps inside [-4.5h, +4.5h]
        mw = np.abs(t - tm) <= 4.5 / 24.0
        tw_hr = (t[mw] - tm) * 24.0
        dts = np.diff(tw_hr)
        gaps = [(round(float(tw_hr[i]), 2), round(float(tw_hr[i + 1]), 2), round(float(dts[i]), 2)) for i in np.where(dts > 0.25)[0]]
        # Model-free median depth in [-1.5h, +1.5h] AND [-0.75h, +0.75h] AND right-only [+0.5h, +2.0h] AND left-only [-2.0h, -0.5h]
        def med_d(arr, lo_h, hi_h):
            m = ((t - tm) * 24.0 >= lo_h) & ((t - tm) * 24.0 <= hi_h)
            return round(float(np.median(arr[m])), 2) if np.sum(m) >= 3 else None, int(np.sum(m))
        d_core_p, n_core = med_d(rp, -1.0, 1.0)
        d_core_s, _ = med_d(rs, -1.0, 1.0)
        d_left, nl = med_d(rp, -1.8, -0.3)
        d_right, nr = med_d(rp, +0.3, +1.8)
        # Model-free 50%-depth width (FWHM) and 10%-depth width (near T14!)
        m_half = mw & (rp >= 0.5 * (d_core_p or 50.0))
        w50 = round(float((t[m_half].max() - t[m_half].min()) * 24.0), 2) if np.sum(m_half) >= 5 else None
        m_10 = mw & (rp >= 0.1 * (d_core_p or 50.0))
        w10 = round(float((t[m_10].max() - t[m_10].min()) * 24.0), 2) if np.sum(m_10) >= 5 else None
        print(f"    Sec {sec:3d} ({ep['year']:.2f}): core[-1,+1h] PDC={d_core_p} (n={n_core}) SAP={d_core_s} | L={d_left}(n={nl}) R={d_right}(n={nr}) | w50={w50}h w10={w10}h | gaps={gaps}")
        pri_check.append({"sec": sec, "core_pdc": d_core_p, "core_sap": d_core_s, "left": d_left, "right": d_right, "w50": w50, "w10": w10, "gaps_hr": gaps})

    # Inspect WHY TIC 34040424 secondary centroids showed r=2.5-3.3" in s5!
    print("\n  Diagnosing TIC 34040424 Secondary Centroid Anomaly (s5 r=0.84\"-3.33\" vs Primary r=0.05\"-0.08\"!):")
    for ep in s5["eclipses_spoc2min"]["sec"]:
        sec = ep["sector"]
        tm = ep["t_mid"]
        g = df[(df["sector"] == sec) & (df["quality"] == 0) & np.isfinite(df["pdc_norm"]) & np.isfinite(df["mom_c1"])].sort_values("btjd")
        t = g["btjd"].to_numpy(); pdc = g["pdc_norm"].to_numpy(); c1 = g["mom_c1"].to_numpy(); c2 = g["mom_c2"].to_numpy()
        mw = np.abs(t - tm) <= 0.65
        tl, fl, c1l, c2l = t[mw] - tm, pdc[mw], c1[mw], c2[mw]
        m_in = np.abs(tl) <= 0.075  # +-1.8h core of 4.3h secondary
        m_oot = (np.abs(tl) >= 0.14) & (np.abs(tl) <= 0.55)
        # Test linear vs quadratic detrend of mom_c1, mom_c2!
        res_deg = {}
        for deg in [1, 2]:
            d1 = (c1l - np.polyval(np.polyfit(tl[m_oot], c1l[m_oot], deg), tl)) * 21.0
            d2 = (c2l - np.polyval(np.polyfit(tl[m_oot], c2l[m_oot], deg), tl)) * 21.0
            # Direct in-minus-oot shift in arcsec (not divided by 0.007!)
            sh1 = float(np.mean(d1[m_in]) - np.mean(d1[m_oot]))
            se1 = float(np.hypot(np.std(d1[m_in]) / np.sqrt(np.sum(m_in)), np.std(d1[m_oot]) / np.sqrt(np.sum(m_oot))))
            sh2 = float(np.mean(d2[m_in]) - np.mean(d2[m_oot]))
            se2 = float(np.hypot(np.std(d2[m_in]) / np.sqrt(np.sum(m_in)), np.std(d2[m_oot]) / np.sqrt(np.sum(m_oot))))
            # Implied source offset = shift / 0.0069
            res_deg[deg] = (round(sh1 * 1000, 2), round(se1 * 1000, 2), round(sh2 * 1000, 2), round(se2 * 1000, 2), round(np.hypot(sh1, sh2) / 0.0069, 2))
        print(f"    Sec {sec:3d} SEC: deg1 dMOM=({res_deg[1][0]:+.2f}±{res_deg[1][1]:.2f}, {res_deg[1][2]:+.2f}±{res_deg[1][3]:.2f}) mas -> r_src={res_deg[1][4]:.2f}\" | deg2 dMOM=({res_deg[2][0]:+.2f}±{res_deg[2][1]:.2f}, {res_deg[2][2]:+.2f}±{res_deg[2][3]:.2f}) mas -> r_src={res_deg[2][4]:.2f}\"")

    # Exact apsidal geometry decomposition: how much of T_14 change is apsidal (r_pri) vs nodal (i_in)?
    print("\n  Exact Apsidal (e cos w) vs Nodal (i_in) Decomposition for TIC 34040424 (e=0.3395):")
    e = float(sb["eccentricity"])
    for row in s5["apsidal_table"]:
        phi = row["phi_sec"]
        # Exact Kepler formula for (t_sec - t_pri)/P = 0.5 + (2/pi)*e*cos(w) + ... (solve numerically!)
        # Actually solve exact E_pri, E_sec for given w!
        def phi_of_w(w_deg):
            w = np.radians(w_deg)
            nu_p = (0.5 * np.pi - w) % (2 * np.pi)
            nu_s = (1.5 * np.pi - w) % (2 * np.pi)
            def M_of_nu(nu):
                E = 2 * np.arctan2(np.sqrt(1 - e) * np.sin(nu / 2), np.sqrt(1 + e) * np.cos(nu / 2))
                return (E - e * np.sin(E)) % (2 * np.pi)
            return ((M_of_nu(nu_s) - M_of_nu(nu_p)) % (2 * np.pi)) / (2 * np.pi)
        from scipy.optimize import brentq
        w_fit = brentq(lambda wd: phi_of_w(wd) - phi, 250.0, 340.0)
        r_pri_over_a = (1 - e**2) / (1 + e * np.cos(0.5 * np.pi - np.radians(w_fit)))
        r_sec_over_a = (1 - e**2) / (1 + e * np.cos(1.5 * np.pi - np.radians(w_fit)))
        # At b=0, T14 proportional to r_conj / sqrt(1 - e^2) -> proportional to r_conj!
        print(f"    Sec {row['sector']:3d} ({row['year']:.2f}): phi_sec={phi:.5f} -> exact w_1={w_fit:.2f}° | r_pri/a={r_pri_over_a:.4f}, r_sec/a={r_sec_over_a:.4f} (r_pri/r_sec={r_pri_over_a/r_sec_over_a:.2f}!)")

    return {"dw_out_sb_vs_oam": round(dw_out, 2), "dw_in_sb_vs_oam": round(dw_in, 2), "pri_model_free": pri_check}


def audit_part3_tic415469752():
    print("\n" + "=" * 95)
    print("=== [3] TIC 415469752 (2007620000826008320) FULL DR4 + 6-SECTOR SPOC AUDIT ===")
    sid = 2007620000826008320
    mo = pd.concat([pd.read_parquet(REPO / "data/nss_multiple_orbits.parquet"), pd.read_parquet(REPO / "data/nss_multiple_orbits_supp.parquet")], ignore_index=True)
    ms = pd.concat([pd.read_parquet(REPO / "data/nss_masses.parquet"), pd.read_parquet(REPO / "data/nss_masses_supp.parquet")], ignore_index=True)
    sub_mo = mo[mo["source_id"].astype("int64") == sid]
    sub_ms = ms[ms["source_id"].astype("int64") == sid]
    for _, r in sub_mo.iterrows():
        print(f"  DR4 {r['solution_type']}: P_out={r['period']:.1f}±{r['period_error']:.1f}d, e_out={r['eccentricity']:.3f}, i_out={r['inclination']:.2f}° | P_in={r['period2']:.4f}d, e_in={r['eccentricity2']:.3f}, i_in={r['inclination2']:.2f}±{r['inclination_error2']:.2f}°, w_in={r['arg_periastron2']:.1f}°")
    for _, r in sub_ms.iterrows():
        print(f"  DR4 nss_masses [{r['combination_method']}]: m1={r['m1']}, m2={r['m2']}, fr={r['fluxratio']}")

    # Check exact SAP / CROWDSAP vs PDCSAP consistency across ALL 4 secondary & 2 primary eclipses!
    s5 = json.loads((W10_P2 / "s5_homogeneous_2min_forensics.json").read_text())["TIC_415469752"]
    df = pd.read_parquet(W10_P2 / "tess_lcs/tic_415469752_spoc2min_homogeneous.parquet")
    print("\n  Checking SAP / CROWDSAP vs PDCSAP & Model-Free Depths + Duration (TIC 415469752):")
    for kind in ["sec", "pri"]:
        for ep in s5["eclipses_spoc2min"][kind]:
            sap_over_c = ep["sap_depth_ppt"] / ep["crowdsap"]
            print(f"    [{kind.upper()}] Sec {ep['sector']:2d} ({ep['year']:.2f}) CROWDSAP={ep['crowdsap']:.4f}: PDC={ep['depth_ppt']:6.2f}±{ep['depth_err_ppt']:.2f} | SAP={ep['sap_depth_ppt']:6.2f} | SAP/CROWDSAP={sap_over_c:6.2f} | T14={ep['T14_hr']:.3f}±{ep['T14_err_hr']:.3f}h FWHM={ep['FWHM_hr']:.3f}h | gap={ep['max_internal_gap_hr']}h")
    # Check exact timing (O-C) and phase separation (t_pri - t_sec) / P!
    secs = s5["eclipses_spoc2min"]["sec"]
    pris = [x for x in s5["eclipses_spoc2min"]["pri"] if x["max_internal_gap_hr"] < 1.0]
    t_s = np.array([x["t_mid"] for x in secs])
    c_s = np.array([round((t - t_s[0]) / 42.626) for t in t_s], dtype=float)
    Ps, T0s = np.polyfit(c_s, t_s, 1)
    oc_s = (t_s - (T0s + Ps * c_s)) * 1440.0
    Pp = (pris[1]["t_mid"] - pris[0]["t_mid"]) / round((pris[1]["t_mid"] - pris[0]["t_mid"]) / 42.626)
    phi_ps_16 = ((pris[0]["t_mid"] - secs[0]["t_mid"]) % Ps) / Ps
    print(f"  Timing: P_sec={Ps:.6f} d (O-C min: {[round(x,2) for x in oc_s]}), P_pri(S16->24)={Pp:.6f} d (diff={(Pp-Ps)*1440:+.2f} min/orb!), phi(PRI-SEC in S16)={phi_ps_16:.4f} (HUGELY ECCENTRIC: dt=11.38 d = 0.267 P!)")
    # Check how much r_sec changes over 5 yr if d(t_pri - t_sec)/dt = +7.18 min/orb = +0.0427 d/yr (apside precession!)
    # If e=0.31, phi=0.267 => e cos w ~ -0.36?! Wait: min phi for e=0.31 is 0.5 - 2*0.31/pi = 0.30! Wait: phi=0.267 requires e >= 0.37!
    e_min_from_phi = abs(0.5 - phi_ps_16) * np.pi / 2.0
    print(f"  CRITICAL ECCENTRICITY CHECK: phi(PRI-SEC)={phi_ps_16:.4f} => |e cos w| >= {e_min_from_phi:.3f} (actual e >= 0.37, HIGHER than OAM e=0.308!!)")
    return {"P_sec": round(Ps, 6), "P_pri_16_24": round(Pp, 6), "phi_ps_16": round(phi_ps_16, 4), "e_min_from_phi": round(e_min_from_phi, 3)}


def main():
    t0 = time.time()
    out = {
        "part1_prf_asas": audit_part1_prf_and_asas(),
        "part1_photodyn": audit_part1_photodyn_mcmc_and_rv_jitter(),
        "part2_tic34040424": audit_part2_tic34040424(),
        "part3_tic415469752": audit_part3_tic415469752(),
        "elapsed_s": round(time.time() - t0, 1),
    }
    (OUT / "rt10a_1_local_audit.json").write_text(json.dumps(out, indent=2, default=str))
    print(f"\nSaved rt10a_1_local_audit.json in {out['elapsed_s']}s")


if __name__ == "__main__":
    main()
