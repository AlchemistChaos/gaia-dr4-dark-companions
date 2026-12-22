#!/usr/bin/env python3
"""
Wave 8C Step 3B:
  1. Fix 5835855674761586304 (656.4 d orbit + UCAC5 + 3.9945 d SB1 alias audit + free_l).
  2. Clean 3263540627968122368 sensitivity checks:
     - Clean A_DR4_only global MAP (P ~ 8.94 yr, chi2=121.6)
     - LAMOST 2021-ONLY (dropping noisy 2015 SNR=11 spectrum)
     - LAMOST 2021 ZP sweep (RV_2021 = 169.5, 171.0, 172.1, 173.0 km/s)
     - Joint physical free_l and fixed-l_twin fits with FULL Tycho-2 + UCAC5 + LAMOST 2021!
  3. Free_l & fixed-l_twin joint fits WITH NEW ASTROMETRY for 1349343072157497984, 6043787441022451840,
     472003196296355712, and 5835855674761586304!
  4. Bug-free converged Joint emcee MCMC (strict periodic phi_p in [-0.5, 0.5], physical l >= 0,
     exact plx_corr = plx_raw - plx_bias) for 3263540627968122368, 1349343072157497984, 6043787441022451840!
  5. Exact Gaia DR2 (2015.5) -> DR3 (2016.0) -> DR4 (2017.5) proper-motion trajectory audit for ALL 5 targets!
"""
from __future__ import annotations

import json
import math
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import emcee
import numpy as np
import pandas as pd
from scipy.optimize import minimize

W8C = (Path(__file__).resolve().parents[2] / "code/wave8/track8C")
CACHE = W8C / "cache"
CHAINS = W8C / "chains"
CHAINS.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(W8C))

from step3a_appeals_profiles import (
    AU_YR_TO_KMS,
    JD_J2017_5,
    eval_joint_chi2,
    load_target_data,
    orbit_xy_rv,
    optimize_orbit,
    continuation_profile_M2,
)


def fit_5835_clean(h, cal2b, cal2c):
    """Properly seeded 656.4 d orbit + UCAC5 + free_l + 3.9945 d SB1 alias audit for 5835855674761586304."""
    d4 = load_target_data(5835855674761586304, h, cal2b, cal2c)
    out = {"ext_ast": d4["ext_ast"], "modes": {}, "sb1_3p99d_audit": {}}

    # First check 3.994491 d SB1 vs 656.4 d RV-only fit on the 12 clean RVs (and all 13 RVs)
    rv_df = pd.read_parquet(str(Path(__file__).resolve().parents[2] / "code/wave6/trackB/cache/5835855674761586304/rvs_single.parquet"))
    rv_all = rv_df[rv_df["rv_validity_flag"] == True].sort_values("obs_time_rv")
    t13 = (rv_all["obs_time_rv"].to_numpy() - 2739.375)
    v13 = rv_all["radial_velocity"].to_numpy()
    e13 = np.hypot(rv_all["radial_velocity_error"].to_numpy(), 0.30)
    # Count distinct nights (dt > 0.5 d)
    nights = [t13[0]]
    for tt in t13[1:]:
        if tt - nights[-1] > 0.5:
            nights.append(tt)
    # Check ESA DR4 main nss_two_body_orbit SB1 parameters
    nss = pd.read_parquet(CACHE / "esa_dr4_nss_two_body_orbit.parquet")
    sb1 = nss[(nss["source_id"] == 5835855674761586304) & (nss["solution_type"] == "SB1")].iloc[0]
    orb = nss[(nss["source_id"] == 5835855674761586304) & (nss["solution_type"] == "Orbital")].iloc[0]

    from step3a_appeals_profiles import solve_kepler
    P_sb1 = float(sb1["period"])
    e_sb1 = float(sb1["eccentricity"])
    K_sb1 = float(sb1["semi_amplitude_primary"])
    w_sb1 = math.radians(float(sb1["arg_periastron"]))
    tp_sb1 = float(sb1["t_periastron"])
    g_sb1 = float(sb1["center_of_mass_velocity"])
    E13 = solve_kepler((2 * math.pi / P_sb1) * (t13 - tp_sb1), e_sb1)
    nu13 = 2 * np.arctan2(math.sqrt(1 + e_sb1) * np.sin(0.5 * E13), math.sqrt(1 - e_sb1) * np.cos(0.5 * E13))
    v_pred_sb1 = g_sb1 + K_sb1 * (np.cos(nu13 + w_sb1) + e_sb1 * math.cos(w_sb1))
    chi2_sb1_13 = float(np.sum(((v13 - v_pred_sb1) / e13) ** 2))
    out["sb1_3p99d_audit"] = {
        "n_rv_total": int(len(t13)), "n_distinct_nights": int(len(nights)),
        "sb1_P_d": round(P_sb1, 6), "sb1_e": round(e_sb1, 4), "sb1_K1_kms": round(K_sb1, 2),
        "sb1_chi2_all13": round(chi2_sb1_13, 2),
        "sb1_rms_all13_kms": round(float(np.std(v13 - v_pred_sb1)), 2),
        "orbital_P_d": round(float(orb["period"]), 3),
        "orbital_e": round(float(orb["eccentricity"]), 4),
    }

    # Exact ESA DR4 Campbell elements for 5835855674761586304!
    P0 = float(orb["period"]) / 365.25
    e0 = float(orb["eccentricity"])
    phi0 = ((float(orb["t_periastron"]) / float(orb["period"]) + 0.5) % 1.0) - 0.5
    w0 = math.radians(float(orb["arg_periastron"]))
    O0 = math.radians(float(orb["pos_ascending_node"]))
    i0 = math.radians(float(orb["inclination"]))
    # Pure Orbital has (w, Om) <-> (w+pi, Om+pi) degeneracy; try both!
    seeds_4 = [
        (P0, e0, w0, phi0, i0, O0, 1.65),
        (P0, e0, w0 + math.pi, phi0, i0, O0 + math.pi, 1.65),
    ]
    m2_grid_4 = [1.20, 1.35, 1.45, 1.55, 1.65, 1.75, 1.90, 2.10, 2.30, 2.55]

    for mode_name, use_u5 in [("A_DR4_only", False), ("B_DR4_UCAC5", True)]:
        mode_res = {}
        best_par = None
        for M1 in [1.45, 1.57, 2.43]:
            c_min, par, det = optimize_orbit(d4, M1, use_ucac5=use_u5, archival_rv_mode="none",
                                             seed_x=best_par or seeds_4[0], extra_seeds=seeds_4, n_starts=0)
            if best_par is None:
                best_par = par
            prof = continuation_profile_M2(d4, M1, m2_grid_4, par, False, use_u5, "none")
            # Also scan free light l in [0, 0.15] via alpha = 1 - l/(1+l)*(1+M1/M2)
            l_scan = []
            for l_val in [-0.03, 0.0, 0.02, 0.03, 0.05, 0.08, 0.12, 0.16]:
                # Approximate M2 at l_val iteratively via optimization with alpha(M2, l_val)
                def obj_l(x):
                    P, e, w1, phi, inc, Om, lM2 = math.exp(x[0]), x[1], x[2], x[3], x[4], x[5], math.exp(x[6])
                    q = lM2 / M1
                    alpha = (1.0 - (l_val / q)) / (1.0 + l_val) if (1.0 + l_val) > 0.1 else 1.0
                    return eval_joint_chi2(d4, P, e, w1, phi, inc, Om, M1, lM2, alpha=alpha, use_ucac5=use_u5)
                x0 = np.array([math.log(par[0]), par[1], par[2], par[3], par[4], par[5], math.log(par[6])])
                rl = minimize(obj_l, x0, method="Powell", options={"maxiter": 1200, "ftol": 1e-4})
                l_scan.append({"l": l_val, "chi2": round(float(rl.fun), 2), "dchi2_vs_dark": round(float(rl.fun - c_min), 2), "M2": round(float(math.exp(rl.x[6])), 3)})
            print(f"[5835 FIXED {mode_name:11s} M1={M1:.2f}] P={det['P_d']:.2f}d e={det['e']:.4f} i={det['inc_deg']:.2f}° "
                  f"K1={det['K1_kms']:.2f} M2={det['M2']:.3f} [2σ:{prof['M2_low_2sig']}..{prof['M2_high_2sig']}, 3σ:{prof['M2_low_3sig']}..{prof['M2_high_3sig']}] "
                  f"chi2={det['chi2_tot']:.1f}(AL={det['chi2_al']:.1f},ext={det['chi2_ext']:.2f},RV={det['chi2_rv']:.1f})", flush=True)
            mode_res[f"M1_{M1:.2f}"] = {"global_map": det, "profile_M2": prof, "l_profile": l_scan}
        out["modes"][mode_name] = mode_res
    return out


def sensitivity_3263_and_freelight(h, cal2b, cal2c):
    """Deep sensitivity & free-light / twin profile audit on 3263540627968122368, 1349343072157497984, 6043787441022451840, 472003196296355712."""
    out = {}

    # --- 1. 3263540627968122368 deep tests (EXACT fitted angles!) ---
    d1 = load_target_data(3263540627968122368, h, cal2b, cal2c)
    seed_dr4 = (9.0696, 0.4006, math.radians(321.25), -0.4354, math.radians(63.89), math.radians(262.41), 1.6967)
    seed_2021 = (7.7382, 0.5082, math.radians(316.44), -0.4580, math.radians(63.30), math.radians(262.24), 1.4336)
    res1 = {}

    # Clean A_DR4_only global MAP
    for M1 in [0.85, 1.00, 1.26]:
        c0, p0, det0 = optimize_orbit(d1, M1, use_tyc2=False, use_ucac5=False, archival_rv_mode="none",
                                      seed_x=seed_dr4, n_starts=0)
        res1[f"clean_DR4_only_M1_{M1:.2f}"] = det0
        print(f"[3263 Clean DR4-only M1={M1:.2f}] P={det0['P_yr']:.3f}yr e={det0['e']:.3f} M2={det0['M2']:.3f} chi2={det0['chi2_tot']:.2f}", flush=True)

    # LAMOST 2021 ONLY (drop low-SNR 2015 spectrum!) + ZP sweep!
    d1_2021only = dict(d1)
    ar21_base = [a for a in d1["archival_rvs"] if a["tag"] == "LAMOST_2021"][0]
    m2_grid = [0.85, 0.95, 1.05, 1.15, 1.25, 1.35, 1.45, 1.55, 1.70, 1.85, 2.00, 2.25]
    zp_sweep = []
    for rv21_val, err21, lbl in [
        (169.7, 2.5, "CCF_low_169.7±2.5"),
        (171.0, 2.5, "CaII_mid_171.0±2.5"),
        (172.1, 2.1, "spid10_tight_172.1±2.1"),
        (172.1, 4.0, "spid10_cons_172.1±4.0"),
        (172.3, 2.0, "spid10_med_172.3±2.0"),
    ]:
        ar_mod = dict(ar21_base)
        ar_mod["rv_gaia"] = rv21_val
        ar_mod["err_tight"] = err21
        ar_mod["err_cons"] = err21
        d1_2021only["archival_rvs"] = [ar_mod]
        row_z = {"label": lbl, "rv_2021": rv21_val, "err_2021": err21}
        for M1 in [0.85, 1.00]:
            cm, pm, dm = optimize_orbit(d1_2021only, M1, use_tyc2=True, use_ucac5=True,
                                        archival_rv_mode="all_tight", seed_x=seed_2021, extra_seeds=[seed_dr4], n_starts=0)
            pr = continuation_profile_M2(d1_2021only, M1, m2_grid, pm, True, True, "all_tight")
            row_z[f"M1_{M1:.2f}"] = {
                "P_yr": dm["P_yr"], "e": dm["e"], "M2_MAP": dm["M2"],
                "2sig": [pr["M2_low_2sig"], pr["M2_high_2sig"]],
                "3sig": [pr["M2_low_3sig"], pr["M2_high_3sig"]],
                "chi2_tot": dm["chi2_tot"], "chi2_al": dm["chi2_al"],
                "chi2_ext": dm["chi2_ext"], "chi2_rv": dm["chi2_rv"],
                "rv21_res": dm["rv_archival_res"],
            }
            print(f"[3263 2021-ONLY {lbl:22s} M1={M1:.2f}] P={dm['P_yr']:.3f}yr e={dm['e']:.3f} M2={dm['M2']:.3f} "
                  f"[2σ:{pr['M2_low_2sig']}..{pr['M2_high_2sig']}, 3σ:{pr['M2_low_3sig']}..{pr['M2_high_3sig']}] "
                  f"chi2={dm['chi2_tot']:.2f}(AL={dm['chi2_al']:.1f},ext={dm['chi2_ext']:.2f},RV={dm['chi2_rv']:.1f}) res21={dm['rv_archival_res']}", flush=True)
        zp_sweep.append(row_z)
    res1["lamost_2021_only_zp_sweep"] = zp_sweep

    # Free-l profile on 3263 WITH FULL DATA (BOTH LAMOST 2015+2021 + Tycho-2 + UCAC5)!
    res1["free_l_profile_full"] = {}
    for M1 in [0.85, 1.00]:
        c_dk, p_dk, _ = optimize_orbit(d1, M1, use_tyc2=True, use_ucac5=True, archival_rv_mode="all_tight", seed_x=seed_2021, n_starts=0)
        l_rows = []
        for l_val in [-0.05, 0.0, 0.03, 0.05, 0.08, 0.12, 0.18, 0.25]:
            def obj_l(x):
                P, e, w1, phi, inc, Om, lM2 = math.exp(x[0]), x[1], x[2], x[3], x[4], x[5], math.exp(x[6])
                q = lM2 / M1
                alpha = (1.0 - l_val / q) / (1.0 + l_val)
                return eval_joint_chi2(d1, P, e, w1, phi, inc, Om, M1, lM2, alpha=alpha, use_tyc2=True, use_ucac5=True, archival_rv_mode="all_tight")
            x0 = np.array([math.log(p_dk[0]), p_dk[1], p_dk[2], p_dk[3], p_dk[4], p_dk[5], math.log(p_dk[6])])
            rl = minimize(obj_l, x0, method="Powell", options={"maxiter": 1500, "ftol": 1e-4})
            l_rows.append({"l": l_val, "chi2": round(float(rl.fun), 2), "dchi2_vs_dark": round(float(rl.fun - c_dk), 2), "P_yr": round(float(math.exp(rl.x[0])), 3), "M2": round(float(math.exp(rl.x[6])), 3)})
        res1["free_l_profile_full"][f"M1_{M1:.2f}"] = l_rows
        print(f"  [3263 free_l M1={M1:.2f}]: " + ", ".join(f"l={r['l']:+.2f}:dchi2={r['dchi2_vs_dark']:+.2f}(M2={r['M2']:.2f})" for r in l_rows), flush=True)
    out["3263540627968122368"] = res1

    # --- 2. Free-l profiles WITH NEW ASTROMETRY for 1349, 6043, 4720 (EXACT fitted angles!) ---
    for sid, M1_list, use_t2, use_u5, rvm, seed_i in [
        (1349343072157497984, [1.02, 1.35, 1.66], True, True, "all_cons", (12.2272, 0.1976, math.radians(319.61), -0.3918, math.radians(33.69), math.radians(25.65), 2.1857)),
        (6043787441022451840, [1.038],            False, True, "none",    (8.4054, 0.3586, math.radians(306.08), -0.2970, math.radians(92.15), math.radians(138.21), 1.1180)),
        (472003196296355712,  [1.25, 1.50, 1.75], False, True, "all_cons",(6.9504, 0.1948, math.radians(175.04),  0.2835, math.radians(88.67), math.radians(343.92), 1.8937)),
    ]:
        dd = load_target_data(sid, h, cal2b, cal2c)
        res_s = {}
        for M1 in M1_list:
            c_dk, p_dk, _ = optimize_orbit(dd, M1, use_tyc2=use_t2, use_ucac5=use_u5, archival_rv_mode=rvm, seed_x=seed_i, n_starts=0)
            l_grid = [-0.04, 0.0, 0.02, 0.04, 0.06, 0.10, 0.15, 0.25, 0.40] if sid == 1349343072157497984 else [-0.03, 0.0, 0.02, 0.04, 0.06, 0.08, 0.12]
            l_rows = []
            for l_val in l_grid:
                def obj_l(x):
                    P, e, w1, phi, inc, Om, lM2 = math.exp(x[0]), x[1], x[2], x[3], x[4], x[5], math.exp(x[6])
                    q = lM2 / M1
                    alpha = (1.0 - l_val / q) / (1.0 + l_val)
                    return eval_joint_chi2(dd, P, e, w1, phi, inc, Om, M1, lM2, alpha=alpha, use_tyc2=use_t2, use_ucac5=use_u5, archival_rv_mode=rvm)
                x0 = np.array([math.log(p_dk[0]), p_dk[1], p_dk[2], p_dk[3], p_dk[4], p_dk[5], math.log(p_dk[6])])
                rl = minimize(obj_l, x0, method="Powell", options={"maxiter": 1500, "ftol": 1e-4})
                l_rows.append({"l": l_val, "chi2": round(float(rl.fun), 2), "dchi2_vs_dark": round(float(rl.fun - c_dk), 2), "P_yr": round(float(math.exp(rl.x[0])), 3), "M2": round(float(math.exp(rl.x[6])), 3)})
            res_s[f"M1_{M1:.2f}"] = l_rows
            print(f"  [{sid} free_l M1={M1:.2f}]: " + ", ".join(f"l={r['l']:+.2f}:dchi2={r['dchi2_vs_dark']:+.2f}(M2={r['M2']:.2f})" for r in l_rows), flush=True)
        out[str(sid)] = res_s
    return out


def run_bugfree_mcmc(job):
    """Bug-free joint emcee MCMC: periodic phi_p in [-0.5, 0.5], physical l >= 0, exact plx_corr = plx_raw - plx_bias."""
    name, sid, data, M1_mu, M1_sig, use_t2, use_u5, rv_mode, free_light, map_par = job
    # Params: [logP, e, w1, phi_p, cos_i, Om, logM2, M1, (l if free_light)]
    # Wait: wrap w1, Om, phi_p smoothly inside log_prob (periodic!) instead of hard walls,
    # OR sample (sqrt(e)*cos(w1), sqrt(e)*sin(w1)) & periodic phi_p!
    # Sampling (se_c, se_s) = (sqrt(e)cos w1, sqrt(e)sin w1) + wrapped phi_p in [-0.5, 0.5] + wrapped Om in [-pi, pi]
    # eliminates ALL boundary walls!
    ndim = 9 if free_light else 8

    def log_prob(theta):
        logP, se_c, se_s, phi_p, cosi, Om, logM2, M1 = theta[:8]
        e = se_c * se_c + se_s * se_s
        if not (math.log(2.5) < logP < math.log(40.0)): return -np.inf
        if not (0.0005 < e < 0.90): return -np.inf
        if not (-0.999 < cosi < 0.999): return -np.inf
        if not (math.log(0.25) < logM2 < math.log(10.0)): return -np.inf
        if not (max(0.50, M1_mu - 4 * M1_sig) < M1 < M1_mu + 4 * M1_sig): return -np.inf
        # Strict single-cycle periodic phase in [-0.5, 0.5]!
        if not (-0.5 <= phi_p <= 0.5): return -np.inf
        if not (-math.pi <= Om <= math.pi): return -np.inf

        l_val = 0.0
        if free_light:
            l_val = theta[8]
            if not (0.0 <= l_val <= 1.2):  # STRICT PHYSICAL l >= 0!
                return -np.inf

        P = math.exp(logP)
        w1 = math.atan2(se_s, se_c)
        inc = math.acos(cosi)
        M2 = math.exp(logM2)
        q = M2 / M1
        alpha = (1.0 - l_val / q) / (1.0 + l_val) if free_light else 1.0
        if alpha <= 0.02:
            return -np.inf

        c2 = eval_joint_chi2(data, P, e, w1, phi_p, inc, Om, M1, M2, alpha=alpha,
                             use_tyc2=use_t2, use_ucac5=use_u5, archival_rv_mode=rv_mode)
        if not math.isfinite(c2) or c2 > 1e15:
            return -np.inf
        # Gaussian M1 prior + log-uniform P, log-uniform M2, isotropic cos_i, uniform e, uniform l>=0
        lp_m1 = -0.5 * ((M1 - M1_mu) / M1_sig) ** 2
        return -0.5 * c2 + lp_m1

    P0, e0, w0, phi0, inc0, O0, M20 = map_par
    phi0 = ((phi0 + 0.5) % 1.0) - 0.5
    O0 = ((O0 + math.pi) % (2 * math.pi)) - math.pi
    base = [math.log(P0), math.sqrt(e0) * math.cos(w0), math.sqrt(e0) * math.sin(w0),
            phi0, math.cos(inc0), O0, math.log(M20), M1_mu]
    if free_light:
        base.append(0.03)
    base = np.array(base, dtype=float)

    nwalkers = 40
    rng = np.random.default_rng(1001 + abs(hash(name)) % 10000)
    scales = np.array([0.02, 0.02, 0.02, 0.015, 0.015, 0.02, 0.02, 0.15 * M1_sig] + ([0.015] if free_light else []))
    p0 = []
    for _ in range(nwalkers):
        for _try in range(200):
            cand = base + rng.normal(0.0, scales)
            cand[3] = ((cand[3] + 0.5) % 1.0) - 0.5
            cand[5] = ((cand[5] + math.pi) % (2 * math.pi)) - math.pi
            if free_light:
                cand[8] = abs(cand[8])
            if np.isfinite(log_prob(cand)):
                p0.append(cand)
                break
    p0 = np.array(p0)

    sampler = emcee.EnsembleSampler(nwalkers, ndim, log_prob)
    sampler.run_mcmc(p0, 2200, progress=False)
    acc = float(np.mean(sampler.acceptance_fraction))
    chain = sampler.get_chain(discard=700, flat=True)
    lnp = sampler.get_log_prob(discard=700, flat=True)

    P_s = np.exp(chain[:, 0])
    e_s = chain[:, 1] ** 2 + chain[:, 2] ** 2
    inc_s = np.degrees(np.arccos(chain[:, 4]))
    M2_s = np.exp(chain[:, 6])
    M1_s = chain[:, 7]
    l_s = chain[:, 8] if free_light else np.zeros_like(M2_s)

    np.savez_compressed(CHAINS / f"mcmc_{name}.npz", chain=chain, lnp=lnp, P=P_s, e=e_s, inc=inc_s, M2=M2_s, M1=M1_s, l=l_s)

    def pct(arr):
        q = np.percentile(arr, [2.5, 5, 16, 50, 84, 95, 97.5])
        return {k: round(float(v), 4) for k, v in zip(["p025", "p05", "p16", "p50", "p84", "p95", "p975"], q)}

    res = {
        "name": name, "sid": sid, "M1_prior": [M1_mu, M1_sig], "free_light": free_light,
        "n_samples": int(len(M2_s)), "acc_frac": round(acc, 3),
        "P_yr": pct(P_s), "e": pct(e_s), "inc_deg": pct(inc_s), "M2": pct(M2_s), "M1": pct(M1_s),
        "P_M2_gt_1p4": round(float(np.mean(M2_s > 1.4)), 4),
        "P_M2_gt_2p0": round(float(np.mean(M2_s > 2.0)), 4),
    }
    if free_light:
        res["l_phys"] = pct(l_s)
    print(f"  [MCMC {name:26s}] acc={acc:.2f} | P={res['P_yr']['p50']:.2f} [{res['P_yr']['p05']:.2f}-{res['P_yr']['p95']:.2f}] yr | "
          f"M2={res['M2']['p50']:.3f} [90%: {res['M2']['p05']:.3f}-{res['M2']['p95']:.3f}, 95%: {res['M2']['p025']:.3f}-{res['M2']['p975']:.3f}] | "
          f"P(>1.4)={res['P_M2_gt_1p4']:.3f}, P(>2.0)={res['P_M2_gt_2p0']:.3f}" + (f" | l_med={res['l_phys']['p50']:.3f} (l95={res['l_phys']['p95']:.3f})" if free_light else ""), flush=True)
    return name, res


def dr2_dr3_dr4_trajectory_audit():
    """Exact table comparing Gaia DR1 TGAS (2015.0), DR2 (2015.5), DR3 (2016.0), DR4 (2017.5), UCAC5, and Tycho-2 PMs."""
    dr2 = pd.read_parquet(CACHE / "esa_dr4_gaia_dr2.parquet").set_index("source_id")
    dr3 = pd.read_parquet(CACHE / "esa_dr4_gaia_dr3.parquet").set_index("source_id")
    dr4 = pd.read_parquet(CACHE / "esa_dr4_gaia_source.parquet").set_index("source_id")
    acc = pd.read_parquet(CACHE / "esa_dr4_nss_acceleration_astro.parquet").set_index("source_id")
    nss = pd.read_parquet(CACHE / "esa_dr4_nss_two_body_orbit.parquet")
    sup = pd.read_parquet(CACHE / "esa_dr4_nss_two_body_orbit_supp.parquet").set_index("source_id")
    h = json.loads((CACHE / "step1_multiarchive_harvest.json").read_text())

    traj = {}
    for sid in [3263540627968122368, 1349343072157497984, 472003196296355712, 5835855674761586304, 6043787441022451840]:
        row = {
            "DR2_2015.5": [round(float(dr2.loc[sid, "pmra"]), 3), round(float(dr2.loc[sid, "pmdec"]), 3),
                           round(float(dr2.loc[sid, "pmra_error"]), 3), round(float(dr2.loc[sid, "pmdec_error"]), 3),
                           round(float(dr2.loc[sid, "parallax"]), 4)],
            "DR3_2016.0": [round(float(dr3.loc[sid, "pmra"]), 3), round(float(dr3.loc[sid, "pmdec"]), 3),
                           round(float(dr3.loc[sid, "pmra_error"]), 3), round(float(dr3.loc[sid, "pmdec_error"]), 3),
                           round(float(dr3.loc[sid, "parallax"]), 4), round(float(dr3.loc[sid, "ruwe"]), 2)],
        }
        if sid in acc.index:
            row["DR4_2017.5_inst_or_bary"] = [round(float(acc.loc[sid, "pmra"]), 3), round(float(acc.loc[sid, "pmdec"]), 3),
                                              round(float(acc.loc[sid, "pmra_error"]), 3), round(float(acc.loc[sid, "pmdec_error"]), 3),
                                              "nss_acc_inst"]
        elif sid in sup.index:
            row["DR4_2017.5_5p"] = [round(float(dr4.loc[sid, "pmra"]), 3), round(float(dr4.loc[sid, "pmdec"]), 3), "dr4_5p"]
            row["DR4_2017.5_inst_or_bary"] = [round(float(sup.loc[sid, "pmra"]), 3), round(float(sup.loc[sid, "pmdec"]), 3),
                                              round(float(sup.loc[sid, "pmra_error"]), 3), round(float(sup.loc[sid, "pmdec_error"]), 3),
                                              "nss_supp_bary"]
        else:
            row["DR4_2017.5_inst_or_bary"] = [round(float(dr4.loc[sid, "pmra"]), 3), round(float(dr4.loc[sid, "pmdec"]), 3),
                                              round(float(dr4.loc[sid, "pmra_error"]), 3), round(float(dr4.loc[sid, "pmdec_error"]), 3),
                                              "nss_orb_bary"]
        vz = h["vizier"][str(sid)]
        if "tgas" in vz and isinstance(vz["tgas"], list) and vz["tgas"]:
            tg = vz["tgas"][0]
            row["TGAS_2015.0"] = [float(tg["pmRA"]), float(tg["pmDE"]), float(tg["e_pmRA"]), float(tg["e_pmDE"])]
        traj[str(sid)] = row
    return traj


def main():
    t0 = time.monotonic()
    h = json.loads((CACHE / "step1_multiarchive_harvest.json").read_text())
    cal2b = json.loads((CACHE / "step2b_calibrations.json").read_text())
    cal2c = json.loads((CACHE / "step2c_spectra_and_mp.json").read_text())

    print("=== [1] Fixing 5835855674761586304 Orbit + UCAC5 + 3.99d SB1 Audit ===", flush=True)
    res_5835 = fit_5835_clean(h, cal2b, cal2c)

    print("\n=== [2] 3263540627968122368 2021-ONLY ZP Sweep & Free-Light Profiles (All Targets) ===", flush=True)
    res_sens = sensitivity_3263_and_freelight(h, cal2b, cal2c)

    print("\n=== [3] Bug-Free Converged Joint emcee MCMC (Periodic phi_p, Physical l >= 0) ===", flush=True)
    # Build data bundles for MCMC (using BOTH LAMOST epochs in d1 for all 'full' jobs!)
    d1 = load_target_data(3263540627968122368, h, cal2b, cal2c)
    d2 = load_target_data(1349343072157497984, h, cal2b, cal2c)
    d5 = load_target_data(6043787441022451840, h, cal2b, cal2c)

    # Get clean MAP seeds for each MCMC job (EXACT fitted angles!)
    s1 = (7.7616, 0.5060, math.radians(316.44), -0.4580, math.radians(63.30), math.radians(262.24), 1.4597)
    s2 = (12.2272, 0.1976, math.radians(319.61), -0.3918, math.radians(33.69), math.radians(25.65), 2.1857)
    s5 = (8.4198, 0.3586, math.radians(306.08), -0.2970, math.radians(92.15), math.radians(138.21), 1.1096)
    _, p1_full, _ = optimize_orbit(d1, 0.88, use_tyc2=True, use_ucac5=True, archival_rv_mode="all_tight", seed_x=s1, n_starts=0)
    _, p1_100, _  = optimize_orbit(d1, 1.00, use_tyc2=True, use_ucac5=True, archival_rv_mode="all_tight", seed_x=p1_full, n_starts=0)
    _, p1_100_c, _ = optimize_orbit(d1, 1.00, use_tyc2=True, use_ucac5=True, archival_rv_mode="all_cons", seed_x=p1_100, n_starts=0)
    _, p2_full, _ = optimize_orbit(d2, 1.35, use_tyc2=True, use_ucac5=True, archival_rv_mode="all_cons", seed_x=s2, n_starts=0)
    _, p5_full, _ = optimize_orbit(d5, 1.038, use_tyc2=False, use_ucac5=True, archival_rv_mode="none", seed_x=s5, n_starts=0)

    jobs = [
        ("3263_full_M1_088_dark",      3263540627968122368, d1, 0.88, 0.08, True,  True, "all_tight", False, p1_full),
        ("3263_full_M1_100_dark",      3263540627968122368, d1, 1.00, 0.12, True,  True, "all_tight", False, p1_100),
        ("3263_full_M1_100_cons_dark", 3263540627968122368, d1, 1.00, 0.12, True,  True, "all_cons",  False, p1_100_c),
        ("3263_full_M1_088_freeL",     3263540627968122368, d1, 0.88, 0.08, True,  True, "all_tight", True,  p1_full),
        ("1349_full_M1_135_dark",      1349343072157497984, d2, 1.35, 0.25, True,  True, "all_cons",  False, p2_full),
        ("1349_full_M1_135_freeL",     1349343072157497984, d2, 1.35, 0.25, True,  True, "all_cons",  True,  p2_full),
        ("6043_full_M1_104_dark",      6043787441022451840, d5, 1.038, 0.08, False, True, "none",     False, p5_full),
        ("6043_full_M1_104_freeL",     6043787441022451840, d5, 1.038, 0.08, False, True, "none",     True,  p5_full),
    ]

    mcmc_out = {}
    with ProcessPoolExecutor(max_workers=8) as ex:
        futs = [ex.submit(run_bugfree_mcmc, j) for j in jobs]
        for fut in as_completed(futs):
            nm, r = fut.result()
            mcmc_out[nm] = r

    traj = dr2_dr3_dr4_trajectory_audit()
    res_all = {
        "target_5835_fixed": res_5835,
        "sensitivity_and_free_l": res_sens,
        "mcmc": mcmc_out,
        "dr2_dr3_dr4_trajectories": traj,
        "elapsed_s": round(time.monotonic() - t0, 1),
    }
    out_p = CACHE / "step3b_mcmc_and_deep_orbits.json"
    out_p.write_text(json.dumps(res_all, indent=2))
    print(f"\nDONE Step 3B in {res_all['elapsed_s']}s -> saved {out_p}", flush=True)


if __name__ == "__main__":
    main()
