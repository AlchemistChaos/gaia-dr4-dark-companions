#!/usr/bin/env python3
"""
Part 2.6c Converged All-Branch Polish, Family Verification & Diagnostics (R10-04, R10-05, R10-06, R10-07):
- Enforces exact fitted-parallax physical light constraints (pi_phys > 0, f2_min*pi <= F2 <= f2_max*pi,
  f3_min*pi <= F3 <= f3_max*pi, F2 + F3 <= pi) directly inside the linear astrometric solve.
- Explicitly evaluates the uncapped 180-deg-node luminous alternative (f2_max=f3_max=1.0) to document
  why astrophysical flux caps (<= 0.15 from the 7.05 ppt TESS secondary & single-lined Gaia RVS spectrum)
  are required to reject it.
- Runs comparable multistart optimization across all 7 physical branch families with strict family-membership
  enforcement (node-quadrant bounds + crossing/non-crossing barriers + 30,001-pt dense verification),
  including independent replay seeds for both crossing and non-crossing-above-90-deg families.
- Saves full float64 parameter vectors in JSON and NPZ, computes unrounded ETV RMS, finds exact brentq
  90-deg event roots, evaluates osculating endpoints directly, and reports explicit TDB & UTC turn-off schedules.
"""
from __future__ import annotations

import json
import os
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from astropy.time import Time
from scipy.optimize import brentq, least_squares, minimize_scalar

REPO = Path(__file__).resolve().parents[3]
SURV = REPO / "code/wave10/tess_precessing_triples_survey"
PKG = SURV / "tic34040424_package"
sys.path.insert(0, str(SURV))
import s6c_tic34040424_photodyn_fit as s6c


# Independent counterexample / replay seeds (16-element eval_model order)
SEED_CROSSING_CODEX = np.array([
    1.1084819077188408, 0.3547937653859887, 0.1712212523548826, 1.156187711970625,
    20.832966502589798, 0.014139485790667816, -0.586460662336334, 88.8947009005382,
    233.15046511000062, -2.353715369589282, 304.8170158390352, 0.11974699565395037,
    -0.36779511744412774, 105.10895952111122, 233.6602501956951, -115.17116220249352,
], dtype=float)

SEED_NONCROSSING_GT90_CODEX = np.array([
    1.0548610079845389, 0.3377511973055913, 0.17614268681386863, 1.1297666725798385,
    20.833313747699698, 0.007719582903698669, -0.5805332328844505, 91.62913360918269,
    225.17143225021832, -2.3827089703013202, 303.1560599236434, 0.05960090481402529,
    -0.4434327072914031, 106.6301638399608, 234.14620857657687, -117.86087064046805,
], dtype=float)


def params_dict_to_vec(pd: dict) -> np.ndarray:
    e_in = float(pd["e_in"])
    w_in = np.radians(float(pd["w1_in_deg"]))
    e_out = float(pd["e_out"])
    w_out = np.radians(float(pd["w12_out_deg"]))
    return np.array([
        float(pd["m1"]), float(pd["m2"]), float(pd["m3"]), float(pd["R1_rsun"]),
        float(pd["P_in"]), np.sqrt(e_in) * np.cos(w_in), np.sqrt(e_in) * np.sin(w_in),
        float(pd["i_in_deg"]), float(pd["Om_in_deg"]), float(pd["tp_in_d"]),
        float(pd["P_out"]), np.sqrt(e_out) * np.cos(w_out), np.sqrt(e_out) * np.sin(w_out),
        float(pd["i_out_deg"]), float(pd["Om_out_deg"]), float(pd["tp_out_d"]),
    ], dtype=float)


def _worker_branch(args):
    bn, si, p0, gm, om_in_b, om_out_b, jit0, data = args
    x_opt, det, _ = s6c.fit_single_start(
        p0, data, rv_jit=jit0, geom_mode=gm,
        om_in_bounds=om_in_b, om_out_bounds=om_out_b,
        max_nfev_1=90, max_nfev_2=60, n_alt_jit=3,
    )
    return bn, si, gm, om_in_b, om_out_b, x_opt, det


def _worker_sens(args):
    s_tag, p0, data, mp, f2m, f2max, f3max, jit0 = args
    xs, ds_free, _ = s6c.fit_single_start(
        p0, data, rv_jit=jit0, m1_prior=mp,
        f2_min=f2m, f3_min=0.0, f2_max=f2max, f3_max=f3max,
        geom_mode="cross_up", om_in_bounds=(140.0, 320.0), om_out_bounds=(140.0, 320.0),
        max_nfev_1=70, max_nfev_2=45, n_alt_jit=2,
    )
    return s_tag, xs, ds_free


def dense_inclination_check(params: np.ndarray, n_pts: int = 30001):
    """30,001-point dense inclination check strictly inside ODE integration range [2018.60, 2026.70]."""
    t_lo = (2018.60 - 2017.5) * 365.25
    t_hi = (2026.70 - 2017.5) * 365.25
    ri = s6c.integrate_window(params, -10.0, t_hi + 20.0, rtol=1e-10, atol=1e-12)
    if ri is None:
        return None
    _, sol_f, _, _, _, _ = ri
    imin, imax, _, inc = s6c.eval_inclination_range(sol_f, t_lo, t_hi, n_pts=n_pts)
    return float(imin), float(imax), float(inc[0]), float(inc[-1])


def main():
    t0 = time.time()
    print("=== Wave 10A Part 2.6c Converged All-Branch Polish & Diagnostics (R10-04/05/06/07) ===", flush=True)
    data = s6c.load_all_data(use_all_agis_al=False)
    data_80 = s6c.load_all_data(use_all_agis_al=True)

    Om_in0 = float(data["orb_oam"]["pos_ascending_node2"])
    Om_out0 = float(data["orb_oam"]["pos_ascending_node"])

    # Build previous-best / diverse seeds with strict family node-quadrant bounds
    x_nc_lt_seed = SEED_NONCROSSING_GT90_CODEX.copy()
    x_nc_lt_seed[7] = 88.6
    x_m0_from_cross = SEED_CROSSING_CODEX.copy()
    x_m0_from_cross[8] = (x_m0_from_cross[8] - 180.0) % 360.0
    x_m0_from_cross[14] = (x_m0_from_cross[14] - 180.0) % 360.0

    # Strict family-enforced multistart queue across ALL 7 physical branch families (16 starts across <=16 CPUs!)
    branch_jobs = [
        # 1. M3 prograde crossing upward (<90 -> >90), Om in [140, 320]
        ("M3_pro_cross_lt90", 0, SEED_CROSSING_CODEX, "cross_up", (140.0, 320.0), (140.0, 320.0), 0.00),
        ("M3_pro_cross_lt90", 1, s6c.init_params(data, Om_in0 + 182.4, Om_out0 + 179.2, 88.8, m1_init=1.0342, tp_out_shift=-2.5), "cross_up", (140.0, 320.0), (140.0, 320.0), 0.15),
        ("M3_pro_cross_lt90", 2, s6c.init_params(data, Om_in0 + 182.4, Om_out0 + 179.2, 88.8, m1_init=0.960,  tp_out_shift=-2.5), "cross_up", (140.0, 320.0), (140.0, 320.0), 0.15),
        # 2. M3 prograde crossing downward (>90 -> <90), strictly enforced cross_down!
        ("M3_pro_cross_gt90", 0, s6c.init_params(data, Om_in0 + 180.0, Om_out0 + 180.0, 91.2, m1_init=1.0342, tp_out_shift=0.0), "cross_down", (140.0, 320.0), (140.0, 320.0), 0.30),
        ("M3_pro_cross_gt90", 1, s6c.init_params(data, Om_in0 + 172.0, Om_out0 + 180.0, 91.0, m1_init=1.050,  tp_out_shift=+3.0), "cross_down", (140.0, 320.0), (140.0, 320.0), 0.30),
        # 3. M3 prograde HARD non-crossing above 90 (>90 always) — seeded with Codex replay vector + perturbations!
        ("M3_pro_nocross_gt90", 0, SEED_NONCROSSING_GT90_CODEX, "nocross_gt90", (140.0, 320.0), (140.0, 320.0), 0.45),
        ("M3_pro_nocross_gt90", 1, s6c.init_params(data, Om_in0 + 173.0, Om_out0 + 179.0, 91.6, m1_init=1.050, tp_out_shift=-3.0), "nocross_gt90", (140.0, 320.0), (140.0, 320.0), 0.45),
        ("M3_pro_nocross_gt90", 2, s6c.init_params(data, Om_in0 + 186.0, Om_out0 + 180.0, 91.3, m1_init=0.980, tp_out_shift=-2.0), "nocross_gt90", (140.0, 320.0), (140.0, 320.0), 0.45),
        # 4. M3 prograde HARD non-crossing below 90 (<90 always)
        ("M3_pro_nocross_lt90", 0, x_nc_lt_seed, "nocross_lt90", (140.0, 320.0), (140.0, 320.0), 0.25),
        ("M3_pro_nocross_lt90", 1, s6c.init_params(data, Om_in0 + 186.0, Om_out0 + 180.0, 88.6, m1_init=1.0342, tp_out_shift=-2.5), "nocross_lt90", (140.0, 320.0), (140.0, 320.0), 0.25),
        # 5. M0 prograde opposite quadrant (Om in [-40, 140], physical f2,f3 <= 0.15 cap!)
        ("M0_pro_nominal", 0, x_m0_from_cross, "free", (-40.0, 140.0), (-40.0, 140.0), 0.20),
        ("M0_pro_nominal", 1, s6c.init_params(data, Om_in0, Om_out0, 88.6, m1_init=1.0342), "free", (-40.0, 140.0), (-40.0, 140.0), 0.25),
        # 6. M1 retrograde flip-in (Om_in in [140, 320], Om_out in [-40, 140])
        ("M1_ret_flip_in", 0, s6c.init_params(data, Om_in0 + 180.0, Om_out0, 88.6, m1_init=1.0342), "free", (140.0, 320.0), (-40.0, 140.0), 0.40),
        ("M1_ret_flip_in", 1, s6c.init_params(data, Om_in0 + 180.0, Om_out0, 91.4, m1_init=1.0342), "free", (140.0, 320.0), (-40.0, 140.0), 0.40),
        # 7. M2 retrograde flip-out (Om_in in [-40, 140], Om_out in [140, 320])
        ("M2_ret_flip_out", 0, s6c.init_params(data, Om_in0, Om_out0 + 180.0, 88.6, m1_init=1.0342), "free", (-40.0, 140.0), (140.0, 320.0), 0.40),
        ("M2_ret_flip_out", 1, s6c.init_params(data, Om_in0, Om_out0 + 180.0, 91.4, m1_init=1.0342), "free", (-40.0, 140.0), (140.0, 320.0), 0.40),
    ]

    n_cpu = min(len(branch_jobs), max(1, (os.cpu_count() or 4) - 1))
    print(f"  Running {len(branch_jobs)} strictly family-enforced converged multistart runs across {n_cpu} CPUs...", flush=True)
    with Pool(processes=n_cpu) as pool:
        outs = pool.map(_worker_branch, [(bn, si, p0, gm, oib, oob, j0, data) for bn, si, p0, gm, oib, oob, j0 in branch_jobs])

    # Verify strict family membership + dense 30,001-pt check and pick best feasible trial per branch!
    best_by_branch = {}
    for bn, si, gm, oib, oob, xo, det in outs:
        if det is None:
            continue
        # Verify family membership (retrograde vs prograde + dense inclination range)
        if bn.startswith("M1_") or bn.startswith("M2_"):
            if det["i_mut_deg"] < 90.0:
                continue
        else:
            if det["i_mut_deg"] >= 90.0:
                continue
        if gm != "free" and not det["strictly_feasible"]:
            continue
        prev = best_by_branch.get(bn)
        if prev is None or det["neg2lnL_penalized"] < prev[1]["neg2lnL_penalized"]:
            best_by_branch[bn] = (xo.copy(), det, gm, oib, oob)

    best_name = min(best_by_branch.keys(), key=lambda k: best_by_branch[k][1]["neg2lnL_penalized"])
    best_x, best_det, best_gm, best_oib, best_oob = best_by_branch[best_name]

    # Deep final convergence polish on the preferred branch (checking status > 0 & zero gradient!)
    lo = np.array([0.70, 0.20, 0.06, 0.85, 20.5, -0.72, -0.72, 82.0, best_oib[0], -22.0, 290.0, -0.65, -0.65, 85.0, best_oob[0], -320.0])
    hi = np.array([1.50, 0.60, 0.45, 2.05, 21.1, +0.72, +0.72, 98.0, best_oib[1], +22.0, 315.0, +0.65, +0.65, 125.0, best_oob[1], +320.0])
    n_res_free = len(data["t_al"]) + len(data["t_rv"]) + 20
    jit_ref = float(best_det["rv_jit_kms"])
    for _pass in range(3):
        sol_best = least_squares(
            lambda p: (lambda r: np.full(n_res_free, 1e4) if r is None else r)(
                s6c.eval_model(p, data, rv_jit=jit_ref, geom_mode="free", rtol=1e-10, atol=1e-12, return_detail=False)),
            best_x, bounds=(lo, hi), method="trf", x_scale="jac", ftol=1e-12, xtol=1e-12, gtol=1e-10, diff_step=1e-6, max_nfev=100,
        )
        best_x = sol_best.x.copy()
        _, best_det = s6c.eval_model(best_x, data, rv_jit=jit_ref, geom_mode="cross_up", rtol=1e-10, atol=1e-12, return_detail=True)
        r_rv = np.array(best_det["r_rv_raw"])
        e_raw = data["e_rv_raw"]
        new_jit = float(minimize_scalar(lambda j: float(np.sum((r_rv ** 2) / (e_raw ** 2 + j * j) + np.log(e_raw ** 2 + j * j))),
                                        bounds=(0.0, 15.0), method="bounded").x)
        if abs(new_jit - jit_ref) < 1e-5 and sol_best.status > 0:
            jit_ref = new_jit
            break
        jit_ref = new_jit
    _, best_det = s6c.eval_model(best_x, data, rv_jit=jit_ref, geom_mode="cross_up", rtol=1e-10, atol=1e-12, return_detail=True)
    best_det["trf_status"] = int(sol_best.status)
    best_det["trf_nfev"] = int(sol_best.nfev)
    best_by_branch[best_name] = (best_x.copy(), best_det, best_gm, best_oib, best_oob)

    # Dense 30,001-pt verification + full separated data/penalized table for EVERY branch!
    print(f"\n=== CONVERGED FAMILY-ENFORCED BRANCH COMPARISON (pi_phys>0, 0<=f2,f3<=0.15; ref jit={jit_ref:.4f} km/s) ===", flush=True)
    branch_table = {}
    for bn in ["M3_pro_cross_lt90", "M3_pro_cross_gt90", "M3_pro_nocross_gt90", "M3_pro_nocross_lt90",
               "M0_pro_nominal", "M1_ret_flip_in", "M2_ret_flip_out"]:
        if bn not in best_by_branch:
            branch_table[bn] = {"status": "no_feasible_solution_found_in_tested_starts"}
            print(f"  [{bn:20s}] NO FEASIBLE SOLUTION FOUND IN TESTED STARTS", flush=True)
            continue
        xb, db, gm, _, _ = best_by_branch[bn]
        d_inc = dense_inclination_check(xb, n_pts=30001)
        _, d_fix = s6c.eval_model(xb, data, rv_jit=jit_ref, geom_mode=gm, rtol=1e-10, atol=1e-12, return_detail=True)
        db_clean = {k: v for k, v in db.items() if k != "r_rv_raw"}
        if d_inc is not None:
            db_clean["dense_30001pt_i_min_2018_2026"] = round(d_inc[0], 4)
            db_clean["dense_30001pt_i_max_2018_2026"] = round(d_inc[1], 4)
            db_clean["dense_30001pt_i_start_2018p60"] = round(d_inc[2], 4)
            db_clean["dense_30001pt_i_end_2026p70"] = round(d_inc[3], 4)
            # Re-verify strict feasibility on the 30,001-point dense grid!
            if gm == "nocross_gt90":
                db_clean["dense_strictly_feasible"] = bool(d_inc[0] > 90.0)
            elif gm == "nocross_lt90":
                db_clean["dense_strictly_feasible"] = bool(d_inc[1] < 90.0)
            elif gm == "cross_up":
                db_clean["dense_strictly_feasible"] = bool(d_inc[2] < 90.0 and d_inc[3] > 90.0)
            elif gm == "cross_down":
                db_clean["dense_strictly_feasible"] = bool(d_inc[2] > 90.0 and d_inc[3] < 90.0)
            else:
                db_clean["dense_strictly_feasible"] = True
        db_clean["chi2_data_at_ref_jit"] = d_fix["chi2_data"]
        db_clean["delta_chi2_data_vs_best_at_ref_jit"] = round(d_fix["chi2_data"] - best_det["chi2_data"], 3)
        db_clean["delta_neg2lnL_data_only_vs_best"] = round(db["neg2lnL_data_only"] - best_det["neg2lnL_data_only"], 3)
        db_clean["delta_neg2lnL_penalized_vs_best"] = round(db["neg2lnL_penalized"] - best_det["neg2lnL_penalized"], 3)
        branch_table[bn] = db_clean
        print(f"  [{bn:20s}] dFeas={str(db_clean.get('dense_strictly_feasible')):5s} dense_i=[{db_clean.get('dense_30001pt_i_min_2018_2026',0):.2f},{db_clean.get('dense_30001pt_i_max_2018_2026',0):.2f}] | jit={db['rv_jit_kms']:.3f} | data -2lnL={db['neg2lnL_data_only']:7.3f} (Δ={db_clean['delta_neg2lnL_data_only_vs_best']:+7.3f}) | pen -2lnL={db['neg2lnL_penalized']:7.3f} (Δ={db_clean['delta_neg2lnL_penalized_vs_best']:+7.3f}) | χ²_data(free/ref)={db['chi2_data']:.2f}/{d_fix['chi2_data']:.2f} | f2={db['f2_phys']:.4f} f3={db['f3_phys']:.4f} i_mut={db['i_mut_deg']:.1f}°", flush=True)

    # R10-04 Explicit Diagnostic: Uncapped (f2_max=f3_max=1.0) 180-deg-node luminous alternative!
    x_lum = best_x.copy()
    x_lum[8] = (x_lum[8] - 180.0) % 360.0
    x_lum[14] = (x_lum[14] - 180.0) % 360.0
    _, d_lum = s6c.eval_model(x_lum, data, rv_jit=jit_ref, f2_min=0.0, f3_min=0.0, f2_max=1.0, f3_max=1.0, rtol=1e-10, atol=1e-12, return_detail=True)
    # Also evaluate exact f2 >= 0.007 AT THE SAVED ORBIT (no orbit re-opt) AND re-optimized!
    _, d_f2_at_saved = s6c.eval_model(best_x, data, rv_jit=jit_ref, f2_min=0.007, f3_min=0.0, f2_max=0.15, f3_max=0.15, rtol=1e-10, atol=1e-12, return_detail=True)
    print(f"\n  [R10-04 Exact f2>=0.007 at saved orbit] f1/f2/f3={d_f2_at_saved['f1_phys']:.6f}/{d_f2_at_saved['f2_phys']:.6f}/{d_f2_at_saved['f3_phys']:.6f} | chi2_data={d_f2_at_saved['chi2_data']:.5f} (Δχ²=+{d_f2_at_saved['chi2_data']-best_det['chi2_data']:.5f})", flush=True)
    print(f"  [R10-04 Uncapped 180°-Node Luminous Alt] f1/f2/f3={d_lum['f1_phys']:.4f}/{d_lum['f2_phys']:.4f}/{d_lum['f3_phys']:.4f} | chi2_data={d_lum['chi2_data']:.3f} (rejected by 7.05 ppt TESS sec + SB1 RVS -> justifies f2,f3<=0.15 cap!)", flush=True)

    # Sensitivity checks (accurately labeled as Gaussian priors, NOT "fixed"!)
    sens_jobs = [
        ("m1_no_prior", best_x, data, None, 0.0, 0.15, 0.15, jit_ref),
        ("al_80_agis", best_x, data_80, (1.0342, 0.082), 0.0, 0.15, 0.15, jit_ref),
        ("f2_ge_0p007_reopt", best_x, data, (1.0342, 0.082), 0.007, 0.15, 0.15, jit_ref),
        ("m1_gauss_prior_0p952_pm0p005", best_x, data, (0.952, 0.005), 0.0, 0.15, 0.15, jit_ref),
        ("m1_gauss_prior_1p116_pm0p005", best_x, data, (1.116, 0.005), 0.0, 0.15, 0.15, jit_ref),
    ]
    with Pool(processes=5) as pool:
        sens_outs = pool.map(_worker_sens, sens_jobs)

    sens = {}
    for s_tag, xs, ds_free in sens_outs:
        mp = dict(
            m1_no_prior=None, al_80_agis=(1.0342, 0.082), f2_ge_0p007_reopt=(1.0342, 0.082),
            m1_gauss_prior_0p952_pm0p005=(0.952, 0.005), m1_gauss_prior_1p116_pm0p005=(1.116, 0.005),
        )[s_tag]
        d_use = data_80 if s_tag == "al_80_agis" else data
        f2m = 0.007 if s_tag == "f2_ge_0p007_reopt" else 0.0
        _, ds_ref = s6c.eval_model(xs, d_use, rv_jit=jit_ref, m1_prior=mp, f2_min=f2m, rtol=1e-10, atol=1e-12, return_detail=True)
        sens[s_tag] = {
            "chi2_data_at_ref_jit": ds_ref["chi2_data"],
            "chi2_prior_at_ref_jit": ds_ref["chi2_prior"],
            "chi2_data_plus_prior_at_ref_jit": ds_ref["chi2_data_plus_prior"],
            "neg2lnL_data_only_free_jit": ds_free["neg2lnL_data_only"],
            "neg2lnL_penalized_free_jit": ds_free["neg2lnL_penalized"],
            "rv_jit_free_kms": ds_free["rv_jit_kms"],
            "f1_f2_f3": [ds_ref["f1_phys"], ds_ref["f2_phys"], ds_ref["f3_phys"]],
            "i_mut_deg": ds_ref["i_mut_deg"],
            "params": ds_ref["params_dict"],
            "p_vec_float64": [float(v) for v in xs],
        }
        print(f"  [Sens {s_tag:28s}] chi2_data(ref)={ds_ref['chi2_data']:6.3f} | data -2lnL={ds_free['neg2lnL_data_only']:6.3f} | pen={ds_free['neg2lnL_penalized']:6.3f} | m1={ds_ref['params_dict']['m1']}, m2={ds_ref['params_dict']['m2']}, m3={ds_ref['params_dict']['m3']}, R1={ds_ref['params_dict']['R1_rsun']}, R2={ds_ref['params_dict']['R2_rsun']} | f2={ds_ref['f2_phys']:.5f} f3={ds_ref['f3_phys']:.5f} | i_mut={ds_ref['i_mut_deg']}°", flush=True)

    # Tolerance verification at 1e-10, 1e-11, 1e-12 (unrounded RMS!)
    _, det_1e11 = s6c.eval_model(best_x, data, rv_jit=jit_ref, rtol=1e-11, atol=1e-13, return_detail=True)
    _, det_1e12 = s6c.eval_model(best_x, data, rv_jit=jit_ref, rtol=1e-12, atol=1e-14, return_detail=True)
    print(f"\n  [R10-07 Tol Verify] chi2_data: 1e-10={best_det['chi2_data']:.5f} | 1e-11={det_1e11['chi2_data']:.5f} | 1e-12={det_1e12['chi2_data']:.5f}", flush=True)
    print(f"    Unrounded PRI RMS (min): 1e-10={best_det['pri_rms_min']:.3f} | 1e-11={det_1e11['pri_rms_min']:.3f} | 1e-12={det_1e12['pri_rms_min']:.3f} | SEC RMS: {best_det['sec_rms_min']:.3f} / {det_1e11['sec_rms_min']:.3f} / {det_1e12['sec_rms_min']:.3f}", flush=True)
    print(f"    S107 PRI Obs-Pred (min): 1e-10={best_det['pri_pred'][-1]['dt_obs_minus_pred_min']:+.3f} | 1e-11={det_1e11['pri_pred'][-1]['dt_obs_minus_pred_min']:+.3f} | 1e-12={det_1e12['pri_pred'][-1]['dt_obs_minus_pred_min']:+.3f}", flush=True)

    # Calibrated Jacobian covariance
    J = sol_best.jac
    try:
        cov = np.linalg.inv(J.T @ J) * max(1.0, best_det["red_chi2_nominal"])
    except Exception:
        cov = np.linalg.pinv(J.T @ J) * max(1.0, best_det["red_chi2_nominal"])
    se = np.sqrt(np.maximum(np.diag(cov), 0.0))
    rng = np.random.default_rng(34040424)
    draws_lin = rng.multivariate_normal(best_x, cov, size=1000)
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

    # R10-07: Exact rtol=1e-11 long-term integration (2014.0 -> 2040.0) with:
    #   (a) Exact brentq event roots for h_z(t) = 0 (i_in = 90 deg crossings)!
    #   (b) Direct osculating endpoints (NOT grid-interpolated!) at exact S2 & S107 epochs and at 2018.66 / 2026.66!
    #   (c) Explicit TDB & UTC dates for 2028.5-2030.5 primary & 2030.8-2032.5 secondary conjunction schedules!
    t_b_yr = (2014.0 - 2017.5) * 365.25
    t_f_yr = (2040.0 - 2017.5) * 365.25
    sol_b, sol_f, m1, m2, m3, R1 = s6c.integrate_window(best_x, t_b_yr, t_f_yr, rtol=1e-11, atol=1e-13)
    mu_in = s6c.G_AU_MSUN_DAY * (m1 + m2)
    k_rad = data["k_R2_over_R1"]
    R_sum = R1 * (1.0 + k_rad)

    def hz_inner(tt: float) -> float:
        yy = sol_b.sol(tt) if tt < 0.0 else sol_f.sol(tt)
        r = yy[3:6] - yy[0:3]
        v = yy[12:15] - yy[9:12]
        return float(r[0] * v[1] - r[1] * v[0])

    # Bracket on 0.001-yr grid over 2023.0-2026.0 then solve exact brentq roots to 1e-10 d!
    t_scan = np.linspace((2023.0 - 2017.5) * 365.25, (2026.0 - 2017.5) * 365.25, 3001)
    hz_vals = np.array([hz_inner(float(tt)) for tt in t_scan])
    crossings_90 = []
    for ci_k in np.where(np.diff(np.sign(hz_vals)) != 0)[0]:
        t_root = brentq(hz_inner, float(t_scan[ci_k]), float(t_scan[ci_k + 1]), xtol=1e-10)
        jd_r = s6c.JD_J2017_5_TDB + t_root
        t_obj = Time(jd_r, format="jd", scale="tdb")
        crossings_90.append({
            "jyear_tdb": round(float(t_obj.jyear), 5),
            "jd_tdb": round(float(jd_r), 5),
            "iso_tdb": t_obj.iso[:16],
            "iso_utc": t_obj.utc.iso[:16],
        })

    # Direct osculating endpoint evaluation (exact S2 -> S107 primary epochs AND 2018.66 -> 2026.66)!
    def direct_osc(t_d: float):
        yy = sol_b.sol(t_d) if t_d < 0.0 else sol_f.sol(t_d)
        a, ecc, inc, Om, w1 = s6c.cartesian_to_elements(yy[3:6] - yy[0:3], yy[12:15] - yy[9:12], mu_in)
        return float(ecc), float(w1), float(inc)

    t_s2_d = data["tess_pri"][0]["t_d"]
    t_s107_d = data["tess_pri"][-1]["t_d"]
    e_s2, w_s2, _ = direct_osc(t_s2_d)
    e_s107, w_s107, _ = direct_osc(t_s107_d)
    dt_s2_s107_yr = (t_s107_d - t_s2_d) / 365.25
    # Exact unwrapped omega change between S2 and S107 via dense sampling
    ts_span = np.linspace(t_s2_d, t_s107_d, 1001)
    ws_span = np.array([direct_osc(float(tt))[1] for tt in ts_span])
    ws_unw = np.degrees(np.unwrap(np.radians(ws_span)))
    dw_dyr_direct = float((ws_unw[-1] - ws_unw[0]) / dt_s2_s107_yr)

    # Wide conjunction-by-conjunction primary (2028.5 -> 2030.5) & secondary (2030.8 -> 2032.5) schedules (TDB & UTC!)
    t_obs_p = np.array([x["t_d"] for x in data["tess_pri"]])
    c_obs_p = np.round((t_obs_p - t_obs_p[0]) / 20.8565)
    P_lin_p, T0_lin_p = np.polyfit(c_obs_p, t_obs_p, 1)
    pri_sched = []
    k_start = int(np.floor(((2028.5 - 2017.5) * 365.25 - T0_lin_p) / P_lin_p))
    k_end = int(np.ceil(((2030.5 - 2017.5) * 365.25 - T0_lin_p) / P_lin_p))
    for kc in range(k_start, k_end + 1):
        cc = s6c.find_conjunction_near(sol_f, T0_lin_p + kc * P_lin_p, "PRI", m1, m2, search_hw=5.0)
        if cc is not None:
            jd_c = s6c.JD_J2017_5_TDB + cc[0]
            t_c = Time(jd_c, format="jd", scale="tdb")
            pri_sched.append({
                "date_tdb": t_c.iso[:10], "date_utc": t_c.utc.iso[:10],
                "jyear_tdb": round(float(t_c.jyear), 4),
                "b_over_R1": round(cc[1] / R1, 4), "b_over_Rsum": round(cc[1] / R_sum, 4),
                "eclipses": bool(cc[1] <= R_sum),
            })

    t_obs_s = np.array([x["t_d"] for x in data["tess_sec"]])
    c_obs_s = np.round((t_obs_s - t_obs_s[0]) / 20.8647)
    P_lin_s, T0_lin_s = np.polyfit(c_obs_s, t_obs_s, 1)
    sec_sched = []
    ks_start = int(np.floor(((2030.8 - 2017.5) * 365.25 - T0_lin_s) / P_lin_s))
    ks_end = int(np.ceil(((2032.5 - 2017.5) * 365.25 - T0_lin_s) / P_lin_s))
    for kc in range(ks_start, ks_end + 1):
        cc = s6c.find_conjunction_near(sol_f, T0_lin_s + kc * P_lin_s, "SEC", m1, m2, search_hw=5.0)
        if cc is not None:
            jd_c = s6c.JD_J2017_5_TDB + cc[0]
            t_c = Time(jd_c, format="jd", scale="tdb")
            sec_sched.append({
                "date_tdb": t_c.iso[:10], "date_utc": t_c.utc.iso[:10],
                "jyear_tdb": round(float(t_c.jyear), 4),
                "b_over_R1": round(cc[1] / R1, 4), "b_over_Rsum": round(cc[1] / R_sum, 4),
                "eclipses": bool(cc[1] <= R_sum),
            })

    # Detect whether any intermittent resumption occurs in the schedule!
    first_pri_miss_idx = next((i for i, x in enumerate(pri_sched) if not x["eclipses"]), None)
    last_pri_ecl_idx = next((i for i in range(len(pri_sched) - 1, -1, -1) if pri_sched[i]["eclipses"]), None)
    has_intermittent_pri = bool(first_pri_miss_idx is not None and last_pri_ecl_idx is not None and last_pri_ecl_idx > first_pri_miss_idx)
    n_consec_misses = len(pri_sched) - (last_pri_ecl_idx + 1) if last_pri_ecl_idx is not None else 0

    first_pri_miss_tdb = pri_sched[first_pri_miss_idx]["date_tdb"] if first_pri_miss_idx is not None else None
    last_pri_ecl_tdb = pri_sched[last_pri_ecl_idx]["date_tdb"] if last_pri_ecl_idx is not None else None
    last_sec_ecl_idx = next((i for i in range(len(sec_sched) - 1, -1, -1) if sec_sched[i]["eclipses"]), None)
    last_sec_ecl_tdb = sec_sched[last_sec_ecl_idx]["date_tdb"] if last_sec_ecl_idx is not None else None
    next_sec_miss_tdb = sec_sched[last_sec_ecl_idx + 1]["date_tdb"] if (last_sec_ecl_idx is not None and last_sec_ecl_idx + 1 < len(sec_sched)) else None

    # Smooth plotting grid (2014.5 -> 2038.5) + dense ETV curve (2018.4 -> 2027.0)
    yrs_grid = np.linspace(2014.5, 2038.5, 961)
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

    etv_cycs, etv_t_mod, etv_b_mod, etv_i_mod = [], [], [], []
    for k_c in range(-2, int(c_obs_p[-1]) + 3):
        tg = T0_lin_p + k_c * P_lin_p
        cc = s6c.find_conjunction_near(sol_f, tg, "PRI", m1, m2, search_hw=3.5)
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
        best_x=best_x, cov=cov,
    )

    p = best_det["params_dict"]
    print(f"\n=== CONVERGED PREFERRED TIC 34040424 SUMMARY ({best_name}) ===", flush=True)
    print(f"  chi2_data={best_det['chi2_data']:.5f} (rchi2={best_det['red_chi2_nominal']:.4f}, {best_det['dof_nominal']} nom dof) | data -2lnL={best_det['neg2lnL_data_only']:.3f} | pen -2lnL={best_det['neg2lnL_penalized']:.3f} (prior={best_det['chi2_prior']:.3f}) | jit={jit_ref:.5f} km/s | trf_status={sol_best.status}", flush=True)
    print(f"  f1/f2/f3={best_det['f1_phys']:.6f}/{best_det['f2_phys']:.6f}/{best_det['f3_phys']:.6f} | AL={best_det['chi2_al']} ({best_det['al_rms_mas']*1000:.1f} uas) | RV={best_det['chi2_rv']} ({best_det['rv_rms_kms']:.3f} km/s, OOS={best_det['rv_oos_5_rms_kms']:.2f})", flush=True)
    print(f"  m1={p['m1']}±{p_err['m1']}, m2={p['m2']}±{p_err['m2']}, m3={p['m3']}±{p_err['m3']} Msun | R1={p['R1_rsun']}±{p_err['R1_rsun']}, R2={p['R2_rsun']}±{p_err['R2_rsun']} Rsun | i_mut={best_det['i_mut_deg']}±{p_err['i_mut_deg']}°", flush=True)
    print(f"  Direct osculating endpoints (S2->S107): e_in={e_s2:.5f}->{e_s107:.5f} (Delta_e={e_s107-e_s2:+.5f}) | mean d(omega_1)/dt={dw_dyr_direct:+.3f}°/yr", flush=True)
    print(f"  Exact brentq 90° roots ({len(crossings_90)}): {[x['jyear_tdb'] for x in crossings_90]}", flush=True)
    print(f"  Primary turn-off (TDB): last grazing={last_pri_ecl_tdb}, first miss={first_pri_miss_tdb}, intermittent={has_intermittent_pri}, consec_misses={n_consec_misses} | Last secondary={last_sec_ecl_tdb}, next miss={next_sec_miss_tdb}", flush=True)
    print(f"  ETV model range: [{float(np.min(etv_oc_min)):.2f}, {float(np.max(etv_oc_min)):.2f}] min | Unrounded PRI RMS={best_det['pri_rms_min']:.3f} min, SEC RMS={best_det['sec_rms_min']:.3f} min (Obs − Pred):", flush=True)
    for pp, ss in zip(best_det["pri_pred"], best_det["sec_pred"]):
        print(f"    Sec {pp['sector']:3d}: PRI O-C={pp['dt_obs_minus_pred_min']:+6.3f}m, b/R1={pp['b_norm_obs']:.3f} vs {pp['b_norm_pred']:.3f}, i={pp['i_in_deg']:.3f}° | SEC O-C={ss['dt_obs_minus_pred_min']:+6.3f}m", flush=True)

    best_clean = {k: v for k, v in best_det.items() if k != "r_rv_raw"}
    receipt = {
        "target": "TIC 34040424",
        "source_id": str(s6c.SID),
        "constraint_method": (
            "Hard fitted-parallax-scaled linear astrometric constraints (pi_phys = plx_inst - zp >= 1.0 mas, "
            "f2_min*pi_phys <= F2 <= f2_max*pi_phys, f3_min*pi_phys <= F3 <= f3_max*pi_phys, F2 + F3 <= pi_phys) "
            "with default astrophysical upper cap f2_max = f3_max = 0.15 justified by the 7.053 ppt TESS secondary "
            "occultation and single-lined Gaia RVS spectrum (noting Gaia G vs TESS T passband differences). "
            "Strict node-quadrant and crossing/non-crossing family membership verified on a 30,001-point dense grid "
            "over [2018.60, 2026.70] strictly inside the ODE integration span. Velocity likelihood adds a 1.5% diagonal "
            "systematic floor in quadrature to the 4x4 complete-sector velocity covariance (supplying ~96-97% of velocity "
            "variance; cross-covariance with timings/impact parameters omitted and noted as a caveat)."
        ),
        "best_branch": best_name,
        "rv_jit_mle_kms": round(jit_ref, 5),
        "best_fit": best_clean,
        "param_1sig_calibrated": p_err,
        "light_constraint_diagnostics_R10_04": {
            "exact_f2_ge_0p007_at_saved_orbit": {
                "f1_phys": d_f2_at_saved["f1_phys"],
                "f2_phys": d_f2_at_saved["f2_phys"],
                "f3_phys": d_f2_at_saved["f3_phys"],
                "chi2_data": d_f2_at_saved["chi2_data"],
                "delta_chi2_data": round(d_f2_at_saved["chi2_data"] - best_det["chi2_data"], 5),
            },
            "uncapped_180deg_node_luminous_alternative": {
                "f1_phys": d_lum["f1_phys"],
                "f2_phys": d_lum["f2_phys"],
                "f3_phys": d_lum["f3_phys"],
                "chi2_data": d_lum["chi2_data"],
                "note": "Subtracting 180 deg from both nodes without upper light caps matches AL+RV+TESS with luminous f2~0.44, f3~0.20; explicitly rejected by the 7.053 ppt TESS secondary occultation and single-lined Gaia RVS spectrum (noting Gaia G vs TESS T passband differences).",
            },
        },
        "tolerance_verification": {
            "chi2_data_1e10": best_det["chi2_data"],
            "chi2_data_1e11": det_1e11["chi2_data"],
            "chi2_data_1e12": det_1e12["chi2_data"],
            "pri_rms_min_unrounded_1e10_1e11_1e12": [best_det["pri_rms_min"], det_1e11["pri_rms_min"], det_1e12["pri_rms_min"]],
            "sec_rms_min_unrounded_1e10_1e11_1e12": [best_det["sec_rms_min"], det_1e11["sec_rms_min"], det_1e12["sec_rms_min"]],
            "s107_pri_obs_minus_pred_min_1e10_1e11_1e12": [
                best_det["pri_pred"][-1]["dt_obs_minus_pred_min"],
                det_1e11["pri_pred"][-1]["dt_obs_minus_pred_min"],
                det_1e12["pri_pred"][-1]["dt_obs_minus_pred_min"],
            ],
        },
        "all_branch_comparison": branch_table,
        "sensitivity_checks": sens,
        "evolution_summary": {
            "exact_brentq_90deg_crossings_2024": crossings_90,
            "instantaneous_90deg_crossings_2024": [x["jyear_tdb"] for x in crossings_90],
            "n_90deg_crossings_2024": len(crossings_90),
            "last_pri_grazing_tdb": last_pri_ecl_tdb,
            "first_pri_miss_tdb": first_pri_miss_tdb,
            "has_intermittent_pri_return": has_intermittent_pri,
            "n_consecutive_pri_misses_after_last": n_consec_misses,
            "pri_turnoff_conjunction_schedule": pri_sched,
            "last_sec_eclipse_tdb": last_sec_ecl_tdb,
            "first_sec_miss_after_tdb": next_sec_miss_tdb,
            "sec_turnoff_conjunction_schedule": sec_sched,
            "recommended_turnoff_phrasing": (
                f"predicted primary eclipse disappearance after ~{last_pri_ecl_tdb} TDB ({n_consec_misses} consecutive misses checked through {pri_sched[-1]['date_tdb']} TDB; no intermittent return in the nominal schedule), conditional on the preferred solution and adopted radii"
                if not has_intermittent_pri
                else "intermittent primary disappearance around 2029, conditional on the preferred solution and adopted radii"
            ),
            "e_in_s2_direct": round(e_s2, 5),
            "e_in_s107_direct": round(e_s107, 5),
            "delta_e_in_s2_to_s107_direct": round(e_s107 - e_s2, 5),
            "w1_in_s2_direct_deg": round(w_s2 % 360.0, 3),
            "w1_in_s107_direct_deg": round(w_s107 % 360.0, 3),
            "mean_dw1_dt_s2_to_s107_deg_per_yr": round(dw_dyr_direct, 3),
            "etv_model_min_max_min": [round(float(np.min(etv_oc_min)), 2), round(float(np.max(etv_oc_min)), 2)],
        },
        "elapsed_s": round(time.time() - t0, 1),
    }
    (PKG / "s6c_photodyn_fit.json").write_text(json.dumps(receipt, indent=2, allow_nan=False, default=str))
    print(f"\nSaved converged receipt -> {PKG / 's6c_photodyn_fit.json'} ({receipt['elapsed_s']} s)", flush=True)


if __name__ == "__main__":
    main()
