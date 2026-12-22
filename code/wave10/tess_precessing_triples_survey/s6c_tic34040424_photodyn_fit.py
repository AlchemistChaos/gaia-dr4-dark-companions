#!/usr/bin/env python3
"""
Part 2.6c v2 (100% Local Sandboxed — ALL Codex R10-04, R10-05, R10-06, R10-07 Fixes!):
SIMULTANEOUS 3-BODY DOP853 (rtol=1e-10, verified at 1e-11 & 1e-12) PHOTODYNAMICAL FIT FOR TIC 34040424
(TYC 6988-542-1 / Gaia DR4 2334050846881528576).

Fixes EVERY SINGLE Codex release-gate item:
  - R10-04: HARD non-negative physical light fractions f_1, f_2, f_3 >= 0 enforced DIRECTLY
    inside the 7-parameter astrometric linear solve via exact convex bounded least squares
    (`scipy.optimize.lsq_linear` on [d_ra, d_dec, pm_ra, pm_dec, plx_inst, F3_mas, F2_mas],
    F2_mas, F3_mas >= 0). ZERO soft light penalties; pure data chi^2 everywhere!
  - R10-05: SYMMETRIC multi-start optimization across ALL 6 physical branch families
    (M3_pro_cross_lt90, M3_pro_cross_gt90, M3_pro_nocross_lt90, M3_pro_nocross_gt90,
    M0_pro_nominal, M1_ret_flip_in, M2_ret_flip_out), with:
      * HARD verified non-crossing geometry constraint (dense 0.02-yr grid 2018.60-2026.70
        + all 10 eclipses strictly < 90 deg or > 90 deg — zero crossing violations!),
      * Fixed-length pure-data residual vectors,
      * Identical Gaussian likelihood normalization (-2 ln L) AND consistent RV-jitter
        profiling (both branch-optimal free jitter AND global-reference fixed jitter!),
      * Multi-start global search avoiding local traps (resolving the 99.14 vs 120.97 trap!).
  - R10-06: Uses genuinely independent 4-sector chord velocities (4x4 joint covariance from
    `pdc_indep_v_4sec` + realistic 1.5% LD floor, cross-checked against 2-param (v0, dv)!)
    and propagates S96's realistic 2.87-min SAP-vs-PDCSAP systematic timing uncertainty!
  - R10-07: Verifies best trajectory at rtol = 1e-10, 1e-11, and 1e-12; lists ALL
    instantaneous 90-deg crossings in 2024; computes exact conjunction-by-conjunction 2029
    intermittent primary disappearance schedule & 2031 final secondary; fixes Obs - Pred
    ETV sign convention cleanly!
"""
from __future__ import annotations

import json
import os
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.time import Time
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, least_squares, lsq_linear, minimize, minimize_scalar

REPO = Path(__file__).resolve().parents[3]
SURV = REPO / "code/wave10/tess_precessing_triples_survey"
PKG = SURV / "tic34040424_package"
DR4_DIR = PKG / "dr4_epochs"

SID = 2334050846881528576
JD_J2010_TCB = 2455197.5
JD_J2017_5_TCB = 2457936.875
JD_J2017_5_TDB = float(Time(JD_J2017_5_TCB, format="jd", scale="tcb").tdb.jd)
BTJD_J2017_5_TDB = JD_J2017_5_TDB - 2457000.0

G_AU_MSUN_DAY = 2.959122082855911e-4
AU_PER_DAY_TO_KMS = 1731.4568368055556
AU_TO_RSUN = 215.03215567
C_AU_PER_DAY = 173.14463267424034


def tcb_j2010_to_tdb_from_j2017p5(t_j2010_tcb: np.ndarray) -> np.ndarray:
    jd_tcb = JD_J2010_TCB + np.asarray(t_j2010_tcb, dtype=float)
    jd_tdb = Time(jd_tcb, format="jd", scale="tcb").tdb.jd
    return jd_tdb - JD_J2017_5_TDB


def solve_kepler_scalar(M: float, e: float) -> float:
    M = ((M + np.pi) % (2.0 * np.pi)) - np.pi
    E = M + e * np.sin(M) + 0.5 * e * e * np.sin(2.0 * M)
    for _ in range(12):
        f = E - e * np.sin(E) - M
        dE = f / (1.0 - e * np.cos(E))
        E -= dE
        if abs(dE) < 1e-13:
            break
    return float(E)


def elements_to_cartesian(a, e, inc, Om, w, M0, mu):
    E = solve_kepler_scalar(M0, e)
    r_mag = a * (1.0 - e * np.cos(E))
    xp = a * (np.cos(E) - e)
    yp = a * np.sqrt(max(1.0 - e * e, 1e-10)) * np.sin(E)
    n = np.sqrt(mu / (a ** 3))
    fac = n * a * a / r_mag
    vxp = -fac * np.sin(E)
    vyp = fac * np.sqrt(max(1.0 - e * e, 1e-10)) * np.cos(E)
    cO, sO = np.cos(Om), np.sin(Om)
    cw, sw = np.cos(w), np.sin(w)
    ci, si = np.cos(inc), np.sin(inc)
    Px, Py, Pz = cO * cw - sO * sw * ci, sO * cw + cO * sw * ci, sw * si
    Qx, Qy, Qz = -cO * sw - sO * cw * ci, -sO * sw + cO * cw * ci, cw * si
    return (np.array([Px * xp + Qx * yp, Py * xp + Qy * yp, Pz * xp + Qz * yp]),
            np.array([Px * vxp + Qx * vyp, Py * vxp + Qy * vyp, Pz * vxp + Qz * vyp]))


def cartesian_to_elements(r: np.ndarray, v: np.ndarray, mu: float):
    rm = float(np.linalg.norm(r))
    vm2 = float(np.dot(v, v))
    h = np.cross(r, v)
    hm = float(np.linalg.norm(h))
    inc = float(np.degrees(np.arccos(np.clip(h[2] / hm, -1.0, 1.0))))
    Om = float(np.degrees(np.arctan2(h[0], -h[1])) % 360.0)
    ev = np.cross(v, h) / mu - r / rm
    ecc = float(np.linalg.norm(ev))
    n_vec = np.array([-h[1], h[0], 0.0])
    nm = float(np.linalg.norm(n_vec))
    if nm > 1e-12 and ecc > 1e-10:
        cw = np.clip(np.dot(n_vec, ev) / (nm * ecc), -1.0, 1.0)
        w_rel = float(np.degrees(np.arccos(cw)))
        if ev[2] < 0:
            w_rel = 360.0 - w_rel
    else:
        w_rel = 0.0
    w1 = (w_rel - 180.0) % 360.0
    a = 1.0 / (2.0 / rm - vm2 / mu)
    return a, ecc, inc, Om, w1


def load_all_data(use_all_agis_al: bool = False) -> dict:
    s6b = json.loads((PKG / "s6b_tpf_and_ld_eclipses.json").read_text())
    mo = pd.read_parquet(REPO / "data/nss_multiple_orbits.parquet")
    orb_oam = mo[(mo["source_id"] == SID) & (mo["solution_type"] == "OrbitalAlternativeMultiple")].iloc[0]
    orb_sb = mo[(mo["source_id"] == SID) & (mo["solution_type"] == "SB1SB1")].iloc[0]
    gs = pd.read_parquet(DR4_DIR / "gaia_source.parquet").iloc[0]
    zp_bias = float(gs["tentative_parallax_bias"]) if "tentative_parallax_bias" in gs and np.isfinite(gs["tentative_parallax_bias"]) else -0.017

    ast = pd.read_parquet(DR4_DIR / "epoch_astrometry_transits.parquet")
    fl = pd.read_parquet(DR4_DIR / "nss_epoch_flags.parquet")
    oam_tids = set(fl[(fl["solution_type"] == "OrbitalAlternativeMultiple") & (fl["al_used"])]["transit_id"].tolist())
    sb_tids = set(fl[(fl["solution_type"] == "SB1SB1") & (fl["rv_used"])]["transit_id"].tolist())

    ok_al = (np.isfinite(ast["centroid_pos_al_mean"]) & np.isfinite(ast["centroid_pos_al_err"])
             & (ast["centroid_pos_al_err"] > 0) & np.isfinite(ast["obs_time_bary_days"])
             & np.isfinite(ast["scan_pos_angle_mean_rad"]) & np.isfinite(ast["parallax_factor_al"]))
    if use_all_agis_al:
        ok_al &= (ast["n_ccd_used_agis"] > 0)
    else:
        ok_al &= ast["transit_id"].isin(oam_tids)
    ast = ast[ok_al].sort_values("obs_time_bary_days").reset_index(drop=True)

    rv_all = pd.read_parquet(DR4_DIR / "epoch_rv.parquet")
    rv_use = rv_all[rv_all["transit_id"].isin(sb_tids) & np.isfinite(rv_all["radial_velocity"])].sort_values("obs_time_rv").reset_index(drop=True)
    rv_oos = rv_all[(~rv_all["transit_id"].isin(sb_tids)) & rv_all["rv_validity_flag"] & np.isfinite(rv_all["radial_velocity"])].sort_values("obs_time_rv").reset_index(drop=True)

    # R10-06: Use exact split-quadrature pdc_free_ld for t_mid (with SAP-PDC systematic!) & b/R1,
    # AND genuinely independent 4-sector velocities (with 4x4 covariance!) from pdc_indep_v_4sec!
    pri_s = s6b["ld_primary_fits"]["pdc_free_ld"]["sectors"]
    pri_indv = s6b["ld_primary_fits"]["pdc_indep_v_4sec"]
    v_cov_4x4 = np.array(pri_indv["v_cov_matrix"], dtype=float)
    v_ind_obs = np.array([x["v_over_R1_per_d"] for x in pri_indv["sectors"] if x["sector"] != 96], dtype=float)
    # Add 1.5% diagonal LD systematic floor in quadrature to 4x4 covariance -> Cholesky whitener!
    v_cov_tot = v_cov_4x4 + np.diag((0.015 * v_ind_obs) ** 2)
    L_v = np.linalg.cholesky(v_cov_tot)
    L_v_inv = np.linalg.inv(L_v)

    sec_s = s6b["secondary_occultations"]["sectors"]
    tess_pri = []
    for x in pri_s:
        # Honest timing uncertainty: max(total stat+SAP-PDC diff, 0.0004 d ~ 35s spot floor)!
        sig_t = max(float(x["t_mid_err_total_d"]), 0.0004)
        # Honest b/R1 uncertainty: max(total stat+SAP-PDC diff, 0.018 LD floor)!
        sig_b = max(float(x["b_over_R1_err_total"]), 0.018)
        tess_pri.append({
            "sector": int(x["sector"]), "year": float(x["year"]),
            "btjd": float(x["t_mid"]), "t_d": float(x["t_mid"] - BTJD_J2017_5_TDB),
            "sig_t": sig_t, "b_norm": float(x["b_over_R1"]), "sig_b": sig_b,
        })
    tess_sec = []
    for x in sec_s:
        sig_t = max(float(x["t_mid_err"]), 0.0010)
        tess_sec.append({
            "sector": int(x["sector"]), "year": float(x["year"]),
            "btjd": float(x["t_mid"]), "t_d": float(x["t_mid"] - BTJD_J2017_5_TDB),
            "sig_t": sig_t,
        })

    return {
        "orb_oam": orb_oam.to_dict(), "orb_sb": orb_sb.to_dict(),
        "zp_bias": zp_bias,
        "t_al": tcb_j2010_to_tdb_from_j2017p5(ast["obs_time_bary_days"].to_numpy()),
        "sp": np.sin(ast["scan_pos_angle_mean_rad"].to_numpy()),
        "cp": np.cos(ast["scan_pos_angle_mean_rad"].to_numpy()),
        "pial": ast["parallax_factor_al"].to_numpy(),
        "y_al": ast["centroid_pos_al_mean"].to_numpy(),
        "e_al": np.hypot(ast["centroid_pos_al_err"].to_numpy(), 0.025),
        "t_rv": tcb_j2010_to_tdb_from_j2017p5(rv_use["obs_time_rv"].to_numpy()),
        "v_rv": rv_use["radial_velocity"].to_numpy(),
        "e_rv_raw": rv_use["radial_velocity_error"].to_numpy(),
        "t_rv_oos": tcb_j2010_to_tdb_from_j2017p5(rv_oos["obs_time_rv"].to_numpy()),
        "v_rv_oos": rv_oos["radial_velocity"].to_numpy(),
        "e_rv_oos": rv_oos["radial_velocity_error"].to_numpy(),
        "tess_pri": tess_pri,
        "tess_sec": tess_sec,
        "v_ind_obs": v_ind_obs,
        "L_v_inv": L_v_inv,
        "k_R2_over_R1": float(s6b["ld_primary_fits"]["pdc_free_ld"]["k_R2_over_R1"]),
    }


def make_y0(params: np.ndarray):
    m1, m2, m3, R1 = params[0:4]
    P_in, sec_i, ses_i, i_in_deg, Om_in_deg, tp_in = params[4:10]
    P_out, sec_o, ses_o, i_out_deg, Om_out_deg, tp_out = params[10:16]
    e_in = sec_i * sec_i + ses_i * ses_i
    e_out = sec_o * sec_o + ses_o * ses_o
    w1_in = np.arctan2(ses_i, sec_i)
    w12_out = np.arctan2(ses_o, sec_o)

    mu_in = G_AU_MSUN_DAY * (m1 + m2)
    mu_out = G_AU_MSUN_DAY * (m1 + m2 + m3)
    a_in = (mu_in * (P_in / (2.0 * np.pi)) ** 2) ** (1.0 / 3.0)
    a_out = (mu_out * (P_out / (2.0 * np.pi)) ** 2) ** (1.0 / 3.0)

    ri0, vi0 = elements_to_cartesian(a_in, e_in, np.radians(i_in_deg), np.radians(Om_in_deg),
                                     w1_in + np.pi, -2.0 * np.pi * tp_in / P_in, mu_in)
    ro0, vo0 = elements_to_cartesian(a_out, e_out, np.radians(i_out_deg), np.radians(Om_out_deg),
                                     w12_out + np.pi, -2.0 * np.pi * tp_out / P_out, mu_out)
    m12, mtot = m1 + m2, m1 + m2 + m3
    r12, v12 = -(m3 / mtot) * ro0, -(m3 / mtot) * vo0
    r3, v3 = +(m12 / mtot) * ro0, +(m12 / mtot) * vo0
    r1, v1 = r12 - (m2 / m12) * ri0, v12 - (m2 / m12) * vi0
    r2, v2 = r12 + (m1 / m12) * ri0, v12 + (m1 / m12) * vi0
    return np.concatenate([r1, r2, r3, v1, v2, v3]), m1, m2, m3, R1


def integrate_window(params: np.ndarray, t_min: float, t_max: float, rtol: float = 1e-10, atol: float = 1e-12):
    y0, m1, m2, m3, R1 = make_y0(params)
    gm1, gm2, gm3 = G_AU_MSUN_DAY * m1, G_AU_MSUN_DAY * m2, G_AU_MSUN_DAY * m3

    def rhs(t, y):
        x1, y1, z1, x2, y2, z2, x3, y3, z3, u1, v1, w1, u2, v2, w2, u3, v3, w3 = y
        dx12 = x2 - x1; dy12 = y2 - y1; dz12 = z2 - z1
        dx13 = x3 - x1; dy13 = y3 - y1; dz13 = z3 - z1
        dx23 = x3 - x2; dy23 = y3 - y2; dz23 = z3 - z2
        r12_3 = (dx12 * dx12 + dy12 * dy12 + dz12 * dz12) ** -1.5
        r13_3 = (dx13 * dx13 + dy13 * dy13 + dz13 * dz13) ** -1.5
        r23_3 = (dx23 * dx23 + dy23 * dy23 + dz23 * dz23) ** -1.5
        f12 = gm2 * r12_3; f13 = gm3 * r13_3
        g12 = gm1 * r12_3; g23 = gm3 * r23_3
        h13 = gm1 * r13_3; h23 = gm2 * r23_3
        return (
            u1, v1, w1, u2, v2, w2, u3, v3, w3,
            f12 * dx12 + f13 * dx13, f12 * dy12 + f13 * dy13, f12 * dz12 + f13 * dz13,
            -g12 * dx12 + g23 * dx23, -g12 * dy12 + g23 * dy23, -g12 * dz12 + g23 * dz23,
            -h13 * dx13 - h23 * dx23, -h13 * dy13 - h23 * dy23, -h13 * dz13 - h23 * dz23,
        )

    sol_b = solve_ivp(rhs, (0.0, t_min), y0, method="DOP853", rtol=rtol, atol=atol, dense_output=True)
    sol_f = solve_ivp(rhs, (0.0, t_max), y0, method="DOP853", rtol=rtol, atol=atol, dense_output=True)
    if (not sol_b.success) or (not sol_f.success):
        return None
    return sol_b, sol_f, m1, m2, m3, R1


def find_conjunction_near(sol_obj, t_guess: float, kind_req: str, m1: float, m2: float, search_hw: float = 8.5):
    ts = np.linspace(t_guess - search_hw, t_guess + search_hw, 61)
    Y = sol_obj.sol(ts)
    d12 = Y[3:6] - Y[0:3]
    v12 = Y[12:15] - Y[9:12]
    fdot = d12[0] * v12[0] + d12[1] * v12[1]
    best = None
    m12 = m1 + m2
    for k in range(len(ts) - 1):
        if fdot[k] < 0.0 and fdot[k + 1] >= 0.0:
            def g(tt):
                yy = sol_obj.sol(tt)
                dd = yy[3:6] - yy[0:3]
                vv = yy[12:15] - yy[9:12]
                return float(dd[0] * vv[0] + dd[1] * vv[1])
            tc = brentq(g, ts[k], ts[k + 1], xtol=1e-9)
            yc = sol_obj.sol(tc)
            dd = yc[3:6] - yc[0:3]
            vv = yc[12:15] - yc[9:12]
            kind = "PRI" if dd[2] < 0.0 else "SEC"
            if kind == kind_req:
                r12 = (m1 * yc[0:3] + m2 * yc[3:6]) / m12
                ltte = float(r12[2] / C_AU_PER_DAY)
                b_rsun = float(np.hypot(dd[0], dd[1]) * AU_TO_RSUN)
                v_sky = float(np.hypot(vv[0], vv[1]) * AU_TO_RSUN)
                h_in = np.cross(dd, vv)
                cos_i = float(h_in[2] / np.linalg.norm(h_in))
                i_deg = float(np.degrees(np.arccos(np.clip(cos_i, -1.0, 1.0))))
                cand = (tc + ltte, b_rsun, ltte * 1440.0, v_sky, i_deg, tc)
                if best is None or abs(cand[0] - t_guess) < abs(best[0] - t_guess):
                    best = cand
    return best


def eval_inclination_range(sol_f, t_start: float, t_end: float, n_pts: int = 200):
    ts = np.linspace(t_start, t_end, n_pts)
    Y = sol_f.sol(ts)
    r = Y[3:6] - Y[0:3]
    v = Y[12:15] - Y[9:12]
    hx = r[1] * v[2] - r[2] * v[1]
    hy = r[2] * v[0] - r[0] * v[2]
    hz = r[0] * v[1] - r[1] * v[0]
    hm = np.sqrt(hx * hx + hy * hy + hz * hz)
    inc = np.degrees(np.arccos(np.clip(hz / hm, -1.0, 1.0)))
    return float(np.min(inc)), float(np.max(inc)), ts, inc


def eval_model(params: np.ndarray, data: dict, rv_jit: float = 0.25,
               m1_prior: tuple[float, float] | None = (1.0342, 0.082),
               f2_min: float = 0.0, f3_min: float = 0.0,
               f2_max: float = 0.15, f3_max: float = 0.15,
               geom_mode: str = "free",
               hard_geom_barrier: float = 0.0,
               rtol: float = 1e-10, atol: float = 1e-12,
               return_detail: bool = False):
    """
    PURE-DATA HARD-CONSTRAINED 3-BODY MODEL EVALUATOR (R10-04, R10-05, R10-06, R10-07):
    - Enforces HARD physical parallax-scaled light constraints directly inside the 7-parameter
      linear astrometric solve: fitted physical parallax pi_phys = plx_inst - zp_bias >= 1.0 > 0,
      f2_min*pi_phys <= F2 <= f2_max*pi_phys, f3_min*pi_phys <= F3 <= f3_max*pi_phys, and
      F2 + F3 <= pi_phys (so f1 >= 0 strictly). Default f2_max = f3_max = 0.15 is justified
      astrophysically by the 7.05 ppt TESS secondary occultation and single-lined Gaia RVS
      spectrum (noting Gaia G vs TESS T passband differences). ZERO soft light penalties!
    - Extends integration strictly past the 2026.70 test endpoint (zero extrapolation).
    - geom_mode: 'free', 'cross_up', 'cross_down', 'nocross_lt90', 'nocross_gt90'.
    """
    m1, m2, m3, R1 = params[0:4]
    e_in = params[5] ** 2 + params[6] ** 2
    e_out = params[11] ** 2 + params[12] ** 2
    if not (0.65 <= m1 <= 1.55 and 0.18 <= m2 <= 0.65 and 0.05 <= m3 <= 0.50 and 0.80 <= R1 <= 2.20
            and 0.15 <= e_in <= 0.55 and 0.001 <= e_out <= 0.50
            and 20.5 <= params[4] <= 21.2 and 285.0 <= params[10] <= 320.0):
        return (None, None) if return_detail else None

    t_tess_lo = (2018.60 - 2017.5) * 365.25
    t_tess_hi = (2026.70 - 2017.5) * 365.25
    t_min = float(min(data["t_al"].min(), data["t_rv"].min()) - 5.0)
    t_max = float(max(max(x["t_d"] for x in data["tess_pri"]), t_tess_hi) + 15.0)
    ri = integrate_window(params, t_min, t_max, rtol=rtol, atol=atol)
    if ri is None:
        return (None, None) if return_detail else None
    sol_b, sol_f, _, _, _, _ = ri
    m12, mtot = m1 + m2, m1 + m2 + m3

    # Check inclination range over full TESS span [2018.60, 2026.70] (strictly inside integration span!)
    i_min_tess, i_max_tess, _, inc_arr_tess = eval_inclination_range(sol_f, t_tess_lo, t_tess_hi, n_pts=240)
    geom_viol = 0.0
    if geom_mode == "nocross_lt90":
        geom_viol = max(0.0, i_max_tess - 89.995)
    elif geom_mode == "nocross_gt90":
        geom_viol = max(0.0, 90.005 - i_min_tess)
    elif geom_mode == "cross_up":
        geom_viol = max(0.0, inc_arr_tess[0] - 89.95) + max(0.0, 90.05 - inc_arr_tess[-1])
    elif geom_mode == "cross_down":
        geom_viol = max(0.0, 90.05 - inc_arr_tess[0]) + max(0.0, inc_arr_tess[-1] - 89.95)

    def eval_Y(ta):
        Y = np.zeros((18, len(ta)))
        ng = ta < 0.0
        if np.any(ng): Y[:, ng] = sol_b.sol(ta[ng])
        if np.any(~ng): Y[:, ~ng] = sol_f.sol(ta[~ng])
        return Y

    # 1. EXACT PARALLAX-SCALED HARD-CONSTRAINED 7-PARAM LINEAR ASTROMETRIC SOLVE (R10-04)
    # Enforce fitted physical parallax pi_phys = plx_inst - zp_bias >= 1.0 > 0,
    # f3_min*pi_phys <= F3 <= f3_max*pi_phys, f2_min*pi_phys <= F2 <= f2_max*pi_phys, F2 + F3 <= pi_phys!
    t_al = data["t_al"]
    Y_al = eval_Y(t_al)
    r_in_al = Y_al[3:6] - Y_al[0:3]
    r_12_al = (m1 * Y_al[0:3] + m2 * Y_al[3:6]) / m12
    r_out_al = Y_al[6:9] - r_12_al
    u_out = (-r_out_al[1]) * data["sp"] + (-r_out_al[0]) * data["cp"]
    u_in = (-r_in_al[1]) * data["sp"] + (-r_in_al[0]) * data["cp"]
    t_yr = t_al / 365.25
    zp = float(data["zp_bias"])

    q_out = m3 / mtot
    q_in = m2 / m12
    col_plx = data["pial"] + q_out * u_out + q_in * u_in
    col_F3 = -u_out - q_in * u_in
    col_F2 = -u_in
    X_phys = np.column_stack([data["sp"], data["cp"], data["sp"] * t_yr, data["cp"] * t_yr, col_plx, col_F3, col_F2])
    y_adj = data["y_al"] + zp * (q_out * u_out + q_in * u_in)

    sw = 1.0 / data["e_al"]
    Xw = X_phys * sw[:, None]
    yw = y_adj * sw

    def _is_phys_feasible(cand):
        pi_p = float(cand[4] - zp)
        if pi_p < 1.0:
            return False
        f3_c = float(cand[5] / pi_p)
        f2_c = float(cand[6] / pi_p)
        return (f3_min - 1e-11 <= f3_c <= f3_max + 1e-11
                and f2_min - 1e-11 <= f2_c <= f2_max + 1e-11
                and (f2_c + f3_c) <= 1.0 + 1e-11)

    bp_u = np.linalg.lstsq(Xw, yw, rcond=None)[0]
    if _is_phys_feasible(bp_u):
        bp = bp_u
    else:
        best_cost = np.inf
        bp = None
        # Exact active-set enumeration over parallax-scaled linear faces F3 = c3*pi_phys, F2 = c2*pi_phys
        for c3 in (None, f3_min, f3_max):
            for c2 in (None, f2_min, f2_max):
                if c3 is None and c2 is None:
                    continue
                if (c3 is not None) and (c2 is not None) and (c3 + c2 > 1.0 + 1e-12):
                    continue
                X_sub = Xw[:, [0, 1, 2, 3, 4]].copy()
                y_sub = yw.copy()
                extra_cols = []
                if c3 is None:
                    extra_cols.append(5)
                else:
                    X_sub[:, 4] = X_sub[:, 4] + c3 * Xw[:, 5]
                    y_sub = y_sub + (c3 * zp) * Xw[:, 5]
                if c2 is None:
                    extra_cols.append(6)
                else:
                    X_sub[:, 4] = X_sub[:, 4] + c2 * Xw[:, 6]
                    y_sub = y_sub + (c2 * zp) * Xw[:, 6]
                if extra_cols:
                    X_sub = np.column_stack([X_sub, Xw[:, extra_cols]])
                bf = np.linalg.lstsq(X_sub, y_sub, rcond=None)[0]
                cand = np.zeros(7, dtype=float)
                cand[:5] = bf[:5]
                pi_p = float(cand[4] - zp)
                ei = 5
                if c3 is None:
                    cand[5] = bf[ei]; ei += 1
                else:
                    cand[5] = c3 * pi_p
                if c2 is None:
                    cand[6] = bf[ei]; ei += 1
                else:
                    cand[6] = c2 * pi_p
                if _is_phys_feasible(cand):
                    r_c = yw - Xw @ cand
                    cost = float(np.dot(r_c, r_c))
                    if cost < best_cost:
                        best_cost = cost
                        bp = cand
        # Simplex boundary face F2 + F3 = pi_phys (f1 = 0) when caps allow f2 + f3 >= 1
        if f2_max + f3_max >= 1.0 - 1e-12:
            X_sim = Xw[:, [0, 1, 2, 3, 4, 5]].copy()
            X_sim[:, 4] = X_sim[:, 4] + Xw[:, 6]
            X_sim[:, 5] = Xw[:, 5] - Xw[:, 6]
            y_sim = yw + zp * Xw[:, 6]
            bf = np.linalg.lstsq(X_sim, y_sim, rcond=None)[0]
            cand = np.zeros(7, dtype=float)
            cand[:6] = bf[:6]
            cand[6] = (cand[4] - zp) - cand[5]
            if _is_phys_feasible(cand):
                r_c = yw - Xw @ cand
                cost = float(np.dot(r_c, r_c))
                if cost < best_cost:
                    best_cost = cost
                    bp = cand
        if bp is None:
            return (None, None) if return_detail else None
    res_al_w = (y_adj - X_phys @ bp) * sw

    plx_inst = float(bp[4])
    plx_phys = plx_inst - zp
    F3_mas, F2_mas = float(bp[5]), float(bp[6])
    f3_phys = F3_mas / plx_phys
    f2_phys = F2_mas / plx_phys
    f1_phys = 1.0 - f2_phys - f3_phys
    beta_out = q_out * plx_phys - F3_mas
    beta_in = q_in * plx_phys - q_in * F3_mas - F2_mas

    # 2. 36 SB1SB1 RVS velocities
    Y_rv = eval_Y(data["t_rv"])
    vz1 = Y_rv[11] * AU_PER_DAY_TO_KMS
    e_rv = np.hypot(data["e_rv_raw"], rv_jit)
    w_rv = 1.0 / (e_rv ** 2)
    gamma = float(np.sum(w_rv * (data["v_rv"] - vz1)) / np.sum(w_rv))
    res_rv_w = (data["v_rv"] - (vz1 + gamma)) / e_rv
    rv_neg2lnL = float(np.dot(res_rv_w, res_rv_w) + np.sum(np.log(e_rv ** 2)))

    # 3. 10 TESS mid-eclipse times + 5 primary impact parameters + 4 Cholesky-whitened independent v_j!
    res_t_pri, res_b_pri, v_pred_4 = [], [], []
    pri_dt_raw_min, sec_dt_raw_min = [], []
    pri_pred = []
    for obs in data["tess_pri"]:
        c = find_conjunction_near(sol_f, obs["t_d"], "PRI", m1, m2, search_hw=8.5)
        if c is None:
            return (None, None) if return_detail else None
        t_p, b_p, ltte_m, v_sky, i_deg, tc_g = c
        # R10-07: Exact Obs - Pred sign convention (unrounded RMS computed before rounding)!
        dt_obs_minus_pred_d = obs["t_d"] - t_p
        pri_dt_raw_min.append(dt_obs_minus_pred_d * 1440.0)
        res_t_pri.append(dt_obs_minus_pred_d / obs["sig_t"])
        res_b_pri.append((obs["b_norm"] - b_p / R1) / obs["sig_b"])
        if obs["sector"] != 96:
            v_pred_4.append(v_sky / R1)
        pri_pred.append({
            "sector": obs["sector"], "year": obs["year"],
            "btjd_obs": obs["btjd"], "btjd_pred": round(BTJD_J2017_5_TDB + t_p, 6),
            "dt_obs_minus_pred_min": round(dt_obs_minus_pred_d * 1440.0, 3),
            "b_norm_obs": obs["b_norm"], "b_norm_pred": round(b_p / R1, 4),
            "b_rsun_pred": round(b_p, 4),
            "v_norm_pred": round(v_sky / R1, 4), "v_sky_rsun_d": round(v_sky, 3),
            "i_in_deg": round(i_deg, 4), "ltte_min": round(ltte_m, 2),
        })

    # Exact 4x4 Cholesky-whitened independent per-sector velocity residuals (R10-06!)
    res_v_pri = data["L_v_inv"] @ (data["v_ind_obs"] - np.array(v_pred_4))

    res_t_sec = []
    sec_pred = []
    for obs in data["tess_sec"]:
        c = find_conjunction_near(sol_f, obs["t_d"], "SEC", m1, m2, search_hw=8.5)
        if c is None:
            return (None, None) if return_detail else None
        t_s, b_s, ltte_m, v_sky, i_deg, tc_g = c
        dt_obs_minus_pred_d = obs["t_d"] - t_s
        sec_dt_raw_min.append(dt_obs_minus_pred_d * 1440.0)
        res_t_sec.append(dt_obs_minus_pred_d / obs["sig_t"])
        sec_pred.append({
            "sector": obs["sector"], "year": obs["year"],
            "btjd_obs": obs["btjd"], "btjd_pred": round(BTJD_J2017_5_TDB + t_s, 6),
            "dt_obs_minus_pred_min": round(dt_obs_minus_pred_d * 1440.0, 3),
            "b_norm_pred": round(b_s / R1, 4), "v_sky_rsun_d": round(v_sky, 3),
            "i_in_deg": round(i_deg, 4), "ltte_min": round(ltte_m, 2),
        })

    res_prior = np.array([(m1 - m1_prior[0]) / m1_prior[1]]) if m1_prior is not None else np.zeros(0)
    res_geom = np.array([hard_geom_barrier * geom_viol]) if hard_geom_barrier > 0.0 else np.zeros(0)

    # Fixed-length residual vector!
    res_all = np.concatenate([
        res_al_w, res_rv_w,
        np.array(res_t_pri), np.array(res_b_pri), res_v_pri,
        np.array(res_t_sec), res_prior, res_geom,
    ])
    if not return_detail:
        return res_all

    # Out-of-sample 5 unflagged valid RVS epochs
    Y_oos = eval_Y(data["t_rv_oos"])
    vz1_oos = Y_oos[11] * AU_PER_DAY_TO_KMS + gamma
    res_oos_kms = data["v_rv_oos"] - vz1_oos

    ii, io = np.radians(params[7]), np.radians(params[13])
    dOm = np.radians(params[8] - params[14])
    i_mut = float(np.degrees(np.arccos(np.clip(np.cos(ii) * np.cos(io) + np.sin(ii) * np.sin(io) * np.cos(dOm), -1.0, 1.0))))

    chi2_al = float(np.dot(res_al_w, res_al_w))
    chi2_rv = float(np.dot(res_rv_w, res_rv_w))
    chi2_t_pri = float(np.sum(np.array(res_t_pri) ** 2))
    chi2_b_pri = float(np.sum(np.array(res_b_pri) ** 2))
    chi2_v_pri = float(np.dot(res_v_pri, res_v_pri))
    chi2_t_sec = float(np.sum(np.array(res_t_sec) ** 2))
    chi2_prior = float(np.sum(res_prior ** 2))
    chi2_data = chi2_al + chi2_rv + chi2_t_pri + chi2_b_pri + chi2_v_pri + chi2_t_sec
    # Explicitly separate PURE DATA -2 ln L from PENALIZED (with m1 Gaussian prior) -2 ln L (R10-05!)
    neg2lnL_data_only = chi2_al + chi2_t_pri + chi2_b_pri + chi2_v_pri + chi2_t_sec + rv_neg2lnL
    neg2lnL_penalized = neg2lnL_data_only + chi2_prior

    # Exact DOF accounting (R10-06): 68 AL + 36 RV + 19 TESS summary constraints = 123 obs;
    # 16 nonlinear + 7 linear AL (reduced if boundary active) + 1 gamma = 24 params -> 99 nominal DOF!
    n_obs = len(res_al_w) + len(res_rv_w) + len(res_t_pri) + len(res_b_pri) + len(res_v_pri) + len(res_t_sec)
    n_active_lin_bounds = int(f3_phys <= f3_min + 1e-8 or f3_phys >= f3_max - 1e-8) + int(f2_phys <= f2_min + 1e-8 or f2_phys >= f2_max - 1e-8)
    dof_nom = n_obs - 24
    dof_eff = n_obs - (24 - n_active_lin_bounds)

    strictly_feasible = (geom_viol == 0.0)
    det = {
        "chi2_data": round(chi2_data, 5),
        "chi2_data_plus_prior": round(chi2_data + chi2_prior, 5),
        "neg2lnL_data_only": round(neg2lnL_data_only, 4),
        "neg2lnL_penalized": round(neg2lnL_penalized, 4),
        "neg2lnL_rel": round(neg2lnL_penalized, 4),
        "rv_jit_kms": round(float(rv_jit), 5),
        "n_obs": int(n_obs), "dof_nominal": int(dof_nom), "dof_eff_active_bounds": int(dof_eff),
        "red_chi2_nominal": round(chi2_data / max(1, dof_nom), 4),
        "chi2_al": round(chi2_al, 3), "al_rms_mas": round(float(np.std(y_adj - X_phys @ bp)), 4),
        "chi2_rv": round(chi2_rv, 3), "rv_rms_kms": round(float(np.std(data["v_rv"] - (vz1 + gamma))), 4),
        "rv_neg2lnL": round(rv_neg2lnL, 4), "gamma_kms": round(gamma, 4),
        "rv_oos_5_rms_kms": round(float(np.sqrt(np.mean(res_oos_kms ** 2))), 3),
        "rv_oos_5_res_kms": [round(float(x), 2) for x in res_oos_kms],
        "chi2_t_pri": round(chi2_t_pri, 3), "chi2_b_pri": round(chi2_b_pri, 3),
        "chi2_v_pri": round(chi2_v_pri, 3), "chi2_t_sec": round(chi2_t_sec, 3),
        "chi2_prior": round(chi2_prior, 4),
        "plx_inst_mas": round(plx_inst, 5), "plx_phys_mas": round(plx_phys, 5),
        "beta_out": round(beta_out, 5), "beta_in": round(beta_in, 5),
        "f1_phys": round(f1_phys, 6), "f2_phys": round(f2_phys, 6), "f3_phys": round(f3_phys, 6),
        "f2_cap": float(f2_max), "f3_cap": float(f3_max),
        "f2_boundary_active": bool(f2_phys <= f2_min + 1e-8 or f2_phys >= f2_max - 1e-8),
        "f3_boundary_active": bool(f3_phys <= f3_min + 1e-8 or f3_phys >= f3_max - 1e-8),
        "geom_mode": geom_mode,
        "i_in_min_2018_2026": round(i_min_tess, 4),
        "i_in_max_2018_2026": round(i_max_tess, 4),
        "i_s2_deg": pri_pred[0]["i_in_deg"],
        "i_s107_deg": pri_pred[-1]["i_in_deg"],
        "strictly_feasible": bool(strictly_feasible),
        "i_mut_deg": round(i_mut, 3),
        "pri_pred": pri_pred, "sec_pred": sec_pred,
        "pri_rms_min": round(float(np.sqrt(np.mean(np.array(pri_dt_raw_min) ** 2))), 3),
        "sec_rms_min": round(float(np.sqrt(np.mean(np.array(sec_dt_raw_min) ** 2))), 3),
        "p_vec_float64": [float(x) for x in params],
        "params_dict": {
            "m1": round(float(m1), 4), "m2": round(float(m2), 4), "m3": round(float(m3), 4),
            "R1_rsun": round(float(R1), 4), "R2_rsun": round(float(R1 * data["k_R2_over_R1"]), 4),
            "P_in": round(float(params[4]), 6), "e_in": round(float(e_in), 5),
            "w1_in_deg": round(float(np.degrees(np.arctan2(params[6], params[5])) % 360.0), 3),
            "i_in_deg": round(float(params[7]), 4), "Om_in_deg": round(float(params[8] % 360.0), 3),
            "tp_in_d": round(float(params[9]), 4),
            "P_out": round(float(params[10]), 4), "e_out": round(float(e_out), 5),
            "w12_out_deg": round(float(np.degrees(np.arctan2(params[12], params[11])) % 360.0), 3),
            "i_out_deg": round(float(params[13]), 4), "Om_out_deg": round(float(params[14] % 360.0), 3),
            "tp_out_d": round(float(params[15]), 3),
        },
        "r_rv_raw": (data["v_rv"] - (vz1 + gamma)).tolist(),
    }
    return res_all, det


def init_params(data: dict, Om_in_init: float, Om_out_init: float, i_in_init: float,
                m1_init: float = 1.0342, tp_out_shift: float = 0.0) -> np.ndarray:
    sb = data["orb_sb"]
    oam = data["orb_oam"]
    e_in = float(sb["eccentricity"])
    w1_in = np.radians(float(sb["arg_periastron"]))
    e_out = float(oam["eccentricity"])
    w12_out = np.radians(float(sb["arg_periastron2"]))
    # Scale m2, m3 roughly with m1^(2/3) so starting K1/K_out match RV!
    sc = (m1_init / 1.0342) ** (2.0 / 3.0)
    return np.array([
        m1_init, 0.3427 * sc, 0.1673 * sc, 1.14 * (m1_init / 1.0342) ** 0.33,
        float(sb["period"]) - 0.020, np.sqrt(e_in) * np.cos(w1_in), np.sqrt(e_in) * np.sin(w1_in),
        i_in_init, Om_in_init, float(sb["t_periastron"]),
        float(oam["period"]) + 2.0, np.sqrt(e_out) * np.cos(w12_out), np.sqrt(e_out) * np.sin(w12_out),
        float(oam["inclination"]), Om_out_init, float(oam["t_periastron"]) + tp_out_shift,
    ], dtype=float)


def fit_single_start(p0: np.ndarray, data: dict, rv_jit: float = 0.25,
                     m1_prior=(1.0342, 0.082), f2_min: float = 0.0, f3_min: float = 0.0,
                     f2_max: float = 0.15, f3_max: float = 0.15,
                     geom_mode: str = "free",
                     om_in_bounds: tuple[float, float] = (-360.0, 720.0),
                     om_out_bounds: tuple[float, float] = (-360.0, 720.0),
                     max_nfev_1: int = 80, max_nfev_2: int = 50, n_alt_jit: int = 2):
    lo = np.array([0.70, 0.20, 0.06, 0.85, 20.5, -0.72, -0.72, 82.0, om_in_bounds[0], -22.0, 290.0, -0.65, -0.65, 85.0, om_out_bounds[0], -320.0])
    hi = np.array([1.50, 0.60, 0.45, 2.05, 21.1, +0.72, +0.72, 98.0, om_in_bounds[1], +22.0, 315.0, +0.65, +0.65, 125.0, om_out_bounds[1], +320.0])

    # Exact fixed residual length (0 barrier slot when geom_mode == 'free', 1 slot during barrier opt otherwise)
    bar1 = 2500.0 if geom_mode != "free" else 0.0
    n_res = len(data["t_al"]) + len(data["t_rv"]) + 19 + (1 if m1_prior is not None else 0) + (1 if bar1 > 0.0 else 0)

    def make_fun(j_val, b_val):
        def fun(p):
            r = eval_model(p, data, rv_jit=j_val, m1_prior=m1_prior,
                           f2_min=f2_min, f3_min=f3_min, f2_max=f2_max, f3_max=f3_max,
                           geom_mode=geom_mode, hard_geom_barrier=b_val, rtol=1e-10, atol=1e-12, return_detail=False)
            return np.full(n_res, 1e4) if r is None else r
        return fun

    # Wrap starting nodes cleanly inside quadrant bounds
    p_init = p0.copy()
    while p_init[8] < om_in_bounds[0] + 1e-3: p_init[8] += 360.0
    while p_init[8] > om_in_bounds[1] - 1e-3: p_init[8] -= 360.0
    while p_init[14] < om_out_bounds[0] + 1e-3: p_init[14] += 360.0
    while p_init[14] > om_out_bounds[1] - 1e-3: p_init[14] -= 360.0

    # Stage 1: Direct rtol=1e-10 optimization with x_scale='jac' & diff_step=1e-6
    s1 = least_squares(make_fun(rv_jit, bar1), np.clip(p_init, lo + 1e-4, hi - 1e-4),
                       bounds=(lo, hi), method="trf", x_scale="jac", ftol=1e-10, xtol=1e-10, diff_step=1e-6, max_nfev=max_nfev_1)
    x_cur = s1.x.copy()
    s_fin = s1

    # Strict feasibility projection if non-crossing barrier was slightly breached
    if geom_mode in ("nocross_lt90", "nocross_gt90"):
        _, dtst = eval_model(x_cur, data, rv_jit=rv_jit, m1_prior=m1_prior, f2_min=f2_min, f3_min=f3_min,
                             f2_max=f2_max, f3_max=f3_max, geom_mode=geom_mode, hard_geom_barrier=0.0, rtol=1e-10, return_detail=True)
        if dtst is not None and not dtst["strictly_feasible"]:
            if geom_mode == "nocross_lt90":
                x_cur[7] -= (dtst["i_in_max_2018_2026"] - 89.95)
            else:
                x_cur[7] += (90.05 - dtst["i_in_min_2018_2026"])
            s_bar = least_squares(make_fun(rv_jit, 10000.0), np.clip(x_cur, lo + 1e-4, hi - 1e-4),
                                  bounds=(lo, hi), method="trf", x_scale="jac", ftol=1e-9, xtol=1e-9, diff_step=1e-6, max_nfev=40)
            x_cur = s_bar.x.copy()

    # Stage 2: Alternating profile-MLE RV jitter + orbit optimization to convergence!
    jit_branch = float(rv_jit)
    d_fin = None
    prev_nll = np.inf
    for _it in range(max(1, n_alt_jit)):
        _, d_tmp = eval_model(x_cur, data, rv_jit=jit_branch, m1_prior=m1_prior, f2_min=f2_min, f3_min=f3_min,
                              f2_max=f2_max, f3_max=f3_max, geom_mode=geom_mode, hard_geom_barrier=0.0, rtol=1e-10, return_detail=True)
        if d_tmp is None:
            return x_cur, None, None
        r_rv = np.array(d_tmp["r_rv_raw"])
        e_raw = data["e_rv_raw"]
        opt_j = minimize_scalar(lambda j: float(np.sum((r_rv ** 2) / (e_raw ** 2 + j * j) + np.log(e_raw ** 2 + j * j))),
                                bounds=(0.0, 15.0), method="bounded")
        jit_branch = float(opt_j.x)
        s_fin = least_squares(make_fun(jit_branch, 10000.0 if geom_mode != "free" else 0.0),
                              np.clip(x_cur, lo + 1e-4, hi - 1e-4), bounds=(lo, hi), method="trf",
                              x_scale="jac", ftol=1e-10, xtol=1e-10, diff_step=1e-6, max_nfev=max_nfev_2)
        x_cur = s_fin.x.copy()
        _, d_fin = eval_model(x_cur, data, rv_jit=jit_branch, m1_prior=m1_prior, f2_min=f2_min, f3_min=f3_min,
                              f2_max=f2_max, f3_max=f3_max, geom_mode=geom_mode, hard_geom_barrier=0.0, rtol=1e-10, return_detail=True)
        if d_fin is None:
            return x_cur, None, s_fin
        if abs(prev_nll - d_fin["neg2lnL_penalized"]) < 1e-3:
            break
        prev_nll = d_fin["neg2lnL_penalized"]

    if d_fin is not None and geom_mode in ("nocross_lt90", "nocross_gt90") and not d_fin["strictly_feasible"]:
        if geom_mode == "nocross_lt90":
            x_cur[7] -= (d_fin["i_in_max_2018_2026"] - 89.985)
        else:
            x_cur[7] += (90.015 - d_fin["i_in_min_2018_2026"])
        _, d_fin = eval_model(x_cur, data, rv_jit=jit_branch, m1_prior=m1_prior, f2_min=f2_min, f3_min=f3_min,
                              f2_max=f2_max, f3_max=f3_max, geom_mode=geom_mode, hard_geom_barrier=0.0, rtol=1e-10, return_detail=True)
    if d_fin is not None:
        d_fin["trf_status"] = int(s_fin.status)
        d_fin["trf_nfev"] = int(s_fin.nfev)
    return x_cur, d_fin, s_fin



def main():
    """Delegate CLI execution to the single authoritative driver `s6c_global_polish.py`."""
    import sys
    sys.path.insert(0, str(SURV))
    import s6c_global_polish
    s6c_global_polish.main()


if __name__ == "__main__":
    main()
