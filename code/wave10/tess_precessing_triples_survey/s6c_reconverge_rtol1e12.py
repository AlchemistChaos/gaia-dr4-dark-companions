#!/usr/bin/env python3
"""
Wave 12 P0 Re-Convergence at rtol=1e-12, atol=1e-14 & Honest Eclipse-Turnoff Forecast
for TIC 34040424 (TYC 6988-542-1 / Gaia DR4 2334050846881528576).

Directly resolves all Codex deep-audit P0 and P1 photodynamical findings:
  1. Multi-start rtol=1e-12, atol=1e-14 TRF convergence (ftol=1e-10, xtol=1e-12, gtol=1e-10,
     max_nfev=250; zero evaluation-cap hits) from the saved v1.5 vector, Codex-2's
     lower-objective trial vector, low-mass/high-mass/catalog/perturbed starts, plus
     parallel finite-difference step-size (1e-6, 1e-7, 1e-8) & 3-point central-difference
     stationarity polish and rtol=1e-13 tolerance check.
  2. Full rtol=1e-12, atol=1e-14 re-convergence of all 7 physical branch families with
     30,001-point dense inclination verification and alternating profile-MLE RV jitter.
  3. Genuine rtol=1e-12 re-optimization of all sensitivity cases (zero m1 prior from 3 starts,
     f2>=0.007, tighter f3<=0.05, all 80 AGIS AL transits, uncapped 180-deg-node luminous
     mirror) plus an explicit 1D profile-likelihood scan over fixed m1 in [0.85, 1.25] Msun.
  4. Honest eclipse-turnoff forecast separating geometric contact (b <= R1 + R2) from
     detectable flux loss (exact split-quadrature LD primary depth and uniform-disk occultation
     secondary depth + T14 duration), propagated across the m1 profile valley, alternative
     Claret radii, light-fraction priors, and a 250-draw covariance ensemble (both nominal
     and 1.5x cadence-covariance-inflated).
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time
import astropy.units as u
from scipy.optimize import brentq, least_squares, minimize_scalar

REPO = Path(__file__).resolve().parents[3]
SURV = REPO / "code/wave10/tess_precessing_triples_survey"
PKG = SURV / "tic34040424_package"
sys.path.insert(0, str(SURV))

import s6b_tic34040424_tpf_and_eclipses as s6b_mod
import s6c_tic34040424_photodyn_fit as s6c

# Codex-2 lower-objective counterexample vector (16-element eval_model order)
P_CODEX2 = np.array([
    1.0697565250284808, 0.34557961032185774, 0.16163854313953957, 1.1352654900608963,
    20.833574214168177, 0.01395394930595217, -0.5911710259428924, 88.89839864792371,
    233.01747887671917, -2.3555934413386037, 304.86089621762653, 0.11337749732745814,
    -0.37280092205158954, 104.97237494054909, 233.3862141201414, -115.99163140883431,
], dtype=float)

DIL_TESS = 1.0 / (1.0 + 0.00692 + 0.0065)  # 0.986754...
U1_FREE, U2_FREE = 0.382, 0.102
K_FREE = 0.29821
U1_CLARET, U2_CLARET = 0.30, 0.28
K_CLARET = 0.29682
SEC_FULL_DEPTH_PPT = 7.053

RTOL = 1e-12
ATOL = 1e-14

TARGET_COORD = SkyCoord(ra=358.817805 * u.deg, dec=-27.861579 * u.deg, frame="icrs")


def bary_tdb_to_topocentric_utc(jd_bary_tdb: float, lon_deg: float, lat_deg: float, height_m: float = 1000.0) -> str:
    """Invert barycentric light-travel time to approximate topocentric site arrival UTC."""
    loc = EarthLocation.from_geodetic(lon=lon_deg * u.deg, lat=lat_deg * u.deg, height=height_m * u.m)
    t_bary = Time(jd_bary_tdb, format="jd", scale="tdb")
    t_topo = t_bary - t_bary.light_travel_time(TARGET_COORD, kind="barycentric", location=loc)
    t_topo = t_bary - t_topo.light_travel_time(TARGET_COORD, kind="barycentric", location=loc)
    return t_topo.utc.iso[:19]


def scale_mass_seed(p_base: np.ndarray, m1_target: float) -> np.ndarray:
    p = p_base.copy()
    sc = m1_target / p[0]
    p[0] = m1_target
    p[1] *= sc ** (2.0 / 3.0)
    p[2] *= sc ** (2.0 / 3.0)
    p[3] *= sc ** (1.0 / 3.0)
    return p


def primary_depth_ppt(b_over_R1: float, k: float = K_FREE, u1: float = U1_FREE, u2: float = U2_FREE) -> float:
    if b_over_R1 >= 1.0 + k:
        return 0.0
    loss = float(s6b_mod.ld_transit_flux_loss(np.array([b_over_R1]), k, u1, u2)[0])
    return round(loss * DIL_TESS * 1000.0, 4)


def secondary_depth_ppt(b_over_R1: float, k: float = K_FREE) -> float:
    if b_over_R1 >= 1.0 + k:
        return 0.0
    frac = float(s6b_mod.secondary_occultation_frac(np.array([b_over_R1]), k)[0])
    return round(frac * SEC_FULL_DEPTH_PPT, 4)


def chord_duration_hr(b_rsun: float, R1: float, k: float, v_sky_rsun_d: float) -> float:
    Rsum = R1 * (1.0 + k)
    if b_rsun >= Rsum or v_sky_rsun_d <= 0.0:
        return 0.0
    half_chord = float(np.sqrt(max(0.0, Rsum * Rsum - b_rsun * b_rsun)))
    return round(2.0 * half_chord / v_sky_rsun_d * 24.0, 3)


def fit_trf_rtol1e12(
    p0: np.ndarray,
    data: dict,
    rv_jit: float = 1e-5,
    m1_prior: tuple[float, float] | None = (1.0342, 0.082),
    f2_min: float = 0.0,
    f3_min: float = 0.0,
    f2_max: float = 0.15,
    f3_max: float = 0.15,
    geom_mode: str = "cross_up",
    om_in_bounds: tuple[float, float] = (140.0, 320.0),
    om_out_bounds: tuple[float, float] = (140.0, 320.0),
    diff_step: float = 1e-7,
    jac_mode: str = "2-point",
    ftol: float = 1e-10,
    xtol: float = 1e-12,
    gtol: float = 1e-10,
    max_nfev: int = 250,
    alt_jit: bool = True,
    n_alt_jit: int = 3,
    fixed_m1: float | None = None,
    warm_start_1e10: bool = False,
):
    lo_full = np.array([0.70, 0.20, 0.06, 0.85, 20.5, -0.72, -0.72, 82.0, om_in_bounds[0], -22.0, 290.0, -0.65, -0.65, 85.0, om_out_bounds[0], -320.0])
    hi_full = np.array([1.50, 0.60, 0.45, 2.05, 21.1, +0.72, +0.72, 98.0, om_in_bounds[1], +22.0, 315.0, +0.65, +0.65, 125.0, om_out_bounds[1], +320.0])

    p_cur = p0.copy()
    while p_cur[8] < om_in_bounds[0] + 1e-3:
        p_cur[8] += 360.0
    while p_cur[8] > om_in_bounds[1] - 1e-3:
        p_cur[8] -= 360.0
    while p_cur[14] < om_out_bounds[0] + 1e-3:
        p_cur[14] += 360.0
    while p_cur[14] > om_out_bounds[1] - 1e-3:
        p_cur[14] -= 360.0
    if fixed_m1 is not None:
        p_cur[0] = fixed_m1

    bar_val = 10000.0 if geom_mode != "free" else 0.0
    n_res = len(data["t_al"]) + len(data["t_rv"]) + 19 + (1 if m1_prior is not None else 0) + (1 if bar_val > 0.0 else 0)

    def unpack(x_sub: np.ndarray) -> np.ndarray:
        if fixed_m1 is None:
            return x_sub
        p = np.empty(16, dtype=float)
        p[0] = fixed_m1
        p[1:] = x_sub
        return p

    lo = lo_full[1:] if fixed_m1 is not None else lo_full
    hi = hi_full[1:] if fixed_m1 is not None else hi_full

    # Optional coarse warm-start at rtol=1e-10 ONLY for far-away catalog seeds
    if warm_start_1e10:
        def fun_warm(x_sub):
            p = unpack(x_sub)
            r = s6c.eval_model(
                p, data, rv_jit=rv_jit, m1_prior=m1_prior,
                f2_min=f2_min, f3_min=f3_min, f2_max=f2_max, f3_max=f3_max,
                geom_mode=geom_mode, hard_geom_barrier=bar_val,
                rtol=1e-10, atol=1e-12, return_detail=False,
            )
            return np.full(n_res, 1e4) if r is None else r

        xw0 = np.clip(p_cur[1:] if fixed_m1 is not None else p_cur, lo + 1e-6, hi - 1e-6)
        sw = least_squares(
            fun_warm, xw0, bounds=(lo, hi), method="trf", x_scale="jac",
            ftol=1e-7, xtol=1e-8, gtol=1e-7, diff_step=1e-6, max_nfev=60,
        )
        p_cur = unpack(sw.x.copy())

    jit_cur = float(rv_jit)
    sol = None
    total_nfev = 0
    total_njev = 0
    iters = n_alt_jit if alt_jit else 1

    for _it in range(iters):
        def fun(x_sub):
            p = unpack(x_sub)
            r = s6c.eval_model(
                p, data, rv_jit=jit_cur, m1_prior=m1_prior,
                f2_min=f2_min, f3_min=f3_min, f2_max=f2_max, f3_max=f3_max,
                geom_mode=geom_mode, hard_geom_barrier=bar_val,
                rtol=RTOL, atol=ATOL, return_detail=False,
            )
            return np.full(n_res, 1e4) if r is None else r

        x0 = p_cur[1:] if fixed_m1 is not None else p_cur
        x0 = np.clip(x0, lo + 1e-6, hi - 1e-6)
        sol = least_squares(
            fun, x0, bounds=(lo, hi), method="trf", jac=jac_mode, x_scale="jac",
            ftol=ftol, xtol=xtol, gtol=gtol, diff_step=diff_step, max_nfev=max_nfev,
        )
        p_cur = unpack(sol.x.copy())
        total_nfev += int(sol.nfev)
        total_njev += int(sol.njev)

        _, det = s6c.eval_model(
            p_cur, data, rv_jit=jit_cur, m1_prior=m1_prior,
            f2_min=f2_min, f3_min=f3_min, f2_max=f2_max, f3_max=f3_max,
            geom_mode=geom_mode, hard_geom_barrier=0.0,
            rtol=RTOL, atol=ATOL, return_detail=True,
        )
        if det is None:
            return p_cur, None, sol

        if not alt_jit:
            break

        # Exact profile-MLE RV jitter check including j=0 boundary
        r_rv = np.array(det["r_rv_raw"])
        e_raw = data["e_rv_raw"]
        opt_j = minimize_scalar(
            lambda j: float(np.sum((r_rv ** 2) / (e_raw ** 2 + j * j) + np.log(e_raw ** 2 + j * j))),
            bounds=(0.0, 15.0), method="bounded", options={"xatol": 1e-7},
        )
        f0 = float(np.sum((r_rv ** 2) / (e_raw ** 2) + np.log(e_raw ** 2)))
        new_jit = 1e-5 if f0 <= float(opt_j.fun) + 1e-12 else max(1e-5, float(opt_j.x))

        # Break immediately if jitter did not change and TRF converged cleanly!
        if abs(new_jit - jit_cur) < 1e-5 and sol.status > 0:
            jit_cur = new_jit
            break
        jit_cur = new_jit

    _, det_fin = s6c.eval_model(
        p_cur, data, rv_jit=jit_cur, m1_prior=m1_prior,
        f2_min=f2_min, f3_min=f3_min, f2_max=f2_max, f3_max=f3_max,
        geom_mode=geom_mode, hard_geom_barrier=0.0,
        rtol=RTOL, atol=ATOL, return_detail=True,
    )
    if det_fin is not None and sol is not None:
        det_fin["trf_status"] = int(sol.status)
        det_fin["trf_message"] = str(sol.message)
        det_fin["trf_nfev"] = int(sol.nfev)
        det_fin["trf_njev"] = int(sol.njev)
        det_fin["trf_total_nfev"] = int(total_nfev)
        det_fin["trf_total_njev"] = int(total_njev)
        det_fin["trf_optimality"] = float(sol.optimality)
        det_fin["hit_nfev_cap"] = bool(sol.status == 0)
        det_fin["diff_step"] = float(diff_step)
        det_fin["jac_mode"] = jac_mode
        det_fin["rtol"] = float(RTOL)
        det_fin["atol"] = float(ATOL)
    return p_cur, det_fin, sol


def _worker_multistart(args):
    tag, p0, data, diff_step, warm = args
    t0 = time.time()
    x_opt, det, _ = fit_trf_rtol1e12(
        p0, data, rv_jit=1e-5, m1_prior=(1.0342, 0.082),
        geom_mode="cross_up", om_in_bounds=(140.0, 320.0), om_out_bounds=(140.0, 320.0),
        diff_step=diff_step, ftol=1e-10, xtol=1e-12, gtol=1e-10, max_nfev=250,
        alt_jit=True, n_alt_jit=3, warm_start_1e10=warm,
    )
    return tag, x_opt, det, time.time() - t0


def _worker_step_audit(args):
    label, ds, jmode, p0, data = args
    t0 = time.time()
    x_opt, det, _ = fit_trf_rtol1e12(
        p0, data, rv_jit=1e-5, m1_prior=(1.0342, 0.082),
        geom_mode="cross_up", om_in_bounds=(140.0, 320.0), om_out_bounds=(140.0, 320.0),
        diff_step=ds, jac_mode=jmode, ftol=1e-12, xtol=1e-12, gtol=1e-10, max_nfev=200,
        alt_jit=False,
    )
    return label, x_opt, det, time.time() - t0


def _worker_cd_col(args):
    j_idx, best_x, jit_ref, data = args
    h = 1e-6 * max(1.0, abs(best_x[j_idx]))
    xp = best_x.copy(); xp[j_idx] += h
    xm = best_x.copy(); xm[j_idx] -= h
    rp = s6c.eval_model(xp, data, rv_jit=jit_ref, m1_prior=(1.0342, 0.082), geom_mode="free", rtol=RTOL, atol=ATOL, return_detail=False)
    rm = s6c.eval_model(xm, data, rv_jit=jit_ref, m1_prior=(1.0342, 0.082), geom_mode="free", rtol=RTOL, atol=ATOL, return_detail=False)
    return j_idx, (rp - rm) / (2.0 * h)


def _worker_branch(args):
    bn, si, p0, gm, oib, oob, jit0, warm, data = args
    t0 = time.time()
    x_opt, det, _ = fit_trf_rtol1e12(
        p0, data, rv_jit=jit0, m1_prior=(1.0342, 0.082),
        geom_mode=gm, om_in_bounds=oib, om_out_bounds=oob,
        diff_step=1e-7, ftol=1e-10, xtol=1e-12, gtol=1e-10, max_nfev=200,
        alt_jit=True, n_alt_jit=3, warm_start_1e10=warm,
    )
    return bn, si, gm, oib, oob, x_opt, det, time.time() - t0


def _worker_sens(args):
    tag, p0, data, mp, f2m, f3m, f2max, f3max, oib, oob = args
    t0 = time.time()
    x_opt, det, _ = fit_trf_rtol1e12(
        p0, data, rv_jit=1e-5, m1_prior=mp,
        f2_min=f2m, f3_min=f3m, f2_max=f2max, f3_max=f3max,
        geom_mode="cross_up" if oib[0] > 0 else "free",
        om_in_bounds=oib, om_out_bounds=oob,
        diff_step=1e-7, ftol=1e-10, xtol=1e-12, gtol=1e-10, max_nfev=250,
        alt_jit=True, n_alt_jit=3,
    )
    return "sens", tag, x_opt, det, time.time() - t0


def _worker_m1_profile(args):
    m1_val, p_base, data = args
    t0 = time.time()
    p0 = scale_mass_seed(p_base, m1_val)
    x_opt, det, _ = fit_trf_rtol1e12(
        p0, data, rv_jit=1e-5, m1_prior=None,
        geom_mode="cross_up", om_in_bounds=(140.0, 320.0), om_out_bounds=(140.0, 320.0),
        diff_step=1e-7, ftol=1e-10, xtol=1e-12, gtol=1e-10, max_nfev=250,
        alt_jit=False, fixed_m1=m1_val,
    )
    return "prof", m1_val, x_opt, det, time.time() - t0


def _worker_stage_c(args):
    kind = args[0]
    if kind == "sens":
        return _worker_sens(args[1:])
    return _worker_m1_profile(args[1:])


def dense_inclination_check(params: np.ndarray, n_pts: int = 30001):
    t_lo = (2018.60 - 2017.5) * 365.25
    t_hi = (2026.70 - 2017.5) * 365.25
    ri = s6c.integrate_window(params, -10.0, t_hi + 20.0, rtol=RTOL, atol=ATOL)
    if ri is None:
        return None
    _, sol_f, _, _, _, _ = ri
    imin, imax, _, inc = s6c.eval_inclination_range(sol_f, t_lo, t_hi, n_pts=n_pts)
    return float(imin), float(imax), float(inc[0]), float(inc[-1])


def analyze_trajectory_forecast(
    params: np.ndarray,
    data: dict,
    k_rad: float = K_FREE,
    u1: float = U1_FREE,
    u2: float = U2_FREE,
    rtol: float = RTOL,
    atol: float = ATOL,
    full_schedule: bool = True,
) -> dict:
    t_b_yr = (2014.0 - 2017.5) * 365.25
    t_f_yr = (2035.5 - 2017.5) * 365.25
    ri = s6c.integrate_window(params, t_b_yr, t_f_yr, rtol=rtol, atol=atol)
    if ri is None:
        return {"ok": False}
    sol_b, sol_f, m1, m2, m3, R1 = ri
    mu_in = s6c.G_AU_MSUN_DAY * (m1 + m2)
    R_sum = R1 * (1.0 + k_rad)

    def hz_inner(tt: float) -> float:
        yy = sol_b.sol(tt) if tt < 0.0 else sol_f.sol(tt)
        r = yy[3:6] - yy[0:3]
        v = yy[12:15] - yy[9:12]
        return float(r[0] * v[1] - r[1] * v[0])

    t_scan = np.linspace((2023.5 - 2017.5) * 365.25, (2025.5 - 2017.5) * 365.25, 2001)
    hz_vals = np.array([hz_inner(float(tt)) for tt in t_scan])
    crossings_90 = []
    for ci_k in np.where(np.diff(np.sign(hz_vals)) != 0)[0]:
        t_root = brentq(hz_inner, float(t_scan[ci_k]), float(t_scan[ci_k + 1]), xtol=1e-10)
        jd_r = s6c.JD_J2017_5_TDB + t_root
        t_obj = Time(jd_r, format="jd", scale="tdb")
        crossings_90.append({
            "jyear_tdb": round(float(t_obj.jyear), 5),
            "jd_bary_tdb": round(float(jd_r), 5),
            "iso_bary_tdb": t_obj.iso[:19],
        })

    t_obs_p = np.array([x["t_d"] for x in data["tess_pri"]])
    c_obs_p = np.round((t_obs_p - t_obs_p[0]) / 20.8565)
    P_lin_p, T0_lin_p = np.polyfit(c_obs_p, t_obs_p, 1)

    t_obs_s = np.array([x["t_d"] for x in data["tess_sec"]])
    c_obs_s = np.round((t_obs_s - t_obs_s[0]) / 20.8647)
    P_lin_s, T0_lin_s = np.polyfit(c_obs_s, t_obs_s, 1)

    pri_sched = []
    k_start = int(np.floor(((2028.4 - 2017.5) * 365.25 - T0_lin_p) / P_lin_p))
    k_end = int(np.ceil(((2030.6 - 2017.5) * 365.25 - T0_lin_p) / P_lin_p))
    for kc in range(k_start, k_end + 1):
        cc = s6c.find_conjunction_near(sol_f, T0_lin_p + kc * P_lin_p, "PRI", m1, m2, search_hw=5.0)
        if cc is not None:
            jd_c = s6c.JD_J2017_5_TDB + cc[0]
            t_c = Time(jd_c, format="jd", scale="tdb")
            b_r1 = float(cc[1] / R1)
            b_rs = float(cc[1] / R_sum)
            dppt = primary_depth_ppt(b_r1, k=k_rad, u1=u1, u2=u2)
            dur_h = chord_duration_hr(float(cc[1]), R1, k_rad, float(cc[3]))
            entry = {
                "cycle_idx": int(kc),
                "jd_bary_tdb": round(float(jd_c), 5),
                "date_tdb": t_c.iso[:10],
                "iso_bary_tdb": t_c.iso[:19],
                "jyear_tdb": round(float(t_c.jyear), 4),
                "b_over_R1": round(b_r1, 5),
                "b_over_Rsum": round(b_rs, 5),
                "depth_ppt": dppt,
                "duration_T14_hr": dur_h,
                "eclipses_geom": bool(cc[1] <= R_sum),
                "det_1ppt": bool(dppt >= 1.0),
                "det_5ppt": bool(dppt >= 5.0),
                "det_10ppt": bool(dppt >= 10.0),
            }
            if full_schedule:
                entry["topocentric_utc"] = {
                    "lasilla": bary_tdb_to_topocentric_utc(float(jd_c), -70.73, -29.26, 2400.0),
                    "eastern_australia": bary_tdb_to_topocentric_utc(float(jd_c), 149.06, -31.27, 1165.0),
                }
            pri_sched.append(entry)

    sec_sched = []
    ks_start = int(np.floor(((2030.7 - 2017.5) * 365.25 - T0_lin_s) / P_lin_s))
    ks_end = int(np.ceil(((2032.5 - 2017.5) * 365.25 - T0_lin_s) / P_lin_s))
    for kc in range(ks_start, ks_end + 1):
        cc = s6c.find_conjunction_near(sol_f, T0_lin_s + kc * P_lin_s, "SEC", m1, m2, search_hw=5.0)
        if cc is not None:
            jd_c = s6c.JD_J2017_5_TDB + cc[0]
            t_c = Time(jd_c, format="jd", scale="tdb")
            b_r1 = float(cc[1] / R1)
            b_rs = float(cc[1] / R_sum)
            dppt = secondary_depth_ppt(b_r1, k=k_rad)
            dur_h = chord_duration_hr(float(cc[1]), R1, k_rad, float(cc[3]))
            entry = {
                "cycle_idx": int(kc),
                "jd_bary_tdb": round(float(jd_c), 5),
                "date_tdb": t_c.iso[:10],
                "iso_bary_tdb": t_c.iso[:19],
                "jyear_tdb": round(float(t_c.jyear), 4),
                "b_over_R1": round(b_r1, 5),
                "b_over_Rsum": round(b_rs, 5),
                "depth_ppt": dppt,
                "duration_T14_hr": dur_h,
                "eclipses_geom": bool(cc[1] <= R_sum),
                "det_0p5ppt": bool(dppt >= 0.5),
                "det_1ppt": bool(dppt >= 1.0),
                "det_2ppt": bool(dppt >= 2.0),
            }
            if full_schedule:
                entry["topocentric_utc"] = {
                    "lasilla": bary_tdb_to_topocentric_utc(float(jd_c), -70.73, -29.26, 2400.0),
                    "eastern_australia": bary_tdb_to_topocentric_utc(float(jd_c), 149.06, -31.27, 1165.0),
                }
            sec_sched.append(entry)

    def _last_matching(sched, key):
        hits = [x for x in sched if x[key]]
        return hits[-1]["date_tdb"] if hits else None

    def _first_miss_after_last(sched, key):
        idx = next((i for i in range(len(sched) - 1, -1, -1) if sched[i][key]), None)
        if idx is None or idx + 1 >= len(sched):
            return None
        return sched[idx + 1]["date_tdb"]

    def _has_intermittent(sched, key):
        fmiss = next((i for i, x in enumerate(sched) if not x[key]), None)
        lhit = next((i for i in range(len(sched) - 1, -1, -1) if sched[i][key]), None)
        return bool(fmiss is not None and lhit is not None and lhit > fmiss)

    def _by_cycle(sched, target_iso_tdb: str):
        """Match conjunction strictly by cycle index nearest target BJD_TDB (never drops UTC-midnight crossings)."""
        t_ref = Time(target_iso_tdb, format="iso", scale="tdb").jd
        if not sched:
            return None
        best_ev = min(sched, key=lambda x: abs(x["jd_bary_tdb"] - t_ref))
        return best_ev if abs(best_ev["jd_bary_tdb"] - t_ref) < 5.0 else None

    out = {
        "ok": True,
        "exact_brentq_90deg_crossings_2024": crossings_90,
        "instantaneous_90deg_crossings_2024": [x["jyear_tdb"] for x in crossings_90],
        "n_90deg_crossings_2024": len(crossings_90),
        "last_pri_geom_tdb": _last_matching(pri_sched, "eclipses_geom"),
        "first_pri_geom_miss_after_tdb": _first_miss_after_last(pri_sched, "eclipses_geom"),
        "has_intermittent_pri_geom": _has_intermittent(pri_sched, "eclipses_geom"),
        "last_pri_1ppt_tdb": _last_matching(pri_sched, "det_1ppt"),
        "last_pri_5ppt_tdb": _last_matching(pri_sched, "det_5ppt"),
        "last_pri_10ppt_tdb": _last_matching(pri_sched, "det_10ppt"),
        "pri_2028_12_10": _by_cycle(pri_sched, "2028-12-10 12:02"),
        "pri_2028_12_31": _by_cycle(pri_sched, "2028-12-31 08:58"),
        "last_sec_geom_tdb": _last_matching(sec_sched, "eclipses_geom"),
        "first_sec_geom_miss_after_tdb": _first_miss_after_last(sec_sched, "eclipses_geom"),
        "has_intermittent_sec_geom": _has_intermittent(sec_sched, "eclipses_geom"),
        "last_sec_0p5ppt_tdb": _last_matching(sec_sched, "det_0p5ppt"),
        "last_sec_1ppt_tdb": _last_matching(sec_sched, "det_1ppt"),
        "last_sec_2ppt_tdb": _last_matching(sec_sched, "det_2ppt"),
        "sec_2031_05_18": _by_cycle(sec_sched, "2031-05-18 04:20"),
        "sec_2031_06_08": _by_cycle(sec_sched, "2031-06-08 00:14"),
        "sec_2031_06_28": _by_cycle(sec_sched, "2031-06-28 20:17"),
    }

    if full_schedule:
        def direct_osc(t_d: float):
            yy = sol_b.sol(t_d) if t_d < 0.0 else sol_f.sol(t_d)
            a, ecc, inc, Om, w1 = s6c.cartesian_to_elements(yy[3:6] - yy[0:3], yy[12:15] - yy[9:12], mu_in)
            return float(ecc), float(w1), float(inc)

        t_s2_d = data["tess_pri"][0]["t_d"]
        t_s107_d = data["tess_pri"][-1]["t_d"]
        e_s2, w_s2, _ = direct_osc(t_s2_d)
        e_s107, w_s107, _ = direct_osc(t_s107_d)
        ts_span = np.linspace(t_s2_d, t_s107_d, 1001)
        ws_unw = np.degrees(np.unwrap(np.radians([direct_osc(float(tt))[1] for tt in ts_span])))
        dw_dyr = float((ws_unw[-1] - ws_unw[0]) / ((t_s107_d - t_s2_d) / 365.25))

        lhit_p = next((i for i in range(len(pri_sched) - 1, -1, -1) if pri_sched[i]["eclipses_geom"]), None)
        n_consec_p = len(pri_sched) - (lhit_p + 1) if lhit_p is not None else 0

        out.update({
            "n_consecutive_pri_geom_misses_after_last": n_consec_p,
            "pri_turnoff_conjunction_schedule": pri_sched,
            "sec_turnoff_conjunction_schedule": sec_sched,
            "e_in_s2_direct": round(e_s2, 5),
            "e_in_s107_direct": round(e_s107, 5),
            "delta_e_in_s2_to_s107_direct": round(e_s107 - e_s2, 5),
            "w1_in_s2_direct_deg": round(w_s2 % 360.0, 3),
            "w1_in_s107_direct_deg": round(w_s107 % 360.0, 3),
            "mean_dw1_dt_s2_to_s107_deg_per_yr": round(dw_dyr, 3),
        })
    return out


def compute_10eclipse_timing_chi2(params: np.ndarray, data: dict, rtol: float = 1e-11, atol: float = 1e-13) -> float | None:
    """Compute sum of squared standardized timing residuals across the 10 observed TESS eclipses."""
    t_max = float(max(x["t_d"] for x in data["tess_pri"]) + 20.0)
    ri = s6c.integrate_window(params, -10.0, t_max, rtol=rtol, atol=atol)
    if ri is None:
        return None
    _, sol_f, m1, m2, _, _ = ri
    chi2_t = 0.0
    for obs in data["tess_pri"]:
        c = s6c.find_conjunction_near(sol_f, obs["t_d"], "PRI", m1, m2, search_hw=8.5)
        if c is None:
            return None
        chi2_t += ((obs["t_d"] - c[0]) / obs["sig_t"]) ** 2
    for obs in data["tess_sec"]:
        c = s6c.find_conjunction_near(sol_f, obs["t_d"], "SEC", m1, m2, search_hw=8.5)
        if c is None:
            return None
        chi2_t += ((obs["t_d"] - c[0]) / obs["sig_t"]) ** 2
    return float(chi2_t)


def _worker_mc_draw(args):
    p_draw, k_draw, u1_d, u2_d, data = args
    fc = analyze_trajectory_forecast(
        p_draw, data, k_rad=k_draw, u1=u1_d, u2=u2_d,
        rtol=1e-11, atol=1e-13, full_schedule=False,
    )
    if fc.get("ok"):
        fc["timing_chi2_10obs"] = compute_10eclipse_timing_chi2(p_draw, data, rtol=1e-11, atol=1e-13)
    return fc


def summarize_mc(fcs: list[dict]) -> dict:
    """Summarize uncalibrated local linear-Gaussian perturbation draws (NOT calibrated
    posterior probabilities: local Gaussian draws depart from the curved 10-eclipse
    timing manifold; retained strictly as diagnostic perturbation experiments)."""
    ok_fcs = [f for f in fcs if f.get("ok")]
    n = len(ok_fcs)
    t_chi2s = np.array([f["timing_chi2_10obs"] for f in ok_fcs if f.get("timing_chi2_10obs") is not None], dtype=float)

    def count_dates(key):
        counts = {}
        for f in ok_fcs:
            d = str(f.get(key))
            counts[d] = counts.get(d, 0) + 1
        return {k: {"count": v, "frac": round(v / n, 4)} for k, v in sorted(counts.items())}

    def date_event_stats(ev_key):
        bs = [f[ev_key]["b_over_Rsum"] for f in ok_fcs if f.get(ev_key) is not None]
        ds = [f[ev_key]["depth_ppt"] for f in ok_fcs if f.get(ev_key) is not None]
        if not bs:
            return {"n_matched": 0, "n_total": int(n)}
        bs = np.array(bs)
        ds = np.array(ds)
        return {
            "n_matched": int(len(bs)),
            "n_total": int(n),
            "b_over_Rsum_p05_p50_p95": [round(float(np.percentile(bs, q)), 4) for q in (5, 50, 95)],
            "depth_ppt_p05_p50_p95": [round(float(np.percentile(ds, q)), 3) for q in (5, 50, 95)],
            "n_geom_eclipse": int(np.sum(bs <= 1.0)),
            "frac_geom_eclipse": round(float(np.mean(bs <= 1.0)), 4),
            "n_ge_0p5ppt": int(np.sum(ds >= 0.5)),
            "frac_ge_0p5ppt": round(float(np.mean(ds >= 0.5)), 4),
            "n_ge_1ppt": int(np.sum(ds >= 1.0)),
            "frac_ge_1ppt": round(float(np.mean(ds >= 1.0)), 4),
            "n_ge_2ppt": int(np.sum(ds >= 2.0)),
            "frac_ge_2ppt": round(float(np.mean(ds >= 2.0)), 4),
            "n_ge_5ppt": int(np.sum(ds >= 5.0)),
            "frac_ge_5ppt": round(float(np.mean(ds >= 5.0)), 4),
        }

    c_counts = {}
    first_roots, last_roots = [], []
    for f in ok_fcs:
        nc = int(f["n_90deg_crossings_2024"])
        c_counts[str(nc)] = c_counts.get(str(nc), 0) + 1
        rs = f["instantaneous_90deg_crossings_2024"]
        if rs:
            first_roots.append(min(rs))
            last_roots.append(max(rs))

    return {
        "calibration_status": "uncalibrated_local_gaussian_perturbation_diagnostic_only",
        "n_valid_draws": n,
        "timing_chi2_10obs_median": round(float(np.median(t_chi2s)), 2) if len(t_chi2s) else None,
        "timing_chi2_10obs_p05_p50_p95": [round(float(np.percentile(t_chi2s, q)), 2) for q in (5, 50, 95)] if len(t_chi2s) else [],
        "n_timing_chi2_gt_86p59": int(np.sum(t_chi2s > 86.59)) if len(t_chi2s) else 0,
        "n_timing_chi2_gt_100": int(np.sum(t_chi2s > 100.0)) if len(t_chi2s) else 0,
        "n_90deg_crossings_2024_dist": c_counts,
        "first_90deg_root_p05_p50_p95": [round(float(np.percentile(first_roots, q)), 5) for q in (5, 50, 95)] if first_roots else [],
        "last_90deg_root_p05_p50_p95": [round(float(np.percentile(last_roots, q)), 5) for q in (5, 50, 95)] if last_roots else [],
        "last_pri_geom_tdb_dist": count_dates("last_pri_geom_tdb"),
        "last_pri_1ppt_tdb_dist": count_dates("last_pri_1ppt_tdb"),
        "last_pri_5ppt_tdb_dist": count_dates("last_pri_5ppt_tdb"),
        "last_pri_10ppt_tdb_dist": count_dates("last_pri_10ppt_tdb"),
        "pri_2028_12_10_stats": date_event_stats("pri_2028_12_10"),
        "pri_2028_12_31_stats": date_event_stats("pri_2028_12_31"),
        "last_sec_geom_tdb_dist": count_dates("last_sec_geom_tdb"),
        "last_sec_0p5ppt_tdb_dist": count_dates("last_sec_0p5ppt_tdb"),
        "last_sec_1ppt_tdb_dist": count_dates("last_sec_1ppt_tdb"),
        "last_sec_2ppt_tdb_dist": count_dates("last_sec_2ppt_tdb"),
        "sec_2031_05_18_stats": date_event_stats("sec_2031_05_18"),
        "sec_2031_06_08_stats": date_event_stats("sec_2031_06_08"),
        "sec_2031_06_28_stats": date_event_stats("sec_2031_06_28"),
    }


def main():
    t0 = time.time()
    n_cpu = min(16, max(1, (os.cpu_count() or 4) - 2))
    print(f"=== TIC 34040424 Wave 12 P0 Re-Convergence at rtol={RTOL:.0e}, atol={ATOL:.0e} ({n_cpu} CPUs) ===", flush=True)

    data = s6c.load_all_data(use_all_agis_al=False)
    data_80 = s6c.load_all_data(use_all_agis_al=True)
    prev_json = json.loads((PKG / "s6c_photodyn_fit.json").read_text())

    p_saved = np.array(prev_json["best_fit"]["p_vec_float64"], dtype=float)
    p_low_saved = np.array(prev_json["sensitivity_checks"]["m1_gauss_prior_0p952_pm0p005"]["p_vec_float64"], dtype=float)
    Om_in0 = float(data["orb_oam"]["pos_ascending_node2"])
    Om_out0 = float(data["orb_oam"]["pos_ascending_node"])

    # -------------------------------------------------------------------------
    # STAGE A: Multi-start rtol=1e-12 convergence of M3_pro_cross_lt90
    # -------------------------------------------------------------------------
    p_pert = P_CODEX2.copy()
    p_pert[5] += 0.002; p_pert[6] -= 0.004; p_pert[8] += 0.5
    p_pert[11] += 0.008; p_pert[14] -= 0.4; p_pert[15] += 1.2

    ms_jobs = [
        ("start_saved_1p109", p_saved, data, 1e-7, False),
        ("start_codex2_1p070", P_CODEX2, data, 1e-7, False),
        ("start_lowmass_0p952", p_low_saved, data, 1e-7, False),
        ("start_catalog_1p034", s6c.init_params(data, Om_in0 + 182.4, Om_out0 + 179.2, 88.8, m1_init=1.0342, tp_out_shift=-2.5), data, 1e-7, True),
        ("start_highmass_1p18", scale_mass_seed(P_CODEX2, 1.18), data, 1e-7, False),
        ("start_lowmass_0p90", scale_mass_seed(p_low_saved, 0.90), data, 1e-7, False),
        ("start_perturbed_ecc", p_pert, data, 1e-7, False),
        ("start_codex2_step1e6", P_CODEX2, data, 1e-6, False),
    ]
    print(f"\n[Stage A] Running {len(ms_jobs)} multi-start rtol=1e-12 optimizations (streaming)...", flush=True)
    ms_records = {}
    best_x = None
    best_det = None
    best_tag = None
    with Pool(processes=min(n_cpu, len(ms_jobs))) as pool:
        for tag, xo, det, dt in pool.imap_unordered(_worker_multistart, ms_jobs):
            if det is None:
                ms_records[tag] = {"status": "failed", "elapsed_s": round(dt, 1)}
                print(f"  [{tag:22s}] FAILED ({dt:.1f}s)", flush=True)
                continue
            rec = {
                "status": det["trf_status"],
                "hit_nfev_cap": det["hit_nfev_cap"],
                "nfev": det["trf_nfev"],
                "total_nfev": det["trf_total_nfev"],
                "optimality": det["trf_optimality"],
                "diff_step": det["diff_step"],
                "chi2_data": det["chi2_data"],
                "chi2_prior": det["chi2_prior"],
                "neg2lnL_data_only": det["neg2lnL_data_only"],
                "neg2lnL_penalized": det["neg2lnL_penalized"],
                "rv_jit_kms": det["rv_jit_kms"],
                "pri_rms_min": det["pri_rms_min"],
                "sec_rms_min": det["sec_rms_min"],
                "m1": det["params_dict"]["m1"],
                "m2": det["params_dict"]["m2"],
                "m3": det["params_dict"]["m3"],
                "R1_rsun": det["params_dict"]["R1_rsun"],
                "i_mut_deg": det["i_mut_deg"],
                "elapsed_s": round(dt, 1),
                "p_vec_float64": det["p_vec_float64"],
            }
            ms_records[tag] = rec
            print(f"  [{tag:22s}] st={det['trf_status']} cap={det['hit_nfev_cap']} nfev={det['trf_total_nfev']:3d} opt={det['trf_optimality']:.2e} | chi2_d={det['chi2_data']:.5f} pen={det['neg2lnL_penalized']:.5f} data={det['neg2lnL_data_only']:.5f} | m1={det['params_dict']['m1']:.4f} i_mut={det['i_mut_deg']:.3f} priRMS={det['pri_rms_min']:.3f}m ({dt:.1f}s)", flush=True)
            if det["strictly_feasible"] and (best_det is None or det["neg2lnL_penalized"] < best_det["neg2lnL_penalized"]):
                best_x = xo.copy()
                best_det = det
                best_tag = tag

    # Stage A2: Parallel step-size & 3-point central-difference polish audit
    print(f"\n[Stage A2] Parallel step-size & 3-point central-diff audit from `{best_tag}`...", flush=True)
    step_jobs = [
        ("2pt_step_1e-6", 1e-6, "2-point", best_x, data),
        ("2pt_step_1e-7", 1e-7, "2-point", best_x, data),
        ("2pt_step_1e-8", 1e-8, "2-point", best_x, data),
        ("3pt_step_1e-6", 1e-6, "3-point", best_x, data),
    ]
    step_audit = {}
    with Pool(processes=len(step_jobs)) as pool:
        for lbl, xs, d_s, dt in pool.imap_unordered(_worker_step_audit, step_jobs):
            step_audit[lbl] = {
                "status": d_s["trf_status"],
                "message": d_s["trf_message"],
                "hit_nfev_cap": d_s["hit_nfev_cap"],
                "nfev": d_s["trf_nfev"],
                "optimality": d_s["trf_optimality"],
                "chi2_data": d_s["chi2_data"],
                "neg2lnL_penalized": d_s["neg2lnL_penalized"],
                "neg2lnL_data_only": d_s["neg2lnL_data_only"],
                "m1": d_s["params_dict"]["m1"],
                "max_abs_dx_vs_winner": float(np.max(np.abs(xs - best_x))),
                "pri_rms_min": d_s["pri_rms_min"],
                "elapsed_s": round(dt, 1),
            }
            print(f"  [{lbl:14s}] st={d_s['trf_status']} nfev={d_s['trf_nfev']:3d} opt={d_s['trf_optimality']:.2e} chi2_d={d_s['chi2_data']:.5f} pen={d_s['neg2lnL_penalized']:.5f} m1={d_s['params_dict']['m1']:.5f} max|dx|={np.max(np.abs(xs-best_x)):.3e} ({dt:.1f}s)", flush=True)
            if d_s["strictly_feasible"] and d_s["neg2lnL_penalized"] < best_det["neg2lnL_penalized"]:
                best_x = xs.copy()
                best_det = d_s

    _, det_jit0 = s6c.eval_model(best_x, data, rv_jit=0.0, geom_mode="cross_up", rtol=RTOL, atol=ATOL, return_detail=True)
    jit_ref = float(best_det["rv_jit_kms"])

    tol_ver = {}
    for rt, at, lbl in [(1e-10, 1e-12, "1e-10"), (1e-11, 1e-13, "1e-11"), (1e-12, 1e-14, "1e-12"), (1e-13, 1e-15, "1e-13")]:
        _, dtol = s6c.eval_model(best_x, data, rv_jit=jit_ref, geom_mode="cross_up", rtol=rt, atol=at, return_detail=True)
        tol_ver[lbl] = {
            "chi2_data": dtol["chi2_data"],
            "neg2lnL_penalized": dtol["neg2lnL_penalized"],
            "neg2lnL_data_only": dtol["neg2lnL_data_only"],
            "pri_rms_min": dtol["pri_rms_min"],
            "sec_rms_min": dtol["sec_rms_min"],
            "s107_pri_obs_minus_pred_min": dtol["pri_pred"][-1]["dt_obs_minus_pred_min"],
        }
    print(f"  [Tol Verify] 1e-10={tol_ver['1e-10']['chi2_data']:.5f}, 1e-11={tol_ver['1e-11']['chi2_data']:.5f}, 1e-12={tol_ver['1e-12']['chi2_data']:.5f}, 1e-13={tol_ver['1e-13']['chi2_data']:.5f}", flush=True)
    print(f"  [RV jit=0 vs 1e-5] pen(0.0)={det_jit0['neg2lnL_penalized']:.6f} vs pen(1e-5)={best_det['neg2lnL_penalized']:.6f}", flush=True)

    # Parallel central-difference Jacobian (16 columns across 16 CPUs!)
    r0_free, _ = s6c.eval_model(best_x, data, rv_jit=jit_ref, m1_prior=(1.0342, 0.082), geom_mode="free", rtol=RTOL, atol=ATOL, return_detail=True)
    J_cd = np.zeros((len(r0_free), 16), dtype=float)
    with Pool(processes=n_cpu) as pool:
        for j_idx, col in pool.map(_worker_cd_col, [(j, best_x, jit_ref, data) for j in range(16)]):
            J_cd[:, j_idx] = col
    grad_cd = J_cd.T @ r0_free
    col_norms = np.linalg.norm(J_cd, axis=0)
    scaled_grad = np.abs(grad_cd) / np.maximum(col_norms, 1e-30)
    JTJ = J_cd.T @ J_cd
    eigvals = np.linalg.eigvalsh(JTJ)
    cov = np.linalg.inv(JTJ) * max(1.0, best_det["red_chi2_nominal"])
    se = np.sqrt(np.maximum(np.diag(cov), 0.0))
    print(f"  [Central-Diff Stationarity] ||g||_inf={float(np.max(np.abs(grad_cd))):.3e}, max(|g_j|/||J_j||)={float(np.max(scaled_grad)):.3e}, min_eig(JTJ)={float(eigvals[0]):.3e}", flush=True)

    rng = np.random.default_rng(34040424)
    draws_lin = rng.multivariate_normal(best_x, cov, size=2000)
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

    # -------------------------------------------------------------------------
    # STAGE B: Re-converge all 6 rival physical branch families at rtol=1e-12
    # -------------------------------------------------------------------------
    print("\n[Stage B] Re-converging all 6 rival branch families at rtol=1e-12 (streaming)...", flush=True)
    prev_br = prev_json["all_branch_comparison"]
    x_m0_from_best = best_x.copy()
    x_m0_from_best[8] = (x_m0_from_best[8] - 180.0) % 360.0
    x_m0_from_best[14] = (x_m0_from_best[14] - 180.0) % 360.0

    rival_jobs = [
        ("M3_pro_nocross_gt90", 0, np.array(prev_br["M3_pro_nocross_gt90"]["p_vec_float64"]), "nocross_gt90", (140.0, 320.0), (140.0, 320.0), prev_br["M3_pro_nocross_gt90"]["rv_jit_kms"], False),
        ("M3_pro_nocross_gt90", 1, s6c.init_params(data, Om_in0 + 173.0, Om_out0 + 179.0, 91.6, m1_init=1.05, tp_out_shift=-3.0), "nocross_gt90", (140.0, 320.0), (140.0, 320.0), 0.45, True),
        ("M0_pro_nominal", 0, np.array(prev_br["M0_pro_nominal"]["p_vec_float64"]), "free", (-40.0, 140.0), (-40.0, 140.0), prev_br["M0_pro_nominal"]["rv_jit_kms"], False),
        ("M0_pro_nominal", 1, x_m0_from_best, "free", (-40.0, 140.0), (-40.0, 140.0), 0.40, False),
        ("M3_pro_nocross_lt90", 0, np.array(prev_br["M3_pro_nocross_lt90"]["p_vec_float64"]), "nocross_lt90", (140.0, 320.0), (140.0, 320.0), prev_br["M3_pro_nocross_lt90"]["rv_jit_kms"], False),
        ("M3_pro_cross_gt90", 0, np.array(prev_br["M3_pro_cross_gt90"]["p_vec_float64"]), "cross_down", (140.0, 320.0), (140.0, 320.0), prev_br["M3_pro_cross_gt90"]["rv_jit_kms"], False),
        ("M2_ret_flip_out", 0, np.array(prev_br["M2_ret_flip_out"]["p_vec_float64"]), "free", (-40.0, 140.0), (140.0, 320.0), prev_br["M2_ret_flip_out"]["rv_jit_kms"], False),
        ("M1_ret_flip_in", 0, np.array(prev_br["M1_ret_flip_in"]["p_vec_float64"]), "free", (140.0, 320.0), (-40.0, 140.0), prev_br["M1_ret_flip_in"]["rv_jit_kms"], False),
    ]
    best_by_branch = {"M3_pro_cross_lt90": (best_x.copy(), best_det, "cross_up")}
    with Pool(processes=min(n_cpu, len(rival_jobs))) as pool:
        for bn, si, gm, oib, oob, xo, det, dt in pool.imap_unordered(_worker_branch, [(bn, si, p0, gm, oib, oob, j0, w, data) for bn, si, p0, gm, oib, oob, j0, w in rival_jobs]):
            if det is None:
                continue
            print(f"  [rival {bn}#{si}] st={det['trf_status']} cap={det['hit_nfev_cap']} feas={det['strictly_feasible']} jit={det['rv_jit_kms']:.3f} pen={det['neg2lnL_penalized']:.2f} ({dt:.1f}s)", flush=True)
            if (bn.startswith("M1_") or bn.startswith("M2_")) and det["i_mut_deg"] < 90.0:
                continue
            if (not bn.startswith("M1_") and not bn.startswith("M2_")) and det["i_mut_deg"] >= 90.0:
                continue
            if gm != "free" and not det["strictly_feasible"]:
                continue
            prev_b = best_by_branch.get(bn)
            if prev_b is None or det["neg2lnL_penalized"] < prev_b[1]["neg2lnL_penalized"]:
                best_by_branch[bn] = (xo.copy(), det, gm)

    branch_table = {}
    for bn in ["M3_pro_cross_lt90", "M3_pro_nocross_gt90", "M0_pro_nominal",
               "M3_pro_nocross_lt90", "M3_pro_cross_gt90", "M2_ret_flip_out", "M1_ret_flip_in"]:
        xb, db, gm = best_by_branch[bn]
        d_inc = dense_inclination_check(xb, n_pts=30001)
        _, d_fix = s6c.eval_model(xb, data, rv_jit=jit_ref, geom_mode=gm, rtol=RTOL, atol=ATOL, return_detail=True)
        dbc = {k: v for k, v in db.items() if k != "r_rv_raw"}
        dbc["dense_30001pt_i_min_2018_2026"] = round(d_inc[0], 4)
        dbc["dense_30001pt_i_max_2018_2026"] = round(d_inc[1], 4)
        dbc["dense_30001pt_i_start_2018p60"] = round(d_inc[2], 4)
        dbc["dense_30001pt_i_end_2026p70"] = round(d_inc[3], 4)
        if gm == "nocross_gt90":
            dbc["dense_strictly_feasible"] = bool(d_inc[0] > 90.0)
        elif gm == "nocross_lt90":
            dbc["dense_strictly_feasible"] = bool(d_inc[1] < 90.0)
        elif gm == "cross_up":
            dbc["dense_strictly_feasible"] = bool(d_inc[2] < 90.0 and d_inc[3] > 90.0)
        elif gm == "cross_down":
            dbc["dense_strictly_feasible"] = bool(d_inc[2] > 90.0 and d_inc[3] < 90.0)
        else:
            dbc["dense_strictly_feasible"] = True
        dbc["chi2_data_at_ref_jit"] = d_fix["chi2_data"]
        dbc["delta_chi2_data_vs_best_at_ref_jit"] = round(d_fix["chi2_data"] - best_det["chi2_data"], 3)
        dbc["delta_neg2lnL_data_only_vs_best"] = round(db["neg2lnL_data_only"] - best_det["neg2lnL_data_only"], 3)
        dbc["delta_neg2lnL_penalized_vs_best"] = round(db["neg2lnL_penalized"] - best_det["neg2lnL_penalized"], 3)
        branch_table[bn] = dbc
        print(f"  [TABLE {bn:20s}] st={db['trf_status']} dFeas={dbc['dense_strictly_feasible']} i=[{d_inc[0]:.2f},{d_inc[1]:.2f}] jit={db['rv_jit_kms']:.3f} | data={db['neg2lnL_data_only']:.2f} (Δ={dbc['delta_neg2lnL_data_only_vs_best']:+.2f}) | pen={db['neg2lnL_penalized']:.2f} (Δ={dbc['delta_neg2lnL_penalized_vs_best']:+.2f}) | chi2_d={db['chi2_data']:.2f}/{d_fix['chi2_data']:.2f}", flush=True)

    # -------------------------------------------------------------------------
    # STAGE C: Genuinely re-optimized sensitivity checks + 1D m1 profile scan
    # -------------------------------------------------------------------------
    print("\n[Stage C] Running 7 re-optimized sensitivity cases & 10-point 1D m1 profile scan at rtol=1e-12...", flush=True)
    x_lum0 = best_x.copy()
    x_lum0[8] = (x_lum0[8] - 180.0) % 360.0
    x_lum0[14] = (x_lum0[14] - 180.0) % 360.0

    stage_c_jobs = [
        ("sens", "m1_no_prior_from_best", best_x, data, None, 0.0, 0.0, 0.15, 0.15, (140.0, 320.0), (140.0, 320.0)),
        ("sens", "m1_no_prior_from_0p95", scale_mass_seed(best_x, 0.95), data, None, 0.0, 0.0, 0.15, 0.15, (140.0, 320.0), (140.0, 320.0)),
        ("sens", "m1_no_prior_from_1p20", scale_mass_seed(best_x, 1.20), data, None, 0.0, 0.0, 0.15, 0.15, (140.0, 320.0), (140.0, 320.0)),
        ("sens", "f2_ge_0p007_reopt", best_x, data, (1.0342, 0.082), 0.007, 0.0, 0.15, 0.15, (140.0, 320.0), (140.0, 320.0)),
        ("sens", "f2_ge_0p007_f3_le_0p05", best_x, data, (1.0342, 0.082), 0.007, 0.0, 0.15, 0.05, (140.0, 320.0), (140.0, 320.0)),
        ("sens", "al_80_agis_reopt", best_x, data_80, (1.0342, 0.082), 0.0, 0.0, 0.15, 0.15, (140.0, 320.0), (140.0, 320.0)),
        ("sens", "uncapped_180deg_luminous_reopt", x_lum0, data, (1.0342, 0.082), 0.0, 0.0, 1.0, 1.0, (-40.0, 140.0), (-40.0, 140.0)),
    ]
    m1_grid = [0.85, 0.90, 0.95, 1.00, 1.0342, 1.063, 1.11, 1.15, 1.20, 1.25]
    for m1v in m1_grid:
        stage_c_jobs.append(("prof", m1v, best_x, data))

    sens_raw = {}
    prof_raw = {}
    with Pool(processes=n_cpu) as pool:
        for kind, key, xs, ds, dt in pool.imap_unordered(_worker_stage_c, stage_c_jobs):
            if ds is None:
                continue
            if kind == "sens":
                sens_raw[key] = (xs, ds, dt)
                print(f"  [Sens {key:30s}] st={ds['trf_status']} cap={ds['hit_nfev_cap']} chi2_d={ds['chi2_data']:.4f} pen={ds['neg2lnL_penalized']:.4f} m1={ds['params_dict']['m1']:.4f} i_mut={ds['i_mut_deg']:.2f} ({dt:.1f}s)", flush=True)
            else:
                prof_raw[key] = (xs, ds, dt)
                print(f"  [Prof m1={key:6.4f}] st={ds['trf_status']} cap={ds['hit_nfev_cap']} chi2_d={ds['chi2_data']:.4f} m2={ds['params_dict']['m2']:.4f} m3={ds['params_dict']['m3']:.4f} R1={ds['params_dict']['R1_rsun']:.4f} i_mut={ds['i_mut_deg']:.2f} ({dt:.1f}s)", flush=True)

    sens_dict = {}
    for tag, (xs, ds, dt) in sens_raw.items():
        fc_s = analyze_trajectory_forecast(xs, data, rtol=RTOL, atol=ATOL, full_schedule=False)
        sens_dict[tag] = {
            "trf_status": ds["trf_status"],
            "hit_nfev_cap": ds["hit_nfev_cap"],
            "trf_total_nfev": ds["trf_total_nfev"],
            "trf_optimality": ds["trf_optimality"],
            "chi2_data": ds["chi2_data"],
            "chi2_prior": ds["chi2_prior"],
            "neg2lnL_data_only": ds["neg2lnL_data_only"],
            "neg2lnL_penalized": ds["neg2lnL_penalized"],
            "rv_jit_kms": ds["rv_jit_kms"],
            "pri_rms_min": ds["pri_rms_min"],
            "sec_rms_min": ds["sec_rms_min"],
            "f1_f2_f3": [ds["f1_phys"], ds["f2_phys"], ds["f3_phys"]],
            "i_mut_deg": ds["i_mut_deg"],
            "params": ds["params_dict"],
            "p_vec_float64": ds["p_vec_float64"],
            "max_abs_dx_vs_best": float(np.max(np.abs(xs - best_x))),
            "forecast": fc_s,
            "elapsed_s": round(dt, 1),
        }

    _, d_f2_fixed = s6c.eval_model(best_x, data, rv_jit=jit_ref, f2_min=0.007, f3_min=0.0, f2_max=0.15, f3_max=0.15, rtol=RTOL, atol=ATOL, return_detail=True)
    _, d_lum_fixed = s6c.eval_model(x_lum0, data, rv_jit=jit_ref, f2_min=0.0, f3_min=0.0, f2_max=1.0, f3_max=1.0, rtol=RTOL, atol=ATOL, return_detail=True)

    noprior_best_tag = min(["m1_no_prior_from_best", "m1_no_prior_from_0p95", "m1_no_prior_from_1p20"],
                           key=lambda k: sens_dict[k]["chi2_data"])
    chi2_data_min_unpen = sens_dict[noprior_best_tag]["chi2_data"]

    m1_profile = []
    for m1v in m1_grid:
        xs, ds, dt = prof_raw[m1v]
        fc_p = analyze_trajectory_forecast(xs, data, rtol=RTOL, atol=ATOL, full_schedule=False)
        chi2_pr = ((m1v - 1.0342) / 0.082) ** 2
        row = {
            "m1_fixed": m1v,
            "trf_status": ds["trf_status"],
            "hit_nfev_cap": ds["hit_nfev_cap"],
            "chi2_data": ds["chi2_data"],
            "delta_chi2_data_vs_unpen_min": round(ds["chi2_data"] - chi2_data_min_unpen, 4),
            "chi2_prior_gauss": round(chi2_pr, 4),
            "neg2lnL_penalized_equiv": round(ds["neg2lnL_data_only"] + chi2_pr, 4),
            "delta_pen_vs_best": round(ds["neg2lnL_data_only"] + chi2_pr - best_det["neg2lnL_penalized"], 4),
            "m2": ds["params_dict"]["m2"],
            "m3": ds["params_dict"]["m3"],
            "R1_rsun": ds["params_dict"]["R1_rsun"],
            "R2_rsun": ds["params_dict"]["R2_rsun"],
            "i_mut_deg": ds["i_mut_deg"],
            "f1_f2_f3": [ds["f1_phys"], ds["f2_phys"], ds["f3_phys"]],
            "pri_rms_min": ds["pri_rms_min"],
            "sec_rms_min": ds["sec_rms_min"],
            "last_pri_geom_tdb": fc_p["last_pri_geom_tdb"],
            "last_pri_1ppt_tdb": fc_p["last_pri_1ppt_tdb"],
            "last_pri_5ppt_tdb": fc_p["last_pri_5ppt_tdb"],
            "pri_2028_12_10": fc_p["pri_2028_12_10"],
            "pri_2028_12_31": fc_p["pri_2028_12_31"],
            "last_sec_geom_tdb": fc_p["last_sec_geom_tdb"],
            "last_sec_0p5ppt_tdb": fc_p["last_sec_0p5ppt_tdb"],
            "last_sec_1ppt_tdb": fc_p["last_sec_1ppt_tdb"],
            "sec_2031_05_18": fc_p["sec_2031_05_18"],
            "sec_2031_06_08": fc_p["sec_2031_06_08"],
            "sec_2031_06_28": fc_p["sec_2031_06_28"],
            "crossings_2024": fc_p["instantaneous_90deg_crossings_2024"],
            "p_vec_float64": ds["p_vec_float64"],
        }
        m1_profile.append(row)

    # -------------------------------------------------------------------------
    # STAGE D: Full forecast for converged optimum + Claret radii + 250-draw MC
    # -------------------------------------------------------------------------
    print("\n[Stage D] Detailed forecast & 250-draw Monte Carlo uncertainty propagation...", flush=True)
    fc_best = analyze_trajectory_forecast(best_x, data, k_rad=K_FREE, u1=U1_FREE, u2=U2_FREE, rtol=RTOL, atol=ATOL, full_schedule=True)
    fc_claret = analyze_trajectory_forecast(best_x, data, k_rad=K_CLARET, u1=U1_CLARET, u2=U2_CLARET, rtol=RTOL, atol=ATOL, full_schedule=False)
    fc_saved_check = analyze_trajectory_forecast(p_saved, data, k_rad=K_FREE, u1=U1_FREE, u2=U2_FREE, rtol=RTOL, atol=ATOL, full_schedule=False)

    rng_mc = np.random.default_rng(20261225)
    n_mc = 250
    draws_nom = rng_mc.multivariate_normal(best_x, cov, size=n_mc)
    ks_nom = rng_mc.normal(K_FREE, 0.00101, size=n_mc)
    draws_inf = rng_mc.multivariate_normal(best_x, (1.5 ** 2) * cov, size=n_mc)
    ks_inf = rng_mc.normal(K_FREE, 0.0020, size=n_mc)

    with Pool(processes=n_cpu) as pool:
        mc_nom_res = pool.map(_worker_mc_draw, [(draws_nom[i], float(ks_nom[i]), U1_FREE, U2_FREE, data) for i in range(n_mc)])
        mc_inf_res = pool.map(_worker_mc_draw, [(draws_inf[i], float(ks_inf[i]), U1_FREE, U2_FREE, data) for i in range(n_mc)])

    mc_nom_sum = summarize_mc(mc_nom_res)
    mc_inf_sum = summarize_mc(mc_inf_res)

    print("  [Converged Forecast] 2024 90-deg roots:", fc_best["instantaneous_90deg_crossings_2024"], flush=True)
    print(f"    PRI last geom={fc_best['last_pri_geom_tdb']} | >=1ppt={fc_best['last_pri_1ppt_tdb']} | >=5ppt={fc_best['last_pri_5ppt_tdb']} | >=10ppt={fc_best['last_pri_10ppt_tdb']}", flush=True)
    print(f"    PRI 2028-12-10: {fc_best['pri_2028_12_10']}", flush=True)
    print(f"    PRI 2028-12-31: {fc_best['pri_2028_12_31']}", flush=True)
    print(f"    SEC last geom={fc_best['last_sec_geom_tdb']} | >=0.5ppt={fc_best['last_sec_0p5ppt_tdb']} | >=1ppt={fc_best['last_sec_1ppt_tdb']} | >=2ppt={fc_best['last_sec_2ppt_tdb']}", flush=True)
    print(f"    SEC 2031-05-18: {fc_best['sec_2031_05_18']}", flush=True)
    print(f"    SEC 2031-06-08: {fc_best['sec_2031_06_08']}", flush=True)
    print(f"    SEC 2031-06-28: {fc_best['sec_2031_06_28']}", flush=True)
    print(f"  [MC Nominal 250] last_pri_geom={mc_nom_sum['last_pri_geom_tdb_dist']} | last_sec_geom={mc_nom_sum['last_sec_geom_tdb_dist']} | last_sec_1ppt={mc_nom_sum['last_sec_1ppt_tdb_dist']}", flush=True)
    print(f"  [MC 1.5x Inflated 250] last_pri_geom={mc_inf_sum['last_pri_geom_tdb_dist']} | last_sec_geom={mc_inf_sum['last_sec_geom_tdb_dist']} | last_sec_1ppt={mc_inf_sum['last_sec_1ppt_tdb_dist']}", flush=True)

    # -------------------------------------------------------------------------
    # STAGE E: Smooth plotting curves NPZ at rtol=1e-12 for Figure 2
    # -------------------------------------------------------------------------
    t_b_yr = (2014.0 - 2017.5) * 365.25
    t_f_yr = (2040.0 - 2017.5) * 365.25
    sol_b, sol_f, m1, m2, m3, R1 = s6c.integrate_window(best_x, t_b_yr, t_f_yr, rtol=RTOL, atol=ATOL)
    mu_in = s6c.G_AU_MSUN_DAY * (m1 + m2)
    yrs_grid = np.linspace(2014.5, 2038.5, 961)
    t_grid = (yrs_grid - 2017.5) * 365.25
    i_arr, e_arr, w_arr, b_pri_arr, b_sec_arr = [np.zeros_like(yrs_grid) for _ in range(5)]
    for idx_t, tt in enumerate(t_grid):
        yy = sol_b.sol(tt) if tt < 0.0 else sol_f.sol(tt)
        ri_v, vi_v = yy[3:6] - yy[0:3], yy[12:15] - yy[9:12]
        a, ecc, inc, Om, w1 = s6c.cartesian_to_elements(ri_v, vi_v, mu_in)
        i_arr[idx_t], e_arr[idx_t], w_arr[idx_t] = inc, ecc, w1
        w1_r = np.radians(w1)
        r_pri_rsun = a * (1.0 - ecc * ecc) / (1.0 + ecc * np.sin(w1_r)) * s6c.AU_TO_RSUN
        r_sec_rsun = a * (1.0 - ecc * ecc) / (1.0 - ecc * np.sin(w1_r)) * s6c.AU_TO_RSUN
        ci = abs(np.cos(np.radians(inc)))
        b_pri_arr[idx_t] = r_pri_rsun * ci / R1
        b_sec_arr[idx_t] = r_sec_rsun * ci / R1

    t_obs_p = np.array([x["t_d"] for x in data["tess_pri"]])
    c_obs_p = np.round((t_obs_p - t_obs_p[0]) / 20.8565)
    P_lin_p, T0_lin_p = np.polyfit(c_obs_p, t_obs_p, 1)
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
    fc_best["etv_model_min_max_min"] = [round(float(np.min(etv_oc_min)), 2), round(float(np.max(etv_oc_min)), 2)]

    np.savez_compressed(
        PKG / "tic34040424_photodyn_curves_rtol1e12.npz",
        yrs=yrs_grid, i_in=i_arr, e_in=e_arr, w1_in=w_arr, b_pri=b_pri_arr, b_sec=b_sec_arr,
        etv_yr=etv_yr_mod, etv_oc_min=etv_oc_min, etv_b=np.array(etv_b_mod), etv_i=np.array(etv_i_mod),
        best_x=best_x, cov=cov,
    )

    pref_timing_chi2 = compute_10eclipse_timing_chi2(best_x, data, rtol=RTOL, atol=ATOL)
    best_clean = {k: v for k, v in best_det.items() if k != "r_rv_raw"}
    receipt = {
        "target": "TIC 34040424",
        "source_id": str(s6c.SID),
        "integrator": {"method": "DOP853", "rtol": RTOL, "atol": ATOL},
        "receipt_schema_version": "v1.5.2_companion_release",
        "constraint_method": (
            "Hard fitted-parallax-scaled linear astrometric constraints (pi_phys = plx_inst - zp >= 1.0 mas, "
            "f2_min*pi_phys <= F2 <= f2_max*pi_phys, f3_min*pi_phys <= F3 <= f3_max*pi_phys, F2 + F3 <= pi_phys) "
            "with adopted Gaia-band upper caps f2_max = f3_max = 0.15 motivated by the 7.053 ppt TESS secondary "
            "occultation and single-lined Gaia RVS spectrum (noting Gaia G vs TESS T passband differences; uncapped "
            "180-deg-node luminous mirror explicitly reported). RV jitter lower bound 1e-5 km/s is effectively zero "
            "(identical to 0.0 km/s to <1e-6 in -2 ln L). Shared cadence cross-covariances between compressed "
            "light-curve summaries (t_mid, b/R1, v/R1) are omitted from the dynamical likelihood. Local linear-Gaussian "
            "Jacobian covariance draws depart substantially from the curved ten-eclipse timing manifold (median "
            "ten-eclipse timing chi2 ~ 199 for nominal draws and ~ 638 for 1.5x-inflated draws vs. 3.22 for the "
            "preferred fit) and are therefore retained strictly as uncalibrated diagnostic perturbation experiments, "
            "not calibrated forecast probabilities; primary uncertainty bounds come from the constrained 1D m1 "
            "profile likelihood scan and nonlinear sensitivity refits."
        ),
        "best_branch": "M3_pro_cross_lt90",
        "winning_start_tag": best_tag,
        "rv_jit_mle_kms": round(jit_ref, 5),
        "rv_jit_zero_equivalence": {
            "neg2lnL_penalized_jit_0": det_jit0["neg2lnL_penalized"],
            "neg2lnL_penalized_jit_1e5": best_det["neg2lnL_penalized"],
            "abs_diff": round(abs(det_jit0["neg2lnL_penalized"] - best_det["neg2lnL_penalized"]), 8),
        },
        "best_fit": best_clean,
        "param_1sig_calibrated": p_err,
        "stationarity_and_step_audit": {
            "central_diff_grad_inf_norm": float(np.max(np.abs(grad_cd))),
            "central_diff_max_scaled_grad": float(np.max(scaled_grad)),
            "jtj_min_eigval": float(eigvals[0]),
            "jtj_max_eigval": float(eigvals[-1]),
            "jtj_cond_number": float(eigvals[-1] / eigvals[0]),
            "step_size_tests": step_audit,
        },
        "multistart_audit": ms_records,
        "tolerance_verification": tol_ver,
        "light_constraint_diagnostics": {
            "exact_f2_ge_0p007_at_converged_orbit": {
                "f1_phys": d_f2_fixed["f1_phys"],
                "f2_phys": d_f2_fixed["f2_phys"],
                "f3_phys": d_f2_fixed["f3_phys"],
                "chi2_data": d_f2_fixed["chi2_data"],
                "delta_chi2_data": round(d_f2_fixed["chi2_data"] - best_det["chi2_data"], 5),
            },
            "uncapped_180deg_node_luminous_at_converged_orbit": {
                "f1_phys": d_lum_fixed["f1_phys"],
                "f2_phys": d_lum_fixed["f2_phys"],
                "f3_phys": d_lum_fixed["f3_phys"],
                "chi2_data": d_lum_fixed["chi2_data"],
            },
        },
        "all_branch_comparison": branch_table,
        "sensitivity_checks": sens_dict,
        "m1_profile_likelihood_scan": m1_profile,
        "evolution_summary": fc_best,
        "claret_ld_radii_forecast": fc_claret,
        "v150_saved_vector_rtol1e12_forecast": fc_saved_check,
        "mc_uncalibrated_diagnostic_perturbations": {
            "status": "uncalibrated_local_gaussian_perturbations_not_posterior_probabilities",
            "note": (
                "Local linear-Gaussian Jacobian covariance draws violate the curved ten-eclipse timing manifold "
                "and are NOT calibrated posterior forecast probabilities; retained strictly as diagnostic "
                "perturbation experiments with full cycle-matched denominators."
            ),
            "preferred_timing_chi2_10obs": round(float(pref_timing_chi2), 4) if pref_timing_chi2 is not None else None,
            "nominal_250": mc_nom_sum,
            "inflated_1p5x_250": mc_inf_sum,
        },
        "elapsed_s": round(time.time() - t0, 1),
    }

    out_path = PKG / "s6c_photodyn_converged_rtol1e12.json"
    out_path.write_text(json.dumps(receipt, indent=2, allow_nan=False, default=str))
    print(f"\nSaved converged rtol=1e-12 receipt -> {out_path} ({receipt['elapsed_s']} s)", flush=True)


def refresh_from_existing():
    """Fast companion-release refresh: reuse verified Stages A, B, and sensitivity vectors
    from existing s6c_photodyn_converged_rtol1e12.json, re-run only the 10-point m1 profile
    to save full 16-element p_vec_float64 on every row, and refresh all Stage D schedules,
    topocentric UTCs, cycle-matched denominators, and uncalibrated diagnostic metadata."""
    t0 = time.time()
    n_cpu = min(16, max(1, (os.cpu_count() or 4) - 2))
    out_path = PKG / "s6c_photodyn_converged_rtol1e12.json"
    existing = json.loads(out_path.read_text())
    prev_v150 = json.loads((PKG / "s6c_photodyn_fit.json").read_text())
    curves_npz = np.load(PKG / "tic34040424_photodyn_curves_rtol1e12.npz")

    data = s6c.load_all_data(use_all_agis_al=False)
    best_x = np.array(existing["best_fit"]["p_vec_float64"], dtype=float)
    cov = np.array(curves_npz["cov"], dtype=float)
    p_saved = np.array(prev_v150["best_fit"]["p_vec_float64"], dtype=float)
    best_det = existing["best_fit"]

    print(f"=== Companion-Release Refresh from Existing rtol=1e-12 Receipt ({n_cpu} CPUs) ===", flush=True)

    # 1. Re-run 10-point fixed-m1 profile in parallel to store full 16-element p_vec_float64 on every row
    m1_grid = [0.85, 0.90, 0.95, 1.00, 1.0342, 1.063, 1.11, 1.15, 1.20, 1.25]
    print(f"[Refresh 1] Running {len(m1_grid)} fixed-m1 profile solves at rtol=1e-12...", flush=True)
    prof_raw = {}
    with Pool(processes=min(n_cpu, len(m1_grid))) as pool:
        for _, m1v, xs, ds, dt in pool.imap_unordered(_worker_m1_profile, [(m1v, best_x, data) for m1v in m1_grid]):
            prof_raw[m1v] = (xs, ds, dt)
            print(f"  [Prof m1={m1v:6.4f}] st={ds['trf_status']} cap={ds['hit_nfev_cap']} chi2_d={ds['chi2_data']:.5f} m2={ds['params_dict']['m2']:.4f} m3={ds['params_dict']['m3']:.4f} ({dt:.1f}s)", flush=True)

    # 2. Refresh forecast blocks on all 7 saved sensitivity vectors using patched cycle/topocentric helpers
    print("[Refresh 2] Updating forecast blocks on all 7 saved sensitivity vectors...", flush=True)
    sens_dict = {}
    for tag, s_old in existing["sensitivity_checks"].items():
        s_new = dict(s_old)
        xs = np.array(s_old["p_vec_float64"], dtype=float)
        s_new["forecast"] = analyze_trajectory_forecast(xs, data, rtol=RTOL, atol=ATOL, full_schedule=False)
        sens_dict[tag] = s_new

    noprior_best_tag = min(
        ["m1_no_prior_from_best", "m1_no_prior_from_0p95", "m1_no_prior_from_1p20"],
        key=lambda k: sens_dict[k]["chi2_data"],
    )
    chi2_data_min_unpen = sens_dict[noprior_best_tag]["chi2_data"]

    m1_profile = []
    for m1v in m1_grid:
        xs, ds, _ = prof_raw[m1v]
        fc_p = analyze_trajectory_forecast(xs, data, rtol=RTOL, atol=ATOL, full_schedule=False)
        chi2_pr = ((m1v - 1.0342) / 0.082) ** 2
        m1_profile.append({
            "m1_fixed": m1v,
            "trf_status": ds["trf_status"],
            "hit_nfev_cap": ds["hit_nfev_cap"],
            "chi2_data": ds["chi2_data"],
            "delta_chi2_data_vs_unpen_min": round(ds["chi2_data"] - chi2_data_min_unpen, 4),
            "chi2_prior_gauss": round(chi2_pr, 4),
            "neg2lnL_penalized_equiv": round(ds["neg2lnL_data_only"] + chi2_pr, 4),
            "delta_pen_vs_best": round(ds["neg2lnL_data_only"] + chi2_pr - best_det["neg2lnL_penalized"], 4),
            "m2": ds["params_dict"]["m2"],
            "m3": ds["params_dict"]["m3"],
            "R1_rsun": ds["params_dict"]["R1_rsun"],
            "R2_rsun": ds["params_dict"]["R2_rsun"],
            "i_mut_deg": ds["i_mut_deg"],
            "f1_f2_f3": [ds["f1_phys"], ds["f2_phys"], ds["f3_phys"]],
            "pri_rms_min": ds["pri_rms_min"],
            "sec_rms_min": ds["sec_rms_min"],
            "last_pri_geom_tdb": fc_p["last_pri_geom_tdb"],
            "last_pri_1ppt_tdb": fc_p["last_pri_1ppt_tdb"],
            "last_pri_5ppt_tdb": fc_p["last_pri_5ppt_tdb"],
            "pri_2028_12_10": fc_p["pri_2028_12_10"],
            "pri_2028_12_31": fc_p["pri_2028_12_31"],
            "last_sec_geom_tdb": fc_p["last_sec_geom_tdb"],
            "last_sec_0p5ppt_tdb": fc_p["last_sec_0p5ppt_tdb"],
            "last_sec_1ppt_tdb": fc_p["last_sec_1ppt_tdb"],
            "sec_2031_05_18": fc_p["sec_2031_05_18"],
            "sec_2031_06_08": fc_p["sec_2031_06_08"],
            "sec_2031_06_28": fc_p["sec_2031_06_28"],
            "crossings_2024": fc_p["instantaneous_90deg_crossings_2024"],
            "p_vec_float64": ds["p_vec_float64"],
        })

    # 3. Refresh Stage D schedules & uncalibrated diagnostic perturbation summaries
    print("[Refresh 3] Recomputing Stage D schedules, topocentric UTCs, and cycle-matched diagnostic perturbations...", flush=True)
    fc_best = analyze_trajectory_forecast(best_x, data, k_rad=K_FREE, u1=U1_FREE, u2=U2_FREE, rtol=RTOL, atol=ATOL, full_schedule=True)
    fc_best["etv_model_min_max_min"] = [
        round(float(np.min(curves_npz["etv_oc_min"])), 2),
        round(float(np.max(curves_npz["etv_oc_min"])), 2),
    ]
    fc_claret = analyze_trajectory_forecast(best_x, data, k_rad=K_CLARET, u1=U1_CLARET, u2=U2_CLARET, rtol=RTOL, atol=ATOL, full_schedule=False)
    fc_saved_check = analyze_trajectory_forecast(p_saved, data, k_rad=K_FREE, u1=U1_FREE, u2=U2_FREE, rtol=RTOL, atol=ATOL, full_schedule=False)

    pref_timing_chi2 = compute_10eclipse_timing_chi2(best_x, data, rtol=RTOL, atol=ATOL)
    rng_mc = np.random.default_rng(20261225)
    n_mc = 250
    draws_nom = rng_mc.multivariate_normal(best_x, cov, size=n_mc)
    ks_nom = rng_mc.normal(K_FREE, 0.00101, size=n_mc)
    draws_inf = rng_mc.multivariate_normal(best_x, (1.5 ** 2) * cov, size=n_mc)
    ks_inf = rng_mc.normal(K_FREE, 0.0020, size=n_mc)

    with Pool(processes=n_cpu) as pool:
        mc_nom_res = pool.map(_worker_mc_draw, [(draws_nom[i], float(ks_nom[i]), U1_FREE, U2_FREE, data) for i in range(n_mc)])
        mc_inf_res = pool.map(_worker_mc_draw, [(draws_inf[i], float(ks_inf[i]), U1_FREE, U2_FREE, data) for i in range(n_mc)])

    mc_nom_sum = summarize_mc(mc_nom_res)
    mc_inf_sum = summarize_mc(mc_inf_res)

    refreshed = {
        "target": existing["target"],
        "source_id": existing["source_id"],
        "integrator": existing["integrator"],
        "receipt_schema_version": "v1.5.2_companion_release",
        "constraint_method": (
            "Hard fitted-parallax-scaled linear astrometric constraints (pi_phys = plx_inst - zp >= 1.0 mas, "
            "f2_min*pi_phys <= F2 <= f2_max*pi_phys, f3_min*pi_phys <= F3 <= f3_max*pi_phys, F2 + F3 <= pi_phys) "
            "with adopted Gaia-band upper caps f2_max = f3_max = 0.15 motivated by the 7.053 ppt TESS secondary "
            "occultation and single-lined Gaia RVS spectrum (noting Gaia G vs TESS T passband differences; uncapped "
            "180-deg-node luminous mirror explicitly reported). RV jitter lower bound 1e-5 km/s is effectively zero "
            "(identical to 0.0 km/s to <1e-6 in -2 ln L). Shared cadence cross-covariances between compressed "
            "light-curve summaries (t_mid, b/R1, v/R1) are omitted from the dynamical likelihood. Local linear-Gaussian "
            "Jacobian covariance draws depart substantially from the curved ten-eclipse timing manifold (median "
            "ten-eclipse timing chi2 ~ 199 for nominal draws and ~ 638 for 1.5x-inflated draws vs. 3.22 for the "
            "preferred fit) and are therefore retained strictly as uncalibrated diagnostic perturbation experiments, "
            "not calibrated forecast probabilities; primary uncertainty bounds come from the constrained 1D m1 "
            "profile likelihood scan and nonlinear sensitivity refits."
        ),
        "best_branch": existing["best_branch"],
        "winning_start_tag": existing["winning_start_tag"],
        "rv_jit_mle_kms": existing["rv_jit_mle_kms"],
        "rv_jit_zero_equivalence": existing["rv_jit_zero_equivalence"],
        "best_fit": existing["best_fit"],
        "param_1sig_calibrated": existing["param_1sig_calibrated"],
        "stationarity_and_step_audit": existing["stationarity_and_step_audit"],
        "multistart_audit": existing["multistart_audit"],
        "tolerance_verification": existing["tolerance_verification"],
        "light_constraint_diagnostics": existing["light_constraint_diagnostics"],
        "all_branch_comparison": existing["all_branch_comparison"],
        "sensitivity_checks": sens_dict,
        "m1_profile_likelihood_scan": m1_profile,
        "evolution_summary": fc_best,
        "claret_ld_radii_forecast": fc_claret,
        "v150_saved_vector_rtol1e12_forecast": fc_saved_check,
        "mc_uncalibrated_diagnostic_perturbations": {
            "status": "uncalibrated_local_gaussian_perturbations_not_posterior_probabilities",
            "note": (
                "Local linear-Gaussian Jacobian covariance draws violate the curved ten-eclipse timing manifold "
                "and are NOT calibrated posterior forecast probabilities; retained strictly as diagnostic "
                "perturbation experiments with full cycle-matched denominators."
            ),
            "preferred_timing_chi2_10obs": round(float(pref_timing_chi2), 4) if pref_timing_chi2 is not None else None,
            "nominal_250": mc_nom_sum,
            "inflated_1p5x_250": mc_inf_sum,
        },
        "elapsed_s": existing["elapsed_s"],
        "refresh_elapsed_s": round(time.time() - t0, 1),
    }

    out_path.write_text(json.dumps(refreshed, indent=2, allow_nan=False, default=str))
    print(
        f"\nRefreshed companion-release receipt -> {out_path} ({refreshed['refresh_elapsed_s']} s)\n"
        f"  Preferred 10-eclipse timing chi2 = {refreshed['mc_uncalibrated_diagnostic_perturbations']['preferred_timing_chi2_10obs']}\n"
        f"  Nominal 250 median timing chi2 = {mc_nom_sum['timing_chi2_10obs_median']} | Jun 8 geom = {mc_nom_sum['sec_2031_06_08_stats']['n_geom_eclipse']}/{mc_nom_sum['sec_2031_06_08_stats']['n_matched']} ({mc_nom_sum['sec_2031_06_08_stats']['frac_geom_eclipse']*100:.1f}%)\n"
        f"  Inflated 250 median timing chi2 = {mc_inf_sum['timing_chi2_10obs_median']} | Jun 8 geom = {mc_inf_sum['sec_2031_06_08_stats']['n_geom_eclipse']}/{mc_inf_sum['sec_2031_06_08_stats']['n_matched']} ({mc_inf_sum['sec_2031_06_08_stats']['frac_geom_eclipse']*100:.1f}%)",
        flush=True,
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="TIC 34040424 rtol=1e-12 photodynamical convergence driver")
    ap.add_argument("--refresh-from-existing", action="store_true",
                    help="Reuse verified Stages A/B/sensitivities from existing JSON, refresh 10-pt m1 profile with p_vec_float64 and Stage D schedules/diagnostics.")
    args = ap.parse_args()
    if args.refresh_from_existing:
        refresh_from_existing()
    else:
        main()
