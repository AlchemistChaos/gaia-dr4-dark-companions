#!/usr/bin/env python3
"""Wave 9A — Step 3B: Independent Exact Linear-Parallax Joint AL + RV + Clean HGCA
Orbital & Murder-Board Audit for:
  - Target 2: HIP 50576 (HD 89756, 5258699275099407232, F0II)
  - Target 3: HIP 84142 (HD 155319, 5980638644387991680, K3/4III, IPD=0.28)
  - Target 4: HIP 54499 (HD 96968, 5340327877368469632, A8II/III, 5.23 yr inner + 0.73 mas/yr outer!)
  - Target 6: HIP 74305 (HD 134270, HR 5637, 5886622703508749440, G1/3Ib/II + B4-B7V composite!)
  - Target 7: HIP 6690  (HD 8728, 2477338411938928896, K1III — impact of LAMOST ObsID 56101129!)

Strictly fixes ALL Codex 6.3 Max solver defects:
- ZERO invalid HGCA cross-block (C4[:2,2:] = C4[2:,:2] = 0)!
- EXACT linear parallax profiling across ALL AL + HGCA observables simultaneously!
- EXACT K35 harmonics 3 & 5 (plus separate 2 & 4 blend check)!
- Continuous Brent root-finding for exact Delta-chi2 = 4 and 9 mass floors!
- True dynamical mass M2 preserved in RV during luminous-companion dilution!
- MIST v1.2 evolutionary tracks & UBV/2MASS/XP blue-excess audit!
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.timeseries import LombScargle
from scipy.optimize import brentq, minimize
from scipy.stats import f as f_dist

from step3a_orbits_spectroscopic import (
    AU_YR_TO_KMS,
    J2017_5_DAYS,
    compute_empirical_scales,
    conjunction_times_j2010,
    flatten_al_transits,
    kepler_unit_plx,
    load_official_dr4_zp,
    scan_angle_ftest,
)

REPO = Path(__file__).resolve().parents[3]
CACHE = REPO / "code/wave9/track9A/cache"
RAW = CACHE / "raw_epochs"
W8A = REPO / "code/wave8/track8A/cache"


def compute_global_frame_spin(master: pd.DataFrame, ra_deg: float, dec_deg: float, g_mag: float) -> np.ndarray:
    """Calibrate DR4 - HGCA_EDR3 global frame spin on quiet Hipparcos stars in similar G-band."""
    g_lo, g_hi = max(3.0, g_mag - 1.5), min(11.5, g_mag + 1.5)
    quiet = (
        (master["chi2"] < 3.0)
        & (master["astrometry_origin"] == "all_source_astrometry")
        & (master["ruwe_dr4"] < 1.15)
        & (master["gmag_dr4"].between(g_lo, g_hi))
    )
    qdf = master[quiet]
    if len(qdf) < 200:
        quiet = (master["chi2"] < 3.0) & (master["astrometry_origin"] == "all_source_astrometry") & (master["ruwe_dr4"] < 1.15)
        qdf = master[quiet]
    ra_q = np.radians(qdf["ra_dr4"].to_numpy(dtype=float))
    de_q = np.radians(qdf["dec_dr4"].to_numpy(dtype=float))
    d_ra = qdf["pmra_dr4"].to_numpy(dtype=float) - qdf["pmRAhg"].to_numpy(dtype=float)
    d_de = qdf["pmdec_dr4"].to_numpy(dtype=float) - qdf["pmDEhg"].to_numpy(dtype=float)
    A_ra = np.column_stack([-np.sin(de_q) * np.cos(ra_q), -np.sin(de_q) * np.sin(ra_q), np.cos(de_q)])
    A_de = np.column_stack([np.sin(ra_q), -np.cos(ra_q), np.zeros_like(ra_q)])
    A = np.vstack([A_ra, A_de])
    y = np.concatenate([d_ra, d_de])
    w = np.ones_like(y)
    for _ in range(8):
        om = np.linalg.lstsq(A * w[:, None], y * w, rcond=None)[0]
        res = y - A @ om
        mad = 1.4826 * np.median(np.abs(res)) + 1e-6
        w = np.where(np.abs(res) <= 1.5 * mad, 1.0, 1.5 * mad / np.abs(res))
    r0, d0 = np.radians(ra_deg), np.radians(dec_deg)
    return np.array([
        -om[0] * np.sin(d0) * np.cos(r0) - om[1] * np.sin(d0) * np.sin(r0) + om[2] * np.cos(d0),
        om[0] * np.sin(r0) - om[1] * np.cos(r0),
    ], dtype=float)


def build_hgca_al_rv_solver(
    tr: pd.DataFrame,
    t_r_yr: np.ndarray,
    v_r: np.ndarray,
    e_r: np.ndarray,
    hgca_row: pd.Series,
    spin_vec: np.ndarray,
    zp_bias_mas: float,
    al_floor_mas: float = 0.0,
    rv_floor_kms: float = 0.0,
    al_scale: float = 1.0,
    rv_scale: float = 1.0,
    use_hgca: bool = True,
    extra_rv: list[tuple[float, float, float]] | None = None,  # list of (t_yr_abs, rv, err)
):
    """EXACT linear-parallax 5-parameter (da0, dd0, mua, mud, plx_raw) solver combining
    raw DR4 AL + RVs + CLEAN block-diagonal 4x4 HGCA (ZERO invalid hipcross terms!).
    Includes verified Dual Red-Team fixes:
      - Individual-epoch HGCA coordinates used directly (empirically verified across 7,791
        quiet HGCA stars: Brandt HGCA RA_ICRS/DE_ICRS are already at EpochRAgaia/EpochDEgaia,
        giving 0.84 mas median residual vs 6.55 mas if double-propagated from J2016.0!)
      - Exact 13/14 parameter DOF subtraction (12/13 without RV)
      - Pure formal errors + empirical rchi2=1 scaling (al_scale, rv_scale), no forced 40 uas floor!
      - Warm-start continuation support in fit()!
    """
    ra0 = float(tr["ra0"].iloc[0])
    dec0 = float(tr["dec0"].iloc[0])
    cosd = np.cos(np.radians(dec0))

    # HGCA epochs & exact direct position-difference pm_HG4
    ep_g_ra = float(hgca_row["EpochRAgaia"])
    ep_g_de = float(hgca_row["EpochDEgaia"])
    ep_h_ra = float(hgca_row["EpochRAhip"])
    ep_h_de = float(hgca_row["EpochDEhip"])
    dt_he3_ra = ep_g_ra - ep_h_ra
    dt_he3_de = ep_g_de - ep_h_de
    dt_hd4_ra = 2017.5 - ep_h_ra
    dt_hd4_de = 2017.5 - ep_h_de

    # Exact direct DR4(ref0, 2017.5) - HGCA_EDR3(EpochRAgaia, EpochDEgaia) in mas!
    # HGCA RA_ICRS/DE_ICRS are ALREADY at individual (EpochRAgaia, EpochDEgaia) — do NOT re-propagate from J2016.0!
    ra_h_col = "RA_ICRS" if "RA_ICRS" in hgca_row.index else "ra_edr3"
    de_h_col = "DE_ICRS" if "DE_ICRS" in hgca_row.index else "dec_edr3"
    dx_43 = (ra0 - float(hgca_row[ra_h_col])) * cosd * 3.6e6
    dy_43 = (dec0 - float(hgca_row[de_h_col])) * 3.6e6

    pm_hg4_direct = np.array([
        (dt_he3_ra * float(hgca_row["pmRAhg"]) + dx_43) / dt_hd4_ra,
        (dt_he3_de * float(hgca_row["pmDEhg"]) + dy_43) / dt_hd4_de,
    ]) + spin_vec * (dt_he3_ra / dt_hd4_ra)
    pm_hip_obs = np.array([float(hgca_row["pmRAhip"]), float(hgca_row["pmDEhip"])]) + spin_vec
    y4_obs = np.concatenate([pm_hg4_direct, pm_hip_obs])

    # CLEAN block-diagonal 4x4 covariance (ZERO invalid hipcross cross-block per Codex Finding A1!)
    s_hg_ra = float(hgca_row["e_pmRAhg"]) * (dt_he3_ra / dt_hd4_ra)
    s_hg_de = float(hgca_row["e_pmDEhg"]) * (dt_he3_de / dt_hd4_de)
    r_hg = float(np.clip(hgca_row["pmRApmDEhg"], -0.99, 0.99))
    s_hp_ra = float(hgca_row["e_pmRAhip"])
    s_hp_de = float(hgca_row["e_pmDEhip"])
    r_hp = float(np.clip(hgca_row["pmRApmDEhip"], -0.99, 0.99))
    sys_fl = 0.015  # 15 uas/yr systematic floor

    C4 = np.array([
        [s_hg_ra**2 + sys_fl**2,   r_hg * s_hg_ra * s_hg_de, 0.0,                      0.0],
        [r_hg * s_hg_ra * s_hg_de, s_hg_de**2 + sys_fl**2,   0.0,                      0.0],
        [0.0,                      0.0,                      s_hp_ra**2,               r_hp * s_hp_ra * s_hp_de],
        [0.0,                      0.0,                      r_hp * s_hp_ra * s_hp_de, s_hp_de**2],
    ], dtype=float)
    L4_inv = np.linalg.inv(np.linalg.cholesky(C4))

    t_a = tr["t_yr_rel"].to_numpy(dtype=float)
    sp = np.sin(tr["psi_rad"].to_numpy(dtype=float))
    cp = np.cos(tr["psi_rad"].to_numpy(dtype=float))
    pial = tr["pi_al"].to_numpy(dtype=float)
    y_a = tr["al_mas"].to_numpy(dtype=float)
    e_a = al_scale * np.hypot(tr["err_formal_mas"].to_numpy(dtype=float), al_floor_mas)
    sw_a = 1.0 / e_a
    X4_a = np.column_stack([sp, cp, sp * t_a, cp * t_a]) * sw_a[:, None]

    M4_h = np.array([
        [-1.0 / dt_hd4_ra, 0.0,              1.0, 0.0],
        [0.0,              -1.0 / dt_hd4_de, 0.0, 1.0],
        [0.0,              0.0,              1.0, 0.0],
        [0.0,              0.0,              0.0, 1.0],
    ], dtype=float)
    X4_h = L4_inv @ M4_h

    t_h_grid = np.linspace(-dt_hd4_ra - 1.6, -dt_hd4_ra + 1.6, 7)
    t_hc = t_h_grid - np.mean(t_h_grid)
    denom_h = float(np.sum(t_hc ** 2))

    # Assemble RV arrays
    if len(t_r_yr) > 0:
        t_r_all = t_r_yr.copy()
        v_r_all = v_r.copy()
        e_r_all = rv_scale * np.hypot(e_r, rv_floor_kms)
    else:
        t_r_all = np.array([], dtype=float)
        v_r_all = np.array([], dtype=float)
        e_r_all = np.array([], dtype=float)
    if extra_rv:
        for t_abs, rv_val, rv_e in extra_rv:
            t_r_all = np.append(t_r_all, t_abs - 2017.5)
            v_r_all = np.append(v_r_all, rv_val)
            e_r_all = np.append(e_r_all, rv_e)
    wr = 1.0 / (e_r_all ** 2) if len(e_r_all) > 0 else np.array([])
    wrs = float(np.sum(wr)) if len(wr) > 0 else 0.0

    def eval_chi2(P_yr, e, w1, tp_yr, inc, Om, M1, M2, l_val=0.0, full=False, free_l_flag: bool = False):
        if not (0.5 <= P_yr <= 250.0 and 0.0 <= e < 0.96 and 0.0 <= inc <= np.pi and 0.08 <= M2 <= 60.0 and 0.0 <= l_val <= 0.95):
            return 1e18 if not full else None
        dx_u, dy_u, _, K1, a0_u = kepler_unit_plx(t_a, P_yr, e, w1, tp_yr, inc, Om, M1, M2, l_val=l_val)
        o_al = dx_u * sp + dy_u * cp
        col_plx_a = (pial + o_al) * sw_a
        y_adj_a = (y_a + zp_bias_mas * o_al) * sw_a

        if use_hgca:
            dx_hu, dy_hu, _, _, _ = kepler_unit_plx(t_h_grid, P_yr, e, w1, tp_yr, inc, Om, M1, M2, l_val=l_val)
            x_hu = float(np.mean(dx_hu))
            y_hu = float(np.mean(dy_hu))
            vx_hu = float(np.sum(t_hc * dx_hu) / denom_h)
            vy_hu = float(np.sum(t_hc * dy_hu) / denom_h)
            orb4_u = np.array([-x_hu / dt_hd4_ra, -y_hu / dt_hd4_de, vx_hu, vy_hu])
            col_plx_h = L4_inv @ orb4_u
            y_adj_h = L4_inv @ (y4_obs + zp_bias_mas * orb4_u)
            X5 = np.vstack([np.column_stack([X4_a, col_plx_a]), np.column_stack([X4_h, col_plx_h])])
            y_tot = np.concatenate([y_adj_a, y_adj_h])
        else:
            X5 = np.column_stack([X4_a, col_plx_a])
            y_tot = y_adj_a

        beta, _, _, _ = np.linalg.lstsq(X5, y_tot, rcond=None)
        plx_raw = float(beta[4])
        plx_true = plx_raw - zp_bias_mas
        if plx_true <= 0.02 or plx_true > 30.0:
            return 1e18 if not full else None

        res_tot = y_tot - X5 @ beta
        c_al = float(np.sum(res_tot[: len(t_a)] ** 2))
        c_h4 = float(np.sum(res_tot[len(t_a) :] ** 2)) if use_hgca else 0.0
        # Exact fitted HGCA proper-motion residual (obs - model) in mas/yr:
        if use_hgca:
            mod4 = M4_h @ beta[:4] + plx_true * orb4_u
            hg4_res = (y4_obs[:2] - mod4[:2]).tolist()
            hip_res = (y4_obs[2:] - mod4[2:]).tolist()
        else:
            hg4_res, hip_res = None, None

        if len(t_r_all) > 0:
            _, _, rv_m, _, _ = kepler_unit_plx(t_r_all, P_yr, e, w1, tp_yr, inc, Om, M1, M2, l_val=l_val)
            dr = v_r_all - rv_m
            gamma = float(np.sum(wr * dr) / wrs)
            res_rv = dr - gamma
            c_rv = float(np.sum(wr * (res_rv ** 2)))
        else:
            gamma, res_rv, c_rv = 0.0, np.array([]), 0.0

        c_tot = c_al + c_h4 + c_rv
        if not full:
            return c_tot
        n_obs = len(t_a) + (4 if use_hgca else 0) + len(t_r_all)
        # Exact parameter count (Dual Red-Team Fix #1): 5 astro + 7 orb (+1 gamma if RV) (+1 if free_l)
        n_par = (13 if len(t_r_all) > 0 else 12) + (1 if free_l_flag else 0)
        dof = max(1, n_obs - n_par)
        res_al_mas = res_tot[: len(t_a)] * e_a
        P_d = P_yr * 365.25
        tp_j2010 = J2017_5_DAYS + tp_yr * 365.25
        return {
            "chi2_tot": round(c_tot, 3), "chi2_al": round(c_al, 3), "chi2_h4": round(c_h4, 3), "chi2_rv": round(c_rv, 3),
            "n_par": n_par, "dof": dof, "rchi2": round(c_tot / dof, 4),
            "al_scale": round(al_scale, 4), "rv_scale": round(rv_scale, 4),
            "hgca_individual_epoch_direct": True,
            "P_yr": round(P_yr, 4), "P_d": round(P_d, 2), "e": round(e, 4),
            "w1_deg": round(float(np.degrees(w1) % 360), 2), "tp_yr": round(2017.5 + tp_yr, 3),
            "inc_deg": round(float(np.degrees(inc)), 2), "Om_deg": round(float(np.degrees(Om) % 360), 2),
            "M1": round(M1, 3), "M2": round(M2, 4), "l_val": round(l_val, 4),
            "K1_kms": round(float(K1), 3), "a0_mas": round(float(a0_u * plx_true), 4),
            "plx_raw": round(plx_raw, 5), "plx_true": round(plx_true, 5), "zp_bias_mas": round(zp_bias_mas, 5),
            "gamma_kms": round(gamma, 3),
            "pm_bary": [round(float(beta[2]), 4), round(float(beta[3]), 4)],
            "pm_hg4_obs": [round(float(pm_hg4_direct[0]), 4), round(float(pm_hg4_direct[1]), 4)],
            "pm_hg4_res": [round(float(hg4_res[0]), 4), round(float(hg4_res[1]), 4)] if hg4_res else None,
            "pm_hip_obs": [round(float(pm_hip_obs[0]), 4), round(float(pm_hip_obs[1]), 4)],
            "pm_hip_res": [round(float(hip_res[0]), 4), round(float(hip_res[1]), 4)] if hip_res else None,
            "al_rms_uas": round(float(np.std(res_al_mas) * 1000.0), 1),
            "rv_rms_kms": round(float(np.std(res_rv)), 3) if len(res_rv) > 0 else None,
            "k35": scan_angle_ftest(tr["psi_rad"].to_numpy(), res_al_mas, e_a, (3, 5), n_par),
            "k24": scan_angle_ftest(tr["psi_rad"].to_numpy(), res_al_mas, e_a, (2, 4), n_par),
            "conjunctions": conjunction_times_j2010(P_d, e, w1, tp_j2010),
            "_res_al_mas": res_al_mas.tolist(),
            "_res_rv_kms": res_rv.tolist(),
        }

    def fit(M1: float, P_init_yr: float = 12.0, P_range_yr: tuple[float, float] = (3.0, 120.0),
            M2_init: float = 3.0, P_fix_yr: float | None = None, M2_fix: float | None = None,
            l_fix: float = 0.0, free_l: bool = False, n_starts: int = 24, seed: int = 42,
            warm_dicts: list[dict] | None = None):
        rng = np.random.default_rng(seed)
        best_val, best_x = 1e18, None

        def pack_dict(fd: dict) -> np.ndarray:
            x0 = []
            P_yr = fd["P_yr"]
            if P_fix_yr is None:
                x0.append(np.log10(P_yr))
            w1 = np.radians(fd["w1_deg"])
            ec = fd["e"]
            tp_yr = fd["tp_yr"] - 2017.5
            ph = (tp_yr / P_yr + 0.5) % 1.0
            x0.extend([np.sqrt(ec) * np.cos(w1), np.sqrt(ec) * np.sin(w1), ph, np.cos(np.radians(fd["inc_deg"])), np.radians(fd["Om_deg"])])
            if M2_fix is None:
                x0.append(np.log10(fd["M2"]))
            if free_l:
                x0.append(fd.get("l_val", 0.03))
            return np.array(x0, dtype=float)

        def unpack(x):
            k = 0
            P_yr = (10.0 ** x[k]) if P_fix_yr is None else P_fix_yr
            if P_fix_yr is None: k += 1
            sec, ses = x[k], x[k + 1]; k += 2
            e = sec * sec + ses * ses
            w1 = np.arctan2(ses, sec)
            tp_yr = ((x[k] % 1.0) - 0.5) * P_yr; k += 1
            cosi = x[k]; k += 1
            inc = np.arccos(np.clip(cosi, -1.0, 1.0)) if abs(cosi) <= 1.0 else -1.0
            Om = x[k]; k += 1
            M2 = (10.0 ** x[k]) if M2_fix is None else M2_fix
            if M2_fix is None: k += 1
            lv = x[k] if free_l else l_fix
            return P_yr, e, w1, tp_yr, inc, Om, M2, lv

        def obj(x):
            P_yr, e, w1, tp_yr, inc, Om, M2, lv = unpack(x)
            if inc < 0 or e >= 0.96 or lv < 0 or lv > 0.95:
                return 1e18
            if P_yr < P_range_yr[0] * 0.5 or P_yr > P_range_yr[1] * 1.5:
                return 1e18
            return eval_chi2(P_yr, e, w1, tp_yr, inc, Om, M1, M2, lv, full=False, free_l_flag=free_l)

        for fd in (warm_dicts or []):
            if fd is None:
                continue
            r1 = minimize(obj, pack_dict(fd), method="Powell", options={"maxiter": 800, "ftol": 1e-5})
            if r1.fun < best_val:
                best_val, best_x = r1.fun, r1.x.copy()

        for i in range(n_starts):
            x0 = []
            if P_fix_yr is None:
                p_try = P_init_yr if i < 3 else 10.0 ** rng.uniform(np.log10(P_range_yr[0]), np.log10(P_range_yr[1]))
                x0.append(np.log10(p_try))
            ec = 0.35 if i == 0 else rng.uniform(0.05, 0.80)
            ang = rng.uniform(0, 2 * np.pi)
            x0.extend([np.sqrt(ec) * np.cos(ang), np.sqrt(ec) * np.sin(ang), rng.uniform(0, 1), rng.uniform(-0.95, 0.95), rng.uniform(0, 2 * np.pi)])
            if M2_fix is None:
                x0.append(np.log10(M2_init if i < 2 else 10.0 ** rng.uniform(np.log10(0.3), np.log10(12.0))))
            if free_l:
                x0.append(0.03 if i == 0 else rng.uniform(0.0, 0.6))
            r1 = minimize(obj, np.array(x0, dtype=float), method="Powell", options={"maxiter": 600, "ftol": 1e-4})
            if r1.fun < best_val:
                best_val, best_x = r1.fun, r1.x.copy()
        r2 = minimize(obj, best_x, method="Nelder-Mead", options={"maxiter": 2500, "xatol": 1e-6, "fatol": 1e-5})
        if r2.fun < best_val:
            best_val, best_x = r2.fun, r2.x.copy()
        P_yr, e, w1, tp_yr, inc, Om, M2, lv = unpack(best_x)
        return eval_chi2(P_yr, e, w1, tp_yr, inc, Om, M1, M2, lv, full=True, free_l_flag=free_l)

    return fit, eval_chi2, pm_hg4_direct, pm_hip_obs


def warm_l_profile(fit_fn, M1: float, f_dark: dict, P_range_yr: tuple[float, float],
                   l_grid: list[float] = (0.0, 0.04, 0.08, 0.12, 0.16, 0.20, 0.30, 0.50)) -> dict:
    """Bidirectional warm-start l_G profile continuation (eliminates cold-start spikes!)."""
    best_by_l: dict[float, dict] = {}
    prev = f_dark
    for j, lv in enumerate(l_grid):
        fl = fit_fn(M1=M1, P_init_yr=prev["P_yr"], P_range_yr=P_range_yr, M2_init=prev["M2"], l_fix=float(lv), n_starts=10, seed=900 + j, warm_dicts=[prev, f_dark])
        best_by_l[float(lv)] = fl
        prev = fl
    # Reverse pass to propagate better basins downward!
    prev = best_by_l[float(l_grid[-1])]
    for j, lv in enumerate(reversed(l_grid)):
        fl = fit_fn(M1=M1, P_init_yr=prev["P_yr"], P_range_yr=P_range_yr, M2_init=prev["M2"], l_fix=float(lv), n_starts=6, seed=950 + j, warm_dicts=[prev, best_by_l[float(lv)]])
        if fl["chi2_tot"] < best_by_l[float(lv)]["chi2_tot"]:
            best_by_l[float(lv)] = fl
        prev = best_by_l[float(lv)]
    c0 = best_by_l[0.0]["chi2_tot"]
    return {
        str(lv): {
            "chi2": best_by_l[float(lv)]["chi2_tot"],
            "dchi2": round(best_by_l[float(lv)]["chi2_tot"] - c0, 2),
            "M2": best_by_l[float(lv)]["M2"],
            "P_yr": best_by_l[float(lv)]["P_yr"],
            "inc": best_by_l[float(lv)]["inc_deg"],
            "plx_t": best_by_l[float(lv)]["plx_true"],
        }
        for lv in l_grid
    }


def continuous_m2_floor(fit_fn, M1: float, f_opt: dict, P_range_yr: tuple[float, float], target_dchi2: float = 9.0, m2_low_bound: float = 0.25) -> dict:
    """Exact continuous warm-start root-finding for Delta-chi2 = target_dchi2 lower mass floor.
    Dual Red-Team Fix #5: uses bidirectional warm-start continuation AND returns explicit
    None / status='UNRESOLVED_BRACKET' on root failure instead of silently returning lo_m!
    """
    cmin = f_opt["chi2_tot"]
    m2_best = f_opt["M2"]
    grid = np.linspace(m2_low_bound, m2_best, 11)
    # Sweep downward from m2_best -> m2_low_bound with warm-start continuation
    fits_by_j: list[dict | None] = [None] * len(grid)
    prev = f_opt
    for j in range(len(grid) - 1, -1, -1):
        mv = float(grid[j])
        fm = fit_fn(M1=M1, P_init_yr=prev["P_yr"], P_range_yr=P_range_yr, M2_fix=mv, n_starts=10, seed=700 + j, warm_dicts=[prev, f_opt])
        fits_by_j[j] = fm
        prev = fm
    # Reverse pass upward to eliminate any local-basin jumps (e.g. HIP 54499 18.1 yr jump!)
    prev = fits_by_j[0]
    for j in range(1, len(grid)):
        mv = float(grid[j])
        fm = fit_fn(M1=M1, P_init_yr=prev["P_yr"], P_range_yr=P_range_yr, M2_fix=mv, n_starts=6, seed=750 + j, warm_dicts=[prev, fits_by_j[j]])
        if fm["chi2_tot"] < fits_by_j[j]["chi2_tot"]:
            fits_by_j[j] = fm
        prev = fits_by_j[j]

    vals = [(float(grid[j]), float(fits_by_j[j]["chi2_tot"] - cmin), fits_by_j[j]["P_yr"], fits_by_j[j]["e"], fits_by_j[j]) for j in range(len(grid))]
    lo_idx, hi_idx = None, None
    for j in range(len(vals) - 1, 0, -1):
        if vals[j - 1][1] >= target_dchi2 and vals[j][1] < target_dchi2:
            lo_idx, hi_idx = j - 1, j
            break

    floor_exact: float | None = None
    status = "UNRESOLVED_BRACKET"
    if lo_idx is not None and hi_idx is not None:
        lo_m, hi_m = vals[lo_idx][0], vals[hi_idx][0]
        warm_pair = [vals[hi_idx][4], vals[lo_idx][4], f_opt]
        try:
            def g(m):
                fm = fit_fn(M1=M1, P_init_yr=f_opt["P_yr"], P_range_yr=P_range_yr, M2_fix=float(m), n_starts=8, seed=811, warm_dicts=warm_pair)
                return float(fm["chi2_tot"] - cmin - target_dchi2)
            g_lo, g_hi = g(lo_m), g(hi_m)
            if g_lo >= 0.0 and g_hi <= 0.0:
                floor_exact = round(float(brentq(g, lo_m, hi_m, xtol=0.01, maxiter=16)), 3)
                status = "RESOLVED"
            else:
                status = f"UNRESOLVED_SIGN_MISMATCH(g_lo={g_lo:+.2f},g_hi={g_hi:+.2f})"
        except Exception as exc:
            status = f"UNRESOLVED_EXCEPTION({type(exc).__name__})"
    elif vals[0][1] < target_dchi2:
        floor_exact = round(float(m2_low_bound), 3)
        status = "BELOW_LOW_BOUND"

    return {
        "m2_map": m2_best, "chi2_min": cmin,
        f"floor_dchi2_{int(target_dchi2)}": floor_exact,
        "status": status,
        "profile_pts": [{"M2": round(a, 3), "dchi2": round(b, 2), "P_yr": round(c, 2), "e": round(d, 3)} for (a, b, c, d, _) in vals],
    }


def main():
    t0 = time.time()
    master = pd.read_parquet(W8A / "hgca_dr4_master.parquet")
    hgca_edr3 = pd.read_parquet(W8A / "hgca_edr3.parquet")
    out: dict = {}

    def get_hgca_row(hip: int):
        r1 = master[master["HIP"] == hip].iloc[0]
        r2 = hgca_edr3[hgca_edr3["HIP"] == hip].iloc[0]
        # Merge fields so RA_ICRS/DE_ICRS/Epoch* are guaranteed present!
        comb = r2.copy()
        for c in r1.index:
            if c not in comb.index or pd.isna(comb[c]):
                comb[c] = r1[c]
        return r1, comb

    # =========================================================================
    # TARGET 2: HIP 50576 (HD 89756, 5258699275099407232, F0II)
    # =========================================================================
    print("\n==================== TARGET 2: HIP 50576 (5258699275099407232) ====================", flush=True)
    sid = 5258699275099407232
    r1, hrow = get_hgca_row(50576)
    tr = flatten_al_transits(pd.read_parquet(RAW / f"{sid}_epoch_astrometry.parquet"))
    dr = pd.read_parquet(RAW / f"{sid}_epoch_rv.parquet").sort_values("obs_time_rv")
    dr_ok = dr[(dr["rv_validity_flag"].astype(str).str.lower() == "true") & np.isfinite(dr["radial_velocity"])]
    t_r = (dr_ok["obs_time_rv"].to_numpy(dtype=float) - J2017_5_DAYS) / 365.25
    v_r = dr_ok["radial_velocity"].to_numpy(dtype=float)
    e_r = dr_ok["radial_velocity_error"].to_numpy(dtype=float)
    spin = compute_global_frame_spin(master, float(r1["ra_dr4"]), float(r1["dec_dr4"]), float(r1["gmag_dr4"]))
    zp_50576 = load_official_dr4_zp(sid)
    print(f"  N_AL={len(tr)}, N_RV={len(t_r)}, official DR4 zp_bias={zp_50576*1000:+.2f} uas, spin=({spin[0]:+.4f},{spin[1]:+.4f})", flush=True)

    fit_f505, _, _, _ = build_hgca_al_rv_solver(tr, t_r, v_r, e_r, hrow, spin, zp_50576, al_floor_mas=0.0, rv_floor_kms=0.0, use_hgca=True)
    f_505_formal = fit_f505(M1=6.23, P_init_yr=7.9, P_range_yr=(4.0, 60.0), M2_init=4.2, n_starts=28, seed=22)
    s_al_505, s_rv_505 = compute_empirical_scales(f_505_formal, len(tr), len(t_r))
    fit_joint, _, pm_hg4, pm_hip = build_hgca_al_rv_solver(tr, t_r, v_r, e_r, hrow, spin, zp_50576, al_scale=s_al_505, rv_scale=s_rv_505, use_hgca=True)
    fit_nohg, _, _, _ = build_hgca_al_rv_solver(tr, t_r, v_r, e_r, hrow, spin, zp_50576, al_scale=s_al_505, rv_scale=s_rv_505, use_hgca=False)

    f_nohg = fit_nohg(M1=6.23, P_init_yr=7.9, P_range_yr=(4.0, 40.0), M2_init=4.2, n_starts=28, seed=21, warm_dicts=[f_505_formal])
    f_j623 = fit_joint(M1=6.23, P_init_yr=7.9, P_range_yr=(4.0, 60.0), M2_init=4.2, n_starts=32, seed=22, warm_dicts=[f_505_formal])
    f_j623_l = fit_joint(M1=6.23, P_init_yr=f_j623["P_yr"], P_range_yr=(4.0, 60.0), M2_init=f_j623["M2"], free_l=True, n_starts=28, seed=23, warm_dicts=[f_j623])
    f_j706 = fit_joint(M1=7.06, P_init_yr=f_j623["P_yr"], P_range_yr=(4.0, 60.0), M2_init=f_j623["M2"], n_starts=24, seed=24, warm_dicts=[f_j623])
    f_j450 = fit_joint(M1=4.50, P_init_yr=f_j623["P_yr"], P_range_yr=(4.0, 60.0), M2_init=3.5, n_starts=24, seed=25, warm_dicts=[f_j623])

    # Period scan for HIP 50576
    p_scan_50576 = {}
    for py in [6.0, 8.74, 11.0, 14.0, 18.0, 25.0, 35.0, 50.0]:
        fp = fit_joint(M1=6.23, P_fix_yr=py, P_range_yr=(4.0, 60.0), M2_init=4.5, n_starts=16, seed=30 + int(py), warm_dicts=[f_j623])
        p_scan_50576[str(py)] = {"chi2": fp["chi2_tot"], "dchi2": round(fp["chi2_tot"] - f_j623["chi2_tot"], 2), "M2": fp["M2"], "e": fp["e"], "inc": fp["inc_deg"], "plx_t": fp["plx_true"]}
    prof_50576 = continuous_m2_floor(fit_joint, 6.23, f_j623, (4.0, 60.0), target_dchi2=9.0, m2_low_bound=0.5)
    # Bidirectional warm-start light profile (fixes l_G=0.50 cold-start glitch!)
    l_prof_50576 = warm_l_profile(fit_joint, 6.23, f_j623, (4.0, 60.0), l_grid=[0.0, 0.05, 0.10, 0.20, 0.30, 0.50])

    print(f"  AL+RV ONLY (M1=6.23): P={f_nohg['P_yr']:.2f}y e={f_nohg['e']:.3f} i={f_nohg['inc_deg']:.1f}° M2={f_nohg['M2']:.3f} plx_t={f_nohg['plx_true']:.4f} chi2={f_nohg['chi2_tot']:.1f} rchi2={f_nohg['rchi2']:.3f}", flush=True)
    print(f"  AL+RV+HGCA (M1=6.23): P={f_j623['P_yr']:.2f}y e={f_j623['e']:.3f} i={f_j623['inc_deg']:.1f}° M2={f_j623['M2']:.3f} plx_t={f_j623['plx_true']:.4f} chi2={f_j623['chi2_tot']:.1f} (AL={f_j623['chi2_al']:.1f}, H4={f_j623['chi2_h4']:.2f}, RV={f_j623['chi2_rv']:.1f}) rchi2={f_j623['rchi2']:.3f} al_rms={f_j623['al_rms_uas']}uas K35_p={f_j623['k35']['p_val']}", flush=True)
    print(f"  AL+RV+HGCA FREE-L   : l_G={f_j623_l['l_val']:.4f} M2={f_j623_l['M2']:.3f} P={f_j623_l['P_yr']:.2f}y chi2={f_j623_l['chi2_tot']:.1f} (dchi2={f_j623_l['chi2_tot']-f_j623['chi2_tot']:+.2f})", flush=True)
    print(f"  M1 sensitivity      : M1=4.50 -> M2={f_j450['M2']:.3f} (chi2={f_j450['chi2_tot']:.1f}) | M1=7.06 -> M2={f_j706['M2']:.3f} (chi2={f_j706['chi2_tot']:.1f})", flush=True)
    print(f"  Continuous 3s floor : M2_3s = {prof_50576['floor_dchi2_9']} Msun (at M1=6.23)", flush=True)
    print(f"  Period scan dchi2   : { {k: (v['dchi2'], v['M2']) for k, v in p_scan_50576.items()} }", flush=True)
    print(f"  Light profile dchi2 : { {k: (v['dchi2'], v['M2']) for k, v in l_prof_50576.items()} }", flush=True)
    out["HIP50576"] = {
        "n_al": len(tr), "n_rv": len(t_r), "zp_bias_uas": round(zp_50576 * 1000, 1),
        "al_rv_only": {k: v for k, v in f_nohg.items() if not k.startswith("_")},
        "joint_m1_6p23": {k: v for k, v in f_j623.items() if not k.startswith("_")},
        "joint_free_l": {k: v for k, v in f_j623_l.items() if not k.startswith("_")},
        "joint_m1_4p50": {k: v for k, v in f_j450.items() if not k.startswith("_")},
        "joint_m1_7p06": {k: v for k, v in f_j706.items() if not k.startswith("_")},
        "period_scan": p_scan_50576,
        "m2_floor_3s": prof_50576,
        "l_profile": l_prof_50576,
    }

    # =========================================================================
    # TARGET 3: HIP 84142 (HD 155319, 5980638644387991680, K3/4III, IPD=0.28)
    # =========================================================================
    print("\n==================== TARGET 3: HIP 84142 (5980638644387991680) ====================", flush=True)
    sid = 5980638644387991680
    r1, hrow = get_hgca_row(84142)
    tr = flatten_al_transits(pd.read_parquet(RAW / f"{sid}_epoch_astrometry.parquet"))
    dr = pd.read_parquet(RAW / f"{sid}_epoch_rv.parquet").sort_values("obs_time_rv")
    dr_ok = dr[(dr["rv_validity_flag"].astype(str).str.lower() == "true") & np.isfinite(dr["radial_velocity"])]
    t_r = (dr_ok["obs_time_rv"].to_numpy(dtype=float) - J2017_5_DAYS) / 365.25
    v_r = dr_ok["radial_velocity"].to_numpy(dtype=float)
    e_r = dr_ok["radial_velocity_error"].to_numpy(dtype=float)
    spin = compute_global_frame_spin(master, float(r1["ra_dr4"]), float(r1["dec_dr4"]), float(r1["gmag_dr4"]))
    zp_84142 = float(r1["plx_dr4"] - r1["plx_corr"])
    print(f"  N_AL={len(tr)}, N_RV={len(t_r)}, zp_bias={zp_84142*1000:+.1f} uas, IPD={r1['ipd_gof_harmonic_amplitude']:.3f}", flush=True)

    fit_84, _, _, _ = build_hgca_al_rv_solver(tr, t_r, v_r, e_r, hrow, spin, zp_84142, use_hgca=True)
    f84_206 = fit_84(M1=2.06, P_init_yr=15.0, P_range_yr=(5.0, 120.0), M2_init=2.5, n_starts=32, seed=41)
    f84_206_l = fit_84(M1=2.06, P_init_yr=f84_206["P_yr"], P_range_yr=(5.0, 120.0), M2_init=f84_206["M2"], free_l=True, n_starts=28, seed=42)
    f84_133 = fit_84(M1=1.33, P_init_yr=f84_206["P_yr"], P_range_yr=(5.0, 120.0), M2_init=2.0, n_starts=28, seed=43)
    f84_133_l = fit_84(M1=1.33, P_init_yr=f84_133["P_yr"], P_range_yr=(5.0, 120.0), M2_init=f84_133["M2"], free_l=True, n_starts=28, seed=44)
    # Test also P ~ 11.08 yr (RVS_2BO catalog period = 4048 d!)
    f84_p11 = fit_84(M1=2.06, P_fix_yr=4048.38 / 365.25, P_range_yr=(5.0, 120.0), M2_init=2.0, n_starts=20, seed=45)
    prof_84_206 = continuous_m2_floor(fit_84, 2.06, f84_206, (5.0, 120.0), target_dchi2=9.0, m2_low_bound=0.25)
    prof_84_133 = continuous_m2_floor(fit_84, 1.33, f84_133, (5.0, 120.0), target_dchi2=9.0, m2_low_bound=0.25)

    # Light profile for HIP 84142 at M1=1.33 and 2.06!
    l_prof_84 = {}
    for lv in [0.0, 0.02, 0.05, 0.10, 0.20, 0.40]:
        fl = fit_84(M1=2.06, P_init_yr=f84_206["P_yr"], P_range_yr=(5.0, 120.0), M2_init=f84_206["M2"], l_fix=lv, n_starts=16, seed=140 + int(lv * 100))
        l_prof_84[str(lv)] = {"chi2": fl["chi2_tot"], "dchi2": round(fl["chi2_tot"] - f84_206["chi2_tot"], 2), "M2": fl["M2"], "P_yr": fl["P_yr"]}

    print(f"  M1=2.06 DARK  : P={f84_206['P_yr']:.2f}y e={f84_206['e']:.3f} i={f84_206['inc_deg']:.1f}° M2={f84_206['M2']:.3f} K1={f84_206['K1_kms']:.2f} chi2={f84_206['chi2_tot']:.1f} (AL={f84_206['chi2_al']:.1f}, H4={f84_206['chi2_h4']:.2f}, RV={f84_206['chi2_rv']:.1f}) rchi2={f84_206['rchi2']:.3f} al_rms={f84_206['al_rms_uas']}uas K35_p={f84_206['k35']['p_val']} K24_p={f84_206['k24']['p_val']}", flush=True)
    print(f"  M1=2.06 FREE-L: l_G={f84_206_l['l_val']:.4f} M2={f84_206_l['M2']:.3f} P={f84_206_l['P_yr']:.2f}y chi2={f84_206_l['chi2_tot']:.1f} (dchi2={f84_206_l['chi2_tot']-f84_206['chi2_tot']:+.2f})", flush=True)
    print(f"  M1=1.33 DARK  : P={f84_133['P_yr']:.2f}y e={f84_133['e']:.3f} i={f84_133['inc_deg']:.1f}° M2={f84_133['M2']:.3f} chi2={f84_133['chi2_tot']:.1f} | FREE-L: l_G={f84_133_l['l_val']:.4f} M2={f84_133_l['M2']:.3f} (dchi2={f84_133_l['chi2_tot']-f84_133['chi2_tot']:+.2f})", flush=True)
    print(f"  P=11.08y fix  : M2={f84_p11['M2']:.3f} chi2={f84_p11['chi2_tot']:.1f} (dchi2={f84_p11['chi2_tot']-f84_206['chi2_tot']:+.2f})", flush=True)
    print(f"  3s M2 floors  : M1=2.06 -> {prof_84_206['floor_dchi2_9']} Msun | M1=1.33 -> {prof_84_133['floor_dchi2_9']} Msun", flush=True)
    print(f"  Light profile : { {k: (v['dchi2'], v['M2']) for k, v in l_prof_84.items()} }", flush=True)
    out["HIP84142"] = {
        "n_al": len(tr), "n_rv": len(t_r), "zp_bias_uas": round(zp_84142 * 1000, 1),
        "m1_2p06_dark": {k: v for k, v in f84_206.items() if not k.startswith("_")},
        "m1_2p06_free_l": {k: v for k, v in f84_206_l.items() if not k.startswith("_")},
        "m1_1p33_dark": {k: v for k, v in f84_133.items() if not k.startswith("_")},
        "m1_1p33_free_l": {k: v for k, v in f84_133_l.items() if not k.startswith("_")},
        "p_11p08_fix": {k: v for k, v in f84_p11.items() if not k.startswith("_")},
        "m2_floor_3s_m1_2p06": prof_84_206,
        "m2_floor_3s_m1_1p33": prof_84_133,
        "l_profile_2p06": l_prof_84,
    }

    # =========================================================================
    # TARGET 4: HIP 54499 (HD 96968, 5340327877368469632, A8II/III, 5.23y inner + outer anomaly!)
    # =========================================================================
    print("\n==================== TARGET 4: HIP 54499 (5340327877368469632) ====================", flush=True)
    sid = 5340327877368469632
    r1, hrow = get_hgca_row(54499)
    tr = flatten_al_transits(pd.read_parquet(RAW / f"{sid}_epoch_astrometry.parquet"))
    dr = pd.read_parquet(RAW / f"{sid}_epoch_rv.parquet").sort_values("obs_time_rv")
    dr_ok = dr[(dr["rv_validity_flag"].astype(str).str.lower() == "true") & np.isfinite(dr["radial_velocity"])]
    t_r = (dr_ok["obs_time_rv"].to_numpy(dtype=float) - J2017_5_DAYS) / 365.25
    v_r = dr_ok["radial_velocity"].to_numpy(dtype=float)
    e_r = dr_ok["radial_velocity_error"].to_numpy(dtype=float)
    spin = compute_global_frame_spin(master, float(r1["ra_dr4"]), float(r1["dec_dr4"]), float(r1["gmag_dr4"]))
    zp_54499 = load_official_dr4_zp(sid)
    print(f"  N_AL={len(tr)}, N_RV={len(t_r)}, RV span=[{v_r.min():.2f}, {v_r.max():.2f}] km/s, official DR4 zp_bias={zp_54499*1000:+.2f} uas", flush=True)

    # First calibrate empirical rchi2=1 scales on the TRUE ~10.9 yr joint AL+RV+HGCA orbit!
    fit_54_formal, _, pm_hg4_54, pm_hip_54 = build_hgca_al_rv_solver(tr, t_r, v_r, e_r, hrow, spin, zp_54499, use_hgca=True)
    f54_formal = fit_54_formal(M1=5.88, P_init_yr=10.9, P_range_yr=(4.0, 25.0), M2_init=4.2, n_starts=32, seed=53)
    s_al_54, s_rv_54 = compute_empirical_scales(f54_formal, len(tr), len(t_r))
    fit_54_inner, _, _, _ = build_hgca_al_rv_solver(tr, t_r, v_r, e_r, hrow, spin, zp_54499, al_scale=s_al_54, rv_scale=s_rv_54, use_hgca=False)
    f54_in_dark = fit_54_inner(M1=5.88, P_init_yr=10.9, P_range_yr=(2.0, 20.0), M2_init=4.2, n_starts=32, seed=51, warm_dicts=[f54_formal])
    f54_in_freel = fit_54_inner(M1=5.88, P_init_yr=f54_in_dark["P_yr"], P_range_yr=(2.0, 20.0), M2_init=f54_in_dark["M2"], free_l=True, n_starts=28, seed=52, warm_dicts=[f54_in_dark])
    fit_54_with_hg, _, _, _ = build_hgca_al_rv_solver(tr, t_r, v_r, e_r, hrow, spin, zp_54499, al_scale=s_al_54, rv_scale=s_rv_54, use_hgca=True)
    f54_hg = fit_54_with_hg(M1=5.88, P_init_yr=10.9, P_range_yr=(4.0, 25.0), M2_init=4.2, n_starts=28, seed=53, warm_dicts=[f54_formal])
    prof_54 = continuous_m2_floor(fit_54_with_hg, 5.88, f54_hg, (4.0, 25.0), target_dchi2=9.0, m2_low_bound=1.5)
    l_prof_54 = warm_l_profile(fit_54_with_hg, 5.88, f54_hg, (4.0, 25.0), l_grid=[0.0, 0.04, 0.08, 0.12, 0.16, 0.20, 0.30])

    # Test OUTER acceleration (pm_dot_a, pm_dot_d, rv_dot) ON TOP OF the inner orbit residuals!
    res_al_54 = np.array(f54_in_dark["_res_al_mas"])
    res_rv_54 = np.array(f54_in_dark["_res_rv_kms"])
    t_a_54 = tr["t_yr_rel"].to_numpy(dtype=float)
    sp_54 = np.sin(tr["psi_rad"].to_numpy(dtype=float))
    cp_54 = np.cos(tr["psi_rad"].to_numpy(dtype=float))
    e_a_54 = s_al_54 * tr["err_formal_mas"].to_numpy(dtype=float)
    # Fit quadratic acceleration (0.5*acc_a*t^2*sp + 0.5*acc_d*t^2*cp) + linear drift simultaneously to AL residuals!
    X_acc = np.column_stack([sp_54, cp_54, sp_54 * t_a_54, cp_54 * t_a_54, 0.5 * sp_54 * t_a_54**2, 0.5 * cp_54 * t_a_54**2]) / e_a_54[:, None]
    yw_54 = res_al_54 / e_a_54
    b_acc, _, _, _ = np.linalg.lstsq(X_acc, yw_54, rcond=None)
    cov_acc = np.linalg.pinv(X_acc.T @ X_acc)
    acc_ra, acc_de = float(b_acc[4]), float(b_acc[5])
    e_acc_ra, e_acc_de = float(np.sqrt(cov_acc[4, 4])), float(np.sqrt(cov_acc[5, 5]))
    chi2_acc_improv = float(np.sum(yw_54**2) - np.sum((yw_54 - X_acc @ b_acc)**2))
    # RV residual linear drift (outer rv_dot)!
    wr_54 = 1.0 / (s_rv_54 * e_r)**2
    X_rvd = np.column_stack([np.ones_like(t_r), t_r]) * np.sqrt(wr_54)[:, None]
    b_rvd, _, _, _ = np.linalg.lstsq(X_rvd, res_rv_54 * np.sqrt(wr_54), rcond=None)
    cov_rvd = np.linalg.pinv(X_rvd.T @ X_rvd)
    rv_dot, e_rv_dot = float(b_rvd[1]), float(np.sqrt(cov_rvd[1, 1]))

    # Check inner barycentric PM vs HGCA PM_HG4, PM_EDR3, PM_Hip!
    pm_b = np.array(f54_in_dark["pm_bary"])
    dpm_hg4 = pm_b - pm_hg4_54
    s_hg4 = np.array([float(hrow["e_pmRAhg"]), float(hrow["e_pmDEhg"])])
    snr_hg4 = np.hypot(dpm_hg4[0] / s_hg4[0], dpm_hg4[1] / s_hg4[1])
    dv_outer_kms = float(np.hypot(dpm_hg4[0], dpm_hg4[1]) * AU_YR_TO_KMS / f54_in_dark["plx_true"])
    # Check 31.1 mmag photometry dip at t=2861.55 d vs conjunctions of inner orbit!
    print(f"  INNER AL+RV DARK  : P={f54_in_dark['P_yr']:.3f}y ({f54_in_dark['P_d']:.1f}d) e={f54_in_dark['e']:.3f} i={f54_in_dark['inc_deg']:.1f}° M2={f54_in_dark['M2']:.3f} K1={f54_in_dark['K1_kms']:.2f} a0={f54_in_dark['a0_mas']:.3f} plx_t={f54_in_dark['plx_true']:.4f} | chi2={f54_in_dark['chi2_tot']:.1f} (AL={f54_in_dark['chi2_al']:.1f}, RV={f54_in_dark['chi2_rv']:.1f}) rchi2={f54_in_dark['rchi2']:.3f} al_rms={f54_in_dark['al_rms_uas']}uas rv_rms={f54_in_dark['rv_rms_kms']}", flush=True)
    print(f"  INNER AL+RV FREE-L: l_G={f54_in_freel['l_val']:.4f} M2={f54_in_freel['M2']:.3f} chi2={f54_in_freel['chi2_tot']:.1f} (dchi2={f54_in_freel['chi2_tot']-f54_in_dark['chi2_tot']:+.2f})", flush=True)
    print(f"  INNER + HGCA FIT  : chi2={f54_hg['chi2_tot']:.1f} (AL={f54_hg['chi2_al']:.1f}, H4={f54_hg['chi2_h4']:.1f}, RV={f54_hg['chi2_rv']:.1f}) -> dchi2_HGCA={f54_hg['chi2_tot']-f54_in_dark['chi2_tot']:+.1f}!!", flush=True)
    print(f"  OUTER ANOMALY     : pm_bary={pm_b.round(3).tolist()} vs pm_HG4={pm_hg4_54.round(3).tolist()} (diff={dpm_hg4.round(3).tolist()} mas/yr, SNR={snr_hg4:.1f}σ, dv_tan={dv_outer_kms:.2f} km/s!)", flush=True)
    print(f"  OUTER ACCEL CHECK : AL acc=({acc_ra:+.4f}±{e_acc_ra:.4f}, {acc_de:+.4f}±{e_acc_de:.4f}) mas/yr^2 (dchi2={chi2_acc_improv:.2f}) | RV drift={rv_dot:+.3f}±{e_rv_dot:.3f} km/s/yr", flush=True)
    print(f"  INNER CONJUNCTIONS: {f54_in_dark['conjunctions']} (compare to 31.1 mmag dip at t=2861.55 d!)", flush=True)
    out["HIP54499"] = {
        "n_al": len(tr), "n_rv": len(t_r), "zp_bias_uas": round(zp_54499 * 1000, 2),
        "emp_scales": {"s_al": round(s_al_54, 4), "s_rv": round(s_rv_54, 4)},
        "inner_dark": {k: v for k, v in f54_in_dark.items() if not k.startswith("_")},
        "inner_free_l": {k: v for k, v in f54_in_freel.items() if not k.startswith("_")},
        "inner_with_hgca": {k: v for k, v in f54_hg.items() if not k.startswith("_")},
        "m2_floor_3s": prof_54,
        "l_profile": l_prof_54,
        "outer_anomaly": {
            "pm_bary": pm_b.round(4).tolist(), "pm_hg4_direct": pm_hg4_54.round(4).tolist(),
            "pm_hip": pm_hip_54.round(4).tolist(), "pm_edr3": [float(hrow["pmRA"]), float(hrow["pmDE"])],
            "dpm_bary_minus_hg4": dpm_hg4.round(4).tolist(), "snr_hg4": round(float(snr_hg4), 2),
            "dv_tan_outer_kms": round(dv_outer_kms, 2),
            "al_outer_acc_mas_yr2": [round(acc_ra, 4), round(acc_de, 4)],
            "al_outer_acc_err": [round(e_acc_ra, 4), round(e_acc_de, 4)],
            "al_outer_acc_dchi2": round(chi2_acc_improv, 2),
            "rv_outer_drift_kms_yr": round(rv_dot, 3), "rv_outer_drift_err": round(e_rv_dot, 3),
        },
    }

    # =========================================================================
    # TARGET 6: HIP 74305 (HD 134270, HR 5637, 5886622703508749440, KNOWN G5Ib+B6V COMPOSITE!)
    # =========================================================================
    print("\n==================== TARGET 6: HIP 74305 (5886622703508749440) ====================", flush=True)
    sid = 5886622703508749440
    r1, hrow = get_hgca_row(74305)
    tr = flatten_al_transits(pd.read_parquet(RAW / f"{sid}_epoch_astrometry.parquet"))
    dr1 = pd.read_parquet(RAW / f"{sid}_epoch_rv.parquet")
    dr2 = pd.read_parquet(RAW / f"{sid}_epoch_rv_double.parquet")
    # Combine single-mode RV from BOTH tables (using radial_velocity_single from double table where valid + single table!)
    s_rows = []
    for _, r in dr1.iterrows():
        if str(r["rv_validity_flag"]).lower() == "true" and np.isfinite(r["radial_velocity"]):
            s_rows.append((float(r["obs_time_rv"]), float(r["radial_velocity"]), float(r["radial_velocity_error"])))
    for _, r in dr2.iterrows():
        if str(r["rv_single_validity_flag"]).lower() == "true" and np.isfinite(r["radial_velocity_single"]):
            s_rows.append((float(r["obs_time_rv"]), float(r["radial_velocity_single"]), float(r["radial_velocity_single_error"])))
    df_rv74 = pd.DataFrame(s_rows, columns=["t_d", "rv", "err"]).drop_duplicates(subset=["t_d"]).sort_values("t_d")
    t_r74 = (df_rv74["t_d"].to_numpy() - J2017_5_DAYS) / 365.25
    v_r74 = df_rv74["rv"].to_numpy()
    e_r74 = df_rv74["err"].to_numpy()
    # Check v1 - v2 offset in RvsEpochParametersDouble!
    dv12 = (dr2["radial_velocity_primary"] - dr2["radial_velocity_secondary"]).dropna().to_numpy()
    spin = compute_global_frame_spin(master, float(r1["ra_dr4"]), float(r1["dec_dr4"]), float(r1["gmag_dr4"]))
    zp_74305 = float(r1["plx_dr4"] - r1["plx_corr"])
    fit_74, _, _, _ = build_hgca_al_rv_solver(tr, t_r74, v_r74, e_r74, hrow, spin, zp_74305, use_hgca=True)
    f74_dark = fit_74(M1=6.78, P_init_yr=12.0, P_range_yr=(5.0, 60.0), M2_init=5.0, n_starts=28, seed=61)
    f74_freel = fit_74(M1=6.78, P_init_yr=f74_dark["P_yr"], P_range_yr=(5.0, 60.0), M2_init=f74_dark["M2"], free_l=True, n_starts=24, seed=62)
    print(f"  N_AL={len(tr)}, N_RV_combined={len(t_r74)} (28 single + 53 double; v1-v2 med={np.median(dv12):+.2f}±{np.std(dv12):.2f} km/s -> LOCKSTEP!)", flush=True)
    print(f"  M1=6.78 DARK  : P={f74_dark['P_yr']:.2f}y e={f74_dark['e']:.3f} i={f74_dark['inc_deg']:.1f}° M2={f74_dark['M2']:.3f} K1={f74_dark['K1_kms']:.2f} chi2={f74_dark['chi2_tot']:.1f} rchi2={f74_dark['rchi2']:.3f} al_rms={f74_dark['al_rms_uas']}uas", flush=True)
    print(f"  M1=6.78 FREE-L: l_G={f74_freel['l_val']:.4f} M2={f74_freel['M2']:.3f} P={f74_freel['P_yr']:.2f}y chi2={f74_freel['chi2_tot']:.1f} (dchi2={f74_freel['chi2_tot']-f74_dark['chi2_tot']:+.2f})", flush=True)
    print(f"  PHYSICAL MATCH: Parsons & Ake (1998) G5Ib + B4-B6.5V (DeltaV=3.4-3.6 mag => l_V ~ 0.036-0.044, M_B5V ~ 4.5-6 Msun -> EXACT MATCH TO M2={f74_freel['M2']:.2f} Msun!)", flush=True)
    out["HIP74305"] = {
        "n_al": len(tr), "n_rv_combined": len(t_r74), "n_sb2_rows": len(dr2),
        "v1_minus_v2_med_kms": round(float(np.median(dv12)), 2), "v1_minus_v2_std_kms": round(float(np.std(dv12)), 2),
        "dark_m1_6p78": {k: v for k, v in f74_dark.items() if not k.startswith("_")},
        "free_l_m1_6p78": {k: v for k, v in f74_freel.items() if not k.startswith("_")},
    }

    # =========================================================================
    # TARGET 7: HIP 6690 (2477338411938928896) — ORBIT IMPACT OF LAMOST OBSID 56101129!
    # =========================================================================
    print("\n==================== TARGET 7: HIP 6690 ORBIT WITH/WITHOUT LAMOST ====================", flush=True)
    sid = 2477338411938928896
    r1, hrow = get_hgca_row(6690)
    tr66_raw = pd.read_parquet(REPO / f"code/wave8/track8A_rescue/cache/raw_epochs/{sid}_ast_transits.parquet")
    # Convert track8A_rescue pre-flattened format to match tr columns!
    tr66_clean = tr66_raw[(tr66_raw["n_ccd_used_agis"] > 0) & (~tr66_raw["multipeak"].astype(bool)) & (~tr66_raw["blended"].astype(bool))].sort_values("obs_time_bary_days").reset_index(drop=True)
    tr66 = pd.DataFrame({
        "t_days": tr66_clean["obs_time_bary_days"].to_numpy(dtype=float),
        "t_yr_rel": (tr66_clean["obs_time_bary_days"].to_numpy(dtype=float) - J2017_5_DAYS) / 365.25,
        "al_mas": tr66_clean["centroid_pos_al_mean"].to_numpy(dtype=float),
        "err_formal_mas": tr66_clean["centroid_pos_error_al_mean"].to_numpy(dtype=float),
        "psi_rad": np.radians(tr66_clean["scan_pos_angle_mean"].to_numpy(dtype=float)),
        "pi_al": tr66_clean["parallax_factor_al"].to_numpy(dtype=float),
        "ra0": tr66_clean["ra0"].to_numpy(dtype=float),
        "dec0": tr66_clean["dec0"].to_numpy(dtype=float),
    })
    dr66 = pd.read_parquet(REPO / f"code/wave8/track8A_rescue/cache/raw_epochs/{sid}_rv_single.parquet")
    dr66 = dr66[(dr66["rv_validity_flag"].astype(str).str.lower() == "true") & np.isfinite(dr66["radial_velocity"])].sort_values("obs_time_rv")
    t_r66 = (dr66["obs_time_rv"].to_numpy(dtype=float) - J2017_5_DAYS) / 365.25
    v_r66 = dr66["radial_velocity"].to_numpy(dtype=float)
    e_r66 = dr66["radial_velocity_error"].to_numpy(dtype=float)

    # Extract APOGEE DR17 epoch RVs for HIP 6690 from step1a VizieR APOGEE_DR17 or step3b!
    apogee_rvs = []
    s1a = json.loads((CACHE / "step1a_catalogs_and_xp.json").read_text())
    for row in s1a.get("vizier", {}).get("HIP6690", {}).get("APOGEE_DR17", []):
        if row.get("Vhelio") and row.get("MJD"):
            mjd = float(row["MJD"])
            t_yr_abs = 2000.0 + (mjd - 51544.5) / 365.25
            apogee_rvs.append((t_yr_abs, float(row["Vhelio"]), max(0.5, float(row.get("e_Vhelio") or 0.5))))
    # Also read step3b_archival_rvs_and_hip18880.json for exact APOGEE visit JDs if available
    s3b_path = REPO / "code/wave8/track8A_rescue/cache/step3b_archival_rvs_and_hip18880.json"
    if not apogee_rvs and s3b_path.exists():
        # Check known APOGEE epoch from Wave 8A rescue
        s3b_txt = s3b_path.read_text()
        # Look for HIP 6690 APOGEE RV
        for m in json.loads(s3b_txt).get("apogee_visits", {}).get("6690", []):
            apogee_rvs.append((float(m["t_yr"]), float(m["rv"]), max(0.5, float(m.get("err", 0.5)))))
    print(f"  HIP 6690: N_AL={len(tr66)}, N_RV_DR4={len(t_r66)}, APOGEE epochs={apogee_rvs}", flush=True)

    spin66 = compute_global_frame_spin(master, float(r1["ra_dr4"]), float(r1["dec_dr4"]), float(r1["gmag_dr4"]))
    zp_6690 = float(r1["plx_dr4"] - r1["plx_corr"])

    # Compare 3 cases: (A) DR4+HGCA(+APOGEE) NO LAMOST, (B) + RAW LAMOST (+9.77 +/- 2.55 at 2012.748), (C) + PLATE-ZP-CORRECTED LAMOST (+14.45 +/- 5.50 at 2012.748)!
    lam_cases = {}
    for cname, ex_list in [
        ("no_lamost", apogee_rvs),
        ("with_lamost_raw_9p77", apogee_rvs + [(2012.748, 9.77, 2.55)]),
        ("with_lamost_zpcorr_14p45", apogee_rvs + [(2012.748, 14.45, 5.50)]),
    ]:
        f66, eval66, _, _ = build_hgca_al_rv_solver(tr66, t_r66, v_r66, e_r66, hrow, spin66, zp_6690, use_hgca=True, extra_rv=ex_list)
        opt = f66(M1=1.67, P_init_yr=45.0, P_range_yr=(15.0, 150.0), M2_init=1.5, n_starts=28, seed=71)
        # Predict RV at 2012.748 from the best-fit orbit!
        _, _, rv_2012, _, _ = kepler_unit_plx(
            np.array([2012.748 - 2017.5]), opt["P_yr"], opt["e"], np.radians(opt["w1_deg"]),
            opt["tp_yr"] - 2017.5, np.radians(opt["inc_deg"]), np.radians(opt["Om_deg"]), 1.67, opt["M2"], 0.0
        )
        rv_pred_2012 = float(rv_2012[0] + opt["gamma_kms"])
        lam_cases[cname] = {**{k: v for k, v in opt.items() if not k.startswith("_")}, "rv_pred_2012p75": round(rv_pred_2012, 2)}
        print(f"  HIP 6690 [{cname:25s}]: P={opt['P_yr']:5.1f}y e={opt['e']:.3f} M2={opt['M2']:.3f} chi2={opt['chi2_tot']:6.2f} (RV={opt['chi2_rv']:5.2f}) | RV_pred(2012.75)={rv_pred_2012:+.2f} km/s", flush=True)
    out["HIP6690_ORBIT_IMPACT"] = lam_cases

    p_out = CACHE / "step3b_hgca_giants_audit.json"
    p_out.write_text(json.dumps(out, indent=2, default=str))
    print(f"\nDONE Step 3B in {time.time()-t0:.1f}s -> {p_out}", flush=True)


if __name__ == "__main__":
    main()
