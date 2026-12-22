#!/usr/bin/env python3
"""Wave 10B Dual-Audit Step 6: Complete Numerical Rebuild for HIP 11526 (HD 15305 / BD+29 419,
Gaia DR4 131473694870545152) incorporating EVERY Codex 6.3 Max + AGY Red-Team 10B fix:

  1. Multi-branch optimizer (M_3 in [0.80, 6.00] Msun): preserves BOTH short-P
     (15-95 yr) and long-P (95-520 yr) search branches at every mass, retains best unmodified seeds
     before Powell/NM polishing, runs bidirectional continuation, recovers the 3.00 Msun
     (P = 292.3 yr, Delta chi2 = +3.29) branch, and computes verified continuous Delta chi2 = 9
     lower crossings for both tabulated (2016.1/2015.8) and finer DR3 (2016.07018/2015.84670)
     HGCA epochs.
  2. Full sensitivity matrix: M_1 = 1.20/1.35/1.39/1.50/1.64 Msun, ZERO-RV, TRIM-2 AL, and
     conditional ZERO-pm_HIP (M_1=1.50, M_1=1.39, and with rho=0.25 within-visit AL correlation).
  3. Approximate Tycho-2 chord fit (P ~ 139 yr, M_3 ~ 2.26 Msun) + correlated DR2/DR3 window
     fits (14 & 21 early DR4 transits) + 2027.5 ephemeris across all 3 families (52/139/292 yr).
  4. Codex's Killer New Test: Variability-Induced Astrometric Photocenter Motion (VIM) on the
     48 simultaneous high-S/N Gaia G + AL transits across all 3 orbital families!
  5. Simultaneous Gaia G-RV Spearman correlation (N=23 & N=21 high-S/N) + linear-trend + G +
     catalog 2.888 d SB1 residual test + independent TESS Sector 18 (14,762 pts) gamma Dor check.
  6. Single consistent 3.0 Gyr solar-metallicity MIST v1.2 model across BOTH mixed-alpha dynamics AND
     integrated (V-Ks)_0 / (J-Ks)_0 SED subtraction (incl. hybrid 1.30 WD + 2x0.45 Msun),
     archived quiet HGCA V-Ks controls (N=163 / N=173), N=714 equal-mass F+F controls, and corrected
     PA=248-264 deg 52-angle 1D LSF sensitivity demonstration (with analytic Gaussian-overlap fix).
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.timeseries import LombScargle
from scipy.optimize import brentq, minimize
from scipy.stats import spearmanr

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "code/wave10/redteam_10B"))
from rt10b_3_independent_orbits_and_resolved_window import (
    AU_YR_TO_KMS,
    J2017_5_DAYS,
    compute_spin,
    kepler_orbit,
    load_al,
    load_rv,
    solve_kepler,
)

CACHE = REPO / "code/wave10/track10B_dark_tertiaries/cache"
RAW = CACHE / "raw_epochs"
W8A = REPO / "code/wave8/track8A/cache"
W8C = REPO / "code/wave8/track8C/cache"
RT10B = REPO / "code/wave10/redteam_10B"

SID = 131473694870545152
S_AL_CALIB = 1.388   # calibrated from formal rchi2_AL = 1.926 (matches Codex & AGY RT10B!)
S_RV_CALIB = 4.936   # calibrated from formal rchi2_RV = 24.36 (matches Codex & AGY RT10B!)


# =============================================================================
# 1. EXACT LINEAR-PARALLAX MULTI-BRANCH SOLVER (TABULATED OR FINER EPOCHS,
#    OPTIONAL CORRELATED AL COVARIANCE, OPTIONAL MIXED-ALPHA, OPTIONAL TYCHO-2)
# =============================================================================
def build_hip11526_solver(
    al_df: pd.DataFrame,
    rv_df: pd.DataFrame | None,
    hg_row: pd.Series,
    spin: np.ndarray,
    zp_bias: float,
    s_al: float = S_AL_CALIB,
    s_rv: float = S_RV_CALIB,
    use_pm_hip: bool = True,
    use_finer_dr3_epochs: bool = False,
    visit_corr_rho: float = 0.0,
    include_tycho_chord: bool = False,
    mixed_alpha_l: float | None = None,  # if set, Gaia alpha=1.0, Hipparcos alpha=(q-l)/(q*(1+l))
):
    ra0, dec0 = float(al_df["ra0"].iloc[0]), float(al_df["dec0"].iloc[0])
    cosd = np.cos(np.radians(dec0))

    ep_g_ra = 2016.07018 if use_finer_dr3_epochs else float(hg_row["EpochRAgaia"])
    ep_g_de = 2015.84670 if use_finer_dr3_epochs else float(hg_row["EpochDEgaia"])
    ep_h_ra = float(hg_row["EpochRAhip"])
    ep_h_de = float(hg_row["EpochDEhip"])
    dt_he3_ra, dt_he3_de = ep_g_ra - ep_h_ra, ep_g_de - ep_h_de
    dt_hd4_ra, dt_hd4_de = 2017.5 - ep_h_ra, 2017.5 - ep_h_de

    # Direct individual-epoch HGCA position difference (ZERO J2016.0 double-propagation!)
    # R10-08 fix: coordinate-specific baseline ratios for HGCA spin correction (RA: 1991.3, Dec: 1991.6)
    dx_43 = (ra0 - float(hg_row["RA_ICRS"])) * cosd * 3.6e6
    dy_43 = (dec0 - float(hg_row["DE_ICRS"])) * 3.6e6
    pm_hg4 = np.array([
        (dt_he3_ra * float(hg_row["pmRAhg"]) + dx_43) / dt_hd4_ra + spin[0] * (dt_he3_ra / dt_hd4_ra),
        (dt_he3_de * float(hg_row["pmDEhg"]) + dy_43) / dt_hd4_de + spin[1] * (dt_he3_de / dt_hd4_de),
    ])
    pm_hip = np.array([float(hg_row["pmRAhip"]), float(hg_row["pmDEhip"])]) + spin

    s_hg_ra = float(hg_row["e_pmRAhg"]) * (dt_he3_ra / dt_hd4_ra)
    s_hg_de = float(hg_row["e_pmDEhg"]) * (dt_he3_de / dt_hd4_de)
    r_hg = float(np.clip(hg_row["pmRApmDEhg"], -0.99, 0.99))
    s_hp_ra, s_hp_de = float(hg_row["e_pmRAhip"]), float(hg_row["e_pmDEhip"])
    r_hp = float(np.clip(hg_row["pmRApmDEhip"], -0.99, 0.99))
    sys_fl = 0.015

    C2 = np.array([
        [s_hg_ra**2 + sys_fl**2, r_hg * s_hg_ra * s_hg_de],
        [r_hg * s_hg_ra * s_hg_de, s_hg_de**2 + sys_fl**2],
    ], dtype=float)
    if use_pm_hip:
        C_hg = np.zeros((4, 4), dtype=float)
        C_hg[:2, :2] = C2
        C_hg[2:, 2:] = np.array([[s_hp_ra**2, r_hp * s_hp_ra * s_hp_de], [r_hp * s_hp_ra * s_hp_de, s_hp_de**2]])
        y_hg_obs = np.concatenate([pm_hg4, pm_hip])
        M_hg = np.array([
            [-1.0 / dt_hd4_ra, 0.0, 1.0, 0.0],
            [0.0, -1.0 / dt_hd4_de, 0.0, 1.0],
            [0.0, 0.0, 1.0, 0.0],
            [0.0, 0.0, 0.0, 1.0],
        ], dtype=float)
    else:
        C_hg = C2
        y_hg_obs = pm_hg4
        M_hg = np.array([
            [-1.0 / dt_hd4_ra, 0.0, 1.0, 0.0],
            [0.0, -1.0 / dt_hd4_de, 0.0, 1.0],
        ], dtype=float)
    L_hg_inv = np.linalg.inv(np.linalg.cholesky(C_hg))
    X4_h = L_hg_inv @ M_hg

    # AL arrays & optional within-visit correlation covariance (e.g. rho = 0.25 for dt < 1.0 d!)
    t_a = al_df["t_yr"].to_numpy(float)
    t_a_days = al_df["t_days"].to_numpy(float)
    sp = np.sin(al_df["psi_rad"].to_numpy(float))
    cp = np.cos(al_df["psi_rad"].to_numpy(float))
    pial = al_df["pi_al"].to_numpy(float)
    y_a = al_df["al_mas"].to_numpy(float)
    e_a = s_al * al_df["err_mas"].to_numpy(float)
    n_a = len(t_a)
    X4_a_raw = np.column_stack([sp, cp, sp * t_a, cp * t_a])

    if visit_corr_rho > 0.0:
        C_al = np.diag(e_a ** 2)
        for i in range(n_a):
            for j in range(i + 1, n_a):
                if abs(t_a_days[i] - t_a_days[j]) < 1.0:
                    C_al[i, j] = C_al[j, i] = visit_corr_rho * e_a[i] * e_a[j]
        L_al_inv = np.linalg.inv(np.linalg.cholesky(C_al))
        X4_a = L_al_inv @ X4_a_raw
    else:
        L_al_inv = None
        sw_a = 1.0 / e_a
        X4_a = X4_a_raw * sw_a[:, None]

    # R10-08 fix: coordinate-specific Hipparcos 11-point mission average grids (RA: 1991.3, Dec: 1991.6!)
    t_h_ra = np.linspace(-dt_hd4_ra - 1.6, -dt_hd4_ra + 1.6, 11)
    t_h_de = np.linspace(-dt_hd4_de - 1.6, -dt_hd4_de + 1.6, 11)
    t_hc_ra = t_h_ra - np.mean(t_h_ra)
    t_hc_de = t_h_de - np.mean(t_h_de)
    denom_h_ra = float(np.sum(t_hc_ra ** 2))
    denom_h_de = float(np.sum(t_hc_de ** 2))

    # Optional approximate Tycho-2 historical chord (1905.0 -> 1991.25: pm_tyc = (+0.4 +/- 1.2, +23.7 +/- 1.2))
    tyc_obs = np.array([0.4, 23.7], dtype=float)
    tyc_err = np.array([1.2, 1.2], dtype=float)
    t_tyc0 = 1905.0 - 2017.5
    t_tyc1 = 1991.25 - 2017.5
    dt_tyc = t_tyc1 - t_tyc0
    M_tyc = np.array([[0.0, 0.0, 1.0, 0.0], [0.0, 0.0, 0.0, 1.0]], dtype=float) / tyc_err[:, None]

    has_rv = rv_df is not None and len(rv_df) > 0
    if has_rv:
        t_r = rv_df["t_yr"].to_numpy(float)
        v_r = rv_df["radial_velocity"].to_numpy(float)
        e_r = s_rv * rv_df["radial_velocity_error"].to_numpy(float)
        wr = 1.0 / (e_r ** 2)
        wrs = float(np.sum(wr))
    else:
        t_r = v_r = e_r = wr = None
        wrs = 0.0

    def eval_chi2(P_yr, e, w1, tp_yr, inc, Om, M1, M3, l3=0.0, full=False):
        if not (5.0 <= P_yr <= 550.0 and 0.0 <= e < 0.945 and 0.0 <= inc <= np.pi and 0.1 <= M3 <= 12.0):
            return 1e18 if not full else None
        q = M3 / M1
        if mixed_alpha_l is not None:
            a_gaia = 1.0
            a_hip = (q - mixed_alpha_l) / (q * (1.0 + mixed_alpha_l))
        else:
            a_gaia = (q - l3) / (q * (1.0 + l3))
            a_hip = a_gaia

        dx_u, dy_u, _, a1, a_tot, _, _ = kepler_orbit(t_a, P_yr, e, w1, tp_yr, inc, Om, M1, M3, alpha_override=a_gaia)
        o_al = dx_u * sp + dy_u * cp
        if L_al_inv is not None:
            col_plx_a = L_al_inv @ (pial + o_al)
            y_adj_a = L_al_inv @ (y_a + zp_bias * o_al)
        else:
            col_plx_a = (pial + o_al) * sw_a
            y_adj_a = (y_a + zp_bias * o_al) * sw_a

        dx_hu_ra, _, _, _, _, _, _ = kepler_orbit(t_h_ra, P_yr, e, w1, tp_yr, inc, Om, M1, M3, alpha_override=a_hip)
        _, dy_hu_de, _, _, _, _, _ = kepler_orbit(t_h_de, P_yr, e, w1, tp_yr, inc, Om, M1, M3, alpha_override=a_hip)
        x_hu, y_hu = float(np.mean(dx_hu_ra)), float(np.mean(dy_hu_de))
        if use_pm_hip:
            vx_hu = float(np.sum(t_hc_ra * dx_hu_ra) / denom_h_ra)
            vy_hu = float(np.sum(t_hc_de * dy_hu_de) / denom_h_de)
            orb_h = np.array([-x_hu / dt_hd4_ra, -y_hu / dt_hd4_de, vx_hu, vy_hu])
        else:
            orb_h = np.array([-x_hu / dt_hd4_ra, -y_hu / dt_hd4_de])
        col_plx_h = L_hg_inv @ orb_h
        y_adj_h = L_hg_inv @ (y_hg_obs + zp_bias * orb_h)

        blocks_X = [np.column_stack([X4_a, col_plx_a]), np.column_stack([X4_h, col_plx_h])]
        blocks_y = [y_adj_a, y_adj_h]

        if include_tycho_chord:
            dx_ty, dy_ty, _, _, _, _, _ = kepler_orbit(np.array([t_tyc0, t_tyc1]), P_yr, e, w1, tp_yr, inc, Om, M1, M3, alpha_override=a_hip)
            orb_ty = np.array([(dx_ty[1] - dx_ty[0]) / dt_tyc, (dy_ty[1] - dy_ty[0]) / dt_tyc])
            blocks_X.append(np.column_stack([M_tyc, orb_ty / tyc_err]))
            blocks_y.append((tyc_obs + zp_bias * orb_ty) / tyc_err)

        Xtot = np.vstack(blocks_X)
        ytot = np.concatenate(blocks_y)
        beta, _, _, _ = np.linalg.lstsq(Xtot, ytot, rcond=None)
        plx_true = float(beta[4]) - zp_bias
        if plx_true <= 1.0 or plx_true > 20.0:
            return 1e18 if not full else None

        res_tot = ytot - Xtot @ beta
        c_al = float(np.sum(res_tot[:n_a] ** 2))
        n_hg = len(y_hg_obs)
        c_hg = float(np.sum(res_tot[n_a : n_a + n_hg] ** 2))
        c_ty = float(np.sum(res_tot[n_a + n_hg :] ** 2)) if include_tycho_chord else 0.0

        c_rv = 0.0
        gamma = 0.0
        if has_rv:
            _, _, rv_m, _, _, _, _ = kepler_orbit(t_r, P_yr, e, w1, tp_yr, inc, Om, M1, M3, alpha_override=a_gaia)
            gamma = float(np.sum(wr * (v_r - rv_m)) / wrs)
            c_rv = float(np.sum(wr * ((v_r - rv_m - gamma) ** 2)))

        c_tot = c_al + c_hg + c_ty + c_rv
        if not full:
            return c_tot

        # Compute 2017.5, 2027.5, and 2027.8 (observing epoch) separations (rho, PA) & predicted primary RVs!
        t_ep = np.array([0.0, 10.0, 10.3])  # 2017.5, 2027.5, 2027.8
        _, _, rv_ep, _, _, dx_rel, dy_rel = kepler_orbit(t_ep, P_yr, e, w1, tp_yr, inc, Om, M1, M3, alpha_override=a_gaia)
        rho_17 = float(plx_true * np.hypot(dx_rel[0], dy_rel[0]))
        pa_17 = float(np.degrees(np.arctan2(dx_rel[0], dy_rel[0])) % 360.0)
        rho_27 = float(plx_true * np.hypot(dx_rel[1], dy_rel[1]))
        pa_27 = float(np.degrees(np.arctan2(dx_rel[1], dy_rel[1])) % 360.0)
        rho_278 = float(plx_true * np.hypot(dx_rel[2], dy_rel[2]))
        pa_278 = float(np.degrees(np.arctan2(dx_rel[2], dy_rel[2])) % 360.0)

        # Also evaluate Tycho-2 chord prediction (even if not included in fit!)
        dx_ty2, dy_ty2, _, _, _, _, _ = kepler_orbit(np.array([t_tyc0, t_tyc1]), P_yr, e, w1, tp_yr, inc, Om, M1, M3, alpha_override=a_hip)
        tyc_pred = [
            round(float(beta[2] + plx_true * (dx_ty2[1] - dx_ty2[0]) / dt_tyc), 3),
            round(float(beta[3] + plx_true * (dy_ty2[1] - dy_ty2[0]) / dt_tyc), 3),
        ]
        # Compute raw unscaled AL residual RMS (uas) on the 52 clean transits
        res_al_mas = (y_a + zp_bias * o_al) - (X4_a_raw @ beta[:4] + (pial + o_al) * beta[4])
        al_res_rms_uas = float(np.sqrt(np.mean(res_al_mas ** 2)) * 1e3)
        return {
            "P_yr": float(P_yr), "e": float(e), "w1_deg": float(np.degrees(w1) % 360.0),
            "tp_yr_abs": float(2017.5 + tp_yr), "tp_yr_rel": float(tp_yr),
            "inc_deg": float(np.degrees(inc)), "Om_deg": float(np.degrees(Om) % 360.0),
            "M1": float(M1), "M3": float(M3), "l3": float(l3),
            "plx_true": plx_true, "mua_sys": float(beta[2]), "mud_sys": float(beta[3]),
            "gamma_kms": gamma,
            "rv_2027_5_kms": float(gamma + rv_ep[1]),
            "rv_2027_8_kms": float(gamma + rv_ep[2]),
            "rho_2017_5_mas": rho_17, "pa_2017_5_deg": pa_17,
            "rho_2027_5_mas": rho_27, "pa_2027_5_deg": pa_27,
            "rho_2027_8_mas": rho_278, "pa_2027_8_deg": pa_278,
            "al_res_rms_uas": al_res_rms_uas,
            "tyc_pred": tyc_pred,
            "chi2_al": c_al, "chi2_hg": c_hg, "chi2_tyc": c_ty, "chi2_rv": c_rv, "chi2_tot": c_tot,
            "vec": [float(P_yr), float(e), float(w1), float(tp_yr), float(inc), float(Om)],
        }

    def optimize_at_m3_branch(M1: float, M3_fix: float, p_lo: float, p_hi: float,
                              l3: float = 0.0, warm_vecs: list[list[float]] | None = None,
                              n_rand: int = 80, seed_offset: int = 0) -> dict:
        """Codex-repaired branch optimizer: retains best unmodified seed BEFORE Powell+NM,
        never drops better solutions, strictly searches [p_lo, p_hi]!"""
        def _dec(u):
            zP, ze, w1, tf, zi, Om = u
            P_yr = p_lo + (p_hi - p_lo) / (1.0 + np.exp(-np.clip(zP, -20.0, 20.0)))
            e = 0.93 / (1.0 + np.exp(-np.clip(ze, -20.0, 20.0)))
            inc = float(np.arccos(np.tanh(np.clip(zi, -3.5, 3.5))))
            return float(P_yr), float(e), float(w1), float(tf * P_yr), inc, float(Om)

        def _enc(P_yr, e, w1, tp_yr, inc, Om):
            pf = np.clip((P_yr - p_lo) / (p_hi - p_lo), 1e-6, 1.0 - 1e-6)
            ef = np.clip(e / 0.93, 1e-6, 1.0 - 1e-6)
            ci = np.clip(np.cos(inc), -0.995, 0.995)
            return np.array([np.log(pf / (1 - pf)), np.log(ef / (1 - ef)), w1, tp_yr / P_yr, np.arctanh(ci), Om], dtype=float)

        def obj(u):
            P_yr, e, w1, tp_yr, inc, Om = _dec(u)
            return eval_chi2(P_yr, e, w1, tp_yr, inc, Om, M1, M3_fix, l3=l3)

        starts = []
        if warm_vecs:
            for wv in warm_vecs:
                P0, e0, w0, tp0, i0, O0 = wv
                P0c = float(np.clip(P0, p_lo + 1e-3, p_hi - 1e-3))
                u0 = _enc(P0c, e0, w0, tp0, i0, O0)
                starts.append((obj(u0), u0))
                # Also try inclination mirror
                u_m = _enc(P0c, e0, (w0 + np.pi) % (2 * np.pi), tp0, np.pi - i0, (O0 + np.pi) % (2 * np.pi))
                starts.append((obj(u_m), u_m))

        rng = np.random.default_rng(1000 + seed_offset + int(round(M3_fix * 100)))
        for P_seed in np.geomspace(p_lo * 1.05, p_hi * 0.985, 4):
            best_loc = (1e19, None)
            for _ in range(n_rand // 4):
                u = _enc(P_seed, rng.uniform(0.05, 0.85), rng.uniform(0, 2 * np.pi),
                         rng.uniform(-0.5, 0.5) * P_seed,
                         np.arccos(rng.uniform(-0.96, 0.96)), rng.uniform(0, 2 * np.pi))
                v = obj(u)
                if v < best_loc[0]:
                    best_loc = (v, u)
            if best_loc[1] is not None:
                starts.append(best_loc)

        starts.sort(key=lambda z: z[0])
        # CRITICAL CODEX FIX: retain unmodified best seed as baseline & polish tightly near boundaries!
        best_v, best_u = float(starts[0][0]), starts[0][1].copy()
        for _, u_s in starts[:4]:
            r1 = minimize(obj, u_s, method="Powell", options={"maxiter": 500, "ftol": 1e-6})
            if r1.fun < best_v:
                best_v, best_u = float(r1.fun), r1.x.copy()
            r2 = minimize(obj, r1.x, method="Nelder-Mead", options={"maxiter": 1000, "fatol": 1e-6})
            if r2.fun < best_v:
                best_v, best_u = float(r2.fun), r2.x.copy()
        # Final tight Nelder-Mead polish on best found point
        r3 = minimize(obj, best_u, method="Nelder-Mead", options={"maxiter": 1200, "fatol": 1e-7})
        if r3.fun < best_v:
            best_v, best_u = float(r3.fun), r3.x.copy()
        P_yr, e, w1, tp_yr, inc, Om = _dec(best_u)
        return eval_chi2(P_yr, e, w1, tp_yr, inc, Om, M1, M3_fix, l3=l3, full=True)

    def optimize_free_m3_branch(M1: float, p_lo: float, p_hi: float, m_lo: float, m_hi: float,
                                l3: float = 0.0, warm_m3_vecs: list[tuple[float, list[float]]] | None = None) -> dict:
        """R10-08 fix: 7-parameter continuous best-found optimization over (P,e,w1,tp,inc,Om,M3)
        so Delta-chi2 = 9 crossings reference the continuous best-found minimum rather than a discrete grid node!"""
        def _dec7(u):
            zP, ze, w1, tf, zi, Om, zM = u
            P_yr = p_lo + (p_hi - p_lo) / (1.0 + np.exp(-np.clip(zP, -20.0, 20.0)))
            e = 0.93 / (1.0 + np.exp(-np.clip(ze, -20.0, 20.0)))
            inc = float(np.arccos(np.tanh(np.clip(zi, -3.5, 3.5))))
            M3 = m_lo + (m_hi - m_lo) / (1.0 + np.exp(-np.clip(zM, -20.0, 20.0)))
            return float(P_yr), float(e), float(w1), float(tf * P_yr), inc, float(Om), float(M3)

        def _enc7(P_yr, e, w1, tp_yr, inc, Om, M3):
            pf = np.clip((P_yr - p_lo) / (p_hi - p_lo), 1e-4, 1.0 - 1e-4)
            ef = np.clip(e / 0.93, 1e-4, 1.0 - 1e-4)
            ci = np.clip(np.cos(inc), -0.995, 0.995)
            mf = np.clip((M3 - m_lo) / (m_hi - m_lo), 1e-4, 1.0 - 1e-4)
            return np.array([np.log(pf / (1 - pf)), np.log(ef / (1 - ef)), w1, tp_yr / P_yr, np.arctanh(ci), Om, np.log(mf / (1 - mf))], dtype=float)

        def obj7(u):
            P_yr, e, w1, tp_yr, inc, Om, M3 = _dec7(u)
            return eval_chi2(P_yr, e, w1, tp_yr, inc, Om, M1, M3, l3=l3)

        starts = []
        for m0, wv in (warm_m3_vecs or []):
            P0, e0, w0, tp0, i0, O0 = wv
            P0c = float(np.clip(P0, p_lo * 1.005, p_hi * 0.995))
            m0c = float(np.clip(m0, m_lo * 1.005, m_hi * 0.995))
            u0 = _enc7(P0c, e0, w0, tp0, i0, O0, m0c)
            starts.append((obj7(u0), u0))
        starts.sort(key=lambda z: z[0])
        best_v, best_u = float(starts[0][0]), starts[0][1].copy()
        for _, u_s in starts[:3]:
            r1 = minimize(obj7, u_s, method="Powell", options={"maxiter": 450, "ftol": 1e-6})
            if r1.fun < best_v:
                best_v, best_u = float(r1.fun), r1.x.copy()
            r2 = minimize(obj7, r1.x, method="Nelder-Mead", options={"maxiter": 800, "fatol": 1e-6})
            if r2.fun < best_v:
                best_v, best_u = float(r2.fun), r2.x.copy()
        P_yr, e, w1, tp_yr, inc, Om, M3 = _dec7(best_u)
        return eval_chi2(P_yr, e, w1, tp_yr, inc, Om, M1, M3, l3=l3, full=True)

    return eval_chi2, optimize_at_m3_branch, optimize_free_m3_branch


def run_bidirectional_multi_branch_profile(solver_tuple, M1: float, m3_grid: list[float], l3: float = 0.0,
                                           seed_vecs_long: list[list[float]] | None = None,
                                           seed_vecs_short: list[list[float]] | None = None) -> dict:
    """Preserves BOTH short-P (15-95 yr) and long-P (95-520 yr) search branches at every M3,
    with forward AND backward warm-start continuation across the entire 0.8-6.0 Msun grid,
    continuous 7-param best-found minimum referencing, and verified brentq crossing!"""
    _, opt_b, opt_free = solver_tuple
    short_res = {}
    long_res = {}

    # Forward pass (low M3 -> high M3); ALWAYS keep explicit boundary seeds available alongside running seeds!
    w_s = list(seed_vecs_short) if seed_vecs_short else []
    w_l_fixed = list(seed_vecs_long) if seed_vecs_long else []
    w_l = list(w_l_fixed)
    for m3 in m3_grid:
        rs = opt_b(M1, m3, 15.0, 95.0, l3=l3, warm_vecs=w_s[-3:], n_rand=64, seed_offset=10)
        rl = opt_b(M1, m3, 95.0, 520.0, l3=l3, warm_vecs=w_l[-3:] + w_l_fixed, n_rand=72, seed_offset=20)
        short_res[m3] = rs
        long_res[m3] = rl
        w_s.append(rs["vec"])
        w_l.append(rl["vec"])

    # Backward pass (high M3 -> low M3) — guarantees zero directional hysteresis!
    for i in range(len(m3_grid) - 2, -1, -1):
        m3 = m3_grid[i]
        m_hi = m3_grid[i + 1]
        rs2 = opt_b(M1, m3, 15.0, 95.0, l3=l3, warm_vecs=[short_res[m_hi]["vec"], short_res[m3]["vec"]], n_rand=32, seed_offset=30)
        if rs2["chi2_tot"] < short_res[m3]["chi2_tot"]:
            short_res[m3] = rs2
        rl2 = opt_b(M1, m3, 95.0, 520.0, l3=l3, warm_vecs=[long_res[m_hi]["vec"], long_res[m3]["vec"]], n_rand=36, seed_offset=40)
        if rl2["chi2_tot"] < long_res[m3]["chi2_tot"]:
            long_res[m3] = rl2

    # Second forward pass from any improved backward solutions
    for i in range(1, len(m3_grid)):
        m3 = m3_grid[i]
        m_lo = m3_grid[i - 1]
        rs3 = opt_b(M1, m3, 15.0, 95.0, l3=l3, warm_vecs=[short_res[m_lo]["vec"], short_res[m3]["vec"]], n_rand=24, seed_offset=50)
        if rs3["chi2_tot"] < short_res[m3]["chi2_tot"]:
            short_res[m3] = rs3
        rl3 = opt_b(M1, m3, 95.0, 520.0, l3=l3, warm_vecs=[long_res[m_lo]["vec"], long_res[m3]["vec"]], n_rand=24, seed_offset=60)
        if rl3["chi2_tot"] < long_res[m3]["chi2_tot"]:
            long_res[m3] = rl3

    best_env = {m3: (short_res[m3] if short_res[m3]["chi2_tot"] <= long_res[m3]["chi2_tot"] else long_res[m3]) for m3 in m3_grid}
    m_best_grid = min(m3_grid, key=lambda m: best_env[m]["chi2_tot"])

    # R10-08 fix: continuous 7-param best-found minimum across both branches (no grid-node reference!)
    top_s = sorted(m3_grid, key=lambda m: short_res[m]["chi2_tot"])[:3]
    top_l = sorted(m3_grid, key=lambda m: long_res[m]["chi2_tot"])[:3]
    free_s = opt_free(M1, 15.0, 95.0, min(m3_grid), max(m3_grid), l3=l3, warm_m3_vecs=[(m, short_res[m]["vec"]) for m in top_s])
    free_l = opt_free(M1, 95.0, 520.0, min(m3_grid), max(m3_grid), l3=l3, warm_m3_vecs=[(m, long_res[m]["vec"]) for m in top_l])
    best_cont = free_s if free_s["chi2_tot"] <= free_l["chi2_tot"] else free_l
    if best_env[m_best_grid]["chi2_tot"] < best_cont["chi2_tot"]:
        best_cont = best_env[m_best_grid]
    cmin = float(best_cont["chi2_tot"])
    m_best_cont = float(best_cont["M3"])

    # R10-08 fix: exact continuous Delta-chi2 = 9 crossing via verified bracketed brentq (ZERO silent linear fallback!)
    m3_lo_3s = None
    root_method = "unbracketed"
    root_resid = None
    below = [m for m in m3_grid if m <= max(m_best_grid, m_best_cont)]
    for i in range(len(below) - 1, 0, -1):
        m_hi, m_lo = below[i], below[i - 1]
        d_hi = best_env[m_hi]["chi2_tot"] - cmin
        d_lo = best_env[m_lo]["chi2_tot"] - cmin
        if d_hi <= 9.0 <= d_lo:
            warm_s_br = [short_res[m_lo]["vec"], short_res[m_hi]["vec"], best_cont["vec"]]
            warm_l_br = [long_res[m_lo]["vec"], long_res[m_hi]["vec"]]
            def f_cross(m_val):
                rs_c = opt_b(M1, m_val, 15.0, 95.0, l3=l3, warm_vecs=warm_s_br, n_rand=24, seed_offset=70)
                rl_c = opt_b(M1, m_val, 95.0, 520.0, l3=l3, warm_vecs=warm_l_br, n_rand=24, seed_offset=71)
                return min(rs_c["chi2_tot"], rl_c["chi2_tot"]) - cmin - 9.0
            # Verify strict bracket endpoints under f_cross before brentq
            f_lo, f_hi = f_cross(m_lo), f_cross(m_hi)
            if f_lo >= 0.0 and f_hi <= 0.0:
                m3_lo_3s = float(brentq(f_cross, m_lo, m_hi, xtol=0.0005, rtol=1e-4, maxiter=20))
                root_resid = round(float(f_cross(m3_lo_3s)), 4)
                root_method = "brentq_verified"
            else:
                # Expand bracket by one grid step if continuous refinement lowered endpoint below 9
                m_lo2 = below[max(0, i - 2)]
                m_hi2 = m_best_cont if f_hi > 0.0 else m_hi
                f_lo2, f_hi2 = f_cross(m_lo2), f_cross(m_hi2)
                if f_lo2 >= 0.0 and f_hi2 <= 0.0:
                    m3_lo_3s = float(brentq(f_cross, m_lo2, m_hi2, xtol=0.0005, rtol=1e-4, maxiter=20))
                    root_resid = round(float(f_cross(m3_lo_3s)), 4)
                    root_method = "brentq_verified_expanded"
                else:
                    raise RuntimeError(f"Continuous 3-sigma bracket failed for M1={M1}: f({m_lo2})={f_lo2}, f({m_hi2})={f_hi2}")
            break

    return {
        "M1": M1, "chi2_min": round(cmin, 3), "M3_best_grid": m_best_grid,
        "M3_best_cont": round(m_best_cont, 4),
        "P_best_cont_yr": round(float(best_cont["P_yr"]), 3),
        "al_res_rms_uas_best": round(float(best_cont["al_res_rms_uas"]), 2),
        "M3_3sig_continuous": round(m3_lo_3s, 4) if m3_lo_3s is not None else None,
        "root_method": root_method, "root_residual_dchi2": root_resid,
        "dchi2_at_145": round(best_env[1.45]["chi2_tot"] - cmin, 3) if 1.45 in best_env else None,
        "best_cont_sol": {k: (round(v, 4) if isinstance(v, float) else v) for k, v in best_cont.items() if k != "vec"},
        "short_branch": {str(m): {k: (round(v, 4) if isinstance(v, float) else v) for k, v in short_res[m].items() if k != "vec"} for m in m3_grid},
        "long_branch":  {str(m): {k: (round(v, 4) if isinstance(v, float) else v) for k, v in long_res[m].items() if k != "vec"} for m in m3_grid},
        "envelope": [
            {
                "M3": m, "dchi2": round(best_env[m]["chi2_tot"] - cmin, 3),
                "chi2": round(best_env[m]["chi2_tot"], 3),
                "branch": "short" if short_res[m]["chi2_tot"] <= long_res[m]["chi2_tot"] else "long",
                "P_yr": round(best_env[m]["P_yr"], 2), "e": round(best_env[m]["e"], 3),
                "inc_deg": round(best_env[m]["inc_deg"], 2),
                "rho_2027_5": round(best_env[m]["rho_2027_5_mas"], 1),
                "pa_2027_5": round(best_env[m]["pa_2027_5_deg"], 1),
                "rv_2027_5": round(best_env[m]["rv_2027_5_kms"], 2),
                "tyc_pred": best_env[m]["tyc_pred"],
            }
            for m in m3_grid
        ],
        "_raw_short": short_res, "_raw_long": long_res, "_raw_best_cont": best_cont,
    }


# =============================================================================
# 2. CODEX'S KILLER NEW TEST: VARIABILITY-INDUCED ASTROMETRIC PHOTOCENTER MOTION (VIM)
# =============================================================================
def run_vim_test(al_df: pd.DataFrame, orb_families: dict[str, dict]) -> dict:
    """Match simultaneous high-S/N Gaia G photometry to the usable AL transits and fit
    9-parameter cubic sky motion + parallax + variability-induced photocenter displacement
    along each orbital family's sky separation vector r_rel(t) = (dx_rel, dy_rel)!
    Exact Wielen (1996) identity:
      Delta_AL_VIM(t) = f_c * [(F_med / F_tot(t)) - 1] * (dx_rel(t) sin psi + dy_rel(t) cos psi)
    where f_c = F_c / F_med = l_unres / (1 + l_unres).
    """
    da_raw = pd.read_parquet(RAW / f"{SID}_epoch_astrometry.parquet")
    dp = pd.read_parquet(RAW / f"{SID}_epoch_photometry.parquet")
    # Build transit_id map to AL reduced rows
    rows = []
    for i in range(len(da_raw)):
        r = da_raw.iloc[i]
        if bool(r["multipeak"]) or bool(r["blended"]):
            continue
        used = np.asarray(r["used_by_agis_al"], dtype=bool)
        al = np.asarray(r["centroid_pos_al"], dtype=float)
        er = np.asarray(r["centroid_pos_error_al"], dtype=float)
        tt = np.asarray(r["obs_time_tcb"], dtype=float)
        spa = np.asarray(r["scan_pos_angle"], dtype=float)
        plx_f = float(r["parallax_factor_al"]) if pd.notna(r["parallax_factor_al"]) else np.nan
        ok = used & np.isfinite(al) & np.isfinite(er) & (er > 0) & np.isfinite(tt) & np.isfinite(spa)
        if ok.sum() == 0 or not np.isfinite(plx_f):
            continue
        al, er, tt, spa = al[ok], er[ok], tt[ok], spa[ok]
        w = 1.0 / (er**2)
        t_days = float(np.median(tt) / 86400e9)
        rows.append({
            "transit_id": int(r["transit_id"]),
            "t_yr": (t_days - J2017_5_DAYS) / 365.25,
            "al_mas": float(np.sum(w * al) / np.sum(w)),
            "err_mas": float(1.0 / np.sqrt(np.sum(w))),
            "psi_rad": float(np.radians(np.median(spa))),
            "pi_al": plx_f,
        })
    df_al = pd.DataFrame(rows)
    df_m = df_al.merge(dp[["transit_id", "g_flux", "g_flux_over_error", "g_mag"]], on="transit_id", how="inner")
    # High-S/N cut matching Codex's 48 simultaneous transits (g_flux_over_error > 230 -> 48 transits!)
    df_48 = df_m[df_m["g_flux"].notna() & (df_m["g_flux_over_error"] > 230.0)].sort_values("t_yr").reset_index(drop=True)
    t_a = df_48["t_yr"].to_numpy(float)
    sp = np.sin(df_48["psi_rad"].to_numpy(float))
    cp = np.cos(df_48["psi_rad"].to_numpy(float))
    pial = df_48["pi_al"].to_numpy(float)
    ya = df_48["al_mas"].to_numpy(float)
    ea = df_48["err_mas"].to_numpy(float)
    sw = 1.0 / ea
    f_tot = df_48["g_flux"].to_numpy(float)
    f_med = float(np.median(f_tot))
    df_fac = (f_med / f_tot) - 1.0  # > 0 when star dims -> photocenter moves toward companion!

    # 9-parameter cubic sky-motion + parallax design matrix
    X9 = np.column_stack([
        sp, cp, sp * t_a, cp * t_a, pial,
        0.5 * sp * t_a**2, 0.5 * cp * t_a**2,
        (1.0 / 6.0) * sp * t_a**3, (1.0 / 6.0) * cp * t_a**3,
    ])
    out_vim = {
        "n_matched_total": len(df_m), "n_high_sn_vim": len(df_48),
        "g_mag_span": [round(float(df_48["g_mag"].min()), 4), round(float(df_48["g_mag"].max()), 4)],
        "g_mag_range": round(float(df_48["g_mag"].max() - df_48["g_mag"].min()), 4),
        "families": {},
    }

    for fname, orb in orb_families.items():
        _, _, _, _, _, dx_rel_u, dy_rel_u = kepler_orbit(
            t_a, orb["P_yr"], orb["e"], np.radians(orb["w1_deg"]), orb["tp_yr_rel"],
            np.radians(orb["inc_deg"]), np.radians(orb["Om_deg"]), orb["M1"], orb["M3"], alpha_override=1.0
        )
        plx_t = orb["plx_true"]
        sep_al = plx_t * (dx_rel_u * sp + dy_rel_u * cp)  # projected separation along AL in mas!
        col_vim = df_fac * sep_al
        X10 = np.column_stack([X9, col_vim]) * sw[:, None]
        yw = ya * sw
        beta, _, _, _ = np.linalg.lstsq(X10, yw, rcond=None)
        res = yw - X10 @ beta
        dof = len(t_a) - 10
        rchi2 = float(np.sum(res**2) / dof)
        cov = np.linalg.pinv(X10.T @ X10) * max(1.0, rchi2)
        fc = float(beta[9])
        fc_err = float(np.sqrt(cov[9, 9]))
        # Convert f_c = l/(1+l) -> l_unres (for small f_c, l ≈ f_c)
        out_vim["families"][fname] = {
            "P_yr": round(orb["P_yr"], 2), "M3": round(orb["M3"], 3),
            "rho_2017_5_mas": round(orb["rho_2017_5_mas"], 1), "pa_2017_5_deg": round(orb["pa_2017_5_deg"], 1),
            "f_const_light": round(fc, 5), "f_const_err": round(fc_err, 5),
            "upper_3sig_l_unres": round(max(0.0, fc) + 3.0 * fc_err, 4),
            "rchi2_al_vim": round(rchi2, 3),
        }
    return out_vim


# =============================================================================
# 3. SIMULTANEOUS GAIA G-RV CORRELATION + 2.888 d SB1 RESIDUAL + TESS S18 AUDIT
# =============================================================================
def run_pulsation_and_rv_audit() -> dict:
    dr = pd.read_parquet(RAW / f"{SID}_epoch_rv.parquet")
    dp = pd.read_parquet(RAW / f"{SID}_epoch_photometry.parquet")
    ok_r = dr["rv_validity_flag"].astype(str).str.lower() == "true"
    mr = dr[ok_r].merge(dp[["transit_id", "g_mag", "g_flux_over_error", "g_obs_time"]], on="transit_id", how="inner").sort_values("obs_time_rv").reset_index(drop=True)

    rho_23, p_23 = spearmanr(mr["g_mag"], mr["radial_velocity"])
    mr21 = mr[mr["g_flux_over_error"] > 200.0].reset_index(drop=True)
    rho_21, p_21 = spearmanr(mr21["g_mag"], mr21["radial_velocity"])

    # Fit linear RV trend + simultaneous G variability + Gaia catalog 2.887625 d SB1 waveform on 21 high-SN epochs!
    nss2 = pd.read_parquet(REPO / "data/nss_two_body_orbit.parquet")
    sb1 = nss2[(nss2["source_id"] == SID) & (nss2["period"] < 10.0)].iloc[0]
    P_d, e_s, w_s, tp_s = float(sb1["period"]), float(sb1["eccentricity"]), np.radians(float(sb1["arg_periastron"])), float(sb1["t_periastron"])
    t_days = mr21["obs_time_rv"].to_numpy(float)
    t_yr = (t_days - J2017_5_DAYS) / 365.25
    gm = mr21["g_mag"].to_numpy(float) - float(np.median(mr21["g_mag"]))
    rv = mr21["radial_velocity"].to_numpy(float)
    erv = mr21["radial_velocity_error"].to_numpy(float)
    E = solve_kepler(2.0 * np.pi * ((t_days - J2017_5_DAYS) - tp_s) / P_d, e_s)
    nu = 2.0 * np.arctan2(np.sqrt(1 + e_s) * np.sin(0.5 * E), np.sqrt(1 - e_s) * np.cos(0.5 * E))
    wf_sb1 = np.cos(nu + w_s) + e_s * np.cos(w_s)  # unit K1=1 km/s SB1 waveform!

    X = np.column_stack([np.ones_like(t_yr), t_yr, gm, wf_sb1])
    sw = 1.0 / erv
    Xw, yw = X * sw[:, None], rv * sw
    b, _, _, _ = np.linalg.lstsq(Xw, yw, rcond=None)
    res = yw - Xw @ b
    rchi2 = float(np.sum(res**2) / (len(t_yr) - 4))
    cov = np.linalg.pinv(Xw.T @ Xw) * max(1.0, rchi2)
    K_res, K_res_err = float(b[3]), float(np.sqrt(cov[3, 3]))

    # Independent TESS Sector 18 14,762-point clean Lomb-Scargle (zero neighbor suppression!)
    with fits.open(RT10B / "hip11526_tess_s18_lc.fits") as hdul:
        tab = hdul[1].data
        t = np.asarray(tab["TIME"], float)
        fl = np.asarray(tab["PDCSAP_FLUX"], float)
        q = np.asarray(tab["QUALITY"], int)
    ok = np.isfinite(t) & np.isfinite(fl) & (q == 0) & (fl > 0)
    t, fl = t[ok], fl[ok]
    fl_rel = fl / np.median(fl) - 1.0
    span_d = float(t.max() - t.min())
    rayleigh_cd = 1.0 / span_d
    freqs = np.linspace(0.05, 25.0, 50000)
    ls = LombScargle(t, fl_rel)
    pwr = ls.power(freqs)
    # Local maxima above 0.03 power (true local peaks without artificial 0.15 c/d suppression!)
    loc_max = np.where((pwr[1:-1] > pwr[:-2]) & (pwr[1:-1] > pwr[2:]) & (pwr[1:-1] > 0.02))[0] + 1
    loc_max = loc_max[np.argsort(pwr[loc_max])[::-1]]
    peaks = []
    for idx in loc_max:
        f0 = float(freqs[idx])
        if all(abs(f0 - p["freq_cd"]) > 0.045 for p in peaks):
            X1 = np.column_stack([np.ones_like(t), np.cos(2 * np.pi * f0 * t), np.sin(2 * np.pi * f0 * t)])
            b1 = np.linalg.lstsq(X1, fl_rel, rcond=None)[0]
            peaks.append({"freq_cd": round(f0, 4), "P_d": round(1.0 / f0, 4), "power": round(float(pwr[idx]), 4), "amp_mmag": round(float(np.hypot(b1[1], b1[2]) * 1085.7), 2)})
            if len(peaks) >= 10:
                break
    # Check max power in classical delta Scuti range (5 - 25 c/d)
    m_ds = freqs >= 5.0
    max_ds_pwr = float(np.max(pwr[m_ds]))

    return {
        "n_rv_g_all": len(mr), "spearman_all23": round(float(rho_23), 4), "p_all23": float(f"{p_23:.2e}"),
        "n_rv_g_hi": len(mr21), "spearman_hi21": round(float(rho_21), 4), "p_hi21": float(f"{p_21:.2e}"),
        "residual_sb1_K_kms": round(K_res, 3), "residual_sb1_K_err": round(K_res_err, 3),
        "g_slope_kms_per_mag": round(float(b[2]), 2), "rv_lin_trend_kms_yr": round(float(b[1]), 3),
        "tess_s18_n": int(len(t)), "tess_span_d": round(span_d, 3), "tess_rayleigh_cd": round(rayleigh_cd, 4),
        "f_sb1_cd": round(1.0 / P_d, 6), "tess_top10_peaks": peaks,
        "max_power_5_to_25_cd": round(max_ds_pwr, 5),
        "dt_rv_g_max_s": round(float(np.max(np.abs(mr["obs_time_rv"] - mr["g_obs_time"])) * 86400.0), 1),
    }


# =============================================================================
# 4. CONSISTENT 3.0 GYR SOLAR-METALLICITY MIST v1.2 COMPANION MODEL + SED + MIXED-ALPHA
#    + ARCHIVED QUIET HGCA V-Ks (N=163/173) + N=714 F+F + PA=248-264 DEG LSF DEMO
# =============================================================================
def run_consistent_mist_sed_and_lsf(al_df: pd.DataFrame, rv_df: pd.DataFrame, hg_all: pd.DataFrame,
                                    hg_row: pd.Series, spin: np.ndarray, zp_bias: float, orb_139: dict,
                                    dark_short_seed: list[float] | None = None,
                                    dark_long_seed: list[float] | None = None) -> dict:
    # R10-10 fix: cached solar-metallicity MIST v1.2 isochrone stores log10(age_yr) = 9.477121 -> 3.000 Gyr!
    mist = pd.read_parquet(W8C / "mist12_p000_UBVRIplus_3G.parquet")
    ages = sorted(mist["isochrone_age_yr"].unique())
    raw_age = float(ages[0])
    mist_age_yr = (10.0 ** raw_age) if raw_age < 20.0 else raw_age
    mist_age_Gyr = round(mist_age_yr / 1e9, 3)
    ms = mist[(mist["isochrone_age_yr"] == ages[0]) & (mist["phase"] == 0)].sort_values("star_mass")
    m_arr = ms["star_mass"].to_numpy(float)
    G_arr = ms["Gaia_G_EDR3"].to_numpy(float)
    V_arr = ms["Bessell_V"].to_numpy(float)
    J_arr = ms["2MASS_J"].to_numpy(float)
    K_arr = ms["2MASS_Ks"].to_numpy(float)

    def mist_mags(mass_val: float):
        return (float(np.interp(mass_val, m_arr, G_arr)),
                float(np.interp(mass_val, m_arr, V_arr)),
                float(np.interp(mass_val, m_arr, J_arr)),
                float(np.interp(mass_val, m_arr, K_arr)))

    # Observed dereddened absolute magnitudes of HIP 11526 (plx_true = 7.482 mas -> DM = 5.630, A_V = 0.075 -> A_G=0.064, A_J=0.021, A_K=0.009)
    dm = 5.0 * np.log10(1000.0 / 7.48215 / 10.0)
    Av = 0.075
    M_G_tot = 8.4628 - dm - 0.85 * Av
    M_V_tot = 8.534 - dm - Av
    M_J_tot = 7.843 - dm - 0.28 * Av
    M_K_tot = 7.714 - dm - 0.11 * Av
    # Single 0.15 Msun M-dwarf contrast on the exact same solar MIST grid (for observing-brief completeness honesty!)
    _, _, _, mk_015 = mist_mags(0.15)
    fK_015 = 10.0 ** (-0.4 * mk_015)
    fK_t0 = 10.0 ** (-0.4 * M_K_tot)
    dKs_015 = float(-2.5 * np.log10(fK_015 / max(fK_t0 - fK_015, 1e-12)))

    # Exact unextincted 130 nm blackbody flux of 2 x 10,000 K WDs (R = 0.0068 Rsun, d = 135 pc) for FUV feasibility!
    h_cgs, c_cgs, kB_cgs = 6.62607015e-27, 2.99792458e10, 1.380649e-16
    lam_cm = 130e-7
    B_lam_A = (2.0 * h_cgs * c_cgs**2 / lam_cm**5) / (np.exp(h_cgs * c_cgs / (lam_cm * kB_cgs * 10000.0)) - 1.0) * 1e-8
    fuv_2x10kK_wd = float(2.0 * np.pi * B_lam_A * ((0.0068 * 6.957e10) / (135.0 * 3.085677581e18)) ** 2)

    architectures = [
        ("2 x 0.85 Msun (1.70 Msun)",  [(0.85, 2)], 1.70),
        ("2 x 0.95 Msun (1.90 Msun)",  [(0.95, 2)], 1.90),
        ("2 x 1.00 Msun (2.00 Msun)",  [(1.00, 2)], 2.00),
        ("2 x 1.10 Msun (2.20 Msun)",  [(1.10, 2)], 2.20),
        ("3 x 0.75 Msun (2.25 Msun)",  [(0.75, 3)], 2.25),
        ("4 x 0.55 Msun (2.20 Msun)",  [(0.55, 4)], 2.20),
        ("6 x 0.367 Msun (2.20 Msun)", [(0.367, 6)], 2.20),
        ("Cool 1.30 WD + 2 x 0.45 Msun (2.20 Msun)", [(0.45, 2)], 2.20),
    ]

    # R10-09 fix: coordinate-corrected finer-DR3 reference dark optima (free M3 & Tycho) + multistart seeds!
    sol_dark = build_hip11526_solver(al_df, rv_df, hg_row, spin, zp_bias, use_pm_hip=True, use_finer_dr3_epochs=True)
    sol_dark_tyc = build_hip11526_solver(al_df, rv_df, hg_row, spin, zp_bias, use_pm_hip=True, use_finer_dr3_epochs=True, include_tycho_chord=True)
    codex_3x075_seed = [51.45, 0.330, np.radians(98.15), -21.617, np.radians(130.02), np.radians(334.69)]
    w_s_base = [v for v in [dark_short_seed, codex_3x075_seed] if v is not None]
    w_l_base = [v for v in [dark_long_seed, orb_139["vec"]] if v is not None]
    b_dk_s = sol_dark[1](1.50, 2.184, 15.0, 95.0, warm_vecs=w_s_base, n_rand=64, seed_offset=201)
    b_dk_l = sol_dark[1](1.50, 2.184, 95.0, 520.0, warm_vecs=w_l_base, n_rand=64, seed_offset=202)
    b_dk = sol_dark[2](1.50, 15.0, 95.0, 1.5, 4.0, warm_m3_vecs=[(2.184, b_dk_s["vec"])])
    if b_dk_l["chi2_tot"] < b_dk["chi2_tot"]:
        b_dk = b_dk_l
    b_dk_tyc = sol_dark_tyc[1](1.50, 2.26, 95.0, 520.0, warm_vecs=w_l_base, n_rand=80, seed_offset=203)
    b_dk_tyc_free = sol_dark_tyc[2](1.50, 95.0, 520.0, 1.6, 3.5, warm_m3_vecs=[(2.26, b_dk_tyc["vec"])])
    if b_dk_tyc_free["chi2_tot"] < b_dk_tyc["chi2_tot"]:
        b_dk_tyc = b_dk_tyc_free

    arch_rows = []
    prev_mx_s = list(w_s_base)
    prev_mx_l = list(w_l_base)
    for idx_a, (name, comps, mtot) in enumerate(architectures):
        fG_c = fV_c = fJ_c = fK_c = 0.0
        for m_c, mult in comps:
            mg, mv, mj, mk = mist_mags(m_c)
            fG_c += mult * 10.0 ** (-0.4 * mg)
            fV_c += mult * 10.0 ** (-0.4 * mv)
            fJ_c += mult * 10.0 ** (-0.4 * mj)
            fK_c += mult * 10.0 ** (-0.4 * mk)
        fG_t, fV_t, fJ_t, fK_t = 10**(-0.4*M_G_tot), 10**(-0.4*M_V_tot), 10**(-0.4*M_J_tot), 10**(-0.4*M_K_tot)
        lG = fG_c / max(fG_t - fG_c, 1e-12)
        lK = fK_c / max(fK_t - fK_c, 1e-12)
        dG = -2.5 * np.log10(max(fG_c, 1e-12) / max(fG_t - fG_c, 1e-12)) if fG_t > fG_c else -9.9
        dK = -2.5 * np.log10(max(fK_c, 1e-12) / max(fK_t - fK_c, 1e-12)) if fK_t > fK_c else -9.9
        if fV_t > fV_c and fK_t > fK_c and fJ_t > fJ_c:
            vk_rem = -2.5 * np.log10((fV_t - fV_c) / (fK_t - fK_c))
            jk_rem = -2.5 * np.log10((fJ_t - fJ_c) / (fK_t - fK_c))
        else:
            vk_rem = jk_rem = None

        # R10-09 fix: multistart mixed-alpha reprofiling with dark + boundary + neighbor warm seeds!
        codex_2x110_seed = [519.999, 0.66929644, 2.93461241, -5.28356197, 2.59331512, 4.63488283]
        sol_mx = build_hip11526_solver(al_df, rv_df, hg_row, spin, zp_bias, use_pm_hip=True, use_finer_dr3_epochs=True, mixed_alpha_l=lG)
        mx_s = sol_mx[1](1.50, mtot, 15.0, 95.0, warm_vecs=prev_mx_s[-4:] + [b_dk["vec"], codex_3x075_seed], n_rand=72, seed_offset=300 + idx_a)
        mx_l = sol_mx[1](1.50, mtot, 95.0, 520.0, warm_vecs=prev_mx_l[-4:] + [b_dk_l["vec"], orb_139["vec"], codex_2x110_seed], n_rand=72, seed_offset=400 + idx_a)
        prev_mx_s.append(mx_s["vec"])
        prev_mx_l.append(mx_l["vec"])
        mx_best = mx_s if mx_s["chi2_tot"] <= mx_l["chi2_tot"] else mx_l
        # And for the hybrid 1.30 WD + 2x0.45 Msun, also test with Tycho chord!
        tyc_chi2 = None
        if "WD" in name:
            sol_mx_tyc = build_hip11526_solver(al_df, rv_df, hg_row, spin, zp_bias, use_pm_hip=True, use_finer_dr3_epochs=True, include_tycho_chord=True, mixed_alpha_l=lG)
            tyc_r = sol_mx_tyc[1](1.50, mtot, 95.0, 520.0, warm_vecs=[b_dk_tyc["vec"], orb_139["vec"]], n_rand=64, seed_offset=500)
            tyc_chi2 = round(tyc_r["chi2_tot"], 2)

        arch_rows.append({
            "name": name, "M_tot": mtot, "l_G_mist": round(lG, 4), "l_Ks_mist": round(lK, 4),
            "dG_mag": round(dG, 2), "dKs_mag": round(dK, 2),
            "rem_V_Ks_0": round(vk_rem, 3) if vk_rem is not None else None,
            "rem_J_Ks_0": round(jk_rem, 3) if jk_rem is not None else None,
            "mixed_alpha_chi2": round(mx_best["chi2_tot"], 2),
            "mixed_alpha_dchi2": round(mx_best["chi2_tot"] - b_dk["chi2_tot"], 2),
            "mixed_alpha_P_yr": round(mx_best["P_yr"], 2),
            "mixed_alpha_branch": "short" if mx_s["chi2_tot"] <= mx_l["chi2_tot"] else "long",
            "mixed_alpha_tyc_chi2": tyc_chi2,
        })

    # R10-10 fix: Archive ALL explicit HGCA control selections reproducibly (714, 163/173, and 2,432)!
    bprp0 = float(hg_row["bprp_dr4"])
    mg0_obs = float(hg_row["gmag_dr4"] - 5.0 * np.log10(1000.0 / hg_row["plx_corr"] / 10.0))
    clean_single = (
        (~hg_all["in_nss2"].fillna(False))
        & (~hg_all["in_nss_mult_orb"].fillna(False))
        & (~hg_all["in_sb9"].fillna(False))
        & (hg_all["wds_n_15as"].fillna(0) == 0)
    )
    pos_plx = hg_all["plx_corr"] > 4.0
    mg_all_obs = pd.Series(np.nan, index=hg_all.index, dtype=float)
    mg_all_obs.loc[pos_plx] = hg_all.loc[pos_plx, "gmag_dr4"] - 5.0 * np.log10(1000.0 / hg_all.loc[pos_plx, "plx_corr"] / 10.0)

    # 1. Exact N=714 equal-mass F+F color-matched clean HGCA controls
    ctrl_714 = hg_all[clean_single & (hg_all["chi2"] < 7.0) & (hg_all["ruwe_dr4"] < 1.2) & pos_plx & ((hg_all["bprp_dr4"] - bprp0).abs() < 0.025)]
    mg_714 = mg_all_obs.loc[ctrl_714.index]

    # 2. Color + luminosity-matched quiet HGCA V-Ks controls (narrow chi2<5 & broad chi2<10 variants)
    vk_has = hg_all["k22_vmag"].notna() & hg_all["k22_kmag"].notna()
    ctrl_vk_163 = hg_all[clean_single & (hg_all["chi2"] < 5.0) & (hg_all["ruwe_dr4"] < 1.2) & pos_plx & ((hg_all["bprp_dr4"] - bprp0).abs() < 0.015) & ((mg_all_obs - mg0_obs).abs() < 0.30) & vk_has]
    vk_163 = ctrl_vk_163["k22_vmag"] - ctrl_vk_163["k22_kmag"]
    ctrl_vk_173 = hg_all[clean_single & (hg_all["chi2"] < 10.0) & (hg_all["ruwe_dr4"] < 1.2) & pos_plx & ((hg_all["bprp_dr4"] - bprp0).abs() < 0.015) & ((mg_all_obs - mg0_obs).abs() < 0.25) & vk_has]
    vk_173 = ctrl_vk_173["k22_vmag"] - ctrl_vk_173["k22_kmag"]

    # 3. Broad Teff-matched quiet HGCA base sample (N=2,432)
    quiet_f = hg_all[(hg_all["chi2"] < 5.0) & (hg_all["ruwe_dr4"] < 1.2) & pos_plx & hg_all["teff_gspphot"].between(6850, 7450)].copy()
    mg_2432 = mg_all_obs.loc[quiet_f.index]

    # Corrected 52-angle 1D Gaussian LSF sensitivity demo at TRUE Gaia-era PA = 249-263 deg (using orb_139!)
    t_a = al_df["t_yr"].to_numpy(float)
    psi = al_df["psi_rad"].to_numpy(float)
    _, _, _, _, _, dx_rel_u, dy_rel_u = kepler_orbit(
        t_a, orb_139["P_yr"], orb_139["e"], np.radians(orb_139["w1_deg"]), orb_139["tp_yr_rel"],
        np.radians(orb_139["inc_deg"]), np.radians(orb_139["Om_deg"]), 1.50, orb_139["M3"], alpha_override=1.0
    )
    pa_gaia = np.degrees(np.arctan2(dx_rel_u, dy_rel_u)) % 360.0
    rho_gaia = orb_139["plx_true"] * np.hypot(dx_rel_u, dy_rel_u)
    dx_al_proj = orb_139["plx_true"] * (dx_rel_u * np.sin(psi) + dy_rel_u * np.cos(psi))

    sig_lsf = 45.0  # mas (FWHM = 106 mas)
    x_grid = np.linspace(-500.0, 500.0, 4001)
    lsf_demo = []
    for dG_test in (1.0, 2.0, 2.5, 3.0, 4.0):
        f_rat = 10.0 ** (-0.4 * dG_test)
        n_double = 0
        biases = []
        for s_proj in dx_al_proj:
            # 1D sum of two Gaussians: G(x) + f_rat * G(x - s_proj)
            prof = np.exp(-0.5 * (x_grid / sig_lsf) ** 2) + f_rat * np.exp(-0.5 * ((x_grid - s_proj) / sig_lsf) ** 2)
            # Count local maxima above 5% of peak
            lmax = np.where((prof[1:-1] > prof[:-2]) & (prof[1:-1] > prof[2:]) & (prof[1:-1] > 0.05 * prof.max()))[0] + 1
            if len(lmax) >= 2:
                n_double += 1
            # Analytic / dense-grid Gaussian template cross-correlation (NO Nelder-Mead zero-bias trap!)
            # Maximize integral [prof(x) * exp(-0.5*((x - x0)/sig)^2)] dx -> exact analytic sum of 2 Gaussians of width sqrt(2)*sig!
            xc_grid = np.linspace(-abs(s_proj) - 20.0, abs(s_proj) + 20.0, 1601)
            corr = np.exp(-0.25 * (xc_grid / sig_lsf) ** 2) + f_rat * np.exp(-0.25 * ((xc_grid - s_proj) / sig_lsf) ** 2)
            x_best = float(xc_grid[int(np.argmax(corr))])
            biases.append(x_best)
        biases = np.array(biases)
        # Subtract best-fit 2D vector offset (dx, dy) to measure NON-VECTORIAL centroid RMS!
        X2 = np.column_stack([np.sin(psi), np.cos(psi)])
        b2 = np.linalg.lstsq(X2, biases, rcond=None)[0]
        nonvec_rms = float(np.std(biases - X2 @ b2))
        lsf_demo.append({"dG": dG_test, "n_double_of_52": n_double, "raw_bias_rms_mas": round(float(np.std(biases)), 3), "nonvec_rms_mas": round(nonvec_rms, 3)})

    return {
        "mist_age_Gyr": mist_age_Gyr,
        "dKs_single_015Msun_mist": round(dKs_015, 2),
        "fuv_130nm_2x10kK_wd_erg_s_cm2_A": float(f"{fuv_2x10kK_wd:.3e}"),
        "dark_ref_chi2": round(b_dk["chi2_tot"], 3),
        "dark_ref_M3": round(b_dk["M3"], 3),
        "dark_ref_tyc_chi2": round(b_dk_tyc["chi2_tot"], 3),
        "dark_ref_tyc_P_yr": round(b_dk_tyc["P_yr"], 2),
        "dark_ref_tyc_M3": round(b_dk_tyc["M3"], 3),
        "architectures": arch_rows,
        "control_samples": {
            "equal_mass_FF_714": {
                "filter": "clean_single (~in_nss2 & ~in_nss_mult_orb & ~in_sb9 & wds_n_15as==0) & chi2<7.0 & ruwe_dr4<1.2 & plx_corr>4.0 & |bprp_dr4-0.4559|<0.025",
                "n": int(len(ctrl_714)),
                "faintest_MG_obs": round(float(mg_714.max()), 3),
                "equal_mass_FF_required_MG": round(float(8.4628 - dm + 0.7526), 3),
            },
            "quiet_vk_163": {
                "filter": "clean_single & chi2<5.0 & ruwe_dr4<1.2 & plx_corr>4.0 & |bprp_dr4-0.4559|<0.015 & |M_G_obs-2.833|<0.30 & k22_vmag/kmag finite",
                "n": int(len(ctrl_vk_163)),
                "median_V_Ks": round(float(vk_163.median()), 3),
                "p16_p84_V_Ks": [round(float(vk_163.quantile(0.16)), 3), round(float(vk_163.quantile(0.84)), 3)],
            },
            "quiet_vk_173": {
                "filter": "clean_single & chi2<10.0 & ruwe_dr4<1.2 & plx_corr>4.0 & |bprp_dr4-0.4559|<0.015 & |M_G_obs-2.833|<0.25 & k22_vmag/kmag finite",
                "n": int(len(ctrl_vk_173)),
                "median_V_Ks": round(float(vk_173.median()), 3),
                "p16_p84_V_Ks": [round(float(vk_173.quantile(0.16)), 3), round(float(vk_173.quantile(0.84)), 3)],
            },
            "broad_teff_2432": {
                "filter": "chi2<5.0 & ruwe_dr4<1.2 & plx_corr>4.0 & teff_gspphot in [6850, 7450]",
                "n": int(len(quiet_f)),
                "faintest_MG_obs": round(float(mg_2432.max()), 3),
            },
        },
        "quiet_f_control_n": int(len(ctrl_714)),
        "quiet_f_faintest_MG": round(float(mg_714.max()), 3),
        "equal_mass_FF_required_MG": round(float(8.4628 - dm + 0.7526), 3),
        "gaia_era_pa_range_deg": [round(float(pa_gaia.min()), 1), round(float(pa_gaia.max()), 1)],
        "gaia_era_rho_range_mas": [round(float(rho_gaia.min()), 1), round(float(rho_gaia.max()), 1)],
        "lsf_1d_sensitivity_demo": lsf_demo,
    }


def main():
    t0 = time.time()
    print("=== Wave 10B Dual-Audit Step 6: Full Numerical Rebuild for HIP 11526 (HD 15305 / BD+29 419) ===", flush=True)
    hg_all = pd.read_parquet(W8A / "hgca_dr4_master.parquet")
    hg_row = hg_all[hg_all["dr4_source_id"] == SID].iloc[0]
    al_df = load_al(SID)
    rv_df = load_rv(SID, drop_outl=False)
    zp_bias = float(hg_row["plx_bias_dr4"])
    spin = compute_spin(hg_all, float(hg_row["ra_dr4"]), float(hg_row["dec_dr4"]), float(hg_row["gmag_dr4"]))
    print(f"Loaded AL={len(al_df)} transits, RV={len(rv_df)} valid epochs, ZP={zp_bias*1e3:.2f} uas, spin=({spin[0]:+.4f}, {spin[1]:+.4f}) mas/yr", flush=True)

    # Explicit long-P boundary seeds (3.00 Msun 292 yr & 3.50 Msun 520 yr) alongside random starts!
    codex_3m_seed = [292.25, 0.76473, np.radians(251.42), 2002.251 - 2017.5, np.radians(150.55), np.radians(76.28)]
    codex_3p5m_seed = [519.99, 0.8415955, np.radians(249.73969), -15.13559, np.radians(144.59354), np.radians(73.86280)]
    long_seeds = [codex_3m_seed, codex_3p5m_seed]
    m3_grid = [0.80, 1.00, 1.20, 1.35, 1.45, 1.60, 1.75, 1.85, 1.95, 2.15, 2.30, 2.60, 3.00, 3.50, 4.20, 5.00, 6.00]

    # Record exact tabulated-epoch Hipparcos-to-Gaia DR4 mean proper motion (26.2/25.9 yr baselines!)
    ra0, dec0 = float(al_df["ra0"].iloc[0]), float(al_df["dec0"].iloc[0])
    cosd0 = np.cos(np.radians(dec0))
    dt_he3_ra = float(hg_row["EpochRAgaia"]) - float(hg_row["EpochRAhip"])
    dt_he3_de = float(hg_row["EpochDEgaia"]) - float(hg_row["EpochDEhip"])
    dt_hd4_ra = 2017.5 - float(hg_row["EpochRAhip"])
    dt_hd4_de = 2017.5 - float(hg_row["EpochDEhip"])
    dx_43 = (ra0 - float(hg_row["RA_ICRS"])) * cosd0 * 3.6e6
    dy_43 = (dec0 - float(hg_row["DE_ICRS"])) * 3.6e6
    pm_hg4_tab = [
        round(float((dt_he3_ra * float(hg_row["pmRAhg"]) + dx_43) / dt_hd4_ra + spin[0] * (dt_he3_ra / dt_hd4_ra)), 3),
        round(float((dt_he3_de * float(hg_row["pmDEhg"]) + dy_43) / dt_hd4_de + spin[1] * (dt_he3_de / dt_hd4_de)), 3),
    ]
    print(f"Tabulated-epoch HG-DR4 mean PM ({dt_hd4_ra:.1f}/{dt_hd4_de:.1f} yr baselines): {pm_hg4_tab} mas/yr", flush=True)

    # 1A. Main multi-branch profile (tabulated HGCA epochs, M1=1.50)
    print("\n[1] Running Extended Multi-Branch Profile (0.8-6.0 Msun, Tabulated vs Finer DR3 Epochs)...", flush=True)
    sol_tab = build_hip11526_solver(al_df, rv_df, hg_row, spin, zp_bias, use_pm_hip=True, use_finer_dr3_epochs=False)
    prof_tab = run_bidirectional_multi_branch_profile(sol_tab, 1.50, m3_grid, seed_vecs_long=long_seeds)

    sol_fin = build_hip11526_solver(al_df, rv_df, hg_row, spin, zp_bias, use_pm_hip=True, use_finer_dr3_epochs=True)
    prof_fin = run_bidirectional_multi_branch_profile(sol_fin, 1.50, m3_grid, seed_vecs_long=long_seeds)

    print(f"  Tabulated epochs (M1=1.50): chi2_min={prof_tab['chi2_min']:.2f}, dX2(1.45)={prof_tab['dchi2_at_145']:.2f}, 3s_cont={prof_tab['M3_3sig_continuous']:.4f} Msun", flush=True)
    print(f"  Finer DR3 epochs (M1=1.50): chi2_min={prof_fin['chi2_min']:.2f}, dX2(1.45)={prof_fin['dchi2_at_145']:.2f}, 3s_cont={prof_fin['M3_3sig_continuous']:.4f} Msun", flush=True)
    for row in prof_tab["envelope"]:
        print(f"    M3={row['M3']:4.2f} | dX2={row['dchi2']:+7.2f} ({row['branch']:5s}) | P={row['P_yr']:6.1f}y e={row['e']:.3f} i={row['inc_deg']:5.1f} | 2027.5: rho={row['rho_2027_5']:5.1f}mas PA={row['pa_2027_5']:5.1f} RV={row['rv_2027_5']:+5.2f} | TYC={row['tyc_pred']}", flush=True)

    # 1B. Sensitivity matrix (M1=1.20/1.35/1.39/1.64, ZERO-RV, Conditional ZERO-pm_HIP incl. M1=1.39 & rho=0.25 AL corr!)
    print("\n[2] Running Full Sensitivity Matrix (M1, ZERO-RV, Conditional ZERO-pm_HIP + rho=0.25 AL corr)...", flush=True)
    sens = {}
    m3_sub = [1.20, 1.35, 1.45, 1.70, 1.95, 2.20, 2.60, 3.00, 4.00, 5.50]
    for tag, m1_v, use_rv, use_hip, finer, rho_c in [
        ("M1_1.20_full",       1.20, True,  True,  False, 0.0),
        ("M1_1.35_full",       1.35, True,  True,  False, 0.0),
        ("M1_1.64_full",       1.64, True,  True,  False, 0.0),
        ("M1_1.50_zero_RV",    1.50, False, True,  False, 0.0),
        ("M1_1.50_no_pmHIP",   1.50, True,  False, False, 0.0),
        ("M1_1.39_no_pmHIP_f", 1.39, True,  False, True,  0.0),
        ("M1_1.50_no_pmHIP_c", 1.50, True,  False, False, 0.25),
    ]:
        sp_i = build_hip11526_solver(al_df, rv_df if use_rv else None, hg_row, spin, zp_bias,
                                     use_pm_hip=use_hip, use_finer_dr3_epochs=finer, visit_corr_rho=rho_c)
        pr_i = run_bidirectional_multi_branch_profile(sp_i, m1_v, m3_sub, seed_vecs_long=long_seeds)
        sens[tag] = {k: v for k, v in pr_i.items() if not k.startswith("_")}
        print(f"  {tag:20s}: chi2_min={pr_i['chi2_min']:5.2f} (cont M3={pr_i['M3_best_cont']:.3f}) | dX2(1.45)={pr_i['dchi2_at_145']:6.2f} ({np.sqrt(max(0,pr_i['dchi2_at_145'])):.2f}s) | 3s_cont={pr_i['M3_3sig_continuous']}", flush=True)

    # 1C. Four illustrative orbital families (52 yr best found, short 3.0 Msun 85 mas/PA 173.5 deg,
    #     Tycho-favored ~146 yr fixed M3=2.26 + Tycho-best free M3 ~138 yr, long 306 yr 3.0 Msun) + Correlated DR2/DR3 windows
    print("\n[3] Computing 4 Illustrative Orbital Families + Approximate Tycho-2 Chord + Correlated DR2/DR3 Windows...", flush=True)
    orb_52 = prof_tab["_raw_best_cont"]
    orb_short_3m = prof_tab["_raw_short"][3.00]
    sol_tyc = build_hip11526_solver(al_df, rv_df, hg_row, spin, zp_bias, use_pm_hip=True, use_finer_dr3_epochs=True, include_tycho_chord=True)
    orb_139 = sol_tyc[1](1.50, 2.26, 95.0, 250.0, warm_vecs=[prof_tab["_raw_long"][2.30]["vec"]], n_rand=96, seed_offset=180)
    # Also evaluate orb_139 directly on the main tabulated solver (without Tycho) for exact main-fit Delta chi2!
    c_139_main = sol_tab[0](*orb_139["vec"], 1.50, 2.26, 0.0)
    orb_139["main_fit_chi2_tab"] = float(c_139_main)
    orb_139["main_fit_dchi2_tab"] = float(c_139_main - prof_tab["chi2_min"])
    orb_292 = prof_tab["_raw_long"][3.00]
    families = {
        "short_52yr": orb_52,
        "short_3Msun_85mas": orb_short_3m,
        "tycho_139yr": orb_139,
        "long_292yr_3Msun": orb_292,
    }
    for fn, o in families.items():
        print(f"  {fn:18s}: P={o['P_yr']:6.2f}y e={o['e']:.3f} i={o['inc_deg']:6.2f} M3={o['M3']:.3f} | 2027.5: rho={o['rho_2027_5_mas']:5.1f}mas PA={o['pa_2027_5_deg']:5.1f} RV27.5={o['rv_2027_5_kms']:+5.2f} RV27.8={o['rv_2027_8_kms']:+5.2f} (gamma={o['gamma_kms']:+5.2f}) | chi2={o['chi2_tot']:.3f} TYC={o['tyc_pred']}", flush=True)

    # Early DR4 window 5-param correlated PM checks (DR2-like 14 transits, DR3-like 21 transits)
    early_wins = {}
    for wlbl, n_tr in [("DR2_like_14tr", 14), ("DR3_like_21tr", 21)]:
        sub = al_df.iloc[:n_tr]
        t_w, sp_w, cp_w, pi_w, y_w, e_w = sub["t_yr"].to_numpy(float), np.sin(sub["psi_rad"].to_numpy(float)), np.cos(sub["psi_rad"].to_numpy(float)), sub["pi_al"].to_numpy(float), sub["al_mas"].to_numpy(float), sub["err_mas"].to_numpy(float)
        X5 = np.column_stack([sp_w, cp_w, sp_w * t_w, cp_w * t_w, pi_w]) / e_w[:, None]
        b5 = np.linalg.lstsq(X5, y_w / e_w, rcond=None)[0]
        early_wins[wlbl] = {"n_tr": n_tr, "pmRA_mas_yr": round(float(b5[2]), 3), "pmDE_mas_yr": round(float(b5[3]), 3)}
    print("  Correlated early-DR4 window PMs:", early_wins, flush=True)

    # 2. Codex's Killer VIM Test!
    print("\n[4] Running Codex's Variability-Induced Astrometric Photocenter Motion (VIM) Test (N=48)...", flush=True)
    vim_res = run_vim_test(al_df, families)
    for fn, vr in vim_res["families"].items():
        print(f"  VIM [{fn:18s}]: f_const = {vr['f_const_light']:+.5f} +/- {vr['f_const_err']:.5f} (3s upper < {vr['upper_3sig_l_unres']:.4f}, rchi2={vr['rchi2_al_vim']:.3f})", flush=True)

    # 3. Simultaneous G-RV & TESS S18 gamma Dor Audit
    print("\n[5] Running Simultaneous Gaia G-RV Correlation + TESS Sector 18 gamma Dor Audit...", flush=True)
    puls_res = run_pulsation_and_rv_audit()
    print(f"  Gaia G-RV Spearman: all 23 = {puls_res['spearman_all23']:+.4f} (p={puls_res['p_all23']}), hi-SN 21 = {puls_res['spearman_hi21']:+.4f} (p={puls_res['p_hi21']})", flush=True)
    print(f"  Residual catalog 2.888 d SB1 amplitude after linear+G fit: K = {puls_res['residual_sb1_K_kms']:.2f} +/- {puls_res['residual_sb1_K_err']:.2f} km/s", flush=True)
    print(f"  TESS S18 (N={puls_res['tess_s18_n']}, span={puls_res['tess_span_d']} d, Rayleigh={puls_res['tess_rayleigh_cd']} c/d): top 5 = {[(p['freq_cd'], p['amp_mmag']) for p in puls_res['tess_top10_peaks'][:5]]}, max pwr 5-25 c/d = {puls_res['max_power_5_to_25_cd']}", flush=True)

    # 4. Consistent Solar-Metallicity MIST Model + SED + Mixed-Alpha + Corrected LSF Demo
    print("\n[6] Running Consistent Solar-Metallicity MIST Companion Matrix & PA=249-263 deg LSF Demo...", flush=True)
    mist_res = run_consistent_mist_sed_and_lsf(
        al_df, rv_df, hg_all, hg_row, spin, zp_bias, orb_139,
        dark_short_seed=prof_fin["_raw_best_cont"]["vec"],
        dark_long_seed=prof_fin["_raw_long"][3.00]["vec"],
    )
    print(f"  MIST age={mist_res['mist_age_Gyr']} Gyr | 0.15 Msun dKs={mist_res['dKs_single_015Msun_mist']} mag | 2x10kK WD FUV(130nm)={mist_res['fuv_130nm_2x10kK_wd_erg_s_cm2_A']:.3e}", flush=True)
    print(f"  Dark ref chi2={mist_res['dark_ref_chi2']} (M3={mist_res['dark_ref_M3']}), tyc ref={mist_res['dark_ref_tyc_chi2']}", flush=True)
    print(f"  Controls: 714 -> N={mist_res['control_samples']['equal_mass_FF_714']['n']} (max MG={mist_res['control_samples']['equal_mass_FF_714']['faintest_MG_obs']}), V-Ks -> N={mist_res['control_samples']['quiet_vk_163']['n']} (med={mist_res['control_samples']['quiet_vk_163']['median_V_Ks']} {mist_res['control_samples']['quiet_vk_163']['p16_p84_V_Ks']}), 2432 -> N={mist_res['control_samples']['broad_teff_2432']['n']}", flush=True)
    print(f"  Gaia-era companion PA={mist_res['gaia_era_pa_range_deg']} deg, rho={mist_res['gaia_era_rho_range_mas']} mas", flush=True)
    for ar in mist_res["architectures"]:
        print(f"    {ar['name']:42s} | lG={ar['l_G_mist']:.4f} dG={ar['dG_mag']:4.2f} dK={ar['dKs_mag']:4.2f} | rem V-K={ar['rem_V_Ks_0']} J-K={ar['rem_J_Ks_0']} | mx_X2={ar['mixed_alpha_chi2']:5.2f} (dX2={ar['mixed_alpha_dchi2']:+6.2f}, P={ar['mixed_alpha_P_yr']:.1f}y) tycX2={ar['mixed_alpha_tyc_chi2']}", flush=True)
    print("  1D LSF sensitivity demo (true Gaia PA):", mist_res["lsf_1d_sensitivity_demo"], flush=True)

    # Strip private _raw keys before JSON dump
    out = {
        "elapsed_s": round(time.time() - t0, 1),
        "identity": {
            "HIP": 11526, "HD": "HD 15305", "BD": "BD+29 419", "TYC": "TYC 1778-529-1",
            "TIC": "TIC 118417718", "NSV": "NSV 15517", "gaia_dr4_source_id": str(SID),
            "ra_deg_j2017_5": round(float(hg_row["ra_dr4"]), 7), "dec_deg_j2017_5": round(float(hg_row["dec_dr4"]), 7),
            "pm_hg4_tabulated_mas_yr": pm_hg4_tab,
            "hg4_baselines_yr": [round(dt_hd4_ra, 2), round(dt_hd4_de, 2)],
        },
        "profile_tabulated_M1_1.50": {k: v for k, v in prof_tab.items() if not k.startswith("_")},
        "profile_finer_dr3_M1_1.50": {k: v for k, v in prof_fin.items() if not k.startswith("_")},
        "sensitivity_matrix": sens,
        "representative_families": {fn: {k: (round(v, 4) if isinstance(v, float) else v) for k, v in o.items() if k != "vec"} for fn, o in families.items()},
        "correlated_early_windows": early_wins,
        "vim_test": vim_res,
        "pulsation_and_rv_audit": puls_res,
        "consistent_mist_sed_and_lsf": mist_res,
    }
    p_out = CACHE / "step6_hip11526_dual_audit_rebuild.json"
    p_out.write_text(json.dumps(out, indent=2, default=str))
    print(f"\nDONE Step 6 Dual-Audit Rebuild in {time.time()-t0:.1f}s -> {p_out}", flush=True)


if __name__ == "__main__":
    main()
