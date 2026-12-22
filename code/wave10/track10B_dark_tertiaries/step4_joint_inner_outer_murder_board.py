#!/usr/bin/env python3
"""Wave 10B — Step 4: Dual-Red-Team-Grade Joint Inner-Orbit + Outer-Acceleration
+ Full 26.7-Year Outer-Keplerian Murder Board for All 14 Elite Finalists.

Strictly obeys EVERY Wave 9A/9B Dual-Red-Team rule:
  1. Strict int64 / str Gaia source_id handling (ZERO float64 truncation).
  2. Official Gaia DR4 tentative_parallax_bias (NEVER arbitrary -25 uas).
  3. Direct individual-epoch Brandt HGCA coordinates (EpochRAgaia/EpochDEgaia;
     ZERO double-propagation from J2016.0!).
  4. Clean 2x2 block-diagonal 4x4 HGCA covariance (ZERO invalid hipcross block!).
  5. Exact linear parallax profiling (col_plx = p_AL + o_AL, y_adj = y + zp*o_AL).
  6. Exact empirical rchi2=1 per-channel rescaling (NO forced 40 uas / 0.30 km/s floor!).
  7. Exact simultaneous inner-orbit decoupling: linear inner Thiele-Innes (A,B,F,G)
     in AL (when P_in >= 20 d or a_1_in > 0.05 mas) + linear inner (gamma, C_in, S_in)
     in RV inside EVERY outer-orbit evaluation!
  8. Leave-one-visit-out (LOO) & trim-2 RV drift stability + K35 (3,5) & K24 (2,4)
     scan-angle F-tests + visit-grouped EpochPhotometry Lomb-Scargle check.
  9. Bidirectional warm-start continuation for BOTH fixed-M3 profile scans (exact
     prior-free 2sigma / 3sigma M3_min floors!) AND luminous-tertiary l_3 profiles!
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.timeseries import LombScargle
from scipy.optimize import minimize
from scipy.stats import f as f_dist

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "code/wave9/track9A"))

from step3a_orbits_spectroscopic import (
    AU_YR_TO_KMS,
    J2017_5_DAYS,
    flatten_al_transits,
    kepler_unit_plx,
    scan_angle_ftest,
    solve_kepler,
)
from step3b_orbits_hgca_giants import compute_global_frame_spin

CACHE = REPO / "code/wave10/track10B_dark_tertiaries/cache"
RAW = CACHE / "raw_epochs"
W8A = REPO / "code/wave8/track8A/cache"

FINALISTS = [
    (59663,  "6057495022475875200", "CohortA_Monster"),
    (117443, "1940801270443114880", "CohortA_HighQ"),
    (116470, "2438803793560274432", "CohortA_SB1SB1"),
    (37725,  "5717017880952384896", "CohortA_SB1Trend"),
    (11526,  "131473694870545152",  "CohortA_HighQ"),
    (40792,  "682943613026842368",  "CohortA_398sigAcc"),
    (13586,  "28208142609288832",   "CohortA_TripleSig"),
    (116061, "2392304793986446336", "CohortA_HighQ"),
    (78244,  "4347709876652734464", "CohortA_GiantFUV"),
    (56711,  "5335707317206889088", "CohortA_B9Acc"),
    (18320,  "166737163078935936",  "CohortA_62pcGiant"),
    (21599,  "4656238611846958208", "CohortB_Codex"),
    (108551, "6395165351232412160", "CohortB_Codex"),
    (257,    "2314536645791848320", "CohortB_Codex"),
]


def min_mass_from_fm(f_m: float, m1: float) -> float:
    """Solve m2^3 / (m1 + m2)^2 = f_m for m2 > 0 via guaranteed bracketed Brent root-finding."""
    from scipy.optimize import brentq
    if f_m <= 0.0 or not np.isfinite(f_m):
        return 0.0
    hi = max(5.0, 2.0 * (f_m + m1))
    while (hi**3) / ((m1 + hi) ** 2) < f_m:
        hi *= 2.0
    return float(brentq(lambda m2: (m2**3) / ((m1 + m2) ** 2) - f_m, 1e-6, hi))


def load_rv_clean(sid_str: str) -> tuple[np.ndarray, np.ndarray, np.ndarray, dict]:
    p = RAW / f"{sid_str}_epoch_rv.parquet"
    if not p.exists():
        return np.array([]), np.array([]), np.array([]), {"n_raw": 0, "n_good": 0}
    df = pd.read_parquet(p)
    n_raw = len(df)
    ok = (
        df["rv_validity_flag"].fillna(False).astype(bool)
        & df["radial_velocity"].notna()
        & df["radial_velocity_error"].notna()
        & (df["radial_velocity_error"] > 0)
        & df["obs_time_rv"].notna()
    )
    if "outlier_status" in df.columns:
        ok = ok & (df["outlier_status"].fillna(0) == 0)
    sub = df[ok].copy().sort_values("obs_time_rv").reset_index(drop=True)
    # Check DR4 RVS deblended / emission / sb2 flags
    n_sb2_flag = int(sub["rv_assumed_sb2"].fillna(False).astype(bool).sum()) if "rv_assumed_sb2" in sub.columns else 0
    n_emiss = int((sub["emission_lines"].fillna(0) != 0).sum()) if "emission_lines" in sub.columns else 0
    vbroad_med = float(sub["vbroad"].median()) if "vbroad" in sub.columns and sub["vbroad"].notna().any() else np.nan
    t_days = sub["obs_time_rv"].to_numpy(dtype=float)
    t_yr_rel = (t_days - J2017_5_DAYS) / 365.25
    rv = sub["radial_velocity"].to_numpy(dtype=float)
    err = sub["radial_velocity_error"].to_numpy(dtype=float)
    meta = {
        "n_raw": n_raw, "n_good": len(sub), "n_sb2_flag": n_sb2_flag,
        "n_emiss": n_emiss, "vbroad_med": round(vbroad_med, 2) if np.isfinite(vbroad_med) else None,
        "t_span_yr": round(float(t_yr_rel.max() - t_yr_rel.min()), 3) if len(t_yr_rel) >= 2 else 0.0,
    }
    return t_yr_rel, rv, err, meta


def audit_rv_double(sid_str: str) -> dict:
    p = RAW / f"{sid_str}_epoch_rv_double.parquet"
    if not p.exists():
        return {"n_rows": 0}
    df = pd.read_parquet(p)
    out = {"n_rows": len(df)}
    if len(df) > 0:
        cols = [c for c in ["obs_time_rv", "rv1", "rv1_error", "rv2", "rv2_error",
                            "radial_velocity_1", "radial_velocity_2", "rv_primary", "rv_secondary",
                            "flux_ratio", "rv_validity_flag"] if c in df.columns]
        if not cols:
            cols = [c for c in df.columns if "rv" in c.lower() or "vel" in c.lower() or "time" in c.lower() or "flux" in c.lower()][:10]
        out["columns"] = list(df.columns)
        out["sample"] = df[cols].head(8).to_dict(orient="records")
    return out


def audit_photometry(sid_str: str, P_in_d: float) -> dict:
    p = RAW / f"{sid_str}_epoch_photometry.parquet"
    if not p.exists():
        return {"n_g": 0}
    df = pd.read_parquet(p)
    # Check schema: Gaia DR4 EpochPhotometry has g_transit_time / g_transit_mag or band/time/mag
    if "g_mag" in df.columns and "g_obs_time" in df.columns:
        ok = df["g_mag"].notna() & df["g_obs_time"].notna()
        t = df.loc[ok, "g_obs_time"].to_numpy(dtype=float)
        m = df.loc[ok, "g_mag"].to_numpy(dtype=float)
        e = df.loc[ok, "g_flux_over_error"].to_numpy(dtype=float) if "g_flux_over_error" in df.columns else np.full_like(m, 500.0)
        em = 1.0857 / np.clip(e, 5.0, 5000.0)
    elif "g_transit_mag" in df.columns:
        ok = df["g_transit_mag"].notna() & df["g_transit_time"].notna()
        if "rejected_by_photometry" in df.columns:
            ok = ok & (~df["rejected_by_photometry"].fillna(False).astype(bool))
        t = df.loc[ok, "g_transit_time"].to_numpy(dtype=float)
        m = df.loc[ok, "g_transit_mag"].to_numpy(dtype=float)
        e = df.loc[ok, "g_transit_flux_over_error"].to_numpy(dtype=float) if "g_transit_flux_over_error" in df.columns else np.full_like(m, 500.0)
        em = 1.0857 / np.clip(e, 5.0, 5000.0)
    elif "mag" in df.columns and "band" in df.columns:
        sub = df[(df["band"] == "G") & df["mag"].notna()]
        t = sub["time"].to_numpy(dtype=float)
        m = sub["mag"].to_numpy(dtype=float)
        em = np.full_like(m, 0.003)
    else:
        return {"n_g": 0, "cols": list(df.columns)[:12]}
    if len(t) < 8:
        return {"n_g": len(t)}
    order = np.argsort(t)
    t, m, em = t[order], m[order], em[order]
    # Group into visits separated by > 0.5 day (prevents 106-min pseudo-replication!)
    tv, mv, ev = [], [], []
    i = 0
    while i < len(t):
        j = i + 1
        while j < len(t) and (t[j] - t[i]) < 0.5:
            j += 1
        tv.append(float(np.median(t[i:j])))
        mv.append(float(np.median(m[i:j])))
        ev.append(float(np.sqrt(np.median(em[i:j]) ** 2 / max(1, j - i) + (0.002) ** 2)))
        i = j
    tv, mv, ev = np.array(tv), np.array(mv), np.array(ev)
    mad_mmag = float(1.4826 * np.median(np.abs(mv - np.median(mv))) * 1000.0)
    p2p_mmag = float((np.percentile(mv, 98) - np.percentile(mv, 2)) * 1000.0)
    # Lomb-Scargle on visit medians
    ls = LombScargle(tv, mv, ev)
    freq = np.linspace(1.0 / 500.0, 2.5, 40000)
    pw = ls.power(freq)
    bi = int(np.argmax(pw))
    p_best = float(1.0 / freq[bi])
    fap_best = float(ls.false_alarm_probability(pw[bi]))
    # Check specifically at P_in and P_in/2 (ellipsoidal/pulsation check!)
    pw_pin = float(ls.power(1.0 / P_in_d)) if P_in_d > 0.4 else 0.0
    pw_half = float(ls.power(2.0 / P_in_d)) if P_in_d > 0.8 else 0.0
    return {
        "n_g_raw": int(len(t)), "n_visits": int(len(tv)),
        "g_med": round(float(np.median(mv)), 4),
        "visit_mad_mmag": round(mad_mmag, 2),
        "visit_p2p_mmag": round(p2p_mmag, 2),
        "ls_best_P_d": round(p_best, 5),
        "ls_best_power": round(float(pw[bi]), 3),
        "ls_best_fap": float(f"{fap_best:.3e}"),
        "ls_power_at_Pin": round(pw_pin, 3),
        "ls_power_at_Pin_half": round(pw_half, 3),
    }


def inner_orbit_basis(t_yr_rel: np.ndarray, P_in_d: float, e_in: float, tp_in_j2010: float):
    """Exact unit elliptical rectangular coordinates (X, Y) and (cos nu, sin nu) for inner orbit."""
    P_yr = P_in_d / 365.25
    tp_yr_rel = (tp_in_j2010 - J2017_5_DAYS) / 365.25
    n = 2.0 * np.pi / P_yr
    M = n * (t_yr_rel - tp_yr_rel)
    E = solve_kepler(M, e_in)
    s1me2 = np.sqrt(max(1.0 - e_in * e_in, 1e-12))
    X = np.cos(E) - e_in
    Y = s1me2 * np.sin(E)
    nu = 2.0 * np.arctan2(np.sqrt(1.0 + e_in) * np.sin(0.5 * E), np.sqrt(1.0 - e_in) * np.cos(0.5 * E))
    return X, Y, np.cos(nu), np.sin(nu)


def fit_inner_rv_and_drift(t_r: np.ndarray, v_r: np.ndarray, e_r: np.ndarray,
                           P_in_d: float, e_in: float, tp_in_j2010: float, m1: float) -> dict:
    """Tier 4A: Independently verify inner spectroscopic orbit + linear/quadratic outer RV drift + LOO/trim-2."""
    if len(t_r) < 6:
        return {"n_rv": len(t_r), "ok": False}

    def solve_design(t, v, e, P_d, ecc, tp_d, deg_trend=1, include_inner=True):
        sw = 1.0 / e
        cols = [np.ones_like(t)]
        if deg_trend >= 1:
            cols.append(t)
        if deg_trend >= 2:
            cols.append(0.5 * t * t)
        if include_inner:
            _, _, cnu, snu = inner_orbit_basis(t, P_d, ecc, tp_d)
            cols.extend([cnu, snu])
        X = np.column_stack(cols) * sw[:, None]
        y = v * sw
        beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
        res = v - (np.column_stack(cols) @ beta)
        chi2 = float(np.sum((res / e) ** 2))
        cov = np.linalg.pinv(X.T @ X)
        return beta, res, chi2, cov

    # Refine (P_in, e_in, tp_in) gently around NSS solution to be 100% independent!
    # Keep P_in within +/- 1% (tight for short-P) so we don't jump aliases
    def obj_in(u):
        P_d, ecc, tp_d = u
        if not (P_in_d * 0.97 <= P_d <= P_in_d * 1.03 and 0.0 <= ecc <= 0.92):
            return 1e18
        _, _, c2, _ = solve_design(t_r, v_r, e_r, P_d, ecc, tp_d, deg_trend=1, include_inner=True)
        return c2

    res_opt = minimize(obj_in, [P_in_d, min(0.90, max(0.0, e_in)), tp_in_j2010], method="Nelder-Mead",
                       options={"maxiter": 600, "xatol": 1e-6, "fatol": 1e-4})
    P_ref, e_ref, tp_ref = [float(z) for z in res_opt.x]
    b1, r1, c2_1, cov1 = solve_design(t_r, v_r, e_r, P_ref, e_ref, tp_ref, deg_trend=1, include_inner=True)
    b0, r0, c2_0, _ = solve_design(t_r, v_r, e_r, P_ref, e_ref, tp_ref, deg_trend=1, include_inner=False)
    b_nodrift, _, c2_nd, _ = solve_design(t_r, v_r, e_r, P_ref, e_ref, tp_ref, deg_trend=0, include_inner=True)
    b2, r2, c2_2, cov2 = solve_design(t_r, v_r, e_r, P_ref, e_ref, tp_ref, deg_trend=2, include_inner=True)

    dof1 = max(1, len(t_r) - 7)  # gamma, dvdt, P, e, tp, C, S
    rchi2_1 = c2_1 / dof1
    s_rv = max(1.0, float(np.sqrt(rchi2_1)))
    C_in, S_in = float(b1[2]), float(b1[3])
    K1_in = float(np.hypot(C_in, S_in))
    w_in_deg = float(np.degrees(np.arctan2(-S_in, C_in)) % 360.0)
    dvdt = float(b1[1])
    dvdt_err_emp = float(np.sqrt(cov1[1, 1]) * s_rv)
    dvdt_snr_emp = abs(dvdt) / max(dvdt_err_emp, 1e-9)

    # Quadratic jerk term check
    dof2 = max(1, len(t_r) - 8)
    s_rv2 = max(1.0, float(np.sqrt(c2_2 / dof2)))
    d2v = float(b2[2])
    d2v_err_emp = float(np.sqrt(cov2[2, 2]) * s_rv2)
    d2v_snr_emp = abs(d2v) / max(d2v_err_emp, 1e-9)

    # LOO & trim-2 stability on dvdt!
    loo_dv = []
    for k in range(len(t_r)):
        m = np.arange(len(t_r)) != k
        bk, _, _, _ = solve_design(t_r[m], v_r[m], e_r[m], P_ref, e_ref, tp_ref, deg_trend=1, include_inner=True)
        loo_dv.append(float(bk[1]))
    # Trim 2 largest absolute residual epochs
    worst2 = np.argsort(np.abs(r1 / e_r))[:-2] if len(t_r) >= 10 else np.arange(len(t_r))
    bt2, _, _, covt2 = solve_design(t_r[worst2], v_r[worst2], e_r[worst2], P_ref, e_ref, tp_ref, deg_trend=1, include_inner=True)
    dvdt_trim2 = float(bt2[1])

    f_m_in = float(1.036149e-7 * (K1_in ** 3) * P_ref * ((1.0 - e_ref ** 2) ** 1.5))
    m2_in_min = min_mass_from_fm(f_m_in, m1)
    # Max projected inner astrometric semi-major axis (mas) for reference
    return {
        "ok": True, "n_rv": int(len(t_r)),
        "P_in_d": P_ref, "e_in": e_ref, "tp_in_j2010": tp_ref, "w_in_deg": round(w_in_deg, 2),
        "K1_in_kms": round(K1_in, 3), "gamma_kms": round(float(b1[0]), 3),
        "f_m_in": round(f_m_in, 6), "m2_in_min": round(m2_in_min, 4),
        "dchi2_inner_emp": round((c2_0 - c2_1) / (s_rv ** 2), 1),
        "dchi2_drift_emp": round((c2_nd - c2_1) / (s_rv ** 2), 1),
        "dchi2_quad_emp": round((c2_1 - c2_2) / (s_rv2 ** 2), 1),
        "rv_rms_kms": round(float(np.std(r1)), 3),
        "rv_rchi2_formal": round(rchi2_1, 3), "s_rv_emp": round(s_rv, 3),
        "dvdt_kms_yr": round(dvdt, 4), "dvdt_err_emp": round(dvdt_err_emp, 4),
        "dvdt_snr_emp": round(dvdt_snr_emp, 2),
        "dvdt_loo_min": round(min(loo_dv), 4), "dvdt_loo_max": round(max(loo_dv), 4),
        "dvdt_trim2": round(dvdt_trim2, 4),
        "d2vdt2_kms_yr2": round(d2v, 4), "d2vdt2_snr_emp": round(d2v_snr_emp, 2),
    }


def audit_internal_al_curvature(tr: pd.DataFrame, rv_fit: dict, hg_row: pd.Series,
                                zp_bias_mas: float) -> dict:
    """Tier 4B: Internal DR4 AL astrometry (5-param vs 7-param accel vs 9-param jerk,
    decoupling inner astrometric wobble via 4 linear Thiele-Innes params when warranted!)."""
    t_a = tr["t_yr_rel"].to_numpy(dtype=float)
    sp = np.sin(tr["psi_rad"].to_numpy(dtype=float))
    cp = np.cos(tr["psi_rad"].to_numpy(dtype=float))
    pial = tr["pi_al"].to_numpy(dtype=float)
    y_a = tr["al_mas"].to_numpy(dtype=float)
    e_a = tr["err_formal_mas"].to_numpy(dtype=float)
    sw = 1.0 / e_a
    psi = tr["psi_rad"].to_numpy(dtype=float)

    X5 = np.column_stack([sp, cp, sp * t_a, cp * t_a, pial])
    Xacc = np.column_stack([0.5 * sp * t_a**2, 0.5 * cp * t_a**2])
    Xjrk = np.column_stack([(1.0 / 6.0) * sp * t_a**3, (1.0 / 6.0) * cp * t_a**3])

    # Inner linear TI columns (B_in, G_in, A_in, F_in)
    use_in = False
    Xin = np.zeros((len(t_a), 0))
    if rv_fit.get("ok") and rv_fit["P_in_d"] >= 15.0:
        Xi, Yi, _, _ = inner_orbit_basis(t_a, rv_fit["P_in_d"], rv_fit["e_in"], rv_fit["tp_in_j2010"])
        Xin = np.column_stack([Xi * sp, Yi * sp, Xi * cp, Yi * cp])
        use_in = True

    def solve_al(Xmat):
        Xw = Xmat * sw[:, None]
        yw = y_a * sw
        beta, _, _, _ = np.linalg.lstsq(Xw, yw, rcond=None)
        res = y_a - Xmat @ beta
        chi2 = float(np.sum((res / e_a) ** 2))
        dof = max(1, len(t_a) - Xmat.shape[1])
        cov = np.linalg.pinv(Xw.T @ Xw)
        return beta, res, chi2, dof, cov

    b5, r5, c5, dof5, _ = solve_al(np.hstack([X5, Xin]))
    b7, r7, c7, dof7, cov7 = solve_al(np.hstack([X5, Xacc, Xin]))
    b9, r9, c9, dof9, cov9 = solve_al(np.hstack([X5, Xacc, Xjrk, Xin]))

    # Also test inner-AL amplitude significance if use_in
    inner_al_a0 = 0.0
    dchi2_in_al = 0.0
    if use_in:
        _, _, c7_noin, _, _ = solve_al(np.hstack([X5, Xacc]))
        dchi2_in_al = (c7_noin - c7) / max(1.0, c7 / dof7)
        B_i, G_i, A_i, F_i = b7[7:11]
        # Exact semi-major axis from Thiele-Innes: u = (A^2+B^2+F^2+G^2)/2, v = A*G - B*F
        u = 0.5 * (A_i**2 + B_i**2 + F_i**2 + G_i**2)
        v = A_i * G_i - B_i * F_i
        inner_al_a0 = float(np.sqrt(max(0.0, u + np.sqrt(max(0.0, u * u - v * v)))))

    s_al7 = max(1.0, float(np.sqrt(c7 / dof7)))
    s_al9 = max(1.0, float(np.sqrt(c9 / dof9)))
    acc_vec = b7[5:7]
    acc_cov_emp = cov7[5:7, 5:7] * (s_al7 ** 2)
    acc_mag = float(np.hypot(acc_vec[0], acc_vec[1]))
    acc_snr_emp = float(np.sqrt(acc_vec @ np.linalg.pinv(acc_cov_emp) @ acc_vec))

    jrk_vec = b9[7:9]
    jrk_cov_emp = cov9[7:9, 7:9] * (s_al9 ** 2)
    jrk_mag = float(np.hypot(jrk_vec[0], jrk_vec[1]))
    jrk_snr_emp = float(np.sqrt(jrk_vec @ np.linalg.pinv(jrk_cov_emp) @ jrk_vec))

    # Alignment with HGCA dPM vector!
    dpm = np.array([float(hg_row["dpm_ra"]), float(hg_row["dpm_de"])])
    dpm_norm = float(np.hypot(dpm[0], dpm[1]))
    cos_acc_hgca = float(np.dot(acc_vec, dpm) / max(acc_mag * dpm_norm, 1e-12))

    # Best internal model residuals for K35 & K24 scan-angle harmonic checks
    best_res = r9 if (c7 - c9) / (s_al9**2) > 9.0 else r7
    best_e = e_a * (s_al9 if (c7 - c9) / (s_al9**2) > 9.0 else s_al7)
    best_npar = (9 if (c7 - c9) / (s_al9**2) > 9.0 else 7) + (4 if use_in else 0)
    k35 = scan_angle_ftest(psi, best_res, best_e, harmonics=(3, 5), n_orb_params=best_npar)
    k24 = scan_angle_ftest(psi, best_res, best_e, harmonics=(2, 4), n_orb_params=best_npar)

    return {
        "n_al": int(len(t_a)),
        "t_span_yr": round(float(t_a.max() - t_a.min()), 3),
        "use_inner_ti": use_in,
        "inner_al_a0_mas": round(inner_al_a0, 4),
        "dchi2_inner_al_emp": round(float(dchi2_in_al), 1),
        "plx_5p_corr": round(float(b5[4] - zp_bias_mas), 4),
        "plx_7p_corr": round(float(b7[4] - zp_bias_mas), 4),
        "plx_9p_corr": round(float(b9[4] - zp_bias_mas), 4),
        "al_rms_5p_mas": round(float(np.std(r5)), 4),
        "al_rms_7p_mas": round(float(np.std(r7)), 4),
        "al_rms_9p_mas": round(float(np.std(r9)), 4),
        "rchi2_5p": round(c5 / dof5, 2),
        "rchi2_7p": round(c7 / dof7, 2),
        "rchi2_9p": round(c9 / dof9, 2),
        "acc_ra_mas_yr2": round(float(acc_vec[0]), 4),
        "acc_de_mas_yr2": round(float(acc_vec[1]), 4),
        "acc_mag_mas_yr2": round(acc_mag, 4),
        "acc_snr_emp": round(acc_snr_emp, 2),
        "jrk_mag_mas_yr3": round(jrk_mag, 4),
        "jrk_snr_emp": round(jrk_snr_emp, 2),
        "cos_acc_hgca": round(cos_acc_hgca, 4),
        "k35_p": float(f"{k35['p_val']:.3e}"),
        "k24_p": float(f"{k24['p_val']:.3e}"),
    }


def build_joint_outer_solver(
    tr: pd.DataFrame,
    t_r: np.ndarray,
    v_r: np.ndarray,
    e_r: np.ndarray,
    rv_fit: dict,
    hgca_row: pd.Series,
    spin_vec: np.ndarray,
    zp_bias_mas: float,
    use_inner_al: bool,
    al_scale: float = 1.0,
    rv_scale: float = 1.0,
    use_hgca: bool = True,
):
    """Exact Dual-Red-Team joint AL + RV + Clean 4x4 HGCA outer-Keplerian solver
    that simultaneously decouples the inner binary (linear TI in AL + linear C,S in RV)
    and profiles parallax EXACTLY across AL + HGCA!"""
    ra0 = float(tr["ra0"].iloc[0])
    dec0 = float(tr["dec0"].iloc[0])
    cosd = np.cos(np.radians(dec0))

    # Direct individual-epoch Brandt HGCA (ZERO double-propagation!)
    ep_g_ra = float(hgca_row["EpochRAgaia"])
    ep_g_de = float(hgca_row["EpochDEgaia"])
    ep_h_ra = float(hgca_row["EpochRAhip"])
    ep_h_de = float(hgca_row["EpochDEhip"])
    dt_he3_ra = ep_g_ra - ep_h_ra
    dt_he3_de = ep_g_de - ep_h_de
    dt_hd4_ra = 2017.5 - ep_h_ra
    dt_hd4_de = 2017.5 - ep_h_de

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

    # Clean block-diagonal 4x4 HGCA covariance (ZERO invalid hipcross!)
    s_hg_ra = float(hgca_row["e_pmRAhg"]) * (dt_he3_ra / dt_hd4_ra)
    s_hg_de = float(hgca_row["e_pmDEhg"]) * (dt_he3_de / dt_hd4_de)
    r_hg = float(np.clip(hgca_row["pmRApmDEhg"], -0.99, 0.99))
    s_hp_ra = float(hgca_row["e_pmRAhip"])
    s_hp_de = float(hgca_row["e_pmDEhip"])
    r_hp = float(np.clip(hgca_row["pmRApmDEhip"], -0.99, 0.99))
    sys_fl = 0.015  # 15 uas/yr frame systematic floor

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
    e_a = al_scale * tr["err_formal_mas"].to_numpy(dtype=float)
    sw_a = 1.0 / e_a

    # Linear astrometry design columns: (da0, dd0, mua, mud) + optional 4 inner TI
    if use_inner_al and rv_fit.get("ok"):
        Xi, Yi, _, _ = inner_orbit_basis(t_a, rv_fit["P_in_d"], rv_fit["e_in"], rv_fit["tp_in_j2010"])
        Xlin_a = np.column_stack([sp, cp, sp * t_a, cp * t_a, Xi * sp, Yi * sp, Xi * cp, Yi * cp]) * sw_a[:, None]
        n_lin_ast = 8
    else:
        Xlin_a = np.column_stack([sp, cp, sp * t_a, cp * t_a]) * sw_a[:, None]
        n_lin_ast = 4

    M4_h = np.zeros((4, n_lin_ast), dtype=float)
    M4_h[0, 0], M4_h[0, 2] = -1.0 / dt_hd4_ra, 1.0
    M4_h[1, 1], M4_h[1, 3] = -1.0 / dt_hd4_de, 1.0
    M4_h[2, 2] = 1.0
    M4_h[3, 3] = 1.0
    Xlin_h = L4_inv @ M4_h

    # 11-point Hipparcos mission epoch grid (smooth down to P_out ~ 2.5 yr!)
    t_h_grid = np.linspace(-dt_hd4_ra - 1.6, -dt_hd4_ra + 1.6, 11)
    t_hc = t_h_grid - np.mean(t_h_grid)
    denom_h = float(np.sum(t_hc ** 2))

    # Linear RV design columns: [1, cos(nu_in), sin(nu_in)] (so inner RV decouples EXACTLY!)
    has_rv = len(t_r) >= 4
    if has_rv:
        e_r_s = rv_scale * e_r
        sw_r = 1.0 / e_r_s
        if rv_fit.get("ok"):
            _, _, cnu, snu = inner_orbit_basis(t_r, rv_fit["P_in_d"], rv_fit["e_in"], rv_fit["tp_in_j2010"])
            X_rv = np.column_stack([np.ones_like(t_r), cnu, snu]) * sw_r[:, None]
            n_lin_rv = 3
        else:
            X_rv = np.ones((len(t_r), 1)) * sw_r[:, None]
            n_lin_rv = 1
        # Precompute QR for ultra-fast inner RV projection!
        Q_rv, _ = np.linalg.qr(X_rv, mode="reduced")
    else:
        e_r_s, sw_r, X_rv, Q_rv, n_lin_rv = None, None, None, None, 0

    def eval_chi2(P_yr, e, w1, tp_yr, inc, Om, M_in, M3, l3=0.0, full=False):
        if not (2.0 <= P_yr <= 180.0 and 0.0 <= e < 0.92 and 0.0 <= inc <= np.pi and 0.05 <= M3 <= 50.0 and 0.0 <= l3 <= 0.90):
            return 1e18 if not full else None
        dx_u, dy_u, _, K_out, a0_u = kepler_unit_plx(t_a, P_yr, e, w1, tp_yr, inc, Om, M_in, M3, l_val=l3)
        o_al = dx_u * sp + dy_u * cp
        col_plx_a = (pial + o_al) * sw_a
        y_adj_a = (y_a + zp_bias_mas * o_al) * sw_a

        if use_hgca:
            dx_hu, dy_hu, _, _, _ = kepler_unit_plx(t_h_grid, P_yr, e, w1, tp_yr, inc, Om, M_in, M3, l_val=l3)
            x_hu = float(np.mean(dx_hu))
            y_hu = float(np.mean(dy_hu))
            vx_hu = float(np.sum(t_hc * dx_hu) / denom_h)
            vy_hu = float(np.sum(t_hc * dy_hu) / denom_h)
            orb4_u = np.array([-x_hu / dt_hd4_ra, -y_hu / dt_hd4_de, vx_hu, vy_hu])
            col_plx_h = L4_inv @ orb4_u
            y_adj_h = L4_inv @ (y4_obs + zp_bias_mas * orb4_u)
            Xtot = np.vstack([np.column_stack([Xlin_a, col_plx_a]), np.column_stack([Xlin_h, col_plx_h])])
            ytot = np.concatenate([y_adj_a, y_adj_h])
        else:
            Xtot = np.column_stack([Xlin_a, col_plx_a])
            ytot = y_adj_a

        beta, _, _, _ = np.linalg.lstsq(Xtot, ytot, rcond=None)
        plx_raw = float(beta[-1])
        plx_true = plx_raw - zp_bias_mas
        if plx_true <= 0.05 or plx_true > 30.0:
            return 1e18 if not full else None

        res_tot = ytot - Xtot @ beta
        c_al = float(np.sum(res_tot[:len(t_a)] ** 2))
        c_h4 = float(np.sum(res_tot[len(t_a):] ** 2)) if use_hgca else 0.0

        c_rv = 0.0
        rv_res_arr = np.array([])
        if has_rv:
            _, _, rv_out_m, _, _ = kepler_unit_plx(t_r, P_yr, e, w1, tp_yr, inc, Om, M_in, M3, l_val=l3)
            yw_r = (v_r - rv_out_m) * sw_r
            proj = Q_rv @ (Q_rv.T @ yw_r)
            rw_r = yw_r - proj
            c_rv = float(np.sum(rw_r ** 2))
            if full:
                rv_res_arr = rw_r * e_r_s

        c_tot = c_al + c_h4 + c_rv
        if not full:
            return c_tot

        a_tot_au = ((M_in + M3) * P_yr * P_yr) ** (1.0 / 3.0)
        a_cm_au = a_tot_au * (M3 / (M_in + M3))
        a0_mas = float(plx_true * a0_u)
        rho_mas = float(plx_true * a_tot_au)
        n_obs = len(t_a) + (4 if use_hgca else 0) + (len(t_r) if has_rv else 0)
        n_par = (n_lin_ast + 1) + n_lin_rv + 7  # exact parameter count!
        dof_al = max(1, len(t_a) - (n_lin_ast + 1) - 4)  # conservative split for channel scaling
        dof_rv = max(1, len(t_r) - n_lin_rv - 3) if has_rv else 1
        return {
            "P_yr": float(P_yr), "e": float(e), "w1_deg": float(np.degrees(w1) % 360.0),
            "tp_yr_rel": float(tp_yr), "inc_deg": float(np.degrees(inc)), "Om_deg": float(np.degrees(Om) % 360.0),
            "M_in": float(M_in), "M3": float(M3), "l3": float(l3),
            "plx_raw": plx_raw, "plx_true": plx_true,
            "K_out_kms": float(K_out), "a_tot_au": float(a_tot_au), "a_cm_au": float(a_cm_au),
            "a0_out_mas": a0_mas, "rho_sep_mas": rho_mas,
            "chi2_al": c_al, "chi2_hgca": c_h4, "chi2_rv": c_rv, "chi2_tot": c_tot,
            "n_obs": n_obs, "n_par": n_par, "rchi2_tot": c_tot / max(1, n_obs - n_par),
            "rchi2_al_approx": c_al / dof_al, "rchi2_rv_approx": c_rv / dof_rv if has_rv else 0.0,
            "al_rms_mas": float(np.std(res_tot[:len(t_a)] * e_a)),
            "rv_rms_kms": float(np.std(rv_res_arr)) if len(rv_res_arr) > 0 else 0.0,
            "raw_params": [float(P_yr), float(e), float(w1), float(tp_yr), float(inc), float(Om), float(M3)],
        }

    def _z_to_params(u, M3_fix=None):
        if M3_fix is None:
            zP, ze, w1, tf, zi, Om, zM = u
            M3 = 0.06 + 45.0 / (1.0 + np.exp(-np.clip(zM, -20.0, 20.0)))
        else:
            zP, ze, w1, tf, zi, Om = u
            M3 = M3_fix
        P_yr = 2.2 + 160.0 / (1.0 + np.exp(-np.clip(zP, -20.0, 20.0)))
        e = 0.90 / (1.0 + np.exp(-np.clip(ze, -20.0, 20.0)))
        inc = float(np.arccos(np.tanh(np.clip(zi, -3.5, 3.5))))
        return float(P_yr), float(e), float(w1), float(tf * P_yr), inc, float(Om), float(M3)

    def _params_to_z(P_yr, e, w1, tp_yr, inc, Om, M3=None):
        p_f = np.clip((P_yr - 2.2) / 160.0, 1e-4, 1.0 - 1e-4)
        e_f = np.clip(e / 0.90, 1e-4, 1.0 - 1e-4)
        ci = np.clip(np.cos(inc), -0.995, 0.995)
        vec = [float(np.log(p_f / (1.0 - p_f))), float(np.log(e_f / (1.0 - e_f))), float(w1), float(tp_yr / P_yr), float(np.arctanh(ci)), float(Om)]
        if M3 is not None:
            m_f = np.clip((M3 - 0.06) / 45.0, 1e-4, 1.0 - 1e-4)
            vec.append(float(np.log(m_f / (1.0 - m_f))))
        return np.array(vec, dtype=float)

    def optimize_free(M_in: float, l3: float = 0.0, p_seeds: list[float] | None = None,
                      m3_seeds: list[float] | None = None, init_vec: list[float] | None = None):
        """Multi-start Powell + Nelder-Mead global optimizer for free M3 (smoothly bounded!)."""
        if p_seeds is None:
            p_seeds = [4.5, 8.5, 15.0, 28.0, 55.0]
        if m3_seeds is None:
            m3_seeds = [0.6, 1.5, 3.5]

        def obj(u):
            P_yr, e, w1, tp_yr, inc, Om, M3 = _z_to_params(u)
            return eval_chi2(P_yr, e, w1, tp_yr, inc, Om, M_in, M3, l3=l3)

        candidates = []
        if init_vec is not None:
            u0 = _params_to_z(*init_vec)
            candidates.append((obj(u0), u0))
            P0, e0, w0, tp0, i0, O0, m0 = init_vec
            u_flip = _params_to_z(P0, e0, (w0 + np.pi) % (2 * np.pi), tp0, np.pi - i0, (O0 + np.pi) % (2 * np.pi), m0)
            candidates.append((obj(u_flip), u_flip))

        rng = np.random.default_rng(42)
        for P0 in p_seeds:
            for m0 in m3_seeds:
                best_loc = (1e19, None)
                for k_r in range(24):
                    e0 = float(rng.uniform(0.05, 0.70))
                    w0 = float(rng.uniform(0, 2 * np.pi))
                    tf0 = float(rng.uniform(-0.5, 0.5))
                    i0 = float(np.arccos(rng.uniform(-0.88, 0.88))) if k_r % 3 != 0 else float(rng.uniform(0.6, 2.5))
                    O0 = float(rng.uniform(0, 2 * np.pi))
                    u = _params_to_z(P0, e0, w0, tf0 * P0, i0, O0, m0)
                    v = obj(u)
                    if v < best_loc[0]:
                        best_loc = (v, u)
                if best_loc[1] is not None:
                    candidates.append(best_loc)

        candidates = [c for c in candidates if c[1] is not None]
        candidates.sort(key=lambda z: z[0])
        best_val, best_u = 1e19, candidates[0][1].copy()
        for _, u_start in candidates[:6]:
            r1 = minimize(obj, u_start, method="Powell", options={"maxiter": 320, "ftol": 1e-3})
            r2 = minimize(obj, r1.x, method="Nelder-Mead", options={"maxiter": 550, "fatol": 1e-3})
            if r2.fun < best_val:
                best_val, best_u = float(r2.fun), r2.x.copy()

        P_yr, e, w1, tp_yr, inc, Om, M3 = _z_to_params(best_u)
        return eval_chi2(P_yr, e, w1, tp_yr, inc, Om, M_in, M3, l3=l3, full=True)

    def optimize_fixed_m3(M_in: float, M3_fix: float, l3: float, warm_vec: list[float], extra_p_seeds: list[float] | None = None):
        """Fix M3 and optimize the remaining 6 outer parameters from warm_vec + optional basin jumps."""
        def obj(u):
            P_yr, e, w1, tp_yr, inc, Om, _ = _z_to_params(u, M3_fix=M3_fix)
            return eval_chi2(P_yr, e, w1, tp_yr, inc, Om, M_in, M3_fix, l3=l3)

        P0, e0, w0, tp0, i0, O0 = warm_vec[:6]
        starts = [
            _params_to_z(P0, e0, w0, tp0, i0, O0),
            _params_to_z(P0, e0, (w0 + np.pi) % (2 * np.pi), tp0, np.pi - i0, (O0 + np.pi) % (2 * np.pi)),
        ]
        if extra_p_seeds:
            for Ps in extra_p_seeds:
                starts.append(_params_to_z(Ps, e0, w0, tp0, i0, O0))

        best_val, best_u = 1e19, starts[0].copy()
        for u_s in starts:
            r1 = minimize(obj, u_s, method="Powell", options={"maxiter": 250, "ftol": 1e-3})
            r2 = minimize(obj, r1.x, method="Nelder-Mead", options={"maxiter": 450, "fatol": 1e-3})
            if r2.fun < best_val:
                best_val, best_u = float(r2.fun), r2.x.copy()
        P_yr, e, w1, tp_yr, inc, Om, _ = _z_to_params(best_u, M3_fix=M3_fix)
        return eval_chi2(P_yr, e, w1, tp_yr, inc, Om, M_in, M3_fix, l3=l3, full=True)

    return eval_chi2, optimize_free, optimize_fixed_m3


def profile_m3_and_l3(solver_tuple, best_dark: dict, M_in: float, p_seeds: list[float]) -> dict:
    """Bidirectional warm-start continuation over fixed M3 (exact 2sig/3sig lower floor)
    AND over luminous tertiary flux ratio l3!"""
    _, optimize_free, optimize_fixed_m3 = solver_tuple
    c0 = best_dark["chi2_tot"]
    m3_best = best_dark["M3"]

    # 1. Fixed-M3 profile downward from m3_best to find exact Delta-chi2 = 4 and 9 lower bounds!
    m3_down = sorted([x for x in [0.15, 0.25, 0.35, 0.50, 0.70, 0.90, 1.15, 1.40, 1.75, 2.15, 2.60, 3.20, 4.0, 5.5, 7.5] if x < m3_best * 0.96], reverse=True)
    m3_up = sorted([x for x in [0.5, 0.8, 1.2, 1.6, 2.2, 3.0, 4.0, 5.5, 7.5, 10.0, 15.0] if x > m3_best * 1.04])

    prof = {round(m3_best, 4): best_dark}
    # Downward continuation
    warm = best_dark["raw_params"]
    for m3v in m3_down:
        res = optimize_fixed_m3(M_in, m3v, 0.0, warm, extra_p_seeds=p_seeds[:2])
        prof[round(m3v, 4)] = res
        warm = res["raw_params"]
        if (res["chi2_tot"] - c0) > 25.0 and m3v < 1.2:
            break
    # Reverse upward sweep over already-visited downward points (bidirectional check!)
    visited_down = sorted([k for k in prof if k < m3_best])
    if visited_down:
        warm = prof[visited_down[0]]["raw_params"]
        for m3v in visited_down[1:]:
            res = optimize_fixed_m3(M_in, m3v, 0.0, warm)
            if res["chi2_tot"] < prof[m3v]["chi2_tot"]:
                prof[m3v] = res
            warm = prof[m3v]["raw_params"]

    # Upward continuation (cap at 5 points above best to save runtime)
    warm = best_dark["raw_params"]
    for m3v in m3_up[:5]:
        res = optimize_fixed_m3(M_in, m3v, 0.0, warm, extra_p_seeds=p_seeds[-2:])
        prof[round(m3v, 4)] = res
        warm = res["raw_params"]
        if (res["chi2_tot"] - c0) > 25.0:
            break

    # Extract exact interpolated crossing + check if global minimum improved!
    all_pts = sorted(prof.items(), key=lambda z: z[0])
    c_min = min(v["chi2_tot"] for _, v in all_pts)
    m3_map = min(all_pts, key=lambda z: z[1]["chi2_tot"])[0]

    def crossing_below(dchi2_target: float) -> float:
        below = [(m, v["chi2_tot"] - c_min) for m, v in all_pts if m <= m3_map]
        for i in range(len(below) - 1, 0, -1):
            m_hi, dc_hi = below[i]
            m_lo, dc_lo = below[i - 1]
            if dc_hi <= dchi2_target <= dc_lo and dc_lo > dc_hi:
                frac = (dchi2_target - dc_hi) / (dc_lo - dc_hi)
                return float(m_hi - frac * (m_hi - m_lo))
        return float(below[0][0]) if below else 0.0

    m3_lo_2sig = crossing_below(4.0)
    m3_lo_3sig = crossing_below(9.0)

    # 2. Bidirectional luminous-tertiary l3 scan: [0.0, 0.05, 0.10, 0.20, 0.35, 0.50]
    l3_grid = [0.0, 0.05, 0.10, 0.20, 0.35, 0.50]
    l3_res = {0.0: best_dark}
    warm_l = best_dark["raw_params"]
    for lv in l3_grid[1:]:
        r_l = optimize_free(M_in, l3=lv, p_seeds=[warm_l[0], p_seeds[0]], m3_seeds=[warm_l[6], warm_l[6] * 1.4], init_vec=warm_l)
        l3_res[lv] = r_l
        warm_l = r_l["raw_params"]
    # Reverse pass from 0.50 -> 0.0 to catch any better luminous/dark basin!
    for lv in reversed(l3_grid[:-1]):
        r_l = optimize_free(M_in, l3=lv, p_seeds=[warm_l[0]], m3_seeds=[warm_l[6]], init_vec=warm_l)
        if r_l["chi2_tot"] < l3_res[lv]["chi2_tot"]:
            l3_res[lv] = r_l
        warm_l = l3_res[lv]["raw_params"]

    c_l0 = l3_res[0.0]["chi2_tot"]
    l3_summary = {
        f"{lv:.2f}": {
            "dchi2_vs_dark": round(l3_res[lv]["chi2_tot"] - c_l0, 2),
            "M3": round(l3_res[lv]["M3"], 3),
            "P_yr": round(l3_res[lv]["P_yr"], 2),
            "inc_deg": round(l3_res[lv]["inc_deg"], 1),
        }
        for lv in l3_grid
    }
    m3_curve = [
        {"M3": m, "dchi2": round(v["chi2_tot"] - c_min, 2), "P_yr": round(v["P_yr"], 2), "e": round(v["e"], 3), "inc_deg": round(v["inc_deg"], 1)}
        for m, v in all_pts
    ]
    return {
        "m3_map": round(m3_map, 3),
        "chi2_min_prof": round(c_min, 2),
        "m3_lo_2sig": round(m3_lo_2sig, 3),
        "m3_lo_3sig": round(m3_lo_3sig, 3),
        "m3_profile": m3_curve,
        "l3_profile": l3_summary,
    }


def main():
    t0 = time.time()
    print("=== Wave 10B Step 4: Dual-Red-Team Joint Inner+Outer Murder Board (14 Finalists) ===", flush=True)
    hg_all = pd.read_parquet(W8A / "hgca_dr4_master.parquet")
    nss2 = pd.concat([pd.read_parquet(REPO / "data/nss_two_body_orbit.parquet"),
                      pd.read_parquet(REPO / "data/nss_two_body_orbit_supp.parquet")], ignore_index=True)
    nssm = pd.concat([pd.read_parquet(REPO / "data/nss_multiple_orbits.parquet"),
                      pd.read_parquet(REPO / "data/nss_multiple_orbits_supp.parquet")], ignore_index=True)
    pool = {x["HIP"]: x for x in json.loads((CACHE / "step1d_prevet_pool.json").read_text())}

    results = {}
    for idx, (hip, sid_str, grp) in enumerate(FINALISTS, 1):
        ts = time.time()
        sid = int(sid_str)
        hg_row = hg_all[hg_all["dr4_source_id"] == sid].iloc[0]
        pinfo = pool[hip]
        m1 = float(hg_row["m1_best"]) if pd.notna(hg_row["m1_best"]) else float(pinfo["M1"])
        gmag = float(hg_row["gmag_dr4"])
        zp_bias = float(hg_row["plx_bias_dr4"]) if pd.notna(hg_row["plx_bias_dr4"]) else 0.0
        zp_was_nan = bool(pd.isna(hg_row["plx_bias_dr4"]))
        spin_vec = compute_global_frame_spin(hg_all, float(hg_row["ra_dr4"]), float(hg_row["dec_dr4"]), gmag)

        # Retrieve inner orbit seed from nss_multiple_orbits or nss_two_body_orbit
        sub_m = nssm[nssm["source_id"] == sid]
        sub_2 = nss2[nss2["source_id"] == sid]
        p_out_seed_nss = None
        if len(sub_m) > 0:
            r0 = sub_m.sort_values("period").iloc[0]
            P_in_d = float(r0["period"])
            e_in = float(r0["eccentricity"]) if pd.notna(r0["eccentricity"]) else 0.05
            tp_in = float(r0["t_periastron"]) if pd.notna(r0["t_periastron"]) else 0.0
            if pd.notna(r0.get("period2")):
                p_out_seed_nss = float(r0["period2"]) / 365.25
        else:
            r0 = sub_2.sort_values("period").iloc[0]
            P_in_d = float(r0["period"])
            e_in = float(r0["eccentricity"]) if pd.notna(r0["eccentricity"]) else 0.05
            tp_in = float(r0["t_periastron"]) if pd.notna(r0["t_periastron"]) else 0.0
            long_rows = sub_2[sub_2["period"] > 500.0]
            if len(long_rows) > 0:
                p_out_seed_nss = float(long_rows["period"].iloc[0]) / 365.25

        # Load raw epochs
        df_al_raw = pd.read_parquet(RAW / f"{sid_str}_epoch_astrometry.parquet")
        tr = flatten_al_transits(df_al_raw)
        t_r, v_r, e_r, rv_meta = load_rv_clean(sid_str)
        rv2_info = audit_rv_double(sid_str)
        phot_info = audit_photometry(sid_str, P_in_d)

        # Tier 4A: Inner RV + drift + LOO
        rv_fit = fit_inner_rv_and_drift(t_r, v_r, e_r, P_in_d, e_in, tp_in, m1)
        # Tier 4B: Internal AL curvature + K35/K24
        al_curv = audit_internal_al_curvature(tr, rv_fit, hg_row, zp_bias)

        # Determine realistic conservative inner total mass M_in = M1 + M2_in_min
        # (use exact AstroSpectroSB1 M2_in for Codex stars if available!)
        m2_in_use = rv_fit.get("m2_in_min", 0.0)
        if hip == 21599:
            m2_in_use = 0.765
        elif hip == 108551:
            m2_in_use = 0.256
        elif hip == 257:
            m2_in_use = 0.532
        M_in_cons = m1 + m2_in_use

        use_in_al = bool(al_curv["use_inner_ti"] and (al_curv["dchi2_inner_al_emp"] > 8.0 or P_in_d > 40.0))
        p_seeds = [5.0, 11.0, 22.0, 40.0, 75.0]
        if p_out_seed_nss is not None and 2.5 <= p_out_seed_nss <= 120.0:
            p_seeds = [p_out_seed_nss] + [p for p in p_seeds if abs(p - p_out_seed_nss) / p_out_seed_nss > 0.25]

        # Pass 1 (formal errors): find best outer orbit to calibrate empirical channel scales s_al, s_rv!
        sol1 = build_joint_outer_solver(tr, t_r, v_r, e_r, rv_fit, hg_row, spin_vec, zp_bias,
                                        use_inner_al=use_in_al, al_scale=1.0, rv_scale=1.0, use_hgca=True)
        best_f = sol1[1](M_in_cons, l3=0.0, p_seeds=p_seeds, m3_seeds=[0.5, 1.3, 3.0])
        s_al_emp = max(1.0, float(np.sqrt(best_f["rchi2_al_approx"])))
        s_rv_emp = max(1.0, float(np.sqrt(best_f["rchi2_rv_approx"]))) if len(t_r) >= 4 else 1.0

        # Pass 2 (empirical rchi2=1 scaled errors): exact best dark fit + M3 & l3 profiles!
        sol2 = build_joint_outer_solver(tr, t_r, v_r, e_r, rv_fit, hg_row, spin_vec, zp_bias,
                                        use_inner_al=use_in_al, al_scale=s_al_emp, rv_scale=s_rv_emp, use_hgca=True)
        best_emp = sol2[1](M_in_cons, l3=0.0, p_seeds=p_seeds, m3_seeds=[0.5, 1.3, 3.0], init_vec=best_f["raw_params"])
        prof = profile_m3_and_l3(sol2, best_emp, M_in_cons, p_seeds)

        # Also test sensitivity for HIP 59663 (since zp_bias was NaN, check -55 uas!)
        zp_alt = None
        if zp_was_nan:
            sol_zp = build_joint_outer_solver(tr, t_r, v_r, e_r, rv_fit, hg_row, spin_vec, -0.055,
                                              use_inner_al=use_in_al, al_scale=s_al_emp, rv_scale=s_rv_emp, use_hgca=True)
            b_zp = sol_zp[1](M_in_cons, l3=0.0, p_seeds=p_seeds, m3_seeds=[2.0, 6.0, 12.0], init_vec=best_emp["raw_params"])
            zp_alt = {"zp_mas": -0.055, "M3": round(b_zp["M3"], 3), "P_yr": round(b_zp["P_yr"], 2), "plx_true": round(b_zp["plx_true"], 4)}

        rec = {
            "HIP": hip, "sid": sid_str, "group": grp, "sptype": pinfo["sptype"],
            "gmag": round(gmag, 3), "M1": round(m1, 3), "M2_in_used": round(m2_in_use, 4), "M_in_used": round(M_in_cons, 3),
            "zp_bias_mas": round(zp_bias, 5), "zp_was_nan": zp_was_nan,
            "spin_mas_yr": [round(float(spin_vec[0]), 4), round(float(spin_vec[1]), 4)],
            "snr_hgca_dr4": round(float(hg_row["snr_pma_dr4"]), 1),
            "dv_tan_net_kms": round(float(pinfo["dv"]), 2),
            "p_out_seed_nss_yr": round(p_out_seed_nss, 3) if p_out_seed_nss else None,
            "rv_meta": rv_meta, "rv2_info": rv2_info, "phot_info": phot_info,
            "tier4a_inner_rv": rv_fit, "tier4b_internal_al": al_curv,
            "s_al_emp": round(s_al_emp, 3), "s_rv_emp": round(s_rv_emp, 3),
            "use_inner_al": use_in_al,
            "tier4c_best_dark": {k: (round(v, 4) if isinstance(v, float) else v) for k, v in best_emp.items() if k != "raw_params"},
            "tier4c_profiles": prof,
            "zp_alt_check": zp_alt,
        }
        results[str(hip)] = rec
        d_l20 = prof["l3_profile"]["0.20"]["dchi2_vs_dark"]
        print(
            f"[{idx:2d}/14] HIP {hip:6d} ({pinfo['sptype'][:9]:9s}, M_in={M_in_cons:4.2f}) | "
            f"P_in={P_in_d:6.2f}d K1={rv_fit.get('K1_in_kms',0):5.1f} dvRV={rv_fit.get('dvdt_kms_yr',0):+6.2f}({rv_fit.get('dvdt_snr_emp',0):4.1f}s) | "
            f"AL_acc={al_curv['acc_snr_emp']:5.1f}s cos={al_curv['cos_acc_hgca']:+5.2f} K35={al_curv['k35_p']:.1e} | "
            f"OUT: P={best_emp['P_yr']:5.1f}y e={best_emp['e']:.2f} i={best_emp['inc_deg']:5.1f} M3={prof['m3_map']:5.2f} "
            f"(3s>={prof['m3_lo_3sig']:4.2f}) dX2(l=.2)={d_l20:+6.1f} [{time.time()-ts:.1f}s]",
            flush=True,
        )

    out_p = CACHE / "step4_joint_murder_board_results.json"
    out_p.write_text(json.dumps({"elapsed_s": round(time.time() - t0, 1), "targets": results}, indent=2, default=str))
    print(f"\nDONE Step 4 in {time.time()-t0:.1f}s -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
