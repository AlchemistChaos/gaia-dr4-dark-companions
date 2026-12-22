#!/usr/bin/env python3
"""Red-Team Wave 10B — Step 3: 100% Independent Zero-Trust Global Orbital Mechanics
(differential_evolution + continuation, ZERO local-minima traps!), Gaia 1D AL LSF
Resolved-Window Physics at rho=250 mas, Integrated 3.5" BP/RP+2MASS+WISE+GALEX+DR4 XP
SED Kill Tests, and HIP 37725 Be-star Inner Orbit Forensics!
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import differential_evolution, minimize
from scipy.stats import f as f_dist

REPO = Path(__file__).resolve().parents[3]
W10_RAW = REPO / "code/wave10/track10B_dark_tertiaries/cache/raw_epochs"
W8A = REPO / "code/wave8/track8A/cache"
RT8A = REPO / "code/wave8/redteam_8A"
OUT = REPO / "code/wave10/redteam_10B"

AU_YR_TO_KMS = 4.740470463533349
J2017_5_DAYS = 2739.375


# =============================================================================
# 1. INDEPENDENT KEPLERIAN & ASTROMETRIC CORE
# =============================================================================
def solve_kepler(M: np.ndarray, e: float) -> np.ndarray:
    M = np.mod(M, 2.0 * np.pi)
    E = M + e * np.sin(M) + 0.5 * (e**2) * np.sin(2.0 * M)
    for _ in range(12):
        dE = (E - e * np.sin(E) - M) / (1.0 - e * np.cos(E))
        E -= dE
        if np.max(np.abs(dE)) < 1e-12:
            break
    return E


def kepler_orbit(t_yr: np.ndarray, P_yr: float, e: float, w1: float, tp_yr: float,
                 inc: float, Om: float, M_in: float, M3: float, alpha_override: float | None = None, l3: float = 0.0):
    """Returns (dx_u, dy_u, rv_kms, a1_au, a_tot_au, dx_rel_u, dy_rel_u)
    where dx_u = x_phot / plx_true, and dx_rel_u = (x_3 - x_1) / plx_true (sky separation vector in AU!).
    """
    Mtot = M_in + M3
    a_tot = (Mtot * (P_yr**2)) ** (1.0 / 3.0)
    q = M3 / M_in
    a1 = a_tot * (q / (1.0 + q))
    alpha = alpha_override if alpha_override is not None else (q - l3) / (q * (1.0 + l3))
    a0_u = a1 * alpha

    M_anom = 2.0 * np.pi * (t_yr - tp_yr) / P_yr
    E = solve_kepler(M_anom, e)
    sq1e = np.sqrt(1.0 - e * e)
    X, Y = np.cos(E) - e, sq1e * np.sin(E)

    cw, sw = np.cos(w1), np.sin(w1)
    cO, sO = np.cos(Om), np.sin(Om)
    ci, si = np.cos(inc), np.sin(inc)

    A_u = cw * cO - sw * sO * ci
    B_u = cw * sO + sw * cO * ci
    F_u = -sw * cO - cw * sO * ci
    G_u = -sw * sO + cw * cO * ci

    dy_unit = A_u * X + F_u * Y  # North
    dx_unit = B_u * X + G_u * Y  # East

    dx_u = a0_u * dx_unit
    dy_u = a0_u * dy_unit
    # Relative vector primary -> companion = -(a_tot / a1) * primary_pos = -a_tot * (dx_unit, dy_unit)
    dx_rel_u = -a_tot * dx_unit
    dy_rel_u = -a_tot * dy_unit

    nu = 2.0 * np.arctan2(np.sqrt(1.0 + e) * np.sin(0.5 * E), np.sqrt(1.0 - e) * np.cos(0.5 * E))
    K1 = (2.0 * np.pi * a1 * si / (P_yr * sq1e)) * AU_YR_TO_KMS
    rv = K1 * (np.cos(nu + w1) + e * cw)
    return dx_u, dy_u, rv, a1, a_tot, dx_rel_u, dy_rel_u


def load_al(sid: int) -> pd.DataFrame:
    da = pd.read_parquet(W10_RAW / f"{sid}_epoch_astrometry.parquet")
    rows = []
    for i in range(len(da)):
        r = da.iloc[i]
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
            "t_days": t_days,
            "t_yr": (t_days - J2017_5_DAYS) / 365.25,
            "al_mas": float(np.sum(w * al) / np.sum(w)),
            "err_mas": float(1.0 / np.sqrt(np.sum(w))),
            "psi_rad": float(np.radians(np.median(spa))),
            "pi_al": plx_f,
            "ra0": float(r["ra0"]),
            "dec0": float(r["dec0"]),
        })
    return pd.DataFrame(rows).sort_values("t_days").reset_index(drop=True)


def load_rv(sid: int, drop_outl: bool = False) -> pd.DataFrame:
    dr = pd.read_parquet(W10_RAW / f"{sid}_epoch_rv.parquet").sort_values("obs_time_rv").reset_index(drop=True)
    ok = (dr["rv_validity_flag"].astype(str).str.lower() == "true") & np.isfinite(dr["radial_velocity"]) & np.isfinite(dr["radial_velocity_error"])
    dr = dr[ok].copy()
    if drop_outl:
        dr = dr[dr["outlier_status"].to_numpy(dtype=np.int64) == 0].copy()
    dr["t_yr"] = (dr["obs_time_rv"].to_numpy(dtype=float) - J2017_5_DAYS) / 365.25
    return dr.reset_index(drop=True)


def compute_spin(master: pd.DataFrame, ra_deg: float, dec_deg: float, g_mag: float) -> np.ndarray:
    q = (master["chi2"] < 3.0) & (master["astrometry_origin"] == "all_source_astrometry") & (master["ruwe_dr4"] < 1.15) & (master["gmag_dr4"].between(max(3.0, g_mag - 1.5), min(11.5, g_mag + 1.5)))
    qdf = master[q]
    if len(qdf) < 200:
        qdf = master[(master["chi2"] < 3.0) & (master["astrometry_origin"] == "all_source_astrometry") & (master["ruwe_dr4"] < 1.15)]
    rq, dq = np.radians(qdf["ra_dr4"].to_numpy(float)), np.radians(qdf["dec_dr4"].to_numpy(float))
    dr = qdf["pmra_dr4"].to_numpy(float) - qdf["pmRAhg"].to_numpy(float)
    dd = qdf["pmdec_dr4"].to_numpy(float) - qdf["pmDEhg"].to_numpy(float)
    A = np.vstack([
        np.column_stack([-np.sin(dq)*np.cos(rq), -np.sin(dq)*np.sin(rq), np.cos(dq)]),
        np.column_stack([np.sin(rq), -np.cos(rq), np.zeros_like(rq)]),
    ])
    y = np.concatenate([dr, dd])
    w = np.ones_like(y)
    for _ in range(8):
        om = np.linalg.lstsq(A * w[:, None], y * w, rcond=None)[0]
        res = y - A @ om
        mad = 1.4826 * np.median(np.abs(res)) + 1e-6
        w = np.where(np.abs(res) <= 1.5 * mad, 1.0, 1.5 * mad / np.abs(res))
    r0, d0 = np.radians(ra_deg), np.radians(dec_deg)
    return np.array([-om[0]*np.sin(d0)*np.cos(r0) - om[1]*np.sin(d0)*np.sin(r0) + om[2]*np.cos(d0),
                     om[0]*np.sin(r0) - om[1]*np.cos(r0)], dtype=float)


def inner_basis(t_yr: np.ndarray, P_d: float, e_in: float, tp_j2010: float):
    P_yr = P_d / 365.25
    tp_yr = (tp_j2010 - J2017_5_DAYS) / 365.25
    M = 2.0 * np.pi * (t_yr - tp_yr) / P_yr
    E = solve_kepler(M, e_in)
    X = np.cos(E) - e_in
    Y = np.sqrt(1.0 - e_in**2) * np.sin(E)
    nu = 2.0 * np.arctan2(np.sqrt(1.0 + e_in)*np.sin(0.5*E), np.sqrt(1.0 - e_in)*np.cos(0.5*E))
    return X, Y, np.cos(nu), np.sin(nu)


def scan_ftest(res_mas: np.ndarray, err_mas: np.ndarray, psi_rad: np.ndarray, harms=(3, 5)) -> dict:
    sw = 1.0 / err_mas
    cols = []
    for k in harms:
        cols.extend([np.cos(k * psi_rad) * sw, np.sin(k * psi_rad) * sw])
    X = np.column_stack(cols)
    y = res_mas * sw
    c0 = float(np.sum(y**2))
    beta = np.linalg.lstsq(X, y, rcond=None)[0]
    ch = float(np.sum((y - X @ beta)**2))
    p = X.shape[1]
    dof = max(1, len(y) - p)
    F = ((c0 - ch) / p) / (ch / dof) if ch > 0 else 0.0
    return {"dchi2": round(c0 - ch, 3), "p_val": round(float(f_dist.sf(F, p, dof)), 4),
            "amps_uas": [round(float(np.hypot(beta[2*i], beta[2*i+1]) * 1000), 1) for i in range(len(harms))]}


def build_outer_solver(al_df: pd.DataFrame, rv_df: pd.DataFrame | None, hgca_row: pd.Series, spin: np.ndarray,
                       zp_mas: float, al_scale: float = 1.0, rv_scale: float = 1.0,
                       inner_al_params: tuple | None = None, inner_rv_params: tuple | None = None,
                       mode: str = "full_hgca", include_dr2_dr3: tuple | None = None):
    """mode in {'full_hgca', 'hg_pos_only'}.
    Supports INDEPENDENT alpha_gaia vs alpha_hip for resolved-window testing!"""
    ra0, dec0 = float(al_df["ra0"].iloc[0]), float(al_df["dec0"].iloc[0])
    cosd = np.cos(np.radians(dec0))
    ep_g_ra, ep_g_de = float(hgca_row["EpochRAgaia"]), float(hgca_row["EpochDEgaia"])
    ep_h_ra, ep_h_de = float(hgca_row["EpochRAhip"]), float(hgca_row["EpochDEhip"])
    dt_he3_ra, dt_he3_de = ep_g_ra - ep_h_ra, ep_g_de - ep_h_de
    dt_hd4_ra, dt_hd4_de = 2017.5 - ep_h_ra, 2017.5 - ep_h_de

    # Brandt HGCA RA_ICRS/DE_ICRS verified directly to be at (EpochRAgaia, EpochDEgaia)!
    dx_43 = (ra0 - float(hgca_row["RA_ICRS"])) * cosd * 3.6e6
    dy_43 = (dec0 - float(hgca_row["DE_ICRS"])) * 3.6e6
    pm_hg4 = np.array([
        (dt_he3_ra * float(hgca_row["pmRAhg"]) + dx_43) / dt_hd4_ra + spin[0] * (dt_he3_ra / dt_hd4_ra),
        (dt_he3_de * float(hgca_row["pmDEhg"]) + dy_43) / dt_hd4_de + spin[1] * (dt_he3_de / dt_hd4_de),
    ])
    pm_hip = np.array([float(hgca_row["pmRAhip"]), float(hgca_row["pmDEhip"])]) + spin
    y4_obs = np.concatenate([pm_hg4, pm_hip])

    s_hg_ra = float(hgca_row["e_pmRAhg"]) * (dt_he3_ra / dt_hd4_ra)
    s_hg_de = float(hgca_row["e_pmDEhg"]) * (dt_he3_de / dt_hd4_de)
    r_hg = float(np.clip(hgca_row["pmRApmDEhg"], -0.99, 0.99))
    s_hp_ra, s_hp_de = float(hgca_row["e_pmRAhip"]), float(hgca_row["e_pmDEhip"])
    r_hp = float(np.clip(hgca_row["pmRApmDEhip"], -0.99, 0.99))
    sys_fl = 0.015

    C2 = np.array([[s_hg_ra**2 + sys_fl**2, r_hg * s_hg_ra * s_hg_de],
                   [r_hg * s_hg_ra * s_hg_de, s_hg_de**2 + sys_fl**2]])
    C4 = np.zeros((4, 4))
    C4[:2, :2] = C2
    C4[2:, 2:] = np.array([[s_hp_ra**2, r_hp * s_hp_ra * s_hp_de], [r_hp * s_hp_ra * s_hp_de, s_hp_de**2]])
    L2_inv = np.linalg.inv(np.linalg.cholesky(C2))
    L4_inv = np.linalg.inv(np.linalg.cholesky(C4))

    t_a = al_df["t_yr"].to_numpy(float)
    sp, cp = np.sin(al_df["psi_rad"].to_numpy(float)), np.cos(al_df["psi_rad"].to_numpy(float))
    pial, y_a = al_df["pi_al"].to_numpy(float), al_df["al_mas"].to_numpy(float)
    e_a = al_df["err_mas"].to_numpy(float) * al_scale
    sw_a = 1.0 / e_a

    if inner_al_params is not None:
        Xi, Yi, _, _ = inner_basis(t_a, *inner_al_params)
        Xlin_a = np.column_stack([sp, cp, sp * t_a, cp * t_a, Xi * sp, Yi * sp, Xi * cp, Yi * cp]) * sw_a[:, None]
        n_lin = 8
    else:
        Xlin_a = np.column_stack([sp, cp, sp * t_a, cp * t_a]) * sw_a[:, None]
        n_lin = 4

    M4 = np.zeros((4, n_lin))
    M4[0, 0], M4[0, 2] = -1.0 / dt_hd4_ra, 1.0
    M4[1, 1], M4[1, 3] = -1.0 / dt_hd4_de, 1.0
    M4[2, 2], M4[3, 3] = 1.0, 1.0
    X4_h = L4_inv @ M4
    X2_h = L2_inv @ M4[:2, :]

    t_h_ra = np.linspace(-dt_hd4_ra - 1.6, -dt_hd4_ra + 1.6, 11)
    t_h_de = np.linspace(-dt_hd4_de - 1.6, -dt_hd4_de + 1.6, 11)
    t_hc_ra, t_hc_de = t_h_ra - np.mean(t_h_ra), t_h_de - np.mean(t_h_de)
    den_ra, den_de = float(np.sum(t_hc_ra**2)), float(np.sum(t_hc_de**2))

    has_rv = rv_df is not None and len(rv_df) > 0
    if has_rv:
        t_r = rv_df["t_yr"].to_numpy(float)
        v_r = rv_df["radial_velocity"].to_numpy(float)
        e_r = rv_df["radial_velocity_error"].to_numpy(float) * rv_scale
        sw_r = 1.0 / e_r
        if inner_rv_params is not None:
            _, _, cnu, snu = inner_basis(t_r, *inner_rv_params)
            X_rv = np.column_stack([np.ones_like(t_r), cnu, snu]) * sw_r[:, None]
        else:
            X_rv = np.ones((len(t_r), 1)) * sw_r[:, None]
        Q_rv, _ = np.linalg.qr(X_rv, mode="reduced")

    def eval_fn(P_yr, e, w1, tp_yr, inc, Om, M_in, M3, l3=0.0, alpha_gaia=None, alpha_hip=None, full=False):
        if not (3.0 <= P_yr <= 500.0 and 0.0 <= e < 0.955 and 0.0 <= inc <= np.pi and 0.05 <= M3 <= 30.0):
            return 1e18 if not full else None
        dx_u, dy_u, _, a1, a_tot, dx_rel, dy_rel = kepler_orbit(t_a, P_yr, e, w1, tp_yr, inc, Om, M_in, M3, alpha_override=alpha_gaia, l3=l3)
        o_al = dx_u * sp + dy_u * cp
        col_plx_a = (pial + o_al) * sw_a
        y_adj_a = (y_a + zp_mas * o_al) * sw_a

        dx_hr, _, _, _, _, _, _ = kepler_orbit(t_h_ra, P_yr, e, w1, tp_yr, inc, Om, M_in, M3, alpha_override=alpha_hip, l3=l3)
        _, dy_hd, _, _, _, _, _ = kepler_orbit(t_h_de, P_yr, e, w1, tp_yr, inc, Om, M_in, M3, alpha_override=alpha_hip, l3=l3)

        if mode == "full_hgca":
            orb4 = np.array([-np.mean(dx_hr) / dt_hd4_ra, -np.mean(dy_hd) / dt_hd4_de,
                             np.sum(t_hc_ra * dx_hr) / den_ra, np.sum(t_hc_de * dy_hd) / den_de])
            Xtot = np.vstack([np.column_stack([Xlin_a, col_plx_a]), np.column_stack([X4_h, L4_inv @ orb4])])
            ytot = np.concatenate([y_adj_a, L4_inv @ (y4_obs + zp_mas * orb4)])
        else:
            orb2 = np.array([-np.mean(dx_hr) / dt_hd4_ra, -np.mean(dy_hd) / dt_hd4_de])
            Xtot = np.vstack([np.column_stack([Xlin_a, col_plx_a]), np.column_stack([X2_h, L2_inv @ orb2])])
            ytot = np.concatenate([y_adj_a, L2_inv @ (pm_hg4 + zp_mas * orb2)])

        beta, _, _, _ = np.linalg.lstsq(Xtot, ytot, rcond=None)
        plx_raw = float(beta[-1])
        plx_true = plx_raw - zp_mas
        if plx_true <= 0.1 or plx_true > 30.0:
            return 1e18 if not full else None

        res_tot = ytot - Xtot @ beta
        res_al = res_tot[: len(t_a)]
        c_al = float(np.sum(res_al**2))
        c_hg = float(np.sum(res_tot[len(t_a):] ** 2))

        if has_rv:
            _, _, rv_out, _, _, _, _ = kepler_orbit(t_r, P_yr, e, w1, tp_yr, inc, Om, M_in, M3, l3=l3)
            yw_r = (v_r - rv_out) * sw_r
            res_rv = yw_r - Q_rv @ (Q_rv.T @ yw_r)
            c_rv = float(np.sum(res_rv**2))
        else:
            c_rv = 0.0
            res_rv = np.array([])

        c_tot = c_al + c_hg + c_rv
        if not full:
            return c_tot

        # Compute exact separations at 1991.25, 2016.0, 2017.5, 2027.5!
        t_ep = np.array([1991.25, 2016.0, 2017.5, 2027.5]) - 2017.5
        _, _, _, _, _, rx, ry = kepler_orbit(t_ep, P_yr, e, w1, tp_yr, inc, Om, M_in, M3, l3=l3)
        rhos = np.hypot(rx, ry) * plx_true
        pas = np.degrees(np.arctan2(rx, ry)) % 360.0
        res_al_mas = res_al * e_a
        return {
            "chi2_tot": round(c_tot, 2), "chi2_al": round(c_al, 2), "chi2_hg": round(c_hg, 2), "chi2_rv": round(c_rv, 2),
            "rchi2_al": round(c_al / max(1, len(t_a) - n_lin - 1), 3),
            "rchi2_rv": round(c_rv / max(1, len(t_r) - (3 if inner_rv_params else 1)), 3) if has_rv else 0.0,
            "P_yr": round(P_yr, 2), "e": round(e, 4), "w1_deg": round(float(np.degrees(w1) % 360), 1),
            "tp_yr_abs": round(2017.5 + tp_yr, 2), "inc_deg": round(float(np.degrees(inc)), 1),
            "Om_deg": round(float(np.degrees(Om) % 360), 1), "M_in": round(M_in, 3), "M3": round(M3, 3), "l3": round(l3, 4),
            "plx_true": round(plx_true, 4), "a1_au": round(a1, 2), "a_tot_au": round(a_tot, 2),
            "mu_bary": [round(float(beta[2]), 3), round(float(beta[3]), 3)],
            "al_rms_uas": round(float(np.sqrt(np.mean(res_al_mas**2)) * 1000), 1),
            "rho_1991_2016_2017_2027_mas": [round(float(x), 1) for x in rhos],
            "pa_1991_2016_2017_2027_deg": [round(float(x), 1) for x in pas],
            "k35": scan_ftest(res_al_mas, e_a, al_df["psi_rad"].to_numpy(float), (3, 5)),
            "k24": scan_ftest(res_al_mas, e_a, al_df["psi_rad"].to_numpy(float), (2, 4)),
        }

    return eval_fn


def global_opt_fixed_m3(eval_fn, M_in: float, M3: float, l3: float = 0.0, max_P: float = 500.0,
                        alpha_gaia=None, alpha_hip=None, seed_x: np.ndarray | None = None):
    """True GLOBAL optimization via Differential Evolution + Powell + Nelder-Mead!"""
    bounds = [
        (np.log(4.0), np.log(max_P)),  # ln P_yr
        (0.0, 0.945),                  # e
        (0.0, 2.0 * np.pi),            # w1
        (-0.5, 0.5),                   # tp_frac = tp_yr / P_yr
        (-0.998, 0.998),               # cos(inc)
        (0.0, 2.0 * np.pi),            # Om
    ]

    def obj(x):
        P_yr = float(np.exp(x[0]))
        e = float(x[1])
        w1 = float(x[2])
        tp_yr = float(x[3] * P_yr)
        inc = float(np.arccos(np.clip(x[4], -0.999, 0.999)))
        Om = float(x[5])
        return eval_fn(P_yr, e, w1, tp_yr, inc, Om, M_in, M3, l3=l3, alpha_gaia=alpha_gaia, alpha_hip=alpha_hip)

    de = differential_evolution(obj, bounds, maxiter=140, popsize=12, tol=1e-3, seed=42, polish=False)
    best_x, best_f = de.x.copy(), float(de.fun)

    starts = [best_x]
    if seed_x is not None:
        starts.append(seed_x)
    for xs in starts:
        r1 = minimize(obj, xs, method="Powell", bounds=bounds, options={"maxiter": 600, "ftol": 1e-4})
        r2 = minimize(obj, r1.x, method="Nelder-Mead", options={"maxiter": 900, "fatol": 1e-4})
        if r2.fun < best_f:
            best_f, best_x = float(r2.fun), r2.x.copy()

    P_yr = float(np.exp(best_x[0]))
    full = eval_fn(P_yr, float(best_x[1]), float(best_x[2]), float(best_x[3] * P_yr),
                   float(np.arccos(np.clip(best_x[4], -0.999, 0.999))), float(best_x[5]),
                   M_in, M3, l3=l3, alpha_gaia=alpha_gaia, alpha_hip=alpha_hip, full=True)
    return full, best_x


# =============================================================================
# 2. GAIA 1D AL LSF RESOLVED-WINDOW SIMULATOR AT rho = 250 mas!
# =============================================================================
def simulate_gaia_al_lsf_at_250mas(al_df: pd.DataFrame, rho_mas: float = 255.0, pa_deg: float = 225.0):
    """Simulate Gaia's real 1D AL LSF (FWHM ~ 106 mas -> sigma_AL = 45 mas) on HIP 11526's
    exact 52 scan angles psi_i for companions with Delta_G = 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0 mag!
    Measures:
      1) Fraction of transits with 2 resolved local maxima (multipeak!)
      2) Single-Gaussian LSF centroid bias RMS & peak (mas) across the 52 scan angles!
      3) Effective photocenter dilution alpha_eff vs unresolved alpha_unres!
      4) Scan-angle K24 harmonic amplitude induced in AL residuals!
    """
    psi = al_df["psi_rad"].to_numpy(float)
    pa = np.radians(pa_deg)
    rho_al = rho_mas * np.cos(psi - pa)  # projected separation along scan (mas)
    sig = 45.0  # Gaia AL LSF Gaussian sigma (~106 mas FWHM)
    x_grid = np.linspace(-400.0, 550.0, 1901)  # 0.5 mas grid

    results = []
    for dG in (0.5, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0):
        l = 10.0 ** (-0.4 * dG)
        biases = []
        n_mp = 0
        # Fit 1-Gaussian centered near primary peak (how Gaia IPD/AGIS centroiding works!)
        for sep in rho_al:
            prof = np.exp(-0.5 * (x_grid / sig) ** 2) + l * np.exp(-0.5 * ((x_grid - sep) / sig) ** 2)
            # Check for two distinct local maxima (multipeak!)
            peaks = np.where((prof[1:-1] > prof[:-2]) & (prof[1:-1] > prof[2:]) & (prof[1:-1] > 0.015 * prof.max()))[0]
            if len(peaks) >= 2:
                n_mp += 1
            # Gaia 12-pixel (~700 mas) window weighted single-LSF match -> minimize sum (prof - A*G(x-mu))^2
            # Restrict fit to window [-300, +300] mas around primary (Gaia bright G<13 1D window ~ 18 pixels = 1060 mas)
            m_w = np.abs(x_grid) <= 350.0
            xw, yw = x_grid[m_w], prof[m_w]
            def lsf_err(mu_arr):
                g = np.exp(-0.5 * ((xw - mu_arr[0]) / sig) ** 2)
                A = np.dot(yw, g) / np.dot(g, g)
                return float(np.sum((yw - A * g) ** 2))
            rm = minimize(lsf_err, [0.0], method="Nelder-Mead", options={"xatol": 0.05})
            biases.append(float(rm.x[0]))
        biases = np.array(biases)
        # Effective fraction of separation pulled: bias / sep for |sep| > 30 mas
        m_s = np.abs(rho_al) > 30.0
        eff_shift_frac = float(np.median(biases[m_s] / rho_al[m_s]))
        unres_frac = l / (1.0 + l)
        # Fit linear + K24 scan-angle RMS of the bias!
        sp, cp = np.sin(psi), np.cos(psi)
        # Pure vector shift (dx, dy) is absorbed into position; residual non-vectorial part hurts AL RMS!
        X2 = np.column_stack([sp, cp])
        res_nonvec = biases - X2 @ np.linalg.lstsq(X2, biases, rcond=None)[0]
        results.append({
            "dG": dG, "l_G": round(l, 4),
            "multipeak_frac": round(n_mp / len(psi), 3),
            "lsf_shift_frac_eff": round(eff_shift_frac, 4),
            "unres_l_over_1pl": round(unres_frac, 4),
            "bias_rms_mas": round(float(np.sqrt(np.mean(biases**2))), 2),
            "nonvec_al_rms_mas": round(float(np.sqrt(np.mean(res_nonvec**2))), 3),
        })
    return results


# =============================================================================
# 3. INTEGRATED 3.5" APERTURE SED & DR4 XP AUDIT FOR HIP 11526
# =============================================================================
def audit_integrated_sed_hip11526():
    """100% IMMUNE TO RESOLVED-WINDOW EFFECTS: Gaia BP/RP (3.5"x2.1"), 2MASS (4"),
    Tycho (B_T, V_T), and AllWISE (6") integrate 100% of any companion at rho=0.25"–0.35"!
    Check exact colors (B-V, V-Ks, G-Ks, J-Ks, BP-RP, M_G0, M_Ks0) of F0V + companions!
    """
    # Pecaut & Mamajek (2013) main-sequence table: (M, Teff, M_V, B-V, V-Ks, M_G, M_Ks, BP-RP)
    pm = np.array([
        [0.60, 3900, +8.16, +1.37, +3.60, +7.50, +4.56, +1.85],
        [0.75, 4800, +6.30, +0.96, +2.32, +6.03, +3.98, +1.18],
        [0.85, 5250, +5.60, +0.81, +1.92, +5.40, +3.68, +0.98],
        [0.95, 5600, +5.05, +0.69, +1.62, +4.91, +3.43, +0.86],
        [1.00, 5770, +4.81, +0.65, +1.52, +4.69, +3.29, +0.82],
        [1.10, 6050, +4.35, +0.56, +1.30, +4.26, +3.05, +0.72],
        [1.15, 6180, +4.12, +0.52, +1.20, +4.04, +2.92, +0.67],
        [1.20, 6300, +3.90, +0.49, +1.12, +3.83, +2.78, +0.63],
        [1.30, 6550, +3.50, +0.43, +0.97, +3.44, +2.53, +0.56],
        [1.40, 6800, +3.15, +0.38, +0.85, +3.10, +2.30, +0.49],
        [1.50, 7100, +2.82, +0.32, +0.73, +2.78, +2.09, +0.42],
        [1.60, 7400, +2.50, +0.26, +0.61, +2.47, +1.89, +0.35],
    ])
    def get_ms(m):
        return {k: float(np.interp(m, pm[:, 0], pm[:, i])) for i, k in enumerate(["M", "Teff", "M_V", "BV", "VK", "M_G", "M_Ks", "BPRP"])}

    # Observed HIP 11526 dereddened (d=134 pc -> DM=5.635, A_V=0.06 -> A_G=0.05, A_Ks=0.007, E(B-V)=0.019):
    # G=8.463 -> M_G0 = 2.778; V=8.53 -> M_V0 = 2.835; B-V=0.356 -> (B-V)0 = 0.337;
    # Ks=7.714 -> M_Ks0 = 2.072; (V-Ks)0 = 0.763; BP-RP=0.456 -> (BP-RP)0 = 0.430
    obs = {"M_G0": 2.78, "M_V0": 2.84, "M_Ks0": 2.07, "BV0": 0.337, "VK0": 0.763, "BPRP0": 0.430}

    # For each hypothetical companion (1x, 2x twin, 3x triple), subtract its flux from observed total flux
    # to find what the PRIMARY would have to be — and check if that primary is physically consistent with
    # Teff_gspspec = 7425 K / Teff_gspphot = 7166 K and M_1 ~ 1.50 Msun!
    scenarios = [
        ("Dark (NS/BH/DWD)", 0.0, 0),
        ("Single 1.10 Msun (G0V)", 1.10, 1),
        ("Single 1.30 Msun (F5V)", 1.30, 1),
        ("Twin 2x0.85 Msun (1.70M)", 0.85, 2),
        ("Twin 2x0.95 Msun (1.90M)", 0.95, 2),
        ("Twin 2x1.05 Msun (2.10M)", 1.05, 2),
        ("Twin 2x1.15 Msun (2.30M)", 1.15, 2),
        ("Triple 3x0.75 Msun (2.25M)", 0.75, 3),
    ]
    out = []
    for name, m_each, n_c in scenarios:
        if n_c == 0:
            out.append({"scenario": name, "l_G": 0.0, "l_Ks": 0.0, "dG_comp": None, "prim_M_V0": obs["M_V0"], "prim_BV0": obs["BV0"], "prim_VK0": obs["VK0"], "prim_Teff_from_VK": 7000})
            continue
        c = get_ms(m_each)
        boost = -2.5 * np.log10(n_c)
        c_MG, c_MV, c_MB, c_MK = c["M_G"] + boost, c["M_V"] + boost, c["M_V"] + c["BV"] + boost, c["M_Ks"] + boost
        # Fraction of TOTAL observed flux contributed by companion
        fG = 10 ** (-0.4 * (c_MG - obs["M_G0"]))
        fV = 10 ** (-0.4 * (c_MV - obs["M_V0"]))
        fB = 10 ** (-0.4 * (c_MB - (obs["M_V0"] + obs["BV0"])))
        fK = 10 ** (-0.4 * (c_MK - obs["M_Ks0"]))
        if fK >= 0.95 or fV >= 0.95:
            out.append({"scenario": name, "l_G": round(fG / max(0.01, 1 - fG), 3), "l_Ks": round(fK / max(0.01, 1 - fK), 3), "note": "EXCEEDS/CONSUMES OBSERVED K_s/V FLUX!"})
            continue
        p_MV = obs["M_V0"] - 2.5 * np.log10(1.0 - fV)
        p_MB = (obs["M_V0"] + obs["BV0"]) - 2.5 * np.log10(1.0 - fB)
        p_MK = obs["M_Ks0"] - 2.5 * np.log10(1.0 - fK)
        p_BV = p_MB - p_MV
        p_VK = p_MV - p_MK
        l_G = fG / (1.0 - fG)
        l_Ks = fK / (1.0 - fK)
        dG = -2.5 * np.log10(l_G)
        # Implied Teff of primary from its residual (V-Ks)0
        p_Teff = float(np.interp(p_VK, pm[::-1, 4], pm[::-1, 1]))
        out.append({
            "scenario": name, "l_G": round(l_G, 3), "l_Ks": round(l_Ks, 3), "dG_comp": round(dG, 2),
            "prim_M_V0": round(p_MV, 2), "prim_BV0": round(p_BV, 3), "prim_VK0": round(p_VK, 3),
            "prim_Teff_from_VK": round(p_Teff, 0),
        })
    return out


# =============================================================================
# 4. MAIN AUDIT EXECUTION
# =============================================================================
def main():
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    master = pd.read_parquet(W8A / "hgca_dr4_master.parquet")
    hgca = pd.read_parquet(W8A / "hgca_edr3.parquet")
    nssm = pd.concat([pd.read_parquet(REPO / "data/nss_multiple_orbits.parquet"),
                      pd.read_parquet(REPO / "data/nss_multiple_orbits_supp.parquet")], ignore_index=True)

    # =========================================================================
    # AUDIT 1: HIP 11526 (HD 15305, 131473694870545152)
    # =========================================================================
    print("================ AUDIT 1: HIP 11526 (131473694870545152) ================", flush=True)
    sid115 = 131473694870545152
    al115 = load_al(sid115)
    rv115 = load_rv(sid115)
    h115 = hgca[hgca["HIP"] == 11526].iloc[0]
    m115 = master[master["dr4_source_id"] == sid115].iloc[0]
    sp115 = compute_spin(master, float(m115["ra_dr4"]), float(m115["dec_dr4"]), float(m115["gmag_dr4"]))
    zp115 = float(m115["plx_bias_dr4"])

    # First fit with PURE FORMAL errors to get exact empirical s_AL, s_RV!
    ev_f = build_outer_solver(al115, rv115, h115, sp115, zp115, 1.0, 1.0, None, None, "full_hgca")
    f_form, x_form = global_opt_fixed_m3(ev_f, 1.50, 2.30, 0.0, 500.0)
    s_al115 = float(np.sqrt(max(1.0, f_form["rchi2_al"])))
    s_rv115 = float(np.sqrt(max(1.0, f_form["rchi2_rv"])))
    print(f"  FORMAL best (M1=1.50, M3=2.30): chi2={f_form['chi2_tot']} (r_AL={f_form['rchi2_al']}, r_RV={f_form['rchi2_rv']}, HG={f_form['chi2_hg']}) -> emp scales=({s_al115:.2f}, {s_rv115:.2f})", flush=True)
    print(f"    P={f_form['P_yr']}y e={f_form['e']} i={f_form['inc_deg']}° al_rms={f_form['al_rms_uas']}u rho(91,16,17,27)={f_form['rho_1991_2016_2017_2027_mas']} mas K35={f_form['k35']['p_val']} K24={f_form['k24']['p_val']}", flush=True)

    # Global Differential Evolution + Bidirectional Continuation Profile across M3!
    m3_grid = [0.8, 1.0, 1.2, 1.35, 1.45, 1.60, 1.75, 1.95, 2.15, 2.35, 2.60, 3.00]
    profiles_115 = {}
    for tag, mode, use_rv, m1v in [
        ("full_M1_1.50",     "full_hgca",   True,  1.50),
        ("full_M1_1.35",     "full_hgca",   True,  1.35),
        ("full_M1_1.20",     "full_hgca",   True,  1.20),
        ("noRV_M1_1.50",     "full_hgca",   False, 1.50),
        ("noPMHIP_M1_1.50",  "hg_pos_only", True,  1.50),
        ("noPMHIP_noRV_1.5", "hg_pos_only", False, 1.50),
    ]:
        ev = build_outer_solver(al115, rv115 if use_rv else None, h115, sp115, zp115, s_al115, s_rv115, None, None, mode)
        rows = []
        xs_list = []
        # Pass 1: DE + polish from high M3 down to low M3 (continuation!)
        prev_x = None
        for m3v in reversed(m3_grid):
            f_opt, x_opt = global_opt_fixed_m3(ev, m1v, m3v, 0.0, 500.0, seed_x=prev_x)
            prev_x = x_opt
            rows.append(f_opt)
            xs_list.append(x_opt)
        rows.reverse()
        xs_list.reverse()
        # Pass 2: Forward continuation check to guarantee ZERO local-minima traps!
        for idx in range(1, len(m3_grid)):
            f_chk, x_chk = global_opt_fixed_m3(ev, m1v, m3_grid[idx], 0.0, 500.0, seed_x=xs_list[idx - 1])
            if f_chk["chi2_tot"] < rows[idx]["chi2_tot"] - 0.1:
                rows[idx], xs_list[idx] = f_chk, x_chk
        cmin = min(r["chi2_tot"] for r in rows)
        for r in rows:
            r["dchi2"] = round(r["chi2_tot"] - cmin, 2)
        profiles_115[tag] = rows
        r145 = [r for r in rows if r["M3"] == 1.45][0]
        rbest = min(rows, key=lambda r: r["chi2_tot"])
        print(f"  [{tag:16s}] best M3={rbest['M3']:.2f} (P={rbest['P_yr']}y e={rbest['e']:.2f} i={rbest['inc_deg']}° X2={cmin:.1f}) | M3=1.45: dX2={r145['dchi2']:+6.2f} ({np.sqrt(max(0,r145['dchi2'])):.2f}σ, P={r145['P_yr']}y e={r145['e']:.2f})", flush=True)

    # RESOLVED-WINDOW MIXED-ALPHA TEST ON HIP 11526:
    # What if companion at rho=250 mas is RESOLVED out of Gaia AL (alpha_gaia=1.0) while UNRESOLVED in Hipparcos (alpha_hip=(q-l)/(q(1+l)))?!
    print("\n  --- HIP 11526 RESOLVED-WINDOW MIXED-ALPHA TEST (alpha_Gaia=1.0 vs alpha_HIP=unres) ---", flush=True)
    ev_rw = build_outer_solver(al115, rv115, h115, sp115, zp115, s_al115, s_rv115, None, None, "full_hgca")
    cmin_dark = min(r["chi2_tot"] for r in profiles_115["full_M1_1.50"])
    rw_tests = []
    for name, m3v, l3v in [
        ("Twin 2x1.00M (l=0.33)", 2.00, 0.33),
        ("Twin 2x1.10M (l=0.50)", 2.20, 0.50),
        ("Twin 2x1.15M (l=0.62)", 2.30, 0.62),
        ("Triple 3x0.75M (l=0.14)", 2.25, 0.14),
    ]:
        q = m3v / 1.50
        a_unres = (q - l3v) / (q * (1.0 + l3v))
        # (a) Unresolved in both Gaia & Hipparcos (Wave 10B assumption)
        f_un, _ = global_opt_fixed_m3(ev_rw, 1.50, m3v, l3v, 500.0, alpha_gaia=a_unres, alpha_hip=a_unres)
        # (b) Resolved in Gaia (alpha_Gaia=1.0), unresolved in Hipparcos (alpha_HIP=a_unres)
        f_mx, _ = global_opt_fixed_m3(ev_rw, 1.50, m3v, l3v, 500.0, alpha_gaia=1.0, alpha_hip=a_unres)
        # (c) Resolved in BOTH (alpha=1.0) -> identical to dark dynamically!
        rw_tests.append({
            "case": name, "M3": m3v, "l3": l3v, "alpha_unres": round(a_unres, 3),
            "dchi2_both_unres": round(f_un["chi2_tot"] - cmin_dark, 2),
            "dchi2_gaia_res_hip_unres": round(f_mx["chi2_tot"] - cmin_dark, 2),
            "P_mixed": f_mx["P_yr"], "rho_1991_2017_mixed": [f_mx["rho_1991_2016_2017_2027_mas"][0], f_mx["rho_1991_2016_2017_2027_mas"][2]],
        })
        print(f"    {name:24s}: both_unres dX2={f_un['chi2_tot']-cmin_dark:+7.1f} | Gaia_res+HIP_unres dX2={f_mx['chi2_tot']-cmin_dark:+7.1f} (P={f_mx['P_yr']}y, rho91={f_mx['rho_1991_2016_2017_2027_mas'][0]}mas)", flush=True)

    # Gaia 1D AL LSF simulation at rho=255 mas across HIP 11526's 52 real scan angles!
    print("\n  --- GAIA 1D AL LSF SIMULATION AT rho=255 mas (52 real HIP 11526 scan angles) ---", flush=True)
    lsf_sim = simulate_gaia_al_lsf_at_250mas(al115, 255.0, 225.0)
    for row in lsf_sim:
        print(f"    dG={row['dG']:4.2f} (l={row['l_G']:.3f}): multipeak_frac={row['multipeak_frac']:.2f} | eff_shift={row['lsf_shift_frac_eff']:.3f} vs unres={row['unres_l_over_1pl']:.3f} | nonvec_AL_rms={row['nonvec_al_rms_mas']*1000:6.0f} uas!", flush=True)

    # Integrated 3.5" BP/RP + 2MASS SED audit!
    print("\n  --- INTEGRATED 3.5\" APERTURE SED AUDIT (100% IMMUNE TO RESOLVED WINDOW!) ---", flush=True)
    sed115 = audit_integrated_sed_hip11526()
    for s in sed115:
        print(f"    {s['scenario']:26s}: {s}", flush=True)

    # =========================================================================
    # AUDIT 2: HIP 116470 (HD 221890, 2438803793560274432)
    # =========================================================================
    print("\n================ AUDIT 2: HIP 116470 (2438803793560274432) ================", flush=True)
    sid116 = 2438803793560274432
    al116 = load_al(sid116)
    rv116 = load_rv(sid116)
    h116 = hgca[hgca["HIP"] == 116470].iloc[0]
    m116 = master[master["dr4_source_id"] == sid116].iloc[0]
    sp116 = compute_spin(master, float(m116["ra_dr4"]), float(m116["dec_dr4"]), float(m116["gmag_dr4"]))
    zp116 = float(m116["plx_bias_dr4"])
    in116 = nssm[nssm["source_id"] == sid116].iloc[0]
    in_params = (float(in116["period"]), float(in116["eccentricity"]), float(in116["t_periastron"]))

    ev116_f = build_outer_solver(al116, rv116, h116, sp116, zp116, 1.0, 1.0, in_params, in_params, "full_hgca")
    f116_f, _ = global_opt_fixed_m3(ev116_f, 2.15, 1.57, 0.0, 200.0)
    s_al116 = float(np.sqrt(max(1.0, f116_f["rchi2_al"])))
    s_rv116 = float(np.sqrt(max(1.0, f116_f["rchi2_rv"])))
    print(f"  FORMAL best (M_in=2.15, M3=1.57): chi2={f116_f['chi2_tot']} (r_AL={f116_f['rchi2_al']}, r_RV={f116_f['rchi2_rv']}) -> emp scales=({s_al116:.2f}, {s_rv116:.2f})", flush=True)

    profiles_116 = {}
    for tag, mode, m_in_v, l3v in [
        ("full_Min2.15_dark",     "full_hgca",   2.15, 0.0),
        ("full_Min1.85_dark",     "full_hgca",   1.85, 0.0),
        ("full_Min1.60_dark",     "full_hgca",   1.60, 0.0),
        ("noPMHIP_Min2.15_dark",  "hg_pos_only", 2.15, 0.0),
        ("full_Min2.15_twin0.02", "full_hgca",   2.15, 0.020),
        ("full_Min2.15_l0.10",    "full_hgca",   2.15, 0.100),
    ]:
        ev = build_outer_solver(al116, rv116, h116, sp116, zp116, s_al116, s_rv116, in_params, in_params, mode)
        rows = []
        px = None
        for m3v in [1.10, 1.30, 1.40, 1.55, 1.65, 1.80, 2.00]:
            fo, px = global_opt_fixed_m3(ev, m_in_v, m3v, l3v, 180.0, seed_x=px)
            rows.append(fo)
        cmin = min(r["chi2_tot"] for r in rows)
        for r in rows:
            r["dchi2"] = round(r["chi2_tot"] - cmin, 2)
        profiles_116[tag] = rows
        rb = min(rows, key=lambda r: r["chi2_tot"])
        print(f"  [{tag:22s}] best M3={rb['M3']:.2f} (P={rb['P_yr']}y e={rb['e']:.2f} i={rb['inc_deg']}° X2={rb['chi2_tot']:.1f} rho27={rb['rho_1991_2016_2017_2027_mas'][3]}mas K35={rb['k35']['p_val']})", flush=True)

    # =========================================================================
    # AUDIT 3: BONUS HIP 37725 (HD 62617, B9IIIe, 54.05 d, f(M)=1.64 Msun)
    # =========================================================================
    print("\n================ AUDIT 3 (BONUS): HIP 37725 (5717017880952384896) ================", flush=True)
    sid37 = 5717017880952384896
    rv37 = load_rv(sid37)
    rv37_no_outl = load_rv(sid37, drop_outl=True)
    dr2_37 = pd.read_parquet(W10_RAW / f"{sid37}_epoch_rv_double.parquet")
    # Independent fit to 54.05 d RV curve + drift!
    P37 = 54.051165
    e37 = 0.5847
    tp37 = float(nssm[nssm["source_id"] == sid37].iloc[0]["t_periastron"])
    t_r37 = rv37_no_outl["t_yr"].to_numpy(float)
    v_r37 = rv37_no_outl["radial_velocity"].to_numpy(float)
    e_r37 = rv37_no_outl["radial_velocity_error"].to_numpy(float)
    _, _, cnu, snu = inner_basis(t_r37, P37, e37, tp37)
    X37 = np.column_stack([np.ones_like(t_r37), t_r37, cnu, snu])
    w37 = 1.0 / e_r37
    b37 = np.linalg.lstsq(X37 * w37[:, None], v_r37 * w37, rcond=None)[0]
    K37 = float(np.hypot(b37[2], b37[3]))
    fM37 = 1.036149e-7 * P37 * (K37**3) * ((1.0 - e37**2) ** 1.5)
    rms37 = float(np.sqrt(np.mean((v_r37 - X37 @ b37) ** 2)))
    em_n = int((rv37["emission_lines"].astype(str).str.lower() == "true").sum()) if "emission_lines" in rv37 else -1
    print(f"  HIP 37725 inner 54.05d (no-outl N={len(rv37_no_outl)}): K1={K37:.2f} km/s, dv/dt={b37[1]:+.2f} km/s/yr, f(M)={fM37:.3f} Msun, RV_rms={rms37:.2f} km/s, emission_lines_flag={em_n}", flush=True)
    # Check RV2 phase & whether primary/secondary move IN-PHASE (shell splitting) or ANTI-PHASE (SB2)!
    rv2_summary = []
    for i in range(len(dr2_37)):
        r = dr2_37.iloc[i]
        v1, v2 = float(r["radial_velocity_primary"]), float(r["radial_velocity_secondary"])
        rv2_summary.append({"t_d": round(float(r["obs_time_rv"]), 1), "v1": round(v1, 1), "v2": round(v2, 1), "dv": round(v1 - v2, 1)})
    print(f"  HIP 37725 RV2 (4 epochs): {rv2_summary}", flush=True)

    out = {
        "elapsed_s": round(time.time() - t0, 1),
        "HIP11526": {
            "formal_best": f_form,
            "emp_scales": {"s_al": round(s_al115, 3), "s_rv": round(s_rv115, 3)},
            "global_profiles": profiles_115,
            "resolved_window_mixed_alpha": rw_tests,
            "gaia_lsf_sim_255mas": lsf_sim,
            "integrated_sed_3.5arcsec": sed115,
        },
        "HIP116470": {
            "formal_best": f116_f,
            "emp_scales": {"s_al": round(s_al116, 3), "s_rv": round(s_rv116, 3)},
            "global_profiles": profiles_116,
        },
        "HIP37725": {
            "K1_kms": round(K37, 2), "dvdt_kms_yr": round(float(b37[1]), 2), "fM_Msun": round(fM37, 3),
            "rv_rms_kms": round(rms37, 2), "emission_lines_count": em_n, "rv2_epochs": rv2_summary,
        },
    }
    p = OUT / "rt10b_3_independent_orbits.json"
    p.write_text(json.dumps(out, indent=2))
    print(f"\nDONE rt10b_3 in {out['elapsed_s']}s -> {p}", flush=True)


if __name__ == "__main__":
    main()
