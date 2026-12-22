#!/usr/bin/env python3
"""Wave 8A-Rescue Step 4:
Exact 26.7-Yr Joint Orbit Solver (Exact EpochRAhip/EpochDEhip, Exact Direct Spherical
Position-Difference HGCA-DR4, Exact 4x4 Brandt Covariance, Exact Global Frame Spin,
Exact plx_corr = plx_raw - tentative_parallax_bias, Exact J2017.5 t_p, Periodic phi_p)
for ALL 18 unscooped non-composite, non-SB2 omitted Class III giants:
  - 14 unscooped Cohort A low-mass giants (M1 <= 3.0, M2_min >= 1.5)
  - 1 positive control: HIP 83714 (V934 Her / 4U 1700+24, known symbiotic NS XRB!)
  - 3 non-composite, non-SB2 Cohort B high-mass giants (HIP 32669, 836, 39867)

For EVERY star computes:
  1. Multi-start global dark fit (l_G = 0, searching P in [0.4, 250] yr)
  2. Free-light fit (l_G in [0.0, 0.95]) -> dynamical photocenter dilution l_dyn & dchi2(dark vs free)
  3. Prior-free profile-likelihood scan over M2 (dark, l_G = 0) at M1_best AND M1_low -> 2sig & 3sig M2 floors!
  4. Prior-free profile-likelihood scan over l_G in [0.0, 0.05, 0.10, 0.20, 0.35, 0.50]
  5. K35 scan-angle F-test on AL residuals + Lomb-Scargle periodograms on RV & AL residuals (inner triple kill!)
  6. Clean EpochPhotometry audit (rejected_by_photometry==False + conjunction phase check u = nu + w1 ~ 270 deg!)
"""
from __future__ import annotations

import json
import os
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.timeseries import LombScargle
from scipy.optimize import minimize
from scipy.stats import f as f_dist

REPO = Path(__file__).resolve().parents[2]
W8A_CACHE = REPO / "code/wave8/track8A/cache"
OUT = REPO / "code/wave8/track8A_rescue"
CACHE = OUT / "cache"
RAW = CACHE / "raw_epochs"
TAP = CACHE / "esa_tap"

AU_YR_TO_KMS = 4.740470463533349
J2017_5_DAYS = 2739.375

FIT_HIPS = [
    # 14 unscooped Cohort A low-mass Class III giants
    58578, 24708, 40348, 83272, 66617, 56342, 39003,
    6690, 45388, 66758, 970, 64400, 2212, 8028,
    # Positive control (known wide symbiotic NS XRB 4U 1700+24!)
    83714,
    # 3 non-composite, non-SB2 Cohort B high-mass Class III giants
    32669, 836, 39867,
]


def solve_kepler(M: np.ndarray, e: float) -> np.ndarray:
    M = np.remainder(M + np.pi, 2.0 * np.pi) - np.pi
    E = M + e * np.sin(M) + 0.5 * e * e * np.sin(2.0 * M)
    for _ in range(12):
        f = E - e * np.sin(E) - M
        fp = 1.0 - e * np.cos(E)
        dE = f / fp
        E -= dE
        if np.max(np.abs(dE)) < 1e-12:
            break
    return E


def kepler_xy_rv(
    t_yr: np.ndarray, P: float, e: float, w1: float, tp: float, inc: float, Om: float,
    M1: float, M2: float, plx_zp: float, alpha: float = 1.0,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    Mtot = M1 + M2
    a_tot = (Mtot * P * P) ** (1.0 / 3.0)
    a1 = a_tot * (M2 / Mtot)
    a0 = alpha * a1 * plx_zp

    cw, sw = np.cos(w1), np.sin(w1)
    cO, sO = np.cos(Om), np.sin(Om)
    ci, si = np.cos(inc), np.sin(inc)

    A = a0 * (cw * cO - sw * sO * ci)
    B = a0 * (cw * sO + sw * cO * ci)
    F = a0 * (-sw * cO - cw * sO * ci)
    G = a0 * (-sw * sO + cw * cO * ci)

    n = 2.0 * np.pi / P
    s1me2 = np.sqrt(max(1.0 - e * e, 1e-12))
    E = solve_kepler(n * (t_yr - tp), e)
    X = np.cos(E) - e
    Y = s1me2 * np.sin(E)
    dx = B * X + G * Y
    dy = A * X + F * Y

    nu = 2.0 * np.arctan2(np.sqrt(1.0 + e) * np.sin(0.5 * E), np.sqrt(1.0 - e) * np.cos(0.5 * E))
    K1 = (2.0 * np.pi * a1 * si / (P * s1me2)) * AU_YR_TO_KMS
    rv = K1 * (np.cos(nu + w1) + e * cw)
    return dx, dy, rv, nu


def compute_global_spin_omega() -> dict[str, np.ndarray]:
    """Fit global DR4 - HGCA-EDR3 rigid frame spin in G-magnitude bins on quiet Hipparcos stars."""
    master = pd.read_parquet(W8A_CACHE / "hgca_dr4_master.parquet")
    bins = {"bright": (0.0, 7.5), "mid": (7.5, 9.5), "faint": (9.5, 14.0)}
    omegas = {}
    for bname, (g0, g1) in bins.items():
        q = (
            (master["chi2"] < 3.0)
            & (master["astrometry_origin"] == "all_source_astrometry")
            & (master["ruwe_dr4"] < 1.15)
            & (master["gmag_dr4"] >= g0)
            & (master["gmag_dr4"] < g1)
            & master["pmra_dr4"].notna()
            & master["pmRAhg"].notna()
        )
        qdf = master[q]
        ra_q = np.radians(qdf["ra_dr4"].to_numpy())
        de_q = np.radians(qdf["dec_dr4"].to_numpy())
        dpm_ra = qdf["pmra_dr4"].to_numpy() - qdf["pmRAhg"].to_numpy()
        dpm_de = qdf["pmdec_dr4"].to_numpy() - qdf["pmDEhg"].to_numpy()
        A_ra = np.column_stack([-np.sin(de_q) * np.cos(ra_q), -np.sin(de_q) * np.sin(ra_q), np.cos(de_q)])
        A_de = np.column_stack([np.sin(ra_q), -np.cos(ra_q), np.zeros_like(ra_q)])
        A = np.vstack([A_ra, A_de])
        y = np.concatenate([dpm_ra, dpm_de])
        w = np.ones_like(y)
        for _ in range(8):
            om = np.linalg.lstsq(A * w[:, None], y * w, rcond=None)[0]
            res = y - A @ om
            mad = 1.4826 * np.median(np.abs(res)) + 1e-6
            w = np.where(np.abs(res) <= 1.5 * mad, 1.0, 1.5 * mad / np.abs(res))
        omegas[bname] = om
    return omegas


def spin_at_radec(om: np.ndarray, ra_deg: float, dec_deg: float) -> np.ndarray:
    r, d = np.radians(ra_deg), np.radians(dec_deg)
    return np.array([
        -om[0] * np.sin(d) * np.cos(r) - om[1] * np.sin(d) * np.sin(r) + om[2] * np.cos(d),
        om[0] * np.sin(r) - om[1] * np.cos(r),
    ])


def audit_photometry(sid: int, best_fit: dict | None) -> dict:
    p = RAW / f"{sid}_phot.parquet"
    if not p.exists():
        return {"present": False}
    df = pd.read_parquet(p)
    if df.empty or "g_transit_mag" not in df.columns:
        return {"present": False}
    # Check rejection flag!
    rej_col = "rejected_by_photometry" if "rejected_by_photometry" in df.columns else None
    t_col = "g_transit_time" if "g_transit_time" in df.columns else ([c for c in df.columns if "time" in c.lower()][0])
    m = pd.to_numeric(df["g_transit_mag"], errors="coerce")
    t = pd.to_numeric(df[t_col], errors="coerce")
    ok = m.notna() & t.notna()
    if rej_col:
        not_rej = df[rej_col].astype(str).str.lower() != "true"
        n_rej = int((ok & (~not_rej)).sum())
        ok_clean = ok & not_rej
    else:
        n_rej = 0
        ok_clean = ok
    m_c = m[ok_clean].to_numpy(dtype=float)
    t_c = t[ok_clean].to_numpy(dtype=float)
    if len(m_c) < 3:
        return {"present": True, "n_clean": int(len(m_c)), "n_rej": n_rej}
    med = float(np.median(m_c))
    mad_mmag = float(1.4826 * np.median(np.abs(m_c - med)) * 1000.0)
    dm = (m_c - med) * 1000.0  # positive = fainter (dip)
    idx_max = int(np.argmax(dm))
    out = {
        "present": True,
        "n_tot": int(ok.sum()),
        "n_clean": int(len(m_c)),
        "n_rej": n_rej,
        "g_med": round(med, 4),
        "mad_mmag": round(mad_mmag, 2),
        "max_dip_mmag": round(float(dm[idx_max]), 1),
        "max_dip_t_days": round(float(t_c[idx_max]), 3),
        "max_bright_mmag": round(float(np.min(dm)), 1),
        "n_dip_gt25": int(np.sum(dm > 25.0)),
        "n_dip_gt50": int(np.sum(dm > 50.0)),
        "n_dip_gt5mad": int(np.sum(dm > max(20.0, 5.0 * mad_mmag))),
    }
    # Check conjunction phase u = nu + w1 of deepest clean dip!
    if best_fit is not None and out["max_dip_mmag"] > max(20.0, 4.0 * mad_mmag):
        t_yr_dip = (t_c[idx_max] - J2017_5_DAYS) / 365.25
        _, _, _, nu = kepler_xy_rv(
            np.array([t_yr_dip]), best_fit["P"], best_fit["e"],
            np.radians(best_fit["w1_deg"]), best_fit["tp_yr"] - 2017.5,
            np.radians(best_fit["inc_deg"]), np.radians(best_fit["Om_deg"]),
            best_fit["M1"], best_fit["M2"], best_fit["plx_zp"], 1.0,
        )
        u_deg = float((np.degrees(nu[0]) + best_fit["w1_deg"]) % 360.0)
        out["max_dip_u_deg"] = round(u_deg, 1)
        out["dist_to_sup_conj_deg"] = round(min(abs(u_deg - 270.0), 360.0 - abs(u_deg - 270.0)), 1)
    return out


def fit_single_star(task: dict) -> dict:
    t0 = time.time()
    hip = task["hip"]
    sid = task["sid"]
    name = task["name"]
    cohort = task["cohort"]
    M1 = float(task["m1_best"])
    M1_low = max(0.85, round(0.75 * M1, 2)) if M1 <= 3.0 else max(2.0, round(0.75 * M1, 2))
    hg = task["hgca"]
    asa = task["asa"]
    spin_vec = np.asarray(task["spin_vec"], dtype=float)
    seed_periods = task.get("seed_periods", [])

    tr = pd.read_parquet(RAW / f"{sid}_ast_transits.parquet")
    tr = tr[(~tr["multipeak"]) & (~tr["blended"])].sort_values("t_days").reset_index(drop=True)
    df_rv = pd.read_parquet(RAW / f"{sid}_rv_single.parquet")
    rv_g = df_rv[(df_rv["rv_validity_flag"].astype(str).str.lower() == "true") & pd.to_numeric(df_rv["radial_velocity"], errors="coerce").notna()].copy()
    rv_g["obs_time_rv"] = pd.to_numeric(rv_g["obs_time_rv"], errors="coerce")
    rv_g["radial_velocity"] = pd.to_numeric(rv_g["radial_velocity"], errors="coerce")
    rv_g["radial_velocity_error"] = pd.to_numeric(rv_g["radial_velocity_error"], errors="coerce")
    rv_g = rv_g.sort_values("obs_time_rv").reset_index(drop=True)

    ra0 = float(tr["ra0"].iloc[0])
    dec0 = float(tr["dec0"].iloc[0])
    cosd = np.cos(np.radians(dec0))

    # Exact HGCA epochs & direct spherical position difference
    ep_g_ra = float(hg["EpochRAgaia"])
    ep_g_de = float(hg["EpochDEgaia"])
    ep_h_ra = float(hg["EpochRAhip"])
    ep_h_de = float(hg["EpochDEhip"])
    dt_he3_ra = ep_g_ra - ep_h_ra
    dt_he3_de = ep_g_de - ep_h_de
    dt_hd4_ra = 2017.5 - ep_h_ra
    dt_hd4_de = 2017.5 - ep_h_de

    dx_43_mas = (ra0 - float(hg["RA_ICRS"])) * cosd * 3.6e6
    dy_43_mas = (dec0 - float(hg["DE_ICRS"])) * 3.6e6

    pm_hg4_hgca = np.array([
        (dt_he3_ra * float(hg["pmRAhg"]) + dx_43_mas) / dt_hd4_ra,
        (dt_he3_de * float(hg["pmDEhg"]) + dy_43_mas) / dt_hd4_de,
    ])
    pm_hg4_u = pm_hg4_hgca + spin_vec * (dt_he3_ra / dt_hd4_ra)
    pm_hip_u = np.array([float(hg["pmRAhip"]), float(hg["pmDEhip"])]) + spin_vec
    y4_u = np.concatenate([pm_hg4_u, pm_hip_u])

    # Exact 4x4 Brandt Covariance
    s_hg_ra = float(hg["e_pmRAhg"]) * (dt_he3_ra / dt_hd4_ra)
    s_hg_de = float(hg["e_pmDEhg"]) * (dt_he3_de / dt_hd4_de)
    r_hg = float(hg["pmRApmDEhg"]) if np.isfinite(hg["pmRApmDEhg"]) else 0.0
    s_hp_ra = float(hg["e_pmRAhip"])
    s_hp_de = float(hg["e_pmDEhip"])
    r_hp = float(hg["pmRApmDEhip"]) if np.isfinite(hg["pmRApmDEhip"]) else 0.0
    r_cr_ra = float(hg["pmRAhipcross"]) if np.isfinite(hg["pmRAhipcross"]) else 0.0
    r_cr_de = float(hg["pmDEhipcross"]) if np.isfinite(hg["pmDEhipcross"]) else 0.0
    sys_fl = 0.015

    C4 = np.array([
        [s_hg_ra**2 + sys_fl**2, r_hg * s_hg_ra * s_hg_de, r_cr_ra * s_hg_ra * s_hp_ra, 0.0],
        [r_hg * s_hg_ra * s_hg_de, s_hg_de**2 + sys_fl**2, 0.0, r_cr_de * s_hg_de * s_hp_de],
        [r_cr_ra * s_hg_ra * s_hp_ra, 0.0, s_hp_ra**2, r_hp * s_hp_ra * s_hp_de],
        [0.0, r_cr_de * s_hg_de * s_hp_de, r_hp * s_hp_ra * s_hp_de, s_hp_de**2],
    ], dtype=float)
    try:
        L4_inv = np.linalg.inv(np.linalg.cholesky(C4))
    except np.linalg.LinAlgError:
        C4[:2, 2:] = 0.0
        C4[2:, :2] = 0.0
        L4_inv = np.linalg.inv(np.linalg.cholesky(C4))

    t_a = tr["t_yr_rel"].to_numpy(dtype=float)
    sp = np.sin(tr["psi_rad"].to_numpy(dtype=float))
    cp = np.cos(tr["psi_rad"].to_numpy(dtype=float))
    pial = tr["pi_al"].to_numpy(dtype=float)
    y_a = tr["al_mas"].to_numpy(dtype=float)
    e_a = np.maximum(tr["err_formal_mas"].to_numpy(dtype=float), 0.040)

    t_r = (rv_g["obs_time_rv"].to_numpy(dtype=float) - J2017_5_DAYS) / 365.25
    v_r = rv_g["radial_velocity"].to_numpy(dtype=float)
    e_r_raw = rv_g["radial_velocity_error"].to_numpy(dtype=float)
    e_r = np.hypot(e_r_raw, 0.30)

    zp_bias = float(asa["tentative_parallax_bias"]) if pd.notna(asa.get("tentative_parallax_bias")) else 0.0
    plx_init = float(asa["parallax"]) if pd.notna(asa.get("parallax")) else float(task["plx_corr"]) + zp_bias
    plx_lo = max(0.08, 0.35 * (plx_init - zp_bias))
    plx_hi = max(15.0, 2.5 * (plx_init - zp_bias))

    t_h_grid = np.linspace(-dt_hd4_ra - 1.6, -dt_hd4_ra + 1.6, 7)
    t_hc = t_h_grid - np.mean(t_h_grid)
    denom_h = float(np.sum(t_hc ** 2))

    sw_a = 1.0 / e_a
    X4_a = np.column_stack([sp, cp, sp * t_a, cp * t_a]) * sw_a[:, None]
    M4_h = np.array([
        [-1.0 / dt_hd4_ra, 0.0, 1.0, 0.0],
        [0.0, -1.0 / dt_hd4_de, 0.0, 1.0],
        [0.0, 0.0, 1.0, 0.0],
        [0.0, 0.0, 0.0, 1.0],
    ], dtype=float)
    X4_h = L4_inv @ M4_h
    X4_tot = np.vstack([X4_a, X4_h])
    X4_pinv = np.linalg.pinv(X4_tot)
    wr = 1.0 / (e_r ** 2)
    wrs = float(np.sum(wr))

    def eval_chi2(P, e, w1, tp, inc, Om, m1_use, M2, plx_raw, l_val=0.0, full=False):
        plx_zp = plx_raw - zp_bias
        if not (0.35 <= P <= 250.0 and 0.0 <= e < 0.96 and 0.0 <= inc <= np.pi and 0.08 <= M2 <= 50.0 and plx_lo <= plx_zp <= plx_hi and 0.0 <= l_val <= 0.95):
            return 1e18 if not full else None
        q = M2 / m1_use
        alpha = (q - l_val) / (q * (1.0 + l_val))
        dx_a, dy_a, _, _ = kepler_xy_rv(t_a, P, e, w1, tp, inc, Om, m1_use, M2, plx_zp, alpha=alpha)
        al_orb = dx_a * sp + dy_a * cp
        dx_h, dy_h, _, _ = kepler_xy_rv(t_h_grid, P, e, w1, tp, inc, Om, m1_use, M2, plx_zp, alpha=alpha)
        x_hip = float(np.mean(dx_h))
        y_hip = float(np.mean(dy_h))
        vx_hip = float(np.sum(t_hc * dx_h) / denom_h)
        vy_hip = float(np.sum(t_hc * dy_h) / denom_h)
        _, _, rv_orb, _ = kepler_xy_rv(t_r, P, e, w1, tp, inc, Om, m1_use, M2, plx_zp, alpha=alpha)

        rhs_a = (y_a - plx_raw * pial - al_orb) * sw_a
        orb4 = np.array([-x_hip / dt_hd4_ra, -y_hip / dt_hd4_de, vx_hip, vy_hip])
        rhs_h = L4_inv @ (y4_u - orb4)
        rhs_tot = np.concatenate([rhs_a, rhs_h])
        beta = X4_pinv @ rhs_tot
        res_tot = rhs_tot - X4_tot @ beta
        c_al = float(np.sum(res_tot[:len(t_a)] ** 2))
        c_h4 = float(np.sum(res_tot[len(t_a):] ** 2))

        dr = v_r - rv_orb
        gamma = float(np.sum(wr * dr) / wrs)
        res_rv = dr - gamma
        c_rv = float(np.sum(wr * (res_rv ** 2)))
        c_tot = c_al + c_h4 + c_rv
        if not full:
            return c_tot
        n_par = 13 if l_val > 0 else 12
        dof = max(1, int(len(t_a) + 4 + len(t_r) - n_par))
        Mtot = m1_use + M2
        a_tot = (Mtot * P * P) ** (1.0 / 3.0)
        a1 = a_tot * (M2 / Mtot)
        a0 = alpha * a1 * plx_zp
        K1 = (2.0 * np.pi * a1 * np.sin(inc) / (P * np.sqrt(max(1.0 - e * e, 1e-12)))) * AU_YR_TO_KMS
        return {
            "chi2_tot": round(c_tot, 2), "chi2_al": round(c_al, 2), "chi2_h4": round(c_h4, 2), "chi2_rv": round(c_rv, 2),
            "n_al": int(len(t_a)), "n_rv": int(len(t_r)), "dof": dof, "rchi2": round(c_tot / dof, 3),
            "rchi2_al": round(c_al / max(1, len(t_a) - 6), 3),
            "rchi2_rv": round(c_rv / max(1, len(t_r) - 4), 3),
            "P": round(P, 3), "e": round(e, 4), "w1_deg": round(float(np.degrees(w1) % 360.0), 2),
            "tp_yr": round(2017.5 + tp, 3), "inc_deg": round(float(np.degrees(inc)), 2),
            "Om_deg": round(float(np.degrees(Om) % 360.0), 2),
            "M1": m1_use, "M2": round(M2, 4), "l_val": round(l_val, 4), "alpha": round(alpha, 4),
            "plx_zp": round(plx_zp, 4), "a0_mas": round(a0, 3), "a_tot_au": round(a_tot, 3),
            "K1_kms": round(K1, 3), "gamma": round(gamma, 3),
            "al_rms_uas": round(float(np.std(res_tot[:len(t_a)] * e_a) * 1000.0), 1),
            "rv_rms_kms": round(float(np.std(res_rv)), 3),
            "_res_al_mas": (res_tot[:len(t_a)] * e_a).tolist(),
            "_res_rv_kms": res_rv.tolist(),
        }

    def run_opt(m1_use: float, M2_fix: float | None = None, l_fix: float = 0.0, free_l: bool = False,
                n_starts: int = 24, seed: int = 42, init_sol: dict | None = None) -> dict:
        rng = np.random.default_rng(seed)

        def unpack(x):
            k = 0
            P = 10.0 ** x[k]; k += 1
            sec, ses = x[k], x[k + 1]; k += 2
            e = sec * sec + ses * ses
            w1 = np.arctan2(ses, sec)
            tp = ((x[k] % 1.0) - 0.5) * P; k += 1
            cosi = x[k]; k += 1
            inc = np.arccos(np.clip(cosi, -1.0, 1.0)) if abs(cosi) <= 1.0 else -1.0
            Om = x[k]; k += 1
            if M2_fix is None:
                M2 = 10.0 ** x[k]; k += 1
            else:
                M2 = M2_fix
            plx_raw = x[k]; k += 1
            if free_l:
                lv = float(1.0 / (1.0 + np.exp(-x[k])) * 0.92) if abs(x[k]) < 30 else (0.92 if x[k] > 0 else 0.0)
                k += 1
            else:
                lv = l_fix
            return P, e, w1, tp, inc, Om, M2, plx_raw, lv

        def obj(x):
            P, e, w1, tp, inc, Om, M2, plx_raw, lv = unpack(x)
            if inc < 0:
                return 1e18
            return eval_chi2(P, e, w1, tp, inc, Om, m1_use, M2, plx_raw, lv, full=False)

        starts = []
        if init_sol is not None:
            e0 = min(0.92, max(0.01, float(init_sol["e"])))
            w0 = np.radians(float(init_sol["w1_deg"]))
            p0 = float(init_sol["P"])
            phi0 = ((float(init_sol["tp_yr"]) - 2017.5) / p0 + 0.5) % 1.0
            ci0 = np.cos(np.radians(float(init_sol["inc_deg"])))
            om0 = np.radians(float(init_sol["Om_deg"]))
            plx0 = float(init_sol["plx_zp"]) + zp_bias
            for l_try in ([0.05, 0.25, 0.55] if free_l else [None]):
                vec = [np.log10(p0), np.sqrt(e0) * np.cos(w0), np.sqrt(e0) * np.sin(w0), phi0, ci0, om0]
                if M2_fix is None:
                    vec.append(np.log10(max(0.2, float(init_sol["M2"]))))
                vec.append(plx0)
                if free_l:
                    u = np.clip(l_try / 0.92, 1e-4, 1 - 1e-4)
                    vec.append(float(np.log(u / (1.0 - u))))
                starts.append(np.array(vec, dtype=float))

        # Seed periods (e.g. NSS2, SB9, plus broad log grid from 0.5 to 150 yr!)
        p_grid = list(seed_periods) + list(10.0 ** np.linspace(np.log10(0.6), np.log10(130.0), max(4, n_starts - len(seed_periods))))
        for i in range(n_starts):
            P0 = float(p_grid[i % len(p_grid)]) * float(10.0 ** rng.uniform(-0.08, 0.08))
            P0 = float(np.clip(P0, 0.45, 200.0))
            e0 = float(rng.uniform(0.03, 0.78))
            w0 = float(rng.uniform(-np.pi, np.pi))
            phi0 = float(rng.uniform(0.0, 1.0))
            ci0 = float(rng.uniform(-0.95, 0.95))
            om0 = float(rng.uniform(0.0, 2.0 * np.pi))
            vec = [np.log10(P0), np.sqrt(e0) * np.cos(w0), np.sqrt(e0) * np.sin(w0), phi0, ci0, om0]
            if M2_fix is None:
                vec.append(float(np.log10(rng.uniform(0.6, 5.5))))
            vec.append(plx_init + float(rng.normal(0.0, 0.02)))
            if free_l:
                vec.append(float(rng.uniform(-4.5, 0.5)))
            starts.append(np.array(vec, dtype=float))

        # Screen starts and polish top candidates!
        scored = []
        for x0 in starts:
            res1 = minimize(obj, x0, method="Nelder-Mead", options={"maxiter": 650, "xatol": 1e-3, "fatol": 0.2})
            scored.append((float(res1.fun), res1.x))
        scored.sort(key=lambda z: z[0])

        best_f = 1e18
        best_x = scored[0][1]
        for _, xc in scored[:4]:
            r2 = minimize(obj, xc, method="Powell", options={"maxiter": 900, "ftol": 1e-4})
            r3 = minimize(obj, r2.x, method="Nelder-Mead", options={"maxiter": 1400, "xatol": 1e-5, "fatol": 1e-4})
            if float(r3.fun) < best_f:
                best_f = float(r3.fun)
                best_x = r3.x
        P, e, w1, tp, inc, Om, M2, plx_raw, lv = unpack(best_x)
        return eval_chi2(P, e, w1, tp, inc, Om, m1_use, M2, plx_raw, lv, full=True)

    # 1. Global dark MAP fit (l_G = 0)
    dark = run_opt(M1, M2_fix=None, l_fix=0.0, free_l=False, n_starts=32, seed=100 + hip % 997)
    # 2. Free-light MAP fit (l_G >= 0) seeded from dark + fresh multi-starts
    free_l = run_opt(M1, M2_fix=None, free_l=True, n_starts=16, seed=200 + hip % 997, init_sol=dark)
    dchi2_dark_vs_free = round(float(dark["chi2_tot"] - free_l["chi2_tot"]), 2)
    # Also compute jitter-calibrated dchi2 (scaling by max(1, rchi2_free))
    scale_jit = max(1.0, float(free_l["rchi2"]))
    sig_not_dark_raw = round(float(np.sqrt(max(0.0, dchi2_dark_vs_free))), 2)
    sig_not_dark_jit = round(float(np.sqrt(max(0.0, dchi2_dark_vs_free / scale_jit))), 2)

    # 3. Prior-free profile-likelihood scan over M2 (dark l=0) at M1_best AND M1_low!
    def profile_m2(m1_u: float, base_sol: dict) -> dict:
        m2_grid = [0.6, 0.8, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.5, 3.0, 4.0, 5.5]
        pts = {}
        best_c = float(base_sol["chi2_tot"])
        prev = base_sol
        for m2v in m2_grid:
            s = run_opt(m1_u, M2_fix=m2v, l_fix=0.0, free_l=False, n_starts=8, seed=300 + int(m2v * 10), init_sol=prev)
            pts[str(m2v)] = {"chi2": s["chi2_tot"], "P": s["P"], "e": s["e"], "inc": s["inc_deg"]}
            if s["chi2_tot"] < best_c:
                best_c = float(s["chi2_tot"])
            prev = s
        # Compute 2sig (dchi2=4) and 3sig (dchi2=9) lower floors (both raw and jitter-scaled!)
        xs = np.array(m2_grid, dtype=float)
        dcs = np.array([pts[str(m)]["chi2"] - best_c for m in m2_grid], dtype=float)
        for m, dc in zip(m2_grid, dcs):
            pts[str(m)]["dchi2"] = round(float(dc), 2)
        idx_min = int(np.argmin(dcs))

        def interp_floor(thresh: float) -> float:
            if idx_min == 0:
                return float(xs[0])
            for j in range(idx_min, 0, -1):
                if dcs[j - 1] >= thresh and dcs[j] < thresh:
                    frac = (thresh - dcs[j]) / max(1e-9, dcs[j - 1] - dcs[j])
                    return round(float(xs[j] - frac * (xs[j] - xs[j - 1])), 3)
            return float(xs[0])

        sc = max(1.0, best_c / float(base_sol["dof"]))
        return {
            "M1": m1_u, "chi2_min": round(best_c, 2),
            "m2_floor_2s": interp_floor(4.0), "m2_floor_3s": interp_floor(9.0),
            "m2_floor_3s_jit": interp_floor(9.0 * sc),
            "dchi2_at_1p4": pts["1.4"]["dchi2"],
            "dchi2_at_2p0": pts["2.0"]["dchi2"],
            "grid": pts,
        }

    prof_best = profile_m2(M1, dark)
    dark_low = run_opt(M1_low, M2_fix=None, l_fix=0.0, free_l=False, n_starts=12, seed=400 + hip % 997, init_sol=dark)
    prof_low = profile_m2(M1_low, dark_low)

    # 4. Prior-free profile-likelihood scan over l_G in [0, 0.05, 0.10, 0.20, 0.35, 0.50]
    l_grid = [0.0, 0.05, 0.10, 0.20, 0.35, 0.50]
    prof_l = {}
    prev_l = dark
    for lv in l_grid:
        if lv == 0.0:
            sl = dark
        else:
            sl = run_opt(M1, M2_fix=None, l_fix=lv, free_l=False, n_starts=8, seed=500 + int(lv * 100), init_sol=prev_l)
            prev_l = sl
        prof_l[str(lv)] = {"chi2": sl["chi2_tot"], "M2": sl["M2"], "P": sl["P"], "e": sl["e"]}
    cmin_l = min(v["chi2"] for v in prof_l.values())
    for lv in l_grid:
        prof_l[str(lv)]["dchi2"] = round(float(prof_l[str(lv)]["chi2"] - cmin_l), 2)

    # 5. Diagnostics: K35 scan-angle F-test on AL residuals + Lomb-Scargle on RV & AL residuals!
    res_al = np.asarray(dark.pop("_res_al_mas"), dtype=float)
    res_rv = np.asarray(dark.pop("_res_rv_kms"), dtype=float)
    free_l.pop("_res_al_mas", None)
    free_l.pop("_res_rv_kms", None)
    dark_low.pop("_res_al_mas", None)
    dark_low.pop("_res_rv_kms", None)

    psi = tr["psi_rad"].to_numpy(dtype=float)
    Xk = np.column_stack([np.ones_like(psi), np.cos(2 * psi), np.sin(2 * psi), np.cos(3 * psi), np.sin(3 * psi)])
    bk = np.linalg.lstsq(Xk, res_al, rcond=None)[0]
    rss0 = float(np.sum((res_al - np.mean(res_al)) ** 2))
    rss1 = float(np.sum((res_al - Xk @ bk) ** 2))
    df1, df2 = 4, max(1, len(res_al) - 5)
    f_k35 = ((rss0 - rss1) / df1) / max(1e-18, rss1 / df2)
    p_k35 = float(1.0 - f_dist.cdf(f_k35, df1, df2))

    # RV residual LS periodogram (P = 1.5 - 800 d)
    t_r_d = rv_g["obs_time_rv"].to_numpy(dtype=float)
    freqs_rv = np.linspace(1.0 / 800.0, 1.0 / 1.5, 15000)
    ls_rv = LombScargle(t_r_d, res_rv, e_r)
    pw_rv = ls_rv.power(freqs_rv)
    j_rv = int(np.argmax(pw_rv))
    rv_ls = {
        "best_P_d": round(float(1.0 / freqs_rv[j_rv]), 3),
        "max_power": round(float(pw_rv[j_rv]), 3),
        "fap": float(ls_rv.false_alarm_probability(pw_rv[j_rv])),
        "rms_kms": round(float(np.std(res_rv)), 3),
    }

    # AL residual LS periodogram (P = 5 - 800 d)
    t_a_d = tr["t_days"].to_numpy(dtype=float)
    freqs_al = np.linspace(1.0 / 800.0, 1.0 / 5.0, 10000)
    ls_al = LombScargle(t_a_d, res_al, e_a)
    pw_al = ls_al.power(freqs_al)
    j_al = int(np.argmax(pw_al))
    al_ls = {
        "best_P_d": round(float(1.0 / freqs_al[j_al]), 2),
        "max_power": round(float(pw_al[j_al]), 3),
        "fap": float(ls_al.false_alarm_probability(pw_al[j_al])),
        "rms_uas": round(float(np.std(res_al) * 1000.0), 1),
    }

    # 6. Clean EpochPhotometry audit + conjunction phase check!
    phot_audit = audit_photometry(sid, dark)

    return {
        "hip": hip, "sid": sid, "name": name, "cohort": cohort,
        "M1": M1, "M1_low": M1_low, "zp_bias": zp_bias,
        "dt_hd4_ra": round(dt_hd4_ra, 2), "dt_hd4_de": round(dt_hd4_de, 2),
        "dark": dark,
        "free_l": free_l,
        "dchi2_dark_vs_free": dchi2_dark_vs_free,
        "sig_not_dark_raw": sig_not_dark_raw,
        "sig_not_dark_jit": sig_not_dark_jit,
        "profile_m2_best": prof_best,
        "profile_m2_low": prof_low,
        "profile_l": prof_l,
        "k35": {"F": round(float(f_k35), 2), "p": round(p_k35, 4)},
        "rv_ls": rv_ls,
        "al_ls": al_ls,
        "phot_audit": phot_audit,
        "elapsed_s": round(time.time() - t0, 1),
    }


def main():
    t0 = time.time()
    all_df = pd.read_parquet(CACHE / "all_32_omitted_targets.parquet").set_index("HIP")
    hgca_df = pd.read_parquet(W8A_CACHE / "hgca_edr3.parquet").set_index("HIP")
    asa_df = pd.read_parquet(TAP / "all_source_astrometry.parquet").set_index("source_id")
    omegas = compute_global_spin_omega()
    print("Calibrated global DR4-HGCA frame spin omegas (mas/yr):", {k: np.round(v, 4).tolist() for k, v in omegas.items()}, flush=True)

    tasks = []
    for hip in FIT_HIPS:
        r = all_df.loc[hip]
        sid = int(r["dr4_source_id"])
        gmag = float(r["gmag_dr4"])
        bname = "bright" if gmag < 7.5 else ("mid" if gmag < 9.5 else "faint")
        sp_vec = spin_at_radec(omegas[bname], float(r["ra_dr4"]), float(r["dec_dr4"]))
        seeds = []
        if bool(r.get("in_nss2", False)) and pd.notna(r.get("nss2_period_d")):
            seeds.append(float(r["nss2_period_d"]) / 365.25)
        if bool(r.get("in_sb9", False)) and pd.notna(r.get("sb9_period_d")):
            seeds.append(float(r["sb9_period_d"]) / 365.25)
        if hip == 83714:
            seeds.append(12.02)  # known V934 Her = 4U 1700+24 period!
        tasks.append({
            "hip": int(hip), "sid": sid, "name": str(r["k22_name"]), "cohort": str(r["cohort"]),
            "m1_best": float(r["m1_best"]), "plx_corr": float(r["plx_corr"]),
            "hgca": hgca_df.loc[hip].to_dict(),
            "asa": asa_df.loc[sid].to_dict(),
            "spin_vec": sp_vec.tolist(),
            "seed_periods": seeds,
        })

    n_workers = min(8, os.cpu_count() or 4)
    print(f"Fitting exact 26.7-yr joint orbits + profile scans for N={len(tasks)} stars on {n_workers} workers...", flush=True)
    results = {}
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        futs = {ex.submit(fit_single_star, tk): tk["hip"] for tk in tasks}
        for f in as_completed(futs):
            hip = futs[f]
            try:
                res = f.result()
                results[hip] = res
                dk = res["dark"]
                fl = res["free_l"]
                pb = res["profile_m2_best"]
                pl = res["profile_m2_low"]
                ph = res["phot_audit"]
                print(
                    f"  [{res['cohort'][0]}] HIP {hip:6d} ({res['name'][:11]:11s}) | "
                    f"DARK: P={dk['P']:6.2f}y e={dk['e']:.2f} i={dk['inc_deg']:5.1f} M2={dk['M2']:4.2f} rchi2={dk['rchi2']:5.2f} (AL={dk['al_rms_uas']:5.0f}u RV={dk['rv_rms_kms']:4.2f}) | "
                    f"FREE_L: l={fl['l_val']:.2f} dchi2={res['dchi2_dark_vs_free']:+6.1f}({res['sig_not_dark_jit']:.1f}s*) | "
                    f"3s_flr={pb['m2_floor_3s']:.2f}/{pb['m2_floor_3s_jit']:.2f}*(low={pl['m2_floor_3s']:.2f}) | "
                    f"RV_LS={res['rv_ls']['best_P_d']:.1f}d(FAP={res['rv_ls']['fap']:.1e}) | PHOT_dip={ph.get('max_dip_mmag','-')}mmag",
                    flush=True,
                )
            except Exception as e:
                print(f"  HIP {hip:6d} FAILED: {e}", flush=True)

    ordered = {str(h): results[h] for h in FIT_HIPS if h in results}
    (CACHE / "step4_exact_joint_orbits.json").write_text(json.dumps(ordered, indent=2, default=str))
    print(f"\nDONE Step 4 in {time.time()-t0:.1f}s -> {CACHE / 'step4_exact_joint_orbits.json'}", flush=True)


if __name__ == "__main__":
    main()
