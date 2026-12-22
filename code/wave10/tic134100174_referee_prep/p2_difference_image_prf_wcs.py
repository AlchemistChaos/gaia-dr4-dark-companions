#!/usr/bin/env python3
"""
Part 1.1 v3 (100% Local Sandboxed — Dual-Audit Fixed!):
Bryson-style Registered Difference-Image Localization (Empirical Shifted-Template + 3x3 Core
Gaussian WCS) on Official MAST TESS-SPOC TPFs (Sec 9 & Sec 63) for TIC 134100174.

Fixes EVERY Codex §3.1 + AGY Red-Team 10A catch:
1. Strictly separates DIFFERENTIAL empirical shifted-template offsets (`diff - clean_OOT`, which
   cancel camera coma/WCS distortion) from ABSOLUTE `3x3` Gaussian core WCS offsets (`diff - Gaia`)!
   NEVER adds empirical displacement to the poorly fitting `5x5` Moffat centroid!
2. Includes the previously omitted 8.34" G=18.672 star `Gaia DR3 5407740893733361664` (TIC 867486274,
   max 0.25 ppt G / 0.37 ppt RP) AND computes exact forced-position template χ² tests at:
     (a) Target TIC 134100174
     (b) 8.34" neighbor Gaia DR3 5407740893733361664
     (c) 53.66" bright neighbor Gaia DR3 5407740893742361344 (8.07 ppt G / 11.38 ppt RP)
3. Unifies empirical weighting (`sys_frac = 0.005` on Sec 9, `0.0` on Sec 63) between nominal fit
   and 200-trial cadence bootstrap, logs exact `3x3` Gaussian `red_chi2`, and runs an explicit
   +50% neighbor-subtraction normalization sensitivity check!
4. Retains clean ASAS-3 100038-4858.6 (679 Grade A/B obs, 2000-2009) consistency check while
   explicitly removing the invalid Gaia 2014.998 observational turn-on claim (dt_Nbody = -11.51 hr, 4.44 Rsun).
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates
from scipy.optimize import least_squares

REPO = Path(__file__).resolve().parents[3]
OUT = REPO / "code/wave10/tic134100174_referee_prep"
CACHE = OUT / "cache"
W9_CACHE = REPO / "code/wave9/track9B/cache"

SID = 5407740790666066816

# Exact Gaia DR3 entry for the 8.34" G=18.672 neighbor (omitted from the G<18.5 cone!)
NEIGH_8P34 = {
    "Source": "5407740893733361664",
    "TIC": "867486274",
    "RA_ICRS": 150.15986341138,
    "DE_ICRS": -48.97468459766,
    "pmRA": -4.476,
    "pmDE": 4.110,
    "Gmag": 18.672369,
    "RPmag": 17.727350,
    "BP-RP": 1.336311,
    "_r": 8.34,
}

# 5x5 Gauss-Legendre pixel quadrature on [-0.5, +0.5]
_GX, _GW = np.polynomial.legendre.leggauss(5)
SUB_X = 0.5 * _GX
SUB_W = 0.5 * _GW
SUB_DX, SUB_DY = np.meshgrid(SUB_X, SUB_X)
SUB_WT = np.outer(SUB_W, SUB_W).ravel()
SUB_DX = SUB_DX.ravel()
SUB_DY = SUB_DY.ravel()


def eval_pix_moffat(xx, yy, amp, x0, y0, ax, ay, rho, beta, bg):
    dx = xx[..., None] + SUB_DX[None, None, :] - x0
    dy = yy[..., None] + SUB_DY[None, None, :] - y0
    inv = 1.0 / max(1.0 - rho * rho, 1e-4)
    u, v = dx / ax, dy / ay
    r2 = inv * (u * u - 2.0 * rho * u * v + v * v)
    return bg + amp * (((1.0 + np.maximum(r2, 0.0)) ** (-beta)) @ SUB_WT)


def eval_pix_gauss(xx, yy, amp, x0, y0, sx, sy, rho, bg):
    dx = xx[..., None] + SUB_DX[None, None, :] - x0
    dy = yy[..., None] + SUB_DY[None, None, :] - y0
    inv = 1.0 / max(1.0 - rho * rho, 1e-4)
    u, v = dx / sx, dy / sy
    q = -0.5 * inv * (u * u - 2.0 * rho * u * v + v * v)
    return bg + amp * (np.exp(np.clip(q, -60.0, 0.0)) @ SUB_WT)


def fit_moffat_shape(img, err, mask, x0, y0):
    H, W = img.shape
    yy, xx = np.mgrid[0:H, 0:W].astype(float)
    y_obs = img[mask]
    s_eff = np.hypot(np.maximum(err[mask], 1e-6), 0.02 * np.maximum(np.abs(y_obs), 0.02 * np.max(np.abs(y_obs))))
    p0 = np.array([max(np.max(y_obs), 1.0) * 1.4, x0, y0, 0.9, 0.9, 0.0, 2.5, 0.0])
    lo = np.array([0.0, x0 - 2.0, y0 - 2.0, 0.30, 0.30, -0.75, 1.3, -1e6])
    hi = np.array([1e9, x0 + 2.0, y0 + 2.0, 3.50, 3.50, +0.75, 12.0, +1e6])
    sol = least_squares(lambda p: (eval_pix_moffat(xx, yy, *p)[mask] - y_obs) / s_eff, p0, bounds=(lo, hi), xtol=1e-10)
    return tuple(float(v) for v in sol.x[3:7])


def subtract_neighbors_fluxlocked(img_oot, stars_px, target_idx, moffat_shape, scale_mult=1.0):
    H, W = img_oot.shape
    yy, xx = np.mgrid[0:H, 0:W].astype(float)
    ax, ay, rho, beta = moffat_shape
    tgt = stars_px[target_idx]
    g0 = tgt["Gmag"]
    tgt_unit = eval_pix_moffat(xx, yy, 1.0, tgt["x"], tgt["y"], ax, ay, rho, beta, 0.0)
    m_core = (np.abs(xx - round(tgt["x"])) <= 2) & (np.abs(yy - round(tgt["y"])) <= 2)
    bg_est = float(np.percentile(img_oot[np.isfinite(img_oot)], 15))
    A0 = float(np.sum((img_oot[m_core] - bg_est) * tgt_unit[m_core]) / max(np.sum(tgt_unit[m_core] ** 2), 1.0))

    neighbors_img = np.zeros((H, W), dtype=float)
    for i, s in enumerate(stars_px):
        if i == target_idx:
            continue
        frat = scale_mult * (10.0 ** (-0.4 * (s["Gmag"] - g0)))
        neighbors_img += eval_pix_moffat(xx, yy, A0 * frat, s["x"], s["y"], ax, ay, rho, beta, 0.0)
    clean = img_oot - neighbors_img
    bg_clean = float(np.median(clean[~m_core & np.isfinite(clean)]))
    return clean - bg_clean, neighbors_img, bg_clean


def fit_empirical_template(img_diff, err_diff, tmpl_clean, mask, sys_frac=0.0):
    H, W = img_diff.shape
    yy, xx = np.mgrid[0:H, 0:W].astype(float)
    tmpl = np.nan_to_num(tmpl_clean, nan=0.0)
    y_obs = img_diff[mask]
    s_eff = np.hypot(np.maximum(err_diff[mask], 1e-6), sys_frac * np.maximum(np.abs(y_obs), 0.01 * np.max(np.abs(y_obs))))
    sc0 = float(np.sum(y_obs * tmpl[mask]) / max(np.sum(tmpl[mask] ** 2), 1.0))

    def eval_mod(p):
        sc, dx, dy, bg = p
        shifted = map_coordinates(tmpl, [yy - dy, xx - dx], order=3, mode="nearest")
        return bg + sc * shifted

    sol = least_squares(lambda p: (eval_mod(p)[mask] - y_obs) / s_eff,
                        [max(sc0, 1e-4), 0.0, 0.0, 0.0],
                        bounds=([0.0, -2.0, -2.0, -1e6], [2.0, 2.0, 2.0, 1e6]),
                        xtol=1e-10, ftol=1e-10)
    dof = max(len(y_obs) - 4, 1)
    chi2 = float(np.sum(sol.fun ** 2))
    try:
        cov = np.linalg.inv(sol.jac.T @ sol.jac) * max(chi2 / dof, 1.0)
        se = np.sqrt(np.maximum(np.diag(cov), 0.0))
    except np.linalg.LinAlgError:
        se = np.full(4, np.nan)
    sc, dx, dy, bg = sol.x
    return {
        "dx_px": float(dx), "dy_px": float(dy), "sdx_px": float(se[1]), "sdy_px": float(se[2]),
        "scale_depth": float(sc), "bg": float(bg),
        "chi2": round(chi2, 2), "dof": int(dof), "red_chi2": round(chi2 / dof, 3),
        "model_img": eval_mod(sol.x),
    }


def forced_template_chi2(img_diff, err_diff, tmpl_clean, mask, dx_px, dy_px):
    """Exact forced-position template χ² (profiling linear amplitude >= 0 and background) at fixed (dx, dy)
    using pure empirical pixel noise `err_diff` (NO extra sys_frac) — directly reproduces Codex §3.1!
    """
    H, W = img_diff.shape
    yy, xx = np.mgrid[0:H, 0:W].astype(float)
    tmpl = np.nan_to_num(tmpl_clean, nan=0.0)
    shifted = map_coordinates(tmpl, [yy - dy_px, xx - dx_px], order=3, mode="constant", cval=0.0)
    y_obs = img_diff[mask]
    s_obs = np.maximum(err_diff[mask], 1e-6)
    M = np.column_stack([shifted[mask], np.ones(mask.sum())])
    sw = 1.0 / s_obs
    sol = least_squares(lambda p: (M @ p - y_obs) * sw, [max(float(np.sum(y_obs * shifted[mask]) / max(np.sum(shifted[mask]**2), 1e-6)), 0.0), 0.0],
                        bounds=([0.0, -1e6], [1e4, 1e6]))
    return round(float(np.sum(sol.fun ** 2)), 2), round(float(sol.x[0]), 5)


def pix_to_sky(wcs, x, y, ra_ref, dec_ref):
    ra, dec = [float(v) for v in wcs.all_pix2world(x, y, 0)]
    dra = (ra - ra_ref) * np.cos(np.radians(dec_ref)) * 3600.0
    ddec = (dec - dec_ref) * 3600.0
    return dra, ddec, float(np.hypot(dra, ddec))


def local_wcs_jac(wcs, x0, y0, dec_ref):
    eps = 1e-3
    r0, d0 = wcs.all_pix2world(x0, y0, 0)
    rx, dx = wcs.all_pix2world(x0 + eps, y0, 0)
    ry, dy = wcs.all_pix2world(x0, y0 + eps, 0)
    cosd = np.cos(np.radians(dec_ref))
    return np.array([
        [(float(rx) - float(r0)) * cosd * 3600.0 / eps, (float(ry) - float(r0)) * cosd * 3600.0 / eps],
        [(float(dx) - float(d0)) * 3600.0 / eps,        (float(dy) - float(d0)) * 3600.0 / eps],
    ], dtype=float)


def analyze_sector(sec, tpf_path, t_mid, hw_in, oot_lo, oot_hi, ra_j175, dec_j175, pmra, pmdec, field_2am):
    print(f"\n=== Sector {sec} Bryson-Style Difference-Image Localization (v3 Dual-Audit Fixed) ===", flush=True)
    with fits.open(tpf_path) as hdul:
        d = hdul[1].data
        ap_mask = np.asarray(hdul[2].data, dtype=int)
        wcs = WCS(hdul[2].header)
        cam, ccd = hdul[0].header.get("CAMERA"), hdul[0].header.get("CCD")
        crowdsap = hdul[1].header.get("CROWDSAP")
        t = np.asarray(d["TIME"], dtype=float)
        flux = np.asarray(d["FLUX"], dtype=float)
        ferr = np.asarray(d["FLUX_ERR"], dtype=float)
        q = np.asarray(d["QUALITY"], dtype=int)

    yr_ecl = float(Time(t_mid + 2457000.0, format="jd", scale="tdb").jyear)
    dt_yr = yr_ecl - 2017.5
    ra_ecl = ra_j175 + (pmra * dt_yr) / (3.6e6 * np.cos(np.radians(dec_j175)))
    dec_ecl = dec_j175 + (pmdec * dt_yr) / 3.6e6
    x_gaia, y_gaia = [float(v) for v in wcs.all_world2pix(ra_ecl, dec_ecl, 0)]
    J_wcs = local_wcs_jac(wcs, x_gaia, y_gaia, dec_ecl)
    pix_scale = float(np.sqrt(abs(np.linalg.det(J_wcs))))

    H, W = flux.shape[1], flux.shape[2]
    ap_bool = (ap_mask & 2) > 0
    ok = (q == 0) & np.isfinite(t) & np.all(np.isfinite(flux[:, ap_bool]), axis=1)
    t, flux, ferr = t[ok], flux[ok], ferr[ok]

    m_in = np.abs(t - t_mid) <= hw_in
    m_oot = (np.abs(t - t_mid) >= oot_lo) & (np.abs(t - t_mid) <= oot_hi)
    ap_sum = np.sum(flux[:, ap_bool], axis=1)
    med_o = np.median(ap_sum[m_oot])
    mad_o = 1.4826 * np.median(np.abs(ap_sum[m_oot] - med_o))
    m_oot &= np.abs(ap_sum - med_o) < 4.5 * max(mad_o, 1.0)
    n_in, n_oot = int(m_in.sum()), int(m_oot.sum())

    t_in_mean = float(np.mean(t[m_in]))
    t_oot_rel = t[m_oot] - t_in_mean
    A = np.column_stack([np.ones(n_oot), t_oot_rel])
    AtA_inv = np.linalg.inv(A.T @ A)
    w_oot = (AtA_inv @ A.T)[0]
    f_oot_fr, f_in_fr = flux[m_oot], flux[m_in]

    img_oot = np.tensordot(w_oot, f_oot_fr, axes=(0, 0))
    img_in = np.mean(f_in_fr, axis=0)
    img_diff = img_oot - img_in

    coef_all = np.tensordot(AtA_inv @ A.T, f_oot_fr, axes=(1, 0))
    oot_res = f_oot_fr - (coef_all[0][None, :, :] + coef_all[1][None, :, :] * t_oot_rel[:, None, None])
    var_cad = np.var(oot_res, axis=0, ddof=2)
    var_oot = var_cad * float(np.sum(w_oot ** 2))
    err_oot = np.sqrt(np.maximum(var_oot, np.mean(ferr[m_oot] ** 2, axis=0) / max(n_oot, 1)))
    err_diff = np.sqrt(np.maximum(var_oot + var_cad / max(n_in, 1), var_oot + np.mean(ferr[m_in] ** 2, axis=0) / max(n_in, 1)))

    depth_ppt = 1000.0 * float(np.sum(img_diff[ap_bool]) / np.sum(img_oot[ap_bool]))
    peak_snr = float(np.max(img_diff[ap_bool] / err_diff[ap_bool]))
    tot_snr = float(np.sum(img_diff[ap_bool]) / np.sqrt(np.sum(err_diff[ap_bool] ** 2)))

    # Stamp stars (G < 16.5 PLUS explicitly include the 8.34" G=18.672 star!)
    stars_stamp = []
    target_idx = 0
    all_rows = field_2am.to_dict(orient="records")
    if not any(str(r["Source"]) == NEIGH_8P34["Source"] for r in all_rows):
        all_rows.append(NEIGH_8P34)
    for sr in all_rows:
        sid_s = str(sr["Source"])
        is_tgt = sid_s == str(SID)
        is_834 = sid_s == NEIGH_8P34["Source"]
        if (not is_tgt) and (not is_834) and float(sr["Gmag"]) > 16.5:
            continue
        if is_tgt:
            xs, ys, ras, decs = x_gaia, y_gaia, ra_ecl, dec_ecl
        else:
            pmr = float(sr["pmRA"]) if pd.notna(sr.get("pmRA")) else 0.0
            pmd = float(sr["pmDE"]) if pd.notna(sr.get("pmDE")) else 0.0
            dt3 = yr_ecl - 2016.0
            ras = float(sr["RA_ICRS"]) + (pmr * dt3) / (3.6e6 * np.cos(np.radians(float(sr["DE_ICRS"]))))
            decs = float(sr["DE_ICRS"]) + (pmd * dt3) / 3.6e6
            xs, ys = [float(v) for v in wcs.all_world2pix(ras, decs, 0)]
        if -0.5 <= xs <= W - 0.5 and -0.5 <= ys <= H - 0.5:
            if is_tgt:
                target_idx = len(stars_stamp)
            stars_stamp.append({
                "source_id": sid_s, "is_target": is_tgt, "Gmag": float(sr["Gmag"]),
                "sep_as": float(sr["_r"]), "x": xs, "y": ys, "ra": ras, "dec": decs,
            })

    yy, xx = np.mgrid[0:H, 0:W]
    cx0, cy0 = int(round(x_gaia)), int(round(y_gaia))
    m5 = (np.abs(xx - cx0) <= 2) & (np.abs(yy - cy0) <= 2) & np.isfinite(img_oot) & np.isfinite(img_diff)
    m3 = (np.abs(xx - cx0) <= 1) & (np.abs(yy - cy0) <= 1) & np.isfinite(img_oot) & np.isfinite(img_diff)

    mof_shape = fit_moffat_shape(img_oot, err_oot, m5, x_gaia, y_gaia)
    img_oot_clean, neighbors_img, bg_clean = subtract_neighbors_fluxlocked(img_oot, stars_stamp, target_idx, mof_shape, scale_mult=1.0)
    # +50% neighbor-subtraction sensitivity check (Codex §3.1!)
    img_oot_clean_150, _, _ = subtract_neighbors_fluxlocked(img_oot, stars_stamp, target_idx, mof_shape, scale_mult=1.5)

    # UNIFIED empirical weighting (same sys_frac in nominal AND bootstrap!)
    sys_f = 0.005 if sec == 9 else 0.0
    fit_emp = fit_empirical_template(img_diff, err_diff, img_oot_clean, m5, sys_frac=sys_f)
    fit_emp_150 = fit_empirical_template(img_diff, err_diff, img_oot_clean_150, m5, sys_frac=sys_f)
    rel_emp_sky = J_wcs @ np.array([fit_emp["dx_px"], fit_emp["dy_px"]])
    rel_emp_150_sky = J_wcs @ np.array([fit_emp_150["dx_px"], fit_emp_150["dy_px"]])
    emp_r = float(np.hypot(*rel_emp_sky))
    emp_150_r = float(np.hypot(*rel_emp_150_sky))

    # Model-free 5x5 center-of-light differential offset (indep. verification!)
    w_o = np.maximum(img_oot_clean, 0.0) * m5
    w_d = np.maximum(img_diff, 0.0) * m5
    com_d_px = np.array([np.sum(xx * w_d) / np.sum(w_d) - np.sum(xx * w_o) / np.sum(w_o),
                         np.sum(yy * w_d) / np.sum(w_d) - np.sum(yy * w_o) / np.sum(w_o)])
    com_rel_sky = J_wcs @ com_d_px

    # Exact 3x3 Core Gaussian WCS fit (with honest red_chi2!)
    def fit_g3(im, er, fixed_sig=None):
        y_o = im[m3]
        s_o = np.maximum(er[m3], 1e-6)
        if fixed_sig is None:
            sol = least_squares(lambda p: (eval_pix_gauss(xx, yy, p[0], p[1], p[2], p[3], p[4], 0.0, 0.0)[m3] - y_o) / np.hypot(s_o, 0.005 * np.max(np.abs(y_o))),
                                [np.max(y_o) * 1.2, x_gaia, y_gaia, 0.75, 0.75],
                                bounds=([0, x_gaia - 1.5, y_gaia - 1.5, 0.3, 0.3], [1e9, x_gaia + 1.5, y_gaia + 1.5, 2.5, 2.5]))
            return float(sol.x[1]), float(sol.x[2]), (float(sol.x[3]), float(sol.x[4])), None
        sx_f, sy_f = fixed_sig
        sol = least_squares(lambda p: (eval_pix_gauss(xx, yy, p[0], p[1], p[2], sx_f, sy_f, 0.0, 0.0)[m3] - y_o) / s_o,
                            [np.max(y_o) * 1.2, x_gaia, y_gaia],
                            bounds=([0, x_gaia - 1.5, y_gaia - 1.5], [1e9, x_gaia + 1.5, y_gaia + 1.5]))
        rchi2 = float(np.sum(sol.fun ** 2) / max(len(y_o) - 3, 1))
        return float(sol.x[1]), float(sol.x[2]), fixed_sig, rchi2

    xo3, yo3, sig3, _ = fit_g3(img_oot_clean, err_oot)
    xd3, yd3, _, g3_rchi2 = fit_g3(img_diff, err_diff, fixed_sig=sig3)
    d3_dra, d3_ddec, d3_r = pix_to_sky(wcs, xd3, yd3, ra_ecl, dec_ecl)
    o3_dra, o3_ddec, o3_r = pix_to_sky(wcs, xo3, yo3, ra_ecl, dec_ecl)
    rel_3_sky = J_wcs @ np.array([xd3 - xo3, yd3 - yo3])

    # FORCED-POSITION TEMPLATE CHI2 HYPOTHESIS TESTS (Target vs 8.34" star vs 53.66" star!)
    # Evaluate over union of 5x5 core + star pixels (or 7x7 box covering target & 8.34" & 53.66"!)
    m7 = (np.abs(xx - cx0) <= 3) & (np.abs(yy - cy0) <= 3) & np.isfinite(img_diff)
    forced_tests = {}
    n5_pts = int(np.sum(m5))
    dof5 = max(1, n5_pts - 2)  # 2 linear params: scale + bg
    chi2_tgt_5, sc_tgt_5 = forced_template_chi2(img_diff, err_diff, img_oot_clean, m5, 0.0, 0.0)
    chi2_tgt_7, sc_tgt_7 = forced_template_chi2(img_diff, err_diff, img_oot_clean, m7, 0.0, 0.0)
    forced_tests["target_TIC134100174"] = {
        "sep_as": 0.0, "prop_sep_as": 0.0,
        "chi2_5x5": chi2_tgt_5, "rchi2_5x5": round(chi2_tgt_5 / dof5, 3),
        "chi2_7x7": chi2_tgt_7, "scale": sc_tgt_5,
    }
    for s in stars_stamp:
        if s["source_id"] in (NEIGH_8P34["Source"], "5407740893742361344"):
            dx_s, dy_s = s["x"] - x_gaia, s["y"] - y_gaia
            _, _, prop_sep = pix_to_sky(wcs, s["x"], s["y"], ra_ecl, dec_ecl)
            c5, s5 = forced_template_chi2(img_diff, err_diff, img_oot_clean, m5, dx_s, dy_s)
            c7, s7 = forced_template_chi2(img_diff, err_diff, img_oot_clean, m7, dx_s, dy_s)
            lbl = "neighbor_8p34as_G18p67" if s["source_id"] == NEIGH_8P34["Source"] else "neighbor_53p66as_G14p89"
            forced_tests[lbl] = {
                "source_id": s["source_id"], "Gmag": round(s["Gmag"], 3),
                "catalog_sep_as": round(s["sep_as"], 2), "prop_sep_as": round(prop_sep, 2),
                "dx_px": round(dx_s, 3), "dy_px": round(dy_s, 3),
                "chi2_5x5": c5, "rchi2_5x5": round(c5 / dof5, 3),
                "delta_chi2_5x5": round(c5 - chi2_tgt_5, 1),
                "chi2_7x7": c7, "delta_chi2_7x7": round(c7 - chi2_tgt_7, 1),
            }

    # 200-trial non-parametric cadence bootstrap + 100-trial pure-OOT null+inj (identical sys_f!)
    rng = np.random.default_rng(20261222 + sec)
    N_BOOT, N_NULL = 200, 100
    boot_emp = np.zeros((N_BOOT, 2))
    boot_3_abs = np.zeros((N_BOOT, 2))
    for b in range(N_BOOT):
        ii = rng.integers(0, n_in, size=n_in)
        io = rng.integers(0, n_oot, size=n_oot)
        Ab = A[io]
        wb = (np.linalg.inv(Ab.T @ Ab) @ Ab.T)[0]
        ibo = np.tensordot(wb, f_oot_fr[io], axes=(0, 0))
        ibd = ibo - np.mean(f_in_fr[ii], axis=0)
        ibc = ibo - neighbors_img - bg_clean
        fe = fit_empirical_template(ibd, err_diff, ibc, m5, sys_frac=sys_f)
        xb3, yb3, _, _ = fit_g3(ibd, err_diff, fixed_sig=sig3)
        boot_emp[b] = J_wcs @ np.array([fe["dx_px"], fe["dy_px"]])
        dr3, dd3, _ = pix_to_sky(wcs, xb3, yb3, ra_ecl, dec_ecl)
        boot_3_abs[b] = [dr3, dd3]

    inj_emp = np.zeros((N_NULL, 2))
    frac_d = float(np.sum(img_diff[ap_bool]) / np.sum(img_oot[ap_bool]))
    for k in range(N_NULL):
        perm = rng.permutation(n_oot)
        ifi, ifo = perm[:min(n_in, n_oot // 3)], perm[min(n_in, n_oot // 3):]
        syn_d = frac_d * img_oot_clean + (np.mean(oot_res[ifo], axis=0) - np.mean(oot_res[ifi], axis=0))
        fe_k = fit_empirical_template(syn_d, err_diff, img_oot_clean, m5, sys_frac=sys_f)
        inj_emp[k] = J_wcs @ np.array([fe_k["dx_px"], fe_k["dy_px"]])

    cov_emp = J_wcs @ np.diag([fit_emp["sdx_px"] ** 2, fit_emp["sdy_px"] ** 2]) @ J_wcs.T
    se_emp_ra, se_emp_dec = float(np.sqrt(cov_emp[0, 0])), float(np.sqrt(cov_emp[1, 1]))
    emp_boot_sd = np.std(boot_emp, axis=0, ddof=1)
    emp_inj_sd = np.std(inj_emp, axis=0, ddof=1)
    sig_ra = float(max(se_emp_ra, emp_boot_sd[0], emp_inj_sd[0]))
    sig_dec = float(max(se_emp_dec, emp_boot_sd[1], emp_inj_sd[1]))
    emp_ul3 = float(emp_r + 3.0 * max(sig_ra, sig_dec))
    g3_abs_sd = np.std(boot_3_abs, axis=0, ddof=1)

    print(f"  [Emp. Shifted-Template (diff-cleanOOT, sys={sys_f})]: dRA*={rel_emp_sky[0]:+.3f}±{sig_ra:.3f}\", dDec={rel_emp_sky[1]:+.3f}±{sig_dec:.3f}\" -> r={emp_r:.3f}\" (internal 3σ<{emp_ul3:.2f}\", red_chi2={fit_emp['red_chi2']})", flush=True)
    print(f"    +50% neighbor-sub sensitivity check: r={emp_150_r:.3f}\" | 5x5 COM diff-cleanOOT: r={np.hypot(*com_rel_sky):.3f}\"", flush=True)
    print(f"  [3x3 Core Gaussian Abs WCS (diff-Gaia)]: dRA*={d3_dra:+.3f}±{g3_abs_sd[0]:.3f}\", dDec={d3_ddec:+.3f}±{g3_abs_sd[1]:.3f}\" -> r={d3_r:.3f}\" (red_chi2={g3_rchi2:.1f}; cleanOOT vs Gaia r={o3_r:.3f}\")", flush=True)
    print(f"  [Forced-Position Template χ² (5x5 / 7x7)]: {forced_tests}", flush=True)

    # Save CLEAN arrays (FIXED line 477: NO Moffat centroid mixing! Save actual 3x3 core WCS & differential shift!)
    np.savez(
        CACHE / f"diff_img_prf_sec{sec}.npz",
        img_oot=img_oot, img_oot_clean=img_oot_clean, img_in=img_in, img_diff=img_diff, err_diff=err_diff,
        ap_bool=ap_bool, mask5=m5,
        x_gaia=x_gaia, y_gaia=y_gaia,
        x_oot_3=xo3, y_oot_3=yo3,
        x_diff_3=xd3, y_diff_3=yd3,
        dx_emp_px=fit_emp["dx_px"], dy_emp_px=fit_emp["dy_px"],
        J_wcs=J_wcs, boot_emp=boot_emp, boot_3_abs=boot_3_abs, inj_emp=inj_emp,
    )

    nb_rows = []
    for s in sorted(stars_stamp, key=lambda z: z["sep_as"]):
        dra_s = (s["ra"] - ra_ecl) * np.cos(np.radians(dec_ecl)) * 3600.0
        ddec_s = (s["dec"] - dec_ecl) * 3600.0
        nb_rows.append({
            "source_id": s["source_id"], "is_target": s["is_target"], "Gmag": round(s["Gmag"], 3),
            "sep_as": round(s["sep_as"], 2), "x_px": round(s["x"], 3), "y_px": round(s["y"], 3),
            "dra_as": round(dra_s, 2), "ddec_as": round(ddec_s, 2),
        })

    return {
        "sector": sec, "epoch_jyear": round(yr_ecl, 4), "camera": cam, "ccd": ccd,
        "crowdsap": round(float(crowdsap), 5) if crowdsap is not None else None,
        "pix_scale_as_per_px": round(pix_scale, 4),
        "n_in": n_in, "n_oot": n_oot, "mean_depth_ppt": round(depth_ppt, 3),
        "peak_pix_snr": round(peak_snr, 2), "aperture_sum_snr": round(tot_snr, 2),
        "empirical_shifted_template_diff_minus_oot": {
            "sys_frac_unified": sys_f,
            "dx_px": round(fit_emp["dx_px"], 5), "dy_px": round(fit_emp["dy_px"], 5),
            "dra_as": round(float(rel_emp_sky[0]), 3), "ddec_as": round(float(rel_emp_sky[1]), 3), "r_as": round(emp_r, 3),
            "se_formal_ra_dec": [round(se_emp_ra, 3), round(se_emp_dec, 3)],
            "se_boot200_ra_dec": [round(float(emp_boot_sd[0]), 3), round(float(emp_boot_sd[1]), 3)],
            "se_null_inj100_ra_dec": [round(float(emp_inj_sd[0]), 3), round(float(emp_inj_sd[1]), 3)],
            "adopted_internal_1sig_ra_dec": [round(sig_ra, 3), round(sig_dec, 3)],
            "internal_radial_3sig_UL_as": round(emp_ul3, 3),
            "red_chi2": fit_emp["red_chi2"],
            "neighbor_sub_plus50pct_r_as": round(emp_150_r, 3),
            "com_5x5_diff_minus_oot_r_as": round(float(np.hypot(*com_rel_sky)), 3),
            "null_inj_bias_as": [round(float(np.mean(inj_emp[:, 0])), 3), round(float(np.mean(inj_emp[:, 1])), 3)],
        },
        "core_3x3_gaussian_abs_wcs_diff_minus_gaia": {
            "dra_as": round(d3_dra, 3), "ddec_as": round(d3_ddec, 3), "r_as": round(d3_r, 3),
            "se_boot200_ra_dec": [round(float(g3_abs_sd[0]), 3), round(float(g3_abs_sd[1]), 3)],
            "red_chi2": round(g3_rchi2, 2),
            "clean_oot_vs_gaia_r_as": round(o3_r, 3),
            "rel_diff_minus_oot_3x3_as": [round(float(rel_3_sky[0]), 3), round(float(rel_3_sky[1]), 3)],
        },
        "forced_position_template_chi2": forced_tests,
        "stamp_stars": nb_rows,
    }


def main():
    t0 = time.time()
    mo = pd.read_parquet(REPO / "data/nss_multiple_orbits.parquet")
    orb = mo[(mo["source_id"] == SID) & (mo["solution_type"] == "OrbitalAlternativeMultiple")].iloc[0]
    field = pd.read_parquet(W9_CACHE / "gaia_dr3_field_10arcmin_tic134100174.parquet")
    field_2am = field[field["_r"] <= 135.0].copy()

    res = {
        "target_source_id": str(SID),
        "method_note": (
            "Bryson-style empirical shifted-template localization (differential: diff - clean_OOT; formal internal precision "
            "distinguished from absolute WCS accuracy) and separate 3x3 core Gaussian absolute WCS (diff - Gaia DR4). "
            "Forced-position 5x5/7x7 template tests explicitly evaluate the 2 primary neighbors (8.34\" catalog / ~8.58\" S9 / ~8.88\" S63 "
            "propagated G=18.67 star and 53.66\" G=14.89 bright neighbor); unresolved sub-arcsec blends require AO/spectroscopy."
        ),
        "omitted_8p34as_neighbor_included": NEIGH_8P34,
        "sectors": {},
    }
    for sec, t_mid, hw_in, oot_lo, oot_hi in [(9, 1559.51227, 0.15, 0.35, 1.40), (63, 3037.06027, 0.055, 0.16, 1.00)]:
        res["sectors"][f"sec{sec}"] = analyze_sector(
            sec, CACHE / f"tic134100174_s{sec:04d}_spoc_tp.fits", t_mid, hw_in, oot_lo, oot_hi,
            float(orb["ra"]), float(orb["dec"]), float(orb["pmra"]), float(orb["pmdec"]), field_2am,
        )

    # Retain clean ASAS-3 summary (explicitly NOT claiming Gaia 2014.998 as observational turn-on proof!)
    asas = pd.read_parquet(CACHE / "asas3_100038-4858.6.parquet")
    g = asas[asas["grade"].isin(["A", "B"])].copy()
    v = g["mag0"].to_numpy()
    ok = np.isfinite(v) & (v > 7) & (v < 14)
    g, v = g[ok], v[ok]
    med_v = float(np.median(v))
    mad_v = float(1.4826 * np.median(np.abs(v - med_v)))
    yrs = Time(g["hjd"].to_numpy(), format="jd").jyear
    res["pre2019_archival"] = {
        "asas3_100038_4858p6": {
            "n_grade_AB": int(len(g)), "n_total": int(len(asas)),
            "year_min": round(float(yrs.min()), 2), "year_max": round(float(yrs.max()), 2),
            "med_V": round(med_v, 4), "mad_V_mmag": round(mad_v * 1000.0, 2),
            "note": "Sparse archival consistency check (0/11 dips near linear primary phases; dynamical model places i_in=80.5-85.2 deg, b>=4.46 Rsun).",
        },
        "gaia_2014p998_retracted_note": "Exact 3-body propagation shows the Dec 2014 Gaia transit fell -11.51 hr before modeled conjunction (projected sep 4.44 Rsun; minimum sampled Gaia sep 3.64 Rsun); retracted as observational turn-on evidence.",
    }
    res["elapsed_s"] = round(time.time() - t0, 1)
    out_p = CACHE / "p2_diff_img_prf_and_asas.json"
    out_p.write_text(json.dumps(res, indent=2, allow_nan=False, default=str))
    print(f"\nSaved v3 Dual-Audit Fixed localization receipt to {out_p} ({res['elapsed_s']} s)")


if __name__ == "__main__":
    main()
