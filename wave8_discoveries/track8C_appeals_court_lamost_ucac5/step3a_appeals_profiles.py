#!/usr/bin/env python3
"""
Wave 8C Step 3A: Independent Bug-Free Joint Profile-Likelihood & 26-Year Astrometry + Archival RV Audit
for ALL FIVE Appeals-Court Targets:
  1. 3263540627968122368 (TYC 4716-874-1) — WITH BRAND-NEW 2021-11-09 LAMOST DR12 RV (+172.1 km/s!) + 2015 LAMOST + Tycho-2 + UCAC5!
  2. 1349343072157497984 (TYC 3100-1113-1) — WITH plate-calibrated 2013 LAMOST + Tycho-2 + UCAC5!
  3. 6043787441022451840 (TIC 67604637)    — WITH 1999.56 UCAC5 (±0.9 mas/yr!) breaking the partial-arc P degeneracy!
  4. 472003196296355712  (2M04253116+6036061) — WITH 2003.72 UCAC5 + APOGEE + LAMOST DR12 MRS + DR2/3/4 check!
  5. 5835855674761586304 (TIC 83268868)    — WITH 1998.36 UCAC5 + 656d vs 3.99d SB1 + calibrated ap_rvs M1=2.43 vs 1.57 audit!

Also performs direct 1D cross-correlation between 3263540627968122368's two LAMOST DR12 FITS spectra
(2021-11-09 ObsID 939310148 vs 2015-01-30 ObsID 307911001) to independently verify ΔRV(2021 - 2015)!
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[2]
W8C = ROOT / "code/wave8/track8C"
CACHE = W8C / "cache"
OUT_JSON = CACHE / "step3a_appeals_profiles.json"

AU_YR_TO_KMS = 4.740470463533349
J2017_5_FROM_J2010_DAYS = 2739.375
JD_J2010_0 = 2455197.5
JD_J2017_5 = 2457936.875


def solve_kepler(M: np.ndarray, e: float) -> np.ndarray:
    M = np.remainder(M + np.pi, 2.0 * np.pi) - np.pi
    E = M + e * np.sin(M) + 0.5 * e * e * np.sin(2.0 * M)
    for _ in range(12):
        f = E - e * np.sin(E) - M
        dE = f / np.maximum(1.0 - e * np.cos(E), 1e-8)
        E = E - dE
        if np.max(np.abs(dE)) < 1e-13:
            break
    return E


def orbit_xy_rv(t_yr, P, e, w1, tp_yr, inc, Om, M1, M2, plx_corr, alpha=1.0):
    """Exact orbital tangent-plane offsets (dra_star_mas, ddec_mas) and RV (km/s) at t_yr (yr since J2017.5)."""
    Mtot = M1 + M2
    a_tot = (Mtot * P * P) ** (1.0 / 3.0)
    a1 = a_tot * (M2 / Mtot)
    a0 = alpha * a1 * plx_corr

    cw, sw = math.cos(w1), math.sin(w1)
    cO, sO = math.cos(Om), math.sin(Om)
    ci, si = math.cos(inc), math.sin(inc)

    A = a0 * (cw * cO - sw * sO * ci)
    B = a0 * (cw * sO + sw * cO * ci)
    F = a0 * (-sw * cO - cw * sO * ci)
    G = a0 * (-sw * sO + cw * cO * ci)

    n = 2.0 * math.pi / P
    s1me2 = math.sqrt(max(1.0 - e * e, 1e-10))
    E = solve_kepler(n * (t_yr - tp_yr), e)
    X = np.cos(E) - e
    Y = s1me2 * np.sin(E)
    dra_star = B * X + G * Y
    ddec = A * X + F * Y
    nu = 2.0 * np.arctan2(math.sqrt(1.0 + e) * np.sin(0.5 * E), math.sqrt(1.0 - e) * np.cos(0.5 * E))
    K1 = (2.0 * math.pi * a1 * si / (P * s1me2)) * AU_YR_TO_KMS
    rv = K1 * (np.cos(nu + w1) + e * cw)
    return dra_star, ddec, rv, a0, K1


def cross_correlate_lamost_2021_vs_2015():
    """Directly cross-correlate 3263540627968122368's 2021-11-09 vs 2015-01-30 LAMOST DR12 FITS spectra!"""
    print("=== [0] Direct 1D Spectral Cross-Correlation: 3263540627968122368 LAMOST 2021 vs 2015 ===", flush=True)
    def load_lam(fn):
        with fits.open(CACHE / fn) as hdul:
            if len(hdul) > 1 and hdul[1].data is not None and "WAVELENGTH" in hdul[1].columns.names:
                w = np.asarray(hdul[1].data["WAVELENGTH"], dtype=float).ravel()
                f = np.asarray(hdul[1].data["FLUX"], dtype=float).ravel()
            else:
                d = hdul[0].data
                f = np.asarray(d[0], dtype=float)
                w = np.asarray(d[2], dtype=float)
        return w, f

    w21, f21 = load_lam("lamost_939310148_2021_11_09_MJD59527.fits")
    w15, f15 = load_lam("lamost_307911001_2015_01_30_MJD57052.fits")
    c_kms = 299792.458
    res = {}
    for band, wlo, whi in [("blue_4200_5500", 4200, 5500), ("red_6000_6800", 6000, 6800), ("ca_irt_8400_8750", 8400, 8750), ("full_4300_8750", 4300, 8750)]:
        # Log-wavelength uniform grid (5 km/s per pixel)
        logw = np.arange(math.log(wlo), math.log(whi), 5.0 / c_kms)
        wg = np.exp(logw)
        y21 = np.interp(wg, w21, f21)
        y15 = np.interp(wg, w15, f15)
        # Continuum-normalize via high-pass moving median (window ~ 200 pix = 1000 km/s)
        from scipy.ndimage import median_filter
        c21 = median_filter(y21, size=201)
        c15 = median_filter(y15, size=201)
        n21 = np.clip(y21 / np.maximum(c21, 1e-6) - 1.0, -0.8, 0.3)
        n15 = np.clip(y15 / np.maximum(c15, 1e-6) - 1.0, -0.8, 0.3)
        # Mask telluric O2 A/B bands (6860-6930, 7590-7690) and dichroic gap (5700-6050)
        good = (wg < 5680) | ((wg > 6060) & (wg < 6850)) | ((wg > 6940) & (wg < 7580)) | (wg > 7700)
        n21[~good] = 0.0
        n15[~good] = 0.0
        shifts = np.arange(-40, 41)  # +-200 km/s
        ccf = []
        for s in shifts:
            if s >= 0:
                a = n21[s:]
                b = n15[:len(n15) - s]
            else:
                a = n21[:len(n21) + s]
                b = n15[-s:]
            ccf.append(float(np.dot(a, b) / (np.linalg.norm(a) * np.linalg.norm(b) + 1e-12)))
        ccf = np.array(ccf)
        ip = int(np.argmax(ccf))
        # Parabolic sub-pixel peak
        if 1 <= ip < len(ccf) - 1:
            coeff = np.polyfit(shifts[ip - 1:ip + 2], ccf[ip - 1:ip + 2], 2)
            s_peak = -coeff[1] / (2.0 * coeff[0])
        else:
            s_peak = float(shifts[ip])
        dv = s_peak * 5.0  # positive s means n21 is shifted to LONGER wavelength than n15 => RV_2021 > RV_2015!
        res[band] = {"dv_2021_minus_2015_kms": round(float(dv), 2), "peak_ccf": round(float(ccf[ip]), 4)}
        print(f"  [{band:18s}] direct CCF ΔRV(2021 - 2015) = {dv:+6.2f} km/s (r_peak={ccf[ip]:.4f})", flush=True)
    return res


def load_target_data(sid: int, h_harvest: dict, cal2b: dict, cal2c: dict) -> dict:
    """Unified zero-trust loader for AL transits, Gaia DR4 RVs, archival RVs, and long-baseline astrometry (Tycho-2 + UCAC5)."""
    gs_df = pd.read_parquet(CACHE / "esa_dr4_gaia_source.parquet").set_index("source_id")
    gs = gs_df.loc[sid]
    plx_bias = float(gs["tentative_parallax_bias"]) if pd.notna(gs["tentative_parallax_bias"]) else 0.0

    # 1. Load raw Gaia DR4 AL astrometry
    if sid in (3263540627968122368, 1349343072157497984):
        ast = pd.read_parquet(ROOT / f"code/wave7/track7A/cache/elite18_epochs/per_source/{sid}_ast_transits.parquet")
        ra0, dec0 = float(ast["ra0"].iloc[0]), float(ast["dec0"].iloc[0])
        ast = ast[
            np.isfinite(ast["centroid_pos_al_mean"])
            & np.isfinite(ast["centroid_pos_al_err"])
            & np.isfinite(ast["obs_time_bary_days"])
            & np.isfinite(ast["scan_pos_angle_mean_rad"])
            & (ast["n_ccd_used_agis"] > 0)
            & (~ast["multipeak"])
            & (~ast["blended"])
        ].copy()
        ta = (ast["obs_time_bary_days"].to_numpy() - J2017_5_FROM_J2010_DAYS) / 365.25
        psi = ast["scan_pos_angle_mean_rad"].to_numpy()
        sp, cp = np.sin(psi), np.cos(psi)
        pial = ast["parallax_factor_al"].to_numpy()
        y = ast["centroid_pos_al_mean"].to_numpy()
        ey = np.maximum(ast["centroid_pos_al_err"].to_numpy(), 0.030)
    elif sid == 472003196296355712:
        ea_raw = pd.read_parquet(ROOT / "code/agy_beta/orbits/elite18_cache/472003196296355712/epoch_astro_full.parquet")
        ra0, dec0 = float(ea_raw["ra0"].iloc[0]), float(ea_raw["dec0"].iloc[0])
        ts, ws, wes, psis, pfs = [], [], [], [], []
        for _, r in ea_raw.iterrows():
            if r.get("multipeak") == True or r.get("blended") == True:
                continue
            al = np.array(r["centroid_pos_al"], dtype=float)
            ale = np.array(r["centroid_pos_error_al"], dtype=float)
            tc = np.array(r["obs_time_tcb"], dtype=float)
            pa = np.array(r["scan_pos_angle"], dtype=float)
            used = np.array(r["used_by_agis_al"], dtype=bool)
            m = used & np.isfinite(al) & np.isfinite(ale) & (ale > 0) & np.isfinite(pa)
            if m.sum() == 0:
                continue
            # 4-sigma MAD CCD clip
            if m.sum() >= 4:
                med = np.median(al[m])
                mad = 1.4826 * np.median(np.abs(al[m] - med))
                m = m & (np.abs(al - med) <= max(4.0 * mad, 0.30))
            wt = 1.0 / (ale[m] ** 2)
            t_bjd = JD_J2010_0 + (np.mean(tc[m]) + float(r["obs_time_bary_corr"])) / 86400e9
            ts.append((t_bjd - JD_J2017_5) / 365.25)
            ws.append(np.sum(al[m] * wt) / np.sum(wt))
            wes.append(max(1.0 / math.sqrt(np.sum(wt)), 0.025))
            psis.append(math.radians(float(np.mean(pa[m]))))
            pfs.append(float(r["parallax_factor_al"]))
        ta, y, ey, psi, pial = map(np.array, (ts, ws, wes, psis, pfs))
        sp, cp = np.sin(psi), np.cos(psi)
    elif sid in (5835855674761586304, 6043787441022451840):
        p_ea = (
            ROOT / "code/wave6/trackB/cache/5835855674761586304/epoch_astro.parquet"
            if sid == 5835855674761586304
            else ROOT / "code/wave7/track7C/cache/6043787441022451840/epoch_astro.parquet"
        )
        ea_raw = pd.read_parquet(p_ea)
        ra0, dec0 = float(gs["ra"]), float(gs["dec"])
        ts, ws, wes, psis, pfs = [], [], [], [], []
        for _, r in ea_raw.iterrows():
            if ("multipeak" in r and r["multipeak"] == True) or ("blended" in r and r["blended"] == True):
                continue
            al = np.array(r["centroid_pos_al"], dtype=float)
            ale = np.array(r["centroid_pos_error_al"], dtype=float)
            tc = np.array(r["obs_time_tcb"], dtype=float)
            pa = np.array(r["scan_pos_angle"], dtype=float)
            used = np.array(r["used_by_agis_al"], dtype=bool)
            m = used & np.isfinite(al) & np.isfinite(ale) & (ale > 0) & np.isfinite(pa)
            if m.sum() == 0:
                continue
            if m.sum() >= 4:
                med = np.median(al[m])
                mad = 1.4826 * np.median(np.abs(al[m] - med))
                m = m & (np.abs(al - med) <= max(4.0 * mad, 0.30))
            wt = 1.0 / (ale[m] ** 2)
            t_bjd = JD_J2010_0 + (np.mean(tc[m]) + float(r["obs_time_bary_corr"])) / 86400e9
            ts.append((t_bjd - JD_J2017_5) / 365.25)
            ws.append(np.sum(al[m] * wt) / np.sum(wt))
            wes.append(max(1.0 / math.sqrt(np.sum(wt)), 0.025))
            psis.append(math.radians(float(np.mean(pa[m]))))
            pfs.append(float(r["parallax_factor_al"]))
        ta, y, ey, psi, pial = map(np.array, (ts, ws, wes, psis, pfs))
        sp, cp = np.sin(psi), np.cos(psi)
    else:
        raise ValueError(sid)

    # 2. Load raw Gaia DR4 RVs
    if sid in (3263540627968122368, 1349343072157497984):
        rv_df = pd.read_parquet(ROOT / f"code/wave7/track7A/cache/elite18_epochs/per_source/{sid}_rv.parquet")
        good = (rv_df["rv_validity_flag"] == True) & np.isfinite(rv_df["radial_velocity"]) & (rv_df["rv_outlier_probability"].fillna(0) < 0.25) & (rv_df["radial_velocity_error"] < 15.0)
        rv_df = rv_df[good].sort_values("obs_time_rv")
        t_rv_gaia = (rv_df["obs_time_rv"].to_numpy() - J2017_5_FROM_J2010_DAYS) / 365.25
        v_rv_gaia = rv_df["radial_velocity"].to_numpy()
        e_rv_gaia = np.hypot(rv_df["radial_velocity_error"].to_numpy(), 0.30)
    elif sid == 472003196296355712:
        rv_df = pd.read_parquet(ROOT / "code/agy_beta/orbits/elite18_cache/472003196296355712/rvs_single.parquet")
        rv_df = rv_df[rv_df["radial_velocity"].notna() & (rv_df["radial_velocity"].abs() < 400) & (rv_df["radial_velocity_error"].fillna(999) < 30)].sort_values("obs_time_rv")
        t_rv_gaia = (rv_df["obs_time_rv"].to_numpy() - J2017_5_FROM_J2010_DAYS) / 365.25
        v_rv_gaia = rv_df["radial_velocity"].to_numpy()
        e_rv_gaia = np.hypot(rv_df["radial_velocity_error"].to_numpy(), 0.30)
    elif sid == 5835855674761586304:
        rv_df = pd.read_parquet(ROOT / "code/wave6/trackB/cache/5835855674761586304/rvs_single.parquet")
        rv_df = rv_df[(rv_df["rv_validity_flag"] == True) & (rv_df["rv_outlier_probability"].fillna(0) < 0.25)].sort_values("obs_time_rv")
        t_rv_gaia = (rv_df["obs_time_rv"].to_numpy() - J2017_5_FROM_J2010_DAYS) / 365.25
        v_rv_gaia = rv_df["radial_velocity"].to_numpy()
        e_rv_gaia = np.hypot(rv_df["radial_velocity_error"].to_numpy(), 0.30)
    elif sid == 6043787441022451840:
        rv_df = pd.read_parquet(ROOT / "code/wave7/track7C/cache/6043787441022451840/epoch_rv.parquet")
        rv_df = rv_df[(rv_df["rv_validity_flag"] == True) & (rv_df["rv_outlier_probability"].fillna(0) < 0.25)].sort_values("obs_time_rv")
        t_rv_gaia = (rv_df["obs_time_rv"].to_numpy() - J2017_5_FROM_J2010_DAYS) / 365.25
        v_rv_gaia = rv_df["radial_velocity"].to_numpy()
        e_rv_gaia = np.hypot(rv_df["radial_velocity_error"].to_numpy(), 0.30)

    # 3. Empirically calibrated Archival RVs (with exact plate-specific zero-point offsets!)
    archival_rvs = []
    if sid == 3263540627968122368:
        # Epoch 1: 2015-01-30 (ObsID 307911001, MJD 57052, spid=11)
        # Plate ZP: +2.523 +- 0.435 (spid=11, std=2.85), raw cz = +153.34 +- 2.06
        t1 = (57052.488 + 2400000.5 - JD_J2017_5) / 365.25
        archival_rvs.append({
            "tag": "LAMOST_2015", "t_yr": t1, "yr": 2017.5 + t1,
            "rv_raw": 153.34, "zp_applied": 2.523, "rv_gaia": 153.34 + 2.523,
            "err_tight": math.hypot(2.06, 2.85),  # 3.52 km/s
            "err_cons": math.hypot(2.06, 3.50),   # 4.06 km/s
        })
        # Epoch 2 (BOMBSHELL!): 2021-11-09 (ObsID 939310148, MJD 59527, spid=10, SNR_i=258!)
        # Plate ZP: +7.565 +- 0.309 (spid=10, std=1.88), full plate +7.082 +- 0.234 (std=2.02)
        # Use conservative mean of spid10 & full plate: +7.32 +- 0.35, scatter 2.02 km/s!
        t2 = (59527.706 + 2400000.5 - JD_J2017_5) / 365.25
        archival_rvs.append({
            "tag": "LAMOST_2021", "t_yr": t2, "yr": 2017.5 + t2,
            "rv_raw": 164.74, "zp_applied": 7.32, "rv_gaia": 164.74 + 7.32,
            "err_tight": math.hypot(2.02, 0.50),  # 2.08 km/s (empirical spid10 scatter = 1.88 km/s!)
            "err_cons": math.hypot(3.51, 2.02),   # 4.05 km/s (pipeline e_rv + empirical scatter)
        })
    elif sid == 1349343072157497984:
        # Epoch 1: 2013-05-22 (ObsID 154716013, MJD 56434, spid=16, SNR_i=255)
        # Plate ZP: +2.837 +- 0.561 (spid=16, std=3.18), full plate +3.689 +- 0.403 (std=3.80)
        t1 = (56434.5 + 2400000.5 - JD_J2017_5) / 365.25
        archival_rvs.append({
            "tag": "LAMOST_2013", "t_yr": t1, "yr": 2017.5 + t1,
            "rv_raw": -15.23, "zp_applied": 3.26, "rv_gaia": -15.23 + 3.26,
            "err_tight": math.hypot(3.18, 0.56),  # 3.23 km/s
            "err_cons": math.hypot(3.40, 3.18),   # 4.66 km/s
        })
    elif sid == 472003196296355712:
        # 3 APOGEE DR17 + 1 LAMOST DR12 MRS (2021-12-15, rv_lasp0 = +14.66 +- 0.58, rv_br0 = +15.52 +- 1.35)
        ap = pd.read_parquet(ROOT / "code/agy_beta/orbits/final9_apstar_visits.parquet")
        for _, r in ap[ap["gaia_source_id"] == sid].iterrows():
            tj = (float(r["jd"]) - JD_J2017_5) / 365.25
            archival_rvs.append({
                "tag": "APOGEE_DR17", "t_yr": tj, "yr": 2017.5 + tj,
                "rv_raw": float(r["vrad"]), "zp_applied": 0.0, "rv_gaia": float(r["vrad"]),
                "err_tight": math.hypot(float(r["vrad_err"]), 0.30),
                "err_cons": math.hypot(float(r["vrad_err"]), 0.50),
            })
        t_mrs = (59563.5 + 2400000.5 - JD_J2017_5) / 365.25
        archival_rvs.append({
            "tag": "LAMOST_MRS_2021", "t_yr": t_mrs, "yr": 2017.5 + t_mrs,
            "rv_raw": 14.66, "zp_applied": 0.0, "rv_gaia": 14.66,
            "err_tight": 1.00, "err_cons": 1.50,
        })

    # 4. Exact Long-Baseline Astrometry Constraints (Tycho-2 observed epoch ~1991.6 + UCAC5 observed epoch ~1998-2003)
    vz = h_harvest["vizier"][str(sid)]
    cosd0 = math.cos(math.radians(dec0))
    ext_ast = {"tyc2": None, "ucac5": None}

    if "tyc2" in vz and isinstance(vz["tyc2"], list) and len(vz["tyc2"]) > 0:
        t0 = vz["tyc2"][0]
        ra_t = float(t0["RA(ICRS)"])
        de_t = float(t0["DE(ICRS)"])
        t_ra = (1990.0 + float(t0["EpRA-1990"])) - 2017.5
        t_de = (1990.0 + float(t0["EpDE-1990"])) - 2017.5
        e_ra = float(t0["e_RAdeg"])
        e_de = float(t0["e_DEdeg"])
        # Tangent-plane offset of Tycho-2 relative to DR4 (ra0, dec0) in mas!
        x_t = (ra_t - ra0) * cosd0 * 3.6e6
        y_t = (de_t - dec0) * 3.6e6
        # Apply empirical local bias (tiny ~0.0-0.25 mas/yr) if available
        cal_t = cal2b["astrometry_local_calibration"].get(str(sid), {}).get("tyc2", {})
        z_scale_r = max(1.0, float(cal_t.get("z_mad_ra", 1.0)))
        z_scale_d = max(1.0, float(cal_t.get("z_mad_de", 1.0)))
        ext_ast["tyc2"] = {
            "t_ra": t_ra, "t_de": t_de, "ep_ra": 2017.5 + t_ra, "ep_de": 2017.5 + t_de,
            "x_mas": x_t, "y_mas": y_t,
            "ex_mas": e_ra * z_scale_r, "ey_mas": e_de * z_scale_d,
            "pm_tg_ra": -x_t / (-t_ra), "pm_tg_de": -y_t / (-t_de),
            "e_pm_tg_ra": (e_ra * z_scale_r) / (-t_ra), "e_pm_tg_de": (e_de * z_scale_d) / (-t_de),
        }

    if "ucac5" in vz and isinstance(vz["ucac5"], list) and len(vz["ucac5"]) > 0:
        # Pick closest match (_r minimal)
        u0 = sorted(vz["ucac5"], key=lambda r: float(r.get("_r", 99)))[0]
        ep_u = float(u0["EPucac"])
        dt_u_g1 = 2015.0 - ep_u
        ra_g1 = float(u0["RAgaia"])
        de_g1 = float(u0["DEgaia"])
        pmr_u5 = float(u0["pmRA"])
        pmd_u5 = float(u0["pmDE"])
        epmr_u5 = float(u0["e_pmRA"])
        epmd_u5 = float(u0["e_pmDE"])
        # Exact original UCAC CCD position at epoch EPucac:
        ra_u = ra_g1 - pmr_u5 * dt_u_g1 / (3.6e6 * cosd0)
        de_u = de_g1 - pmd_u5 * dt_u_g1 / 3.6e6
        t_u = ep_u - 2017.5
        x_u = (ra_u - ra0) * cosd0 * 3.6e6
        y_u = (de_u - dec0) * 3.6e6
        # Local single-star empirical bias & scatter
        cal_u = cal2b["astrometry_local_calibration"].get(str(sid), {}).get("ucac5", {})
        if sid == 5835855674761586304 and isinstance(cal2c.get("ucac5_5835"), dict):
            cal_u = {
                "med_bias_pmra_masyr": cal2c["ucac5_5835"]["bias_pmra"],
                "med_bias_pmdec_masyr": cal2c["ucac5_5835"]["bias_pmdec"],
                "mad_pmra_masyr": cal2c["ucac5_5835"]["mad_pmra"],
                "mad_pmdec_masyr": cal2c["ucac5_5835"]["mad_pmdec"],
            }
        bias_r = float(cal_u.get("med_bias_pmra_masyr", 0.0))
        bias_d = float(cal_u.get("med_bias_pmdec_masyr", 0.0))
        # Recall bias = pm_u5_dr4 - pm_dr4 = (-x_u/(-t_u)) - pm_dr4 => x_u_corr = x_u + bias * (-t_u)
        x_u_corr = x_u + bias_r * (-t_u)
        y_u_corr = y_u + bias_d * (-t_u)
        # Conservative error: max(formal UCAC5 pos err, empirical MAD * (-t_u)), plus 3 mas reconstruction floor
        ex_u = math.hypot(max(epmr_u5 * dt_u_g1, float(cal_u.get("mad_pmra_masyr", 0.9)) * (-t_u)), 3.0)
        ey_u = math.hypot(max(epmd_u5 * dt_u_g1, float(cal_u.get("mad_pmdec_masyr", 0.9)) * (-t_u)), 3.0)
        ext_ast["ucac5"] = {
            "t_u": t_u, "ep_u": ep_u,
            "x_mas_raw": x_u, "y_mas_raw": y_u,
            "x_mas_biascorr": x_u_corr, "y_mas_biascorr": y_u_corr,
            "ex_mas": ex_u, "ey_mas": ey_u,
            "pm_u5_dr4_raw": [-x_u / (-t_u), -y_u / (-t_u)],
            "pm_u5_dr4_biascorr": [-x_u_corr / (-t_u), -y_u_corr / (-t_u)],
            "e_pm_u5_dr4": [ex_u / (-t_u), ey_u / (-t_u)],
            "local_bias_masyr": [bias_r, bias_d],
        }

    return {
        "sid": sid, "ra0": ra0, "dec0": dec0, "plx_bias": plx_bias,
        "ta": ta, "sp": sp, "cp": cp, "pial": pial, "y": y, "ey": ey,
        "t_rv_gaia": t_rv_gaia, "v_rv_gaia": v_rv_gaia, "e_rv_gaia": e_rv_gaia,
        "archival_rvs": archival_rvs, "ext_ast": ext_ast,
    }


def eval_joint_chi2(
    data: dict,
    P: float, e: float, w1: float, phi_p: float, inc: float, Om: float,
    M1: float, M2: float, alpha: float = 1.0,
    use_tyc2: bool = False, use_ucac5: bool = False,
    archival_rv_mode: str = "none",  # "none", "all_tight", "all_cons", "no_2021"
    ucac5_biascorr: bool = True,
    return_details: bool = False,
):
    """Exact joint AL + external astrometry + RV chi2 with linear marginalization of (da0, dd0, pmra, pmdec, plx_raw, gamma)."""
    if not (0.5 < P < 150.0 and 0.001 <= e <= 0.94 and 0.02 <= inc <= math.pi - 0.02 and 0.05 < M2 < 25.0):
        return (1e18, None) if return_details else 1e18
    # Wrap phi_p strictly into [-0.5, 0.5]
    phi_p = ((phi_p + 0.5) % 1.0) - 0.5
    tp_yr = phi_p * P

    # Build combined RV vector
    t_r = data["t_rv_gaia"].copy()
    v_r = data["v_rv_gaia"].copy()
    e_r = data["e_rv_gaia"].copy()
    if archival_rv_mode != "none":
        for ar in data["archival_rvs"]:
            if archival_rv_mode == "no_2021" and "2021" in ar["tag"]:
                continue
            t_r = np.append(t_r, ar["t_yr"])
            v_r = np.append(v_r, ar["rv_gaia"])
            e_r = np.append(e_r, ar["err_tight"] if archival_rv_mode == "all_tight" else ar["err_cons"])

    # Build astrometric linear design matrix M5 = [sin(psi), cos(psi), t*sin(psi), t*cos(psi), pial]
    ta, sp, cp, pial, y, ey = data["ta"], data["sp"], data["cp"], data["pial"], data["y"], data["ey"]
    M5_rows = [np.column_stack([sp, cp, ta * sp, ta * cp, pial])]
    y_rows = [y]
    ey_rows = [ey]
    ext_t = []
    ext_comp = []  # 'ra' or 'de'

    if use_tyc2 and data["ext_ast"]["tyc2"] is not None:
        t2 = data["ext_ast"]["tyc2"]
        M5_rows.append(np.array([[1.0, 0.0, t2["t_ra"], 0.0, 0.0], [0.0, 1.0, 0.0, t2["t_de"], 0.0]]))
        y_rows.append(np.array([t2["x_mas"], t2["y_mas"]]))
        ey_rows.append(np.array([t2["ex_mas"], t2["ey_mas"]]))
        ext_t.extend([t2["t_ra"], t2["t_de"]])
        ext_comp.extend(["ra", "de"])

    if use_ucac5 and data["ext_ast"]["ucac5"] is not None:
        u5 = data["ext_ast"]["ucac5"]
        M5_rows.append(np.array([[1.0, 0.0, u5["t_u"], 0.0, 0.0], [0.0, 1.0, 0.0, u5["t_u"], 0.0]]))
        xk = "x_mas_biascorr" if ucac5_biascorr else "x_mas_raw"
        yk = "y_mas_biascorr" if ucac5_biascorr else "y_mas_raw"
        y_rows.append(np.array([u5[xk], u5[yk]]))
        ey_rows.append(np.array([u5["ex_mas"], u5["ey_mas"]]))
        ext_t.extend([u5["t_u"], u5["t_u"]])
        ext_comp.extend(["ra", "de"])

    M5 = np.vstack(M5_rows)
    y_all = np.concatenate(y_rows)
    ey_all = np.concatenate(ey_rows)
    W = 1.0 / (ey_all ** 2)

    # Exact linear parallax profiling:
    # Because a0 = alpha * a1 * (plx_raw - plx_bias) is strictly linear in plx_raw,
    # y_model = M5[:, :4] @ b4 + plx_raw * (pial + o) - plx_bias * o
    # => y_eff = y_all + plx_bias * o_all,  M5_eff[:, 4] = M5[:, 4] + o_all
    # yields the exact simultaneous linear MLE over (da0, dd0, pmra, pmdec, plx_raw) with ZERO fixed-point bias!
    dra_a1, ddec_a1, _, a0_unit, K1 = orbit_xy_rv(ta, P, e, w1, tp_yr, inc, Om, M1, M2, 1.0, alpha=alpha)
    o_vec = [dra_a1 * sp + ddec_a1 * cp]
    if ext_t:
        dra_e1, ddec_e1, _, _, _ = orbit_xy_rv(np.array(ext_t), P, e, w1, tp_yr, inc, Om, M1, M2, 1.0, alpha=alpha)
        o_e = np.array([dra_e1[i] if ext_comp[i] == "ra" else ddec_e1[i] for i in range(len(ext_t))])
        o_vec.append(o_e)
    o_all = np.concatenate(o_vec)

    M5_eff = M5.copy()
    M5_eff[:, 4] = M5_eff[:, 4] + o_all
    y_eff = y_all + data["plx_bias"] * o_all
    A_mat = (M5_eff.T * W) @ M5_eff
    try:
        b5 = np.linalg.solve(A_mat, (M5_eff.T * W) @ y_eff)
    except np.linalg.LinAlgError:
        return (1e18, None) if return_details else 1e18
    plx_raw = float(b5[4])
    plx_corr = plx_raw - data["plx_bias"]
    if plx_corr <= 0.05:
        return (1e18, None) if return_details else 1e18

    res_ast = y_eff - M5_eff @ b5
    chi2_al = float(np.sum((res_ast[:len(ta)] / ey) ** 2))
    chi2_ext = float(np.sum((res_ast[len(ta):] / ey_all[len(ta):]) ** 2)) if len(ext_t) > 0 else 0.0
    a0 = a0_unit * plx_corr

    # Exact RV chi2 (analytical gamma marginalization)
    _, _, rv_orb, _, K1 = orbit_xy_rv(t_r, P, e, w1, tp_yr, inc, Om, M1, M2, plx_corr, alpha=alpha)
    wr = 1.0 / (e_r ** 2)
    gamma = float(np.sum(wr * (v_r - rv_orb)) / np.sum(wr))
    res_rv = v_r - (gamma + rv_orb)
    chi2_rv = float(np.sum(wr * res_rv * res_rv))
    chi2_tot = chi2_al + chi2_ext + chi2_rv

    if not return_details:
        return chi2_tot

    return chi2_tot, {
        "chi2_tot": round(chi2_tot, 3),
        "chi2_al": round(chi2_al, 3),
        "chi2_ext": round(chi2_ext, 3),
        "chi2_rv": round(chi2_rv, 3),
        "al_rms_uas": round(float(np.std(res_ast[:len(ta)]) * 1000.0), 2),
        "rv_rms_kms": round(float(np.std(res_rv)), 3),
        "P_yr": round(float(P), 4), "P_d": round(float(P * 365.25), 2),
        "e": round(float(e), 4),
        "w1_deg": round(math.degrees(w1) % 360.0, 2),
        "phi_p": round(float(phi_p), 4),
        "inc_deg": round(math.degrees(inc), 2),
        "Om_deg": round(math.degrees(Om) % 360.0, 2),
        "M1": round(float(M1), 3), "M2": round(float(M2), 4),
        "a0_mas": round(float(a0), 4), "K1_kms": round(float(K1), 3),
        "plx_raw": round(float(plx_raw), 4), "plx_corr": round(float(plx_raw - data["plx_bias"]), 4),
        "pm_bary": [round(float(b5[2]), 3), round(float(b5[3]), 3)],
        "gamma_kms": round(gamma, 3),
        "b5": [round(float(v), 4) for v in b5],
        "ext_res_mas": [round(float(v), 2) for v in res_ast[len(ta):]],
        "rv_archival_res": [round(float(v), 2) for v in res_rv[len(data["t_rv_gaia"]):]],
    }


def optimize_orbit(data, M1, fixed_P=None, fixed_M2=None, alpha=1.0,
                   use_tyc2=False, use_ucac5=False, archival_rv_mode="none",
                   seed_x=None, n_starts=6, extra_seeds=None):
    """Multi-start Powell + Nelder-Mead continuous optimization (periodic phi_p, zero wall bugs)."""
    def unpack(x):
        i = 0
        P = fixed_P if fixed_P is not None else math.exp(x[i]); i += (0 if fixed_P is not None else 1)
        e = x[i]; w1 = x[i + 1]; phi_p = x[i + 2]; inc = x[i + 3]; Om = x[i + 4]; i += 5
        M2 = fixed_M2 if fixed_M2 is not None else math.exp(x[i])
        return P, e, w1, phi_p, inc, Om, M2

    def pack(P, e, w1, phi_p, inc, Om, M2):
        arr = []
        if fixed_P is None: arr.append(math.log(P))
        arr.extend([e, w1, phi_p, inc, Om])
        if fixed_M2 is None: arr.append(math.log(M2))
        return np.array(arr, dtype=float)

    def obj(x):
        P, e, w1, phi_p, inc, Om, M2 = unpack(x)
        return eval_joint_chi2(data, P, e, w1, phi_p, inc, Om, M1, M2, alpha=alpha,
                               use_tyc2=use_tyc2, use_ucac5=use_ucac5, archival_rv_mode=archival_rv_mode)

    starts = []
    if seed_x is not None:
        starts.append(pack(*seed_x))
    if extra_seeds:
        for sx in extra_seeds:
            if sx is not None:
                starts.append(pack(*sx))
    rng = np.random.default_rng(42 + int(data["sid"] % 10000) + int(round(M1 * 100)))
    for k in range(n_starts):
        P0 = fixed_P if fixed_P is not None else float(np.exp(rng.uniform(math.log(5.0), math.log(16.0))))
        e0 = float(rng.uniform(0.05, 0.70))
        w0 = float(rng.uniform(-math.pi, math.pi))
        ph0 = float(rng.uniform(-0.5, 0.5))
        i0 = float(rng.uniform(0.3, math.pi - 0.3))
        O0 = float(rng.uniform(-math.pi, math.pi))
        M20 = fixed_M2 if fixed_M2 is not None else float(rng.uniform(0.9, 2.8))
        starts.append(pack(P0, e0, w0, ph0, i0, O0, M20))

    best_val = 1e18
    best_x = None
    for x0 in starts:
        r1 = minimize(obj, x0, method="Powell", options={"maxiter": 1600, "ftol": 1e-4, "xtol": 5e-4})
        if r1.fun < best_val:
            best_val = r1.fun
            best_x = r1.x
    r2 = minimize(obj, best_x, method="Nelder-Mead", options={"maxiter": 2000, "fatol": 1e-5, "xatol": 1e-4})
    if r2.fun < best_val:
        best_val = r2.fun
        best_x = r2.x
    params = unpack(best_x)
    _, det = eval_joint_chi2(data, params[0], params[1], params[2], params[3], params[4], params[5],
                             M1, params[6], alpha=alpha,
                             use_tyc2=use_tyc2, use_ucac5=use_ucac5, archival_rv_mode=archival_rv_mode,
                             return_details=True)
    return best_val, params, det


def continuation_profile_M2(data, M1, m2_grid, global_params, use_tyc2, use_ucac5, archival_rv_mode, alpha_fn=None):
    """Smooth continuation-seeded profile-likelihood scan over fixed M2 from global minimum outward."""
    m2_best = global_params[6]
    i0 = int(np.argmin(np.abs(np.array(m2_grid) - m2_best)))
    results = {}

    def run_idx(idx, seed):
        m2 = float(m2_grid[idx])
        alpha = float(alpha_fn(m2)) if alpha_fn is not None else 1.0
        s = (seed[0], seed[1], seed[2], seed[3], seed[4], seed[5], m2)
        val, par, det = optimize_orbit(data, M1, fixed_M2=m2, alpha=alpha,
                                       use_tyc2=use_tyc2, use_ucac5=use_ucac5,
                                       archival_rv_mode=archival_rv_mode,
                                       seed_x=s, n_starts=1)
        results[idx] = (val, par, det)
        return par

    seed = run_idx(i0, global_params)
    cur = seed
    for idx in range(i0 - 1, -1, -1):
        cur = run_idx(idx, cur)
    cur = seed
    for idx in range(i0 + 1, len(m2_grid)):
        cur = run_idx(idx, cur)

    # Reverse pass from both ends to crush any hiccup
    for idx in range(len(m2_grid) - 2, -1, -1):
        if results[idx][0] > results[idx + 1][0] + 0.5:
            m2 = float(m2_grid[idx])
            alpha = float(alpha_fn(m2)) if alpha_fn is not None else 1.0
            s = (results[idx + 1][1][0], results[idx + 1][1][1], results[idx + 1][1][2],
                 results[idx + 1][1][3], results[idx + 1][1][4], results[idx + 1][1][5], m2)
            val, par, det = optimize_orbit(data, M1, fixed_M2=m2, alpha=alpha,
                                           use_tyc2=use_tyc2, use_ucac5=use_ucac5,
                                           archival_rv_mode=archival_rv_mode,
                                           seed_x=s, n_starts=0)
            if val < results[idx][0]:
                results[idx] = (val, par, det)
    for idx in range(1, len(m2_grid)):
        if results[idx][0] > results[idx - 1][0] + 0.5:
            m2 = float(m2_grid[idx])
            alpha = float(alpha_fn(m2)) if alpha_fn is not None else 1.0
            s = (results[idx - 1][1][0], results[idx - 1][1][1], results[idx - 1][1][2],
                 results[idx - 1][1][3], results[idx - 1][1][4], results[idx - 1][1][5], m2)
            val, par, det = optimize_orbit(data, M1, fixed_M2=m2, alpha=alpha,
                                           use_tyc2=use_tyc2, use_ucac5=use_ucac5,
                                           archival_rv_mode=archival_rv_mode,
                                           seed_x=s, n_starts=0)
            if val < results[idx][0]:
                results[idx] = (val, par, det)

    chi2s = [results[i][0] for i in range(len(m2_grid))]
    cmin = min(chi2s)
    # Exact continuous root-finding (brentq) for 2-sigma (dchi2=4) and 3-sigma (dchi2=9) crossings!
    from scipy.optimize import brentq
    def find_bound(dchi_thresh, side="low"):
        imin = int(np.argmin(chi2s))
        if side == "low":
            for i in range(imin, 0, -1):
                dc_hi = chi2s[i] - cmin
                dc_lo = chi2s[i - 1] - cmin
                if dc_lo >= dchi_thresh >= dc_hi:
                    cur = [results[i][1]]
                    def f_root(m2_val):
                        alp = float(alpha_fn(m2_val)) if alpha_fn is not None else 1.0
                        s_in = (cur[0][0], cur[0][1], cur[0][2], cur[0][3], cur[0][4], cur[0][5], m2_val)
                        cv, pr, _ = optimize_orbit(data, M1, fixed_M2=m2_val, alpha=alp,
                                                   use_tyc2=use_tyc2, use_ucac5=use_ucac5,
                                                   archival_rv_mode=archival_rv_mode,
                                                   seed_x=s_in, n_starts=0)
                        cur[0] = pr
                        return (cv - cmin) - dchi_thresh
                    try:
                        return round(float(brentq(f_root, float(m2_grid[i - 1]), float(m2_grid[i]), xtol=2e-4)), 4)
                    except Exception:
                        frac = (dchi_thresh - dc_hi) / max(dc_lo - dc_hi, 1e-9)
                        return round(m2_grid[i] - frac * (m2_grid[i] - m2_grid[i - 1]), 4)
            return None
        else:
            for i in range(imin, len(m2_grid) - 1):
                dc_lo = chi2s[i] - cmin
                dc_hi = chi2s[i + 1] - cmin
                if dc_hi >= dchi_thresh >= dc_lo:
                    cur = [results[i][1]]
                    def f_root(m2_val):
                        alp = float(alpha_fn(m2_val)) if alpha_fn is not None else 1.0
                        s_in = (cur[0][0], cur[0][1], cur[0][2], cur[0][3], cur[0][4], cur[0][5], m2_val)
                        cv, pr, _ = optimize_orbit(data, M1, fixed_M2=m2_val, alpha=alp,
                                                   use_tyc2=use_tyc2, use_ucac5=use_ucac5,
                                                   archival_rv_mode=archival_rv_mode,
                                                   seed_x=s_in, n_starts=0)
                        cur[0] = pr
                        return (cv - cmin) - dchi_thresh
                    try:
                        return round(float(brentq(f_root, float(m2_grid[i]), float(m2_grid[i + 1]), xtol=2e-4)), 4)
                    except Exception:
                        frac = (dchi_thresh - dc_lo) / max(dc_hi - dc_lo, 1e-9)
                        return round(m2_grid[i] + frac * (m2_grid[i + 1] - m2_grid[i]), 4)
            return None

    return {
        "chi2_min": round(cmin, 3),
        "M2_low_2sig": find_bound(4.0, "low"),
        "M2_low_3sig": find_bound(9.0, "low"),
        "M2_high_2sig": find_bound(4.0, "high"),
        "M2_high_3sig": find_bound(9.0, "high"),
        "grid": [
            {
                "M2": round(float(m2_grid[i]), 3),
                "chi2": round(float(results[i][0]), 3),
                "dchi2": round(float(results[i][0] - cmin), 3),
                "P_yr": results[i][2]["P_yr"],
                "e": results[i][2]["e"],
                "inc_deg": results[i][2]["inc_deg"],
                "K1_kms": results[i][2]["K1_kms"],
                "pm_bary": results[i][2]["pm_bary"],
                "chi2_al": results[i][2]["chi2_al"],
                "chi2_ext": results[i][2]["chi2_ext"],
                "chi2_rv": results[i][2]["chi2_rv"],
            }
            for i in range(len(m2_grid))
        ],
    }


def run_target_1(h, cal2b, cal2c):
    d1 = load_target_data(3263540627968122368, h, cal2b, cal2c)
    t1_out = {"ext_ast": d1["ext_ast"], "archival_rvs": d1["archival_rvs"], "modes": {}}
    m2_grid_1 = [0.80, 0.90, 1.00, 1.10, 1.20, 1.30, 1.40, 1.50, 1.60, 1.75, 1.90, 2.10, 2.40, 2.80, 3.20]
    best_par_prev = (8.94, 0.408, 0.5, 0.1, 1.11, 1.5, 1.66)
    best_par_2021 = None
    for mode_name, use_t2, use_u5, rv_mode in [
        ("A_DR4_only",                 False, False, "none"),
        ("B_DR4_Tyc2",                 True,  False, "none"),
        ("C_DR4_Tyc2_UCAC5",           True,  True,  "none"),
        ("D_DR4_Tyc2_2015_2021_cons",  True,  False, "all_cons"),
        ("E_FULL_Tyc2_UCAC5_LAM_cons", True,  True,  "all_cons"),
        ("F_FULL_Tyc2_UCAC5_LAM_tight",True,  True,  "all_tight"),
    ]:
        mode_res = {}
        par_m1 = None
        for M1 in [1.00, 0.85, 1.26]:
            # Only scan 1.26 on A, E, F to save time while still giving full FLAME_SPEC check
            if M1 == 1.26 and mode_name not in ("A_DR4_only", "E_FULL_Tyc2_UCAC5_LAM_cons", "F_FULL_Tyc2_UCAC5_LAM_tight"):
                continue
            extra = [best_par_prev, par_m1, best_par_2021, (7.3, 0.55, 0.5, 0.0, 1.1, 1.5, 1.5)]
            n_st = 10 if (M1 == 1.00 and mode_name in ("A_DR4_only", "D_DR4_Tyc2_2015_2021_cons")) else 4
            c_min, par, det = optimize_orbit(d1, M1, use_tyc2=use_t2, use_ucac5=use_u5,
                                             archival_rv_mode=rv_mode, seed_x=par_m1 or best_par_prev,
                                             extra_seeds=extra, n_starts=n_st)
            if M1 == 1.00:
                best_par_prev = par
                if rv_mode != "none":
                    best_par_2021 = par
            par_m1 = par
            prof = continuation_profile_M2(d1, M1, m2_grid_1, par, use_t2, use_u5, rv_mode)
            print(f"[T1 3263 {mode_name:27s} M1={M1:.2f}] P={det['P_yr']:.3f}yr e={det['e']:.3f} i={det['inc_deg']:.1f}° "
                  f"M2={det['M2']:.3f} [2σ:{prof['M2_low_2sig']}..{prof['M2_high_2sig']}, 3σ:{prof['M2_low_3sig']}..{prof['M2_high_3sig']}] "
                  f"chi2={det['chi2_tot']:.1f}(AL={det['chi2_al']:.1f},ext={det['chi2_ext']:.1f},RV={det['chi2_rv']:.1f}) arch={det['rv_archival_res']}", flush=True)
            mode_res[f"M1_{M1:.2f}"] = {"global_map": det, "profile_M2": prof}
        t1_out["modes"][mode_name] = mode_res
    return "3263540627968122368", t1_out


def run_target_2(h, cal2b, cal2c):
    d2 = load_target_data(1349343072157497984, h, cal2b, cal2c)
    t2_out = {"ext_ast": d2["ext_ast"], "archival_rvs": d2["archival_rvs"], "modes": {}}
    m2_grid_2 = [1.00, 1.15, 1.30, 1.40, 1.50, 1.60, 1.75, 1.90, 2.10, 2.35, 2.65, 3.00, 3.50]
    best_par_prev = (11.4, 0.22, 1.0, 0.1, 0.57, 1.0, 2.15)
    for mode_name, use_t2, use_u5, rv_mode in [
        ("A_DR4_only",                 False, False, "none"),
        ("B_DR4_LAM2013_ZP",           False, False, "all_cons"),
        ("C_FULL_Tyc2_UCAC5_LAM_cons", True,  True,  "all_cons"),
        ("D_FULL_Tyc2_UCAC5_LAM_tight",True,  True,  "all_tight"),
    ]:
        mode_res = {}
        par_m1 = None
        for M1 in [1.35, 1.02, 1.66]:
            n_st = 10 if (M1 == 1.35 and mode_name == "A_DR4_only") else 4
            c_min, par, det = optimize_orbit(d2, M1, use_tyc2=use_t2, use_ucac5=use_u5,
                                             archival_rv_mode=rv_mode, seed_x=par_m1 or best_par_prev,
                                             extra_seeds=[best_par_prev, par_m1], n_starts=n_st)
            if M1 == 1.35:
                best_par_prev = par
            par_m1 = par
            prof = continuation_profile_M2(d2, M1, m2_grid_2, par, use_t2, use_u5, rv_mode)
            print(f"[T2 1349 {mode_name:27s} M1={M1:.2f}] P={det['P_yr']:.3f}yr e={det['e']:.3f} i={det['inc_deg']:.1f}° "
                  f"M2={det['M2']:.3f} [2σ:{prof['M2_low_2sig']}..{prof['M2_high_2sig']}, 3σ:{prof['M2_low_3sig']}..{prof['M2_high_3sig']}] "
                  f"chi2={det['chi2_tot']:.1f}(AL={det['chi2_al']:.1f},ext={det['chi2_ext']:.1f},RV={det['chi2_rv']:.1f})", flush=True)
            mode_res[f"M1_{M1:.2f}"] = {"global_map": det, "profile_M2": prof}
        t2_out["modes"][mode_name] = mode_res
    return "1349343072157497984", t2_out


def run_target_3_6043(h, cal2b, cal2c):
    d5 = load_target_data(6043787441022451840, h, cal2b, cal2c)
    t5_out = {"ext_ast": d5["ext_ast"], "modes": {}}
    seed5 = (8.88, 0.36, 0.8, -0.28, 1.60, 0.9, 1.19)
    m2_grid_5 = [0.75, 0.85, 0.95, 1.05, 1.15, 1.25, 1.35, 1.50, 1.70, 2.00]
    best_par = seed5
    for mode_name, use_u5 in [("A_DR4_only", False), ("B_DR4_UCAC5", True)]:
        c_min, par, det = optimize_orbit(d5, 1.038, use_tyc2=False, use_ucac5=use_u5,
                                         archival_rv_mode="none", seed_x=best_par, n_starts=10)
        best_par = par
        prof = continuation_profile_M2(d5, 1.038, m2_grid_5, par, False, use_u5, "none")
        print(f"[T5 6043 {mode_name:14s} M1=1.038] P={det['P_d']:.1f}d ({det['P_yr']:.3f}yr) e={det['e']:.3f} i={det['inc_deg']:.2f}° "
              f"M2={det['M2']:.3f} [2σ:{prof['M2_low_2sig']}..{prof['M2_high_2sig']}, 3σ:{prof['M2_low_3sig']}..{prof['M2_high_3sig']}] "
              f"pm_bary={det['pm_bary']} chi2={det['chi2_tot']:.1f}(AL={det['chi2_al']:.1f},ext={det['chi2_ext']:.2f},RV={det['chi2_rv']:.1f})", flush=True)
        p_scan = []
        cur = par
        for P_d in [3245, 3000, 2800, 2660, 2500]:
            cv, cur, dd = optimize_orbit(d5, 1.038, fixed_P=P_d / 365.25, use_ucac5=use_u5, seed_x=cur, n_starts=2)
            p_scan.append({"P_d": P_d, "chi2": round(cv, 2), "dchi2": round(cv - c_min, 2), "M2": dd["M2"], "pm_bary": dd["pm_bary"], "chi2_ext": dd["chi2_ext"]})
        cur = par
        for P_d in [3600, 4200, 5000]:
            cv, cur, dd = optimize_orbit(d5, 1.038, fixed_P=P_d / 365.25, use_ucac5=use_u5, seed_x=cur, n_starts=2)
            p_scan.append({"P_d": P_d, "chi2": round(cv, 2), "dchi2": round(cv - c_min, 2), "M2": dd["M2"], "pm_bary": dd["pm_bary"], "chi2_ext": dd["chi2_ext"]})
        p_scan.sort(key=lambda r: r["P_d"])
        for row in p_scan:
            print(f"    6043 {mode_name} P={row['P_d']:4d}d: dchi2={row['dchi2']:+6.2f}, M2={row['M2']:.3f}, pm_bary={row['pm_bary']}, ext={row['chi2_ext']:.2f}", flush=True)
        t5_out["modes"][mode_name] = {"global_map": det, "profile_M2": prof, "P_scan": p_scan}
    return "6043787441022451840", t5_out


def run_target_4_4720(h, cal2b, cal2c):
    d3 = load_target_data(472003196296355712, h, cal2b, cal2c)
    t3_out = {"ext_ast": d3["ext_ast"], "archival_rvs": d3["archival_rvs"], "modes": {}}
    seed3 = (6.86, 0.20, 3.13, 0.29, 1.546, 6.00, 1.90)
    m2_grid_3 = [1.40, 1.55, 1.70, 1.80, 1.90, 2.00, 2.15, 2.30]
    best_par = seed3
    for mode_name, use_u5, rv_mode in [("A_DR4_APO_MRS", False, "all_cons"), ("B_DR4_APO_MRS_UCAC5", True, "all_cons")]:
        mode_res = {}
        par_m1 = best_par
        for M1 in [1.50, 1.25, 1.75]:
            c_min, par, det = optimize_orbit(d3, M1, use_ucac5=use_u5, archival_rv_mode=rv_mode, seed_x=par_m1, extra_seeds=[best_par], n_starts=6)
            if M1 == 1.50:
                best_par = par
            par_m1 = par
            prof = continuation_profile_M2(d3, M1, m2_grid_3, par, False, use_u5, rv_mode)
            print(f"[T3 4720 {mode_name:19s} M1={M1:.2f}] P={det['P_d']:.1f}d ({det['P_yr']:.3f}yr) i={det['inc_deg']:.2f}° "
                  f"M2={det['M2']:.3f} [2σ:{prof['M2_low_2sig']}..{prof['M2_high_2sig']}, 3σ:{prof['M2_low_3sig']}..{prof['M2_high_3sig']}] "
                  f"pm_bary={det['pm_bary']} chi2={det['chi2_tot']:.1f}(ext={det['chi2_ext']:.2f})", flush=True)
            mode_res[f"M1_{M1:.2f}"] = {"global_map": det, "profile_M2": prof}
        t3_out["modes"][mode_name] = mode_res
    return "472003196296355712", t3_out


def run_target_5_5835(h, cal2b, cal2c):
    d4 = load_target_data(5835855674761586304, h, cal2b, cal2c)
    t4_out = {"ext_ast": d4["ext_ast"], "modes": {}}
    seed4 = (656.4 / 365.25, 0.03, 0.05, 0.0, 1.588, 1.0, 1.65)
    m2_grid_4 = [1.20, 1.35, 1.50, 1.65, 1.80, 1.95, 2.15, 2.40, 2.70]
    best_par = seed4
    for mode_name, use_u5 in [("A_DR4_only", False), ("B_DR4_UCAC5", True)]:
        mode_res = {}
        par_m1 = best_par
        for M1 in [1.45, 1.57, 2.43]:
            c_min, par, det = optimize_orbit(d4, M1, use_ucac5=use_u5, archival_rv_mode="none", seed_x=par_m1, extra_seeds=[best_par], n_starts=6)
            if M1 == 1.45:
                best_par = par
            par_m1 = par
            prof = continuation_profile_M2(d4, M1, m2_grid_4, par, False, use_u5, "none")
            print(f"[T4 5835 {mode_name:14s} M1={M1:.2f}] P={det['P_d']:.2f}d e={det['e']:.3f} i={det['inc_deg']:.2f}° "
                  f"M2={det['M2']:.3f} [2σ:{prof['M2_low_2sig']}..{prof['M2_high_2sig']}, 3σ:{prof['M2_low_3sig']}..{prof['M2_high_3sig']}] "
                  f"pm_bary={det['pm_bary']} chi2={det['chi2_tot']:.1f}(AL={det['chi2_al']:.1f},ext={det['chi2_ext']:.2f},RV={det['chi2_rv']:.1f})", flush=True)
            mode_res[f"M1_{M1:.2f}"] = {"global_map": det, "profile_M2": prof}
        t4_out["modes"][mode_name] = mode_res
    return "5835855674761586304", t4_out


def main():
    from concurrent.futures import ProcessPoolExecutor, as_completed
    t0 = time.monotonic()
    h = json.loads((CACHE / "step1_multiarchive_harvest.json").read_text())
    cal2b = json.loads((CACHE / "step2b_calibrations.json").read_text())
    cal2c = json.loads((CACHE / "step2c_spectra_and_mp.json").read_text())

    out = {"lamost_2021_vs_2015_ccf": cross_correlate_lamost_2021_vs_2015(), "targets": {}}
    funcs = [run_target_1, run_target_2, run_target_3_6043, run_target_4_4720, run_target_5_5835]
    with ProcessPoolExecutor(max_workers=5) as ex:
        futs = [ex.submit(fn, h, cal2b, cal2c) for fn in funcs]
        for fut in as_completed(futs):
            sid_str, res = fut.result()
            out["targets"][sid_str] = res

    out["elapsed_s"] = round(time.monotonic() - t0, 1)
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"\nDONE Step 3A in {out['elapsed_s']}s -> saved {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()
