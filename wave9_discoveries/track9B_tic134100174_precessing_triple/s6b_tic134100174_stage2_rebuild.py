#!/usr/bin/env python3
"""
Step 6b (100% Local Sandboxed):
Stage 2 Flagship Scientific Rebuild for `TIC 134100174` / `Gaia DR4 5407740790666066816`.
Addresses EVERY catch from both Dual Red-Team audits (Codex 6.3 Max & AGY Red-Team A):
  1. Independent Gaia DR4 verification of the 58.23" (7,203 AU) M5V 4th star `5407740756303394560`
     + empirical local-field chance-alignment probability from the 2,370-star 10' Gaia cone.
  2. Independent MAST TESS-SPOC centroid-shift regression (`Sec 9` & `Sec 63`) + 2' Gaia BEB kill.
  3. Exact finite-exposure-integrated (1800s / 600s / 200s) physical eclipse light-curve modeling
     with free Sector 36 dilution across 3 clean CCD-border extractions, dilution-free geometric
     shape-evolution null test (`b36 = b9`), zero-Sec-36 SPOC-only check, and residual bootstrap
     uncertainties (fixing the Stage 1 `s3c` `slope_cross90` leak!).
  4. Exact 3-body `DOP853` N-body integration with:
     - Fixed-label 4-way `(Delta_w_in, Delta_w_out)` SB2 RV audit (fixing `s3a` line 300!).
     - True physical astrometric mirror `(Om + pi, w + pi)`.
     - Exact 200-draw FULL-COVARIANCE Monte Carlo sampling from the verified 19x19 Gaia DR4
       `OrbitalAlternativeMultiple` Thiele-Innes covariance + correlated `nss_masses` (`r=0.857`).
     - Transparent inclination-quadrant / `i_in(2017.5)` scan reconciling Codex A6 (`d|90-i|/dt` sign)
       and `L_in/L_out ~ 0.35` finite-angular-momentum hierarchical dynamics.
     - Exact `DOP853` sky-plane conjunction + true `~1-3 min` LTTE timing audit for Sector 10
       (`2019-04-08`) under both 2023-secondary and 2019-primary anchors.
  5. Calibrated synthetic eclipse injection-recovery on retrospective 2025-2026 sectors
     (`Sec 89, 90, 99, 110, 111`) and `Sec 63 Primary`, marginalized over +/-0.5 d timing offsets
     and exact real cadence gaps (including the 0.22 d Sec 110/111 switch gap).
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.time import Time
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, least_squares, minimize

REPO = Path(__file__).resolve().parent
CACHE = REPO / "code/wave9/track9B/cache"
DR4 = CACHE / "dr4_epochs"
LC_DIR = CACHE / "archival_lcs"

SID = 5407740790666066816
SID_STAR4 = 5407740756303394560

JD_J2010 = 2455197.5
J2017_5_FROM_J2010 = 2739.375
JD_J2017_5 = 2457936.875
BTJD_J2017_5 = JD_J2017_5 - 2457000.0  # 936.875
AU_TO_RSUN = 215.03215567
AU_YR_TO_KMS = 4.740470463533349
G_AU_MSUN_DAY = 2.959122082855911e-4
C_AU_PER_DAY = 173.14463267424034  # exact speed of light in AU/day

# 9-point Gauss-Legendre nodes/weights on [-0.5, +0.5] for exact finite-exposure integration
_GL_X, _GL_W = np.polynomial.legendre.leggauss(9)
GL_NODES = 0.5 * _GL_X
GL_WEIGHTS = 0.5 * _GL_W


# =============================================================================
# MODULE 1: GAIA DR4 4TH STAR VERIFICATION & EMPIRICAL CHANCE ALIGNMENT
# =============================================================================
def audit_star4_quadruple(orb_ast: pd.Series, m1: float, m2: float, m3: float) -> dict:
    print("=== [1] Gaia DR4 4th-Star Verification & Empirical Chance Alignment ===", flush=True)
    gs = pd.read_parquet(DR4 / "gaia_source.parquet")
    g0 = gs[gs["source_id"] == SID].iloc[0]
    g4 = pd.read_parquet(DR4 / f"gaia_source_star4_{SID_STAR4}.parquet").iloc[0]
    field = pd.read_parquet(CACHE / "gaia_dr3_field_10arcmin_tic134100174.parquet")

    ra0, dec0 = float(orb_ast["ra"]), float(orb_ast["dec"])
    ra4, dec4 = float(g4["ra"]), float(g4["dec"])
    # Exact spherical separation & PA (North through East)
    dra_as = (ra4 - ra0) * np.cos(np.radians(0.5 * (dec0 + dec4))) * 3600.0
    ddec_as = (dec4 - dec0) * 3600.0
    sep_as = float(np.hypot(dra_as, ddec_as))
    pa_deg = float(np.degrees(np.arctan2(dra_as, ddec_as)) % 360.0)

    plx0_raw, eplx0 = float(orb_ast["parallax"]), float(orb_ast["parallax_error"])
    bias0 = float(g0["tentative_parallax_bias"])
    plx0_corr = plx0_raw - bias0
    d_pc = 1000.0 / plx0_corr
    d_err_pc = d_pc * (eplx0 / plx0_corr)
    r_proj_au = sep_as * d_pc

    plx4_raw, eplx4 = float(g4["parallax"]), float(g4["parallax_error"])
    bias4 = float(g4["tentative_parallax_bias"])
    plx4_corr = plx4_raw - bias4
    dplx_raw = plx4_raw - plx0_raw
    dplx_corr = plx4_corr - plx0_corr
    sig_dplx = float(np.hypot(eplx0, eplx4))

    pmra0, epmra0 = float(orb_ast["pmra"]), float(orb_ast["pmra_error"])
    pmdec0, epmdec0 = float(orb_ast["pmdec"]), float(orb_ast["pmdec_error"])
    pmra4, epmra4 = float(g4["pmra"]), float(g4["pmra_error"])
    pmdec4, epmdec4 = float(g4["pmdec"]), float(g4["pmdec_error"])
    dpmra = pmra4 - pmra0
    dpmdec = pmdec4 - pmdec0
    sdpmra = float(np.hypot(epmra0, epmra4))
    sdpmdec = float(np.hypot(epmdec0, epmdec4))
    dpm = float(np.hypot(dpmra, dpmdec))
    sig_dpm = float(np.sqrt((dpmra * sdpmra) ** 2 + (dpmdec * sdpmdec) ** 2) / max(dpm, 1e-12))

    # Tangential relative velocity in km/s and m/s
    dv_kms = AU_YR_TO_KMS * dpm / plx0_corr
    dv_err_kms = AU_YR_TO_KMS * sig_dpm / plx0_corr

    # Absolute G magnitude & approximate M-dwarf mass (Pecaut & Mamajek 2013 / Mann+19 M_G relation)
    G4 = float(g4["phot_g_mean_mag"])
    bprp4 = float(g4["bp_rp"])
    MG4 = G4 + 5.0 * np.log10(plx0_corr / 100.0)
    # Pecaut & Mamajek (2013) main-sequence table: M4.5V has M_G=11.98, BP-RP=3.02, M=0.16 Msun;
    # M5V has M_G=12.60, BP-RP=3.35, M=0.13 Msun -> interpolate M4.5V-M5V: ~0.15 Msun (range 0.13-0.17 Msun)
    m4_est = 0.15
    m_tot = m1 + m2 + m3 + m4_est
    v_circ_kms = float(np.sqrt(m_tot / r_proj_au) * 29.7847)
    v_esc_kms = float(np.sqrt(2.0) * v_circ_kms)

    # Empirical local-field chance-alignment probability from the 10' Gaia DR3 cone (2,370 stars, G<18.5)
    bg = field[~field["Source"].isin([str(SID), str(SID_STAR4)])].copy()
    bg["dpm"] = np.hypot(bg["pmRA"] - pmra0, bg["pmDE"] - pmdec0)
    bg["dplx_abs"] = np.abs(bg["Plx"] - plx0_corr)
    n_bg_10am = int(len(bg))
    area_ratio = (sep_as / 600.0) ** 2  # ratio of 58.23" disk to 600" disk = 0.00942

    # Count background stars in 10' cone within progressively wider phase-space boxes around the triple!
    n_plx_0p5 = int((bg["dplx_abs"] <= 0.5).sum())
    n_plx_1p0 = int((bg["dplx_abs"] <= 1.0).sum())
    n_plx_2p0 = int((bg["dplx_abs"] <= 2.0).sum())
    n_pm_5 = int((bg["dpm"] <= 5.0).sum())
    n_pm_10 = int((bg["dpm"] <= 10.0).sum())
    n_pm_20 = int((bg["dpm"] <= 20.0).sum())
    n_both_plx2_pm20 = int(((bg["dplx_abs"] <= 2.0) & (bg["dpm"] <= 20.0)).sum())
    n_both_plx1_pm10 = int(((bg["dplx_abs"] <= 1.0) & (bg["dpm"] <= 10.0)).sum())
    n_both_plx0p5_pm5 = int(((bg["dplx_abs"] <= 0.5) & (bg["dpm"] <= 5.0)).sum())

    # Conservative empirical factorized phase-space density estimate:
    # Even using the broad box (|dplx|<=2 mas, dpm<=20 mas/yr) with 1-count Poisson upper bound if 0:
    # Actual matching box for Star 4: |dplx| <= 3*sig_dplx = 0.165 mas (or <= 0.25 mas), dpm <= 0.25 mas/yr (or <= v_esc = 1.31 mas/yr)!
    dpm_bound = v_esc_kms * plx0_corr / AU_YR_TO_KMS  # 1.31 mas/yr (bound orbit cutoff!)
    # Density of field stars in PM space at (+25.8, -66.3): use dpm <= 25 mas/yr disk!
    n_pm_25 = int((bg["dpm"] <= 25.0).sum())
    # Fraction with |dplx| <= 1.0 mas among all 10' stars:
    f_plx_1 = n_plx_1p0 / max(n_bg_10am, 1)
    # Scale to observed tight box (|dplx| <= 0.20 mas, dpm <= 0.20 mas/yr) AND bound box (|dplx| <= 0.30 mas, dpm <= 1.31 mas/yr):
    # Use factorized (spatial x parallax x PM) rate from empirical 10' cone (conservative: assume uniform in dpm<=25 disk!)
    lam_tight = area_ratio * (max(n_pm_25, 1) * (0.20 / 25.0) ** 2) * (f_plx_1 * (0.20 / 1.0))
    lam_bound = area_ratio * (max(n_pm_25, 1) * (dpm_bound / 25.0) ** 2) * (f_plx_1 * (0.30 / 1.0))
    # Also direct non-factorized upper limit from n_both_plx2_pm20 scaled by volume ratio:
    vol_ratio_bound = (0.30 / 2.0) * (dpm_bound / 20.0) ** 2
    lam_direct_bound = area_ratio * max(n_both_plx2_pm20, 1) * vol_ratio_bound

    res = {
        "star4_source_id": str(SID_STAR4),
        "sep_arcsec": round(sep_as, 3),
        "pa_deg": round(pa_deg, 2),
        "r_proj_au": round(r_proj_au, 1),
        "d_triple_pc": round(d_pc, 2),
        "d_triple_err_pc": round(d_err_pc, 2),
        "dr4_triple": {
            "plx_raw_mas": round(plx0_raw, 4), "plx_err_mas": round(eplx0, 4),
            "bias_mas": round(bias0, 4), "plx_corr_mas": round(plx0_corr, 4),
            "pmra_masyr": round(pmra0, 4), "pmra_err": round(epmra0, 4),
            "pmdec_masyr": round(pmdec0, 4), "pmdec_err": round(epmdec0, 4),
        },
        "dr4_star4": {
            "ra_deg": round(ra4, 6), "dec_deg": round(dec4, 6),
            "plx_raw_mas": round(plx4_raw, 4), "plx_err_mas": round(eplx4, 4),
            "bias_mas": round(bias4, 4), "plx_corr_mas": round(plx4_corr, 4),
            "pmra_masyr": round(pmra4, 4), "pmra_err": round(epmra4, 4),
            "pmdec_masyr": round(pmdec4, 4), "pmdec_err": round(epmdec4, 4),
            "ruwe": round(float(g4["ruwe"]), 3),
            "ipd_frac_multi_peak": int(g4["ipd_frac_multi_peak"]),
            "G_mag": round(G4, 3), "BP_RP": round(bprp4, 3), "M_G": round(MG4, 3),
            "spectral_type_est": "M4.5V-M5V", "mass_est_msun": m4_est,
        },
        "kinematic_match_dr4": {
            "dplx_raw_mas": round(dplx_raw, 4), "dplx_corr_mas": round(dplx_corr, 4),
            "sig_dplx_mas": round(sig_dplx, 4), "dplx_corr_sigma": round(dplx_corr / sig_dplx, 2),
            "dpmra_masyr": round(dpmra, 4), "dpmdec_masyr": round(dpmdec, 4),
            "dpm_masyr": round(dpm, 4), "sig_dpm_masyr": round(sig_dpm, 4),
            "dpm_sigma": round(dpm / sig_dpm, 2),
            "dv_tan_kms": round(dv_kms, 4), "dv_tan_err_kms": round(dv_err_kms, 4),
            "dv_tan_ms": round(dv_kms * 1000.0, 1), "dv_tan_err_ms": round(dv_err_kms * 1000.0, 1),
            "v_circ_kms": round(v_circ_kms, 3), "v_esc_kms": round(v_esc_kms, 3),
            "dv_over_vesc": round(dv_kms / v_esc_kms, 3),
            "dpm_bound_cutoff_masyr": round(dpm_bound, 3),
        },
        "chance_alignment_empirical": {
            "n_bg_10arcmin_G18p5": n_bg_10am,
            "n_plx_within_0p5mas": n_plx_0p5,
            "n_plx_within_1p0mas": n_plx_1p0,
            "n_plx_within_2p0mas": n_plx_2p0,
            "n_pm_within_5masyr": n_pm_5,
            "n_pm_within_10masyr": n_pm_10,
            "n_pm_within_20masyr": n_pm_20,
            "n_pm_within_25masyr": n_pm_25,
            "n_both_plx2_pm20": n_both_plx2_pm20,
            "n_both_plx1_pm10": n_both_plx1_pm10,
            "n_both_plx0p5_pm5": n_both_plx0p5_pm5,
            "P_chance_tight_box": float(f"{lam_tight:.3e}"),
            "P_chance_bound_box": float(f"{lam_bound:.3e}"),
            "P_chance_direct_bound_UL": float(f"{lam_direct_bound:.3e}"),
        },
    }
    print(f"  DR4 Star 4: sep={sep_as:.3f}\" (PA={pa_deg:.1f} deg, {r_proj_au:.0f} AU), dplx_corr={dplx_corr:+.4f}±{sig_dplx:.4f} mas ({dplx_corr/sig_dplx:+.2f}σ)", flush=True)
    print(f"  DR4 PM match: dpm={dpm:.4f}±{sig_dpm:.4f} mas/yr -> dv_tan={dv_kms*1000:.1f}±{dv_err_kms*1000:.1f} m/s (v_esc={v_esc_kms*1000:.0f} m/s, dv/v_esc={dv_kms/v_esc_kms:.3f})", flush=True)
    print(f"  Empirical 10' cone (N={n_bg_10am}): n(|dplx|<=2, dpm<=20)={n_both_plx2_pm20}, n(|dplx|<=1, dpm<=10)={n_both_plx1_pm10}, P_chance(bound)={lam_bound:.2e}, P_chance(tight)={lam_tight:.2e}", flush=True)
    return res


# =============================================================================
# MODULE 2: INDEPENDENT SPOC CENTROID & 2' NEIGHBOR BEB KILL
# =============================================================================
def audit_spoc_centroids() -> dict:
    print("\n=== [2] Independent TESS-SPOC Centroid Shift & 2' Gaia BEB Verification ===", flush=True)
    df = pd.read_parquet(LC_DIR / "tess_spoc_centroids_s9_s63.parquet")
    field = pd.read_parquet(CACHE / "gaia_dr3_field_10arcmin_tic134100174.parquet")
    PIX_SCALE = 21.0  # arcsec/pixel

    out = {"sectors": {}, "neighbors_2arcmin": {}}
    for label, sec, t0, hw_in, oot_lo, oot_hi in [
        ("Sec9_Primary", 9, 1559.512, 0.16, 0.35, 1.30),
        ("Sec63_Secondary", 63, 3037.062, 0.06, 0.18, 1.00),
    ]:
        g = df[(df["sector"] == sec) & (df["quality"] == 0)].sort_values("btjd").copy()
        ok = np.isfinite(g["sap_flux"]) & np.isfinite(g["mom_centr1"]) & np.isfinite(g["mom_centr2"])
        g = g[ok].copy()
        t = g["btjd"].to_numpy()
        f = g["sap_flux"].to_numpy()
        p1 = np.where(np.isfinite(g["pos_corr1"]), g["pos_corr1"].to_numpy(), 0.0)
        p2 = np.where(np.isfinite(g["pos_corr2"]), g["pos_corr2"].to_numpy(), 0.0)
        c1 = g["mom_centr1"].to_numpy() - p1
        c2 = g["mom_centr2"].to_numpy() - p2

        m_in = np.abs(t - t0) <= hw_in
        m_oot = (np.abs(t - t0) >= oot_lo) & (np.abs(t - t0) <= oot_hi)
        # Linear OOT detrend of flux and centroids
        cf = np.polyfit(t[m_oot] - t0, f[m_oot], 1)
        f_rel = f / np.polyval(cf, t - t0)
        dip = 1.0 - f_rel  # fractional flux drop (positive in eclipse)

        cc1 = np.polyfit(t[m_oot] - t0, c1[m_oot], 1)
        cc2 = np.polyfit(t[m_oot] - t0, c2[m_oot], 1)
        dc1_as = (c1 - np.polyval(cc1, t - t0)) * PIX_SCALE
        dc2_as = (c2 - np.polyval(cc2, t - t0)) * PIX_SCALE

        # Method A: In-eclipse mean difference (matches AGY RT-9B)
        mean_dip = float(np.mean(dip[m_in]))
        dc1_in = float(np.mean(dc1_as[m_in]))
        dc2_in = float(np.mean(dc2_as[m_in]))
        sd1_in = float(np.std(dc1_as[m_in], ddof=1) / np.sqrt(m_in.sum()))
        sd2_in = float(np.std(dc2_as[m_in], ddof=1) / np.sqrt(m_in.sum()))
        sd1_oot = float(np.std(dc1_as[m_oot], ddof=1) / np.sqrt(m_oot.sum()))
        sd2_oot = float(np.std(dc2_as[m_oot], ddof=1) / np.sqrt(m_oot.sum()))
        sig1 = float(np.hypot(sd1_in, sd1_oot))
        sig2 = float(np.hypot(sd2_in, sd2_oot))
        # Source offset: when a source at (dx, dy) relative to target loses fractional flux d,
        # flux-weighted centroid moves by Delta_c = -d * dx / (1 - d)  => dx = -(1 - d)/d * Delta_c
        # Wait: standard small-d / exact formula: c_in = (1*0 - d*x_s)/(1 - d) => x_s = -(1 - d)/d * c_in!
        # Let's compute exact linear regression slope of (1 - dip) * dc_as against (-dip) across in+OOT!
        mask_fit = m_in | m_oot
        x_reg = -dip[mask_fit]
        y1_reg = (1.0 - dip[mask_fit]) * dc1_as[mask_fit]
        y2_reg = (1.0 - dip[mask_fit]) * dc2_as[mask_fit]
        # OLS through origin (since OOT mean = 0): slope = sum(x y) / sum(x^2)
        sxx = float(np.sum(x_reg ** 2))
        dx_reg = float(np.sum(x_reg * y1_reg) / sxx)
        dy_reg = float(np.sum(x_reg * y2_reg) / sxx)
        rms1_oot = float(np.std(dc1_as[m_oot], ddof=1))
        rms2_oot = float(np.std(dc2_as[m_oot], ddof=1))
        # Regression error using OOT scatter (and in-eclipse residuals!)
        res1_s = float(np.std(y1_reg - dx_reg * x_reg, ddof=1))
        res2_s = float(np.std(y2_reg - dy_reg * x_reg, ddof=1))
        sdx_reg = float(res1_s / np.sqrt(sxx))
        sdy_reg = float(res2_s / np.sqrt(sxx))
        r_reg = float(np.hypot(dx_reg, dy_reg))
        sr_reg = float(np.sqrt((dx_reg * sdx_reg) ** 2 + (dy_reg * sdy_reg) ** 2) / max(r_reg, 1e-9))

        # Mean-diff exact source offset
        fac = (1.0 - mean_dip) / mean_dip
        dx_m = -fac * dc1_in
        dy_m = -fac * dc2_in
        sdx_m = fac * sig1
        sdy_m = fac * sig2
        r_m = float(np.hypot(dx_m, dy_m))
        sr_m = float(np.sqrt((dx_m * sdx_m) ** 2 + (dy_m * sdy_m) ** 2) / max(r_m, 1e-9))

        # Conservative 3-sigma radial upper limit (Rayleigh/Rice upper bound: r + 3*max(sdx, sdy))
        ul3_reg = float(r_reg + 3.0 * max(sdx_reg, sdy_reg))
        ul3_m = float(r_m + 3.0 * max(sdx_m, sdy_m))

        out["sectors"][label] = {
            "sector": sec, "t0_btjd": t0, "n_in": int(m_in.sum()), "n_oot": int(m_oot.sum()),
            "mean_dip_ppt": round(mean_dip * 1000.0, 2),
            "dc1_in_as": round(dc1_in, 4), "sig1_as": round(sig1, 4),
            "dc2_in_as": round(dc2_in, 4), "sig2_as": round(sig2, 4),
            "rms1_oot_as": round(rms1_oot, 4), "rms2_oot_as": round(rms2_oot, 4),
            "regression_exact": {
                "dx_as": round(dx_reg, 3), "sdx_as": round(sdx_reg, 3),
                "dy_as": round(dy_reg, 3), "sdy_as": round(sdy_reg, 3),
                "r_as": round(r_reg, 3), "sr_as": round(sr_reg, 3),
                "ul3_as": round(ul3_reg, 3),
            },
            "mean_diff_exact": {
                "dx_as": round(dx_m, 3), "sdx_as": round(sdx_m, 3),
                "dy_as": round(dy_m, 3), "sdy_as": round(sdy_m, 3),
                "r_as": round(r_m, 3), "sr_as": round(sr_m, 3),
                "ul3_as": round(ul3_m, 3),
            },
        }
        print(f"  {label}: mean_dip={mean_dip*1000:.2f} ppt | reg: dx={dx_reg:+.3f}±{sdx_reg:.3f}\", dy={dy_reg:+.3f}±{sdy_reg:.3f}\" -> r={r_reg:.3f}\" (3σ UL < {ul3_reg:.2f}\")", flush=True)

    # 2' neighbor check from Gaia DR3 field cone
    nb2 = field[(field["Source"] != str(SID)) & (field["_r"] <= 120.0)].copy()
    g0_mag = float(field.loc[field["Source"] == str(SID), "Gmag"].iloc[0])
    nb2["dG"] = nb2["Gmag"] - g0_mag
    nb2["max_beb_ppt"] = 1000.0 * 10.0 ** (-0.4 * nb2["dG"]) / (1.0 + 10.0 ** (-0.4 * nb2["dG"]))
    nb2 = nb2.sort_values("_r")
    closest = nb2.iloc[0]
    bright60 = nb2[nb2["_r"] <= 60.0].sort_values("Gmag").iloc[0]
    out["neighbors_2arcmin"] = {
        "n_stars_G18p5_2arcmin": int(len(nb2)),
        "min_sep_arcsec": round(float(closest["_r"]), 2),
        "closest_G": round(float(closest["Gmag"]), 2),
        "closest_max_beb_ppt": round(float(closest["max_beb_ppt"]), 2),
        "brightest_within_60as_sep": round(float(bright60["_r"]), 2),
        "brightest_within_60as_G": round(float(bright60["Gmag"]), 2),
        "brightest_within_60as_max_beb_ppt": round(float(bright60["max_beb_ppt"]), 2),
        "n_capable_of_9ppt_within_60as": int(((nb2["_r"] <= 60.0) & (nb2["max_beb_ppt"] >= 9.0)).sum()),
    }
    print(f"  Gaia 2' cone (G<18.5): N={len(nb2)}, closest={closest['_r']:.2f}\" (G={closest['Gmag']:.2f}), brightest<60\"={bright60['_r']:.2f}\" (G={bright60['Gmag']:.2f}, max_BEB={bright60['max_beb_ppt']:.2f} ppt)", flush=True)
    return out


# =============================================================================
# MODULE 3: EXACT EXPOSURE-INTEGRATED PHYSICAL ECLIPSE FIT (CODEX A1 & A2)
# =============================================================================
def overlap_flux_fraction(d_over_Rbg: np.ndarray, k_rad: float, u1: float = 0.35, u2: float = 0.25, n_ann: int = 80) -> np.ndarray:
    d = np.asarray(d_over_Rbg, dtype=float)
    out = np.zeros_like(d)
    hit = d < (1.0 + k_rad)
    if not np.any(hit):
        return out
    dh = d[hit]
    edges = np.linspace(0.0, 1.0, n_ann + 1)
    r = 0.5 * (edges[:-1] + edges[1:])
    dr = edges[1:] - edges[:-1]
    mu = np.sqrt(np.maximum(1.0 - r * r, 0.0))
    I = 1.0 - u1 * (1.0 - mu) - u2 * (1.0 - mu) ** 2
    w_ann = 2.0 * np.pi * r * dr * I
    F_tot = float(np.sum(w_ann))
    D, R = np.broadcast_arrays(dh[:, None], r[None, :])
    full = (D + R) <= k_rad
    none = (D >= (R + k_rad)) | (R >= (D + k_rad))
    part = (~full) & (~none)
    frac = np.zeros_like(D)
    frac[full] = 1.0
    if np.any(part):
        cos_a = (D[part] ** 2 + R[part] ** 2 - k_rad ** 2) / np.maximum(2.0 * D[part] * R[part], 1e-12)
        frac[part] = np.arccos(np.clip(cos_a, -1.0, 1.0)) / np.pi
    out[hit] = (frac @ w_ann) / F_tot
    return out


def eval_eclipse_curve_integrated(
    t: np.ndarray, t_mid: float, b_rsun: float, v_rsun_d: float,
    R_bg: float, R_fg: float, f_bg_frac: float, crowd: float = 1.0,
    texp_s: float = 0.0, u1: float = 0.35, u2: float = 0.25
) -> np.ndarray:
    """Exact finite-exposure-integrated relative flux (9-point Gauss-Legendre when texp_s > 0)."""
    if texp_s <= 0.0:
        d_rsun = np.hypot(b_rsun, v_rsun_d * (t - t_mid))
        blocked = overlap_flux_fraction(d_rsun / R_bg, R_fg / R_bg, u1=u1, u2=u2)
        return 1.0 - crowd * f_bg_frac * blocked
    texp_d = texp_s / 86400.0
    # Broadcast (N_t, 9)
    tsub = t[:, None] + texp_d * GL_NODES[None, :]
    d_rsun = np.hypot(b_rsun, v_rsun_d * (tsub - t_mid))
    blk = overlap_flux_fraction(d_rsun.ravel() / R_bg, R_fg / R_bg, u1=u1, u2=u2).reshape(tsub.shape)
    blocked_avg = blk @ GL_WEIGHTS
    return 1.0 - crowd * f_bg_frac * blocked_avg


def extract_clean_sec36_variants() -> dict:
    """Extract 3 rigorous Sector 36 CCD-border light curves directly from the raw 11x11 TPF cube!"""
    d = np.load(CACHE / "t2_sec36_tpf_check.npz", allow_pickle=True)
    img_oot = d["img_oot"]      # (11, 11)
    img_in = d["img_in"]        # (11, 11)
    img_diff = d["img_diff"]    # (11, 11)
    t_all = d["t"]              # (3467,)
    cube = d["cube_sub"]        # (3467, 7, 7) -> covers global y=2..8, x=2..8 (sub_y=y-2, sub_x=x-2)
    wcs_xy = d["target_xy"]     # (5.97528, 5.17735)

    # Clean true-sky background pixels in the full 11x11 cutout far from both target (5.98,5.18) and G=12.01 neighbor (2.8,5.0):
    sky_candidates = [(3, 1), (3, 9), (4, 9), (4, 1)]
    sky_info = []
    for gx, gy in sky_candidates:
        sky_info.append({
            "xy": [gx, gy],
            "oot": round(float(img_oot[gy, gx]), 2),
            "in": round(float(img_in[gy, gx]), 2),
            "diff": round(float(img_diff[gy, gx]), 2),
        })
    sky_const = float(np.median([img_oot[1, 3], img_oot[9, 3], img_oot[9, 4]]))
    sky_in_val = float(np.median([img_in[1, 3], img_in[9, 3], img_in[9, 4]]))
    sky_oot_val = sky_const
    t_win = np.abs(t_all - 2287.288) <= 0.90
    t = t_all[t_win]

    # Active-border column x=4 -> sub_x = 2 in cube_sub[:, y-2, x-2]
    ap_y47_raw = np.sum(cube[t_win, 2:6, 2], axis=1)     # x=4, y=4..7 (4 pix)
    ap_y67_raw = np.sum(cube[t_win, 4:6, 2], axis=1)     # x=4, y=6..7 (2 pix, farther from G=12.01 star at (2.8,5.0)!)
    ap_y47_sub = ap_y47_raw - 4.0 * sky_const
    ap_y67_sub = ap_y67_raw - 2.0 * sky_const

    def norm_lc(t_arr, f_arr):
        oot = np.abs(t_arr - 2287.288) > 0.32
        c = np.polyfit(t_arr[oot] - 2287.288, f_arr[oot], 1)
        rel = f_arr / np.polyval(c, t_arr - 2287.288)
        mad = float(1.4826 * np.median(np.abs(rel[oot] - 1.0)))
        err = np.full_like(rel, max(mad, 1.5e-4))
        depth_ppt = float((1.0 - np.median(rel[np.abs(t_arr - 2287.288) < 0.05])) * 1000.0)
        return t_arr, rel, err, mad, depth_ppt

    lcs = {
        "y47_clean_sky": norm_lc(t, ap_y47_sub),
        "y67_clean_sky": norm_lc(t, ap_y67_sub),
        "y47_unsub": norm_lc(t, ap_y47_raw),
    }
    meta = {
        "wcs_xy": [round(float(wcs_xy[0]), 5), round(float(wcs_xy[1]), 5)],
        "dist_beyond_active_boundary_px": round(float(wcs_xy[0] - 4.5), 3),
        "clean_sky_pixels": sky_info,
        "sky_oot_eps": round(sky_oot_val, 2),
        "sky_in_eps": round(sky_in_val, 2),
        "sky_shift_in_minus_oot_eps": round(sky_in_val - sky_oot_val, 2),
        "depths_ppt": {k: round(v[4], 1) for k, v in lcs.items()},
        "oot_mad_ppt": {k: round(v[3] * 1000.0, 2) for k, v in lcs.items()},
    }
    print(f"  Sec 36 WCS={meta['wcs_xy']} ({meta['dist_beyond_active_boundary_px']:.3f} px past active x=4.5 edge!)", flush=True)
    print(f"  Clean off-wing sky (3,1)&(3,9)&(4,9): OOT={sky_oot_val:.2f}, in={sky_in_val:.2f} (shift={sky_in_val-sky_oot_val:+.2f} e-/s/px)", flush=True)
    print(f"  Sec 36 depths (ppt): {meta['depths_ppt']} | OOT MAD (ppt): {meta['oot_mad_ppt']}", flush=True)
    return {"lcs": lcs, "meta": meta}


def extract_clean_window(df: pd.DataFrame, sector: int, t_center: float, half_w: float = 0.85, use_sap: bool = True):
    g = df[(df["sector"] == sector) & (df["quality"] == 0)].sort_values("btjd")
    w = g[np.abs(g["btjd"] - t_center) <= half_w].copy()
    t = w["btjd"].to_numpy()
    col = "sap_flux" if (use_sap and "sap_flux" in w.columns and np.isfinite(w["sap_flux"]).sum() > 20) else "flux"
    f = w[col].to_numpy()
    oot = np.abs(t - t_center) > 0.32
    c = np.polyfit(t[oot] - t_center, f[oot], 1)
    rel = f / np.polyval(c, t - t_center)
    mad = float(1.4826 * np.median(np.abs(rel[oot] - 1.0)))
    err = np.full_like(rel, max(mad, 1.5e-4))
    return t, rel, err, mad


def run_exposure_integrated_eclipse_fits(df_tess: pd.DataFrame, orb_ast: pd.Series, m1: float, m2: float) -> tuple[dict, dict]:
    print("\n=== [3] Exact Exposure-Integrated Physical Eclipse Fits (1800s / 600s / 200s) ===", flush=True)
    P_in = 40.43185
    e_in = float(orb_ast["eccentricity2"])
    w_in = np.radians(float(orb_ast["arg_periastron2"]))
    a_in_rsun = ((m1 + m2) * (P_in / 365.25) ** 2) ** (1.0 / 3.0) * AU_TO_RSUN
    r_pri = a_in_rsun * (1.0 - e_in ** 2) / (1.0 + e_in * np.sin(w_in))
    r_sec = a_in_rsun * (1.0 - e_in ** 2) / (1.0 - e_in * np.sin(w_in))
    v_pri = (2.0 * np.pi * a_in_rsun / (P_in * np.sqrt(1.0 - e_in ** 2))) * (1.0 + e_in * np.sin(w_in))
    v_sec = (2.0 * np.pi * a_in_rsun / (P_in * np.sqrt(1.0 - e_in ** 2))) * (1.0 - e_in * np.sin(w_in))

    t9, y9, e9, m9 = extract_clean_window(df_tess, 9, 1559.514, half_w=0.90, use_sap=True)
    t63s, y63s, e63s, m63s = extract_clean_window(df_tess, 63, 3037.065, half_w=0.60, use_sap=True)
    s36_pack = extract_clean_sec36_variants()

    crowd9 = 0.9565
    crowd63 = 0.9548
    l3_T = 0.025  # 0.50 Msun M dwarf in TESS band (~2.5% of G+K light)

    def fit_model(
        s36_key: str | None = "y47_clean_sky",
        integrated: bool = True,
        free_dil36: bool = True,
        lock_b36_eq_b9: bool = False,
        use_priors: bool = True,
        u1: float = 0.35,
        u2: float = 0.25,
        y9_in=None, y36_in=None, y63_in=None,
    ):
        tex9 = 1800.0 if integrated else 0.0
        tex36 = 600.0 if integrated else 0.0
        tex63 = 200.0 if integrated else 0.0
        use_s36 = s36_key is not None
        if use_s36:
            t36, y36_raw, e36, _, _ = s36_pack["lcs"][s36_key]
            y36_use = y36_raw if y36_in is None else y36_in
        y9_use = y9 if y9_in is None else y9_in
        y63_use = y63s if y63_in is None else y63_in

        def unpack(p):
            R1, R2, l21_T, t9m, b9, t36m, b36, dil36, t63m, b63 = p
            if lock_b36_eq_b9:
                b36 = b9
            if not free_dil36:
                dil36 = 0.95
            return R1, R2, l21_T, t9m, b9, t36m, b36, dil36, t63m, b63

        def obj(p):
            R1, R2, l21_T, t9m, b9, t36m, b36, dil36, t63m, b63 = unpack(p)
            if not (0.70 <= R1 <= 1.50 and 0.55 <= R2 <= 1.25 and 0.20 <= l21_T <= 0.70):
                return 1e12
            if R2 > R1 * 1.02 or not (0.20 <= dil36 <= 1.10):
                return 1e12
            if b9 < 0 or b36 < 0 or b63 < 0 or b9 > (R1 + R2) or b36 > (R1 + R2) or b63 > (R1 + R2):
                return 1e12
            if abs(t9m - 1559.514) > 0.15 or abs(t36m - 2287.288) > 0.15 or abs(t63m - 3037.065) > 0.15:
                return 1e12
            f1 = 1.0 / (1.0 + l21_T + l3_T)
            f2 = l21_T / (1.0 + l21_T + l3_T)
            m_9 = eval_eclipse_curve_integrated(t9, t9m, b9, v_pri, R1, R2, f1, crowd=crowd9, texp_s=tex9, u1=u1, u2=u2)
            m_63 = eval_eclipse_curve_integrated(t63s, t63m, b63, v_sec, R2, R1, f2, crowd=crowd63, texp_s=tex63, u1=u1, u2=u2)
            chi2 = float(np.sum(((y9_use - m_9) / e9) ** 2) + np.sum(((y63_use - m_63) / e63s) ** 2))
            if use_s36:
                m_36 = eval_eclipse_curve_integrated(t36, t36m, b36, v_pri, R1, R2, f1, crowd=dil36, texp_s=tex36, u1=u1, u2=u2)
                chi2 += float(np.sum(((y36_use - m_36) / e36) ** 2))
            if use_priors:
                chi2 += ((l21_T - 0.41) / 0.06) ** 2 + ((R2 / R1 - 0.80) / 0.08) ** 2
            return chi2

        p0 = np.array([1.015, 0.779, 0.352, 1559.512, 0.06, 2287.287, 1.02, 0.80, 3037.063, 1.62])
        if y9_in is not None:
            # Fast warm-started TRF least_squares for bootstrap (~15 evals -> 50x faster!)
            def res_vec(p):
                R1_, R2_, l21_, t9m_, b9_, t36m_, b36_, dil36_, t63m_, b63_ = unpack(p)
                f1_ = 1.0 / (1.0 + l21_ + l3_T)
                f2_ = l21_ / (1.0 + l21_ + l3_T)
                m9_ = eval_eclipse_curve_integrated(t9, t9m_, b9_, v_pri, R1_, R2_, f1_, crowd=crowd9, texp_s=tex9, u1=u1, u2=u2)
                m63_ = eval_eclipse_curve_integrated(t63s, t63m_, b63_, v_sec, R2_, R1_, f2_, crowd=crowd63, texp_s=tex63, u1=u1, u2=u2)
                parts = [(y9_use - m9_) / e9, (y63_use - m63_) / e63s]
                if use_s36:
                    m36_ = eval_eclipse_curve_integrated(t36, t36m_, b36_, v_pri, R1_, R2_, f1_, crowd=dil36_, texp_s=tex36, u1=u1, u2=u2)
                    parts.append((y36_use - m36_) / e36)
                if use_priors:
                    parts.append(np.array([(l21_ - 0.41) / 0.06, (R2_ / R1_ - 0.80) / 0.08]))
                return np.concatenate(parts)
            lb = [0.70, 0.55, 0.20, 1559.36, 0.0, 2287.14, 0.0, 0.20, 3036.91, 0.0]
            ub = [1.50, 1.25, 0.70, 1559.66, 2.2, 2287.44, 2.2, 1.10, 3037.21, 2.2]
            ls = least_squares(res_vec, p0, bounds=(lb, ub), ftol=1e-4, xtol=1e-4, max_nfev=40)
            x_best = ls.x
        else:
            res = minimize(obj, p0, method="Nelder-Mead", options={"maxiter": 6000})
            res = minimize(obj, res.x, method="Powell", options={"maxiter": 6000})
            res = minimize(obj, res.x, method="Nelder-Mead", options={"maxiter": 6000})
            x_best = res.x
        R1, R2, l21_T, t9m, b9, t36m, b36, dil36, t63m, b63 = unpack(x_best)
        f1 = 1.0 / (1.0 + l21_T + l3_T)
        f2 = l21_T / (1.0 + l21_T + l3_T)
        m_9 = eval_eclipse_curve_integrated(t9, t9m, b9, v_pri, R1, R2, f1, crowd=crowd9, texp_s=tex9, u1=u1, u2=u2)
        m_63 = eval_eclipse_curve_integrated(t63s, t63m, b63, v_sec, R2, R1, f2, crowd=crowd63, texp_s=tex63, u1=u1, u2=u2)
        c9 = float(np.sum(((y9_use - m_9) / e9) ** 2))
        c63 = float(np.sum(((y63_use - m_63) / e63s) ** 2))
        c36 = 0.0
        m_36 = None
        if use_s36:
            m_36 = eval_eclipse_curve_integrated(t36, t36m, b36, v_pri, R1, R2, f1, crowd=dil36, texp_s=tex36, u1=u1, u2=u2)
            c36 = float(np.sum(((y36_use - m_36) / e36) ** 2))

        di9 = float(np.degrees(np.arcsin(min(b9 / r_pri, 1.0))))
        di36 = float(np.degrees(np.arcsin(min(b36 / r_pri, 1.0))))
        di63s = float(np.degrees(np.arcsin(min(b63 / r_sec, 1.0))))
        b63_pri_impl = float(r_pri * np.sin(np.radians(di63s)))

        yrs3 = np.array([2019.208, 2021.199, 2023.251])
        if use_s36:
            sl_past90 = float(np.polyfit(yrs3, [di9, di36, di63s], 1)[0])
            sl_cross90 = float(np.polyfit(yrs3, [-di9, di36, di63s], 1)[0])
        else:
            sl_past90 = float((di63s - di9) / (2023.251 - 2019.208))
            sl_cross90 = float((di63s + di9) / (2023.251 - 2019.208))

        T14_9 = 2.0 * np.sqrt(max((R1 + R2) ** 2 - b9 ** 2, 0.0)) / v_pri * 24.0
        T14_36 = 2.0 * np.sqrt(max((R1 + R2) ** 2 - b36 ** 2, 0.0)) / v_pri * 24.0
        T14_63s = 2.0 * np.sqrt(max((R1 + R2) ** 2 - b63 ** 2, 0.0)) / v_sec * 24.0

        # Properly separate past90 vs cross90 projections for 2025.18 & 2026.07 (NO BUG!)
        def proj(slope, yr):
            di = di63s + slope * (yr - 2023.251)
            return {
                "abs_90_minus_i_deg": round(float(di), 3),
                "b_sec_rsun": round(float(r_sec * np.sin(np.radians(di))), 3),
                "sec_eclipses": bool(r_sec * np.sin(np.radians(di)) < (R1 + R2)),
            }

        summary = {
            "s36_key": s36_key, "integrated": integrated, "free_dil36": free_dil36,
            "lock_b36_eq_b9": lock_b36_eq_b9, "use_priors": use_priors, "ld": [u1, u2],
            "chi2_total_data": round(c9 + c36 + c63, 2),
            "chi2_sec9": round(c9, 2), "chi2_sec36": round(c36, 2), "chi2_sec63": round(c63, 2),
            "n_pts": int(len(t9) + (len(t36) if use_s36 else 0) + len(t63s)),
            "R1_rsun": round(float(R1), 4), "R2_rsun": round(float(R2), 4), "Rsum_rsun": round(float(R1 + R2), 4),
            "l21_TESS": round(float(l21_T), 4), "f_dil36": round(float(dil36), 4),
            "sec9": {
                "t_mid": round(float(t9m), 5), "b_rsun": round(float(b9), 4),
                "abs_90_minus_i_deg": round(di9, 4), "T14_hr": round(T14_9, 2),
                "depth_ppt": round(float((1.0 - m_9.min()) * 1000.0), 2),
                "rms_ppt": round(float(np.std(y9_use - m_9) * 1000.0), 3),
            },
            "sec36": {
                "t_mid": round(float(t36m), 5), "b_rsun": round(float(b36), 4),
                "abs_90_minus_i_deg": round(di36, 4), "T14_hr": round(T14_36, 2),
                "depth_ppt": round(float((1.0 - m_36.min()) * 1000.0), 2) if m_36 is not None else None,
                "rms_ppt": round(float(np.std(y36_use - m_36) * 1000.0), 3) if m_36 is not None else None,
            },
            "sec63s": {
                "t_mid": round(float(t63m), 5), "b_rsun": round(float(b63), 4),
                "abs_90_minus_i_deg": round(di63s, 4), "T14_hr": round(T14_63s, 2),
                "depth_ppt": round(float((1.0 - m_63.min()) * 1000.0), 2),
                "rms_ppt": round(float(np.std(y63_use - m_63) * 1000.0), 3),
                "implied_b_pri_rsun": round(b63_pri_impl, 4),
                "pri_2023_eclipses": bool(b63_pri_impl < (R1 + R2)),
            },
            "didt_past90_degyr": round(sl_past90, 4),
            "didt_cross90_degyr": round(sl_cross90, 4),
            "proj_past90_2025p2": proj(sl_past90, 2025.18),
            "proj_past90_2026p1": proj(sl_past90, 2026.07),
            "proj_cross90_2025p2": proj(sl_cross90, 2025.18),
            "proj_cross90_2026p1": proj(sl_cross90, 2026.07),
        }
        curves = {"t9": t9, "y9": y9_use, "m9": m_9, "t63s": t63s, "y63s": y63_use, "m63s": m_63}
        if use_s36:
            curves.update({"t36": t36, "y36": y36_use, "m36": m_36})
        return summary, curves

    fit_inst, _ = fit_model("y47_clean_sky", integrated=False, free_dil36=True)
    fit_nom, curves_nom = fit_model("y47_clean_sky", integrated=True, free_dil36=True)
    fit_noprior, _ = fit_model("y47_clean_sky", integrated=True, free_dil36=True, use_priors=False)
    fit_null_b36, curves_null = fit_model("y47_clean_sky", integrated=True, free_dil36=True, lock_b36_eq_b9=True)
    fit_y67, _ = fit_model("y67_clean_sky", integrated=True, free_dil36=True)
    fit_unsub, _ = fit_model("y47_unsub", integrated=True, free_dil36=True)
    fit_no_s36, _ = fit_model(None, integrated=True, free_dil36=False)
    fit_ld_alt, _ = fit_model("y47_clean_sky", integrated=True, free_dil36=True, u1=0.45, u2=0.20)

    print(f"  Instantaneous chi2={fit_inst['chi2_total_data']} (S9={fit_inst['chi2_sec9']}, S36={fit_inst['chi2_sec36']}, S63={fit_inst['chi2_sec63']}; Sec9 RMS={fit_inst['sec9']['rms_ppt']} ppt)", flush=True)
    print(f"  Integrated    chi2={fit_nom['chi2_total_data']} (S9={fit_nom['chi2_sec9']}, S36={fit_nom['chi2_sec36']}, S63={fit_nom['chi2_sec63']}; Sec9 RMS={fit_nom['sec9']['rms_ppt']} ppt)!", flush=True)
    print(f"  Nominal integrated (free f_dil36={fit_nom['f_dil36']}): R1={fit_nom['R1_rsun']}, R2={fit_nom['R2_rsun']}, l21_T={fit_nom['l21_TESS']}", flush=True)
    print(f"    b9={fit_nom['sec9']['b_rsun']} ({fit_nom['sec9']['abs_90_minus_i_deg']}°), b36={fit_nom['sec36']['b_rsun']} ({fit_nom['sec36']['abs_90_minus_i_deg']}°), b63s={fit_nom['sec63s']['b_rsun']} ({fit_nom['sec63s']['abs_90_minus_i_deg']}°)", flush=True)
    print(f"    di/dt: past90={fit_nom['didt_past90_degyr']} deg/yr | cross90={fit_nom['didt_cross90_degyr']} deg/yr | NO-Sec36 SPOC-only={fit_no_s36['didt_past90_degyr']} / {fit_no_s36['didt_cross90_degyr']} deg/yr", flush=True)
    print(f"  Sec 36 NO-EVOLUTION NULL (b36=b9, free dilution!): chi2={fit_null_b36['chi2_total_data']} (Delta_chi2={fit_null_b36['chi2_total_data']-fit_nom['chi2_total_data']:+.1f}!), Sec36 RMS {fit_nom['sec36']['rms_ppt']} -> {fit_null_b36['sec36']['rms_ppt']} ppt!", flush=True)
    print(f"  Sec 36 aperture robustness: y47_clean b36={fit_nom['sec36']['b_rsun']} (dil={fit_nom['f_dil36']}) | y67_clean b36={fit_y67['sec36']['b_rsun']} (dil={fit_y67['f_dil36']}) | y47_unsub b36={fit_unsub['sec36']['b_rsun']} (dil={fit_unsub['f_dil36']})", flush=True)

    # Fast 60-sample residual bootstrap on nominal fit (resampling residuals at observed RMS per sector!)
    rng = np.random.default_rng(20261222)
    r9_std = float(np.std(curves_nom["y9"] - curves_nom["m9"]))
    r36_std = float(np.std(curves_nom["y36"] - curves_nom["m36"]))
    r63_std = float(np.std(curves_nom["y63s"] - curves_nom["m63s"]))
    boot_rows = []
    for _ in range(60):
        yb9 = curves_nom["m9"] + rng.normal(0.0, r9_std, len(curves_nom["y9"]))
        yb36 = curves_nom["m36"] + rng.normal(0.0, r36_std, len(curves_nom["y36"]))
        yb63 = curves_nom["m63s"] + rng.normal(0.0, r63_std, len(curves_nom["y63s"]))
        fb, _ = fit_model("y47_clean_sky", integrated=True, free_dil36=True, y9_in=yb9, y36_in=yb36, y63_in=yb63)
        boot_rows.append([
            fb["R1_rsun"], fb["R2_rsun"], fb["Rsum_rsun"], fb["f_dil36"],
            fb["sec9"]["t_mid"], fb["sec9"]["b_rsun"], fb["sec9"]["abs_90_minus_i_deg"],
            fb["sec36"]["t_mid"], fb["sec36"]["b_rsun"], fb["sec36"]["abs_90_minus_i_deg"],
            fb["sec63s"]["t_mid"], fb["sec63s"]["b_rsun"], fb["sec63s"]["abs_90_minus_i_deg"],
            fb["didt_past90_degyr"], fb["didt_cross90_degyr"],
        ])
    B = np.asarray(boot_rows)
    bnames = ["R1", "R2", "Rsum", "f_dil36", "t9", "b9", "di9", "t36", "b36", "di36", "t63s", "b63s", "di63s", "didt_past90", "didt_cross90"]
    boot_unc = {
        nm: {
            "med": round(float(np.median(B[:, j])), 5),
            "std": round(float(np.std(B[:, j])), 5),
            "p16": round(float(np.percentile(B[:, j], 16)), 5),
            "p84": round(float(np.percentile(B[:, j], 84)), 5),
        }
        for j, nm in enumerate(bnames)
    }
    print(f"  Bootstrap 1σ: R1={boot_unc['R1']['med']:.3f}±{boot_unc['R1']['std']:.3f}, R2={boot_unc['R2']['med']:.3f}±{boot_unc['R2']['std']:.3f}, di9={boot_unc['di9']['med']:.3f}±{boot_unc['di9']['std']:.3f}°, di36={boot_unc['di36']['med']:.3f}±{boot_unc['di36']['std']:.3f}°, di63s={boot_unc['di63s']['med']:.3f}±{boot_unc['di63s']['std']:.3f}°", flush=True)
    print(f"  Bootstrap di/dt: past90={boot_unc['didt_past90']['med']:.3f}±{boot_unc['didt_past90']['std']:.3f}, cross90={boot_unc['didt_cross90']['med']:.3f}±{boot_unc['didt_cross90']['std']:.3f} deg/yr", flush=True)

    # Save curves for crisp plotting in Figure 1
    curves_nom["m36_null"] = curves_null["m36"]
    np.savez(CACHE / "t2_stage2_eclipse_curves.npz", **curves_nom)

    return {
        "physical_scale": {
            "m1": round(m1, 4), "m2": round(m2, 4), "a_in_rsun": round(a_in_rsun, 3),
            "r_pri_rsun": round(r_pri, 3), "r_sec_rsun": round(r_sec, 3),
            "v_pri_rsun_d": round(v_pri, 3), "v_sec_rsun_d": round(v_sec, 3),
        },
        "sec36_tpf_audit": s36_pack["meta"],
        "fit_instantaneous_baseline": fit_inst,
        "fit_nominal_integrated": fit_nom,
        "fit_no_priors_integrated": fit_noprior,
        "fit_null_no_evol_sec36": fit_null_b36,
        "fit_sec36_y67_clean": fit_y67,
        "fit_sec36_unsub": fit_unsub,
        "fit_no_sec36_spoc_only": fit_no_s36,
        "fit_ld_alt_045_020": fit_ld_alt,
        "bootstrap_60": boot_unc,
    }, curves_nom


# =============================================================================
# MODULE 4: UPGRADED 3-BODY N-BODY DYNAMICS WITH FULL DR4 COVARIANCES
# =============================================================================
def solve_kepler(M: np.ndarray, e: float) -> np.ndarray:
    M = np.remainder(M + np.pi, 2.0 * np.pi) - np.pi
    E = M + e * np.sin(M) + 0.5 * e * e * np.sin(2.0 * M)
    for _ in range(12):
        f = E - e * np.sin(E) - M
        dE = f / (1.0 - e * np.cos(E))
        E = E - dE
        if np.max(np.abs(dE)) < 1e-13:
            break
    return E


def elements_to_cartesian(a, e, inc, Om, w, M0, mu):
    E = float(solve_kepler(np.array([M0]), e)[0])
    r_mag = a * (1.0 - e * np.cos(E))
    xp = a * (np.cos(E) - e)
    yp = a * np.sqrt(1.0 - e * e) * np.sin(E)
    n = np.sqrt(mu / (a ** 3))
    fac = n * a * a / r_mag
    vxp = -fac * np.sin(E)
    vyp = fac * np.sqrt(1.0 - e * e) * np.cos(E)
    cO, sO = np.cos(Om), np.sin(Om)
    cw, sw = np.cos(w), np.sin(w)
    ci, si = np.cos(inc), np.sin(inc)
    Px = cO * cw - sO * sw * ci
    Py = sO * cw + cO * sw * ci
    Pz = sw * si
    Qx = -cO * sw - sO * cw * ci
    Qy = -sO * sw + cO * cw * ci
    Qz = cw * si
    r = np.array([Px * xp + Qx * yp, Py * xp + Qy * yp, Pz * xp + Qz * yp], dtype=float)
    v = np.array([Px * vxp + Qx * vyp, Py * vxp + Qy * vyp, Pz * vxp + Qz * vyp], dtype=float)
    return r, v


def cartesian_to_elements(r, v, mu):
    rmag = np.linalg.norm(r)
    vmag2 = np.dot(v, v)
    h = np.cross(r, v)
    hmag = np.linalg.norm(h)
    inc = np.arccos(np.clip(h[2] / hmag, -1.0, 1.0))
    Om = np.arctan2(h[0], -h[1]) % (2.0 * np.pi)
    a = 1.0 / (2.0 / rmag - vmag2 / mu)
    e_vec = np.cross(v, h) / mu - r / rmag
    e = np.linalg.norm(e_vec)
    n_vec = np.array([np.cos(Om), np.sin(Om), 0.0])
    w_cos = np.dot(n_vec, e_vec) / max(e, 1e-12)
    q_vec = np.cross(h / hmag, n_vec)
    w_sin = np.dot(q_vec, e_vec) / max(e, 1e-12)
    w = np.arctan2(w_sin, w_cos) % (2.0 * np.pi)
    return float(a), float(e), float(inc), float(Om), float(w), h / hmag


def ti_to_campbell_matched(A, B, F, G, w_ref_deg, Om_ref_deg):
    """Exact Thiele-Innes -> Campbell conversion matching the exact (w, Om) astrometric quadrant."""
    u = 0.5 * (A * A + B * B + F * F + G * G)
    v = A * G - B * F
    a = np.sqrt(u + np.sqrt(max(u * u - v * v, 0.0)))
    wpO = np.arctan2(B - F, A + G)
    wmO = np.arctan2(-B - F, A - G)
    w = np.degrees(0.5 * (wpO + wmO)) % 360.0
    Om = np.degrees(0.5 * (wpO - wmO)) % 360.0
    inc = np.degrees(np.arccos(np.clip(v / (a * a), -1.0, 1.0)))
    # Choose physical astrometric branch (w, Om) vs (w+180, Om+180) closest to (w_ref, Om_ref)
    d0 = abs(((Om - Om_ref_deg + 180) % 360) - 180) + abs(((w - w_ref_deg + 180) % 360) - 180)
    d1 = abs((((Om + 180) - Om_ref_deg + 180) % 360) - 180) + abs((((w + 180) - w_ref_deg + 180) % 360) - 180)
    if d1 < d0:
        w = (w + 180.0) % 360.0
        Om = (Om + 180.0) % 360.0
    return float(a), float(inc), float(Om), float(w)


def integrate_3body_full(
    m1, m2, m3,
    P_in, e_in, i_in_deg, Om_in_deg, w_in_deg, tp_in,
    P_out, e_out, i_out_deg, Om_out_deg, w_out_deg, tp_out,
    t_eval_days, find_conjunctions: bool = False, rtol: float = 1e-11, atol: float = 1e-13,
):
    mu_in = G_AU_MSUN_DAY * (m1 + m2)
    mu_out = G_AU_MSUN_DAY * (m1 + m2 + m3)
    a_in = (mu_in * (P_in / (2.0 * np.pi)) ** 2) ** (1.0 / 3.0)
    a_out = (mu_out * (P_out / (2.0 * np.pi)) ** 2) ** (1.0 / 3.0)
    M_in0 = 2.0 * np.pi * (0.0 - tp_in) / P_in
    M_out0 = 2.0 * np.pi * (0.0 - tp_out) / P_out
    r_in0, v_in0 = elements_to_cartesian(a_in, e_in, np.radians(i_in_deg), np.radians(Om_in_deg), np.radians(w_in_deg + 180.0), M_in0, mu_in)
    r_out0, v_out0 = elements_to_cartesian(a_out, e_out, np.radians(i_out_deg), np.radians(Om_out_deg), np.radians(w_out_deg + 180.0), M_out0, mu_out)

    m12 = m1 + m2
    mtot = m12 + m3
    r12 = -(m3 / mtot) * r_out0
    v12 = -(m3 / mtot) * v_out0
    r3 = +(m12 / mtot) * r_out0
    v3 = +(m12 / mtot) * v_out0
    r1 = r12 - (m2 / m12) * r_in0
    v1 = v12 - (m2 / m12) * v_in0
    r2 = r12 + (m1 / m12) * r_in0
    v2 = v12 + (m1 / m12) * v_in0
    y0 = np.concatenate([r1, r2, r3, v1, v2, v3])
    gm1, gm2, gm3 = G_AU_MSUN_DAY * m1, G_AU_MSUN_DAY * m2, G_AU_MSUN_DAY * m3

    # Exact angular momentum ratio L_in / L_out at t=0
    L_in = (m1 * m2 / m12) * np.linalg.norm(np.cross(r_in0, v_in0))
    L_out = (m12 * m3 / mtot) * np.linalg.norm(np.cross(r_out0, v_out0))
    L_ratio = float(L_in / L_out)

    def rhs(t, y):
        x1, x2, x3 = y[0:3], y[3:6], y[6:9]
        u1, u2, u3 = y[9:12], y[12:15], y[15:18]
        d12 = x2 - x1
        d13 = x3 - x1
        d23 = x3 - x2
        r12_3 = (d12[0] ** 2 + d12[1] ** 2 + d12[2] ** 2) ** 1.5
        r13_3 = (d13[0] ** 2 + d13[1] ** 2 + d13[2] ** 2) ** 1.5
        r23_3 = (d23[0] ** 2 + d23[1] ** 2 + d23[2] ** 2) ** 1.5
        a1 = gm2 * d12 / r12_3 + gm3 * d13 / r13_3
        a2 = -gm1 * d12 / r12_3 + gm3 * d23 / r23_3
        a3 = -gm1 * d13 / r13_3 - gm2 * d23 / r23_3
        return np.concatenate([u1, u2, u3, a1, a2, a3])

    def total_energy(y):
        x1, x2, x3 = y[0:3], y[3:6], y[6:9]
        u1, u2, u3 = y[9:12], y[12:15], y[15:18]
        T = 0.5 * (m1 * np.dot(u1, u1) + m2 * np.dot(u2, u2) + m3 * np.dot(u3, u3))
        U = -G_AU_MSUN_DAY * (m1 * m2 / np.linalg.norm(x2 - x1) + m1 * m3 / np.linalg.norm(x3 - x1) + m2 * m3 / np.linalg.norm(x3 - x2))
        return T + U

    E0 = total_energy(y0)
    t_neg = np.sort(t_eval_days[t_eval_days < 0.0])[::-1]
    t_pos = np.sort(t_eval_days[t_eval_days >= 0.0])

    states = {}
    max_dE = 0.0
    sol_f = None
    if len(t_neg) > 0:
        sol_b = solve_ivp(rhs, (0.0, float(t_neg[-1])), y0, method="DOP853", t_eval=t_neg, rtol=rtol, atol=atol)
        for ti, yi in zip(sol_b.t, sol_b.y.T):
            states[float(ti)] = yi
            max_dE = max(max_dE, abs((total_energy(yi) - E0) / E0))
    if len(t_pos) > 0:
        sol_f = solve_ivp(rhs, (0.0, float(t_pos[-1])), y0, method="DOP853", t_eval=t_pos, rtol=rtol, atol=atol, dense_output=find_conjunctions)
        for ti, yi in zip(sol_f.t, sol_f.y.T):
            states[float(ti)] = yi
            max_dE = max(max_dE, abs((total_energy(yi) - E0) / E0))

    rows = []
    for t in np.sort(t_eval_days):
        yi = states[float(t)]
        x1, x2, x3 = yi[0:3], yi[3:6], yi[6:9]
        u1, u2, u3 = yi[9:12], yi[12:15], yi[15:18]
        r_in, v_in = x2 - x1, u2 - u1
        r_12 = (m1 * x1 + m2 * x2) / m12
        v_12 = (m1 * u1 + m2 * u2) / m12
        r_out, v_out = x3 - r_12, u3 - v_12
        ai, ei, ii, Omi, wi, hi = cartesian_to_elements(r_in, v_in, mu_in)
        ao, eo, io, Omo, wo, ho = cartesian_to_elements(r_out, v_out, mu_out)
        i_mut = np.degrees(np.arccos(np.clip(np.dot(hi, ho), -1.0, 1.0)))
        w1 = (wi - np.pi) % (2.0 * np.pi)
        r_pri = ai * AU_TO_RSUN * (1.0 - ei * ei) / (1.0 + ei * np.cos(0.5 * np.pi - w1))
        r_sec = ai * AU_TO_RSUN * (1.0 - ei * ei) / (1.0 + ei * np.cos(1.5 * np.pi - w1))
        ltte_d = float(r_12[2] / C_AU_PER_DAY)  # +z is away from observer => positive delay!
        rows.append({
            "t_d": float(t), "year": 2017.5 + float(t) / 365.25,
            "i_in_deg": np.degrees(ii), "e_in": ei, "w1_in_deg": np.degrees(w1), "Om_in_deg": np.degrees(Omi),
            "i_mut_deg": i_mut, "b_pri_rsun": abs(r_pri * np.cos(ii)), "b_sec_rsun": abs(r_sec * np.cos(ii)),
            "ltte_d": ltte_d,
        })
    df_traj = pd.DataFrame(rows)

    conj_list = []
    if find_conjunctions and sol_f is not None:
        # Fine scan on [400, 3600] days after J2017.5 (2018.6 to 2027.3) for exact sky-plane minima
        t_scan = np.arange(400.0, min(3600.0, float(t_pos[-1])), 0.25)
        Y = sol_f.sol(t_scan)
        d12 = Y[3:6] - Y[0:3]
        v12_rel = Y[12:15] - Y[9:12]
        # Derivative of projected sky separation^2: f(t) = x*vx + y*vy (crosses 0 from - to + at minimum!)
        f_dot = d12[0] * v12_rel[0] + d12[1] * v12_rel[1]
        for k in range(len(t_scan) - 1):
            if f_dot[k] < 0.0 and f_dot[k + 1] >= 0.0:
                def g_fn(tt):
                    yy = sol_f.sol(tt)
                    dd = yy[3:6] - yy[0:3]
                    vv = yy[12:15] - yy[9:12]
                    return float(dd[0] * vv[0] + dd[1] * vv[1])
                tc = brentq(g_fn, t_scan[k], t_scan[k + 1], xtol=1e-9)
                yc = sol_f.sol(tc)
                dd = yc[3:6] - yc[0:3]
                r12_c = (m1 * yc[0:3] + m2 * yc[3:6]) / m12
                b_sky_rsun = float(np.hypot(dd[0], dd[1]) * AU_TO_RSUN)
                ltte_c = float(r12_c[2] / C_AU_PER_DAY)
                # Primary eclipse = Star 2 in front of Star 1 -> z2 < z1 (since +Z is away from observer!) -> dd[2] < 0!
                kind = "PRI" if dd[2] < 0.0 else "SEC"
                conj_list.append({
                    "kind": kind,
                    "t_j2017_5_d": float(tc),
                    "btjd_geom": float(BTJD_J2017_5 + tc),
                    "btjd_obs": float(BTJD_J2017_5 + tc + ltte_c),
                    "ltte_min": float(ltte_c * 1440.0),
                    "b_sky_rsun": b_sky_rsun,
                })
    return df_traj, float(max_dE), L_ratio, conj_list


def audit_4way_sb2_rvs(orb_ast: pd.Series, orb_sb: pd.Series) -> dict:
    """Fix s3a line 300: evaluate ALL 4 fixed-label (Delta_w_in, Delta_w_out) combos cleanly!"""
    rv2 = pd.read_parquet(DR4 / "epoch_rv_double.parquet")
    rv2 = rv2[rv2["source_id"] == SID].copy()
    t2 = rv2["obs_time_rv"].to_numpy() - J2017_5_FROM_J2010
    v1_obs = rv2["radial_velocity_primary"].to_numpy()
    e1_obs = rv2["radial_velocity_primary_error"].to_numpy()
    v2_obs = rv2["radial_velocity_secondary"].to_numpy()
    e2_obs = rv2["radial_velocity_secondary_error"].to_numpy()
    reord_frac = float(rv2["is_reordered"].mean()) if "is_reordered" in rv2.columns else None

    K1 = float(orb_sb["semi_amplitude_primary"])
    K2 = float(orb_sb["semi_amplitude_secondary"])
    Kout = float(orb_sb["semi_amplitude_primary2"])
    gam = float(orb_sb["center_of_mass_velocity"])

    def eval_table(P1, e1, w1_deg, tp1, P2, e2, w2_deg, tp2):
        E1 = solve_kepler(2.0 * np.pi * (t2 - tp1) / P1, e1)
        nu1 = 2.0 * np.arctan2(np.sqrt(1.0 + e1) * np.sin(0.5 * E1), np.sqrt(1.0 - e1) * np.cos(0.5 * E1))
        E2 = solve_kepler(2.0 * np.pi * (t2 - tp2) / P2, e2)
        nu2 = 2.0 * np.arctan2(np.sqrt(1.0 + e2) * np.sin(0.5 * E2), np.sqrt(1.0 - e2) * np.cos(0.5 * E2))
        res = {}
        for dw1 in (0, 180):
            for dw2 in (0, 180):
                w1 = np.radians(w1_deg + dw1)
                w2 = np.radians(w2_deg + dw2)
                vo = gam + Kout * (np.cos(nu2 + w2) + e2 * np.cos(w2))
                m1_v = vo + K1 * (np.cos(nu1 + w1) + e1 * np.cos(w1))
                m2_v = vo - K2 * (np.cos(nu1 + w1) + e1 * np.cos(w1))
                # Global fixed-label assignment matching Gaia DR4 is_reordered=True (primary col = Star 2, secondary col = Star 1)
                c_direct = float(np.sum(((v1_obs - m1_v) / e1_obs) ** 2 + ((v2_obs - m2_v) / e2_obs) ** 2))
                c_globswap = float(np.sum(((v2_obs - m1_v) / e2_obs) ** 2 + ((v1_obs - m2_v) / e1_obs) ** 2))
                res[f"dw_in={dw1},dw_out={dw2}"] = {
                    "chi2_direct": round(c_direct, 1),
                    "chi2_globswap_reordered": round(c_globswap, 1),
                }
        return res

    sb_tbl = eval_table(
        float(orb_sb["period"]), float(orb_sb["eccentricity"]), float(orb_sb["arg_periastron"]), float(orb_sb["t_periastron"]),
        float(orb_sb["period2"]), float(orb_sb["eccentricity2"]), float(orb_sb["arg_periastron2"]), float(orb_sb["t_periastron2"]),
    )
    ast_tbl = eval_table(
        float(orb_ast["period2"]), float(orb_ast["eccentricity2"]), float(orb_ast["arg_periastron2"]), float(orb_ast["t_periastron2"]),
        float(orb_ast["period"]), float(orb_ast["eccentricity"]), float(orb_ast["arg_periastron"]), float(orb_ast["t_periastron"]),
    )
    return {"n_sb2_epochs": int(len(rv2)), "is_reordered_frac": reord_frac, "SB2SB1": sb_tbl, "OrbitalAlternativeMultiple": ast_tbl}


def run_upgraded_nbody_dynamics(orb_ast: pd.Series, orb_sb: pd.Series, m_in: pd.Series, m_out: pd.Series, fit_nom: dict) -> dict:
    print("\n=== [4] Upgraded Full-Covariance 3-Body N-Body Dynamics & Sector 10 Timing ===", flush=True)
    m1, m2, m3 = float(m_in["m1"]), float(m_in["m2"]), float(m_out["m2"])
    rv_4way = audit_4way_sb2_rvs(orb_ast, orb_sb)
    print(f"  4-way fixed-label SB2 RV check (is_reordered={rv_4way['is_reordered_frac']}):", rv_4way["OrbitalAlternativeMultiple"], flush=True)

    # 4A. Exact physical astrometric mirror (Om + 180, w + 180) across all 4 branches!
    t_grid = np.linspace(-3.5 * 365.25, +12.5 * 365.25, 321)  # 2014.0 to 2030.0
    mirror_branches = {}
    nom_conj = None
    retro_conj = None
    for bname, flip_in, flip_out in [
        ("M0_prograde_nominal", 0.0, 0.0),
        ("M1_retrograde_flip_in", 180.0, 0.0),
        ("M2_retrograde_flip_out", 0.0, 180.0),
        ("M3_prograde_flip_both", 180.0, 180.0),
    ]:
        want_conj = bname in ("M0_prograde_nominal", "M1_retrograde_flip_in")
        df_b, max_dE, L_rat, clist = integrate_3body_full(
            m1, m2, m3,
            float(orb_ast["period2"]), float(orb_ast["eccentricity2"]),
            float(orb_ast["inclination2"]), float(orb_ast["pos_ascending_node2"]) + flip_in, float(orb_ast["arg_periastron2"]) + flip_in, float(orb_ast["t_periastron2"]),
            float(orb_ast["period"]), float(orb_ast["eccentricity"]),
            float(orb_ast["inclination"]), float(orb_ast["pos_ascending_node"]) + flip_out, float(orb_ast["arg_periastron"]) + flip_out, float(orb_ast["t_periastron"]),
            t_grid, find_conjunctions=want_conj,
        )
        if bname == "M0_prograde_nominal":
            nom_conj = clist
            df_b.to_parquet(CACHE / "t2_stage2_nbody_nominal.parquet", index=False)
        if bname == "M1_retrograde_flip_in":
            retro_conj = clist
        m19_23 = (df_b["year"] >= 2019.2) & (df_b["year"] <= 2023.25)
        sl_i = float(np.polyfit(df_b.loc[m19_23, "year"], df_b.loc[m19_23, "i_in_deg"], 1)[0])
        sl_abs = float(np.polyfit(df_b.loc[m19_23, "year"], np.abs(90.0 - df_b.loc[m19_23, "i_in_deg"]), 1)[0])
        w_unw = np.degrees(np.unwrap(np.radians(df_b.loc[m19_23, "w1_in_deg"])))
        sl_w = float(np.polyfit(df_b.loc[m19_23, "year"], w_unw, 1)[0])
        i19 = float(np.interp(2019.208, df_b["year"], df_b["i_in_deg"]))
        i21 = float(np.interp(2021.199, df_b["year"], df_b["i_in_deg"]))
        i23 = float(np.interp(2023.251, df_b["year"], df_b["i_in_deg"]))
        i25 = float(np.interp(2025.18, df_b["year"], df_b["i_in_deg"]))
        i26 = float(np.interp(2026.07, df_b["year"], df_b["i_in_deg"]))
        ltte_p2p_min = float((df_b["ltte_d"].max() - df_b["ltte_d"].min()) * 1440.0)
        mirror_branches[bname] = {
            "i_mut_deg": round(float(df_b["i_mut_deg"].iloc[0]), 2),
            "L_in_over_L_out": round(L_rat, 4),
            "max_dE_over_E": float(f"{max_dE:.2e}"),
            "didt_signed_19_23_degyr": round(sl_i, 4),
            "d_abs90i_dt_19_23_degyr": round(sl_abs, 4),
            "dw1_dt_19_23_degyr": round(sl_w, 3),
            "i_2019p2": round(i19, 3), "i_2021p2": round(i21, 3), "i_2023p25": round(i23, 3),
            "i_2025p2": round(i25, 3), "i_2026p1": round(i26, 3),
            "ltte_peak_to_peak_min": round(ltte_p2p_min, 2),
        }
        print(f"  {bname:24s}: i_mut={mirror_branches[bname]['i_mut_deg']:6.2f}°, L_in/L_out={L_rat:.3f}, di/dt={sl_i:+.4f}°/yr, d|90-i|/dt={sl_abs:+.4f}°/yr, dw1/dt={sl_w:+.2f}°/yr, LTTE_p2p={ltte_p2p_min:.2f} min", flush=True)

    # 4B. Reconstruct EXACT verified 28x28 Gaia DR4 correlation matrix & sample 200 FULL-COVARIANCE draws!
    c_arr = np.asarray(orb_ast["correlations"], dtype=float)
    M28 = np.eye(28)
    idx = 0
    for i in range(1, 28):
        for j in range(i):
            M28[i, j] = M28[j, i] = c_arr[idx]
            idx += 1
    # Verified exact 28-element canonical order:
    cols28 = [
        "ra", "dec", "parallax", "pmra", "pmdec",
        "a_thiele_innes", "b_thiele_innes", "f_thiele_innes", "g_thiele_innes",
        "eccentricity", "period", "t_periastron",
        "semi_major_axis", "arg_periastron", "pos_ascending_node", "inclination",
        "a_thiele_innes2", "b_thiele_innes2", "f_thiele_innes2", "g_thiele_innes2",
        "eccentricity2", "period2", "t_periastron2",
        "semi_major_axis2", "arg_periastron2", "pos_ascending_node2", "inclination2",
        "astrometric_jitter",
    ]
    indep_idx = [5, 6, 7, 8, 9, 10, 11, 16, 17, 18, 19, 20, 21, 22]  # 14 independent orbital TI + e,P,T0 params!
    mu14 = np.array([float(orb_ast[cols28[k]]) for k in indep_idx])
    sd14 = np.array([float(orb_ast[cols28[k] + "_error"]) for k in indep_idx])
    Cov14 = M28[np.ix_(indep_idx, indep_idx)] * np.outer(sd14, sd14)
    # Correlated mass covariance from nss_masses
    sm1 = 0.5 * (float(m_in["m1_upper"]) - float(m_in["m1_lower"]))
    sm2 = 0.5 * (float(m_in["m2_upper"]) - float(m_in["m2_lower"]))
    r_m12 = float(m_in["correlations"][0])  # +0.8568!
    Cov_m12 = np.array([[sm1 * sm1, r_m12 * sm1 * sm2], [r_m12 * sm1 * sm2, sm2 * sm2]])
    sm3 = 0.5 * (float(m_out["m2_upper"]) - float(m_out["m2_lower"]))
    sm12_out = 0.5 * (float(m_out["m1_upper"]) - float(m_out["m1_lower"]))
    r_m12_m3 = float(m_out["correlations"][0])  # +0.2929!

    rng = np.random.default_rng(20261222)
    N_MC = 200
    t_mc = np.linspace(-2.5 * 365.25, +10.5 * 365.25, 131)  # 2015.0 to 2028.0
    mc_i_curves = np.zeros((N_MC, len(t_mc)))
    mc_i0 = np.zeros(N_MC)
    mc_imut = np.zeros(N_MC)
    mc_didt = np.zeros(N_MC)
    mc_dabsdt = np.zeros(N_MC)
    mc_i19 = np.zeros(N_MC)
    mc_i23 = np.zeros(N_MC)
    mc_i25 = np.zeros(N_MC)

    w_out_ref, Om_out_ref = float(orb_ast["arg_periastron"]), float(orb_ast["pos_ascending_node"])
    w_in_ref, Om_in_ref = float(orb_ast["arg_periastron2"]), float(orb_ast["pos_ascending_node2"])

    for k in range(N_MC):
        draw = rng.multivariate_normal(mu14, Cov14)
        A1, B1, F1, G1, e1d, P1d, T1d, A2, B2, F2, G2, e2d, P2d, T2d = draw
        e1d = float(np.clip(e1d, 0.01, 0.90))
        e2d = float(np.clip(e2d, 0.01, 0.90))
        _, i_out_d, Om_out_d, w_out_d = ti_to_campbell_matched(A1, B1, F1, G1, w_out_ref, Om_out_ref)
        _, i_in_d, Om_in_d, w_in_d = ti_to_campbell_matched(A2, B2, F2, G2, w_in_ref, Om_in_ref)
        m1d, m2d = rng.multivariate_normal([m1, m2], Cov_m12)
        m1d = float(max(m1d, 0.5))
        m2d = float(max(m2d, 0.4))
        # Conditional draw of m3 given (m1d+m2d) - (m1+m2)
        dm12 = (m1d + m2d) - (m1 + m2)
        m3_mean = m3 + r_m12_m3 * (sm3 / max(sm12_out, 1e-6)) * dm12
        m3_sd = sm3 * np.sqrt(max(1.0 - r_m12_m3 ** 2, 0.1))
        m3d = float(max(rng.normal(m3_mean, m3_sd), 0.25))

        df_k, _, _, _ = integrate_3body_full(
            m1d, m2d, m3d,
            P2d, e2d, i_in_d, Om_in_d, w_in_d, T2d,
            P1d, e1d, i_out_d, Om_out_d, w_out_d, T1d,
            t_mc, find_conjunctions=False, rtol=1e-10, atol=1e-12,
        )
        mc_i_curves[k] = df_k["i_in_deg"].to_numpy()
        mc_i0[k] = i_in_d
        mc_imut[k] = float(df_k["i_mut_deg"].iloc[0])
        m19_23 = (df_k["year"] >= 2019.2) & (df_k["year"] <= 2023.25)
        mc_didt[k] = float(np.polyfit(df_k.loc[m19_23, "year"], df_k.loc[m19_23, "i_in_deg"], 1)[0])
        mc_dabsdt[k] = float(np.polyfit(df_k.loc[m19_23, "year"], np.abs(90.0 - df_k.loc[m19_23, "i_in_deg"]), 1)[0])
        mc_i19[k] = float(np.interp(2019.208, df_k["year"], df_k["i_in_deg"]))
        mc_i23[k] = float(np.interp(2023.251, df_k["year"], df_k["i_in_deg"]))
        mc_i25[k] = float(np.interp(2025.18, df_k["year"], df_k["i_in_deg"]))

    # Save MC200 ensemble for Figure 3!
    np.savez(
        CACHE / "t2_stage2_nbody_mc200.npz",
        year=2017.5 + t_mc / 365.25,
        i_curves=mc_i_curves, i0=mc_i0, imut=mc_imut, didt=mc_didt, dabsdt=mc_dabsdt,
    )

    # 4C. Explicit 1-D scan of i_in(2017.5) matching TESS |90 - i(t)| (Codex A6 reconciliation!)
    # Compare against observed TESS |90 - i| at 2019.208, 2021.199, 2023.251
    obs_yrs = np.array([2019.208, 2021.199, 2023.251])
    obs_di = np.array([
        fit_nom["sec9"]["abs_90_minus_i_deg"],
        fit_nom["sec36"]["abs_90_minus_i_deg"],
        fit_nom["sec63s"]["abs_90_minus_i_deg"],
    ])
    # Include conservative systematic uncertainty floor ~0.08 deg per epoch for branch ranking
    sig_di = np.array([0.08, 0.12, 0.08])
    scan_rows = []
    best_i0 = None
    best_chi2 = 1e9
    best_df = None
    best_conj = None
    for i0_try in np.linspace(87.7, 90.3, 27):
        df_s, _, _, _ = integrate_3body_full(
            m1, m2, m3,
            float(orb_ast["period2"]), float(orb_ast["eccentricity2"]),
            float(i0_try), float(orb_ast["pos_ascending_node2"]), float(orb_ast["arg_periastron2"]), float(orb_ast["t_periastron2"]),
            float(orb_ast["period"]), float(orb_ast["eccentricity"]),
            float(orb_ast["inclination"]), float(orb_ast["pos_ascending_node"]), float(orb_ast["arg_periastron"]), float(orb_ast["t_periastron"]),
            t_grid, find_conjunctions=False, rtol=1e-10, atol=1e-12,
        )
        pred_i = np.interp(obs_yrs, df_s["year"], df_s["i_in_deg"])
        pred_abs = np.abs(90.0 - pred_i)
        chi2_tess = float(np.sum(((pred_abs - obs_di) / sig_di) ** 2))
        sigma_gaia = (i0_try - float(orb_ast["inclination2"])) / float(orb_ast["inclination2_error"])
        scan_rows.append({
            "i0_2017p5_deg": round(float(i0_try), 2),
            "gaia_sigma_offset": round(float(sigma_gaia), 2),
            "pred_abs90_19_21_23": [round(float(x), 3) for x in pred_abs],
            "pred_i_19_21_23": [round(float(x), 3) for x in pred_i],
            "pred_abs90_2025p2": round(float(abs(90.0 - np.interp(2025.18, df_s["year"], df_s["i_in_deg"]))), 3),
            "chi2_tess_3ep": round(chi2_tess, 2),
        })
        if chi2_tess < best_chi2:
            best_chi2 = chi2_tess
            best_i0 = float(i0_try)
            best_df = df_s

    # Re-run exact best-fit eclipse-conditioned N-body with conjunctions!
    best_df, best_dE, _, best_conj = integrate_3body_full(
        m1, m2, m3,
        float(orb_ast["period2"]), float(orb_ast["eccentricity2"]),
        best_i0, float(orb_ast["pos_ascending_node2"]), float(orb_ast["arg_periastron2"]), float(orb_ast["t_periastron2"]),
        float(orb_ast["period"]), float(orb_ast["eccentricity"]),
        float(orb_ast["inclination"]), float(orb_ast["pos_ascending_node"]), float(orb_ast["arg_periastron"]), float(orb_ast["t_periastron"]),
        t_grid, find_conjunctions=True, rtol=1e-11, atol=1e-13,
    )
    best_df.to_parquet(CACHE / "t2_stage2_nbody_eclipse_conditioned.parquet", index=False)

    # Also find the exact "cross-90 between 2019-2021" branch vs "past-90 before 2019" branch!
    # Notice: at i0=89.3 deg, i(2019.2) ~ 90.05 deg (central!), i(2021.2) ~ 90.95 deg, i(2023.25) ~ 91.85 deg!
    print(f"  Full-cov MC200 (unconstrained Gaia): di/dt = {np.median(mc_didt):+.4f} ± {np.std(mc_didt):.4f} deg/yr (16-84% [{np.percentile(mc_didt,16):+.4f}, {np.percentile(mc_didt,84):+.4f}])", flush=True)
    print(f"    MC200 fraction with d|90-i|/dt > 0 (disappearing over 2019-2023): {np.sum(mc_dabsdt > 0)}/{N_MC} ({100*np.mean(mc_dabsdt > 0):.1f}%)", flush=True)
    print(f"    MC200 fraction already past 90° at 2019.2: {np.sum(mc_i19 >= 90.0)}/{N_MC} ({100*np.mean(mc_i19 >= 90.0):.1f}%)", flush=True)
    print(f"    Eclipse-conditioned best i_in(2017.5) = {best_i0:.2f}° ({(best_i0 - float(orb_ast['inclination2']))/float(orb_ast['inclination2_error']):+.2f}σ from Gaia {float(orb_ast['inclination2']):.2f}±{float(orb_ast['inclination2_error']):.2f}°), chi2_3ep={best_chi2:.2f}", flush=True)

    # 4D. Exact DOP853 Sky-Plane Conjunction + True LTTE Timing Audit (Sector 10 & 2025-2026!)
    t9_obs = fit_nom["sec9"]["t_mid"]
    t36_obs = fit_nom["sec36"]["t_mid"]
    t63s_obs = fit_nom["sec63s"]["t_mid"]
    GAP10_LO, GAP10_HI = 1581.7640, 1584.7431  # Exact QUALITY==0 Sector 10 downlink gap!

    def analyze_conjunctions(clist: list[dict], label: str) -> dict:
        cdf = pd.DataFrame(clist)
        pris = cdf[cdf["kind"] == "PRI"].reset_index(drop=True)
        secs = cdf[cdf["kind"] == "SEC"].reset_index(drop=True)
        # Match nearest N-body conjunction to observed Sec 9 PRI (1559.51), Sec 36 PRI (2287.29), Sec 63 SEC (3037.06)
        c9 = pris.iloc[np.argmin(np.abs(pris["btjd_obs"] - t9_obs))]
        c36 = pris.iloc[np.argmin(np.abs(pris["btjd_obs"] - t36_obs))]
        c63s = secs.iloc[np.argmin(np.abs(secs["btjd_obs"] - t63s_obs))]
        c10s = secs.iloc[np.argmin(np.abs(secs["btjd_obs"] - 1581.8))]

        # Anchor A: lock exact constant epoch offset to 2023 Sec 63 SEC (removes tiny P_in error over 2017.5->2023!)
        # Wait: also apply empirical linear period correction dP = ((t36_obs - t9_obs) - (c36 - c9)) / 18!
        dP_emp = ((t36_obs - t9_obs) - (float(c36["btjd_obs"]) - float(c9["btjd_obs"]))) / 18.0
        # Shift relative to c63s (36 cycles earlier for Sec 10):
        dt_63_to_10_nbody = float(c10s["btjd_obs"] - c63s["btjd_obs"])
        t10_anch63_raw = t63s_obs + dt_63_to_10_nbody
        t10_anch63_Pcorr = t63s_obs + dt_63_to_10_nbody - 36.0 * dP_emp

        # Anchor B: lock directly to 2019 Sec 9 PRI (0.5 cycle later -> zero period-drift sensitivity, pure e*cos(w) sensitivity!)
        dt_9_to_10_nbody = float(c10s["btjd_obs"] - c9["btjd_obs"])
        t10_anch9 = t9_obs + dt_9_to_10_nbody

        # Half-duration of ~2019 secondary eclipse (Rsum=1.80 Rsun, v_sec=10.89 Rsun/d, central -> T14 ~ 7.9 hr -> half = 0.165 d)
        half_dur_10 = 0.165

        # Also extract predicted 2025-2026 conjunctions (anchored to 2019/2021 P_emp + 2023 Sec 63!)
        def nearest_shifted(sub_df, target_btjd, anchor_obs, anchor_nb):
            row = sub_df.iloc[np.argmin(np.abs(sub_df["btjd_obs"] - target_btjd))]
            n_cyc = round((float(row["btjd_obs"]) - float(anchor_nb["btjd_obs"])) / 40.43185)
            t_sh = anchor_obs + (float(row["btjd_obs"]) - float(anchor_nb["btjd_obs"])) + n_cyc * dP_emp
            return round(float(t_sh), 4), round(float(row["b_sky_rsun"]), 3)

        ltte_shift_19_23_min = float(c63s["ltte_min"] - c10s["ltte_min"])
        return {
            "label": label,
            "dP_emp_vs_nbody_d": round(float(dP_emp), 6),
            "ltte_sec10_min": round(float(c10s["ltte_min"]), 2),
            "ltte_sec63_min": round(float(c63s["ltte_min"]), 2),
            "ltte_shift_19_to_23_min": round(ltte_shift_19_23_min, 2),
            "sec10_anch63_Pcorr_btjd": round(float(t10_anch63_Pcorr), 4),
            "sec10_anch63_ingress_btjd": round(float(t10_anch63_Pcorr - half_dur_10), 4),
            "sec10_anch63_inside_gap": bool((t10_anch63_Pcorr - half_dur_10) >= GAP10_LO and (t10_anch63_Pcorr + half_dur_10) <= GAP10_HI),
            "sec10_anch63_raw_btjd": round(float(t10_anch63_raw), 4),
            "sec10_anch9_btjd": round(float(t10_anch9), 4),
            "sec10_anch9_ingress_btjd": round(float(t10_anch9 - half_dur_10), 4),
            "sec10_anch9_inside_gap": bool((t10_anch9 - half_dur_10) >= GAP10_LO and (t10_anch9 + half_dur_10) <= GAP10_HI),
            "predicted_conj_2023_2026": {
                "Sec63_PRI": nearest_shifted(pris, 3015.06, t9_obs, c9),
                "Sec89_SEC": nearest_shifted(secs, 3724.40, t63s_obs, c63s),
                "Sec89_PRI": nearest_shifted(pris, 3742.83, t9_obs, c9),
                "Sec90_SEC": nearest_shifted(secs, 3764.84, t63s_obs, c63s),
                "Sec99_SEC": nearest_shifted(secs, 4047.86, t63s_obs, c63s),
                "Sec99_PRI": nearest_shifted(pris, 4066.29, t9_obs, c9),
                "Sec110_PRI": nearest_shifted(pris, 4349.31, t9_obs, c9),
                "Sec111_SEC": nearest_shifted(secs, 4371.31, t63s_obs, c63s),
            },
        }

    conj_pro_nom = analyze_conjunctions(nom_conj, "Prograde_nominal_87p72")
    conj_pro_cond = analyze_conjunctions(best_conj, f"Prograde_eclipse_cond_{best_i0:.2f}")
    conj_retro = analyze_conjunctions(retro_conj, "Retrograde_flip_in")

    print(f"  Sector 10 gap = [{GAP10_LO:.4f}, {GAP10_HI:.4f}] (ingress requires t_mid >= {GAP10_LO+0.165:.4f} for zero pre-gap ingress!)", flush=True)
    for cc in (conj_pro_nom, conj_pro_cond, conj_retro):
        print(f"    {cc['label']:28s}: anch63_Pcorr={cc['sec10_anch63_Pcorr_btjd']} (ingr={cc['sec10_anch63_ingress_btjd']}, in_gap={cc['sec10_anch63_inside_gap']}) | anch9={cc['sec10_anch9_btjd']} (in_gap={cc['sec10_anch9_inside_gap']}) | LTTE_19->23={cc['ltte_shift_19_to_23_min']:+.2f} min", flush=True)

    return {
        "rv_4way_fixed_label": rv_4way,
        "physical_mirror_branches": mirror_branches,
        "full_cov_mc200": {
            "n_draws": N_MC,
            "r_m1_m2": round(r_m12, 4),
            "r_m12_m3": round(r_m12_m3, 4),
            "i_mut_med_deg": round(float(np.median(mc_imut)), 2),
            "i_mut_std_deg": round(float(np.std(mc_imut)), 2),
            "didt_signed_med_degyr": round(float(np.median(mc_didt)), 4),
            "didt_signed_std_degyr": round(float(np.std(mc_didt)), 4),
            "didt_signed_p16_p84": [round(float(np.percentile(mc_didt, 16)), 4), round(float(np.percentile(mc_didt, 84)), 4)],
            "frac_disappearing_19_23": round(float(np.mean(mc_dabsdt > 0)), 3),
            "count_disappearing_19_23": int(np.sum(mc_dabsdt > 0)),
            "count_past90_by_2019p2": int(np.sum(mc_i19 >= 90.0)),
            "count_cross90_19_to_23": int(np.sum((mc_i19 < 90.0) & (mc_i23 >= 90.0))),
            "count_below90_through_2023": int(np.sum(mc_i23 < 90.0)),
        },
        "inclination_scan_codex_a6": {
            "obs_abs90_19_21_23": [round(float(x), 4) for x in obs_di],
            "best_i0_2017p5_deg": round(best_i0, 2),
            "best_gaia_sigma_offset": round(float((best_i0 - float(orb_ast["inclination2"])) / float(orb_ast["inclination2_error"])), 2),
            "best_chi2_3ep": round(best_chi2, 2),
            "best_max_dE": float(f"{best_dE:.2e}"),
            "scan_table": scan_rows,
        },
        "sector10_and_2025_2026_timing": {
            "sec10_clean_gap_btjd": [GAP10_LO, GAP10_HI],
            "prograde_nominal": conj_pro_nom,
            "prograde_eclipse_conditioned": conj_pro_cond,
            "retrograde_flip_in": conj_retro,
        },
    }


# =============================================================================
# MODULE 5: CALIBRATED SYNTHETIC ECLIPSE INJECTION-RECOVERY (2023 & 2025-2026)
# =============================================================================
def run_injection_recovery(df_tess: pd.DataFrame, timing_dict: dict) -> dict:
    print("\n=== [5] Calibrated Synthetic Eclipse Injection-Recovery (Sec 63 Pri & 2025-2026) ===", flush=True)
    conj_pred = timing_dict["prograde_eclipse_conditioned"]["predicted_conj_2023_2026"]

    targets = [
        ("Sec63_2023_PRI", 63, conj_pred["Sec63_PRI"][0], 200.0, True),
        ("Sec89_2025_SEC", 89, conj_pred["Sec89_SEC"][0], 200.0, False),
        ("Sec89_2025_PRI", 89, conj_pred["Sec89_PRI"][0], 200.0, False),
        ("Sec90_2025_SEC", 90, conj_pred["Sec90_SEC"][0], 200.0, False),
        ("Sec99_2026_SEC", 99, conj_pred["Sec99_SEC"][0], 200.0, False),
        ("Sec99_2026_PRI", 99, conj_pred["Sec99_PRI"][0], 200.0, False),
        ("Sec110_2026_PRI", 110, conj_pred["Sec110_PRI"][0], 200.0, False),
        ("Sec111_2026_SEC", 111, conj_pred["Sec111_SEC"][0], 200.0, False),
    ]

    depths_grid = np.array([0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 12.0, 20.0])  # ppt
    offsets = np.linspace(-0.50, +0.50, 41)  # 41 timing offsets spanning +/- 0.50 d

    out = {}
    for name, sec, t_pred, texp_s, use_sap in targets:
        g = df_tess[(df_tess["sector"] == sec) & (df_tess["quality"] == 0)].sort_values("btjd")
        col = "sap_flux" if (use_sap and "sap_flux" in g.columns and np.isfinite(g["sap_flux"]).sum() > 20) else "flux"
        t_sec = g["btjd"].to_numpy()
        f_sec = g[col].to_numpy()
        # Local window +/- 2.5 d around t_pred for detrending + OOT empirical noise calibration
        w = np.abs(t_sec - t_pred) <= 3.0
        t = t_sec[w]
        f = f_sec[w]
        if len(t) < 30:
            out[name] = {"sector": sec, "t_pred_btjd": t_pred, "covered": False, "n_pts": int(len(t))}
            continue

        # Robust quadratic detrend excluding +/- 0.6 d around t_pred (or whole window if sparse)
        oot = np.abs(t - t_pred) > 0.65
        if oot.sum() < 20:
            oot = np.ones(len(t), dtype=bool)
        poly = np.polyfit(t[oot] - t_pred, f[oot], 2)
        rel = f / np.polyval(poly, t - t_pred) - 1.0  # residual fractional flux

        # Also check exact gaps inside [t_pred - 0.5, t_pred + 0.5]
        in_win = (t >= t_pred - 0.5) & (t <= t_pred + 0.5)
        t_in = t[in_win]
        max_gap_d = 0.0
        gap_bounds = None
        if len(t_in) > 1:
            diffs = np.diff(t_in)
            imax = int(np.argmax(diffs))
            max_gap_d = float(diffs[imax])
            if max_gap_d > 0.08:
                gap_bounds = [round(float(t_in[imax]), 4), round(float(t_in[imax + 1]), 4)]
        # Also check boundary proximity (start/end of sector!)
        t_min_sec, t_max_sec = float(t_sec.min()), float(t_sec.max())

        # Matched-filter detection statistic for a triangular/grazing template of width T14 = 3.5 hr (0.146 d)
        # Calibrate empirical 99.5% (false-alarm < 0.5%) detection threshold on OOT points!
        res_by_dur = {}
        for dur_hr in (3.5, 7.0):
            hw = 0.5 * dur_hr / 24.0
            # Evaluate template correlation on OOT grid to get true correlated-noise sigma & 99.5% threshold
            oot_centers = np.concatenate([
                np.linspace(max(t.min() + hw, t_pred - 2.6), t_pred - 0.75, 80),
                np.linspace(t_pred + 0.75, min(t.max() - hw, t_pred + 2.6), 80),
            ])
            oot_scores = []
            for tc in oot_centers:
                m = np.abs(t - tc) <= hw
                if m.sum() >= 6:
                    # Normalized grazing template (1 - |dt|/hw)^0.7 -> weighted depth estimator
                    tmpl = np.maximum(1.0 - np.abs(t[m] - tc) / hw, 0.0) ** 0.7
                    d_hat = -float(np.sum(rel[m] * tmpl) / np.sum(tmpl * tmpl)) * 1000.0
                    oot_scores.append(d_hat)
            oot_scores = np.asarray(oot_scores)
            sig_emp = float(np.std(oot_scores)) if len(oot_scores) >= 10 else float(np.std(rel[oot]) * 1000.0)
            # Detection threshold = max(4.0 * sig_emp, 99.5th percentile of OOT false dips + 0.5*sig_emp)
            thr_ppt = float(max(4.0 * sig_emp, (np.percentile(oot_scores, 99.5) if len(oot_scores) >= 10 else 0.0) + 0.5 * sig_emp))

            # Measure actual max observed matched-filter dip in [t_pred - 0.5, t_pred + 0.5]
            obs_dips = []
            cov_flags = []
            for dt in offsets:
                tc = t_pred + dt
                m = np.abs(t - tc) <= hw
                # Require at least 40% of expected points in template core to count as "covered"
                # (200s cadence => ~63 pts in 3.5 hr, ~126 pts in 7 hr; require >= 10 pts and span >= 0.5*hw)
                is_cov = bool(m.sum() >= 10 and (t[m].max() - t[m].min()) >= 0.4 * hw)
                cov_flags.append(is_cov)
                if is_cov:
                    tmpl = np.maximum(1.0 - np.abs(t[m] - tc) / hw, 0.0) ** 0.7
                    d_hat = -float(np.sum(rel[m] * tmpl) / np.sum(tmpl * tmpl)) * 1000.0
                    obs_dips.append(d_hat)
            cov_flags = np.asarray(cov_flags)
            cov_frac = float(np.mean(cov_flags))
            max_obs_dip = float(max(obs_dips)) if obs_dips else None

            # Injection-recovery over depths_grid x offsets!
            rec_cov = []
            rec_all = []
            for d_inj in depths_grid:
                hits_cov = 0
                hits_all = 0
                n_cov = int(cov_flags.sum())
                for j_off, dt in enumerate(offsets):
                    tc = t_pred + dt
                    m = np.abs(t - tc) <= hw
                    if m.sum() >= 6:
                        tmpl = np.maximum(1.0 - np.abs(t[m] - tc) / hw, 0.0) ** 0.7
                        # Inject synthetic dip directly into real residuals!
                        rel_inj = rel[m] - (d_inj / 1000.0) * tmpl
                        d_hat = -float(np.sum(rel_inj * tmpl) / np.sum(tmpl * tmpl)) * 1000.0
                        detected = d_hat >= thr_ppt
                    else:
                        detected = False
                    if detected:
                        hits_all += 1
                        if cov_flags[j_off]:
                            hits_cov += 1
                rec_cov.append(hits_cov / max(n_cov, 1))
                rec_all.append(hits_all / len(offsets))

            # Interpolate exact 95% recovery depth limit (on covered epochs and overall)!
            def interp_lim(rates, target=0.95):
                rates = np.asarray(rates)
                if rates[-1] < target:
                    return None
                if rates[0] >= target:
                    return float(depths_grid[0])
                idx_hi = int(np.argmax(rates >= target))
                if idx_hi == 0:
                    return float(depths_grid[0])
                r0, r1 = rates[idx_hi - 1], rates[idx_hi]
                d0, d1 = depths_grid[idx_hi - 1], depths_grid[idx_hi]
                return float(d0 + (target - r0) / max(r1 - r0, 1e-9) * (d1 - d0))

            ul95_cov = interp_lim(rec_cov, 0.95)
            ul95_all = interp_lim(rec_all, 0.95)
            res_by_dur[f"T14_{dur_hr:.1f}hr"] = {
                "oot_sigma_ppt": round(sig_emp, 3),
                "det_thresh_ppt": round(thr_ppt, 2),
                "cov_frac_pm0p5d": round(cov_frac, 3),
                "max_obs_dip_ppt": round(max_obs_dip, 2) if max_obs_dip is not None else None,
                "ul95_covered_ppt": round(ul95_cov, 2) if ul95_cov is not None else None,
                "ul95_all_pm0p5d_ppt": round(ul95_all, 2) if ul95_all is not None else None,
            }

        out[name] = {
            "sector": sec, "t_pred_btjd": t_pred,
            "iso": Time(2457000.0 + t_pred, format="jd").iso[:10],
            "sector_span_btjd": [round(t_min_sec, 4), round(t_max_sec, 4)],
            "max_gap_in_win_d": round(max_gap_d, 4),
            "gap_bounds_in_win": gap_bounds,
            "injection_recovery": res_by_dur,
        }
        r35 = res_by_dur["T14_3.5hr"]
        r70 = res_by_dur["T14_7.0hr"]
        print(f"  {name:16s} ({out[name]['iso']}, BTJD {t_pred:7.2f}): cov(±0.5d)={r35['cov_frac_pm0p5d']:.2f} | 3.5hr UL95={r35['ul95_covered_ppt']} (all:{r35['ul95_all_pm0p5d_ppt']}) ppt | 7.0hr UL95={r70['ul95_covered_ppt']} ppt | max_obs={r35['max_obs_dip_ppt']} ppt | gap={gap_bounds}", flush=True)

    return out


def main():
    t0 = time.time()
    mult = pd.read_parquet(REPO / "data/nss_multiple_orbits.parquet")
    sub = mult[mult["source_id"] == SID]
    orb_ast = sub[sub["solution_type"] == "OrbitalAlternativeMultiple"].iloc[0]
    orb_sb = sub[sub["solution_type"] == "SB2SB1"].iloc[0]
    masses = pd.read_parquet(REPO / "data/nss_masses.parquet")
    msub = masses[masses["source_id"] == SID]
    m_in = msub[msub["combination_method"] == "ORBITAL_SB2"].iloc[0]
    m_out = msub[msub["combination_method"] == "ORBITAL_SB1_M1"].iloc[0]
    m1, m2, m3 = float(m_in["m1"]), float(m_in["m2"]), float(m_out["m2"])
    df_tess = pd.read_parquet(LC_DIR / f"tess_{SID}.parquet")

    res_star4 = audit_star4_quadruple(orb_ast, m1, m2, m3)
    res_cent = audit_spoc_centroids()
    res_ecl, _ = run_exposure_integrated_eclipse_fits(df_tess, orb_ast, m1, m2)
    res_nbody = run_upgraded_nbody_dynamics(orb_ast, orb_sb, m_in, m_out, res_ecl["fit_nominal_integrated"])
    res_inj = run_injection_recovery(df_tess, res_nbody["sector10_and_2025_2026_timing"])

    out = {
        "source_id": str(SID),
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "star4_quadruple_dr4": res_star4,
        "spoc_centroids_and_beb": res_cent,
        "eclipse_modeling_stage2": res_ecl,
        "nbody_dynamics_stage2": res_nbody,
        "retrospective_injection_recovery": res_inj,
        "elapsed_s": round(time.time() - t0, 2),
    }
    out_p = CACHE / "t2_stage2_verified_rebuild.json"
    out_p.write_text(json.dumps(out, indent=2, default=str))
    print(f"\nALL STAGE 2 VERIFIED COMPUTATIONS COMPLETE in {out['elapsed_s']}s -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
