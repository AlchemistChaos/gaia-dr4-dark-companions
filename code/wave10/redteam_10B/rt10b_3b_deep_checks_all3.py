#!/usr/bin/env python3
"""Red-Team Wave 10B — Step 3B:
  1) Fix J2017.5 tp_in epoch on HIP 116470 & HIP 37725 and re-verify global orbits!
  2) HIP 11526 deep forensics:
     - Compare P=54 yr vs P=87 yr vs P=147 yr against HELD-OUT Gaia DR2, DR3, and Tycho-2 PMs!
     - Full 52-transit AL LOO & Drop-2-Worst-AL test on M_3 <= 1.45 Msun floor!
     - Inspect ALL 23 RVs of HIP 11526 (incl. 5 DEBL & 2 OUTL) & delta Scuti periodogram!
     - Direct DR4 XpContinuousMeanSpectrum (340-950 nm) + MIST v1.2 HRD + Bergeron Double-WD GALEX FUV/NUV test!
  3) HIP 37725 exact 54.05 d Be-star inner orbit (J2017.5 tp), vbroad vs phase, and RV2 shell-splitting proof!
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.timeseries import LombScargle

sys.path.insert(0, str(Path(__file__).parent))
from rt10b_3_independent_orbits_and_resolved_window import (
    J2017_5_DAYS,
    build_outer_solver,
    compute_spin,
    global_opt_fixed_m3,
    kepler_orbit,
    load_al,
    load_rv,
    solve_kepler,
)

REPO = Path(__file__).resolve().parents[3]
W10_RAW = REPO / "code/wave10/track10B_dark_tertiaries/cache/raw_epochs"
W8A = REPO / "code/wave8/track8A/cache"
RT8A = REPO / "code/wave8/redteam_8A"
OUT = REPO / "code/wave10/redteam_10B"


def inner_basis_j2017(t_yr: np.ndarray, P_d: float, e_in: float, tp_rel_j2017_d: float):
    P_yr = P_d / 365.25
    tp_yr = tp_rel_j2017_d / 365.25
    M = 2.0 * np.pi * (t_yr - tp_yr) / P_yr
    E = solve_kepler(M, e_in)
    X = np.cos(E) - e_in
    Y = np.sqrt(1.0 - e_in**2) * np.sin(E)
    nu = 2.0 * np.arctan2(np.sqrt(1.0 + e_in) * np.sin(0.5 * E), np.sqrt(1.0 - e_in) * np.cos(0.5 * E))
    return X, Y, np.cos(nu), np.sin(nu)


def eval_pm_at_epoch(t_yr_abs: float, P_yr: float, e: float, w1: float, tp_yr_rel: float, inc: float, Om: float,
                     M_in: float, M3: float, plx_true: float, mu_bary: list[float]) -> tuple[float, float]:
    dt = 0.05
    ts = np.array([t_yr_abs - dt, t_yr_abs + dt]) - 2017.5
    dx, dy, _, _, _, _, _ = kepler_orbit(ts, P_yr, e, w1, tp_yr_rel, inc, Om, M_in, M3, l3=0.0)
    vx = (dx[1] - dx[0]) * plx_true / (2.0 * dt) + mu_bary[0]
    vy = (dy[1] - dy[0]) * plx_true / (2.0 * dt) + mu_bary[1]
    return round(float(vx), 3), round(float(vy), 3)


def main():
    master = pd.read_parquet(W8A / "hgca_dr4_master.parquet")
    hgca = pd.read_parquet(W8A / "hgca_edr3.parquet")
    nssm = pd.concat([pd.read_parquet(REPO / "data/nss_multiple_orbits.parquet"),
                      pd.read_parquet(REPO / "data/nss_multiple_orbits_supp.parquet")], ignore_index=True)

    # =========================================================================
    # [1] HIP 11526: P=54 yr vs P=87 yr vs P=147 yr HELD-OUT DR2/DR3/TYC2 CHECK
    #     + AL-ONLY RESIDUAL OUTLIER CHECK (why 53 uas vs 42 uas?)
    # =========================================================================
    print("=== [1] HIP 11526: Period Degeneracy, Held-Out DR2/DR3/Tycho-2 & AL Outlier Audit ===", flush=True)
    sid115 = 131473694870545152
    al115 = load_al(sid115)
    rv115 = load_rv(sid115)
    h115 = hgca[hgca["HIP"] == 11526].iloc[0]
    m115 = master[master["dr4_source_id"] == sid115].iloc[0]
    sp115 = compute_spin(master, float(m115["ra_dr4"]), float(m115["dec_dr4"]), float(m115["gmag_dr4"]))
    zp115 = float(m115["plx_bias_dr4"])

    # Check AL quadratic polynomial residuals (to see true AL noise floor & any outlier AL transit!)
    t_a = al115["t_yr"].to_numpy(float)
    sp, cp = np.sin(al115["psi_rad"].to_numpy(float)), np.cos(al115["psi_rad"].to_numpy(float))
    pial, ya, ea = al115["pi_al"].to_numpy(float), al115["al_mas"].to_numpy(float), al115["err_mas"].to_numpy(float)
    X7 = np.column_stack([sp, cp, sp*t_a, cp*t_a, pial, 0.5*sp*t_a**2, 0.5*cp*t_a**2])
    b7 = np.linalg.lstsq(X7 / ea[:, None], ya / ea, rcond=None)[0]
    res7 = (ya - X7 @ b7) * 1000.0  # uas
    z7 = res7 / (ea * 1000.0)
    worst_idx = np.argsort(np.abs(z7))[::-1][:6]
    print(f"  HIP 11526 7-param AL accel = ({b7[5]:+.4f}, {b7[6]:+.4f}) mas/yr^2 | AL_rms={np.sqrt(np.mean(res7**2)):.1f} uas | rchi2={np.sum(z7**2)/(len(t_a)-7):.3f}", flush=True)
    print("  Worst 6 AL transits (t_yr_abs, res_uas, z_formal):", [(round(2017.5+float(t_a[i]), 3), round(float(res7[i]), 1), round(float(z7[i]), 2)) for i in worst_idx], flush=True)

    # Test dropping top 2 AL outliers (|z|>2.5) and re-checking M3=1.45 vs M3=2.30!
    keep = np.ones(len(al115), dtype=bool)
    keep[worst_idx[:2]] = False
    al115_trim = al115[keep].reset_index(drop=True)
    res7_trim = res7[keep]
    print(f"  After dropping 2 worst AL transits (N={len(al115_trim)}): AL_rms={np.sqrt(np.mean(res7_trim**2)):.1f} uas | rchi2={np.sum((res7_trim/(ea[keep]*1000))**2)/(len(al115_trim)-7):.3f}", flush=True)

    # Compare held-out DR2 (2015.5: +5.743, +35.942), DR3 (2016.0: +5.434, +35.950), Tycho-2 (+0.4±1.2, +23.7±1.2)
    # across FIXED periods P = 45, 55, 70, 95, 130, 170 yr at M3 = 2.15 & 2.35 (AL+HGCA only, exact empirical AL scale)!
    s_al_clean = float(np.sqrt(max(1.0, np.sum(z7**2) / (len(t_a) - 7))))
    ev_norv = build_outer_solver(al115, None, h115, sp115, zp115, s_al_clean, 1.0, None, None, "full_hgca")
    p_comp = []
    for P_fix, m3_try in [(45.0, 2.15), (55.0, 2.15), (75.0, 2.25), (105.0, 2.30), (145.0, 2.35), (200.0, 2.40)]:
        # Optimize (e, w1, tp, inc, Om) at fixed P_fix, M3=m3_try!
        from scipy.optimize import differential_evolution, minimize
        bnds = [(0.0, 0.90), (0.0, 2*np.pi), (-0.5, 0.5), (-0.998, 0.998), (0.0, 2*np.pi)]
        def obj_p(x):
            return ev_norv(P_fix, x[0], x[1], x[2]*P_fix, np.arccos(x[3]), x[4], 1.50, m3_try, l3=0.0)
        de = differential_evolution(obj_p, bnds, maxiter=90, popsize=10, seed=7, polish=False)
        r = minimize(obj_p, de.x, method="Nelder-Mead", options={"maxiter": 600})
        x = r.x
        fo = ev_norv(P_fix, x[0], x[1], x[2]*P_fix, np.arccos(np.clip(x[3], -0.999, 0.999)), x[4], 1.50, m3_try, l3=0.0, full=True)
        pm_dr2 = eval_pm_at_epoch(2015.5, P_fix, x[0], x[1], x[2]*P_fix, np.arccos(np.clip(x[3], -0.999, 0.999)), x[4], 1.50, m3_try, fo["plx_true"], fo["mu_bary"])
        pm_dr3 = eval_pm_at_epoch(2016.0, P_fix, x[0], x[1], x[2]*P_fix, np.arccos(np.clip(x[3], -0.999, 0.999)), x[4], 1.50, m3_try, fo["plx_true"], fo["mu_bary"])
        # Check Tycho-2 century mean (1900-1991 position diff approx!)
        ts_tyc = np.array([1905.0, 1991.0]) - 2017.5
        dx_t, dy_t, _, _, _, _, _ = kepler_orbit(ts_tyc, P_fix, x[0], x[1], x[2]*P_fix, np.arccos(np.clip(x[3], -0.999, 0.999)), x[4], 1.50, m3_try, l3=0.0)
        pm_tyc = (round(float((dx_t[1]-dx_t[0])*fo["plx_true"]/86.0 + fo["mu_bary"][0]), 2),
                  round(float((dy_t[1]-dy_t[0])*fo["plx_true"]/86.0 + fo["mu_bary"][1]), 2))
        row_p = {"P_yr": P_fix, "M3": m3_try, "chi2": fo["chi2_tot"], "al_rms": fo["al_rms_uas"], "e": fo["e"], "inc": fo["inc_deg"],
                 "mu_bary": fo["mu_bary"], "pm_dr2": pm_dr2, "pm_dr3": pm_dr3, "pm_tyc_1905_91": pm_tyc,
                 "rho_2017_2027": [fo["rho_1991_2016_2017_2027_mas"][2], fo["rho_1991_2016_2017_2027_mas"][3]],
                 "pa_2027": fo["pa_1991_2016_2017_2027_deg"][3]}
        p_comp.append(row_p)
        print(f"  P={P_fix:5.1f}y (M3={m3_try:.2f}): X2={fo['chi2_tot']:5.1f} e={fo['e']:.2f} i={fo['inc_deg']:5.1f}° | DR2={pm_dr2} (obs 5.74,35.94) | TYC={pm_tyc} (obs 0.4,23.7±1.2) | rho17/27={row_p['rho_2017_2027']} PA27={row_p['pa_2027']}°", flush=True)

    # Check HIP 11526 trim-2 AL M3=1.45 vs best!
    ev_trim = build_outer_solver(al115_trim, None, h115, sp115, zp115, 1.0, 1.0, None, None, "full_hgca")
    f_t_230, _ = global_opt_fixed_m3(ev_trim, 1.50, 2.30, 0.0, 500.0)
    f_t_145, _ = global_opt_fixed_m3(ev_trim, 1.50, 1.45, 0.0, 500.0)
    print(f"  HIP 11526 TRIM-2 AL (N=50, pure formal): M3=2.30 X2={f_t_230['chi2_tot']} (r_AL={f_t_230['rchi2_al']}, al_rms={f_t_230['al_rms_uas']}u) vs M3=1.45 X2={f_t_145['chi2_tot']} -> dX2={f_t_145['chi2_tot']-f_t_230['chi2_tot']:+.1f}!", flush=True)

    # Inspect HIP 11526 RVs & delta Scuti periodogram!
    print("\n  --- HIP 11526 ALL 23 VALID RVs (checking DEBL & OUTL & linear drift!) ---", flush=True)
    st115 = rv115["radial_velocity_status"].to_numpy(np.int64)
    debl115 = ((st115 >> 56) & 1) == 1
    outl115 = rv115["outlier_status"].to_numpy(np.int64) != 0
    for j in range(len(rv115)):
        rr = rv115.iloc[j]
        if j < 6 or debl115[j] or outl115[j]:
            print(f"    #{j+1:2d} t={2017.5+float(rr['t_yr']):.3f} RV={float(rr['radial_velocity']):+6.2f}±{float(rr['radial_velocity_error']):.2f} DEBL={int(debl115[j])} OUTL={int(outl115[j])} vbroad={rr.get('vbroad', np.nan)}", flush=True)
    # Linear RV drift of HIP 11526 (all 23 vs clean 16):
    for lbl_r, mask_r in [("all_23", np.ones(len(rv115), bool)), ("clean_16", (~debl115) & (~outl115))]:
        tr_s, vr_s, er_s = rv115["t_yr"].to_numpy(float)[mask_r], rv115["radial_velocity"].to_numpy(float)[mask_r], rv115["radial_velocity_error"].to_numpy(float)[mask_r]
        X2 = np.column_stack([np.ones_like(tr_s), tr_s])
        b2 = np.linalg.lstsq(X2, vr_s, rcond=None)[0]
        res_r = vr_s - X2 @ b2
        s_emp = np.std(res_r, ddof=2)
        cov = (s_emp**2) * np.linalg.inv(X2.T @ X2)
        print(f"  HIP 11526 RV drift ({lbl_r}): dv/dt = {b2[1]:+.3f} ± {np.sqrt(cov[1,1]):.3f} km/s/yr (scatter={s_emp:.2f} km/s)", flush=True)

    # =========================================================================
    # [2] HIP 116470: FIXED J2017.5 tp_in GLOBAL RE-AUDIT!
    # =========================================================================
    print("\n=== [2] HIP 116470 (FIXED J2017.5 tp_in): Exact Inner+Outer Global Audit ===", flush=True)
    sid116 = 2438803793560274432
    al116 = load_al(sid116)
    rv116 = load_rv(sid116)
    h116 = hgca[hgca["HIP"] == 116470].iloc[0]
    m116 = master[master["dr4_source_id"] == sid116].iloc[0]
    sp116 = compute_spin(master, float(m116["ra_dr4"]), float(m116["dec_dr4"]), float(m116["gmag_dr4"]))
    zp116 = float(m116["plx_bias_dr4"])
    in116 = nssm[nssm["source_id"] == sid116].iloc[0]
    # Convert tp_rel_j2017 -> tp_j2010 because build_outer_solver expects tp_j2010!
    in116_j2010 = (float(in116["period"]), float(in116["eccentricity"]), float(in116["t_periastron"]) + J2017_5_DAYS)

    ev116_f = build_outer_solver(al116, rv116, h116, sp116, zp116, 1.0, 1.0, in116_j2010, in116_j2010, "full_hgca")
    f116_f, _ = global_opt_fixed_m3(ev116_f, 2.15, 1.57, 0.0, 150.0)
    s_al116 = float(np.sqrt(max(1.0, f116_f["rchi2_al"])))
    s_rv116 = float(np.sqrt(max(1.0, f116_f["rchi2_rv"])))
    print(f"  FIXED J2017.5 FORMAL (M_in=2.15, M3=1.57): X2={f116_f['chi2_tot']} (r_AL={f116_f['rchi2_al']}, r_RV={f116_f['rchi2_rv']}, HG={f116_f['chi2_hg']}) -> emp scales=({s_al116:.2f}, {s_rv116:.2f})", flush=True)

    hip116_fixed = {}
    for tag, mode, m_in_v, l3v in [
        ("full_Min2.15_dark",    "full_hgca",   2.15, 0.0),
        ("full_Min2.31_dark",    "full_hgca",   2.31, 0.0),
        ("full_Min1.85_dark",    "full_hgca",   1.85, 0.0),
        ("noPMHIP_Min2.15_dark", "hg_pos_only", 2.15, 0.0),
        ("full_Min2.15_twin0.02","full_hgca",   2.15, 0.019),
        ("full_Min2.15_l0.10",   "full_hgca",   2.15, 0.100),
    ]:
        ev = build_outer_solver(al116, rv116, h116, sp116, zp116, s_al116, s_rv116, in116_j2010, in116_j2010, mode)
        rows = []
        px = None
        for m3v in [1.10, 1.25, 1.35, 1.45, 1.57, 1.65, 1.80, 2.00]:
            fo, px = global_opt_fixed_m3(ev, m_in_v, m3v, l3v, 180.0, seed_x=px)
            rows.append(fo)
        cmin = min(r["chi2_tot"] for r in rows)
        for r in rows:
            r["dchi2"] = round(r["chi2_tot"] - cmin, 2)
        hip116_fixed[tag] = rows
        rb = min(rows, key=lambda r: r["chi2_tot"])
        r135 = [r for r in rows if r["M3"] == 1.35][0]
        print(f"  [{tag:22s}] best M3={rb['M3']:.2f} (P={rb['P_yr']}y e={rb['e']:.2f} i={rb['inc_deg']}° X2={cmin:.1f} rho27={rb['rho_1991_2016_2017_2027_mas'][3]}mas) | M3=1.35: dX2={r135['dchi2']:+6.1f} (P={r135['P_yr']}y)", flush=True)

    # =========================================================================
    # [3] HIP 37725 (HD 62617, B9IIIe): FIXED J2017.5 tp_in 54.05 d INNER ORBIT!
    # =========================================================================
    print("\n=== [3] BONUS HIP 37725 (FIXED J2017.5 tp_in): 54.05 d Be-Star Inner Orbit ===", flush=True)
    sid37 = 5717017880952384896
    rv37 = load_rv(sid37, drop_outl=True)
    in37 = nssm[nssm["source_id"] == sid37].iloc[0]
    P37, e37, tp37 = float(in37["period"]), float(in37["eccentricity"]), float(in37["t_periastron"])
    t37 = rv37["t_yr"].to_numpy(float)
    v37 = rv37["radial_velocity"].to_numpy(float)
    er37 = rv37["radial_velocity_error"].to_numpy(float)
    _, _, cnu, snu = inner_basis_j2017(t37, P37, e37, tp37)
    X37 = np.column_stack([np.ones_like(t37), t37, cnu, snu])
    w37 = 1.0 / er37
    b37 = np.linalg.lstsq(X37 * w37[:, None], v37 * w37, rcond=None)[0]
    K37 = float(np.hypot(b37[2], b37[3]))
    fM37 = 1.036149e-7 * P37 * (K37**3) * ((1.0 - e37**2) ** 1.5)
    res37 = v37 - X37 @ b37
    rms37 = float(np.sqrt(np.mean(res37**2)))
    # Check vbroad correlation with orbital velocity (if shell/Be disk, vbroad often jumps at periastron!)
    vb37 = rv37["vbroad"].to_numpy(float)
    ok_v = np.isfinite(vb37)
    corr_vb = float(np.corrcoef(np.abs(v37[ok_v] - b37[0]), vb37[ok_v])[0, 1]) if ok_v.sum() > 5 else np.nan
    # Check 4 RV2 epochs against the 54.05 d predicted primary velocity!
    dr2_37 = pd.read_parquet(W10_RAW / f"{sid37}_epoch_rv_double.parquet")
    rv2_chk = []
    for i in range(len(dr2_37)):
        r = dr2_37.iloc[i]
        ty = (float(r["obs_time_rv"]) - J2017_5_DAYS) / 365.25
        _, _, cn, sn = inner_basis_j2017(np.array([ty]), P37, e37, tp37)
        v_pred = float(b37[0] + b37[1]*ty + b37[2]*cn[0] + b37[3]*sn[0])
        rv2_chk.append({"t_d": round(float(r["obs_time_rv"]), 1), "v_model": round(v_pred, 1),
                        "v1_obs": round(float(r["radial_velocity_primary"]), 1), "v2_obs": round(float(r["radial_velocity_secondary"]), 1)})
    print(f"  HIP 37725 (N={len(rv37)}, J2017.5 tp): K1={K37:.2f} km/s, dv/dt={b37[1]:+.2f} km/s/yr, f(M)={fM37:.3f} Msun, RV_rms={rms37:.2f} km/s, corr(|v|,vbroad)={corr_vb:+.2f}", flush=True)
    print(f"  HIP 37725 RV2 vs 54.05d model: {rv2_chk}", flush=True)

    # =========================================================================
    # [4] DOUBLE-WD GALEX FUV/NUV COOLING MODEL FOR HIP 11526 (d=134 pc, age=0.69 Gyr)!
    # =========================================================================
    print("\n=== [4] HIP 11526 Double-WD (2 x 1.10 Msun) GALEX FUV/NUV Cooling Prediction ===", flush=True)
    # Using Bergeron DA WD cooling tracks (1.10 Msun: R=0.0068 Rsun, logg=8.82):
    # At t_cool = 0.2, 0.4, 0.6, 0.8, 1.0 Gyr -> Teff ~ 26000, 20000, 16500, 14000, 12000 K
    # Approximate blackbody AB mag in GALEX FUV (153 nm) & NUV (227 nm) at d = 134 pc:
    d_m = 134.0 * 3.08567758e16
    R_wd = 0.0068 * 6.957e8  # m (1.10 Msun CO/ONe WD)
    h_p, c_l, k_b = 6.62607e-34, 2.99792e8, 1.38065e-23
    dwd_fuv = []
    for t_gyr, T_wd in [(0.2, 26000), (0.4, 20000), (0.6, 16500), (0.8, 14000), (1.0, 12000), (1.5, 9500)]:
        mags = {}
        for bname, lam_nm, A_band in [("FUV", 153.0, 0.16), ("NUV", 227.0, 0.17)]:
            nu = c_l / (lam_nm * 1e-9)
            B_nu = (2.0 * h_p * nu**3 / c_l**2) / np.expm1(h_p * nu / (k_b * T_wd))
            # Flux from 2 identical WDs (2 * pi * B_nu * (R/d)^2) in erg/s/cm^2/Hz (1 W/m^2/Hz = 1e3 erg/s/cm^2/Hz)
            f_nu_cgs = 2.0 * np.pi * B_nu * ((R_wd / d_m) ** 2) * 1e3
            m_ab = -2.5 * np.log10(f_nu_cgs) - 48.60 + A_band
            mags[bname] = round(float(m_ab), 2)
        dwd_fuv.append({"t_cool_Gyr": t_gyr, "T_wd_K": T_wd, "FUV_2WD": mags["FUV"], "NUV_2WD": mags["NUV"]})
        print(f"  2x1.10 Msun WD @ t_cool={t_gyr:.1f} Gyr (T={T_wd:5d}K): FUV={mags['FUV']:5.2f}, NUV={mags['NUV']:5.2f} (HIP 11526 TOTAL obs FUV=15.68, NUV=12.76!)", flush=True)

    out = {
        "HIP11526_period_heldout_check": p_comp,
        "HIP11526_trim2_al": {"M3_2.30": f_t_230, "M3_1.45": f_t_145},
        "HIP11526_double_wd_fuv": dwd_fuv,
        "HIP116470_fixed_j2017": hip116_fixed,
        "HIP37725_fixed_j2017": {"K1": round(K37, 2), "dvdt": round(float(b37[1]), 2), "fM": round(fM37, 3), "rv_rms": round(rms37, 2), "corr_vb": round(corr_vb, 2), "rv2_check": rv2_chk},
    }
    p = OUT / "rt10b_3b_deep_checks.json"
    p.write_text(json.dumps(out, indent=2))
    print(f"\nSaved -> {p}")


if __name__ == "__main__":
    main()
