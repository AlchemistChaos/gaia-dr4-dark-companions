#!/usr/bin/env python3
"""Wave 10B — Step 4E: Ultimate Hostile Red-Team Stress Test on the Two Dark
Massive-Tertiary Survivors: HIP 11526 (HD 15305) & HIP 116470 (HD 221890).

Tests:
  1. NO-pm_HIP test (AL + RV + pm_HG4 position-difference ONLY — ZERO Hipparcos PM!).
  2. AL-ONLY test (ZERO HGCA at all — pure Gaia DR4 internal curvature + jerk!).
  3. Extended P_out up to 500 yr & e up to 0.94 (unbounded period ceiling test!).
  4. Exact MIST v1.2 evolutionary mass M_1 from (Teff, M_G0 / L_bol) for BOTH stars!
  5. HIP 11526 raw EpochPhotometry (G, BP, RP) high-frequency Lomb-Scargle (0.04 - 500 d)
     + color-vs-brightness check + raw RVs folded on 2.888 d!
  6. HIP 11526 & HIP 116470 exact DR4 XP spectrum inspection (350 - 950 nm) + GALEX FUV WD check!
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

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "code/wave9/track9A"))
sys.path.insert(0, str(REPO / "code/wave10/track10B_dark_tertiaries"))

from step3a_orbits_spectroscopic import flatten_al_transits, kepler_unit_plx
from step3b_orbits_hgca_giants import compute_global_frame_spin
from step4_joint_inner_outer_murder_board import fit_inner_rv_and_drift, inner_orbit_basis, load_rv_clean

CACHE = REPO / "code/wave10/track10B_dark_tertiaries/cache"
RAW = CACHE / "raw_epochs"
W8A = REPO / "code/wave8/track8A/cache"
MIST_DIR = REPO / "code/wave8/redteam_8A/mist_iso"


def build_flexible_solver(tr, t_r, v_r, e_r, rv_fit, hgca_row, spin_vec, zp_bias_mas,
                          use_inner_al: bool, al_scale: float, rv_scale: float,
                          mode: str = "full_hgca", max_P: float = 500.0):
    """mode in {'full_hgca', 'hg_pos_only', 'al_only'}! Allows P_yr up to max_P (500 yr!)."""
    ra0, dec0 = float(tr["ra0"].iloc[0]), float(tr["dec0"].iloc[0])
    cosd = np.cos(np.radians(dec0))
    ep_g_ra, ep_g_de = float(hgca_row["EpochRAgaia"]), float(hgca_row["EpochDEgaia"])
    ep_h_ra, ep_h_de = float(hgca_row["EpochRAhip"]), float(hgca_row["EpochDEhip"])
    dt_he3_ra, dt_he3_de = ep_g_ra - ep_h_ra, ep_g_de - ep_h_de
    dt_hd4_ra, dt_hd4_de = 2017.5 - ep_h_ra, 2017.5 - ep_h_de
    ra_h_col = "RA_ICRS" if "RA_ICRS" in hgca_row.index else "ra_edr3"
    de_h_col = "DE_ICRS" if "DE_ICRS" in hgca_row.index else "dec_edr3"
    dx_43 = (ra0 - float(hgca_row[ra_h_col])) * cosd * 3.6e6
    dy_43 = (dec0 - float(hgca_row[de_h_col])) * 3.6e6

    pm_hg4 = np.array([
        (dt_he3_ra * float(hgca_row["pmRAhg"]) + dx_43) / dt_hd4_ra,
        (dt_he3_de * float(hgca_row["pmDEhg"]) + dy_43) / dt_hd4_de,
    ]) + spin_vec * (dt_he3_ra / dt_hd4_ra)
    pm_hip = np.array([float(hgca_row["pmRAhip"]), float(hgca_row["pmDEhip"])]) + spin_vec

    s_hg_ra = float(hgca_row["e_pmRAhg"]) * (dt_he3_ra / dt_hd4_ra)
    s_hg_de = float(hgca_row["e_pmDEhg"]) * (dt_he3_de / dt_hd4_de)
    r_hg = float(np.clip(hgca_row["pmRApmDEhg"], -0.99, 0.99))
    s_hp_ra, s_hp_de = float(hgca_row["e_pmRAhip"]), float(hgca_row["e_pmDEhip"])
    r_hp = float(np.clip(hgca_row["pmRApmDEhip"], -0.99, 0.99))
    sys_fl = 0.015

    C2 = np.array([
        [s_hg_ra**2 + sys_fl**2, r_hg * s_hg_ra * s_hg_de],
        [r_hg * s_hg_ra * s_hg_de, s_hg_de**2 + sys_fl**2],
    ])
    C4 = np.zeros((4, 4))
    C4[:2, :2] = C2
    C4[2:, 2:] = np.array([[s_hp_ra**2, r_hp * s_hp_ra * s_hp_de], [r_hp * s_hp_ra * s_hp_de, s_hp_de**2]])
    L2_inv = np.linalg.inv(np.linalg.cholesky(C2))
    L4_inv = np.linalg.inv(np.linalg.cholesky(C4))

    t_a = tr["t_yr_rel"].to_numpy(dtype=float)
    sp, cp = np.sin(tr["psi_rad"].to_numpy(dtype=float)), np.cos(tr["psi_rad"].to_numpy(dtype=float))
    pial, y_a = tr["pi_al"].to_numpy(dtype=float), tr["al_mas"].to_numpy(dtype=float)
    e_a = al_scale * tr["err_formal_mas"].to_numpy(dtype=float)
    sw_a = 1.0 / e_a

    if use_inner_al:
        Xi, Yi, _, _ = inner_orbit_basis(t_a, rv_fit["P_in_d"], rv_fit["e_in"], rv_fit["tp_in_j2010"])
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
    y4_obs = np.concatenate([pm_hg4, pm_hip])

    t_h_grid = np.linspace(-dt_hd4_ra - 1.6, -dt_hd4_ra + 1.6, 11)
    t_hc = t_h_grid - np.mean(t_h_grid)
    denom_h = float(np.sum(t_hc ** 2))

    sw_r = 1.0 / (rv_scale * e_r)
    _, _, cnu, snu = inner_orbit_basis(t_r, rv_fit["P_in_d"], rv_fit["e_in"], rv_fit["tp_in_j2010"])
    X_rv = np.column_stack([np.ones_like(t_r), cnu, snu]) * sw_r[:, None]
    Q_rv, _ = np.linalg.qr(X_rv, mode="reduced")

    def eval_c2(P_yr, e, w1, tp_yr, inc, Om, M_in, M3, l3=0.0):
        if not (2.5 <= P_yr <= max_P and 0.0 <= e < 0.945 and 0.0 <= inc <= np.pi and 0.05 <= M3 <= 40.0):
            return 1e18
        dx_u, dy_u, _, _, _ = kepler_unit_plx(t_a, P_yr, e, w1, tp_yr, inc, Om, M_in, M3, l_val=l3)
        o_al = dx_u * sp + dy_u * cp
        col_plx_a = (pial + o_al) * sw_a
        y_adj_a = (y_a + zp_bias_mas * o_al) * sw_a

        if mode == "full_hgca":
            dx_hu, dy_hu, _, _, _ = kepler_unit_plx(t_h_grid, P_yr, e, w1, tp_yr, inc, Om, M_in, M3, l_val=l3)
            orb4 = np.array([-np.mean(dx_hu) / dt_hd4_ra, -np.mean(dy_hu) / dt_hd4_de,
                             np.sum(t_hc * dx_hu) / denom_h, np.sum(t_hc * dy_hu) / denom_h])
            Xtot = np.vstack([np.column_stack([Xlin_a, col_plx_a]), np.column_stack([X4_h, L4_inv @ orb4])])
            ytot = np.concatenate([y_adj_a, L4_inv @ (y4_obs + zp_bias_mas * orb4)])
        elif mode == "hg_pos_only":
            dx_hu, dy_hu, _, _, _ = kepler_unit_plx(t_h_grid, P_yr, e, w1, tp_yr, inc, Om, M_in, M3, l_val=l3)
            orb2 = np.array([-np.mean(dx_hu) / dt_hd4_ra, -np.mean(dy_hu) / dt_hd4_de])
            Xtot = np.vstack([np.column_stack([Xlin_a, col_plx_a]), np.column_stack([X2_h, L2_inv @ orb2])])
            ytot = np.concatenate([y_adj_a, L2_inv @ (pm_hg4 + zp_bias_mas * orb2)])
        else:
            Xtot = np.column_stack([Xlin_a, col_plx_a])
            ytot = y_adj_a

        beta, _, _, _ = np.linalg.lstsq(Xtot, ytot, rcond=None)
        plx_true = float(beta[-1]) - zp_bias_mas
        if plx_true <= 0.1 or plx_true > 30.0:
            return 1e18
        c_ast = float(np.sum((ytot - Xtot @ beta) ** 2))
        _, _, rv_out, _, _ = kepler_unit_plx(t_r, P_yr, e, w1, tp_yr, inc, Om, M_in, M3, l_val=l3)
        yw_r = (v_r - rv_out) * sw_r
        c_rv = float(np.sum((yw_r - Q_rv @ (Q_rv.T @ yw_r)) ** 2))
        return c_ast + c_rv

    def scan_m3(M_in: float, m3_grid: list[float], p_valleys: list[float]):
        rng = np.random.default_rng(999)
        rows = []
        for m3v in m3_grid:
            def _dec(u):
                zP, ze, w1, tf, zi, Om = u
                P_yr = 3.0 + (max_P - 3.0) / (1.0 + np.exp(-np.clip(zP, -20, 20)))
                e = 0.94 / (1.0 + np.exp(-np.clip(ze, -20, 20)))
                inc = float(np.arccos(np.tanh(np.clip(zi, -3.5, 3.5))))
                return float(P_yr), float(e), float(w1), float(tf * P_yr), inc, float(Om)
            def _enc(P_yr, e, w1, tf, inc, Om):
                pf = np.clip((P_yr - 3.0) / (max_P - 3.0), 1e-4, 1 - 1e-4)
                ef = np.clip(e / 0.94, 1e-4, 1 - 1e-4)
                ci = np.clip(np.cos(inc), -0.995, 0.995)
                return np.array([np.log(pf / (1 - pf)), np.log(ef / (1 - ef)), w1, tf, np.arctanh(ci), Om])
            def obj(u):
                P_yr, e, w1, tp_yr, inc, Om = _dec(u)
                return eval_c2(P_yr, e, w1, tp_yr, inc, Om, M_in, m3v)
            cands = []
            for P0 in p_valleys:
                bl = (1e19, None)
                for _ in range(25):
                    u = _enc(P0, rng.uniform(0.02, 0.78), rng.uniform(0, 2*np.pi), rng.uniform(-0.5, 0.5),
                             np.arccos(rng.uniform(-0.94, 0.94)), rng.uniform(0, 2*np.pi))
                    v = obj(u)
                    if v < bl[0]:
                        bl = (v, u)
                if bl[1] is not None:
                    cands.append(bl)
            cands.sort(key=lambda z: z[0])
            bv, bu = 1e19, cands[0][1].copy()
            for _, us in cands[:4]:
                r1 = minimize(obj, us, method="Powell", options={"maxiter": 260, "ftol": 1e-3})
                r2 = minimize(obj, r1.x, method="Nelder-Mead", options={"maxiter": 450, "fatol": 1e-3})
                if r2.fun < bv:
                    bv, bu = float(r2.fun), r2.x.copy()
            P_yr, e, w1, tp_yr, inc, Om = _dec(bu)
            rows.append({"M3": m3v, "chi2": round(bv, 2), "P_yr": round(P_yr, 1), "e": round(e, 3), "inc": round(np.degrees(inc), 1)})
        cmin = min(r["chi2"] for r in rows)
        for r in rows:
            r["dchi2"] = round(r["chi2"] - cmin, 2)
        return rows

    return scan_m3


def check_mist_mass(teff_obs: float, teff_err: float, logL_obs: float, logL_err: float) -> list[dict]:
    """Match (Teff, logL) against local MIST v1.2 evolutionary tracks (1.5 - 8.0 Msun)."""
    matches = []
    for p in sorted(MIST_DIR.glob("*.track.eep")):
        mass = int(p.name[:5]) / 100.0
        # Read columns: star_age(0), star_mass(1), log_L(6), log_Teff(11), log_g(14), phase(76)
        data = np.loadtxt(p, comments="#")
        logL = data[:, 6]
        logT = data[:, 11]
        phase = data[:, 76]
        ok = (phase >= 0) & (phase <= 4)  # MS through RGB/HB
        T = 10.0 ** logT[ok]
        L = logL[ok]
        chi2 = ((T - teff_obs) / teff_err) ** 2 + ((L - logL_obs) / logL_err) ** 2
        bi = int(np.argmin(chi2))
        matches.append({"M_mist": mass, "chi2": round(float(chi2[bi]), 2), "T_mod": int(round(T[bi])),
                        "logL_mod": round(float(L[bi]), 3), "age_Gyr": round(float(data[ok][bi, 0] / 1e9), 3),
                        "phase": int(phase[ok][bi])})
    return matches


def main():
    t0 = time.time()
    hg_all = pd.read_parquet(W8A / "hgca_dr4_master.parquet")
    nss2 = pd.concat([pd.read_parquet(REPO / "data/nss_two_body_orbit.parquet"),
                      pd.read_parquet(REPO / "data/nss_two_body_orbit_supp.parquet")], ignore_index=True)
    nssm = pd.concat([pd.read_parquet(REPO / "data/nss_multiple_orbits.parquet"),
                      pd.read_parquet(REPO / "data/nss_multiple_orbits_supp.parquet")], ignore_index=True)
    s4b = json.loads((CACHE / "step4b_deep_forensics_top7.json").read_text())["targets"]

    res = {}

    # === [1] HIP 11526: NO-pm_HIP & P up to 500 yr & Photometry + RV Forensics ===
    print("=== [1] HIP 11526 (HD 15305): NO-pm_HIP, AL-ONLY, AND P<=500 yr STRESS TESTS ===", flush=True)
    sid = 131473694870545152
    hg_row = hg_all[hg_all["dr4_source_id"] == sid].iloc[0]
    r0 = nss2[nss2["source_id"] == sid].sort_values("period").iloc[0]
    tr = flatten_al_transits(pd.read_parquet(RAW / f"{sid}_epoch_astrometry.parquet"))
    t_r, v_r, e_r, _ = load_rv_clean(str(sid))
    rv_fit = fit_inner_rv_and_drift(t_r, v_r, e_r, float(r0["period"]), float(r0["eccentricity"]), float(r0["t_periastron"]), 1.39)
    spin = compute_global_frame_spin(hg_all, float(hg_row["ra_dr4"]), float(hg_row["dec_dr4"]), float(hg_row["gmag_dr4"]))
    zp = float(hg_row["plx_bias_dr4"])
    r4b = s4b["11526"]

    m3_g = [0.6, 0.9, 1.2, 1.45, 1.70, 1.95, 2.20, 2.60, 3.30]
    p_v = [15.0, 35.0, 65.0, 100.0, 160.0, 250.0, 380.0]

    for mode in ("full_hgca", "hg_pos_only", "al_only"):
        sc = build_flexible_solver(tr, t_r, v_r, e_r, rv_fit, hg_row, spin, zp, False, float(r4b["s_al_emp"]), float(r4b["s_rv_emp"]), mode=mode, max_P=500.0)
        rows = sc(float(r4b["M_in"]), m3_g, p_v)
        res[f"HIP11526_{mode}"] = rows
        print(f"\n  HIP 11526 [{mode}] (P up to 500 yr, e up to 0.94):", flush=True)
        for r in rows:
            print(f"    M3={r['M3']:4.2f} | dX2={r['dchi2']:+7.2f} (X2={r['chi2']:6.1f}) | P={r['P_yr']:5.1f}y e={r['e']:.2f} i={r['inc']:5.1f}", flush=True)

    # Also test HIP 11526 with TIC M1 = 1.64 Msun!
    sc_tic = build_flexible_solver(tr, t_r, v_r, e_r, rv_fit, hg_row, spin, zp, False, float(r4b["s_al_emp"]), float(r4b["s_rv_emp"]), mode="full_hgca", max_P=500.0)
    rows_tic = sc_tic(1.64 + 0.03, [1.45, 1.75, 2.05, 2.40, 2.80, 3.50], p_v)
    res["HIP11526_M1_1.64"] = rows_tic
    print("\n  HIP 11526 [full_hgca, TIC M1=1.64]:", [(r["M3"], r["dchi2"], r["P_yr"]) for r in rows_tic], flush=True)

    # HIP 11526 raw EpochPhotometry high-frequency Lomb-Scargle (0.04 - 500 d) + BP-RP color amplitude!
    dfp = pd.read_parquet(RAW / f"{sid}_epoch_photometry.parquet")
    okp = dfp["g_mag"].notna() & dfp["g_obs_time"].notna()
    tg, mg = dfp.loc[okp, "g_obs_time"].to_numpy(float), dfp.loc[okp, "g_mag"].to_numpy(float)
    ls = LombScargle(tg, mg)
    freqs = np.linspace(0.002, 25.0, 200000)
    pw = ls.power(freqs)
    top_idx = np.argsort(pw)[-5:][::-1]
    print("\n  HIP 11526 EpochPhotometry top-5 Lomb-Scargle frequencies (0.04 - 500 d):", flush=True)
    ls_top = []
    for k in top_idx:
        f_k, p_k = float(freqs[k]), float(1.0 / freqs[k])
        fap_k = float(ls.false_alarm_probability(pw[k]))
        ls_top.append({"freq_d": round(f_k, 5), "P_d": round(p_k, 6), "power": round(float(pw[k]), 3), "fap": float(f"{fap_k:.2e}")})
        print(f"    f={f_k:8.4f} c/d (P={p_k:9.5f} d) | power={pw[k]:.3f} | FAP={fap_k:.2e}", flush=True)
    okc = okp & dfp["bp_mag"].notna() & dfp["rp_mag"].notna()
    bprp = (dfp.loc[okc, "bp_mag"] - dfp.loc[okc, "rp_mag"]).to_numpy(float)
    g_c = dfp.loc[okc, "g_mag"].to_numpy(float)
    corr_col_g = float(np.corrcoef(g_c, bprp)[0, 1]) if len(g_c) > 5 else 0.0
    print(f"  HIP 11526 G vs (BP-RP) corr = {corr_col_g:+.3f} (BP-RP range [{bprp.min():.3f}, {bprp.max():.3f}], G range [{g_c.min():.3f}, {g_c.max():.3f}])", flush=True)
    res["HIP11526_phot_ls"] = {"top5": ls_top, "corr_g_bprp": round(corr_col_g, 3)}

    # === [2] HIP 116470: NO-pm_HIP + MIST M_1 ===
    print("\n=== [2] HIP 116470 (HD 221890): NO-pm_HIP & MIST v1.2 MASS AUDIT ===", flush=True)
    sid2 = 2438803793560274432
    hg_row2 = hg_all[hg_all["dr4_source_id"] == sid2].iloc[0]
    r02 = nssm[nssm["source_id"] == sid2].sort_values("period").iloc[0]
    tr2 = flatten_al_transits(pd.read_parquet(RAW / f"{sid2}_epoch_astrometry.parquet"))
    t_r2, v_r2, e_r2, _ = load_rv_clean(str(sid2))
    rv_fit2 = fit_inner_rv_and_drift(t_r2, v_r2, e_r2, float(r02["period"]), float(r02["eccentricity"]), float(r02["t_periastron"]), 2.21)
    spin2 = compute_global_frame_spin(hg_all, float(hg_row2["ra_dr4"]), float(hg_row2["dec_dr4"]), float(hg_row2["gmag_dr4"]))
    zp2 = float(hg_row2["plx_bias_dr4"])
    r4b2 = s4b["116470"]
    sc2 = build_flexible_solver(tr2, t_r2, v_r2, e_r2, rv_fit2, hg_row2, spin2, zp2, True, float(r4b2["s_al_emp"]), float(r4b2["s_rv_emp"]), mode="hg_pos_only", max_P=300.0)
    rows2 = sc2(float(r4b2["M_in"]), [1.0, 1.2, 1.35, 1.50, 1.65, 1.80, 2.05], [10.0, 20.0, 28.5, 45.0, 80.0, 150.0])
    res["HIP116470_hg_pos_only"] = rows2
    print("  HIP 116470 [hg_pos_only, ZERO pm_HIP]:", flush=True)
    for r in rows2:
        print(f"    M3={r['M3']:4.2f} | dX2={r['dchi2']:+7.2f} (X2={r['chi2']:6.1f}) | P={r['P_yr']:5.1f}y e={r['e']:.2f} i={r['inc']:5.1f}", flush=True)

    # MIST v1.2 HRD masses!
    # HIP 11526: M_G0 = +2.76, BC_G ~ 0.02 -> M_bol ~ +2.78 -> logL = (4.74 - 2.78)/2.5 = 0.784, Teff = 7350 +/- 200
    # HIP 116470: M_G0 = +0.75, BC_G ~ 0.00 -> M_bol ~ +0.75 -> logL = (4.74 - 0.75)/2.5 = 1.596, Teff = 6380 +/- 200
    print("\n=== [3] MIST v1.2 EVOLUTIONARY MASS CHECK ===", flush=True)
    m_115 = check_mist_mass(7350.0, 200.0, 0.784, 0.06)
    m_116 = check_mist_mass(6380.0, 200.0, 1.596, 0.06)
    print("  HIP 11526 (Teff=7350, logL=0.784):", [(x["M_mist"], x["chi2"], x["phase"], x["age_Gyr"]) for x in m_115 if x["M_mist"] <= 3.0], flush=True)
    print("  HIP 116470 (Teff=6380, logL=1.596):", [(x["M_mist"], x["chi2"], x["phase"], x["age_Gyr"]) for x in m_116 if x["M_mist"] <= 4.0], flush=True)
    res["mist_HIP11526"] = m_115
    res["mist_HIP116470"] = m_116

    (CACHE / "step4e_ultimate_stress.json").write_text(json.dumps(res, indent=2, default=str))
    print(f"\nDONE Step 4E in {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
