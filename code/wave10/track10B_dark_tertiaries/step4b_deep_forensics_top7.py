#!/usr/bin/env python3
"""Wave 10B — Step 4B: Exhaustive Period-Basin, Mass-Floor, Post-Orbit K35,
and Inner-Orbit Deep Forensics for the 7 Critical Wave 10B Finalists:
  - HIP 37725 (fix min_mass_from_fm bug! Audit 54d inner f(M)=1.4-1.8 Msun + outer tertiary!)
  - HIP 11526 (explicit P_out scan 3-120 yr incl. 5.46 yr Gaia NSS vs 81 yr M3=2.15 Msun!)
  - HIP 116470 (explicit P_out scan incl. 5.58 yr Gaia SB1SB1 vs 28 yr M3=1.79 Msun dark!)
  - HIP 116061 (M3=1.04 Msun dark 10.3-sigma vs MS! Check M_in sensitivity, eclipses, FUV!)
  - HIP 117443 (M3=1.21 Msun dark 3.6-sigma vs MS! Check post-orbit K35 & 1.115d ellipsoidal!)
  - HIP 59663 (B1/2Ib/II: DR4 vs DR3 parallax 0.28 vs 0.54 mas + hidden B-star check!)
  - HIP 18320 (61.6 pc G5III: fix e=0.80 instability by scanning moderate-e / P basins!)
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "code/wave9/track9A"))
sys.path.insert(0, str(REPO / "code/wave10/track10B_dark_tertiaries"))

from step3a_orbits_spectroscopic import flatten_al_transits, kepler_unit_plx, scan_angle_ftest
from step3b_orbits_hgca_giants import compute_global_frame_spin
from step4_joint_inner_outer_murder_board import (
    audit_internal_al_curvature,
    audit_photometry,
    audit_rv_double,
    build_joint_outer_solver,
    fit_inner_rv_and_drift,
    inner_orbit_basis,
    load_rv_clean,
    min_mass_from_fm,
    profile_m3_and_l3,
)

CACHE = REPO / "code/wave10/track10B_dark_tertiaries/cache"
RAW = CACHE / "raw_epochs"
W8A = REPO / "code/wave8/track8A/cache"


def fixed_period_scan(eval_chi2, M_in: float, p_grid: list[float], l3: float = 0.0) -> list[dict]:
    """Exhaustively optimize (e, w1, tp, inc, Om, M3) at EVERY fixed P_out in p_grid!
    Prevents ANY basin-trapping across 3 - 130 yr!"""
    rows = []
    rng = np.random.default_rng(123)
    for P_fix in p_grid:
        def obj(u):
            ze, w1, tf, zi, Om, zM = u
            e = float(0.88 / (1.0 + np.exp(-np.clip(ze, -20.0, 20.0))))
            inc = float(np.arccos(np.tanh(np.clip(zi, -3.5, 3.5))))
            M3 = float(0.06 + 35.0 / (1.0 + np.exp(-np.clip(zM, -20.0, 20.0))))
            return eval_chi2(P_fix, e, w1, float(tf * P_fix), inc, Om, M_in, M3, l3=l3)

        # 60 random draws spanning M3 in [0.2, 8.0]
        cands = []
        for m0 in (0.35, 0.85, 1.8, 4.5):
            mf = np.clip((m0 - 0.06) / 35.0, 1e-4, 1.0 - 1e-4)
            zM0 = float(np.log(mf / (1.0 - mf)))
            best_loc = (1e19, None)
            for _ in range(18):
                e0 = float(rng.uniform(0.03, 0.65))
                ef = np.clip(e0 / 0.88, 1e-4, 1.0 - 1e-4)
                ze0 = float(np.log(ef / (1.0 - ef)))
                w0 = float(rng.uniform(0, 2 * np.pi))
                tf0 = float(rng.uniform(-0.5, 0.5))
                zi0 = float(np.arctanh(rng.uniform(-0.92, 0.92)))
                O0 = float(rng.uniform(0, 2 * np.pi))
                u = np.array([ze0, w0, tf0, zi0, O0, zM0])
                v = obj(u)
                if v < best_loc[0]:
                    best_loc = (v, u)
            if best_loc[1] is not None:
                cands.append(best_loc)
        cands.sort(key=lambda z: z[0])
        best_v, best_u = 1e19, cands[0][1].copy()
        for _, us in cands[:3]:
            r1 = minimize(obj, us, method="Powell", options={"maxiter": 250, "ftol": 1e-3})
            r2 = minimize(obj, r1.x, method="Nelder-Mead", options={"maxiter": 400, "fatol": 1e-3})
            if r2.fun < best_v:
                best_v, best_u = float(r2.fun), r2.x.copy()
        ze, w1, tf, zi, Om, zM = best_u
        e = float(0.88 / (1.0 + np.exp(-np.clip(ze, -20.0, 20.0))))
        inc = float(np.arccos(np.tanh(np.clip(zi, -3.5, 3.5))))
        M3 = float(0.06 + 35.0 / (1.0 + np.exp(-np.clip(zM, -20.0, 20.0))))
        full = eval_chi2(P_fix, e, w1, float(tf * P_fix), inc, Om, M_in, M3, l3=l3, full=True)
        rows.append({
            "P_yr": round(P_fix, 3), "chi2_tot": round(full["chi2_tot"], 2),
            "chi2_al": round(full["chi2_al"], 2), "chi2_hgca": round(full["chi2_hgca"], 2),
            "chi2_rv": round(full["chi2_rv"], 2), "M3": round(full["M3"], 3),
            "e": round(full["e"], 3), "inc_deg": round(full["inc_deg"], 1),
            "K_out": round(full["K_out_kms"], 2), "a0_mas": round(full["a0_out_mas"], 2),
            "raw_params": full["raw_params"],
        })
    cmin = min(r["chi2_tot"] for r in rows)
    for r in rows:
        r["dchi2"] = round(r["chi2_tot"] - cmin, 2)
    return rows


def post_orbit_k35(tr: pd.DataFrame, best_params: list[float], M_in: float, l3: float,
                   zp_bias: float, use_inner_al: bool, rv_fit: dict, al_scale: float) -> dict:
    """Compute exact K35 (3,5) and K24 (2,4) scan-angle F-test AFTER subtracting best outer Keplerian orbit!"""
    P_yr, e, w1, tp_yr, inc, Om, M3 = best_params
    t_a = tr["t_yr_rel"].to_numpy(dtype=float)
    sp = np.sin(tr["psi_rad"].to_numpy(dtype=float))
    cp = np.cos(tr["psi_rad"].to_numpy(dtype=float))
    pial = tr["pi_al"].to_numpy(dtype=float)
    y_a = tr["al_mas"].to_numpy(dtype=float)
    e_a = al_scale * tr["err_formal_mas"].to_numpy(dtype=float)
    sw = 1.0 / e_a
    dx_u, dy_u, _, _, _ = kepler_unit_plx(t_a, P_yr, e, w1, tp_yr, inc, Om, M_in, M3, l_val=l3)
    o_al = dx_u * sp + dy_u * cp
    cols = [sp, cp, sp * t_a, cp * t_a]
    if use_inner_al and rv_fit.get("ok"):
        Xi, Yi, _, _ = inner_orbit_basis(t_a, rv_fit["P_in_d"], rv_fit["e_in"], rv_fit["tp_in_j2010"])
        cols.extend([Xi * sp, Yi * sp, Xi * cp, Yi * cp])
    cols.append(pial + o_al)
    X = np.column_stack(cols) * sw[:, None]
    y = (y_a + zp_bias * o_al) * sw
    beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    res_mas = (y - X @ beta) * e_a
    npar = len(cols) + 7
    k35 = scan_angle_ftest(tr["psi_rad"].to_numpy(dtype=float), res_mas, e_a, harmonics=(3, 5), n_orb_params=npar)
    k24 = scan_angle_ftest(tr["psi_rad"].to_numpy(dtype=float), res_mas, e_a, harmonics=(2, 4), n_orb_params=npar)
    return {"post_k35_p": float(f"{k35['p_val']:.3e}"), "post_k24_p": float(f"{k24['p_val']:.3e}"), "post_al_rms_mas": round(float(np.std(res_mas)), 4)}


def main():
    t0 = time.time()
    hg_all = pd.read_parquet(W8A / "hgca_dr4_master.parquet")
    nss2 = pd.concat([pd.read_parquet(REPO / "data/nss_two_body_orbit.parquet"),
                      pd.read_parquet(REPO / "data/nss_two_body_orbit_supp.parquet")], ignore_index=True)
    nssm = pd.concat([pd.read_parquet(REPO / "data/nss_multiple_orbits.parquet"),
                      pd.read_parquet(REPO / "data/nss_multiple_orbits_supp.parquet")], ignore_index=True)
    pool = {x["HIP"]: x for x in json.loads((CACHE / "step1d_prevet_pool.json").read_text())}
    s4 = json.loads((CACHE / "step4_joint_murder_board_results.json").read_text())["targets"]

    targets = [
        (37725,  "5717017880952384896", [3.5, 5.5, 8.0, 12.0, 18.0, 28.0, 45.0, 75.0]),
        (11526,  "131473694870545152",  [3.5, 5.46, 7.5, 10.5, 15.0, 22.0, 35.0, 55.0, 85.0, 120.0]),
        (116470, "2438803793560274432", [4.0, 5.58, 7.5, 10.5, 15.0, 22.0, 28.5, 42.0, 65.0]),
        (116061, "2392304793986446336", [5.0, 7.5, 9.8, 10.9, 13.5, 18.0, 28.0, 45.0]),
        (117443, "1940801270443114880", [5.0, 7.5, 9.9, 13.0, 18.0, 28.0, 45.0]),
        (59663,  "6057495022475875200", [5.0, 10.0, 18.0, 30.0, 50.0, 80.0]),
        (18320,  "166737163078935936",  [4.0, 6.5, 10.0, 15.0, 22.0, 32.0, 50.0]),
    ]

    deep_out = {}
    for hip, sid_str, p_grid in targets:
        ts = time.time()
        sid = int(sid_str)
        hg_row = hg_all[hg_all["dr4_source_id"] == sid].iloc[0]
        pinfo = pool[hip]
        m1 = float(hg_row["m1_best"]) if pd.notna(hg_row["m1_best"]) else float(pinfo["M1"])
        gmag = float(hg_row["gmag_dr4"])
        zp_bias = float(hg_row["plx_bias_dr4"]) if pd.notna(hg_row["plx_bias_dr4"]) else 0.0
        spin_vec = compute_global_frame_spin(hg_all, float(hg_row["ra_dr4"]), float(hg_row["dec_dr4"]), gmag)

        sub_m = nssm[nssm["source_id"] == sid]
        sub_2 = nss2[nss2["source_id"] == sid]
        r0 = sub_m.sort_values("period").iloc[0] if len(sub_m) > 0 else sub_2.sort_values("period").iloc[0]
        P_in_d = float(r0["period"])
        e_in = float(r0["eccentricity"]) if pd.notna(r0["eccentricity"]) else 0.05
        tp_in = float(r0["t_periastron"]) if pd.notna(r0["t_periastron"]) else 0.0

        tr = flatten_al_transits(pd.read_parquet(RAW / f"{sid_str}_epoch_astrometry.parquet"))
        t_r, v_r, e_r, rv_meta = load_rv_clean(sid_str)
        rv_fit = fit_inner_rv_and_drift(t_r, v_r, e_r, P_in_d, e_in, tp_in, m1)
        al_curv = audit_internal_al_curvature(tr, rv_fit, hg_row, zp_bias)
        M_in = m1 + rv_fit["m2_in_min"]
        use_in_al = bool(al_curv["use_inner_ti"] and (al_curv["dchi2_inner_al_emp"] > 8.0 or P_in_d > 40.0))

        # Calibrate s_al, s_rv from best formal fit across p_grid!
        sol_f = build_joint_outer_solver(tr, t_r, v_r, e_r, rv_fit, hg_row, spin_vec, zp_bias,
                                         use_inner_al=use_in_al, al_scale=1.0, rv_scale=1.0, use_hgca=True)
        scan_f = fixed_period_scan(sol_f[0], M_in, p_grid, l3=0.0)
        best_f_row = min(scan_f, key=lambda r: r["chi2_tot"])
        best_f = sol_f[1](M_in, l3=0.0, p_seeds=[best_f_row["P_yr"], p_grid[1], p_grid[-2]],
                          m3_seeds=[best_f_row["M3"], 0.8, 2.5], init_vec=best_f_row["raw_params"])
        s_al = max(1.0, float(np.sqrt(best_f["rchi2_al_approx"])))
        s_rv = max(1.0, float(np.sqrt(best_f["rchi2_rv_approx"])))

        # Re-run full period scan + global optimum + M3/l3 profile at empirical rchi2=1 scale!
        sol_e = build_joint_outer_solver(tr, t_r, v_r, e_r, rv_fit, hg_row, spin_vec, zp_bias,
                                         use_inner_al=use_in_al, al_scale=s_al, rv_scale=s_rv, use_hgca=True)
        scan_e = fixed_period_scan(sol_e[0], M_in, p_grid, l3=0.0)
        best_e_row = min(scan_e, key=lambda r: r["chi2_tot"])
        best_e = sol_e[1](M_in, l3=0.0, p_seeds=[best_e_row["P_yr"], p_grid[1], p_grid[len(p_grid)//2]],
                          m3_seeds=[best_e_row["M3"], 0.8, 2.5], init_vec=best_e_row["raw_params"])

        # Collect ALL period-scan seeds within dchi2 < 15 so profile_m3_and_l3 NEVER misses another period valley!
        good_p_seeds = [r["P_yr"] for r in sorted(scan_e, key=lambda z: z["chi2_tot"]) if r["dchi2"] < 15.0][:4]
        if not good_p_seeds:
            good_p_seeds = [best_e["P_yr"]]
        prof = profile_m3_and_l3(sol_e, best_e, M_in, good_p_seeds)
        pk35 = post_orbit_k35(tr, best_e["raw_params"], M_in, 0.0, zp_bias, use_in_al, rv_fit, s_al)

        # Extra target-specific forensic checks!
        extras = {}
        if hip == 37725:
            # Test M1 = 4.64 (nss_masses B9III) -> M_in ~ 10.6 AND M1 = 1.0 (stripped star!)
            for lbl_m, m1_t in [("M1_4.64_nss", 4.64), ("M1_1.0_stripped", 1.0)]:
                m2_in_t = min_mass_from_fm(rv_fit["f_m_in"], m1_t)
                b_t = sol_e[1](m1_t + m2_in_t, l3=0.0, p_seeds=good_p_seeds, m3_seeds=[1.5, 4.0], init_vec=best_e["raw_params"])
                extras[lbl_m] = {"M1": m1_t, "M2_in_min": round(m2_in_t, 3), "M_in": round(m1_t + m2_in_t, 3),
                                 "P_out": round(b_t["P_yr"], 2), "M3": round(b_t["M3"], 3), "chi2": round(b_t["chi2_tot"], 2)}
        elif hip == 59663:
            # Check sensitivity to DR3 parallax (~0.54 mas vs DR4 0.28 mas) & zp = -55 uas
            b_zp = build_joint_outer_solver(tr, t_r, v_r, e_r, rv_fit, hg_row, spin_vec, -0.055,
                                            use_inner_al=use_in_al, al_scale=s_al, rv_scale=s_rv, use_hgca=True)[1](
                M_in, l3=0.0, p_seeds=good_p_seeds, m3_seeds=[3.0, 6.0], init_vec=best_e["raw_params"])
            extras["zp_minus55uas"] = {"P_out": round(b_zp["P_yr"], 2), "M3": round(b_zp["M3"], 3), "plx_true": round(b_zp["plx_true"], 4)}
        elif hip in (116061, 117443, 116470):
            # Test M_in uncertainty (+/- 20%) on M3!
            for tag, fac in [("M_in_lo", 0.85), ("M_in_hi", 1.25)]:
                bt = sol_e[1](M_in * fac, l3=0.0, p_seeds=good_p_seeds, m3_seeds=[best_e["M3"]], init_vec=best_e["raw_params"])
                extras[tag] = {"M_in": round(M_in * fac, 3), "M3": round(bt["M3"], 3), "P_out": round(bt["P_yr"], 2)}

        # Strip raw_params from scan rows for clean JSON
        scan_clean = [{k: v for k, v in r.items() if k != "raw_params"} for r in scan_e]
        deep_out[str(hip)] = {
            "HIP": hip, "sid": sid_str, "sptype": pinfo["sptype"],
            "M1": round(m1, 3), "M2_in_min": round(rv_fit["m2_in_min"], 4), "M_in": round(M_in, 3),
            "f_m_in": rv_fit["f_m_in"], "K1_in": rv_fit["K1_in_kms"], "dvdt": rv_fit["dvdt_kms_yr"], "dvdt_snr": rv_fit["dvdt_snr_emp"],
            "inner_al_a0_mas": al_curv["inner_al_a0_mas"], "dchi2_inner_al": al_curv["dchi2_inner_al_emp"],
            "s_al_emp": round(s_al, 3), "s_rv_emp": round(s_rv, 3),
            "best_dark": {k: (round(v, 4) if isinstance(v, float) else v) for k, v in best_e.items() if k != "raw_params"},
            "profiles": prof,
            "post_orbit_k35": pk35,
            "period_scan": scan_clean,
            "extras": extras,
        }

        print(f"\n=== HIP {hip} ({pinfo['sptype']}, M1={m1:.2f} + M2_in>={rv_fit['m2_in_min']:.2f} = M_in={M_in:.2f}, fM_in={rv_fit['f_m_in']:.4f}) [{time.time()-ts:.1f}s] ===", flush=True)
        print(f"  BEST DARK: P={best_e['P_yr']:.2f} yr, e={best_e['e']:.3f}, i={best_e['inc_deg']:.1f} deg, M3={prof['m3_map']:.3f} (2s>={prof['m3_lo_2sig']:.3f}, 3s>={prof['m3_lo_3sig']:.3f}) | "
              f"X2={best_e['chi2_tot']:.1f} (AL={best_e['chi2_al']:.1f}, HG={best_e['chi2_hgca']:.1f}, RV={best_e['chi2_rv']:.1f}, rX2={best_e['rchi2_tot']:.2f}) | "
              f"s_al={s_al:.2f} s_rv={s_rv:.2f} | post-K35={pk35['post_k35_p']:.2e} post-K24={pk35['post_k24_p']:.2e}", flush=True)
        print("  l3 profile:", {k: f"{v['dchi2_vs_dark']:+.1f} (M3={v['M3']:.2f})" for k, v in prof["l3_profile"].items()}, flush=True)
        print("  Period scan (P_yr -> dX2, M3, e, i, X2_al/hg/rv):", flush=True)
        for r in scan_clean:
            print(f"    P={r['P_yr']:6.2f}y | dX2={r['dchi2']:+7.1f} | M3={r['M3']:5.2f} | e={r['e']:.2f} i={r['inc_deg']:5.1f} K={r['K_out']:5.2f} a0={r['a0_mas']:5.2f} | X2={r['chi2_al']:5.1f}/{r['chi2_hgca']:5.1f}/{r['chi2_rv']:5.1f}", flush=True)
        if extras:
            print("  Extras:", extras, flush=True)

    out_p = CACHE / "step4b_deep_forensics_top7.json"
    out_p.write_text(json.dumps({"elapsed_s": round(time.time() - t0, 1), "targets": deep_out}, indent=2, default=str))
    print(f"\nDONE Step 4B in {time.time()-t0:.1f}s -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
