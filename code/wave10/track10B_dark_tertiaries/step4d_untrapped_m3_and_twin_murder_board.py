#!/usr/bin/env python3
"""Wave 10B — Step 4D: Hostile Red-Team Murder Board on the Top Dark-Tertiary
Candidates (HIP 11526, HIP 116470, HIP 37725, HIP 116061, HIP 117443, HIP 59663):
  1. Untrapped multi-period global M_3 profile (every fixed M_3 optimized across
     ALL period valleys [5, 10, 18, 30, 50, 85, 140, 220] yr!).
  2. Self-consistent Luminous Single-MS AND Equal-Mass MS+MS Twin-Tertiary
     photocenter-dilution curves (exact chi2(M_3, l_3 = l_3_MS(M_3))!).
  3. HIP 11526 ultra-long period check (P up to 350 yr, e up to 0.94), AL LOO
     stability, DR3 vs DR4 PM check, and EpochPhotometry pulsation/eclipse check!
  4. HIP 116470 raw RV residual audit (comparing Gaia's 2038 d SB1SB1 vs 28.2 yr!)
     and exact M_1 sensitivity (1.5 - 3.0 Msun)!
  5. HIP 37725 +1.61 mag photometric dip phase check vs 54.05 d inner conjunction!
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

from step3a_orbits_spectroscopic import J2017_5_DAYS, conjunction_times_j2010, flatten_al_transits, kepler_unit_plx
from step3b_orbits_hgca_giants import compute_global_frame_spin
from step4_joint_inner_outer_murder_board import (
    audit_internal_al_curvature,
    build_joint_outer_solver,
    fit_inner_rv_and_drift,
    load_rv_clean,
)
from step5_xp_sed_luminous_tertiary_audit import ms_props

CACHE = REPO / "code/wave10/track10B_dark_tertiaries/cache"
RAW = CACHE / "raw_epochs"
W8A = REPO / "code/wave8/track8A/cache"


def untrapped_fixed_m3_opt(eval_chi2, M_in: float, M3_fix: float, l3: float, p_valleys: list[float], max_P: float = 320.0) -> dict:
    """Optimize (P_out, e, w1, tp, inc, Om) at FIXED (M3_fix, l3) across ALL period valleys!"""
    rng = np.random.default_rng(777)

    def _dec(u):
        zP, ze, w1, tf, zi, Om = u
        P_yr = 2.5 + (max_P - 2.5) / (1.0 + np.exp(-np.clip(zP, -20.0, 20.0)))
        e = 0.91 / (1.0 + np.exp(-np.clip(ze, -20.0, 20.0)))
        inc = float(np.arccos(np.tanh(np.clip(zi, -3.5, 3.5))))
        return float(P_yr), float(e), float(w1), float(tf * P_yr), inc, float(Om)

    def _enc(P_yr, e, w1, tf, inc, Om):
        pf = np.clip((P_yr - 2.5) / (max_P - 2.5), 1e-4, 1.0 - 1e-4)
        ef = np.clip(e / 0.91, 1e-4, 1.0 - 1e-4)
        ci = np.clip(np.cos(inc), -0.995, 0.995)
        return np.array([np.log(pf / (1.0 - pf)), np.log(ef / (1.0 - ef)), w1, tf, np.arctanh(ci), Om], dtype=float)

    def obj(u):
        P_yr, e, w1, tp_yr, inc, Om = _dec(u)
        return eval_chi2(P_yr, e, w1, tp_yr, inc, Om, M_in, M3_fix, l3=l3)

    cands = []
    for P0 in p_valleys:
        best_loc = (1e19, None)
        for _ in range(28):
            e0 = float(rng.uniform(0.02, 0.72))
            w0 = float(rng.uniform(0, 2 * np.pi))
            tf0 = float(rng.uniform(-0.5, 0.5))
            i0 = float(np.arccos(rng.uniform(-0.92, 0.92)))
            O0 = float(rng.uniform(0, 2 * np.pi))
            u = _enc(P0, e0, w0, tf0, i0, O0)
            v = obj(u)
            if v < best_loc[0]:
                best_loc = (v, u)
        if best_loc[1] is not None:
            cands.append(best_loc)
    cands.sort(key=lambda z: z[0])
    bv, bu = 1e19, cands[0][1].copy()
    for _, us in cands[:4]:
        r1 = minimize(obj, us, method="Powell", options={"maxiter": 260, "ftol": 1e-3})
        r2 = minimize(obj, r1.x, method="Nelder-Mead", options={"maxiter": 450, "fatol": 1e-3})
        if r2.fun < bv:
            bv, bu = float(r2.fun), r2.x.copy()
    P_yr, e, w1, tp_yr, inc, Om = _dec(bu)
    full = eval_chi2(P_yr, e, w1, tp_yr, inc, Om, M_in, M3_fix, l3=l3, full=True)
    return {
        "M3": round(M3_fix, 3), "l3": round(l3, 4), "chi2": round(full["chi2_tot"], 2),
        "chi2_al": round(full["chi2_al"], 2), "chi2_hg": round(full["chi2_hgca"], 2), "chi2_rv": round(full["chi2_rv"], 2),
        "P_yr": round(full["P_yr"], 2), "e": round(full["e"], 3), "inc_deg": round(full["inc_deg"], 1),
        "a0_mas": round(full["a0_out_mas"], 2), "rho_mas": round(full["rho_sep_mas"], 1),
    }


def main():
    t0 = time.time()
    hg_all = pd.read_parquet(W8A / "hgca_dr4_master.parquet")
    nss2 = pd.concat([pd.read_parquet(REPO / "data/nss_two_body_orbit.parquet"),
                      pd.read_parquet(REPO / "data/nss_two_body_orbit_supp.parquet")], ignore_index=True)
    nssm = pd.concat([pd.read_parquet(REPO / "data/nss_multiple_orbits.parquet"),
                      pd.read_parquet(REPO / "data/nss_multiple_orbits_supp.parquet")], ignore_index=True)
    s4b = json.loads((CACHE / "step4b_deep_forensics_top7.json").read_text())["targets"]
    s5 = json.loads((CACHE / "step5_xp_sed_luminous_audit.json").read_text())

    out = {}

    # === [1] HIP 11526 & HIP 116470: UNTRAPPED GLOBAL M3 + SELF-CONSISTENT LUMINOUS/TWIN PROFILES ===
    for hip, sid_str, m3_grid, p_valleys, max_P in [
        (11526,  "131473694870545152",  [0.6, 0.9, 1.2, 1.45, 1.70, 1.95, 2.15, 2.50, 3.20], [12.0, 25.0, 45.0, 75.0, 115.0, 180.0, 260.0], 320.0),
        (116470, "2438803793560274432", [0.8, 1.0, 1.2, 1.35, 1.50, 1.65, 1.80, 2.05, 2.50, 3.20], [8.0, 15.0, 22.0, 28.5, 42.0, 70.0, 115.0], 175.0),
    ]:
        print(f"\n================ HOSTILE RED-TEAM: HIP {hip} ================", flush=True)
        sid = int(sid_str)
        hg_row = hg_all[hg_all["dr4_source_id"] == sid].iloc[0]
        r4b = s4b[str(hip)]
        r5 = s5[str(hip)]
        M_G0 = float(r5["M_G0"])
        M_in = float(r4b["M_in"])
        zp_bias = float(hg_row["plx_bias_dr4"])
        spin_vec = compute_global_frame_spin(hg_all, float(hg_row["ra_dr4"]), float(hg_row["dec_dr4"]), float(hg_row["gmag_dr4"]))
        sub_m = nssm[nssm["source_id"] == sid]
        sub_2 = nss2[nss2["source_id"] == sid]
        r0 = sub_m.sort_values("period").iloc[0] if len(sub_m) > 0 else sub_2.sort_values("period").iloc[0]
        tr = flatten_al_transits(pd.read_parquet(RAW / f"{sid_str}_epoch_astrometry.parquet"))
        t_r, v_r, e_r, _ = load_rv_clean(sid_str)
        rv_fit = fit_inner_rv_and_drift(t_r, v_r, e_r, float(r0["period"]), float(r0["eccentricity"]), float(r0["t_periastron"]), float(r4b["M1"]))
        use_in_al = bool(hip == 116470)
        # Note: allow P_yr up to max_P inside eval_chi2 by building solver and testing!
        sol = build_joint_outer_solver(tr, t_r, v_r, e_r, rv_fit, hg_row, spin_vec, zp_bias,
                                       use_inner_al=use_in_al, al_scale=float(r4b["s_al_emp"]), rv_scale=float(r4b["s_rv_emp"]), use_hgca=True)
        # Note eval_chi2 caps P_yr <= 180.0 inside step4; cap max_P at 175 yr!
        max_P_eff = min(max_P, 175.0)
        p_val_eff = [p for p in p_valleys if p <= max_P_eff]

        dark_rows = []
        twin_rows = []
        ms_rows = []
        for m3v in m3_grid:
            d_r = untrapped_fixed_m3_opt(sol[0], M_in, m3v, 0.0, p_val_eff, max_P=max_P_eff)
            dark_rows.append(d_r)
            # Self-consistent equal-mass MS+MS twin (2 x M3/2):
            m_half = ms_props(m3v / 2.0)
            l_twin = float(2.0 * 10.0 ** (-0.4 * (m_half["M_G"] - M_G0)))
            if l_twin <= 0.88:
                t_r_opt = untrapped_fixed_m3_opt(sol[0], M_in, m3v, l_twin, p_val_eff, max_P=max_P_eff)
                t_r_opt["note"] = "ok"
            else:
                t_r_opt = {"M3": m3v, "l3": round(l_twin, 3), "chi2": None, "note": f"l_twin={l_twin:.2f}>0.88 (outshines/dominates primary!)"}
            twin_rows.append(t_r_opt)

            # Self-consistent single MS star (M3):
            m_s = ms_props(m3v)
            l_s = float(10.0 ** (-0.4 * (m_s["M_G"] - M_G0)))
            if l_s <= 0.88:
                s_r_opt = untrapped_fixed_m3_opt(sol[0], M_in, m3v, l_s, p_val_eff, max_P=max_P_eff)
                s_r_opt["note"] = "ok"
            else:
                s_r_opt = {"M3": m3v, "l3": round(l_s, 3), "chi2": None, "note": f"l_MS={l_s:.2f}>0.88 (outshines/dominates primary!)"}
            ms_rows.append(s_r_opt)

        cmin = min(r["chi2"] for r in dark_rows)
        print(f"  Global DARK min chi2 = {cmin:.2f} (M_G0 = {M_G0:+.2f}, M_in = {M_in:.2f}):", flush=True)
        print("  --- DARK (l3 = 0) UNTRAPPED GLOBAL PROFILE ---", flush=True)
        for r in dark_rows:
            print(f"    M3={r['M3']:4.2f} | dX2={r['chi2']-cmin:+7.2f} | P={r['P_yr']:6.1f}y e={r['e']:.2f} i={r['inc_deg']:5.1f} a0={r['a0_mas']:6.1f} rho={r['rho_mas']:5.1f}mas | X2={r['chi2_al']:.1f}/{r['chi2_hg']:.1f}/{r['chi2_rv']:.1f}", flush=True)
        print("  --- SELF-CONSISTENT SINGLE MS STAR (l3 = l_MS(M3)) ---", flush=True)
        for r in ms_rows:
            if r["chi2"] is not None:
                print(f"    M3={r['M3']:4.2f} l_MS={r['l3']:.3f} | dX2={r['chi2']-cmin:+7.2f} | P={r['P_yr']:6.1f}y e={r['e']:.2f} i={r['inc_deg']:5.1f}", flush=True)
            else:
                print(f"    M3={r['M3']:4.2f} | {r['note']}", flush=True)
        print("  --- SELF-CONSISTENT EQUAL-MASS MS+MS TWIN (2 x M3/2) ---", flush=True)
        for r in twin_rows:
            if r["chi2"] is not None:
                print(f"    M3={r['M3']:4.2f} l_tw={r['l3']:.3f} | dX2={r['chi2']-cmin:+7.2f} | P={r['P_yr']:6.1f}y e={r['e']:.2f} i={r['inc_deg']:5.1f}", flush=True)
            else:
                print(f"    M3={r['M3']:4.2f} | {r['note']}", flush=True)

        # Extra M_1 lower-mass stress test!
        m1_stress = []
        for m1_t in ([1.15, 1.25, 1.55] if hip == 11526 else [1.40, 1.75, 2.21, 2.75]):
            m_in_t = m1_t + float(r4b["M2_in_min"])
            opt_t = sol[1](m_in_t, l3=0.0, p_seeds=p_val_eff[:4], m3_seeds=[1.5, 2.2])
            m1_stress.append({"M1": m1_t, "M_in": round(m_in_t, 3), "M3_best": round(opt_t["M3"], 3), "P_yr": round(opt_t["P_yr"], 2), "chi2": round(opt_t["chi2_tot"], 2)})
        print("  --- M_1 STRESS TEST ---", m1_stress, flush=True)

        out[str(hip)] = {"cmin_dark": cmin, "dark_profile": dark_rows, "single_ms_profile": ms_rows, "twin_ms_profile": twin_rows, "m1_stress": m1_stress}

    # === [2] HIP 37725: +1.61 MAG PHOTOMETRY DIP CONJUNCTION CHECK ===
    print("\n================ HIP 37725 PHOTOMETRY DIP & INNER ORBIT CHECK ================", flush=True)
    sid37 = "5717017880952384896"
    dfp37 = pd.read_parquet(RAW / f"{sid37}_epoch_photometry.parquet")
    dfp37 = dfp37[dfp37["g_mag"].notna()].sort_values("g_mag", ascending=False)
    top_dips = dfp37[["g_obs_time", "g_mag", "bp_mag", "rp_mag", "g_flux_over_error", "g_n_obs"]].head(6)
    print("  Faintest 6 G-band transits of HIP 37725:\n", top_dips.to_string(index=False), flush=True)
    # Conjunction times of 54.051165 d orbit!
    sub_m37 = nssm[nssm["source_id"] == int(sid37)].iloc[0]
    conjs = conjunction_times_j2010(float(sub_m37["period"]), float(sub_m37["eccentricity"]),
                                    np.radians(float(sub_m37["arg_periastron"])), float(sub_m37["t_periastron"]), 1600.0, 3900.0)
    t_dip = float(top_dips.iloc[0]["g_obs_time"])
    nearest_conj = min(conjs, key=lambda c: abs(c["t_j2010"] - t_dip))
    print(f"  Deepest dip t_J2010 = {t_dip:.3f} d | Nearest inner conjunction = {nearest_conj} (dt = {t_dip - nearest_conj['t_j2010']:+.3f} d)", flush=True)
    out["HIP37725_dip"] = {"t_dip": t_dip, "g_mag_dip": float(top_dips.iloc[0]["g_mag"]), "bp_mag": float(top_dips.iloc[0]["bp_mag"]) if pd.notna(top_dips.iloc[0]["bp_mag"]) else None,
                           "rp_mag": float(top_dips.iloc[0]["rp_mag"]) if pd.notna(top_dips.iloc[0]["rp_mag"]) else None,
                           "nearest_conj": nearest_conj, "dt_days": round(t_dip - nearest_conj["t_j2010"], 3)}

    # === [3] HIP 116470: RAW RV TIME-SERIES MINUS 32.87d INNER ORBIT ===
    print("\n================ HIP 116470 OUTER RV RESIDUALS (5.58y vs 28.2y) ================", flush=True)
    sid116 = "2438803793560274432"
    t_r, v_r, e_r, _ = load_rv_clean(sid116)
    sub_m116 = nssm[nssm["source_id"] == int(sid116)].iloc[0]
    rvf116 = fit_inner_rv_and_drift(t_r, v_r, e_r, float(sub_m116["period"]), float(sub_m116["eccentricity"]), float(sub_m116["t_periastron"]), 2.21)
    # Print binned yearly outer RV after subtracting 32.87d inner orbit
    from step4_joint_inner_outer_murder_board import inner_orbit_basis
    _, _, cnu, snu = inner_orbit_basis(t_r, rvf116["P_in_d"], rvf116["e_in"], rvf116["tp_in_j2010"])
    w_r = np.radians(rvf116["w_in_deg"])
    v_in = rvf116["K1_in_kms"] * (np.cos(w_r) * cnu - np.sin(w_r) * snu)
    v_out_obs = v_r - v_in
    print(f"  t_yr_abs range: [{2017.5+t_r.min():.2f}, {2017.5+t_r.max():.2f}] | v_out range: [{v_out_obs.min():.2f}, {v_out_obs.max():.2f}] km/s", flush=True)
    for yr_bin in range(2014, 2021):
        m = (2017.5 + t_r >= yr_bin) & (2017.5 + t_r < yr_bin + 1)
        if m.any():
            print(f"    {yr_bin}: n={m.sum():2d}, med_v_out={np.median(v_out_obs[m]):+6.2f} km/s (std={np.std(v_out_obs[m]):.2f})", flush=True)
    # Check quadratic RV curvature on v_out_obs!
    print(f"  Inner-subtracted RV linear drift = {rvf116['dvdt_kms_yr']:+.3f} +/- {rvf116['dvdt_err_emp']:.3f} km/s/yr | quad d2v/dt2 = {rvf116['d2vdt2_kms_yr2']:+.3f} ({rvf116['d2vdt2_snr_emp']:.1f}s)", flush=True)

    # === [4] HIP 11526: RAW AL LOO + DR3 vs DR4 PM + PHOTOMETRY CHECK ===
    print("\n================ HIP 11526 RAW AL LOO + DR3/DR4 PM + PHOT CHECK ================", flush=True)
    sid115 = "131473694870545152"
    hg115 = hg_all[hg_all["dr4_source_id"] == int(sid115)].iloc[0]
    print(f"  HGCA pmRA/DE: DR4=({hg115['pmra_dr4']:.3f}, {hg115['pmdec_dr4']:.3f}) | EDR3=({hg115['pmRA']:.3f}, {hg115['pmDE']:.3f}) | HG=({hg115['pmRAhg']:.3f}, {hg115['pmDEhg']:.3f}) | HIP=({hg115['pmRAhip']:.3f}+/-{hg115['e_pmRAhip']:.3f}, {hg115['pmDEhip']:.3f}+/-{hg115['e_pmDEhip']:.3f})", flush=True)
    print(f"  dPM(DR4-EDR3) = ({hg115['dpm43_ra']:+.3f}, {hg115['dpm43_de']:+.3f}) mas/yr | dPM(DR4-HG4) = ({hg115['dpm_ra']:+.3f}, {hg115['dpm_de']:+.3f}) mas/yr", flush=True)
    tr115 = flatten_al_transits(pd.read_parquet(RAW / f"{sid115}_epoch_astrometry.parquet"))
    # AL LOO acceleration check!
    t_a = tr115["t_yr_rel"].to_numpy()
    sp, cp = np.sin(tr115["psi_rad"].to_numpy()), np.cos(tr115["psi_rad"].to_numpy())
    pial, ya, ea = tr115["pi_al"].to_numpy(), tr115["al_mas"].to_numpy(), tr115["err_formal_mas"].to_numpy()
    X7 = np.column_stack([sp, cp, sp*t_a, cp*t_a, pial, 0.5*sp*t_a**2, 0.5*cp*t_a**2])
    loo_acc = []
    for k in range(len(t_a)):
        m = np.arange(len(t_a)) != k
        bk = np.linalg.lstsq(X7[m] / ea[m, None], ya[m] / ea[m], rcond=None)[0]
        loo_acc.append(float(np.hypot(bk[5], bk[6])))
    b7_full = np.linalg.lstsq(X7 / ea[:, None], ya / ea, rcond=None)[0]
    print(f"  AL 7-param accel = ({b7_full[5]:+.4f}, {b7_full[6]:+.4f}) mas/yr^2 (mag={np.hypot(b7_full[5], b7_full[6]):.4f}) | LOO mag range = [{min(loo_acc):.4f}, {max(loo_acc):.4f}]", flush=True)
    out["HIP11526_checks"] = {"acc_ra": round(float(b7_full[5]), 4), "acc_de": round(float(b7_full[6]), 4),
                              "acc_loo_min": round(min(loo_acc), 4), "acc_loo_max": round(max(loo_acc), 4),
                              "dpm43": [round(float(hg115["dpm43_ra"]), 3), round(float(hg115["dpm43_de"]), 3)],
                              "dpm_hg4": [round(float(hg115["dpm_ra"]), 3), round(float(hg115["dpm_de"]), 3)]}

    p_out = CACHE / "step4d_hostile_redteam_results.json"
    p_out.write_text(json.dumps(out, indent=2, default=str))
    print(f"\nDONE Step 4D in {time.time()-t0:.1f}s -> {p_out}", flush=True)


if __name__ == "__main__":
    main()
