#!/usr/bin/env python3
"""Wave 10B — Step 4G: Final Barycenter vs Tycho-2 Verification, No-Inner-SB1
Single-Star Fit (M1 = 1.50 MIST) + Short-P (3-15 yr) hg_pos_only Check for
HIP 11526 (HD 15305), plus 2027.5 Astrometric/RV Ephemeris Predictions for
HIP 11526 (HD 15305) and HIP 116470 (HD 221890)."""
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

from step3a_orbits_spectroscopic import flatten_al_transits, kepler_unit_plx
from step3b_orbits_hgca_giants import compute_global_frame_spin
from step4_joint_inner_outer_murder_board import fit_inner_rv_and_drift, load_rv_clean
from step4e_hip11526_hip116470_ultimate_stress import build_flexible_solver

CACHE = REPO / "code/wave10/track10B_dark_tertiaries/cache"
RAW = CACHE / "raw_epochs"
W8A = REPO / "code/wave8/track8A/cache"


def extract_full_solution_and_ephem(tr, t_r, v_r, e_r, rv_fit, hg_row, spin, zp, M_in, use_in_al, s_al, s_rv, p_init_vec):
    """Exact evaluation of barycentric pm_sys, DR2/DR3/DR4 PM predictions, and 2027.5 sky separation (rho, PA)!"""
    P_yr, e, w1, tp_yr, inc, Om, M3 = p_init_vec
    ra0, dec0 = float(tr["ra0"].iloc[0]), float(tr["dec0"].iloc[0])
    cosd = np.cos(np.radians(dec0))
    ep_g_ra, ep_g_de = float(hg_row["EpochRAgaia"]), float(hg_row["EpochDEgaia"])
    ep_h_ra, ep_h_de = float(hg_row["EpochRAhip"]), float(hg_row["EpochDEhip"])
    dt_he3_ra, dt_he3_de = ep_g_ra - ep_h_ra, ep_g_de - ep_h_de
    dt_hd4_ra, dt_hd4_de = 2017.5 - ep_h_ra, 2017.5 - ep_h_de
    dx_43 = (ra0 - float(hg_row["RA_ICRS"])) * cosd * 3.6e6
    dy_43 = (dec0 - float(hg_row["DE_ICRS"])) * 3.6e6
    pm_hg4 = np.array([(dt_he3_ra * float(hg_row["pmRAhg"]) + dx_43) / dt_hd4_ra,
                       (dt_he3_de * float(hg_row["pmDEhg"]) + dy_43) / dt_hd4_de]) + spin * (dt_he3_ra / dt_hd4_ra)
    pm_hip = np.array([float(hg_row["pmRAhip"]), float(hg_row["pmDEhip"])]) + spin
    y4 = np.concatenate([pm_hg4, pm_hip])

    s_hg_ra, s_hg_de = float(hg_row["e_pmRAhg"]) * (dt_he3_ra / dt_hd4_ra), float(hg_row["e_pmDEhg"]) * (dt_he3_de / dt_hd4_de)
    r_hg = float(np.clip(hg_row["pmRApmDEhg"], -0.99, 0.99))
    s_hp_ra, s_hp_de = float(hg_row["e_pmRAhip"]), float(hg_row["e_pmDEhip"])
    r_hp = float(np.clip(hg_row["pmRApmDEhip"], -0.99, 0.99))
    C4 = np.array([
        [s_hg_ra**2 + 0.015**2, r_hg * s_hg_ra * s_hg_de, 0, 0],
        [r_hg * s_hg_ra * s_hg_de, s_hg_de**2 + 0.015**2, 0, 0],
        [0, 0, s_hp_ra**2, r_hp * s_hp_ra * s_hp_de],
        [0, 0, r_hp * s_hp_ra * s_hp_de, s_hp_de**2],
    ])
    L4_inv = np.linalg.inv(np.linalg.cholesky(C4))

    t_a = tr["t_yr_rel"].to_numpy(float)
    sp, cp = np.sin(tr["psi_rad"].to_numpy(float)), np.cos(tr["psi_rad"].to_numpy(float))
    pial, ya = tr["pi_al"].to_numpy(float), tr["al_mas"].to_numpy(float)
    sw_a = 1.0 / (s_al * tr["err_formal_mas"].to_numpy(float))
    Xlin_a = np.column_stack([sp, cp, sp*t_a, cp*t_a]) * sw_a[:, None]
    M4 = np.array([[-1/dt_hd4_ra, 0, 1, 0], [0, -1/dt_hd4_de, 0, 1], [0, 0, 1, 0], [0, 0, 0, 1]])
    Xlin_h = L4_inv @ M4

    t_h_grid = np.linspace(-dt_hd4_ra - 1.6, -dt_hd4_ra + 1.6, 11)
    t_hc = t_h_grid - np.mean(t_h_grid)
    denom_h = float(np.sum(t_hc**2))

    dx_u, dy_u, _, K_out, _ = kepler_unit_plx(t_a, P_yr, e, w1, tp_yr, inc, Om, M_in, M3, l_val=0.0)
    o_al = dx_u * sp + dy_u * cp
    dx_hu, dy_hu, _, _, _ = kepler_unit_plx(t_h_grid, P_yr, e, w1, tp_yr, inc, Om, M_in, M3, l_val=0.0)
    orb4 = np.array([-np.mean(dx_hu)/dt_hd4_ra, -np.mean(dy_hu)/dt_hd4_de, np.sum(t_hc*dx_hu)/denom_h, np.sum(t_hc*dy_hu)/denom_h])
    Xtot = np.vstack([np.column_stack([Xlin_a, (pial + o_al)*sw_a]), np.column_stack([Xlin_h, L4_inv @ orb4])])
    ytot = np.concatenate([(ya + zp*o_al)*sw_a, L4_inv @ (y4 + zp*orb4)])
    beta = np.linalg.lstsq(Xtot, ytot, rcond=None)[0]
    mua_sys, mud_sys, plx_true = float(beta[2]), float(beta[3]), float(beta[4]) - zp

    # Predict instantaneous sky-plane proper motion at 1991.25, 2000.0, 2015.5, 2016.0, 2017.5, 2027.5
    # AND relative position of companion wrt primary at 2027.5: r_rel = -(M_in + M3)/M3 * r_primary!
    ephem = {}
    for yr in (1991.25, 2000.0, 2015.5, 2016.0, 2017.5, 2027.5):
        dt = 0.05
        ts = np.array([yr - 2017.5 - dt, yr - 2017.5, yr - 2017.5 + dt])
        dx, dy, rv, _, _ = kepler_unit_plx(ts, P_yr, e, w1, tp_yr, inc, Om, M_in, M3, l_val=0.0)
        vx = plx_true * (dx[2] - dx[0]) / (2 * dt)
        vy = plx_true * (dy[2] - dy[0]) / (2 * dt)
        # Companion position relative to primary: -(M_in + M3)/M3 * (dx1, dy1) * plx_true
        fac = -(M_in + M3) / M3
        rx = fac * plx_true * dx[1]  # East (mas)
        ry = fac * plx_true * dy[1]  # North (mas)
        rho = float(np.hypot(rx, ry))
        pa = float(np.degrees(np.arctan2(rx, ry)) % 360.0)
        dvdt = float((rv[2] - rv[0]) / (2 * dt))
        ephem[str(yr)] = {
            "pmRA_pred": round(mua_sys + vx, 3), "pmDE_pred": round(mud_sys + vy, 3),
            "rho_mas": round(rho, 1), "PA_deg": round(pa, 1),
            "rv_orb_kms": round(float(rv[1]), 2), "dvdt_kms_yr": round(dvdt, 3),
        }
    return {"mua_sys": round(mua_sys, 3), "mud_sys": round(mud_sys, 3), "plx_true": round(plx_true, 4), "ephem": ephem}


def main():
    hg_all = pd.read_parquet(W8A / "hgca_dr4_master.parquet")
    nss2 = pd.concat([pd.read_parquet(REPO / "data/nss_two_body_orbit.parquet"),
                      pd.read_parquet(REPO / "data/nss_two_body_orbit_supp.parquet")], ignore_index=True)
    nssm = pd.concat([pd.read_parquet(REPO / "data/nss_multiple_orbits.parquet"),
                      pd.read_parquet(REPO / "data/nss_multiple_orbits_supp.parquet")], ignore_index=True)
    s4b = json.loads((CACHE / "step4b_deep_forensics_top7.json").read_text())["targets"]

    out = {}

    # 1. HIP 11526: Pure single-star M1 = 1.50 (MIST) WITHOUT inner 2.888d SB1 + short-P check on hg_pos_only!
    sid = 131473694870545152
    hg_row = hg_all[hg_all["dr4_source_id"] == sid].iloc[0]
    r0 = nss2[nss2["source_id"] == sid].sort_values("period").iloc[0]
    tr = flatten_al_transits(pd.read_parquet(RAW / f"{sid}_epoch_astrometry.parquet"))
    t_r, v_r, e_r, _ = load_rv_clean(str(sid))
    rv_fit = fit_inner_rv_and_drift(t_r, v_r, e_r, float(r0["period"]), float(r0["eccentricity"]), float(r0["t_periastron"]), 1.50)
    spin = compute_global_frame_spin(hg_all, float(hg_row["ra_dr4"]), float(hg_row["dec_dr4"]), float(hg_row["gmag_dr4"]))
    zp = float(hg_row["plx_bias_dr4"])
    r4b = s4b["11526"]

    # Check short-P valleys (3, 5, 8, 12, 20, 40, 80, 140) on hg_pos_only AND full_hgca at M1 = 1.50 Msun!
    p_all = [3.5, 6.0, 10.0, 18.0, 35.0, 70.0, 110.0, 180.0, 300.0]
    for mode in ("full_hgca", "hg_pos_only"):
        sc = build_flexible_solver(tr, t_r, v_r, e_r, rv_fit, hg_row, spin, zp, False, float(r4b["s_al_emp"]), float(r4b["s_rv_emp"]), mode=mode, max_P=500.0)
        rows = sc(1.50, [0.8, 1.2, 1.45, 1.75, 2.00, 2.30, 2.70], p_all)
        out[f"HIP11526_M1_1.50_{mode}"] = rows
        print(f"HIP 11526 [M1=1.50 MIST, {mode}, P in 3-500y]:", flush=True)
        for r in rows:
            print(f"  M3={r['M3']:4.2f} | dX2={r['dchi2']:+7.2f} | P={r['P_yr']:5.1f}y e={r['e']:.2f} i={r['inc']:5.1f}", flush=True)

    # Also drop ALL RVs (AL + HGCA ONLY!) on HIP 11526 to confirm 2.888d RV plays ZERO role in M3!
    sc_norv = build_flexible_solver(tr, t_r, v_r, np.full_like(e_r, 1e6), rv_fit, hg_row, spin, zp, False, float(r4b["s_al_emp"]), 1.0, mode="full_hgca", max_P=500.0)
    rows_norv = sc_norv(1.50, [1.2, 1.45, 1.75, 2.00, 2.30, 2.70], p_all)
    out["HIP11526_AL_HGCA_NO_RV"] = rows_norv
    print("HIP 11526 [M1=1.50, AL+HGCA ONLY, ZERO RV]:", [(r["M3"], r["dchi2"], r["P_yr"]) for r in rows_norv], flush=True)

    # Ephemeris for HIP 11526 (using best P=86.8y, M3=2.16 from step4b AND P=140y, M3=2.50 from step4d)
    # Grab exact best vector from step4b solver!
    from step4_joint_inner_outer_murder_board import build_joint_outer_solver
    sol115 = build_joint_outer_solver(tr, t_r, v_r, e_r, rv_fit, hg_row, spin, zp, False, float(r4b["s_al_emp"]), float(r4b["s_rv_emp"]), True)
    b115 = sol115[1](1.50, l3=0.0, p_seeds=[85.0, 120.0], m3_seeds=[2.2, 2.6])
    ep115 = extract_full_solution_and_ephem(tr, t_r, v_r, e_r, rv_fit, hg_row, spin, zp, 1.50, False, float(r4b["s_al_emp"]), float(r4b["s_rv_emp"]), b115["raw_params"])
    out["HIP11526_ephem"] = {"best": {k: v for k, v in b115.items() if k != "raw_params"}, **ep115}
    print(f"\nHIP 11526 (M1=1.50) Barycenter pm_sys = ({ep115['mua_sys']}, {ep115['mud_sys']}) mas/yr [Compare Tycho-2: (+0.4+/-1.2, +23.7+/-1.2)!]", flush=True)
    for yr, ev in ep115["ephem"].items():
        print(f"  {yr:7s}: pm=({ev['pmRA_pred']:+6.2f}, {ev['pmDE_pred']:+6.2f}) | rho={ev['rho_mas']:5.1f} mas, PA={ev['PA_deg']:5.1f} deg | dv/dt={ev['dvdt_kms_yr']:+.3f} km/s/yr", flush=True)

    # 2. HIP 116470 Ephemeris (at MIST M1 = 2.05 + M2_in = 0.10 -> M_in = 2.15 AND FLAME 2.31)
    sid2 = 2438803793560274432
    hg_row2 = hg_all[hg_all["dr4_source_id"] == sid2].iloc[0]
    r02 = nssm[nssm["source_id"] == sid2].sort_values("period").iloc[0]
    tr2 = flatten_al_transits(pd.read_parquet(RAW / f"{sid2}_epoch_astrometry.parquet"))
    t_r2, v_r2, e_r2, _ = load_rv_clean(str(sid2))
    rv_fit2 = fit_inner_rv_and_drift(t_r2, v_r2, e_r2, float(r02["period"]), float(r02["eccentricity"]), float(r02["t_periastron"]), 2.05)
    spin2 = compute_global_frame_spin(hg_all, float(hg_row2["ra_dr4"]), float(hg_row2["dec_dr4"]), float(hg_row2["gmag_dr4"]))
    zp2 = float(hg_row2["plx_bias_dr4"])
    r4b2 = s4b["116470"]
    sol116 = build_joint_outer_solver(tr2, t_r2, v_r2, e_r2, rv_fit2, hg_row2, spin2, zp2, True, float(r4b2["s_al_emp"]), float(r4b2["s_rv_emp"]), True)
    b116 = sol116[1](2.15, l3=0.0, p_seeds=[28.5, 22.0], m3_seeds=[1.60, 1.80])
    ep116 = extract_full_solution_and_ephem(tr2, t_r2, v_r2, e_r2, rv_fit2, hg_row2, spin2, zp2, 2.15, True, float(r4b2["s_al_emp"]), float(r4b2["s_rv_emp"]), b116["raw_params"])
    out["HIP116470_ephem"] = {"best": {k: v for k, v in b116.items() if k != "raw_params"}, **ep116}
    print(f"\nHIP 116470 (M_in=2.15 MIST) Best: P={b116['P_yr']:.2f}y, e={b116['e']:.3f}, i={b116['inc_deg']:.1f}, M3={b116['M3']:.3f} | pm_sys = ({ep116['mua_sys']}, {ep116['mud_sys']})", flush=True)
    for yr, ev in ep116["ephem"].items():
        print(f"  {yr:7s}: pm=({ev['pmRA_pred']:+6.2f}, {ev['pmDE_pred']:+6.2f}) | rho={ev['rho_mas']:5.1f} mas, PA={ev['PA_deg']:5.1f} deg | dv/dt={ev['dvdt_kms_yr']:+.3f} km/s/yr", flush=True)

    (CACHE / "step4g_barycenter_and_ephem.json").write_text(json.dumps(out, indent=2, default=str))

if __name__ == "__main__":
    main()
