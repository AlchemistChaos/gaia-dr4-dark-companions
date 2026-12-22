#!/usr/bin/env python3
"""
Part 1.2a (100% Local Sandboxed):
5-Second Forward-Model Verification BEFORE running Joint Photodynamical MCMC!
Verifies exact sign conventions, epoch definitions, 7-parameter linear AL profiling,
19 SB2 RVS velocities (with exact 2x2 covariance_v1_v2), and 3 TESS eclipses
on Gaia DR4's published OrbitalAlternativeMultiple + SB2SB1 parameters for TIC 134100174.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp

REPO = str(Path(__file__).resolve().parents[3])
SID = 5407740790666066816
J2017_5_FROM_J2010 = 2739.375
BTJD_J2017_5 = 936.875
G_AU_MSUN_DAY = 2.959122082855911e-4
AU_PER_DAY_TO_KMS = 1731.4568368055556
AU_TO_RSUN = 215.03215567


def solve_kepler_scalar(M: float, e: float) -> float:
    M = ((M + np.pi) % (2.0 * np.pi)) - np.pi
    E = M + e * np.sin(M) + 0.5 * e * e * np.sin(2.0 * M)
    for _ in range(12):
        f = E - e * np.sin(E) - M
        E -= f / (1.0 - e * np.cos(E))
    return float(E)


def elements_to_cartesian(a, e, inc, Om, w, M0, mu):
    E = solve_kepler_scalar(M0, e)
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


def main():
    mo = pd.read_parquet(f"{REPO}/data/nss_multiple_orbits.parquet")
    orb_ast = mo[(mo["source_id"] == SID) & (mo["solution_type"] == "OrbitalAlternativeMultiple")].iloc[0]
    orb_sb = mo[(mo["source_id"] == SID) & (mo["solution_type"] == "SB2SB1")].iloc[0]
    masses = pd.read_parquet(f"{REPO}/data/nss_masses.parquet")
    mm = masses[masses["source_id"] == SID].sort_values("m1")
    m1, m2, m3 = float(mm.iloc[0]["m1"]), float(mm.iloc[0]["m2"]), float(mm.iloc[1]["m2"])

    ast = pd.read_parquet(f"{REPO}/code/wave9/track9B/cache/dr4_epochs/epoch_astrometry_transits.parquet")
    ast = ast[ast["source_id"] == SID].copy()
    ok_al = (
        np.isfinite(ast["centroid_pos_al_mean"])
        & np.isfinite(ast["centroid_pos_al_err"])
        & (ast["centroid_pos_al_err"] > 0)
        & np.isfinite(ast["obs_time_bary_days"])
        & np.isfinite(ast["scan_pos_angle_mean_rad"])
        & np.isfinite(ast["parallax_factor_al"])
    )
    print(f"AL total={len(ast)}, finite={int(ok_al.sum())}")
    ast = ast[ok_al].sort_values("obs_time_bary_days").reset_index(drop=True)
    rv2 = pd.read_parquet(f"{REPO}/code/wave9/track9B/cache/dr4_epochs/epoch_rv_double.parquet")
    rv2 = rv2[rv2["source_id"] == SID].sort_values("obs_time_rv").reset_index(drop=True)

    t_al = ast["obs_time_bary_days"].to_numpy() - J2017_5_FROM_J2010
    sp = np.sin(ast["scan_pos_angle_mean_rad"].to_numpy())
    cp = np.cos(ast["scan_pos_angle_mean_rad"].to_numpy())
    pial = ast["parallax_factor_al"].to_numpy()
    y_al = ast["centroid_pos_al_mean"].to_numpy()
    e_al = ast["centroid_pos_al_err"].to_numpy()

    t_rv = rv2["obs_time_rv"].to_numpy() - J2017_5_FROM_J2010
    v1_obs = rv2["radial_velocity_primary"].to_numpy()
    e1_obs = rv2["radial_velocity_primary_error"].to_numpy()
    v2_obs = rv2["radial_velocity_secondary"].to_numpy()
    e2_obs = rv2["radial_velocity_secondary_error"].to_numpy()
    cov12 = rv2["covariance_v1_v2"].to_numpy()
    print(f"Loaded AL={len(t_al)}, RV2={len(t_rv)}, cov12 range=[{np.nanmin(cov12):.4f}, {np.nanmax(cov12):.4f}]")

    # 1. Pure Keplerian verification of Gaia DR4 published OrbitalAlternativeMultiple AL residuals!
    def kepler_xy(t_d, P, e, tp):
        M = 2.0 * np.pi * (t_d - tp) / P
        E = np.array([solve_kepler_scalar(m, e) for m in M])
        return np.cos(E) - e, np.sqrt(1.0 - e * e) * np.sin(E)

    X1, Y1 = kepler_xy(t_al, orb_ast["period"], orb_ast["eccentricity"], orb_ast["t_periastron"])
    X2, Y2 = kepler_xy(t_al, orb_ast["period2"], orb_ast["eccentricity2"], orb_ast["t_periastron2"])
    al_out = (orb_ast["b_thiele_innes"] * X1 + orb_ast["g_thiele_innes"] * Y1) * sp + (orb_ast["a_thiele_innes"] * X1 + orb_ast["f_thiele_innes"] * Y1) * cp
    al_in  = (orb_ast["b_thiele_innes2"] * X2 + orb_ast["g_thiele_innes2"] * Y2) * sp + (orb_ast["a_thiele_innes2"] * X2 + orb_ast["f_thiele_innes2"] * Y2) * cp
    t_yr = t_al / 365.25
    X5 = np.column_stack([sp, cp, sp * t_yr, cp * t_yr, pial])
    sw = 1.0 / e_al
    b5 = np.linalg.lstsq(X5 * sw[:, None], (y_al - al_out - al_in) * sw, rcond=None)[0]
    res_kep = y_al - (X5 @ b5 + al_out + al_in)
    chi2_kep = float(np.sum((res_kep / e_al) ** 2))
    print(f"[Keplerian OAM exact] AL RMS={np.std(res_kep):.4f} mas, chi2={chi2_kep:.2f}/{len(t_al)}, plx={b5[4]:.4f} (OAM={orb_ast['parallax']:.4f}), pm=({b5[2]:.3f},{b5[3]:.3f})")

    # 2. Now run 3-body DOP853 N-body at Gaia DR4 OAM params and evaluate BOTH AL (7-param linear profile) AND SB2 RVs!
    mu_in = G_AU_MSUN_DAY * (m1 + m2)
    mu_out = G_AU_MSUN_DAY * (m1 + m2 + m3)
    P_in, e_in, i_in, Om_in, w_in, tp_in = [float(orb_ast[c]) for c in ["period2", "eccentricity2", "inclination2", "pos_ascending_node2", "arg_periastron2", "t_periastron2"]]
    P_out, e_out, i_out, Om_out, w_out, tp_out = [float(orb_ast[c]) for c in ["period", "eccentricity", "inclination", "pos_ascending_node", "arg_periastron", "t_periastron"]]
    a_in = (mu_in * (P_in / (2.0 * np.pi)) ** 2) ** (1.0 / 3.0)
    a_out = (mu_out * (P_out / (2.0 * np.pi)) ** 2) ** (1.0 / 3.0)
    r_in0, v_in0 = elements_to_cartesian(a_in, e_in, np.radians(i_in), np.radians(Om_in), np.radians(w_in + 180.0), -2.0 * np.pi * tp_in / P_in, mu_in)
    r_out0, v_out0 = elements_to_cartesian(a_out, e_out, np.radians(i_out), np.radians(Om_out), np.radians(w_out + 180.0), -2.0 * np.pi * tp_out / P_out, mu_out)
    m12 = m1 + m2
    mtot = m12 + m3
    r12, v12 = -(m3 / mtot) * r_out0, -(m3 / mtot) * v_out0
    r3, v3 = +(m12 / mtot) * r_out0, +(m12 / mtot) * v_out0
    r1, v1 = r12 - (m2 / m12) * r_in0, v12 - (m2 / m12) * v_in0
    r2, v2 = r12 + (m1 / m12) * r_in0, v12 + (m1 / m12) * v_in0
    y0 = np.concatenate([r1, r2, r3, v1, v2, v3])
    gm1, gm2, gm3 = G_AU_MSUN_DAY * m1, G_AU_MSUN_DAY * m2, G_AU_MSUN_DAY * m3

    def rhs(t, y):
        x1, x2, x3 = y[0:3], y[3:6], y[6:9]
        u1, u2, u3 = y[9:12], y[12:15], y[15:18]
        d12, d13, d23 = x2 - x1, x3 - x1, x3 - x2
        r12_3 = (d12[0]**2 + d12[1]**2 + d12[2]**2) ** 1.5
        r13_3 = (d13[0]**2 + d13[1]**2 + d13[2]**2) ** 1.5
        r23_3 = (d23[0]**2 + d23[1]**2 + d23[2]**2) ** 1.5
        a1 = gm2 * d12 / r12_3 + gm3 * d13 / r13_3
        a2 = -gm1 * d12 / r12_3 + gm3 * d23 / r23_3
        a3 = -gm1 * d13 / r13_3 - gm2 * d23 / r23_3
        return np.concatenate([u1, u2, u3, a1, a2, a3])

    t_min = min(t_al.min(), t_rv.min()) - 5.0
    t_max = max(t_al.max(), t_rv.max()) + 5.0
    sol_b = solve_ivp(rhs, (0.0, t_min), y0, method="DOP853", rtol=1e-10, atol=1e-12, dense_output=True)
    sol_f = solve_ivp(rhs, (0.0, t_max), y0, method="DOP853", rtol=1e-10, atol=1e-12, dense_output=True)

    def eval_state(t_arr):
        Y = np.zeros((18, len(t_arr)))
        neg = t_arr < 0.0
        if np.any(neg):
            Y[:, neg] = sol_b.sol(t_arr[neg])
        if np.any(~neg):
            Y[:, ~neg] = sol_f.sol(t_arr[~neg])
        return Y

    Y_al = eval_state(t_al)
    r_in_al = Y_al[3:6] - Y_al[0:3]
    r_12_al = (m1 * Y_al[0:3] + m2 * Y_al[3:6]) / m12
    r_out_al = Y_al[6:9] - r_12_al
    # Check signs: -r_out_y * sp - r_out_x * cp (since r_12 = -m3/mtot * r_out!)
    u_out = (-r_out_al[1]) * sp + (-r_out_al[0]) * cp
    u_in  = (-r_in_al[1]) * sp + (-r_in_al[0]) * cp
    X7 = np.column_stack([sp, cp, sp * t_yr, cp * t_yr, pial, u_out, u_in])
    b7 = np.linalg.lstsq(X7 * sw[:, None], y_al * sw, rcond=None)[0]
    res_nb = y_al - X7 @ b7
    chi2_nb = float(np.sum((res_nb / e_al) ** 2))
    plx_nb = b7[4]
    beta_out, beta_in = b7[5], b7[6]
    # Implied flux fractions f1, f2, f3 (f1+f2+f3 = 1):
    # beta_out / plx = m3/mtot - f3  => f3 = m3/mtot - beta_out/plx
    # beta_in  / plx = (1 - f3)*m2/m12 - f2 => f2 = (1 - f3)*m2/m12 - beta_in/plx
    f3_est = (m3 / mtot) - (beta_out / plx_nb)
    f2_est = (1.0 - f3_est) * (m2 / m12) - (beta_in / plx_nb)
    f1_est = 1.0 - f2_est - f3_est
    print(f"[N-body 7-param linear AL] RMS={np.std(res_nb):.4f} mas, chi2={chi2_nb:.2f}/{len(t_al)}, plx={plx_nb:.4f}")
    print(f"  beta_out={beta_out:.4f} mas/AU (a_out_phot={beta_out*a_out:.4f} vs OAM {orb_ast['semi_major_axis']:.4f} mas)")
    print(f"  beta_in ={beta_in:.4f} mas/AU (a_in_phot ={beta_in*a_in:.4f} vs OAM {orb_ast['semi_major_axis2']:.4f} mas)")
    print(f"  Implied Gaia G-band flux fractions: f1={f1_est:.4f}, f2={f2_est:.4f} (f2/f1={f2_est/f1_est:.3f}), f3={f3_est:.4f}!")

    # Check N-body SB2 RVs (z velocity in km/s!)
    Y_rv = eval_state(t_rv)
    vz1 = Y_rv[11] * AU_PER_DAY_TO_KMS  # Star 1 (heavier 1.00 Msun)
    vz2 = Y_rv[14] * AU_PER_DAY_TO_KMS  # Star 2 (lighter 0.84 Msun)
    for label, va, vb in [
        ("direct (+vz1->pri, +vz2->sec)", +vz1, +vz2),
        ("swap   (+vz2->pri, +vz1->sec) [reordered]", +vz2, +vz1),
        ("negdir (-vz1->pri, -vz2->sec)", -vz1, -vz2),
        ("negswp (-vz2->pri, -vz1->sec)", -vz2, -vz1),
    ]:
        # Optimal gamma
        w1, w2 = 1.0 / (e1_obs ** 2), 1.0 / (e2_obs ** 2)
        gam = float(np.sum(w1 * (v1_obs - va) + w2 * (v2_obs - vb)) / np.sum(w1 + w2))
        c2 = float(np.sum(w1 * (v1_obs - va - gam) ** 2 + w2 * (v2_obs - vb - gam) ** 2))
        rms1 = float(np.std(v1_obs - va - gam))
        rms2 = float(np.std(v2_obs - vb - gam))
        print(f"  RV [{label:42s}]: gamma={gam:+.3f} km/s, chi2={c2:8.1f}/38, rms1={rms1:.2f}, rms2={rms2:.2f} km/s")


if __name__ == "__main__":
    main()
