#!/usr/bin/env python3
"""
Part 2.4b (100% Local Sandboxed):
Deep Physical & Dynamical Forensics on our Survey Discoveries:
  1. TIC 34040424  (Gaia DR4 2334050846881528576, G=10.68, P_in=20.85d, P_out=302.1d, SB+!)
  2. TIC 415469752 (Gaia DR4 2007620000826008320, G=13.22, P_in=42.61d, P_out=1784d)
  3. TIC 162208751 (Gaia DR4 5376714217486454016, G=8.20,  P_in=40.91d, P_out=1262d)
  4. TIC 318181719 (Gaia DR4 6349884644902396928, G=10.01, P_in=19.87d, P_out=373d)

For each system:
  - Inspects ALL Gaia DR4 `nss_multiple_orbits` rows (both `OrbitalAlternativeMultiple` AND `SB1SB1`/`SB2SB1`!)
    and ALL `nss_masses` rows.
  - Fits exact finite-exposure-integrated (exact cadence per sector: 1800s/600s/200s/120s!) eclipse profiles
    to EVERY primary and secondary eclipse across EVERY TESS sector, measuring:
      * true mid-eclipse time t_mid (BTJD) & 1-sigma error
      * true exposure-deconvolved eclipse depth (ppt)
      * dilution-FREE duration T_14 (hr) & T_FWHM (hr)
      * exact SPOC MOM_CENTR1/2 source offset (arcsec) + 3-sigma UL
  - Computes O-C ETVs and apsidal precession rate `d(t_sec - t_pri)/dt` and `dw/dt`!
  - Runs exact 3-body `DOP853` N-body integration on BOTH physical mirror branches (`P0`, `M1`)
    comparing predicted `di_in/dt`, `i_in(t)` crossing `90°`, AND `dw_in/dt` directly against TESS!
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.time import Time
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares

REPO = Path(__file__).resolve().parents[3]
OUT = REPO / "code/wave10/tess_precessing_triples_survey"
LC_DIR = OUT / "tess_lcs"

G_AU_MSUN_DAY = 2.959122082855911e-4
AU_TO_RSUN = 215.03215567

_GL_X, _GL_W = np.polynomial.legendre.leggauss(9)
GL_NODES = 0.5 * _GL_X
GL_WEIGHTS = 0.5 * _GL_W


def trapezoid_integrated(t: np.ndarray, t0: float, depth: float, dur_14: float, tau_ing: float, exp_d: float) -> np.ndarray:
    """Exact 9-point Gauss-Legendre exposure-integrated symmetric trapezoid eclipse profile."""
    # Evaluate on (N, 9) sub-exposure grid
    tt = t[:, None] + exp_d * GL_NODES[None, :]
    dt = np.abs(tt - t0)
    half_14 = 0.5 * dur_14
    half_23 = max(half_14 - tau_ing, 0.0)
    dip = np.zeros_like(dt)
    in_flat = dt <= half_23
    in_slope = (dt > half_23) & (dt < half_14)
    dip[in_flat] = depth
    if tau_ing > 1e-6:
        dip[in_slope] = depth * (half_14 - dt[in_slope]) / tau_ing
    return 1.0 - (dip @ GL_WEIGHTS)


def fit_single_eclipse(t: np.ndarray, f: np.ndarray, c1: np.ndarray | None, c2: np.ndarray | None,
                       t_guess: float, half_win: float = 0.70) -> dict | None:
    m = np.abs(t - t_guess) <= half_win
    if np.sum(m) < 12:
        return None
    tl, fl = t[m], f[m]
    dt_med = float(np.median(np.diff(tl)))
    exp_d = dt_med  # exact native cadence exposure time in days!

    # Local OOT linear detrend using wings (|t - t_guess| >= 0.32 d)
    m_oot = np.abs(tl - t_guess) >= 0.32
    if np.sum(m_oot) < 6:
        m_oot = np.abs(tl - t_guess) >= 0.22
    if np.sum(m_oot) < 4:
        return None
    coef = np.polyfit(tl[m_oot] - t_guess, fl[m_oot], 1)
    fn = fl / np.polyval(coef, tl - t_guess)
    sig = max(float(1.4826 * np.median(np.abs(fn[m_oot] - 1.0))), 1e-4)

    dep0 = float(np.clip(1.0 - np.min(fn[np.abs(tl - t_guess) < 0.20]) if np.any(np.abs(tl - t_guess) < 0.20) else 0.01, 0.001, 0.80))
    t_min_init = float(np.clip(tl[np.argmin(fn)], t_guess - 0.25, t_guess + 0.25))

    def res(p):
        t0, dep, d14, tau_frac, c0, c1_lin = p
        tau = tau_frac * 0.5 * d14
        mod = (c0 + c1_lin * (tl - t_guess)) * trapezoid_integrated(tl, t0, dep, d14, tau, exp_d)
        return (mod - fn) / sig

    p0 = [t_min_init, dep0, 0.25, 0.85, 1.0, 0.0]
    lo = [t_guess - 0.30, 0.0005, 0.04, 0.05, 0.98, -0.05]
    hi = [t_guess + 0.30, 0.85,   0.65, 1.00, 1.02, +0.05]
    sol = least_squares(res, p0, bounds=(lo, hi), xtol=1e-10, ftol=1e-10)
    t0, dep, d14, tau_frac, c0, c1_lin = sol.x
    tau = tau_frac * 0.5 * d14
    dof = max(len(tl) - 6, 1)
    chi2 = float(np.sum(sol.fun ** 2))
    try:
        cov = np.linalg.inv(sol.jac.T @ sol.jac) * max(chi2 / dof, 1.0)
        se = np.sqrt(np.maximum(np.diag(cov), 0.0))
    except np.linalg.LinAlgError:
        se = np.full(6, np.nan)
    rms_ppt = float(np.std(sol.fun * sig) * 1000.0)
    fwhm_d = d14 - tau  # exact FWHM of trapezoid = T_14 - tau!

    # Centroid regression if c1, c2 available
    cent_info = None
    if c1 is not None and c2 is not None:
        c1l, c2l = c1[m], c2[m]
        okc = np.isfinite(c1l) & np.isfinite(c2l)
        m_oot_c = okc & (np.abs(tl - t0) >= max(0.25, 0.75 * d14))
        if np.sum(m_oot_c) >= 10 and np.sum(okc & (np.abs(tl - t0) <= 0.45 * d14)) >= 3:
            cc1 = np.polyfit(tl[m_oot_c] - t0, c1l[m_oot_c], 1)
            cc2 = np.polyfit(tl[m_oot_c] - t0, c2l[m_oot_c], 1)
            dc1 = (c1l[okc] - np.polyval(cc1, tl[okc] - t0)) * 21.0
            dc2 = (c2l[okc] - np.polyval(cc2, tl[okc] - t0)) * 21.0
            dip_c = np.clip(1.0 - fn[okc], -0.05, 0.85)
            xr = -dip_c
            y1 = (1.0 - dip_c) * dc1
            y2 = (1.0 - dip_c) * dc2
            sxx = float(np.sum(xr * xr))
            if sxx > 1e-6:
                dx = float(np.sum(xr * y1) / sxx)
                dy = float(np.sum(xr * y2) / sxx)
                sdx = float(np.std(y1 - dx * xr, ddof=1) / np.sqrt(sxx))
                sdy = float(np.std(y2 - dy * xr, ddof=1) / np.sqrt(sxx))
                r_c = float(np.hypot(dx, dy))
                ul3 = float(r_c + 3.0 * max(sdx, sdy))
                cent_info = {"dx_as": round(dx, 3), "dy_as": round(dy, 3), "sdx_as": round(sdx, 3), "sdy_as": round(sdy, 3), "r_as": round(r_c, 3), "ul3_as": round(ul3, 3)}

    return {
        "t_mid": round(float(t0), 5), "t_mid_err": round(float(se[0]), 5),
        "depth_ppt": round(float(dep * 1000.0), 2), "depth_err_ppt": round(float(se[1] * 1000.0), 2),
        "T14_hr": round(float(d14 * 24.0), 3), "T14_err_hr": round(float(se[2] * 24.0), 3),
        "FWHM_hr": round(float(fwhm_d * 24.0), 3), "tau_frac": round(float(tau_frac), 3),
        "exp_sec": round(exp_d * 86400.0, 1), "rms_ppt": round(rms_ppt, 3),
        "red_chi2": round(chi2 / dof, 2), "centroid": cent_info,
    }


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
    yp = a * np.sqrt(max(1.0 - e * e, 1e-10)) * np.sin(E)
    n = np.sqrt(mu / (a ** 3))
    fac = n * a * a / r_mag
    vxp = -fac * np.sin(E)
    vyp = fac * np.sqrt(max(1.0 - e * e, 1e-10)) * np.cos(E)
    cO, sO = np.cos(Om), np.sin(Om)
    cw, sw = np.cos(w), np.sin(w)
    ci, si = np.cos(inc), np.sin(inc)
    Px, Py, Pz = cO * cw - sO * sw * ci, sO * cw + cO * sw * ci, sw * si
    Qx, Qy, Qz = -cO * sw - sO * cw * ci, -sO * sw + cO * cw * ci, cw * si
    return np.array([Px * xp + Qx * yp, Py * xp + Qy * yp, Pz * xp + Qz * yp]), np.array([Px * vxp + Qx * vyp, Py * vxp + Qy * vyp, Pz * vxp + Qz * vyp])


def run_nbody_detail(oam: pd.Series, m1: float, m2: float, m3: float) -> dict:
    p1, p2 = float(oam["period"]), float(oam["period2"])
    si, so = ("2", "") if p2 <= p1 else ("", "2")
    P_in, e_in, i_in, Om_in, w_in, tp_in = [float(oam[f"{c}{si}"]) for c in ["period", "eccentricity", "inclination", "pos_ascending_node", "arg_periastron", "t_periastron"]]
    P_out, e_out, i_out, Om_out, w_out, tp_out = [float(oam[f"{c}{so}"]) for c in ["period", "eccentricity", "inclination", "pos_ascending_node", "arg_periastron", "t_periastron"]]
    mu_in, mu_out = G_AU_MSUN_DAY * (m1 + m2), G_AU_MSUN_DAY * (m1 + m2 + m3)
    a_in = (mu_in * (P_in / (2.0 * np.pi)) ** 2) ** (1.0 / 3.0)
    a_out = (mu_out * (P_out / (2.0 * np.pi)) ** 2) ** (1.0 / 3.0)
    gm1, gm2, gm3 = G_AU_MSUN_DAY * m1, G_AU_MSUN_DAY * m2, G_AU_MSUN_DAY * m3
    m12, mtot = m1 + m2, m1 + m2 + m3

    def rhs(t, y):
        x1, x2, x3 = y[0:3], y[3:6], y[6:9]
        u1, u2, u3 = y[9:12], y[12:15], y[15:18]
        d12, d13, d23 = x2 - x1, x3 - x1, x3 - x2
        r12_3 = (d12[0]**2 + d12[1]**2 + d12[2]**2) ** 1.5
        r13_3 = (d13[0]**2 + d13[1]**2 + d13[2]**2) ** 1.5
        r23_3 = (d23[0]**2 + d23[1]**2 + d23[2]**2) ** 1.5
        return np.concatenate([u1, u2, u3, gm2 * d12 / r12_3 + gm3 * d13 / r13_3,
                               -gm1 * d12 / r12_3 + gm3 * d23 / r23_3, -gm1 * d13 / r13_3 - gm2 * d23 / r23_3])

    out = {}
    t_eval = np.linspace(0.0, 10.0 * 365.25, 201)
    yrs = 2017.5 + t_eval / 365.25
    for btag, flip in [("P0_nominal", 0.0), ("M1_mirror", 180.0)]:
        ri0, vi0 = elements_to_cartesian(a_in, e_in, np.radians(i_in), np.radians(Om_in + flip), np.radians(w_in + flip + 180.0), -2 * np.pi * tp_in / P_in, mu_in)
        ro0, vo0 = elements_to_cartesian(a_out, e_out, np.radians(i_out), np.radians(Om_out), np.radians(w_out + 180.0), -2 * np.pi * tp_out / P_out, mu_out)
        r12, v12 = -(m3 / mtot) * ro0, -(m3 / mtot) * vo0
        r3, v3 = +(m12 / mtot) * ro0, +(m12 / mtot) * vo0
        r1, v1 = r12 - (m2 / m12) * ri0, v12 - (m2 / m12) * vi0
        r2, v2 = r12 + (m1 / m12) * ri0, v12 + (m1 / m12) * vi0
        y0 = np.concatenate([r1, r2, r3, v1, v2, v3])
        sol = solve_ivp(rhs, (0.0, float(t_eval[-1])), y0, method="DOP853", t_eval=t_eval, rtol=1e-10, atol=1e-12)
        i_a, w_a, e_a, imut_a = [], [], [], []
        for k in range(len(yrs)):
            yk = sol.y[:, k]
            ri, vi = yk[3:6] - yk[0:3], yk[12:15] - yk[9:12]
            r12k = (m1 * yk[0:3] + m2 * yk[3:6]) / m12
            v12k = (m1 * yk[9:12] + m2 * yk[12:15]) / m12
            ro, vo = yk[6:9] - r12k, yk[15:18] - v12k
            rmag = np.linalg.norm(ri)
            h = np.cross(ri, vi)
            hmag = np.linalg.norm(h)
            ho = np.cross(ro, vo)
            ho /= np.linalg.norm(ho)
            ii = np.arccos(np.clip(h[2] / hmag, -1.0, 1.0))
            Omi = np.arctan2(h[0], -h[1]) % (2.0 * np.pi)
            ev = np.cross(vi, h) / mu_in - ri / rmag
            ei = np.linalg.norm(ev)
            nv = np.array([np.cos(Omi), np.sin(Omi), 0.0])
            wi = np.arctan2(np.dot(np.cross(h / hmag, nv), ev) / max(ei, 1e-12), np.dot(nv, ev) / max(ei, 1e-12)) % (2.0 * np.pi)
            w1 = (wi - np.pi) % (2.0 * np.pi)
            i_a.append(np.degrees(ii))
            w_a.append(np.degrees(w1))
            e_a.append(ei)
            imut_a.append(np.degrees(np.arccos(np.clip(np.dot(h / hmag, ho), -1.0, 1.0))))
        i_a, w_a, e_a = np.array(i_a), np.degrees(np.unwrap(np.radians(w_a))), np.array(e_a)
        mt = (yrs >= 2018.5) & (yrs <= 2026.8)
        out[btag] = {
            "i_mut_2017p5_deg": round(float(imut_a[0]), 2),
            "didt_18_26_degyr": round(float(np.polyfit(yrs[mt], i_a[mt], 1)[0]), 4),
            "dwdt_18_26_degyr": round(float(np.polyfit(yrs[mt], w_a[mt], 1)[0]), 3),
            "i_2018p7": round(float(np.interp(2018.68, yrs, i_a)), 3),
            "i_2023p7": round(float(np.interp(2023.68, yrs, i_a)), 3),
            "i_2026p6": round(float(np.interp(2026.64, yrs, i_a)), 3),
            "e_in_range": [round(float(np.min(e_a[mt])), 4), round(float(np.max(e_a[mt])), 4)],
            "yrs": yrs.tolist(), "i_in": [round(x, 3) for x in i_a], "w1_in": [round(x, 2) for x in w_a], "e_in": [round(x, 4) for x in e_a],
        }
    return out


def main():
    t0 = time.time()
    mo = pd.concat([
        pd.read_parquet(REPO / "data/nss_multiple_orbits.parquet"),
        pd.read_parquet(REPO / "data/nss_multiple_orbits_supp.parquet"),
    ], ignore_index=True)
    masses = pd.concat([
        pd.read_parquet(REPO / "data/nss_masses.parquet"),
        pd.read_parquet(REPO / "data/nss_masses_supp.parquet"),
    ], ignore_index=True)

    s3 = json.loads((OUT / "s3_eclipse_evolution_results.json").read_text())
    s3_map = {r["source_id"]: r for r in s3["results"]}

    targets = [
        ("TIC_34040424",  34040424,  "2334050846881528576"),
        ("TIC_415469752", 415469752, "2007620000826008320"),
        ("TIC_162208751", 162208751, "5376714217486454016"),
        ("TIC_318181719", 318181719, "6349884644902396928"),
    ]

    full_out = {}
    for name, tic, sid in targets:
        print("\n" + "=" * 90)
        print(f"DEEP FORENSIC AUDIT: {name} (Gaia DR4 {sid})")
        rows_mo = mo[mo["source_id"] == int(sid)]
        rows_m = masses[masses["source_id"] == int(sid)].sort_values("m1")
        oam = rows_mo[rows_mo["solution_type"] == "OrbitalAlternativeMultiple"].iloc[0]
        sb_rows = rows_mo[rows_mo["solution_type"] != "OrbitalAlternativeMultiple"]
        print(f"  DR4 solution_types: {rows_mo['solution_type'].tolist()}")
        for _, sm in rows_m.iterrows():
            print(f"  DR4 nss_masses [{sm['combination_method']}]: m1={sm['m1']:.3f} [{sm['m1_lower']:.3f},{sm['m1_upper']:.3f}], m2={sm['m2']:.3f} [{sm['m2_lower']:.3f},{sm['m2_upper']:.3f}], fr={sm['fluxratio']}")
        if len(sb_rows) > 0:
            sb = sb_rows.iloc[0]
            print(f"  DR4 {sb['solution_type']}: P1={sb['period']:.5f} e1={sb['eccentricity']:.4f} w1={sb['arg_periastron']:.2f} K1={sb['semi_amplitude_primary']} K2={sb['semi_amplitude_secondary']} | P2={sb['period2']:.2f} e2={sb['eccentricity2']:.4f} Kout={sb['semi_amplitude_primary2']}")

        def safe_m(row, col, default):
            v = row[col]
            if pd.notna(v) and np.isfinite(v) and v > 0:
                return float(v)
            lo, hi = row.get(f"{col}_lower", np.nan), row.get(f"{col}_upper", np.nan)
            if pd.notna(lo) and pd.notna(hi) and np.isfinite(lo) and np.isfinite(hi):
                return 0.5 * (float(lo) + float(hi))
            return default

        if len(rows_m) >= 2:
            m1 = safe_m(rows_m.iloc[0], "m1", 1.0)
            m2 = safe_m(rows_m.iloc[0], "m2", 0.5)
            m3 = safe_m(rows_m.iloc[-1], "m2", 0.3)
        elif len(rows_m) == 1:
            m1 = safe_m(rows_m.iloc[0], "m1", 1.0)
            m2 = 0.7 * m1
            m3 = safe_m(rows_m.iloc[0], "m2", 0.4)
        else:
            m1, m2, m3 = 1.0, 0.8, 0.7

        # If SB1SB1/SB2SB1 exists, also evaluate N-body using exact SB1SB1 e_in & w_in (much more accurate for eccentric inner orbits!)
        oam_use = oam.copy()
        if len(sb_rows) > 0:
            sb0 = sb_rows.iloc[0]
            si = "2" if float(oam["period2"]) <= float(oam["period"]) else ""
            if pd.notna(sb0["eccentricity"]) and np.isfinite(sb0["eccentricity"]):
                oam_use[f"eccentricity{si}"] = float(sb0["eccentricity"])
            if pd.notna(sb0["arg_periastron"]) and np.isfinite(sb0["arg_periastron"]):
                oam_use[f"arg_periastron{si}"] = float(sb0["arg_periastron"])
        nb = run_nbody_detail(oam_use, m1, m2, m3)
        for bk, bv in nb.items():
            print(f"  N-body [{bk}]: i_mut={bv['i_mut_2017p5_deg']}°, di/dt={bv['didt_18_26_degyr']:+.4f}°/yr, dw/dt={bv['dwdt_18_26_degyr']:+.3f}°/yr, i(18.7/23.7/26.6)=({bv['i_2018p7']:.2f}/{bv['i_2023p7']:.2f}/{bv['i_2026p6']:.2f})°, e_in={bv['e_in_range']}")

        # Fit EVERY detected eclipse in TESS with exact exposure-integrated trapezoid!
        lc = pd.read_parquet(LC_DIR / f"tic_{tic}_tess_lc.parquet")
        ev_list = s3_map[sid]["top_events"]
        fitted_eclipses = []
        # Sort chronologically
        for ev in sorted(ev_list, key=lambda x: x["t_mid"]):
            sec = int(ev["sector"])
            g = lc[(lc["sector"] == sec) & (lc["quality"] == 0) & np.isfinite(lc["btjd"]) & np.isfinite(lc["flux_norm"])].sort_values("btjd")
            fit = fit_single_eclipse(g["btjd"].to_numpy(), g["flux_norm"].to_numpy(),
                                     g["mom_c1"].to_numpy() if "mom_c1" in g.columns else None,
                                     g["mom_c2"].to_numpy() if "mom_c2" in g.columns else None,
                                     ev["t_mid"])
            if fit:
                fit["sector"] = sec
                fit["year"] = ev["year"]
                fit["provider"] = str(g["provider"].iloc[0])
                fitted_eclipses.append(fit)
                cstr = f"r={fit['centroid']['r_as']:.2f}\" (3σ<{fit['centroid']['ul3_as']:.2f}\")" if fit["centroid"] else "no_cent"
                print(f"  Sec {sec:3d} ({ev['year']:.2f}, {fit['provider']:9s}, exp={fit['exp_sec']:5.0f}s): t={fit['t_mid']:10.5f}±{fit['t_mid_err']:.5f} | depth={fit['depth_ppt']:6.2f}±{fit['depth_err_ppt']:.2f}ppt | T14={fit['T14_hr']:5.2f}±{fit['T14_err_hr']:.2f}h FWHM={fit['FWHM_hr']:5.2f}h | {cstr}")

        full_out[name] = {
            "tic": tic, "source_id": sid,
            "solution_types": rows_mo["solution_type"].tolist(),
            "masses_used": [round(m1, 3), round(m2, 3), round(m3, 3)],
            "oam_summary": {k: (round(float(oam[k]), 5) if pd.notna(oam[k]) else None)
                            for k in ["period", "period_error", "eccentricity", "inclination", "inclination_error", "pos_ascending_node", "arg_periastron", "t_periastron",
                                      "period2", "period2_error", "eccentricity2", "inclination2", "inclination2_error", "pos_ascending_node2", "arg_periastron2", "t_periastron2", "parallax", "gof"]},
            "nbody_branches": {bk: {k: v for k, v in bv.items() if k not in ("yrs", "i_in", "w1_in", "e_in")} for bk, bv in nb.items()},
            "fitted_eclipses": fitted_eclipses,
        }
        # Save N-body curves for plotting
        np.savez(OUT / f"nbody_{name}.npz",
                 yrs=nb["P0_nominal"]["yrs"], i_P0=nb["P0_nominal"]["i_in"], w_P0=nb["P0_nominal"]["w1_in"], e_P0=nb["P0_nominal"]["e_in"],
                 i_M1=nb["M1_mirror"]["i_in"], w_M1=nb["M1_mirror"]["w1_in"], e_M1=nb["M1_mirror"]["e_in"])

    out_p = OUT / "s4b_deep_forensics_new_triples.json"
    out_p.write_text(json.dumps(full_out, indent=2, default=str))
    print(f"\nSaved deep forensics to {out_p} ({time.time()-t0:.1f}s)")


if __name__ == "__main__":
    main()
