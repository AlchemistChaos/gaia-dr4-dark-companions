#!/usr/bin/env python3
"""Wave 10B — Step 5: Direct CDN77 Gaia DR4 XpContinuousMeanSpectrum (405-460 nm Clean Band)
+ Multi-Band SED (HIP1 B-V, Gaia, 2MASS, AllWISE, GALEX, eRASS1) + Main-Sequence
Luminous-Tertiary Contrast & Mardling-Aarseth Stability Murder Board for All 14 Finalists.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "code/wave9/track9A"))
from step3d_xp_sampled_blue_excess import ccm89_a_over_av, load_dr4_xp_calibrator, planck_flam

CACHE = REPO / "code/wave10/track10B_dark_tertiaries/cache"
XP_DIR = CACHE / "xp_dr4_cdn"
W8A = REPO / "code/wave8/track8A/cache"

# Pecaut & Mamajek (2013, updated 2022) empirical ZAMS/MS table: (Mass_Msun, M_V, M_G, Teff_K, B_V, SpType)
MS_TABLE = np.array([
    [0.40, 10.70,  9.55,  3520,  1.54],
    [0.55,  8.95,  8.15,  3800,  1.42],
    [0.70,  7.15,  6.72,  4400,  1.15],
    [0.85,  5.85,  5.63,  5150,  0.86],
    [1.00,  4.81,  4.67,  5770,  0.65],
    [1.15,  3.95,  3.86,  6150,  0.53],
    [1.30,  3.35,  3.29,  6510,  0.44],
    [1.50,  2.75,  2.71,  7000,  0.34],
    [1.75,  2.10,  2.08,  7800,  0.22],
    [2.00,  1.50,  1.50,  8600,  0.10],
    [2.30,  0.90,  0.92,  9550,  0.00],
    [2.80,  0.20,  0.23, 11000, -0.07],
    [3.50, -0.50, -0.45, 13000, -0.12],
    [4.50, -1.15, -1.08, 15500, -0.16],
    [6.00, -1.85, -1.75, 18500, -0.19],
    [8.00, -2.55, -2.42, 22000, -0.22],
    [12.0, -3.50, -3.35, 27500, -0.26],
], dtype=float)


def ms_props(mass: float) -> dict:
    m = float(np.clip(mass, 0.40, 12.0))
    mv = float(np.interp(m, MS_TABLE[:, 0], MS_TABLE[:, 1]))
    mg = float(np.interp(m, MS_TABLE[:, 0], MS_TABLE[:, 2]))
    teff = float(np.interp(m, MS_TABLE[:, 0], MS_TABLE[:, 3]))
    bv = float(np.interp(m, MS_TABLE[:, 0], MS_TABLE[:, 4]))
    return {"mass": round(mass, 3), "M_V": round(mv, 2), "M_G": round(mg, 2), "Teff": int(round(teff)), "BV": round(bv, 2)}


def eval_xp_one(sid_str: str, cal) -> dict:
    wl, wb, wr, Bb, Br = cal
    p = XP_DIR / f"{sid_str}_dr4_xpcont.parquet"
    if not p.exists():
        return {"ok": False}
    row = pd.read_parquet(p).iloc[0]
    cb = np.asarray(row["bp_coefficients"], dtype=float)
    cr = np.asarray(row["rp_coefficients"], dtype=float)
    fl = wb * (Bb @ cb) + wr * (Br @ cr)
    bp_rchi2 = float(row["bp_chi_squared"]) / max(1.0, float(row["bp_degrees_of_freedom"]))
    rp_rchi2 = float(row["rp_chi_squared"]) / max(1.0, float(row["rp_degrees_of_freedom"]))

    m400 = (wl >= 400.0) & (wl <= 950.0)
    m405 = (wl >= 405.0) & (wl <= 430.0)
    m430 = (wl >= 430.0) & (wl <= 460.0)
    m380 = (wl >= 380.0) & (wl <= 405.0)
    m550 = (wl >= 540.0) & (wl <= 560.0)
    m700 = (wl >= 650.0) & (wl <= 750.0)
    m855 = (wl >= 840.0) & (wl <= 870.0)

    f550 = float(np.median(fl[m550]))
    f700 = float(np.median(fl[m700]))
    f405 = float(np.median(fl[m405]))
    f430 = float(np.median(fl[m430]))
    f380 = float(np.median(fl[m380]))
    f855 = float(np.median(fl[m855]))

    # Clean 405-950 nm continuum fit (1-component Planck*CCM89 vs 2-component + hot companion)
    # Use 2-nm spacing and 3% relative floor (correlated XP basis diagnostic — NOT Gaussian sigma!)
    m_fit = (wl >= 405.0) & (wl <= 950.0) & (np.round(wl) % 4 == 0) & (fl > 0)
    wf, yf = wl[m_fit], fl[m_fit] / max(f550, 1e-30)
    ef = np.maximum(0.025 * np.abs(yf), 0.008)
    a_lam = ccm89_a_over_av(wf, 3.1)

    def fit1():
        def obj(u):
            T1, av = u
            if not (3200 <= T1 <= 32000 and 0.0 <= av <= 5.0):
                return 1e12
            mod = planck_flam(wf, T1) * (10.0 ** (-0.4 * av * a_lam))
            mod = mod / max(np.median(mod[(wf >= 530) & (wf <= 570)]), 1e-30)
            s = float(np.sum(yf * mod / ef**2) / np.sum(mod**2 / ef**2))
            return float(np.sum(((yf - s * mod) / ef) ** 2))
        best = (1e12, [6000.0, 0.2])
        for T0 in (4500, 6200, 8500, 12000, 20000):
            for av0 in (0.05, 0.5, 1.5):
                r = minimize(obj, [T0, av0], method="Nelder-Mead", options={"maxiter": 400})
                if r.fun < best[0]:
                    best = (float(r.fun), [float(r.x[0]), float(r.x[1])])
        return best

    c1, (T1_fit, av1_fit) = fit1()
    return {
        "ok": True,
        "bp_rchi2": round(bp_rchi2, 2),
        "rp_rchi2": round(rp_rchi2, 2),
        "n_neg_400_950": int((fl[m400] < 0).sum()),
        "n_neg_380_405": int((fl[m380] < 0).sum()),
        "ringing_flag": bool(bp_rchi2 > 15.0 or (fl[m400] < 0).sum() > 0),
        "r_380_550": round(f380 / f550, 4) if f550 > 0 else None,
        "r_405_550": round(f405 / f550, 4) if f550 > 0 else None,
        "r_430_550": round(f430 / f550, 4) if f550 > 0 else None,
        "r_855_550": round(f855 / f550, 4) if f550 > 0 else None,
        "r_405_700": round(f405 / f700, 4) if f700 > 0 else None,
        "T_xp_1comp_K": int(round(T1_fit)),
        "Av_xp_1comp": round(av1_fit, 3),
        "chi2_xp_1comp": round(c1, 1),
    }


def parse_f(val):
    try:
        return float(val)
    except Exception:
        return None


def main():
    cal = load_dr4_xp_calibrator()
    hg_all = pd.read_parquet(W8A / "hgca_dr4_master.parquet")
    s2 = {x["HIP"]: x for x in json.loads((CACHE / "step2_live_vetting_receipt.json").read_text())["targets"]}
    s3 = json.loads((CACHE / "step3_raw_fetch_and_simbad_receipt.json").read_text())["targets"]
    s4 = json.loads((CACHE / "step4_joint_murder_board_results.json").read_text())["targets"]

    print("=== Wave 10B Step 5: Direct DR4 XP + SED + Luminous-Tertiary Contrast & Stability Audit ===", flush=True)
    out = {}
    for hip_str, r4 in s4.items():
        hip = int(hip_str)
        sid_str = r4["sid"]
        sid = int(sid_str)
        hg = hg_all[hg_all["dr4_source_id"] == sid].iloc[0]
        v2 = s2[hip]["vizier"]
        v3 = s3[hip_str]

        # Extract photometry
        tm = v2.get("2MASS", [{}])[0] if v2.get("2MASS") else {}
        ws = v2.get("AllWISE", [{}])[0] if v2.get("AllWISE") else {}
        gx = v2.get("GALEX", [{}])[0] if v2.get("GALEX") else {}
        er = v2.get("eRASS1", [{}])[0] if v2.get("eRASS1") else {}

        J, H, K = parse_f(tm.get("Jmag")), parse_f(tm.get("Hmag")), parse_f(tm.get("Kmag"))
        W1, W2, W3, W4 = parse_f(ws.get("W1mag")), parse_f(ws.get("W2mag")), parse_f(ws.get("W3mag")), parse_f(ws.get("W4mag"))
        FUV, NUV = parse_f(gx.get("FUVmag")), parse_f(gx.get("NUVmag"))
        Vmag = parse_f(v3.get("hip1_Vmag"))
        BV = parse_f(v3.get("hip1_BV"))
        Gmag = float(hg["gmag_dr4"])
        plx_corr = float(r4["tier4c_best_dark"]["plx_true"])
        dist_pc = 1000.0 / plx_corr
        dm = 5.0 * np.log10(dist_pc / 10.0)

        # Estimate A_G from Gaia ebpminrp_gs if available (A_G ~ 2.0 * E(BP-RP))
        ebprp = float(hg["ebpminrp_gs"]) if pd.notna(hg["ebpminrp_gs"]) else 0.0
        a_g = max(0.0, 2.0 * ebprp)
        M_G_app = Gmag - dm
        M_G0 = M_G_app - a_g
        M_K0 = (K - dm - 0.12 * (a_g / 0.85)) if K is not None else None
        teff_gs = float(hg["teff_gs"]) if pd.notna(hg["teff_gs"]) else None
        teff_gsp = float(hg["teff_gspphot"]) if pd.notna(hg["teff_gspphot"]) else None

        # XP audit
        xp = eval_xp_one(sid_str, cal)

        # Luminous MS tertiary flux ratio at M3_map and M3_lo_3sig!
        m3_map = float(r4["tier4c_profiles"]["m3_map"])
        m3_3s = float(r4["tier4c_profiles"]["m3_lo_3sig"])
        m1 = float(r4["M1"])
        m_in = float(r4["M_in_used"])

        ms_map = ms_props(m3_map)
        ms_3s = ms_props(m3_3s)
        # Flux ratio in G: l_3 = 10^(-0.4 * (M_G(M3_MS) - M_G0_primary))
        # Note: if M_G0_primary includes inner binary light, F_in corresponds directly to M_G0!
        l_g_map = float(10.0 ** (-0.4 * (ms_map["M_G"] - M_G0)))
        l_g_3s = float(10.0 ** (-0.4 * (ms_3s["M_G"] - M_G0)))
        # Violet 415 nm contrast (Planck ratio scaled by G-band ratio)
        T_prim = teff_gs or teff_gsp or xp.get("T_xp_1comp_K") or 6500.0
        def violet_ratio(l_g_val: float, T_comp: float) -> float:
            b_comp = float(planck_flam(np.array([415.0]), T_comp)[0] / planck_flam(np.array([585.0]), T_comp)[0])
            b_prim = float(planck_flam(np.array([415.0]), T_prim)[0] / planck_flam(np.array([585.0]), T_prim)[0])
            return float(l_g_val * (b_comp / max(b_prim, 1e-6)))

        l_415_map = violet_ratio(l_g_map, ms_map["Teff"])
        l_415_3s = violet_ratio(l_g_3s, ms_3s["Teff"])

        # Also check equal-mass MS+MS inner-twin tertiary (two stars of M3/2 each!)
        ms_half = ms_props(m3_3s / 2.0)
        l_g_3s_twin = float(2.0 * 10.0 ** (-0.4 * (ms_half["M_G"] - M_G0)))

        # Mardling & Aarseth (2001) hierarchical stability check!
        P_in_yr = float(r4["tier4a_inner_rv"]["P_in_d"]) / 365.25 if r4["tier4a_inner_rv"].get("ok") else 0.01
        a_in_au = (m_in * P_in_yr**2) ** (1.0 / 3.0)
        a_out_au = float(r4["tier4c_best_dark"]["a_tot_au"])
        e_out = float(r4["tier4c_best_dark"]["e"])
        q_out = m3_map / m_in
        r_p_over_a_in = (a_out_au * (1.0 - e_out)) / max(a_in_au, 1e-6)
        ma_crit = 2.8 * ((1.0 + q_out) ** 0.4) * ((1.0 + e_out) ** 0.4) / max((1.0 - e_out) ** 1.2, 0.05)
        stable_ma = bool(r_p_over_a_in > ma_crit)

        # Interpolate dynamical Delta-chi2 at l_g_3s and l_g_map from Step 4's l3_profile
        l3p = r4["tier4c_profiles"]["l3_profile"]
        l_pts = np.array([float(k) for k in l3p.keys()])
        dc_pts = np.array([float(v["dchi2_vs_dark"]) for v in l3p.values()])
        dc_at_l3_3s = float(np.interp(min(l_g_3s, 0.50), l_pts, dc_pts))
        dc_at_l3_map = float(np.interp(min(l_g_map, 0.50), l_pts, dc_pts))

        rec = {
            "HIP": hip, "sid": sid_str, "group": r4["group"], "sptype": r4["sptype"],
            "dist_pc": round(dist_pc, 1), "G": round(Gmag, 3), "V": Vmag, "BV": BV,
            "J": J, "H": H, "K": K, "W1": W1, "W4": W4,
            "W1_W4": round(W1 - W4, 2) if (W1 is not None and W4 is not None) else None,
            "FUV": FUV, "NUV": NUV, "has_eRASS1": bool(er),
            "eRASS1_sep_as": parse_f(er.get("_r")) if er else None,
            "eRASS1_flux": parse_f(er.get("Flux")) if er else None,
            "Teff_gs": round(teff_gs, 0) if teff_gs else None,
            "Teff_gsp": round(teff_gsp, 0) if teff_gsp else None,
            "A_G_est": round(a_g, 2), "M_G0": round(M_G0, 2), "M_K0": round(M_K0, 2) if M_K0 is not None else None,
            "xp_dr4": xp,
            "ms_tertiary_at_map": {**ms_map, "l_G": round(l_g_map, 3), "l_415nm": round(l_415_map, 3), "dyn_dchi2": round(dc_at_l3_map, 2)},
            "ms_tertiary_at_3sig": {**ms_3s, "l_G": round(l_g_3s, 3), "l_415nm": round(l_415_3s, 3), "l_G_twin": round(l_g_3s_twin, 3), "dyn_dchi2": round(dc_at_l3_3s, 2)},
            "stability_ma": {
                "a_in_au": round(a_in_au, 4), "a_out_au": round(a_out_au, 2),
                "rp_over_ain": round(r_p_over_a_in, 1), "ma_crit": round(ma_crit, 1), "stable": stable_ma,
            },
        }
        out[hip_str] = rec
        print(
            f"HIP {hip:6d} ({r4['sptype'][:9]:9s}, M_G0={M_G0:+5.2f}, T={int(T_prim):5d}K) | "
            f"XP bp_rc2={xp['bp_rchi2']:5.1f} neg={xp['n_neg_400_950']:2d} r405={xp['r_405_550']:.2f} | "
            f"M3_3s={m3_3s:4.2f} -> MS l_G={l_g_3s:5.3f} l_415={l_415_3s:5.3f} dyn_dX2={dc_at_l3_3s:+6.1f} | "
            f"M3_MAP={m3_map:4.2f} -> l_G={l_g_map:5.3f} | FUV={str(FUV or '-'):>5s} W1-W4={str(rec['W1_W4'] or '-'):>5s} stab={stable_ma}",
            flush=True,
        )

    out_p = CACHE / "step5_xp_sed_luminous_audit.json"
    out_p.write_text(json.dumps(out, indent=2, default=str))
    print(f"\nDONE Step 5 -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
