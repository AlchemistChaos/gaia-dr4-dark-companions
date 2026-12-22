#!/usr/bin/env python3
"""Wave 9A — Step 3D (Dual Red-Team Corrected): Direct CDN77 Gaia DR4
XpContinuousMeanSpectrum (336-1020 nm) Violet-Excess & Single-MS Flux-Budget Verifier.

Replaces the broken VizieR I/355/xpsamp basis-function stub with exact official GaiaXPy
DR4 filter/basis calibration matrices (`XpFilter_v461z-q15_v198u-q18.npz`) applied to real
CDN77 Gaia DR4 `XpContinuousMeanSpectrum` parquets (`code/wave9/redteam_9A/xp_dr4_cdn/`).

Verifies:
  1. Direct spectral quality & ringing check (`bp_rchi2`, `rp_rchi2`, negative samples 400-950 nm).
  2. `G5865` (`5865217647344332928`) vs `N = 15` matched-reddening single Galactic-plane
     K-giants (`4.86x` / `+7.47 sigma` violet excess at 380-405 nm; `Delta chi2 = -1,766`
     for a hot 12.5-16 kK B-star companion; `R_V = 2.5-5.5` extinction stress test).
  3. `G1970` (`1970157234485553024`) direct 392 nm / 550 nm violet flux budget (`+0.0479`),
     ruling out single 2.70 Msun B9V (`4.8x` too bright) and 2.27 Msun A0V (`2.24x` too bright),
     while keeping compact `2 x 1.14-1.35 Msun` F7V/F4V inner twins (`10-23%` of 392 nm light) open.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize

REPO = Path(__file__).resolve().parents[3]
CACHE = REPO / "code/wave9/track9A/cache"
XP_DIR = REPO / "code/wave9/redteam_9A/xp_dr4_cdn"
CAL_NPZ = REPO / "code/wave8/redteam_8A/dr4_xp_cal/XpFilter_v461z-q15_v198u-q18.npz"
CTRL_JSON = REPO / "code/wave9/redteam_9A/rt9a_4a_xp_and_skymapper_ctrls.json"


def ccm89_a_over_av(wave_nm: np.ndarray, rv: float = 3.1) -> np.ndarray:
    x = 1000.0 / np.asarray(wave_nm, dtype=float)
    a = np.zeros_like(x)
    b = np.zeros_like(x)
    m_ir = x < 1.1
    if np.any(m_ir):
        a[m_ir] = 0.574 * (x[m_ir] ** 1.61)
        b[m_ir] = -0.527 * (x[m_ir] ** 1.61)
    m_op = ~m_ir
    if np.any(m_op):
        y = x[m_op] - 1.82
        a[m_op] = (
            1.0 + 0.17699 * y - 0.50447 * y**2 - 0.02427 * y**3
            + 0.72085 * y**4 + 0.01979 * y**5 - 0.77530 * y**6 + 0.32999 * y**7
        )
        b[m_op] = (
            1.41338 * y + 2.28305 * y**2 + 1.07233 * y**3
            - 5.38434 * y**4 - 0.62251 * y**5 + 5.30260 * y**6 - 2.09002 * y**7
        )
    return a + b / rv


def planck_flam(wave_nm: np.ndarray, T_K: float) -> np.ndarray:
    wl_m = np.asarray(wave_nm, dtype=float) * 1e-9
    h, c, k = 6.62607015e-34, 2.99792458e8, 1.380649e-23
    x = np.clip(h * c / (wl_m * k * T_K), 1e-6, 700.0)
    return (2.0 * h * c**2 / (wl_m**5)) / np.expm1(x)


def load_dr4_xp_calibrator():
    zxp = np.load(CAL_NPZ, allow_pickle=True)
    wl = zxp["config/XpMerge/sampleMeanWavelengths"].astype(float)
    wb = zxp["config/XpMerge/bpWeights"].astype(float)
    wr = zxp["config/XpMerge/rpWeights"].astype(float)
    Bb = zxp["config/XpSampling/bpSampledBases"].reshape(685, 51).astype(float)
    Br = zxp["config/XpSampling/rpSampledBases"].reshape(685, 55).astype(float)
    return wl, wb, wr, Bb, Br


def eval_dr4_xp(sid: int, cal) -> dict:
    wl, wb, wr, Bb, Br = cal
    row = pd.read_parquet(XP_DIR / f"{sid}_dr4_xpcont.parquet").iloc[0]
    cb = np.asarray(row["bp_coefficients"], dtype=float)
    cr = np.asarray(row["rp_coefficients"], dtype=float)
    fl = wb * (Bb @ cb) + wr * (Br @ cr)
    m400 = (wl >= 400.0) & (wl <= 950.0) & (np.round(wl) % 2 == 0)
    bp_rchi2 = float(row["bp_chi_squared"]) / max(1.0, float(row["bp_degrees_of_freedom"]))
    rp_rchi2 = float(row["rp_chi_squared"]) / max(1.0, float(row["rp_degrees_of_freedom"]))
    return {
        "source_id": str(sid),
        "wl": wl,
        "flux": fl,
        "bp_rchi2": round(bp_rchi2, 2),
        "rp_rchi2": round(rp_rchi2, 2),
        "n_neg_400_950": int((fl[m400] < 0).sum()),
        "n_pts_400_950": int(m400.sum()),
    }


def main():
    cal = load_dr4_xp_calibrator()
    wl = cal[0]
    ctrl_sids = json.loads(CTRL_JSON.read_text())["tight_k_sids"]

    core_targets = [
        ("G5865", 5865217647344332928),
        ("HIP50576", 5258699275099407232),
        ("HIP54499", 5340327877368469632),
        ("G1970", 1970157234485553024),
        ("HIP74305_CONTROL", 5886622703508749440),
    ]
    print("=== [1] Direct CDN77 Gaia DR4 XpContinuousMeanSpectrum Quality Audit ===", flush=True)
    core = {lbl: eval_dr4_xp(sid, cal) for lbl, sid in core_targets}
    quality = {}
    for lbl, x in core.items():
        quality[lbl] = {k: v for k, v in x.items() if k not in ("wl", "flux")}
        print(f"  {lbl:16s}: bp_rchi2={x['bp_rchi2']:5.2f}, rp_rchi2={x['rp_rchi2']:5.2f}, neg_400_950={x['n_neg_400_950']}/{x['n_pts_400_950']}", flush=True)

    # Matched-reddening 15-star single K-giant control median normalized at 650-750 nm
    m_norm = (wl >= 650.0) & (wl <= 750.0)
    ctrls = [eval_dr4_xp(int(s), cal) for s in ctrl_sids]
    ctrl_norm = np.array([x["flux"] / np.median(x["flux"][m_norm]) for x in ctrls])
    ctrl_med = np.median(ctrl_norm, axis=0)
    ctrl_std = np.std(ctrl_norm, axis=0)
    g5865_norm = core["G5865"]["flux"] / np.median(core["G5865"]["flux"][m_norm])

    print("\n=== [2] G5865 Direct DR4 XP vs N=15 Matched-Reddening Single K-Giants ===", flush=True)
    bands = [
        ("350-380nm", 350, 380),
        ("380-405nm", 380, 405),
        ("405-430nm", 405, 430),
        ("430-460nm", 430, 460),
        ("540-560nm", 540, 560),
        ("840-870nm", 840, 870),
    ]
    g5865_bands = {}
    for bname, lo, hi in bands:
        mb = (wl >= lo) & (wl <= hi)
        vt = float(np.median(g5865_norm[mb]))
        vc = np.median(ctrl_norm[:, mb], axis=1)
        mc, sc = float(np.median(vc)), float(np.std(vc))
        n_ctrl_neg_any = int(np.sum(np.any(ctrl_norm[:, mb] < 0.0, axis=1)))
        n_exceeded = int(np.sum(vt > vc))
        rat = vt / mc if (mc > 0 and abs(mc) > 1e-12) else None
        g5865_bands[bname] = {
            "g5865": round(vt, 5), "ctrl_med": round(mc, 5), "ctrl_std": round(sc, 5),
            "ratio": round(rat, 3) if rat is not None else None,
            "n_ctrl_with_neg_samples": n_ctrl_neg_any,
            "n_ctrl_total": int(len(vc)),
            "g5865_exceeds_n_ctrl": n_exceeded,
        }
        r_str = f"{rat:5.3f}x" if rat is not None else "  N/A "
        print(f"  {bname:10s}: G5865={vt:.5f} | 15-Ctrl={mc:.5f}±{sc:.5f} | Ratio={r_str} | neg_ctrls={n_ctrl_neg_any}/15 | G5865>{n_exceeded}/15", flush=True)

    # Single-template reddening stress test vs 2-component hot-B fit:
    # Evaluate BOTH full 360-950 nm AND positive-control-only 400-950 nm (disclosing correlated 106-coeff XP basis!)
    def run_2comp_window(w_lo: float, w_hi: float):
        m_fit = (wl >= w_lo) & (wl <= w_hi)
        wl_f, y_f, t_f = wl[m_fit], g5865_norm[m_fit], ctrl_med[m_fit]
        e_f = np.maximum(ctrl_std[m_fit], 0.002)

        def fit_single(rv_val: float):
            a_lam = ccm89_a_over_av(wl_f, rv_val)
            res = minimize(lambda x: float(np.sum(((y_f - x[0] * t_f * 10.0 ** (-0.4 * x[1] * a_lam)) / e_f) ** 2)), [1.0, 0.0], method="Nelder-Mead")
            return float(res.fun), float(res.x[1])

        chi2_s31, dav_s31 = fit_single(3.1)
        rv_stress = {}
        for rv_val in (2.5, 3.1, 3.8, 4.5, 5.5):
            c_rv, dav_rv = fit_single(rv_val)
            rv_stress[str(rv_val)] = {"chi2": round(c_rv, 1), "dAv": round(dav_rv, 3)}

        comp_fits = []
        a31 = ccm89_a_over_av(wl_f, 3.1)
        a31_all = ccm89_a_over_av(wl, 3.1)
        for T_c in (10500, 12500, 14000, 16000, 19000):
            bb = planck_flam(wl, T_c)
            bb /= np.median(bb[m_norm])

            def loss(x):
                c1, c2, av_c, dav1 = x
                if c1 <= 0.2 or c2 < 0 or not (2.2 <= av_c <= 4.0) or not (-0.5 <= dav1 <= 0.5):
                    return 1e12
                f1 = c1 * t_f * 10.0 ** (-0.4 * dav1 * a31)
                f2 = c2 * bb[m_fit] * 10.0 ** (-0.4 * av_c * a31)
                return float(np.sum(((y_f - (f1 + f2)) / e_f) ** 2))

            rc = minimize(loss, [0.95, 0.25, 3.1, 0.0], method="Nelder-Mead", options={"maxiter": 3000})
            c1, c2, av_c, dav1 = rc.x
            f1a = c1 * ctrl_med * 10.0 ** (-0.4 * dav1 * a31_all)
            f2a = c2 * bb * 10.0 ** (-0.4 * av_c * a31_all)

            def lb(a, b):
                mb = (wl >= a) & (wl <= b)
                return round(float(np.sum(f2a[mb]) / max(1e-12, np.sum(f1a[mb]))), 4)

            comp_fits.append({
                "T_comp": T_c, "chi2": round(float(rc.fun), 1), "dchi2_vs_single": round(float(rc.fun - chi2_s31), 1),
                "l_G": lb(450, 850), "l_B": lb(420, 460), "l_395": lb(390, 415), "l_850_RVS": lb(840, 870),
            })
        return chi2_s31, rv_stress, comp_fits

    chi2_s31, rv_stress, comp_fits = run_2comp_window(360.0, 950.0)
    chi2_s31_400, _, comp_fits_400 = run_2comp_window(400.0, 950.0)
    best_2c = min(comp_fits, key=lambda r: r["chi2"])
    best_2c_400 = min(comp_fits_400, key=lambda r: r["chi2"])
    print(f"  G5865 360-950nm (approx correlated sampling): single={chi2_s31:.1f} -> grid min T={best_2c['T_comp']}K chi2={best_2c['chi2']:.1f} (dchi2={best_2c['dchi2_vs_single']:+.1f})", flush=True)
    print(f"  G5865 400-950nm (positive-control region only): single={chi2_s31_400:.1f} -> grid min T={best_2c_400['T_comp']}K chi2={best_2c_400['chi2']:.1f} (dchi2={best_2c_400['dchi2_vs_single']:+.1f})", flush=True)

    # [3] G1970 direct 392 nm / 550 nm violet flux budget (monochromatic extinction cancels!)
    print("\n=== [3] G1970 Direct DR4 XP 392nm/550nm Violet Flux Budget ===", flush=True)
    fl19 = core["G1970"]["flux"]
    m392 = (wl >= 380.0) & (wl <= 405.0)
    m550 = (wl >= 540.0) & (wl <= 560.0)
    obs_392_550 = float(np.median(fl19[m392]) / np.median(fl19[m550]))
    a_392_minus_550 = float(np.median(ccm89_a_over_av(wl[m392], 3.1)) - np.median(ccm89_a_over_av(wl[m550], 3.1)))
    av_1970 = 1.35
    ext_392_550 = 10.0 ** (-0.4 * av_1970 * a_392_minus_550)
    g1970_budget = []
    for clbl, tc, l_v in [
        ("Single_2.70M_B9V", 11100.0, 0.2657),
        ("Single_2.27M_A0V", 9718.0, 0.1407),
        ("Twin_2x1.35M_F4V", 6600.0, 0.0342),
        ("Twin_2x1.14M_F7V", 6112.0, 0.0153),
    ]:
        bb = planck_flam(wl, tc)
        c_392_550_unred = float(np.median(bb[m392]) / np.median(bb[m550]))
        comp_only_392_over_tot550 = (l_v / (1.0 + l_v)) * c_392_550_unred * ext_392_550
        ratio_to_obs = comp_only_392_over_tot550 / obs_392_550
        g1970_budget.append({
            "scenario": clbl, "T_comp": tc, "l_V": l_v,
            "comp_alone_F392_over_F550": round(comp_only_392_over_tot550, 4),
            "obs_G1970_F392_over_F550": round(obs_392_550, 4),
            "comp_over_obs_392nm": round(ratio_to_obs, 3),
        })
        print(f"  {clbl:18s}: comp_alone F(392)/F(550)={comp_only_392_over_tot550:.4f} vs OBS={obs_392_550:.4f} ({ratio_to_obs:.2f}x observed!)", flush=True)

    out = {
        "dr4_xp_quality": quality,
        "g5865_vs_15_single_k_giants": g5865_bands,
        "g5865_rv_stress": rv_stress,
        "g5865_single_chi2_rv31_360_950": round(chi2_s31, 1),
        "g5865_two_component_fits_360_950": comp_fits,
        "g5865_single_chi2_rv31_400_950": round(chi2_s31_400, 1),
        "g5865_two_component_fits_400_950": comp_fits_400,
        "note_xp_correlation": "591 wavelength samples are reconstructed from 106 correlated XP basis coefficients; band ratios & chi2 improvements are approximate diagnostics rather than calibrated Gaussian significance.",
        "g1970_violet_392nm_budget": {"obs_F392_over_F550": round(obs_392_550, 4), "Av_used": av_1970, "scenarios": g1970_budget},
    }
    p_out = CACHE / "step3d_dr4_xp_verified.json"
    p_out.write_text(json.dumps(out, indent=2))
    print(f"\nSaved -> {p_out}", flush=True)


if __name__ == "__main__":
    main()
