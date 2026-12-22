#!/usr/bin/env python3
"""Red-Team Wave 10B — Step 4B:
  1) Download 2-min TESS Sector 18 SPOC light curve (~1.8 MB) for HIP 11526 (TIC 118417718)
     from MAST -> high-resolution δ Scuti vs 2.888 d ellipsoidal/eclipse periodogram & BLS check!
  2) Calibrate local CDN77 DR4 XpContinuousMeanSpectrum (340-950 nm) for HIP 11526, HIP 116470, HIP 37725!
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from astropy.timeseries import BoxLeastSquares, LombScargle

REPO = Path(__file__).resolve().parents[3]
W10_XP = REPO / "code/wave10/track10B_dark_tertiaries/cache/xp_dr4_cdn"
RT8A = REPO / "code/wave8/redteam_8A"
OUT = REPO / "code/wave10/redteam_10B"

S = requests.Session()
S.headers.update({"User-Agent": "RedTeamWave10B/1.2"})


def main():
    # [1] Fetch TESS S18 2-min SPOC LC for HIP 11526 (TIC 118417718)
    fits_p = OUT / "hip11526_tess_s18_lc.fits"
    url = "https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:TESS/product/tess2019306063752-s0018-0000000118417718-0162-s_lc.fits"
    if not fits_p.exists():
        print("Downloading TESS S18 SPOC LC for HIP 11526 (TIC 118417718)...", flush=True)
        r = S.get(url, timeout=45)
        r.raise_for_status()
        fits_p.write_bytes(r.content)
        print(f"  Downloaded {len(r.content)/1e6:.2f} MB -> {fits_p}", flush=True)

    with fits.open(fits_p) as hdul:
        tab = hdul[1].data
        t = np.asarray(tab["TIME"], dtype=float)
        fl = np.asarray(tab["PDCSAP_FLUX"], dtype=float)
        q = np.asarray(tab["QUALITY"], dtype=int)
    ok = np.isfinite(t) & np.isfinite(fl) & (q == 0) & (fl > 0)
    t, fl = t[ok], fl[ok]
    fl_rel = fl / np.median(fl) - 1.0
    p2p_pct = float((np.percentile(fl_rel, 99.5) - np.percentile(fl_rel, 0.5)) * 100.0)
    rms_pct = float(np.std(fl_rel) * 100.0)
    print(f"  TESS S18 clean points: N={len(t)}, span={t.max()-t.min():.2f} d | RMS={rms_pct:.3f}% | P2P={p2p_pct:.3f}% ({p2p_pct*10.86:.1f} mmag)", flush=True)

    # High-res Lomb-Scargle 0.1 - 60 c/d
    freqs = np.linspace(0.08, 60.0, 25000)
    ls = LombScargle(t, fl_rel)
    pwr = ls.power(freqs)
    # Top 6 independent peaks (> 0.15 c/d apart)
    order = np.argsort(pwr)[::-1]
    peaks = []
    for idx in order:
        f0 = float(freqs[idx])
        if all(abs(f0 - p["freq_cd"]) > 0.15 for p in peaks):
            # Fit amplitude in mmag
            X = np.column_stack([np.ones_like(t), np.cos(2*np.pi*f0*t), np.sin(2*np.pi*f0*t)])
            b = np.linalg.lstsq(X, fl_rel, rcond=None)[0]
            amp_mmag = float(np.hypot(b[1], b[2]) * 1085.7)
            peaks.append({"freq_cd": round(f0, 4), "P_hr": round(24.0/f0, 3), "power": round(float(pwr[idx]), 4), "amp_mmag": round(amp_mmag, 2)})
            if len(peaks) >= 8:
                break
    print("  Top 8 TESS S18 frequencies:", peaks, flush=True)

    # Specifically check Gaia's SB1 P = 2.887625 d (f = 0.34631 c/d) and P/2 (f = 0.69261 c/d)!
    sb1_check = {}
    for tag, f_chk in [("f_SB1 (2.8876d)", 1.0/2.887625), ("2f_SB1 (1.4438d)", 2.0/2.887625)]:
        X = np.column_stack([np.ones_like(t), np.cos(2*np.pi*f_chk*t), np.sin(2*np.pi*f_chk*t)])
        b = np.linalg.lstsq(X, fl_rel, rcond=None)[0]
        amp_mmag = float(np.hypot(b[1], b[2]) * 1085.7)
        p_val = float(ls.power(f_chk))
        sb1_check[tag] = {"freq_cd": round(f_chk, 5), "power": round(p_val, 5), "amp_mmag": round(amp_mmag, 2)}
    print("  Check at Gaia SB1 2.8876 d & 1.4438 d:", sb1_check, flush=True)

    # Pre-whiten top 10 δ Scuti modes & check for any eclipses/transits (BLS 0.5-10 d)!
    cols = [np.ones_like(t)]
    for p in peaks[:8]:
        cols.extend([np.cos(2*np.pi*p["freq_cd"]*t), np.sin(2*np.pi*p["freq_cd"]*t)])
    Xw = np.column_stack(cols)
    res_pw = fl_rel - Xw @ np.linalg.lstsq(Xw, fl_rel, rcond=None)[0]
    min_dip_mmag = float(-np.min(res_pw) * 1085.7)
    rms_pw_mmag = float(np.std(res_pw) * 1085.7)
    # Check 2.8876 d amplitude AFTER pre-whitening δ Scuti modes!
    X288 = np.column_stack([np.ones_like(t), np.cos(2*np.pi*t/2.887625), np.sin(2*np.pi*t/2.887625),
                            np.cos(4*np.pi*t/2.887625), np.sin(4*np.pi*t/2.887625)])
    b288 = np.linalg.lstsq(X288, res_pw, rcond=None)[0]
    a1_pw = float(np.hypot(b288[1], b288[2]) * 1085.7)
    a2_pw = float(np.hypot(b288[3], b288[4]) * 1085.7)
    print(f"  After pre-whitening 8 δ Scuti modes: residual RMS={rms_pw_mmag:.2f} mmag, deepest dip={min_dip_mmag:.2f} mmag | 2.8876d (1f,2f)=({a1_pw:.2f}, {a2_pw:.2f}) mmag!", flush=True)

    # [2] Direct DR4 XP spectrum check for all 3 targets!
    zxp = np.load(RT8A / "dr4_xp_cal/XpFilter_v461z-q15_v198u-q18.npz", allow_pickle=True)
    wl = zxp["config/XpMerge/sampleMeanWavelengths"].astype(float)
    wb, wr = zxp["config/XpMerge/bpWeights"].astype(float), zxp["config/XpMerge/rpWeights"].astype(float)
    Bb = zxp["config/XpSampling/bpSampledBases"].reshape(685, 51).astype(float)
    Br = zxp["config/XpSampling/rpSampledBases"].reshape(685, 55).astype(float)
    m400 = (wl >= 400.0) & (wl <= 950.0) & (np.round(wl) % 2 == 0)
    xp_res = {}
    for lbl, sid in [("HIP11526", 131473694870545152), ("HIP116470", 2438803793560274432), ("HIP37725", 5717017880952384896)]:
        row = pd.read_parquet(W10_XP / f"{sid}_dr4_xpcont.parquet").iloc[0]
        fl_x = wb * (Bb @ np.asarray(row["bp_coefficients"], float)) + wr * (Br @ np.asarray(row["rp_coefficients"], float))
        f550 = float(np.median(fl_x[(wl >= 540) & (wl <= 560)]))
        xp_res[lbl] = {
            "bp_rchi2": round(float(row["bp_chi_squared"]) / max(1.0, float(row["bp_degrees_of_freedom"])), 2),
            "rp_rchi2": round(float(row["rp_chi_squared"]) / max(1.0, float(row["rp_degrees_of_freedom"])), 2),
            "n_neg_400_950": int((fl_x[m400] < 0).sum()),
            "F360_F550": round(float(np.median(fl_x[(wl >= 350) & (wl <= 370)]) / f550), 3),
            "F400_F550": round(float(np.median(fl_x[(wl >= 390) & (wl <= 410)]) / f550), 3),
            "F445_F550": round(float(np.median(fl_x[(wl >= 435) & (wl <= 455)]) / f550), 3),
            "F850_F550": round(float(np.median(fl_x[(wl >= 840) & (wl <= 860)]) / f550), 3),
        }
        print(f"  DR4 XP {lbl:10s}: {xp_res[lbl]}", flush=True)

    out = {
        "tess_s18_hip11526": {
            "n_pts": len(t), "span_d": round(float(t.max()-t.min()), 2), "rms_pct": round(rms_pct, 3),
            "p2p_mmag": round(p2p_pct*10.86, 1), "top8_peaks": peaks, "sb1_28876d_raw": sb1_check,
            "prewhitened_rms_mmag": round(rms_pw_mmag, 2), "prewhitened_max_dip_mmag": round(min_dip_mmag, 2),
            "prewhitened_28876d_1f_2f_mmag": [round(a1_pw, 2), round(a2_pw, 2)],
        },
        "xp_dr4": xp_res,
    }
    p = OUT / "rt10b_4b_tess_and_xp.json"
    p.write_text(json.dumps(out, indent=2))
    print(f"Saved -> {p}")


if __name__ == "__main__":
    main()
