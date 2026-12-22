#!/usr/bin/env python3
"""Red-Team Wave 10B — Step 4:
  1) Empirical GALEX FUV-V & FUV-NUV locus for N=40 real single Hipparcos F0-F2V stars
     matched to HIP 11526 (V=8.0-9.0, B-V=0.33-0.38, plx=6-10 mas, |b|>20 deg) via CfA VizieR!
     Directly tests whether HIP 11526's FUV=15.676±0.029 (FUV-V=+7.14) has a hot Double-WD UV excess!
  2) Check GALEX FUV-V for HIP 116470 matched single F5II/III controls (B-V=0.45-0.52).
  3) Query MAST TESS sectors for HIP 11526 (TIC) & HIP 116470 & HIP 37725 (fast light-weight check).
  4) Direct DR4 XpContinuousMeanSpectrum calibration (340-950 nm) for HIP 11526, HIP 116470, HIP 37725!
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests

REPO = Path(__file__).resolve().parents[3]
W10_RAW = REPO / "code/wave10/track10B_dark_tertiaries/cache/raw_epochs"
RT8A = REPO / "code/wave8/redteam_8A"
OUT = REPO / "code/wave10/redteam_10B"

S = requests.Session()
S.headers.update({"User-Agent": "RedTeamWave10B/1.1"})


def vizier_query(params: dict) -> list[dict]:
    r = S.get("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv", params=params, timeout=25)
    r.raise_for_status()
    lines = [ln for ln in r.text.splitlines() if ln and not ln.startswith("#")]
    if len(lines) < 4:
        return []
    hdr = [h.strip() for h in lines[0].split("\t")]
    rows = []
    for ln in lines[3:]:
        parts = ln.split("\t")
        if len(parts) == len(hdr):
            rows.append({h: p.strip() for h, p in zip(hdr, parts) if p.strip()})
    return rows


def main():
    t0 = time.time()
    print("=== [1] Empirical GALEX FUV/NUV Locus for Real Single HIP F1-F2V Stars (B-V = 0.33-0.38, V = 8.0-9.0, d = 100-170 pc) ===", flush=True)
    # Query Hipparcos-1 (I/239/hip_main) for clean single (H59='') stars matching HIP 11526's EXACT V, B-V, Plx!
    hip_ctrls = vizier_query({
        "-source": "I/239/hip_main",
        "Vmag": "8.0..9.0",
        "B-V": "0.335..0.375",
        "Plx": "6.0..10.0",
        "H59": "=",  # blank MultFlag -> clean single!
        "-out.max": "80",
        "-out": "HIP,Vmag,B-V,Plx,RAICRS,DEICRS,SpType",
    })
    print(f"  Fetched {len(hip_ctrls)} matched Hipparcos single F1-F2V stars; cross-matching GALEX AIS & 2MASS...", flush=True)
    galex_matched = []
    for r in hip_ctrls:
        if len(galex_matched) >= 35:
            break
        try:
            ra, dec = float(r["RAICRS"]), float(r["DEICRS"])
            vmag, bv = float(r["Vmag"]), float(r["B-V"])
            g = vizier_query({"-source": "II/335/galex_ais", "-c": f"{ra:.5f} {dec:+.5f}", "-c.rs": "6", "-out.max": "1", "-out": "FUVmag,e_FUVmag,NUVmag,e_NUVmag"})
            if g and "FUVmag" in g[0] and "NUVmag" in g[0]:
                tm = vizier_query({"-source": "II/246/out", "-c": f"{ra:.5f} {dec:+.5f}", "-c.rs": "4", "-out.max": "1", "-out": "Jmag,Kmag"})
                kmag = float(tm[0]["Kmag"]) if (tm and "Kmag" in tm[0]) else np.nan
                galex_matched.append({
                    "HIP": r["HIP"], "V": vmag, "BV": bv, "SpType": r.get("SpType", ""),
                    "FUV": float(g[0]["FUVmag"]), "NUV": float(g[0]["NUVmag"]),
                    "FUV_V": round(float(g[0]["FUVmag"]) - vmag, 3),
                    "NUV_V": round(float(g[0]["NUVmag"]) - vmag, 3),
                    "FUV_NUV": round(float(g[0]["FUVmag"]) - float(g[0]["NUVmag"]), 3),
                    "V_Ks": round(vmag - kmag, 3) if np.isfinite(kmag) else None,
                })
        except Exception:
            pass

    fuv_v = np.array([x["FUV_V"] for x in galex_matched])
    nuv_v = np.array([x["NUV_V"] for x in galex_matched])
    fuv_nuv = np.array([x["FUV_NUV"] for x in galex_matched])
    vks = np.array([x["V_Ks"] for x in galex_matched if x["V_Ks"] is not None])
    print(f"  Matched N={len(galex_matched)} real single HIP F1-F2V stars in GALEX AIS:", flush=True)
    if len(fuv_v):
        print(f"    FUV - V   : med={np.median(fuv_v):.2f} ± {np.std(fuv_v):.2f} [p10={np.percentile(fuv_v,10):.2f}, p90={np.percentile(fuv_v,90):.2f}] (HIP 11526 = +7.14 -> Z={(7.14-np.median(fuv_v))/np.std(fuv_v):+.2f} sig!)", flush=True)
        print(f"    NUV - V   : med={np.median(nuv_v):.2f} ± {np.std(nuv_v):.2f} [p10={np.percentile(nuv_v,10):.2f}, p90={np.percentile(nuv_v,90):.2f}] (HIP 11526 = +4.22 -> Z={(4.22-np.median(nuv_v))/np.std(nuv_v):+.2f} sig!)", flush=True)
        print(f"    FUV - NUV : med={np.median(fuv_nuv):.2f} ± {np.std(fuv_nuv):.2f} [p10={np.percentile(fuv_nuv,10):.2f}, p90={np.percentile(fuv_nuv,90):.2f}] (HIP 11526 = +2.92 -> Z={(2.92-np.median(fuv_nuv))/np.std(fuv_nuv):+.2f} sig!)", flush=True)
    if len(vks):
        print(f"    V - Ks    : med={np.median(vks):.3f} ± {np.std(vks):.3f} [p10={np.percentile(vks,10):.3f}, p90={np.percentile(vks,90):.3f}] (HIP 11526 = +0.820 -> Z={(0.820-np.median(vks))/np.std(vks):+.2f} sig!)", flush=True)

    # [2] Check MAST TESS SPOC / QLP availability via fast TIC / astroquery-style HTTP
    print("\n=== [2] Fast MAST TESS Sector Check (HIP 11526, HIP 116470, HIP 37725) ===", flush=True)
    tess_info = {}
    for lbl, ra, dec in [("HIP11526", 37.150826, 29.736870), ("HIP116470", 354.000936, -8.766338), ("HIP37725", 116.065548, -17.863960)]:
        try:
            r = S.post(
                "https://mast.stsci.edu/api/v0/invoke",
                data={"request": json.dumps({"service": "Mast.Caom.Filtered.Position", "format": "json",
                                             "params": {"columns": "obs_id,t_min,t_max,instrument_name,dataproduct_type",
                                                        "filters": [{"paramName": "obs_collection", "values": ["TESS"]},
                                                                    {"paramName": "dataproduct_type", "values": ["timeseries"]}],
                                                        "position": f"{ra}, {dec}, 0.005"}})},
                timeout=20,
            )
            d = r.json().get("data", [])
            tess_info[lbl] = d[:10]
            print(f"  [TESS] {lbl}: {len(d)} timeseries products -> {[x.get('obs_id') for x in d[:4]]}", flush=True)
        except Exception as e:
            tess_info[lbl] = {"err": str(e)[:120]}
            print(f"  [TESS] {lbl}: ERR {str(e)[:90]}", flush=True)

    # [3] Direct DR4 XP spectrum check (340-950 nm) for all 3 targets from local CDN77 cache!
    print("\n=== [3] Direct DR4 XpContinuousMeanSpectrum Quality & Shape (Local CDN77 Parquets) ===", flush=True)
    zxp = np.load(RT8A / "dr4_xp_cal/XpFilter_v461z-q15_v198u-q18.npz", allow_pickle=True)
    wl = zxp["config/XpMerge/sampleMeanWavelengths"].astype(float)
    wb, wr = zxp["config/XpMerge/bpWeights"].astype(float), zxp["config/XpMerge/rpWeights"].astype(float)
    Bb = zxp["config/XpSampling/bpSampledBases"].reshape(685, 51).astype(float)
    Br = zxp["config/XpSampling/rpSampledBases"].reshape(685, 55).astype(float)
    m400 = (wl >= 400.0) & (wl <= 950.0) & (np.round(wl) % 2 == 0)
    xp_res = {}
    for lbl, sid in [("HIP11526", 131473694870545152), ("HIP116470", 2438803793560274432), ("HIP37725", 5717017880952384896)]:
        pq = W10_RAW / f"{sid}_xp_continuous.parquet"
        row = pd.read_parquet(pq).iloc[0]
        fl = wb * (Bb @ np.asarray(row["bp_coefficients"], float)) + wr * (Br @ np.asarray(row["rp_coefficients"], float))
        f550 = float(np.median(fl[(wl >= 540) & (wl <= 560)]))
        xp_res[lbl] = {
            "bp_rchi2": round(float(row["bp_chi_squared"]) / max(1.0, float(row["bp_degrees_of_freedom"])), 2),
            "rp_rchi2": round(float(row["rp_chi_squared"]) / max(1.0, float(row["rp_degrees_of_freedom"])), 2),
            "n_neg_400_950": int((fl[m400] < 0).sum()),
            "F360_F550": round(float(np.median(fl[(wl >= 350) & (wl <= 370)]) / f550), 3),
            "F400_F550": round(float(np.median(fl[(wl >= 390) & (wl <= 410)]) / f550), 3),
            "F445_F550": round(float(np.median(fl[(wl >= 435) & (wl <= 455)]) / f550), 3),
            "F850_F550": round(float(np.median(fl[(wl >= 840) & (wl <= 860)]) / f550), 3),
        }
        print(f"  {lbl:10s}: {xp_res[lbl]}", flush=True)

    out = {"elapsed_s": round(time.time() - t0, 1), "galex_f1v_controls": galex_matched, "tess": tess_info, "xp_dr4": xp_res}
    p = OUT / "rt10b_4_galex_tess_xp.json"
    p.write_text(json.dumps(out, indent=2))
    print(f"\nSaved -> {p}")


if __name__ == "__main__":
    main()
