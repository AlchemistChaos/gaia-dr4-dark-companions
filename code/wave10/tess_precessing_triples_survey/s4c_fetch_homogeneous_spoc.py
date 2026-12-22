#!/usr/bin/env python3
"""
Part 2.4c Network Fetch (~20 MB total, $0.00 Paid API):
Fetch 100% HOMOGENEOUS official 2-minute SPOC light curves + exact FITS CROWDSAP/FLFRCSAP
headers across ALL available sectors for our two flagship survey discoveries:
  1. TIC 34040424  (Gaia DR4 2334050846881528576): SPOC 2-min Sectors [2, 29, 69, 96, 107] (2018-2026)
  2. TIC 415469752 (Gaia DR4 2007620000826008320): SPOC 2-min Sectors [16, 17, 24, 57, 77, 83] (2019-2024)
"""
from __future__ import annotations

import io
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.io import fits

REPO = Path(__file__).resolve().parents[3]
OUT = REPO / "code/wave10/tess_precessing_triples_survey"
LC_DIR = OUT / "tess_lcs"

SESS = requests.Session()
SESS.headers.update({"User-Agent": "Antigravity-Wave10A-SPOC2min/1.0"})


def fetch_spoc_2min(tic: int) -> dict:
    payload = {
        "service": "Mast.Caom.Filtered",
        "format": "json",
        "params": {
            "columns": "obs_id,provenance_name,dataURL",
            "filters": [
                {"paramName": "target_name", "values": [str(tic)]},
                {"paramName": "provenance_name", "values": ["SPOC"]},
                {"paramName": "dataproduct_type", "values": ["timeseries"]},
            ],
        },
    }
    r = SESS.post("https://mast.stsci.edu/api/v0/invoke", data={"request": json.dumps(payload)}, timeout=35)
    r.raise_for_status()
    rows = r.json().get("data", [])
    sec_map = {}
    for row in rows:
        url = row.get("dataURL") or ""
        obs_id = row.get("obs_id") or ""
        # Official 2-min SPOC LC ends with _s_lc.fits (not _a_fast-lc.fits 20-sec!)
        if not url.endswith("_lc.fits"):
            continue
        m = re.search(r"-s(\d{4})-", obs_id + " " + url)
        if not m:
            continue
        sec = int(m.group(1))
        if sec not in sec_map:
            sec_map[sec] = url

    frames = []
    meta_secs = {}
    mb_tot = 0.0
    for sec in sorted(sec_map.keys()):
        url = sec_map[sec]
        full_url = f"https://mast.stsci.edu/api/v0.1/Download/file?uri={url}" if url.startswith("mast:") else url
        print(f"  TIC {tic} Sec {sec:3d}: downloading official 2-min SPOC ...", flush=True)
        fr = None
        for attempt in range(4):
            try:
                fr = SESS.get(full_url, timeout=60)
                if fr.status_code == 200:
                    break
            except Exception as e:
                print(f"    retry {attempt+1} ({str(e)[:60]})", flush=True)
                import time as _t
                _t.sleep(2.0)
        if fr is None or fr.status_code != 200:
            print(f"    SKIP Sec {sec} after retries", flush=True)
            continue
        mb_tot += len(fr.content) / 1e6
        with fits.open(io.BytesIO(fr.content)) as hdul:
            h0, h1 = hdul[0].header, hdul[1].header
            d = hdul[1].data
            meta_secs[str(sec)] = {
                "CAMERA": h0.get("CAMERA"), "CCD": h0.get("CCD"),
                "TESSMAG": h0.get("TESSMAG"),
                "CROWDSAP": round(float(h1.get("CROWDSAP")), 5) if h1.get("CROWDSAP") is not None else None,
                "FLFRCSAP": round(float(h1.get("FLFRCSAP")), 5) if h1.get("FLFRCSAP") is not None else None,
                "EXPTIME_S": round(float(h1.get("TIMEDEL", 0) * 86400.0), 1),
            }
            t = np.asarray(d["TIME"], dtype=float)
            pdc = np.asarray(d["PDCSAP_FLUX"], dtype=float)
            sap = np.asarray(d["SAP_FLUX"], dtype=float)
            q = np.asarray(d["QUALITY"], dtype=int)
            c1 = np.asarray(d["MOM_CENTR1"], dtype=float)
            c2 = np.asarray(d["MOM_CENTR2"], dtype=float)
            p1 = np.asarray(d["POS_CORR1"], dtype=float) if "POS_CORR1" in d.names else np.zeros_like(c1)
            p2 = np.asarray(d["POS_CORR2"], dtype=float) if "POS_CORR2" in d.names else np.zeros_like(c2)
            ok = np.isfinite(t) & np.isfinite(pdc) & (pdc > 0)
            med_pdc = float(np.median(pdc[ok & (q == 0)]))
            med_sap = float(np.median(sap[ok & (q == 0) & np.isfinite(sap)]))
            frames.append(pd.DataFrame({
                "sector": np.full(int(np.sum(ok)), sec, dtype=np.int16),
                "btjd": t[ok],
                "pdc_norm": pdc[ok] / med_pdc,
                "sap_norm": sap[ok] / med_sap,
                "quality": q[ok].astype(np.int32),
                "mom_c1": c1[ok] - np.where(np.isfinite(p1[ok]), p1[ok], 0.0),
                "mom_c2": c2[ok] - np.where(np.isfinite(p2[ok]), p2[ok], 0.0),
            }))
            print(f"    -> CAM={meta_secs[str(sec)]['CAMERA']} CCD={meta_secs[str(sec)]['CCD']} CROWDSAP={meta_secs[str(sec)]['CROWDSAP']} FLFRCSAP={meta_secs[str(sec)]['FLFRCSAP']} n={int(np.sum(ok))}", flush=True)

    df = pd.concat(frames, ignore_index=True)
    out_p = LC_DIR / f"tic_{tic}_spoc2min_homogeneous.parquet"
    df.to_parquet(out_p, index=False)
    return {"tic": tic, "path": str(out_p.relative_to(REPO)), "n_sectors": len(meta_secs), "mb": round(mb_tot, 2), "sectors_meta": meta_secs}


def main():
    res = {}
    for tic in [34040424, 415469752]:
        res[f"TIC_{tic}"] = fetch_spoc_2min(tic)
    out_j = OUT / "s4c_homogeneous_spoc2min_receipt.json"
    out_j.write_text(json.dumps(res, indent=2, allow_nan=False))
    print("\nSaved homogeneous 2-min SPOC receipt to", out_j)


if __name__ == "__main__":
    main()
