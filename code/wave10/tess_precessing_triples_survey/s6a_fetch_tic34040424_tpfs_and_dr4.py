#!/usr/bin/env python3
"""
Part 2.6a Network Fetch (< 120 MB total, $0.00 paid API spend):
1. Fetch raw Gaia DR4 epoch products (`gaia_source`, `epoch_astrometry` + flattened transits,
   `epoch_rv`, `epoch_photometry`, `nss_epoch_flags`) for TIC 34040424 (`Gaia DR4 2334050846881528576`)
   from ESA CDN77 via `datalink_fetch.py` (~150 KB!).
2. Download official MAST 2-minute SPOC Target Pixel Files (`_tp.fits` with full WCS headers!) for
   TIC 34040424 in Sectors 2, 69, and 107 (for pixel-level difference-image PRF localization on BOTH
   the 61-101 ppt primary transits AND the 6.92 ppt secondary occultations, plus S107 CCD 4 check!).
"""
from __future__ import annotations

import json
import re
import sys
import time
from pathlib import Path

import pandas as pd
import requests
from astropy.io import fits

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "code/agy_alpha/infra"))
from datalink_fetch import fetch_product_for_sources, flatten_epoch_astrometry_transits

OUT = REPO / "code/wave10/tess_precessing_triples_survey/tic34040424_package"
DR4_DIR = OUT / "dr4_epochs"
TPF_DIR = OUT / "spoc_tpfs"
DR4_DIR.mkdir(parents=True, exist_ok=True)
TPF_DIR.mkdir(parents=True, exist_ok=True)

SID = 2334050846881528576
TIC = 34040424
SESS = requests.Session()
SESS.headers.update({"User-Agent": "Antigravity-Wave10A-TIC34040424/1.0"})


def fetch_dr4_epochs() -> dict:
    print("=== [1] Checking/Fetching Raw Gaia DR4 Epoch Products for TIC 34040424 (2334050846881528576) ===", flush=True)
    rec = {}
    for prod in ["gaia_source", "epoch_astrometry", "epoch_rv", "epoch_photometry", "nss_epoch_flags"]:
        p = DR4_DIR / f"{prod}.parquet"
        if p.exists() and p.stat().st_size > 100:
            df = pd.read_parquet(p)
            info = {"status": "cached", "rows": int(len(df)), "kb": round(p.stat().st_size / 1024.0, 1)}
            if prod == "epoch_astrometry" and (DR4_DIR / "epoch_astrometry_transits.parquet").exists():
                info["n_transits_flat"] = int(len(pd.read_parquet(DR4_DIR / "epoch_astrometry_transits.parquet")))
            rec[prod] = info
            print(f"  {prod:20s}: {info}", flush=True)
            continue
        try:
            df = fetch_product_for_sources([SID], prod, max_workers=2, retries=2)
            if len(df) > 0:
                df.to_parquet(p, index=False)
                info = {"status": "ok", "rows": int(len(df)), "kb": round(p.stat().st_size / 1024.0, 1)}
                if prod == "epoch_astrometry":
                    flat = flatten_epoch_astrometry_transits(df, clip_sigma=4.0)
                    flat.to_parquet(DR4_DIR / "epoch_astrometry_transits.parquet", index=False)
                    info["n_transits_flat"] = int(len(flat))
                rec[prod] = info
                print(f"  {prod:20s}: {info}", flush=True)
            else:
                rec[prod] = {"status": "empty", "rows": 0}
                print(f"  {prod:20s}: EMPTY", flush=True)
        except Exception as e:
            rec[prod] = {"status": "error", "error": str(e)[:120]}
            print(f"  {prod:20s}: ERROR {e}", flush=True)
    return rec


def fetch_spoc_tpfs() -> dict:
    print("\n=== [2] Fetching MAST SPOC/TESS-SPOC TPFs for TIC 34040424 (Sec 2, 69, 107; < 130 MB cap) ===", flush=True)
    payload = {
        "service": "Mast.Caom.Filtered",
        "format": "json",
        "params": {
            "columns": "obs_id,provenance_name,obs_collection,dataURL,obsid",
            "filters": [
                {"paramName": "target_name", "values": [str(TIC)]},
                {"paramName": "provenance_name", "values": ["SPOC", "TESS-SPOC"]},
            ],
        },
    }
    r = SESS.post("https://mast.stsci.edu/api/v0/invoke", data={"request": json.dumps(payload)}, timeout=60)
    r.raise_for_status()
    rows = r.json().get("data", [])
    print(f"  MAST CAOM returned {len(rows)} SPOC/TESS-SPOC obs rows", flush=True)

    target_secs = [2, 69, 107]
    obs_by_sec = {}
    for row in rows:
        oid = row.get("obs_id") or ""
        prov = (row.get("provenance_name") or "").upper()
        durl = row.get("dataURL") or ""
        m = re.search(r"-s(\d{4})-", oid)
        if not m:
            continue
        sec = int(m.group(1))
        if sec not in target_secs:
            continue
        # Prefer TESS-SPOC on Sec 2 (3 MB, 1800s!) and Sec 69 (28 MB, 200s!) and SPOC on Sec 107 (2-min!)
        prio = 3 if ("TESS-SPOC" in prov and sec in (2, 69)) else (3 if (prov == "SPOC" and sec == 107) else 1)
        if sec not in obs_by_sec or prio > obs_by_sec[sec][0]:
            obs_by_sec[sec] = (prio, prov, row.get("obsid"), oid, durl)

    rec = {}
    mb_tot = 0.0
    for sec in target_secs:
        out_p = TPF_DIR / f"tic34040424_s{sec:04d}_tp.fits"
        if sec not in obs_by_sec:
            rec[f"sec{sec}"] = {"status": "not_found"}
            continue
        _, prov, obsid, oid, durl = obs_by_sec[sec]
        # Direct _lc.fits -> _tp.fits substitution avoids slow Mast.Caom.Products timeouts!
        cand_uris = []
        if durl.endswith("_lc.fits"):
            cand_uris.append(durl[:-8] + "_tp.fits")
        if prov == "SPOC" and durl.endswith("_lc.fits"):
            cand_uris.append(durl.replace("_lc.fits", "_tp.fits"))
        print(f"  Sec {sec:3d} ({prov}): durl={durl} -> trying {cand_uris[0] if cand_uris else 'Products API'}", flush=True)
        fr = None
        used_uri = None
        for uri in cand_uris:
            dl_url = f"https://mast.stsci.edu/api/v0.1/Download/file?uri={uri}"
            for att in range(3):
                try:
                    fr = SESS.get(dl_url, timeout=150)
                    if fr.status_code == 200 and len(fr.content) > 50000:
                        used_uri = uri
                        break
                    else:
                        print(f"    HTTP {fr.status_code} len={len(fr.content)} on {uri}", flush=True)
                        fr = None
                except Exception as e:
                    print(f"    retry {att+1}: {str(e)[:70]}", flush=True)
                    time.sleep(2.0)
            if used_uri:
                break
        if not used_uri:
            # Fallback to Mast.Caom.Products with 90s timeout
            try:
                p_req = {"service": "Mast.Caom.Products", "format": "json", "params": {"obsid": str(obsid)}}
                pr = SESS.post("https://mast.stsci.edu/api/v0/invoke", data={"request": json.dumps(p_req)}, timeout=90)
                pr.raise_for_status()
                prods = pr.json().get("data", [])
                tp_urls = [x["dataURI"] for x in prods if (x.get("dataURI") or "").endswith("_tp.fits")]
                if tp_urls:
                    used_uri = tp_urls[0]
                    fr = SESS.get(f"https://mast.stsci.edu/api/v0.1/Download/file?uri={used_uri}", timeout=150)
            except Exception as e:
                print(f"    fallback Products failed: {e}", flush=True)
        if fr is None or fr.status_code != 200 or not used_uri:
            rec[f"sec{sec}"] = {"status": "download_failed", "obs_id": oid, "durl": durl}
            continue
        out_p.write_bytes(fr.content)
        sz_mb = len(fr.content) / 1e6
        mb_tot += sz_mb
        with fits.open(out_p) as hdul:
            shp = list(hdul[1].data["FLUX"].shape)
            has_wcs = "CRVAL1" in hdul[2].header
            cam, ccd = hdul[0].header.get("CAMERA"), hdul[0].header.get("CCD")
        rec[f"sec{sec}"] = {
            "status": "ok", "prov": prov, "uri": used_uri, "path": str(out_p.relative_to(REPO)), "size_mb": round(sz_mb, 2),
            "shape": shp, "has_wcs": has_wcs, "camera": cam, "ccd": ccd,
        }
        print(f"    Saved {out_p.name} ({sz_mb:.2f} MB), shape={shp}, CAM={cam} CCD={ccd}, WCS={has_wcs}", flush=True)
    rec["total_tpf_mb"] = round(mb_tot, 2)
    return rec


def main():
    t0 = time.time()
    r1 = fetch_dr4_epochs()
    r2 = fetch_spoc_tpfs()
    out = {"source_id": str(SID), "tic": TIC, "dr4_epochs": r1, "spoc_tpfs": r2, "elapsed_s": round(time.time() - t0, 1)}
    (OUT / "s6a_fetch_receipt.json").write_text(json.dumps(out, indent=2, allow_nan=False, default=str))
    print(f"\nSaved receipt to {OUT / 's6a_fetch_receipt.json'} ({out['elapsed_s']} s)")


if __name__ == "__main__":
    main()
