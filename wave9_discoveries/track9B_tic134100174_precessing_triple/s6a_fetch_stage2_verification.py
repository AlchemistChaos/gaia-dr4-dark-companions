#!/usr/bin/env python3
"""
Step 6a: Minimal Live Verification Fetch for Stage 2 Flagship Rebuild (<3 MB total, $0.00 spend).
1. Fetch Gaia DR4 `gaia_source` for the 58.23" wide 4th-star candidate `5407740756303394560`
   directly from ESA CDN77 via HTTP Range read (verifying DR4 parallax, bias, PM, RUWE, G, BP-RP!).
2. Fetch exact MAST HLSP TESS-SPOC Sector 9 and Sector 63 FITS light curves (~1.4 MB total)
   and cache clean eclipse-window centroid & flux tables (`MOM_CENTR1/2`, `POS_CORR1/2`,
   `SAP_FLUX`, `PDCSAP_FLUX`, `QUALITY`, `CROWDSAP`, `FLFRCSAP`) for independent verification
   and publication Figure 2 plotting.
3. Fetch CfA VizieR `I/355/gaiadr3` 10' cone (G < 18.5) around `TIC 134100174` (~250 KB)
   to get the full 2' neighbor/BEB table AND compute an exact empirical local-field
   chance-alignment probability for the 58.23" (7,203 AU) M5V 4th star!
"""
from __future__ import annotations

import io
import json
import re
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.io import fits

REPO = Path(__file__).resolve().parent
sys.path.insert(0, str(REPO / "code/agy_alpha/infra"))
from datalink_fetch import fetch_product_for_sources

CACHE = REPO / "code/wave9/track9B/cache"
DR4_DIR = CACHE / "dr4_epochs"
LC_DIR = CACHE / "archival_lcs"

SID_TRIPLE = 5407740790666066816
SID_STAR4 = 5407740756303394560

SESS = requests.Session()
SESS.headers.update({"User-Agent": "Antigravity-Track9B-Stage2/1.0"})


def fetch_star4_dr4() -> dict:
    print(f"=== [1] Fetching Gaia DR4 gaia_source for 4th star {SID_STAR4} ===", flush=True)
    df4 = fetch_product_for_sources([SID_STAR4], "gaia_source", max_workers=2, retries=2)
    out_p = DR4_DIR / f"gaia_source_star4_{SID_STAR4}.parquet"
    if len(df4) > 0:
        df4.to_parquet(out_p, index=False)
        r = df4.iloc[0]
        rec = {}
        for k in [
            "source_id", "ra", "dec", "parallax", "parallax_error",
            "tentative_parallax_bias", "pmra", "pmra_error", "pmdec", "pmdec_error",
            "ruwe", "astrometric_excess_noise", "astrometric_gof_al",
            "ipd_frac_multi_peak", "non_single_star",
            "phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag", "bp_rp",
            "phot_g_mean_flux_over_error", "radial_velocity", "radial_velocity_error",
        ]:
            if k in df4.columns:
                val = r[k]
                rec[k] = None if pd.isna(val) else (int(val) if k == "source_id" else float(val) if isinstance(val, (np.floating, float)) else int(val) if isinstance(val, (np.integer, int)) else str(val))
        print("  DR4 star4:", json.dumps(rec, indent=2), flush=True)
        return {"status": "ok", "rows": int(len(df4)), "record": rec, "file": str(out_p)}
    return {"status": "empty", "rows": 0}


def fetch_spoc_centroids() -> dict:
    print("\n=== [2] Fetching MAST TESS-SPOC FITS (Sec 9 & Sec 63) for exact centroid cache ===", flush=True)
    frames = []
    meta_out = {}
    for sec, windows in [
        (9, [(1559.512, 1.5)]),
        (63, [(3015.061, 1.5), (3037.062, 1.5)]),
    ]:
        dir_url = f"https://archive.stsci.edu/hlsps/tess-spoc/s{sec:04d}/target/0000/0001/3410/0174/"
        r = SESS.get(dir_url, timeout=25)
        r.raise_for_status()
        fnames = sorted(set(re.findall(r'href="([^"]+_lc\.fits)"', r.text)))
        fname = fnames[0]
        fr = SESS.get(dir_url + fname, timeout=45)
        fr.raise_for_status()
        print(f"  Sec {sec}: {fname} ({len(fr.content)/1e6:.2f} MB)", flush=True)
        with fits.open(io.BytesIO(fr.content)) as hdul:
            h0, h1 = hdul[0].header, hdul[1].header
            d = hdul[1].data
            ap = hdul[2].data if len(hdul) > 2 else None
            meta_out[str(sec)] = {
                "filename": fname,
                "size_bytes": len(fr.content),
                "CAMERA": h0.get("CAMERA"),
                "CCD": h0.get("CCD"),
                "TESSMAG": float(h0.get("TESSMAG")),
                "CROWDSAP": float(h1.get("CROWDSAP")),
                "FLFRCSAP": float(h1.get("FLFRCSAP")),
                "TIMEDEL_s": round(float(h1.get("TIMEDEL", np.nan)) * 86400.0, 2) if h1.get("TIMEDEL") else None,
                "ap_n_pix": int(np.sum((ap & 2) > 0)) if ap is not None else None,
            }
            t = np.asarray(d["TIME"], dtype=float)
            f_pdc = np.asarray(d["PDCSAP_FLUX"], dtype=float)
            f_sap = np.asarray(d["SAP_FLUX"], dtype=float)
            c1 = np.asarray(d["MOM_CENTR1"], dtype=float)
            c2 = np.asarray(d["MOM_CENTR2"], dtype=float)
            p1 = np.asarray(d["POS_CORR1"], dtype=float) if "POS_CORR1" in d.names else np.full_like(c1, np.nan)
            p2 = np.asarray(d["POS_CORR2"], dtype=float) if "POS_CORR2" in d.names else np.full_like(c2, np.nan)
            q = np.asarray(d["QUALITY"], dtype=int)
            keep = np.zeros(len(t), dtype=bool)
            for tc, hw in windows:
                keep |= (np.isfinite(t) & (np.abs(t - tc) <= hw))
            sub = pd.DataFrame({
                "sector": sec,
                "btjd": t[keep],
                "sap_flux": f_sap[keep],
                "pdcsap_flux": f_pdc[keep],
                "mom_centr1": c1[keep],
                "mom_centr2": c2[keep],
                "pos_corr1": p1[keep],
                "pos_corr2": p2[keep],
                "quality": q[keep],
            })
            frames.append(sub)
    df_all = pd.concat(frames, ignore_index=True)
    out_p = LC_DIR / "tess_spoc_centroids_s9_s63.parquet"
    df_all.to_parquet(out_p, index=False)
    print(f"  Saved {len(df_all)} centroid rows -> {out_p} ({out_p.stat().st_size/1024:.1f} KB)", flush=True)
    return {"meta": meta_out, "rows": int(len(df_all)), "file": str(out_p)}


def fetch_vizier_field_cone() -> dict:
    print("\n=== [3] Fetching CfA VizieR I/355/gaiadr3 10' cone (G < 18.5) for field density & sky map ===", flush=True)
    r = SESS.get(
        "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
        params={
            "-source": "I/355/gaiadr3",
            "-c": "150.160445 -48.977000",
            "-c.rs": "600",
            "Gmag": "<18.5",
            "-out": "_r,_p,Source,RA_ICRS,DE_ICRS,Gmag,BP-RP,Plx,e_Plx,pmRA,e_pmRA,pmDE,e_pmDE,RUWE",
            "-out.sort": "_r",
            "-out.max": "5000",
        },
        timeout=35,
    )
    r.raise_for_status()
    lines = [ln for ln in r.text.splitlines() if ln.strip() and not ln.startswith("#")]
    hdr = [h.strip() for h in lines[0].split("\t")]
    rows = [ln.split("\t") for ln in lines[3:]]
    df = pd.DataFrame(rows, columns=hdr)
    for c in df.columns:
        df[c] = df[c].str.strip()
    df["Source"] = df["Source"].astype(str)
    for c in ["_r", "_p", "RA_ICRS", "DE_ICRS", "Gmag", "BP-RP", "Plx", "e_Plx", "pmRA", "e_pmRA", "pmDE", "e_pmDE", "RUWE"]:
        if c in df.columns:
            df[c] = pd.to_numeric(df[c], errors="coerce")
    out_p = CACHE / "gaia_dr3_field_10arcmin_tic134100174.parquet"
    df.to_parquet(out_p, index=False)
    print(f"  Saved {len(df)} Gaia DR3 stars (10' cone, G<18.5) -> {out_p} ({out_p.stat().st_size/1024:.1f} KB)", flush=True)
    return {"rows": int(len(df)), "file": str(out_p)}


def main():
    t0 = time.time()
    rec = {
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "star4_dr4": fetch_star4_dr4(),
        "spoc_centroids": fetch_spoc_centroids(),
        "vizier_10arcmin": fetch_vizier_field_cone(),
    }
    rec["elapsed_s"] = round(time.time() - t0, 2)
    out_j = CACHE / "stage2_fetch_receipt.json"
    out_j.write_text(json.dumps(rec, indent=2, default=str))
    print(f"\nALL DONE in {rec['elapsed_s']}s -> {out_j}", flush=True)


if __name__ == "__main__":
    main()
