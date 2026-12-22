#!/usr/bin/env python3
"""
Part 1.1 Network Fetch (Minimal Downloads, $0.00 Paid API):
1. Fetch MAST TESS Target Pixel Files (TPFs) with full WCS headers for TIC 134100174
   (Gaia DR4 5407740790666066816) in Sector 9 and Sector 63:
   - First checks official SPOC 2-min / 20-sec TPFs via MAST API, then HLSP tess-spoc _tp.fits,
     then falls back to MAST TESScut FFI cutouts (13x13 px) if needed.
   - Note: Sector 9 was 30-min FFI (HLSP tess-spoc _tp.fits or TESScut); Sector 63 was 200-s FFI
     (HLSP tess-spoc _tp.fits or 2-min SPOC TPF).
2. Fetch archival pre-2019 photometry (2001-2018) for TIC 134100174 (RA 150.160445, Dec -48.977000):
   - ASAS-3 (VizieR II/264/asas3 catalog + astrouw.edu.pl public data if reachable)
   - ASAS-SN Sky Patrol v1/v2 / VizieR II/366/catv2021 + public photometry API if reachable
   - Hipparcos/Tycho epoch photometry (VizieR I/239) & INTEGRAL-OMC / SuperWASP / KELT check via VizieR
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
OUT = REPO / "code/wave10/tic134100174_referee_prep"
CACHE = OUT / "cache"
CACHE.mkdir(parents=True, exist_ok=True)

TIC = 134100174
SID = "5407740790666066816"
RA = 150.16044525
DEC = -48.97700037

SESS = requests.Session()
SESS.headers.update({"User-Agent": "Antigravity-Wave10A-RefereePrep/1.0"})


def fetch_spoc_tpfs() -> dict:
    print("=== [1] Fetching MAST TESS TPFs for TIC 134100174 (Sec 9 & Sec 63) ===", flush=True)
    receipt = {}

    for sec in [9, 63]:
        sec_info = {"sector": sec, "method": None, "files": []}
        # A. Check MAST HLSP tess-spoc directory first!
        dir_url = f"https://archive.stsci.edu/hlsps/tess-spoc/s{sec:04d}/target/0000/0001/3410/0174/"
        try:
            r = SESS.get(dir_url, timeout=25)
            if r.status_code == 200:
                tp_names = sorted(set(re.findall(r'href="([^"]+_tp\.fits)"', r.text)))
                lc_names = sorted(set(re.findall(r'href="([^"]+_lc\.fits)"', r.text)))
                sec_info["hlsp_dir_listing"] = {"tp": tp_names, "lc": lc_names}
                if tp_names:
                    fname = tp_names[0]
                    dl_url = dir_url + fname
                    out_p = CACHE / f"tic134100174_s{sec:04d}_spoc_tp.fits"
                    print(f"  Sec {sec}: downloading HLSP TESS-SPOC TPF {fname} ...", flush=True)
                    fr = SESS.get(dl_url, timeout=90)
                    fr.raise_for_status()
                    out_p.write_bytes(fr.content)
                    sz_mb = len(fr.content) / 1e6
                    with fits.open(out_p) as hdul:
                        n_ext = len(hdul)
                        ext_names = [h.name for h in hdul]
                        n_cad = len(hdul[1].data)
                        img_shape = list(hdul[1].data["FLUX"].shape)
                        has_wcs = ("CRVAL1" in hdul[2].header) or ("1CRVL5" in hdul[1].header)
                    sec_info["method"] = "hlsp_tess_spoc_tp"
                    sec_info["files"].append({
                        "path": str(out_p), "url": dl_url, "size_mb": round(sz_mb, 3),
                        "n_ext": n_ext, "ext_names": ext_names, "n_cad": n_cad,
                        "flux_shape": img_shape, "has_wcs": has_wcs,
                    })
                    print(f"    Saved {out_p.name} ({sz_mb:.2f} MB), shape={img_shape}, has_wcs={has_wcs}", flush=True)
        except Exception as e:
            sec_info["hlsp_error"] = str(e)

        # B. Also check if official SPOC TPF exists via MAST Observations API if HLSP missed
        if not sec_info["files"]:
            try:
                print(f"  Sec {sec}: querying MAST TESScut FFI cutout (13x13 px) ...", flush=True)
                url = "https://mast.stsci.edu/tesscut/api/v0.1/astrocut"
                params = {"ra": RA, "dec": DEC, "y": 13, "x": 13, "sector": sec}
                fr = SESS.get(url, params=params, timeout=120)
                fr.raise_for_status()
                import zipfile
                with zipfile.ZipFile(io.BytesIO(fr.content)) as zf:
                    for zname in zf.namelist():
                        if zname.endswith(".fits"):
                            raw = zf.read(zname)
                            out_p = CACHE / f"tic134100174_s{sec:04d}_tesscut_tp.fits"
                            out_p.write_bytes(raw)
                            sz_mb = len(raw) / 1e6
                            with fits.open(out_p) as hdul:
                                img_shape = list(hdul[1].data["FLUX"].shape)
                                has_wcs = "CRVAL1" in hdul[2].header
                            sec_info["method"] = "mast_tesscut_ffi"
                            sec_info["files"].append({
                                "path": str(out_p), "zname": zname, "size_mb": round(sz_mb, 3),
                                "flux_shape": img_shape, "has_wcs": has_wcs,
                            })
                            print(f"    Saved {out_p.name} ({sz_mb:.2f} MB), shape={img_shape}, has_wcs={has_wcs}", flush=True)
            except Exception as e:
                sec_info["tesscut_error"] = str(e)
                print(f"    Sec {sec} TESScut error: {e}", flush=True)

        receipt[f"sec{sec}"] = sec_info
    return receipt


def vizier_tsv(params: dict, timeout: int = 30) -> pd.DataFrame:
    r = SESS.get("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv", params=params, timeout=timeout)
    r.raise_for_status()
    lines = [ln for ln in r.text.splitlines() if ln.strip() and not ln.startswith("#")]
    if len(lines) < 4:
        return pd.DataFrame()
    hdr = [h.strip() for h in lines[0].split("\t")]
    rows = [ln.split("\t") for ln in lines[3:]]
    df = pd.DataFrame(rows, columns=hdr)
    for c in df.columns:
        df[c] = df[c].str.strip()
    return df


def fetch_asas_and_archival() -> dict:
    print("\n=== [2] Fetching Pre-2019 Archival Photometry (ASAS-3 / ASAS-SN / VizieR) ===", flush=True)
    receipt = {}

    # 2A. Check ASAS-3 ACVS catalog in VizieR (II/264/asas3) & ASAS-3 direct server (astrouw.edu.pl)
    try:
        df_acvs = vizier_tsv({
            "-source": "II/264/asas3",
            "-c": f"{RA} {DEC}",
            "-c.rs": "60",
            "-out.max": "20",
        })
        receipt["vizier_acvs_II_264"] = df_acvs.to_dict(orient="records")
        print(f"  VizieR II/264/asas3 (ACVS variable catalog) matches within 60\": {len(df_acvs)}", flush=True)
    except Exception as e:
        receipt["vizier_acvs_error"] = str(e)

    # ASAS-3 ALL-STAR photometry public web endpoint (astrouw.edu.pl/cgi-asas/asas_cgi_get_data)
    # ASAS ID format is HHMMSS-DDMM.m (RA 150.160445 = 10h 00m 38.51s, Dec -48d 58m 37.2s -> 100039-4858.6)
    try:
        # Query ASAS-3 cone search CGI!
        url_asas = "https://www.astrouw.edu.pl/cgi-asas/asas_cat_input"
        params = {
            "source": "asas3",
            "ra": "10:00:38.5",
            "dec": "-48:58:37",
            "equinox": "2000",
            "radius": "1.0",
            "submit": "Submit",
        }
        r = SESS.get(url_asas, params=params, timeout=30)
        print(f"  ASAS-3 catalog query HTTP {r.status_code}, len={len(r.text)}", flush=True)
        # Extract ASAS IDs like 100039-4858.6
        asas_ids = sorted(set(re.findall(r"\b\d{6}[+-]\d{4}\.\d\b", r.text)))
        receipt["asas3_ids_found"] = asas_ids
        print(f"  ASAS-3 IDs found near target: {asas_ids}", flush=True)

        # Try direct data fetch for matching ASAS-3 IDs (or exact computed ID 100039-4858.6 / 100038-4858.6)
        try_ids = asas_ids if asas_ids else ["100039-4858.6", "100038-4858.6"]
        for aid in try_ids[:3]:
            data_url = f"https://www.astrouw.edu.pl/cgi-asas/asas_cgi_get_data?{aid},asas3"
            dr = SESS.get(data_url, timeout=30)
            lines = [ln for ln in dr.text.splitlines() if ln.strip() and not ln.startswith("#")]
            print(f"    ASAS-3 {aid}: HTTP {dr.status_code}, data lines={len(lines)}", flush=True)
            if len(lines) > 20:
                rows = []
                for ln in lines:
                    parts = ln.split()
                    if len(parts) >= 12:
                        try:
                            hjd = float(parts[0]) + 2450000.0
                            # MAG_0..MAG_4, MER_0..MER_4, GRADE, FRAME
                            mags = [float(parts[i]) for i in range(1, 6)]
                            errs = [float(parts[i]) for i in range(6, 11)]
                            grade = parts[11]
                            rows.append({
                                "hjd": hjd, "mag0": mags[0], "mag1": mags[1], "mag2": mags[2],
                                "mag3": mags[3], "mag4": mags[4],
                                "err0": errs[0], "err1": errs[1], "err2": errs[2], "err3": errs[3], "err4": errs[4],
                                "grade": grade,
                            })
                        except ValueError:
                            continue
                if len(rows) > 20:
                    df_a3 = pd.DataFrame(rows)
                    out_p = CACHE / f"asas3_{aid}.parquet"
                    df_a3.to_parquet(out_p, index=False)
                    receipt["asas3_downloaded"] = {
                        "asas_id": aid, "path": str(out_p), "n_obs": int(len(df_a3)),
                        "n_grade_AB": int(df_a3["grade"].isin(["A", "B"]).sum()),
                        "hjd_min": float(df_a3["hjd"].min()), "hjd_max": float(df_a3["hjd"].max()),
                        "med_mag2": float(df_a3.loc[df_a3["grade"].isin(["A", "B"]), "mag2"].median()),
                    }
                    print(f"    SAVED ASAS-3 {aid}: {len(df_a3)} obs ({receipt['asas3_downloaded']['n_grade_AB']} Grade A/B), V~{receipt['asas3_downloaded']['med_mag2']:.3f}", flush=True)
                    break
    except Exception as e:
        receipt["asas3_error"] = str(e)
        print(f"  ASAS-3 fetch error: {e}", flush=True)

    # 2B. Check ASAS-SN Sky Patrol v2 public CSV endpoint (if accessible without auth) & VizieR II/366
    try:
        df_asassn_cat = vizier_tsv({
            "-source": "II/366/catv2021",
            "-c": f"{RA} {DEC}",
            "-c.rs": "60",
            "-out.max": "20",
        })
        receipt["vizier_asassn_var_II_366"] = df_asassn_cat.to_dict(orient="records")
        print(f"  VizieR II/366 (ASAS-SN Variable Catalog) matches within 60\": {len(df_asassn_cat)}", flush=True)
    except Exception as e:
        receipt["vizier_asassn_var_error"] = str(e)

    # Try ASAS-SN Sky Patrol v2 API (public photometry lookup by coordinates via pyasassn-like REST endpoint)
    try:
        # ASAS-SN Sky Patrol v2 uses https://asas-sn.osu.edu/photometry or skypatrol-api
        r_sp = SESS.get(
            "https://asas-sn.osu.edu/variables/lookup",
            params={"ra": RA, "dec": DEC, "radius": 0.5},
            timeout=20,
        )
        receipt["asassn_v1_lookup_status"] = r_sp.status_code
        print(f"  ASAS-SN v1 variables lookup HTTP {r_sp.status_code}", flush=True)
    except Exception as e:
        receipt["asassn_v1_error"] = str(e)

    # Also check ASAS-SN Sky Patrol v2 (skypatrol.asas-sn.org / catalog query)
    try:
        r_sp2 = SESS.post(
            "http://asassn-lb01.ifa.hawaii.edu:9006/get_light_curve",
            json={"ra": RA, "dec": DEC},
            timeout=15,
        )
        receipt["asassn_sp2_status"] = r_sp2.status_code
    except Exception as e:
        receipt["asassn_sp2_note"] = str(e)[:120]

    # 2C. Check VizieR Tycho-2 / Hipparcos epoch photometry & INTEGRAL-OMC (J/A+A/548/A79) & TESS EB Prsa+22 (J/ApJS/258/16)
    for tag, cat in [
        ("tycho_epoch_I_239", "I/239/tyc_main"),
        ("omc_integral", "J/A+A/548/A79/omc"),
        ("prsa22_tesseb", "J/ApJS/258/16/tess-ebs"),
        ("borkovits_triples", "J/MNRAS/455/4136"),
        ("vsx_B_vsx", "B/vsx/vsx"),
    ]:
        try:
            df_c = vizier_tsv({"-source": cat, "-c": f"{RA} {DEC}", "-c.rs": "30", "-out.max": "10"})
            receipt[tag] = df_c.to_dict(orient="records")
            print(f"  VizieR {cat} within 30\": {len(df_c)}", flush=True)
        except Exception as e:
            receipt[f"{tag}_err"] = str(e)[:120]

    # Also check Gaia DR4 EpochPhotometry already cached locally!
    ep_path = REPO / "code/wave9/track9B/cache/dr4_epochs/epoch_photometry.parquet"
    if ep_path.exists():
        ep = pd.read_parquet(ep_path)
        ep = ep[ep["source_id"] == int(SID)].copy()
        receipt["gaia_dr4_epoch_phot_cached"] = {
            "n_epochs": int(len(ep)),
            "g_mag_med": round(float(ep["g_transit_mag"].median()), 4) if "g_transit_mag" in ep.columns else None,
            "g_mag_max": round(float(ep["g_transit_mag"].max()), 4) if "g_transit_mag" in ep.columns else None,
        }
        print(f"  Cached Gaia DR4 EpochPhotometry: {receipt['gaia_dr4_epoch_phot_cached']}", flush=True)

    return receipt


def main():
    r1 = fetch_spoc_tpfs()
    r2 = fetch_asas_and_archival()
    out = {"tpfs": r1, "archival_photometry": r2}
    (CACHE / "p1_fetch_receipt.json").write_text(json.dumps(out, indent=2, default=str))
    print("\nSaved receipt to", CACHE / "p1_fetch_receipt.json")


if __name__ == "__main__":
    main()
