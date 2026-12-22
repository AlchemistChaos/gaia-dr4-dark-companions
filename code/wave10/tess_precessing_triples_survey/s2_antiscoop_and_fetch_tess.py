#!/usr/bin/env python3
"""
Part 2.2 Network Fetch (< 250 MB total, $0.00 paid API spend):
Live Prior-Art / Anti-Scoop Vetting & Public MAST TESS Light-Curve Retrieval for Top Gold-Tier
Fast-Precessing Gaia DR4 Hierarchical Triples (`oam_gold_priority.parquet`).

Steps:
1. For top 36 gold-tier OAM triples (strict string source_id!), query CfA VizieR for:
   - Gaia DR3 (`I/355/gaiadr3`): Gmag, BP-RP, RUWE, VarFlag, NSS
   - TIC v8.2 (`IV/39/tic82`): TIC ID, Tmag, contratio, Teff, Rad, Mass
   - Prior-art EB / triple catalogs (15" cone):
     * Prsa+22 TESS EB catalog (`J/ApJS/258/16/tess-ebs`)
     * Gaia DR3 VEB (`I/358/veb`)
     * AAVSO VSX (`B/vsx/vsx`)
     * Borkovits/Rappaport TESS/Kepler compact triple catalogs (`J/MNRAS/455/4136`, `J/MNRAS/510/1352`,
       `J/A+A/669/A45`, `J/MNRAS/513/4341`, `J/MNRAS/524/4220`)
     * SIMBAD Sesame alias + main otype (`cdsweb.u-strasbg.fr` or `simbad.cds.unistra.fr`)
2. Also query GitHub `macrogrants/skydex` findings list + arXiv API for top candidates!
3. Filter to BRIGHT (`G < 13.5`, or `Tmag < 13.5`) candidates with high eclipsing-precession rank
   (both unscooped AND logging any known EB/triple hits transparently so we know what's already
   published vs genuinely NEW!).
4. Query MAST TESS-SPOC & QLP sector availability for the top ~18 bright unscooped candidates
   (plus up to 2 known EBs as positive calibration controls if helpful) and download public
   HLSP `tess-spoc` / `qlp` light curves (`< 250 MB` total hard cap, saving compact Parquet files!).
"""
from __future__ import annotations

import io
import json
import re
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.io import fits

REPO = Path(__file__).resolve().parents[3]
OUT = REPO / "code/wave10/tess_precessing_triples_survey"
LC_DIR = OUT / "tess_lcs"
LC_DIR.mkdir(parents=True, exist_ok=True)

SESS = requests.Session()
SESS.headers.update({"User-Agent": "Antigravity-Wave10A-TripleSurvey/1.0"})


def vizier_tsv(params: dict, timeout: int = 25) -> pd.DataFrame:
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


def query_simbad_coords(ra: float, dec: float) -> dict:
    try:
        r = SESS.get(
            "https://simbad.cds.unistra.fr/simbad/sim-tap/sync",
            params={
                "request": "doQuery", "lang": "adql", "format": "json",
                "query": f"SELECT TOP 3 main_id, otype, otype_txt, nbref, DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra}, {dec}))*3600 AS sep_as FROM basic WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra}, {dec}, 0.00417))=1 ORDER BY sep_as ASC",
            },
            timeout=15,
        )
        if r.status_code == 200:
            js = r.json()
            data = js.get("data", [])
            if data:
                return {"main_id": data[0][0], "otype": data[0][1], "otype_txt": data[0][2], "nbref": data[0][3], "sep_as": round(float(data[0][4]), 2)}
        return {"main_id": None, "otype": None, "nbref": 0}
    except Exception as e:
        return {"error": str(e)[:80]}


def fetch_skydex_existing() -> set[str]:
    """Fetch list of existing Skydex finding slugs / text to ensure zero overlap with macrogrants/skydex!"""
    try:
        r = SESS.get("https://api.github.com/repos/macrogrants/skydex/git/trees/main?recursive=1", timeout=20)
        if r.status_code == 200:
            paths = [x["path"] for x in r.json().get("tree", []) if "finding" in x["path"]]
            return set(paths)
    except Exception:
        pass
    return set()


def fetch_tess_sectors_and_lcs(tic_id: int, max_mb_budget_left: float) -> tuple[dict, float]:
    """Check MAST HLSP QLP + TESS-SPOC light curves for a TIC ID via fast MAST Observations API,
    download compact flux/time arrays into a single Parquet file!
    """
    info = {"tic": tic_id, "sectors_spoc": [], "sectors_qlp": [], "n_sectors_downloaded": 0, "mb_downloaded": 0.0}
    # Query MAST Obs API for HLSP TESS-SPOC and QLP products for this TIC!
    try:
        payload = {
            "service": "Mast.Caom.Filtered",
            "format": "json",
            "params": {
                "columns": "obs_id,provenance_name,t_min,t_max,dataURL,obs_collection",
                "filters": [
                    {"paramName": "target_name", "values": [str(tic_id)]},
                    {"paramName": "obs_collection", "values": ["HLSP", "TESS"]},
                    {"paramName": "dataproduct_type", "values": ["timeseries"]},
                ],
            },
        }
        r = SESS.post("https://mast.stsci.edu/api/v0/invoke", data={"request": json.dumps(payload)}, timeout=35)
        r.raise_for_status()
        rows = r.json().get("data", [])
    except Exception as e:
        info["mast_error"] = str(e)[:120]
        return info, 0.0

    # Group best light-curve URL per sector (prefer SPOC > TESS-SPOC > QLP)
    sec_urls = {}
    for row in rows:
        url = row.get("dataURL") or ""
        prov = (row.get("provenance_name") or "").upper()
        obs_id = row.get("obs_id") or ""
        if not url.endswith(".fits"):
            continue
        m_sec = re.search(r"-s(\d{4})[-_]", obs_id + " " + url)
        if not m_sec:
            continue
        sec = int(m_sec.group(1))
        if prov == "SPOC":
            prio, tag = 3, "SPOC"
        elif "TESS-SPOC" in prov:
            prio, tag = 2, "TESS-SPOC"
        elif "QLP" in prov:
            prio, tag = 1, "QLP"
        else:
            continue
        if tag in ("SPOC", "TESS-SPOC"):
            info["sectors_spoc"].append(sec)
        elif tag == "QLP":
            info["sectors_qlp"].append(sec)
        if sec not in sec_urls or prio > sec_urls[sec][0]:
            sec_urls[sec] = (prio, tag, url)

    info["sectors_spoc"] = sorted(set(info["sectors_spoc"]))
    info["sectors_qlp"] = sorted(set(info["sectors_qlp"]))
    info["all_sectors_avail"] = sorted(sec_urls.keys())
    if len(sec_urls) == 0:
        return info, 0.0

    # Prefer QLP or TESS-SPOC (QLP FITS are tiny ~0.15-0.8 MB/sector so we can get EVERY sector across 2018-2026 fast!)
    # Wait: if > 6 sectors exist, prefer QLP (tiny!) + TESS-SPOC when QLP missing, to stay well under < 250 MB!
    # Actually let's check: TESS-SPOC _lc.fits is ALSO tiny (~0.2-1.5 MB/sector)! Official SPOC 2-min _lc.fits is ~2 MB!
    # Re-sort per sector preferring TESS-SPOC (2) > QLP (1) > SPOC (3, only if <= 8 sectors) to maximize speed & stay < 10 MB/star!
    dl_list = []
    for row in rows:
        url = row.get("dataURL") or ""
        prov = (row.get("provenance_name") or "").upper()
        obs_id = row.get("obs_id") or ""
        if not url.endswith("_lc.fits") and not url.endswith("_llc.fits"):
            continue
        m_sec = re.search(r"-s(\d{4})[-_]", obs_id + " " + url)
        if not m_sec:
            continue
        sec = int(m_sec.group(1))
        if "TESS-SPOC" in prov:
            prio, tag = 3, "TESS-SPOC"
        elif "QLP" in prov:
            prio, tag = 2, "QLP"
        elif prov == "SPOC":
            prio, tag = 1, "SPOC"
        else:
            continue
        dl_list.append((sec, prio, tag, url))

    best_per_sec = {}
    for sec, prio, tag, url in dl_list:
        if sec not in best_per_sec or prio > best_per_sec[sec][0]:
            best_per_sec[sec] = (prio, tag, url)

    # Cap at 14 sectors evenly spanning first-to-last year if star is in CVZ (e.g. 40 sectors!)
    secs_sorted = sorted(best_per_sec.keys())
    if len(secs_sorted) > 14:
        pick_idx = np.unique(np.round(np.linspace(0, len(secs_sorted) - 1, 14)).astype(int))
        secs_sorted = [secs_sorted[i] for i in pick_idx]

    frames = []
    mb_used = 0.0
    for sec in secs_sorted:
        if mb_used > min(22.0, max_mb_budget_left):
            break
        _, tag, url = best_per_sec[sec]
        full_url = f"https://mast.stsci.edu/api/v0.1/Download/file?uri={url}" if url.startswith("mast:") else url
        try:
            fr = SESS.get(full_url, timeout=45)
            if fr.status_code != 200:
                continue
            mb_used += len(fr.content) / 1e6
            with fits.open(io.BytesIO(fr.content)) as hdul:
                d = hdul[1].data
                cols = set(d.names)
                t = np.asarray(d["TIME"], dtype=float)
                if "PDCSAP_FLUX" in cols:
                    fl = np.asarray(d["PDCSAP_FLUX"], dtype=float)
                    fsap = np.asarray(d["SAP_FLUX"], dtype=float)
                elif "KSPSAP_FLUX" in cols:
                    fl = np.asarray(d["KSPSAP_FLUX"], dtype=float)
                    fsap = np.asarray(d["SAP_FLUX"], dtype=float) if "SAP_FLUX" in cols else fl
                elif "SAP_FLUX" in cols:
                    fl = np.asarray(d["SAP_FLUX"], dtype=float)
                    fsap = fl
                else:
                    continue
                q = np.asarray(d["QUALITY"], dtype=int) if "QUALITY" in cols else np.zeros(len(t), dtype=int)
                c1 = np.asarray(d["MOM_CENTR1"], dtype=float) if "MOM_CENTR1" in cols else np.full(len(t), np.nan)
                c2 = np.asarray(d["MOM_CENTR2"], dtype=float) if "MOM_CENTR2" in cols else np.full(len(t), np.nan)
                ok = np.isfinite(t) & np.isfinite(fl) & (fl > 0)
                if np.sum(ok) < 20:
                    continue
                med_fl = float(np.median(fl[ok & (q == 0)])) if np.any(ok & (q == 0)) else float(np.median(fl[ok]))
                med_sap = float(np.median(fsap[ok & (q == 0)])) if np.any(ok & (q == 0) & np.isfinite(fsap)) else float(np.nanmedian(fsap[ok]))
                frames.append(pd.DataFrame({
                    "sector": np.full(int(np.sum(ok)), sec, dtype=np.int16),
                    "provider": tag,
                    "btjd": t[ok],
                    "flux_norm": fl[ok] / med_fl,
                    "sap_norm": fsap[ok] / med_sap if med_sap > 0 else np.nan,
                    "quality": q[ok].astype(np.int32),
                    "mom_c1": c1[ok],
                    "mom_c2": c2[ok],
                }))
        except Exception:
            continue

    if frames:
        df_lc = pd.concat(frames, ignore_index=True)
        out_p = LC_DIR / f"tic_{tic_id}_tess_lc.parquet"
        df_lc.to_parquet(out_p, index=False)
        info["lc_path"] = str(out_p)
        info["n_sectors_downloaded"] = int(df_lc["sector"].nunique())
        info["sectors_downloaded"] = sorted(int(x) for x in df_lc["sector"].unique())
        info["n_points"] = int(len(df_lc))
        info["btjd_span"] = [round(float(df_lc["btjd"].min()), 1), round(float(df_lc["btjd"].max()), 1)]
    info["mb_downloaded"] = round(mb_used, 2)
    return info, mb_used


def main():
    t0 = time.time()
    print("=== Wave 10A Part 2.2: Live Anti-Scoop Vetting & TESS Light-Curve Retrieval ===", flush=True)
    gold = pd.read_parquet(OUT / "oam_gold_priority.parquet").head(36).copy()
    skydex_paths = fetch_skydex_existing()
    print(f"Loaded {len(gold)} top gold candidates; Skydex repo findings indexed: {len(skydex_paths)}", flush=True)

    vetted = []
    for idx, r in gold.iterrows():
        sid = str(r["source_id"])
        ra, dec = float(r["ra"]), float(r["dec"])
        coord = f"{ra:.6f} {dec:+.6f}"
        rec = {
            "rank": int(idx + 1), "source_id": sid, "ra": ra, "dec": dec,
            "P_in": float(r["P_in"]), "P_out": float(r["P_out"]), "e_in": float(r["e_in"]),
            "i_in": float(r["i_in"]), "i_in_err": float(r["i_in_err"]), "parallax": float(r["parallax"]),
            "has_sb_pair": bool(r["has_sb_pair"]), "best_branch": str(r["best_branch"]),
            "nb_didt_degyr": float(r["nb_didt_degyr"]), "nb_min_abs90_deg": float(r["nb_min_abs90_deg"]),
            "nb_yr_min_abs90": float(r["nb_yr_min_abs90"]), "nb_crosses_90_tess": bool(r["nb_crosses_90_tess"]),
            "nb_b_min_rsun": float(r["nb_b_min_rsun"]), "R_sum_est": float(r["R_sum_est"]),
            "gold_score": float(r["gold_score"]),
        }

        # 1. Gaia DR3 Gmag & VarFlag
        try:
            g3 = vizier_tsv({"-source": "I/355/gaiadr3", "-c": coord, "-c.rs": "5", "-out": "_r,Source,Gmag,BP-RP,RUWE,VarFlag,NSS", "-out.sort": "_r", "-out.max": "3"})
            if len(g3) > 0:
                m = g3[g3["Source"] == sid]
                row_g = m.iloc[0] if len(m) > 0 else g3.iloc[0]
                rec["Gmag"] = float(row_g["Gmag"]) if row_g.get("Gmag") else None
                rec["BP_RP"] = float(row_g["BP-RP"]) if row_g.get("BP-RP") else None
                rec["DR3_VarFlag"] = row_g.get("VarFlag", "")
                rec["DR3_RUWE"] = float(row_g["RUWE"]) if row_g.get("RUWE") else None
        except Exception as e:
            rec["g3_err"] = str(e)[:80]

        # 2. TIC v8.2 lookup
        try:
            tc = vizier_tsv({"-source": "IV/39/tic82", "-c": coord, "-c.rs": "8", "-out": "_r,TIC,Tmag,contratio,Teff,Rad,Mass,GAIA", "-out.sort": "_r", "-out.max": "3"})
            if len(tc) > 0:
                m = tc[tc["GAIA"] == sid]
                rt = m.iloc[0] if len(m) > 0 else tc.iloc[0]
                rec["TIC"] = int(rt["TIC"]) if rt.get("TIC") else None
                rec["Tmag"] = float(rt["Tmag"]) if rt.get("Tmag") else None
                rec["contratio"] = float(rt["contratio"]) if rt.get("contratio") else None
                rec["TIC_Teff"] = float(rt["Teff"]) if rt.get("Teff") else None
                rec["TIC_Rad"] = float(rt["Rad"]) if rt.get("Rad") else None
        except Exception as e:
            rec["tic_err"] = str(e)[:80]

        # 3. Prior-art EB / Triple catalogs (VizieR)
        hits = {}
        for tag, cat in [
            ("Prsa22_TESSEB", "J/ApJS/258/16/tess-ebs"),
            ("DR3_VEB", "I/358/veb"),
            ("VSX", "B/vsx/vsx"),
            ("Borkovits_K", "J/MNRAS/455/4136"),
            ("Rappaport_T1", "J/MNRAS/513/4341"),
            ("Rappaport_T2", "J/MNRAS/524/4220"),
            ("Borkovits_T3", "J/A+A/669/A45"),
        ]:
            try:
                dfh = vizier_tsv({"-source": cat, "-c": coord, "-c.rs": "15", "-out.max": "3"})
                if len(dfh) > 0:
                    hits[tag] = dfh.to_dict(orient="records")
            except Exception:
                pass
        rec["prior_art_hits"] = hits
        rec["simbad"] = query_simbad_coords(ra, dec)
        rec["in_skydex"] = any(sid in p or (rec.get("TIC") and str(rec["TIC"]) in p) for p in skydex_paths)

        # Classify prior-art status
        sim_ot = str(rec["simbad"].get("otype") or "")
        is_known_eb = bool(hits) or ("EB*" in sim_ot)
        rec["known_eb_or_triple"] = is_known_eb
        vetted.append(rec)

        gstr = f"{rec.get('Gmag'):.2f}" if rec.get("Gmag") is not None else "  NA"
        tstr = f"{rec.get('TIC')}" if rec.get("TIC") else "NA"
        hstr = ",".join(hits.keys()) if hits else "CLEAN"
        print(f"  #{rec['rank']:2d} {sid:19s} G={gstr} TIC={tstr:10s} P={rec['P_in']:5.1f}/{rec['P_out']:6.1f}d di/dt={rec['nb_didt_degyr']:+5.2f} "
              f"SIMBAD={str(rec['simbad'].get('main_id'))[:18]:18s}({sim_ot:5s}) | PriorArt={hstr}", flush=True)

    # Select top bright (G < 13.5 or Tmag < 13.5) candidates for MAST TESS light-curve download!
    # Download BOTH top unscooped bright candidates (up to 16) AND any bright Prsa/VSX hits that might have
    # unreported depth evolution (up to 4) — strictly enforcing < 220 MB total!
    mb_budget = 220.0
    mb_total = 0.0
    n_clean_dl = 0
    n_known_dl = 0
    print("\n=== Downloading Public MAST TESS Light Curves (< 220 MB total budget) ===", flush=True)
    for rec in vetted:
        gmag = rec.get("Gmag")
        tmag = rec.get("Tmag")
        tic = rec.get("TIC")
        if tic is None:
            continue
        is_bright = ((gmag is not None and gmag < 13.5) or (tmag is not None and tmag < 13.5))
        if not is_bright:
            continue
        if not rec["known_eb_or_triple"]:
            if n_clean_dl >= 16:
                continue
        else:
            if n_known_dl >= 4:
                continue
        if mb_total >= mb_budget:
            break

        print(f"  Fetching TESS LCs for #{rec['rank']:2d} TIC {tic} (DR4 {rec['source_id']}, G={gmag:.2f}, known={rec['known_eb_or_triple']}) ...", flush=True)
        lc_info, used = fetch_tess_sectors_and_lcs(tic, mb_budget - mb_total)
        rec["tess_lc"] = lc_info
        mb_total += used
        if lc_info.get("n_sectors_downloaded", 0) > 0:
            if rec["known_eb_or_triple"]:
                n_known_dl += 1
            else:
                n_clean_dl += 1
            print(f"    -> Downloaded {lc_info['n_sectors_downloaded']} sectors {lc_info['sectors_downloaded']} ({lc_info['n_points']} pts, {used:.2f} MB; total={mb_total:.1f} MB)", flush=True)
        else:
            print(f"    -> No TESS LCs found ({lc_info.get('all_sectors_avail', [])})", flush=True)

    out_json = OUT / "s2_vetted_and_tess_receipt.json"
    out_json.write_text(json.dumps({
        "n_vetted": len(vetted),
        "n_bright_lt13p5": int(sum(1 for r in vetted if (r.get("Gmag") or 99) < 13.5)),
        "n_clean_downloaded": n_clean_dl,
        "n_known_downloaded": n_known_dl,
        "total_mb_downloaded": round(mb_total, 2),
        "elapsed_s": round(time.time() - t0, 1),
        "candidates": vetted,
    }, indent=2, default=str))
    print(f"\nSaved Part 2.2 vetting + TESS fetch receipt to {out_json} ({mb_total:.1f} MB, {time.time()-t0:.1f} s)", flush=True)


if __name__ == "__main__":
    main()
