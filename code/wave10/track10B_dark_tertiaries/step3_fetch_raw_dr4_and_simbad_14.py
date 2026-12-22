#!/usr/bin/env python3
"""Wave 10B — Step 3: Fast Parallel CDN77 HTTP-Range Fetch of ALL Raw Gaia DR4
Epoch Products & XpContinuousMeanSpectrum + SIMBAD sim-coo + CfA VizieR
(GSPC, MK, HIP1 -out.all, TIC, ASCC, SB9) for all 14 Elite Finalists (< 30 MB).
"""
from __future__ import annotations

import json
import re
import sys
import time
import urllib.parse
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import pandas as pd
import requests

REPO = Path(__file__).resolve().parents[3]
CACHE = REPO / "code/wave10/track10B_dark_tertiaries/cache"
RAW_DIR = CACHE / "raw_epochs"
XP_DIR = CACHE / "xp_dr4_cdn"
RAW_DIR.mkdir(parents=True, exist_ok=True)
XP_DIR.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(REPO / "code/agy_beta/orbits"))
import cdn_range_client as crc

FINALISTS = [
    # Cohort A: Massive Dark Outer-Tertiary Hunters
    (59663,  "6057495022475875200", "CohortA_Monster"),
    (117443, "1940801270443114880", "CohortA_HighQ"),
    (116470, "2438803793560274432", "CohortA_SB1SB1"),
    (37725,  "5717017880952384896", "CohortA_SB1Trend"),
    (11526,  "131473694870545152",  "CohortA_HighQ"),
    (40792,  "682943613026842368",  "CohortA_398sigAcc"),
    (13586,  "28208142609288832",   "CohortA_TripleSig"),
    (116061, "2392304793986446336", "CohortA_HighQ"),
    (78244,  "4347709876652734464", "CohortA_GiantFUV"),
    (56711,  "5335707317206889088", "CohortA_B9Acc"),
    (18320,  "166737163078935936",  "CohortA_62pcGiant"),
    # Cohort B: Codex 6.3 Max Explicitly Flagged Short-P Targets
    (21599,  "4656238611846958208", "CohortB_Codex"),
    (108551, "6395165351232412160", "CohortB_Codex"),
    (257,    "2314536645791848320", "CohortB_Codex"),
]

AST_COLS = [
    "source_id", "transit_id", "ra0", "dec0",
    "obs_time_tcb", "obs_time_bary_corr", "scan_pos_angle",
    "parallax_factor_al", "parallax_factor_ac", "zeta",
    "centroid_pos_al", "centroid_pos_error_al", "used_by_agis_al",
    "agis_source_excess_noise", "g_mag", "multipeak", "blended",
    "transit_acq_flags", "transit_proc_flags",
]

CDN_PRODUCTS = [
    ("astrometry", "Gaia/gdr4/Golden_sample/EpochAstrometryGoldenSample/data", RAW_DIR, "_epoch_astrometry.parquet", AST_COLS),
    ("rv_single",  "Gaia/gdr4/Spectroscopy/RvsEpochParametersSingle/data",     RAW_DIR, "_epoch_rv.parquet",         None),
    ("rv_double",  "Gaia/gdr4/Spectroscopy/RvsEpochParametersDouble/data",     RAW_DIR, "_epoch_rv_double.parquet",  None),
    ("photometry", "Gaia/gdr4/Photometry/EpochPhotometry/data",                RAW_DIR, "_epoch_photometry.parquet", None),
    ("xp_cont",    "Gaia/gdr4/Spectroscopy/XpContinuousMeanSpectrum/data",     XP_DIR,  "_dr4_xpcont.parquet",       None),
]

VIZ_URL = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"


def parse_asu_tsv(txt: str) -> list[dict]:
    lines = [ln for ln in txt.splitlines() if ln.strip() and not ln.startswith("#")]
    if len(lines) < 4:
        return []
    hdr = [h.strip() for h in lines[0].split("\t")]
    start = 3
    for i in range(1, min(6, len(lines))):
        if lines[i].startswith("---"):
            start = i + 1
            break
    out = []
    for ln in lines[start:]:
        parts = [p.strip() for p in ln.split("\t")]
        if len(parts) == len(hdr):
            out.append({k: v for k, v in zip(hdr, parts) if v != ""})
    return out


def fetch_simbad_one(sess: requests.Session, hip: int, ra: float, dec: float) -> dict:
    info = {"main_id": "", "otype": "", "sp_type": "", "n_bibs": 0, "aliases": [], "bibcodes": []}
    for host in ("https://simbad.cds.unistra.fr/simbad/sim-id", "https://simbad.u-strasbg.fr/simbad/sim-id"):
        try:
            r = sess.get(host, params={"Ident": f"HIP {hip}", "output.format": "ASCII"}, timeout=15)
            if r.status_code == 200 and ("Object " in r.text or "Identifiers" in r.text):
                txt = r.text
                m_obj = re.search(r"Object\s+(.+?)\s+---\s+(.+?)\s+---", txt)
                if m_obj:
                    info["main_id"] = m_obj.group(1).strip()
                    info["otype"] = m_obj.group(2).strip()
                m_sp = re.search(r"Spectral type:\s*([^\s~]+)", txt)
                if m_sp:
                    info["sp_type"] = m_sp.group(1).strip()
                m_nb = re.search(r"Bibcodes\s+.*?\((\d+)\)", txt)
                if m_nb:
                    info["n_bibs"] = int(m_nb.group(1))
                m_id = re.search(r"Identifiers\s*\(\d+\):\s*\n(.*?)\n\n", txt, re.S)
                if m_id:
                    ids = []
                    for ln in m_id.group(1).splitlines():
                        for part in re.split(r"\s{2,}", ln.strip()):
                            if part.strip():
                                ids.append(part.strip())
                    info["aliases"] = ids[:35]
                m_b = re.search(r"Bibcodes.*?\n(.*?)(?:\n\n|\Z)", txt, re.S)
                if m_b:
                    info["bibcodes"] = re.findall(r"\b(?:19|20)\d{2}[A-Za-z0-9&.]{15}\b", m_b.group(1))[:30]
                return info
        except Exception:
            pass
    # Fallback CfA Sesame
    try:
        r = sess.get(f"https://vizier.cfa.harvard.edu/viz-bin/nph-sesame/-oI/SNVA?{urllib.parse.quote(f'HIP {hip}')}", timeout=12)
        if r.status_code == 200:
            al = [ln[3:].strip() for ln in r.text.splitlines() if ln.startswith("%I ")]
            info["aliases"] = al[:25]
            for ln in r.text.splitlines():
                if ln.startswith("%C.0 "):
                    info["otype"] = ln[5:].strip()
                elif ln.startswith("%I.0 "):
                    info["main_id"] = ln[5:].strip()
    except Exception:
        pass
    return info


def worker(idx: int, hip: int, sid_str: str, grp: str, x: dict) -> dict:
    sid = int(sid_str)
    sess = requests.Session()
    sess.headers.update({"User-Agent": "Wave10B-Fetch14/2.0"})

    counts = {}
    disk_kb = 0.0
    for pname, prod_path, dest_dir, suffix, cols in CDN_PRODUCTS:
        dest = dest_dir / f"{sid_str}{suffix}"
        if dest.exists() and dest.stat().st_size > 200:
            df_p = pd.read_parquet(dest)
            counts[pname] = len(df_p)
            disk_kb += dest.stat().st_size / 1024.0
            continue
        try:
            df_p = crc.fetch_rows_by_source_id(prod_path, sid, columns=cols)
            if df_p is not None and len(df_p) > 0:
                df_p.to_parquet(dest, index=False)
                counts[pname] = len(df_p)
                disk_kb += dest.stat().st_size / 1024.0
            else:
                counts[pname] = 0
        except Exception as e:
            counts[pname] = f"ERR:{str(e)[:45]}"

    sim = fetch_simbad_one(sess, hip, x["ra"], x["dec"])

    # CfA VizieR extras (with -out.all=1 for HIP1 so MultFlag/F2/Qual/B-V are returned!)
    coord = f"{x['ra']:.6f} {x['dec']:+.6f}"
    vz_extra = {}
    for cname, cat, rad, extra_p in [
        ("GSPC", "I/360/syntphot", 3.0, {}),
        ("MK", "B/mk/mktypes", 10.0, {}),
        ("HIP1", "I/239/hip_main", 15.0, {"-out.all": "1"}),
        ("TIC", "IV/39/tic82", 5.0, {}),
        ("SB9_orb", "B/sb9/orbits", 10.0, {"-out.all": "1"}),
    ]:
        try:
            params = {"-source": cat, "-c": coord, "-c.rs": f"{rad:.1f}", "-out.max": "5", "-out.add": "_r"}
            params.update(extra_p)
            r = sess.get(VIZ_URL, params=params, timeout=18)
            vz_extra[cname] = parse_asu_tsv(r.text)
        except Exception:
            vz_extra[cname] = []

    hip1_r = next((r for r in vz_extra["HIP1"] if str(r.get("HIP", "")).strip() == str(hip)), {})
    rec = {
        "idx": idx, "HIP": hip, "sid": sid_str, "group": grp,
        "simbad": sim,
        "hip1_MultFlag": hip1_r.get("MultFlag", ""), "hip1_Qual": hip1_r.get("Qual", ""),
        "hip1_F2": hip1_r.get("F2", ""), "hip1_Vmag": hip1_r.get("Vmag", ""),
        "hip1_BV": hip1_r.get("B-V", ""), "hip1_e_Plx": hip1_r.get("e_Plx", ""),
        "hip1_Plx": hip1_r.get("Plx", ""), "hip1_Hpmag": hip1_r.get("Hpmag", ""),
        "cdn_counts": counts, "disk_kb": round(disk_kb, 1), "vizier_extra": vz_extra,
    }
    print(f" {idx:2d}. HIP {hip:6d} ({sim.get('main_id','')[:13]:13s} | {sim.get('otype','')[:9]:9s} | {(sim.get('sp_type') or x['sptype'])[:10]:10s}) "
          f"AL={str(counts['astrometry']):>3s} RV1={str(counts['rv_single']):>2s} RV2={str(counts['rv_double']):>2s} PH={str(counts['photometry']):>3s} XP={str(counts['xp_cont']):>1s} | "
          f"HIP1={rec['hip1_MultFlag'] or '-'}/{rec['hip1_F2'] or '-'} bib={sim.get('n_bibs',0)}", flush=True)
    return rec


def main():
    t0 = time.time()
    pool = {x["HIP"]: x for x in json.loads((CACHE / "step1d_prevet_pool.json").read_text())}
    print(f"=== Wave 10B Step 3 (Parallel Fixed): Fetching Raw DR4 + XP + SIMBAD + VizieR for {len(FINALISTS)} Finalists ===", flush=True)
    results = []
    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(worker, idx, hip, sid_str, grp, pool[hip]) for idx, (hip, sid_str, grp) in enumerate(FINALISTS, 1)]
        for f in as_completed(futs):
            results.append(f.result())
    results.sort(key=lambda r: r["idx"])
    tot_mb = sum(r["disk_kb"] for r in results) / 1024.0
    receipt = {str(r["HIP"]): r for r in results}
    p_out = CACHE / "step3_raw_fetch_and_simbad_receipt.json"
    p_out.write_text(json.dumps({"elapsed_s": round(time.time() - t0, 1), "total_disk_mb": round(tot_mb, 2), "targets": receipt}, indent=2, default=str))
    print(f"\nDONE Step 3 in {time.time()-t0:.1f}s ({tot_mb:.2f} MB cached on disk) -> {p_out}", flush=True)


if __name__ == "__main__":
    main()
