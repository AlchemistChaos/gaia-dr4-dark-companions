#!/usr/bin/env python3
"""Wave 10B — Step 2B: Fast Batch SIMBAD TAP (POST), Exact INT4 (B/int4/int4),
ORB6 (B/wds/orb6), and Hipparcos-1 MultFlag (I/239/hip_main) on all 33 targets!
"""
from __future__ import annotations

import io
import json
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import pandas as pd
import requests

REPO = Path(__file__).resolve().parents[3]
CACHE = REPO / "code/wave10/track10B_dark_tertiaries/cache"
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


def fetch_int4_hip1(x: dict) -> tuple[int, dict, int]:
    s = requests.Session()
    s.headers.update({"User-Agent": "Wave10B-INT4/1.0"})
    nb = 0
    coord = f"{x['ra']:.6f} {x['dec']:+.6f}"
    res = {}
    for cname, cat, rad in [("INT4", "B/int4/int4", 10.0), ("ORB6", "B/wds/orb6", 15.0), ("HIP1", "I/239/hip_main", 15.0)]:
        try:
            r = s.get(VIZ_URL, params={"-source": cat, "-c": coord, "-c.rs": f"{rad:.1f}", "-out.max": "8", "-out.add": "_r"}, timeout=20)
            nb += len(r.content)
            res[cname] = parse_asu_tsv(r.text)
        except Exception:
            res[cname] = []
    return x["HIP"], res, nb


def main():
    t0 = time.time()
    pool = json.loads((CACHE / "step1d_prevet_pool.json").read_text())
    hips = [x["HIP"] for x in pool]
    nb_tot = 0

    # 1. Batch SIMBAD TAP via POST
    sim_by_hip: dict[int, dict] = {}
    hip_in = ", ".join(f"'HIP {h}'" for h in hips)
    q = f"""
    SELECT i.id AS hip_q, b.main_id, b.otype, b.sp_type, b.nbref, b.rvz_radvel
    FROM ident i
    JOIN basic b ON b.oid = i.oidref
    WHERE i.id IN ({hip_in})
    """
    for url in ("https://simbad.cds.unistra.fr/simbad/sim-tap/sync", "https://simbad.idia.ac.za/simbad/sim-tap/sync"):
        try:
            r = requests.post(url, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=35)
            r.raise_for_status()
            nb_tot += len(r.content)
            df = pd.read_csv(io.StringIO(r.text), dtype=str).fillna("")
            for _, row in df.iterrows():
                h_num = int(row["hip_q"].replace("HIP", "").strip())
                sim_by_hip[h_num] = row.to_dict()
            print(f"SIMBAD TAP POST ({url}): matched {len(sim_by_hip)}/{len(hips)}", flush=True)
            break
        except Exception as e:
            print(f"SIMBAD TAP warn ({url}): {e}", flush=True)

    # 2. VizieR INT4 + ORB6 + HIP1 MultFlag
    viz_by_hip = {}
    with ThreadPoolExecutor(max_workers=6) as ex:
        futs = [ex.submit(fetch_int4_hip1, x) for x in pool]
        for fut in as_completed(futs):
            h, res, nb = fut.result()
            viz_by_hip[h] = res
            nb_tot += nb

    # Merge & print cleanly
    rows_out = []
    for i, x in enumerate(pool, 1):
        h = x["HIP"]
        sim = sim_by_hip.get(h, {})
        vz = viz_by_hip.get(h, {})
        int4_rows = vz.get("INT4", [])
        int4_res = [r for r in int4_rows if r.get("rho") and not str(r.get("rho")).startswith("<") and str(r.get("rho")) not in ("0", "0.0", "0.00")]
        orb6_rows = vz.get("ORB6", [])
        hip1 = next((r for r in vz.get("HIP1", []) if str(r.get("HIP", "")).strip() == str(h)), (vz.get("HIP1") or [{}])[0])
        h_flag = hip1.get("MultFlag", "")
        h_qual = hip1.get("Qual", "")
        h_gof = hip1.get("F2", "")
        rec = {
            "HIP": h, "sid": x["sid"],
            "simbad_main_id": sim.get("main_id", ""), "simbad_otype": sim.get("otype", ""),
            "simbad_sptype": sim.get("sp_type", ""), "simbad_nbref": sim.get("nbref", ""),
            "hip1_MultFlag": h_flag, "hip1_Qual": h_qual, "hip1_F2": h_gof,
            "n_INT4_all": len(int4_rows), "n_INT4_resolved": len(int4_res), "int4_resolved": int4_res[:3],
            "n_ORB6": len(orb6_rows), "orb6": orb6_rows[:2],
        }
        rows_out.append(rec)
        flags = []
        if len(int4_res) > 0: flags.append(f"INT4_RES({int4_res[0].get('rho')}\" dm={int4_res[0].get('dm')})")
        elif len(int4_rows) > 0: flags.append(f"INT4_UNRES({len(int4_rows)})")
        if len(orb6_rows) > 0: flags.append(f"ORB6(P={orb6_rows[0].get('Per')})")
        if h_flag: flags.append(f"HIP1({h_flag}/{h_qual})")
        fstr = ", ".join(flags) if flags else "CLEAN"
        print(f" {i:2d}. HIP {h:6d} | {rec['simbad_main_id'][:15]:15s} | {rec['simbad_otype'][:7]:7s} | {rec['simbad_sptype'][:11]:11s} | refs={rec['simbad_nbref']:>3s} | dv={x['dv']:5.2f} M3={x['M3_10']:.2f}/{x['M3_25']:.2f} | [{fstr}]", flush=True)

    p_out = CACHE / "step2b_simbad_int4_orb6_hip1.json"
    p_out.write_text(json.dumps({"elapsed_s": round(time.time() - t0, 1), "total_mb": round(nb_tot / 1e6, 3), "targets": rows_out}, indent=2))
    print(f"\nDONE Step 2B in {time.time()-t0:.1f}s ({nb_tot/1e6:.2f} MB) -> {p_out}", flush=True)


if __name__ == "__main__":
    main()
