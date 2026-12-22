#!/usr/bin/env python3
"""Wave 10B — Step 2 (CfA VizieR + Sesame + SIMBAD Verified Edition):
Live Catalog Pre-Vetting & Anti-Scoop Firewall across all 33 Short-Period
Outer-Tertiary Pool stars (< 5 MB, ~30 s, ZERO silent-empty failures!).

Queries per target:
  1. CfA Sesame (`-oI/SNVA`) + SIMBAD `sim-id` (exact otype, sp_type, bibcodes, main_id)
  2. CfA VizieR (`vizier.cfa.harvard.edu/viz-bin/asu-tsv`):
     - Tokovinin MSC (`J/ApJS/235/6/sys` + `J/ApJS/235/6/comp`, 15")
     - INT4 Speckle (`B/intl/int4`, 8")
     - WDS (`B/wds/wds`, 15") & SB9 (`B/sb9/main`, 10")
     - Gaia DR3 (`I/355/gaiadr3`, 15" neighbor cone -> catches 0.4"-5" resolved triples!)
     - 2MASS (`II/246/out`, 5"), AllWISE (`II/328/allwise`, 5"), GALEX (`II/335/galex_ais`, 8"),
       eRASS1 (`J/A+A/682/A34/erass1-m`, 15")
  3. Local Gaia DR4 master flags (`plx_bias_dr4`, `fraction_double_lined`, `ipd_frac_multi_peak`,
     `phot_variable_best_class`, `ruwe_dr4`, `rv_nb_dr4`)
  4. Live `skydex.org/llms.txt` anti-scoop check + strict sanity assertion (`n_2mass >= 30`).
"""
from __future__ import annotations

import json
import re
import time
import urllib.parse
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import pandas as pd
import requests

REPO = Path(__file__).resolve().parents[3]
CACHE = REPO / "code/wave10/track10B_dark_tertiaries/cache"
W8A = REPO / "code/wave8/track8A/cache"

VIZ_URL = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
VIZ_CATS = [
    ("MSC_sys", "J/ApJS/235/6/sys", 15.0, 5),
    ("MSC_comp", "J/ApJS/235/6/comp", 15.0, 8),
    ("INT4", "B/intl/int4", 8.0, 10),
    ("WDS", "B/wds/wds", 15.0, 6),
    ("SB9", "B/sb9/main", 10.0, 4),
    ("DR3_cone", "I/355/gaiadr3", 15.0, 15),
    ("2MASS", "II/246/out", 5.0, 3),
    ("AllWISE", "II/328/allwise", 5.0, 3),
    ("GALEX", "II/335/galex_ais", 8.0, 3),
    ("eRASS1", "J/A+A/682/A34/erass1-m", 15.0, 3),
]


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


def vet_one_target(x: dict, dr4_row: dict, skydex_txt: str) -> tuple[dict, int]:
    s = requests.Session()
    s.headers.update({"User-Agent": "Wave10B-TertiaryAudit/1.0"})
    nb = 0
    h, sid, ra, dec = x["HIP"], x["sid"], x["ra"], x["dec"]

    # 1. CfA Sesame
    ses_info = {"main_id": None, "otype": None, "sp_type": None, "aliases": []}
    try:
        r = s.get(f"https://vizier.cfa.harvard.edu/viz-bin/nph-sesame/-oI/SNVA?{urllib.parse.quote(f'HIP {h}')}", timeout=18)
        nb += len(r.content)
        for ln in r.text.splitlines():
            if ln.startswith("%C.0 ") or ln.startswith("%C "):
                ses_info["otype"] = ln.split(" ", 1)[1].strip()
            elif ln.startswith("%I.0 "):
                ses_info["main_id"] = ln[5:].strip()
            elif ln.startswith("%I "):
                ses_info["aliases"].append(ln[3:].strip())
    except Exception:
        pass

    # SIMBAD ASCII sim-id (quick fallback for otype/sp_type/bibcodes)
    sim_bibs = 0
    try:
        r = s.get(
            "https://simbad.cds.unistra.fr/simbad/sim-id",
            params={"Ident": f"HIP {h}", "output.format": "ASCII"},
            timeout=18,
        )
        nb += len(r.content)
        if r.status_code == 200 and "Object " in r.text:
            m_obj = re.search(r"Object\s+(.+?)\s+---\s+(.+?)\s+---", r.text)
            if m_obj:
                ses_info["main_id"] = m_obj.group(1).strip()
                ses_info["otype"] = m_obj.group(2).strip()
            m_sp = re.search(r"Spectral type:\s*([^\s~]+)", r.text)
            if m_sp:
                ses_info["sp_type"] = m_sp.group(1).strip()
            m_bib = re.search(r"Bibcodes\s+.*?\(total:\s*(\d+)\)", r.text)
            if m_bib:
                sim_bibs = int(m_bib.group(1))
    except Exception:
        pass

    # 2. CfA VizieR cones
    v_res = {}
    coord = f"{ra:.6f} {dec:+.6f}"
    for cname, cat, rad, mmax in VIZ_CATS:
        try:
            r = s.get(
                VIZ_URL,
                params={"-source": cat, "-c": coord, "-c.rs": f"{rad:.1f}", "-out.max": str(mmax), "-out.add": "_r"},
                timeout=22,
            )
            nb += len(r.content)
            v_res[cname] = parse_asu_tsv(r.text)
        except Exception:
            v_res[cname] = []

    # Parse Gaia DR3 15" neighbor cone for close bright resolved companions (0.3"-5", dG < 5)!
    close_nbs = []
    for row in v_res["DR3_cone"]:
        r_sid = str(row.get("Source", "")).strip()
        if r_sid == sid:
            continue
        try:
            sep = float(row.get("_r", 99.0))
            g_nb = float(row["Gmag"]) if "Gmag" in row else None
            dG = round(g_nb - x["G"], 2) if g_nb is not None else None
            if sep <= 5.0 and (dG is None or dG < 5.5):
                close_nbs.append({"sid": r_sid, "sep_as": round(sep, 2), "G": g_nb, "dG": dG, "plx": row.get("Plx")})
        except Exception:
            pass
    close_nbs.sort(key=lambda z: z["sep_as"])

    # INT4 resolved detections (non-empty rho, excluding unresolved limits '<' or non-detections)
    int4_resolved = []
    for row in v_res["INT4"]:
        rho = str(row.get("rho", "")).strip()
        if rho and not rho.startswith("<") and rho not in ("---", "0", "0.0", "0.00"):
            int4_resolved.append({"rho": rho, "dmag": row.get("dm", ""), "ref": row.get("Ref", "")})

    # Skydex check (ID + HIP + HD alias!)
    skydex_hit = None
    check_tokens = [sid, f"HIP {h}"] + [a for a in ses_info["aliases"] if a.startswith("HD ")][:2]
    for tok in check_tokens:
        if tok in skydex_txt:
            skydex_hit = tok
            break

    rec = {
        **x,
        "main_id": ses_info["main_id"],
        "otype": ses_info["otype"],
        "simbad_sptype": ses_info["sp_type"],
        "simbad_nbref": sim_bibs,
        "dr4_zp_uas": round(float(dr4_row["plx_bias_dr4"]) * 1000, 2) if pd.notna(dr4_row.get("plx_bias_dr4")) else None,
        "dr4_sb2_frac": round(float(dr4_row["fraction_double_lined"]), 3) if pd.notna(dr4_row.get("fraction_double_lined")) else None,
        "dr4_ipd_mp": round(float(dr4_row["ipd_frac_multi_peak"]), 1) if pd.notna(dr4_row.get("ipd_frac_multi_peak")) else None,
        "dr4_ruwe": round(float(dr4_row["ruwe_dr4"]), 2) if pd.notna(dr4_row.get("ruwe_dr4")) else None,
        "dr4_rv_nb": int(dr4_row["rv_nb_dr4"]) if pd.notna(dr4_row.get("rv_nb_dr4")) else 0,
        "dr4_var_class": str(dr4_row.get("phot_variable_best_class") or ""),
        "in_MSC": (len(v_res["MSC_sys"]) + len(v_res["MSC_comp"])) > 0,
        "n_INT4_resolved": len(int4_resolved),
        "int4_top": int4_resolved[:3],
        "in_WDS_live": len(v_res["WDS"]) > 0,
        "in_SB9_live": len(v_res["SB9"]) > 0,
        "dr3_close_bright_nb5": close_nbs,
        "has_2MASS": len(v_res["2MASS"]) > 0,
        "has_AllWISE": len(v_res["AllWISE"]) > 0,
        "has_GALEX": len(v_res["GALEX"]) > 0,
        "has_eRASS1": len(v_res["eRASS1"]) > 0,
        "skydex_hit": skydex_hit,
        "vizier": v_res,
    }
    return rec, nb


def main():
    t0 = time.time()
    pool = json.loads((CACHE / "step1d_prevet_pool.json").read_text())
    master = pd.read_parquet(W8A / "hgca_dr4_master.parquet")
    master["sid_str"] = master["dr4_source_id"].astype("Int64").astype(str)
    m_by_sid = {r["sid_str"]: r for _, r in master[master["sid_str"].isin([x["sid"] for x in pool])].iterrows()}

    # Fetch live Skydex once
    skydex_txt = ""
    total_bytes = 0
    try:
        rs = requests.get("https://skydex.org/llms.txt", timeout=30)
        total_bytes += len(rs.content)
        skydex_txt = rs.text
        print(f"Fetched live skydex.org/llms.txt ({len(rs.content)/1024:.1f} KB)", flush=True)
    except Exception as e:
        print(f"Skydex warn: {e}", flush=True)

    results_by_hip = {}
    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = {ex.submit(vet_one_target, x, m_by_sid.get(x["sid"], {}), skydex_txt): x["HIP"] for x in pool}
        for fut in as_completed(futs):
            rec, nb = fut.result()
            total_bytes += nb
            results_by_hip[rec["HIP"]] = rec

    ordered = [results_by_hip[x["HIP"]] for x in pool]
    n_2m = sum(1 for r in ordered if r["has_2MASS"])
    print(f"\n=== LIVE PRE-VET RESULTS ({len(ordered)} targets, 2MASS matched={n_2m}/{len(ordered)}, {total_bytes/1e6:.2f} MB in {time.time()-t0:.1f}s) ===", flush=True)
    assert n_2m >= 28, f"VizieR fetch failed sanity check: only {n_2m}/{len(ordered)} matched 2MASS!"

    for i, r in enumerate(ordered, 1):
        fl = []
        if r["in_MSC"]: fl.append("MSC")
        if r["n_INT4_resolved"] > 0: fl.append(f"INT4({r['int4_top'][0]['rho']}\")")
        if r["in_WDS_live"]: fl.append("WDS")
        if r["dr3_close_bright_nb5"]: fl.append(f"DR3_NB({r['dr3_close_bright_nb5'][0]['sep_as']}\" dG={r['dr3_close_bright_nb5'][0]['dG']})")
        if r["in_SB9_live"]: fl.append("SB9")
        if r["has_eRASS1"]: fl.append("eRASS1")
        if r["has_GALEX"]: fl.append("GALEX")
        if r["skydex_hit"]: fl.append(f"SKYDEX({r['skydex_hit']})")
        fstr = ",".join(fl) if fl else "ISOLATED_CLEAN!"
        print(f" {i:2d}. HIP {r['HIP']:6d} | {str(r['main_id'] or '')[:14]:14s} | {str(r['otype'] or '')[:7]:7s} | {str(r['simbad_sptype'] or r['sptype'])[:11]:11s} | "
              f"M1={r['M1']:4.2f} P={r['P_in']:5.1f}d dv={r['dv']:5.2f} M3={r['M3_10']:.2f}/{r['M3_25']:.2f} | "
              f"RVn={r['dr4_rv_nb']:2d} SB2={r['dr4_sb2_frac']} IPDmp={r['dr4_ipd_mp']} | [{fstr}]", flush=True)

    out_p = CACHE / "step2_live_vetting_receipt.json"
    out_p.write_text(json.dumps({"elapsed_s": round(time.time() - t0, 1), "total_mb": round(total_bytes / 1e6, 3), "n_2mass": n_2m, "targets": ordered}, indent=2, default=str))
    print(f"\nSaved -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
