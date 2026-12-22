#!/usr/bin/env python3
"""Wave 10B — Step 4C: Live Targeted Literature, Alias, Speckle, DR3 NSS, VSX,
HIP2 (van Leeuwen 2007), Kervella+2022, and arXiv/Zenodo Anti-Scoop Check for the
6 Flagship Wave 10B Targets (HIP 11526, 116470, 37725, 116061, 117443, 59663).
"""
from __future__ import annotations

import json
import re
import urllib.parse
from pathlib import Path

import requests

REPO = Path(__file__).resolve().parents[3]
CACHE = REPO / "code/wave10/track10B_dark_tertiaries/cache"
VIZ_URL = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"

TARGETS = [
    (11526,  "131473694870545152",  37.0908, +29.3812),
    (116470, "2438803793560274432", 353.889, -11.6754),
    (37725,  "5717017880952384896", 116.077, -20.5435),
    (116061, "2392304793986446336", 352.662, -16.8675),
    (117443, "1940801270443114880", 357.199, +49.4959),
    (59663,  "6057495022475875200", 183.531, -62.2915),
]

CATALOGS = [
    ("HIP2",     "I/311/hip2",           15.0, {"-out.all": "1"}),
    ("DR3_NSS2", "I/357/tbooc",          5.0,  {"-out.all": "1"}),
    ("DR3_SB1",  "I/357/tbosb1",         5.0,  {"-out.all": "1"}),
    ("DR3_ACC",  "I/357/acc7",           5.0,  {"-out.all": "1"}),
    ("VSX",      "B/vsx/vsx",            15.0, {"-out.all": "1"}),
    ("KERV22",   "J/A+A/657/A7/tablea1", 15.0, {}),
    ("BRANDT21", "J/ApJS/254/42/table4", 15.0, {}),
    ("WDS_30",   "B/wds/wds",            30.0, {}),
    ("INT4_10",  "B/int4/int4",          10.0, {"-out.all": "1"}),
    ("TESS_EB",  "J/ApJS/258/16/tess-ebs", 15.0, {}),
    ("SKIFF",    "B/mk/mktypes",         15.0, {}),
    ("GDR3_ENV", "I/355/gaiadr3",        10.0, {}),
    ("RAVE_APG", "III/284/allstars",     10.0, {}),
    ("LAMOST",   "V/156/dr7lrs",         10.0, {}),
]


def parse_asu(txt: str) -> list[dict]:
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


def main():
    pool = {x["HIP"]: x for x in json.loads((CACHE / "step1d_prevet_pool.json").read_text())}
    sess = requests.Session()
    sess.headers.update({"User-Agent": "Wave10B-RedTeamLit/1.0"})

    out = {}
    for hip, sid_str, _, _ in TARGETS:
        x = pool[hip]
        ra, dec = x["ra"], x["dec"]
        coord = f"{ra:.6f} {dec:+.6f}"
        rec = {"HIP": hip, "sid": sid_str, "ra": ra, "dec": dec, "aliases": [], "vizier": {}, "arxiv_hits": [], "zenodo_hits": []}

        # 1. CfA Sesame full aliases (HD, BD, HR, TYC, V*, Gaia DR3)
        try:
            r = sess.get(f"https://vizier.cfa.harvard.edu/viz-bin/nph-sesame/-oI/SNVA?{urllib.parse.quote(f'HIP {hip}')}", timeout=15)
            rec["aliases"] = [ln[3:].strip() for ln in r.text.splitlines() if ln.startswith("%I ")]
        except Exception as e:
            rec["sesame_err"] = str(e)

        # 2. VizieR deep cross-match
        for cname, cat, rad, ep in CATALOGS:
            try:
                p = {"-source": cat, "-c": coord, "-c.rs": f"{rad:.1f}", "-out.max": "8", "-out.add": "_r"}
                p.update(ep)
                r = sess.get(VIZ_URL, params=p, timeout=20)
                rec["vizier"][cname] = parse_asu(r.text)
            except Exception:
                rec["vizier"][cname] = []

        # 3. Live arXiv API query for HIP + HD + Gaia DR4 source_id!
        hd_al = [a for a in rec["aliases"] if a.startswith("HD ")]
        q_terms = [f'all:"HIP {hip}"', f'all:"HIP{hip}"', f'all:"{sid_str}"']
        if hd_al:
            q_terms.append(f'all:"{hd_al[0]}"')
        try:
            r = sess.get("http://export.arxiv.org/api/query", params={"search_query": " OR ".join(q_terms), "max_results": 8}, timeout=20)
            titles = re.findall(r"<title>(.*?)</title>", r.text, re.S)[1:]
            ids = re.findall(r"<id>(http://arxiv\.org/abs/.*?)</id>", r.text)
            rec["arxiv_hits"] = [{"id": i.strip(), "title": re.sub(r"\s+", " ", t).strip()} for i, t in zip(ids, titles)]
        except Exception as e:
            rec["arxiv_err"] = str(e)

        # 4. Live Zenodo search for HIP & Gaia source_id (Nov-Dec 2026 DR4 drops!)
        try:
            r = sess.get("https://zenodo.org/api/records", params={"q": f'"{sid_str}" OR "HIP {hip}"', "size": 5}, timeout=15)
            if r.status_code == 200:
                hits = r.json().get("hits", {}).get("hits", [])
                rec["zenodo_hits"] = [{"id": h.get("id"), "title": h.get("metadata", {}).get("title", "")[:100], "pub": h.get("metadata", {}).get("publication_date", "")} for h in hits]
        except Exception:
            pass

        out[str(hip)] = rec
        vsx = [(z.get("Name", ""), z.get("Type", ""), z.get("Period", ""), z.get("max", ""), z.get("min", "")) for z in rec["vizier"]["VSX"]]
        hip2 = rec["vizier"]["HIP2"][0] if rec["vizier"]["HIP2"] else {}
        dr3_nss = {k: len(rec["vizier"][k]) for k in ("DR3_NSS2", "DR3_SB1", "DR3_ACC")}
        dr3_env = [(z.get("_r"), z.get("Gmag"), z.get("Plx"), z.get("RUWE"), z.get("IPDfmp")) for z in rec["vizier"]["GDR3_ENV"][:4]]
        kerv = rec["vizier"]["KERV22"][0] if rec["vizier"]["KERV22"] else {}
        print(f"\n=== HIP {hip} ({hd_al[:1]} | aliases={rec['aliases'][:5]}) ===", flush=True)
        print(f"  HIP2: Sn={hip2.get('Sn','-')} F2={hip2.get('F2','-')} Plx={hip2.get('Plx','-')} pmRA={hip2.get('pmRA','-')} pmDE={hip2.get('pmDE','-')}", flush=True)
        print(f"  DR3_NSS: {dr3_nss} | VSX: {vsx} | TESS_EB: {len(rec['vizier']['TESS_EB'])}", flush=True)
        print(f"  INT4_10: {len(rec['vizier']['INT4_10'])} | WDS_30: {[(z.get('_r'), z.get('WDS'), z.get('sep2'), z.get('mag1'), z.get('mag2')) for z in rec['vizier']['WDS_30'][:3]]}", flush=True)
        print(f"  GDR3_10\": {dr3_env}", flush=True)
        print(f"  Kervella22: PMa_SNR={kerv.get('SNRG3','-')} dvt={kerv.get('dVtG3','-')} M2_10={kerv.get('M2G3','-')} | arXiv={len(rec['arxiv_hits'])} Zenodo={len(rec['zenodo_hits'])}", flush=True)
        for ah in rec["arxiv_hits"][:4]:
            print(f"    arXiv: {ah['id']} -> {ah['title'][:110]}", flush=True)

    p_out = CACHE / "step4c_live_redteam_lit_check.json"
    p_out.write_text(json.dumps(out, indent=2, default=str))
    print(f"\nDONE Step 4C -> {p_out}", flush=True)


if __name__ == "__main__":
    main()
