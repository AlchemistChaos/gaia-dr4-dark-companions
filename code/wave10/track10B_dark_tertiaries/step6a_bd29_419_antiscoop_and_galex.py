#!/usr/bin/env python3
"""Wave 10B Dual-Audit Step 6A (Network, < 500 KB): Clean anti-scoop check on
exact corrected aliases BD+29 419 & TYC 1778-529-1 (never BD+28 413!) + verify
GALEX AIS Nafl=8 flag and exact HIP 11526 coordinates/photometry."""
from __future__ import annotations

import json
import re
from pathlib import Path
import requests

CACHE = Path(__file__).resolve().parent / "cache"
S = requests.Session()
S.headers.update({"User-Agent": "Wave10B-DualAudit-AntiScoop/1.0"})

def main():
    out = {"date": "2026-12-22", "aliases_checked": ["BD+29 419", "TYC 1778-529-1", "HD 15305", "HIP 11526", "TIC 118417718", "131473694870545152"]}
    # 1. arXiv exact query on BD+29 419 and TYC 1778-529-1
    q = 'all:"BD+29 419" OR all:"BD +29 419" OR all:"TYC 1778-529-1" OR all:"131473694870545152"'
    r = S.get("http://export.arxiv.org/api/query", params={"search_query": q, "max_results": 10}, timeout=20)
    titles = re.findall(r"<title>(.*?)</title>", r.text, re.S)[1:]
    ids = re.findall(r"<id>(http://arxiv\.org/abs/.*?)</id>", r.text)
    out["arxiv_bd29_419_hits"] = [{"id": i.strip(), "title": re.sub(r"\s+", " ", t).strip()} for i, t in zip(ids, titles)]

    # 2. Zenodo exact query on BD+29 419 / TYC 1778-529-1 / 131473694870545152
    r2 = S.get("https://zenodo.org/api/records", params={"q": '"BD+29 419" OR "TYC 1778-529-1" OR "131473694870545152"', "size": 10}, timeout=20)
    out["zenodo_bd29_419_hits"] = r2.json().get("hits", {}).get("hits", []) if r2.status_code == 200 else []

    # 3. Live skydex.org/llms.txt check for all aliases
    r3 = S.get("https://skydex.org/llms.txt", timeout=20)
    txt3 = r3.text if r3.status_code == 200 else ""
    out["skydex_bytes"] = len(txt3)
    out["skydex_hits"] = [a for a in out["aliases_checked"] if a.lower() in txt3.lower()]

    # 4. CfA VizieR GALEX AIS full row (-out.all=1) at EXACT coordinates 37.1508256 +29.7368699
    rv = S.get("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv", params={
        "-source": "II/335/galex_ais", "-c": "37.1508256 +29.7368699", "-c.rs": "10", "-out.all": "1", "-out.max": "3"
    }, timeout=20)
    lines = [ln for ln in rv.text.splitlines() if ln.strip() and not ln.startswith("#")]
    galex_rows = []
    if len(lines) >= 4:
        hdr = [h.strip() for h in lines[0].split("\t")]
        st = next((i + 1 for i in range(1, min(6, len(lines))) if lines[i].startswith("---")), 3)
        for ln in lines[st:]:
            ps = [p.strip() for p in ln.split("\t")]
            if len(ps) == len(hdr):
                galex_rows.append({k: v for k, v in zip(hdr, ps) if v != ""})
    out["galex_ais_full"] = galex_rows

    p = CACHE / "step6a_bd29_419_antiscoop_and_galex.json"
    p.write_text(json.dumps(out, indent=2, default=str))
    print(f"arXiv BD+29 419 hits: {len(out['arxiv_bd29_419_hits'])} | Zenodo: {len(out['zenodo_bd29_419_hits'])} | Skydex ({out['skydex_bytes']} B): {out['skydex_hits']}")
    if galex_rows:
        g0 = galex_rows[0]
        print("GALEX AIS full:", {k: g0.get(k) for k in ("FUVmag", "e_FUVmag", "NUVmag", "e_NUVmag", "Fafl", "Nafl", "Fexf", "Nexf", "r") if k in g0})
    print("Saved ->", p)

if __name__ == "__main__":
    main()
