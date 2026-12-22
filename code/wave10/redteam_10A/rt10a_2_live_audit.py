#!/usr/bin/env python3
"""
Hostile Red-Team Audit Wave 10A — Part 2 (Live Public Archives, $0.00, < 5 MB):
1. FIX s4a's missing `-out.sort=_r` bug: exact sorted 2' Gaia DR3 neighbor cones for TIC 415469752 & TIC 34040424
   (identifying EVERY close star < 30" around TIC 415469752 that causes CROWDSAP=0.61-0.78!) + DR3 VEB check!
2. Full classical alias resolution (TYC2, CD, CPD, HD, SAO, UCAC4, TIC82, 2MASS, Sesame) for TIC 34040424 & TIC 415469752.
3. 5-layer anti-scoop audit across VizieR (incl. all-VizieR 3" cone + EBLM + Borkovits/Rappaport/Kostov/Prsa/VSX/WDS/SB9/MSC/El-Badry),
   ExoFOP-TESS, arXiv (incl. ALL Dec 2026 preprints!), Zenodo, and Skydex/GitHub.
Strictly dtype=str / int64 on Gaia source_ids.
"""
from __future__ import annotations

import json
import re
import time
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pandas as pd
import requests

REPO = Path(__file__).resolve().parents[3]
OUT = REPO / "code/wave10/redteam_10A"
OUT.mkdir(parents=True, exist_ok=True)
S = requests.Session()
S.headers.update({"User-Agent": "Antigravity-RedTeam10A/1.0"})
VIZ = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"


def vizier_tsv(params, timeout=25):
    r = S.get(VIZ, params=params, timeout=timeout)
    r.raise_for_status()
    lines = [ln for ln in r.text.splitlines() if ln.strip() and not ln.startswith("#")]
    if len(lines) < 4:
        return pd.DataFrame()
    hdr = [h.strip() for h in lines[0].split("\t")]
    rows = [[x.strip() for x in ln.split("\t")] for ln in lines[3:]]
    return pd.DataFrame(rows, columns=hdr)


def audit_sorted_neighbors():
    print("=== [1] EXACT SORTED 2' GAIA DR3 NEIGHBOR CONES (FIXING s4a BUG!) ===", flush=True)
    targets = [
        ("TIC_34040424",  "2334050846881528576", 358.817805, -27.861579),
        ("TIC_415469752", "2007620000826008320", 337.432237, +57.345438),
    ]
    out = {}
    for name, sid, ra, dec in targets:
        df = vizier_tsv({
            "-source": "I/355/gaiadr3",
            "-c": f"{ra} {dec}",
            "-c.rs": "120",
            "-out": "_r,_p,Source,RA_ICRS,DE_ICRS,Gmag,BP-RP,Plx,e_Plx,pmRA,pmDE,RUWE,NSS,VarFlag",
            "-out.sort": "_r",
            "-out.max": "300",
        })
        for c in ["_r", "_p", "RA_ICRS", "DE_ICRS", "Gmag", "BP-RP", "Plx", "e_Plx", "pmRA", "pmDE", "RUWE"]:
            if c in df.columns:
                df[c] = pd.to_numeric(df[c], errors="coerce")
        r0 = df[df["Source"] == sid].iloc[0]
        g0, p0, pmr0, pmd0 = float(r0["Gmag"]), float(r0["Plx"]), float(r0["pmRA"]), float(r0["pmDE"])
        df["dG"] = df["Gmag"] - g0
        df["flux_ratio"] = 10.0 ** (-0.4 * df["dG"])
        df["max_100pct_beb_ppt"] = 1000.0 * df["flux_ratio"] / (1.0 + df["flux_ratio"])
        df["dpm"] = np.hypot(df["pmRA"] - pmr0, df["pmDE"] - pmd0)

        nb = df[df["Source"] != sid].copy()
        close30 = nb[nb["_r"] <= 30.0]
        close60_bright = nb[(nb["_r"] <= 60.0) & (nb["flux_ratio"] >= 0.01)]  # >= 1% of target flux!
        # Also compute total neighbor flux within 42" (2 TESS px) and 63" (3 TESS px) vs target!
        f_in_42 = float(nb.loc[nb["_r"] <= 42.0, "flux_ratio"].sum())
        f_in_63 = float(nb.loc[nb["_r"] <= 63.0, "flux_ratio"].sum())
        comov = nb[(nb["dpm"] < 5.0) & (np.abs(nb["Plx"] - p0) < 2.0) & (nb["Gmag"] < 20.0)]
        df_veb = vizier_tsv({"-source": "I/358/veb", "-c": f"{ra} {dec}", "-c.rs": "120", "-out": "_r,Source,Freq,Rank", "-out.max": "20"})

        print(f"\n  {name} (sid={sid}, G={g0:.3f}, Plx={p0:.3f}, pm=({pmr0:.2f},{pmd0:.2f})):")
        print(f"    N(2')={len(df)}, N(<30\")={len(close30)}, closest={float(nb['_r'].min()):.2f}\", sum_flux_nb/F_tgt(<42\"/<63\")={f_in_42:.3f}/{f_in_63:.3f} (implied CROWDSAP~{1/(1+f_in_42):.3f}..{1/(1+f_in_63):.3f}), DR3_VEB(2')={len(df_veb)}, comoving={len(comov)}")
        print(f"    Closest 10 stars (<30\" or brightest <60\"):")
        show = pd.concat([close30.head(10), close60_bright.sort_values("Gmag").head(8)]).drop_duplicates("Source").sort_values("_r")
        for _, r in show.iterrows():
            print(f"      sep={r['_r']:6.2f}\" PA={r['_p']:5.1f}° G={r['Gmag']:6.3f} (dG={r['dG']:+5.2f}, F/F0={r['flux_ratio']:.3f}, maxBEB={r['max_100pct_beb_ppt']:6.1f}ppt) Plx={r['Plx']} VAR={r['VarFlag']} sid={r['Source']}")
        if len(comov) > 0:
            print(f"    COMOVING CANDIDATES:")
            for _, r in comov.iterrows():
                print(f"      sep={r['_r']:6.2f}\" G={r['Gmag']:6.2f} BP-RP={r['BP-RP']} Plx={r['Plx']} pm=({r['pmRA']},{r['pmDE']}) dpm={r['dpm']:.2f} sid={r['Source']}")
        out[name] = {
            "target": {"G": g0, "Plx": p0, "pmRA": pmr0, "pmDE": pmd0},
            "n_2am": int(len(df)),
            "n_lt_30as": int(len(close30)),
            "closest_as": round(float(nb["_r"].min()), 2),
            "sum_nb_flux_ratio_42as": round(f_in_42, 4),
            "sum_nb_flux_ratio_63as": round(f_in_63, 4),
            "dr3_veb_2am": df_veb.to_dict(orient="records"),
            "close30": close30[["Source", "_r", "_p", "Gmag", "dG", "flux_ratio", "max_100pct_beb_ppt", "VarFlag"]].to_dict(orient="records"),
            "bright60": close60_bright[["Source", "_r", "_p", "Gmag", "dG", "flux_ratio", "max_100pct_beb_ppt", "VarFlag"]].to_dict(orient="records"),
            "comoving": comov[["Source", "_r", "Gmag", "BP-RP", "Plx", "pmRA", "pmDE", "dpm"]].to_dict(orient="records"),
        }
    return out


def audit_aliases_and_5layer_antiscoop():
    print("\n=== [2] FULL ALIAS RESOLUTION & 5-LAYER ANTI-SCOOP AUDIT (TIC 34040424 & TIC 415469752) ===", flush=True)
    targets = [
        ("TIC_34040424",  34040424,  "2334050846881528576", 358.817805, -27.861579),
        ("TIC_415469752", 415469752, "2007620000826008320", 337.432237, +57.345438),
    ]
    cats = [
        ("TYC2", "I/259/tyc2"), ("HD", "III/135A/catalog"), ("CD", "I/114/cd"), ("CPD", "I/108/cpd"),
        ("SAO", "I/131A/sao"), ("UCAC4", "I/322A/out"), ("TIC82", "IV/39/tic82"), ("GDR3", "I/355/gaiadr3"),
        ("WDS", "B/wds/wds"), ("INT4", "B/int4/int4"), ("SB9", "B/sb9/main"), ("MSC", "J/ApJS/235/6/table1"),
        ("VSX", "B/vsx/vsx"), ("GCVS", "B/gcvs/gcvs_cat"), ("PRSA22", "J/ApJS/258/16/tess-ebs"),
        ("DR3_VEB", "I/358/veb"), ("DR3_NSS", "I/357/tbooc"), ("DR3_NSS_SB1", "I/357/tbosb1"),
        ("ASASSN_VAR", "II/366/catv2021"), ("ELBADRY21", "J/MNRAS/506/2269/catalog"),
        ("EBLM_WASP", "J/A+A/605/A114,J/A+A/624/A68,J/A+A/626/A119,J/MNRAS/472/2975"),
        ("COMPACT_TRIPLES", "J/MNRAS/513/4341,J/MNRAS/517/2190,J/MNRAS/521/558,J/MNRAS/527/3995,J/A+A/670/A75,J/A+A/694/A100,J/ApJS/259/66,J/MNRAS/535/3668,J/ApJS/271/17"),
    ]
    out = {}
    for name, tic, sid, ra, dec in targets:
        print(f"\n  --- {name} (TIC {tic}, DR4 {sid}) ---")
        viz_hits = {}
        for cname, csrc in cats:
            try:
                p = {"-source": csrc, "-c": f"{ra} {dec}", "-c.rs": "15", "-out.sort": "_r", "-out.max": "5"}
                if cname == "TIC82":
                    p = {"-source": csrc, "TIC": str(tic), "-out": "TIC,HIP,TYC,UCAC4,2MASS,GAIA,Tmag,contratio,Teff,Rad,Mass,d"}
                elif cname in ("CD", "CPD"):
                    p["-c.rs"] = "45"
                df = vizier_tsv(p, timeout=20)
                if len(df) > 0:
                    viz_hits[cname] = df.to_dict(orient="records")
            except Exception as e:
                viz_hits[cname] = [{"err": str(e)}]

        # Sesame aliases (CDS + CfA!)
        sesame_ids = []
        sesame_raw = ""
        for ses_url in [
            f"https://vizier.cfa.harvard.edu/viz-bin/nph-sesame/-oI/SNV?TIC%20{tic}",
            f"https://cds.unistra.fr/cgi-bin/nph-sesame/-oI/SNV?TIC%20{tic}",
        ]:
            try:
                sr = S.get(ses_url, timeout=15)
                if sr.status_code == 200 and "%I " in sr.text:
                    sesame_raw = sr.text
                    sesame_ids = [ln[3:].strip() for ln in sr.text.splitlines() if ln.startswith("%I ")]
                    break
            except Exception:
                pass
        # Also query Sesame by TYC if TIC didn't list aliases
        if not sesame_ids and "TYC2" in viz_hits and viz_hits["TYC2"]:
            r0 = viz_hits["TYC2"][0]
            if "TYC1" in r0:
                tyc_q = f"TYC {r0['TYC1']}-{r0['TYC2']}-{r0['TYC3']}"
                try:
                    sr = S.get(f"https://vizier.cfa.harvard.edu/viz-bin/nph-sesame/-oI/SNV?{requests.utils.quote(tyc_q)}", timeout=15)
                    if "%I " in sr.text:
                        sesame_ids = [ln[3:].strip() for ln in sr.text.splitlines() if ln.startswith("%I ")]
                except Exception:
                    pass

        # All-VizieR 3" cone metadata check!
        all_viz_interesting = []
        try:
            r = S.get(VIZ, params={"-c": f"{ra} {dec}", "-c.rs": "3", "-out.max": "1", "-meta": "1"}, timeout=25)
            titles = [ln for ln in r.text.splitlines() if ln.startswith("#Title:")]
            all_viz_interesting = [t for t in titles if any(k in t.lower() for k in ["eclips", "triple", "binary", "binaries", "multiple", "tess", "planet", "eblm", "wasp", "variab", "orbit", "nss", "toi"])]
        except Exception as e:
            all_viz_interesting = [f"err: {e}"]

        # ExoFOP-TESS target page check (TOI/CTOI/notes!)
        exofop = {}
        try:
            er = S.get(f"https://exofop.ipac.caltech.edu/tess/target.php?id={tic}", timeout=20)
            txt = er.text
            exofop["status"] = er.status_code
            exofop["has_toi"] = bool(re.search(r"TOI\s+\d{3,5}", txt))
            exofop["toi_matches"] = sorted(set(re.findall(r"TOI[\s\-]*\d{3,5}(?:\.\d+)?", txt)))[:10]
            exofop["ctoi_matches"] = sorted(set(re.findall(r"CTOI[\s\-]*\d+", txt)))[:10]
            exofop["tce_mentioned"] = "TCE" in txt
        except Exception as e:
            exofop["err"] = str(e)

        # Build complete alias search terms!
        terms = [str(tic), sid]
        if "TIC82" in viz_hits and viz_hits["TIC82"]:
            t0 = viz_hits["TIC82"][0]
            for k, pfx in [("TYC", "TYC "), ("2MASS", "J"), ("GAIA", "")]:
                v = str(t0.get(k, "")).strip()
                if v:
                    if k == "TYC":
                        # Strip leading zeros in middle part: 6988-00542-1 -> TYC 6988-542-1
                        parts = v.split("-")
                        if len(parts) == 3:
                            terms.append(f"TYC {int(parts[0])}-{int(parts[1])}-{int(parts[2])}")
                    elif k == "2MASS":
                        terms.append(v)
                    elif v != sid:
                        terms.append(v)
        for aid in sesame_ids:
            cl = " ".join(aid.split())
            if any(cl.startswith(p) for p in ["HD ", "CD-", "CPD-", "TYC ", "SAO ", "HIP ", "UCAC4 ", "2MASS ", "WASP", "1SWASP"]):
                if cl not in terms:
                    terms.append(cl)
        if "CD" in viz_hits and viz_hits["CD"]:
            r0 = viz_hits["CD"][0]
            if "zone" in r0 and "num" in r0:
                terms.append(f"CD{r0['zone']} {r0['num']}")
        if "CPD" in viz_hits and viz_hits["CPD"]:
            r0 = viz_hits["CPD"][0]
            if "zone" in r0 and "num" in r0:
                terms.append(f"CPD{r0['zone']} {r0['num']}")
        terms = list(dict.fromkeys([t.strip() for t in terms if t.strip()]))

        # Live arXiv + Zenodo + Skydex check on ALL resolved terms!
        arxiv_hits, zenodo_hits = {}, {}
        ns = {"a": "http://www.w3.org/2005/Atom"}
        for term in terms:
            try:
                ar = S.get("https://export.arxiv.org/api/query", params={"search_query": f'all:"{term}"', "sortBy": "submittedDate", "sortOrder": "descending", "max_results": 5}, timeout=20)
                root = ET.fromstring(ar.text)
                ents = [{"id": e.find("a:id", ns).text, "date": e.find("a:published", ns).text[:10], "title": " ".join(e.find("a:title", ns).text.split())} for e in root.findall("a:entry", ns)]
                if ents:
                    arxiv_hits[term] = ents
            except Exception as e:
                arxiv_hits[term] = [{"err": str(e)}]
            try:
                zr = S.get("https://zenodo.org/api/records", params={"q": f'"{term}"', "size": 5}, timeout=20)
                zh = [{"id": h.get("id"), "title": h.get("metadata", {}).get("title")} for h in zr.json().get("hits", {}).get("hits", [])]
                if zh:
                    zenodo_hits[term] = zh
            except Exception as e:
                zenodo_hits[term] = [{"err": str(e)}]

        print(f"    VizieR hits: {list(viz_hits.keys())}")
        for kshow in ["TYC2", "CD", "CPD", "HD", "TIC82", "WDS", "SB9", "MSC", "VSX", "PRSA22", "DR3_VEB", "DR3_NSS", "DR3_NSS_SB1", "EBLM_WASP", "COMPACT_TRIPLES", "ELBADRY21"]:
            if kshow in viz_hits:
                print(f"      {kshow}: {viz_hits[kshow][:2]}")
        print(f"    Sesame aliases ({len(sesame_ids)}): {sesame_ids[:12]}")
        print(f"    ExoFOP-TESS: {exofop}")
        print(f"    All-VizieR 3\" interesting titles ({len(all_viz_interesting)}): {all_viz_interesting[:12]}")
        print(f"    Search terms ({len(terms)}): {terms}")
        print(f"    arXiv hits: {arxiv_hits} | Zenodo hits: {zenodo_hits}")

        out[name] = {
            "vizier_hits": viz_hits,
            "sesame_ids": sesame_ids,
            "exofop": exofop,
            "all_vizier_interesting": all_viz_interesting,
            "terms_searched": terms,
            "arxiv_hits": arxiv_hits,
            "zenodo_hits": zenodo_hits,
        }

    # Check Skydex llms.txt & GitHub PRs across all terms of both targets!
    all_terms = out["TIC_34040424"]["terms_searched"] + out["TIC_415469752"]["terms_searched"]
    skydex = {}
    try:
        r = S.get("https://skydex.org/llms.txt", timeout=20)
        skydex["llms_len"] = len(r.text)
        skydex["llms_matches"] = [t for t in all_terms if t.lower() in r.text.lower()]
    except Exception as e:
        skydex["llms_err"] = str(e)
    try:
        r = S.get("https://api.github.com/repos/macrogrants/skydex/pulls", params={"state": "all", "per_page": 35}, timeout=20)
        prs = r.json() if r.status_code == 200 else []
        skydex["n_prs"] = len(prs)
        skydex["pr_matches"] = [{"num": p.get("number"), "title": p.get("title"), "m": [t for t in all_terms if t.lower() in f"{p.get('title','')} {p.get('body','')}".lower()]} for p in prs if any(t.lower() in f"{p.get('title','')} {p.get('body','')}".lower() for t in all_terms)]
    except Exception as e:
        skydex["gh_err"] = str(e)
    print(f"\n  Skydex live check: {skydex}")
    out["skydex"] = skydex
    return out


def main():
    t0 = time.time()
    res = {
        "sorted_neighbors": audit_sorted_neighbors(),
        "aliases_and_antiscoop": audit_aliases_and_5layer_antiscoop(),
        "elapsed_s": round(time.time() - t0, 1),
    }
    (OUT / "rt10a_2_live_audit.json").write_text(json.dumps(res, indent=2, default=str))
    print(f"\nSaved rt10a_2_live_audit.json in {res['elapsed_s']}s")


if __name__ == "__main__":
    main()
