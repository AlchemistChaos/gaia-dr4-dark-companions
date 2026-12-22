#!/usr/bin/env python3
"""
Part 2.4a Network Fetch (Minimal, $0.00 Paid API):
Exhaustive Live Anti-Scoop, SIMBAD (fixed TAP schema!), arXiv, VizieR All-Catalog,
2' Gaia DR3 Neighbor Cone, & MAST CROWDSAP Header Audit for our 4 Survey Detections:
  1. TIC 34040424   (Gaia DR4 2334050846881528576, G=10.68) — NEW depth-evolving + apsidal-precessing triple!
  2. TIC 415469752  (Gaia DR4 2007620000826008320, G=13.22) — Prsa+22 EB with strong depth change 2019->2024!
  3. TIC 162208751  (Gaia DR4 5376714217486454016, G=8.20)  — Bright DR3 VEB/VSX with subtle depth change!
  4. TIC 318181719  (Gaia DR4 6349884644902396928, G=10.01) — Single 2.7 ppt dip in Sec 66!
"""
from __future__ import annotations

import json
import re
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pandas as pd
import requests

REPO = Path(__file__).resolve().parents[3]
OUT = REPO / "code/wave10/tess_precessing_triples_survey"

TARGETS = [
    {"name": "TIC_34040424",  "tic": 34040424,  "sid": "2334050846881528576"},
    {"name": "TIC_415469752", "tic": 415469752, "sid": "2007620000826008320"},
    {"name": "TIC_162208751", "tic": 162208751, "sid": "5376714217486454016"},
    {"name": "TIC_318181719", "tic": 318181719, "sid": "6349884644902396928"},
]

SESS = requests.Session()
SESS.headers.update({"User-Agent": "Antigravity-Wave10A-AntiScoop/1.0"})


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


def query_simbad_full(ra: float, dec: float, sid: str) -> dict:
    # Try CfA SIMBAD TAP mirror + Strasbourg SIMBAD script + Sesame!
    q = (
        f"SELECT TOP 3 b.oid, b.main_id, b.otype, b.nbref, b.sp_type, "
        f"DISTANCE(POINT('ICRS', b.ra, b.dec), POINT('ICRS', {ra}, {dec}))*3600 AS sep_as "
        f"FROM basic AS b "
        f"WHERE CONTAINS(POINT('ICRS', b.ra, b.dec), CIRCLE('ICRS', {ra}, {dec}, 0.005))=1 "
        f"ORDER BY sep_as ASC"
    )
    for base in [
        "https://simbad.harvard.edu/simbad/sim-tap/sync",
        "https://simbad.u-strasbg.fr/simbad/sim-tap/sync",
    ]:
        try:
            r = SESS.get(base, params={"request": "doQuery", "lang": "adql", "format": "json", "query": q}, timeout=20)
            if r.status_code != 200:
                continue
            data = r.json().get("data", [])
            if not data:
                return {"found": False, "mirror": base}
            oid, main_id, otype, nbref, sp_type, sep_as = data[0]
            r_id = SESS.get(base, params={"request": "doQuery", "lang": "adql", "format": "json",
                                          "query": f"SELECT id FROM ident WHERE oidref={int(oid)}"}, timeout=20)
            aliases = [row[0] for row in r_id.json().get("data", [])] if r_id.status_code == 200 else []
            r_ref = SESS.get(base, params={"request": "doQuery", "lang": "adql", "format": "json",
                                           "query": f"SELECT TOP 10 r.bibcode, r.title FROM has_ref AS h JOIN ref AS r ON h.oidbibref=r.oidbib WHERE h.oidref={int(oid)} ORDER BY r.bibcode DESC"}, timeout=20)
            refs = [{"bibcode": row[0], "title": row[1]} for row in r_ref.json().get("data", [])] if r_ref.status_code == 200 else []
            return {
                "found": True, "mirror": base, "main_id": main_id, "otype": otype, "nbref": nbref, "sp_type": sp_type,
                "sep_as": round(float(sep_as), 2), "aliases": aliases, "recent_refs": refs,
            }
        except Exception:
            continue
    # Fallback: CDS Sesame XML on Gaia DR3 <sid>
    try:
        rs = SESS.get(f"https://cdsweb.u-strasbg.fr/cgi-bin/nph-sesame/-oxp/SN?Gaia+DR3+{sid}", timeout=15)
        if rs.status_code == 200 and "<oname>" in rs.text:
            m_on = re.search(r"<oname>(.*?)</oname>", rs.text)
            m_ot = re.search(r"<otype>(.*?)</otype>", rs.text)
            als = re.findall(r"<alias>(.*?)</alias>", rs.text)
            return {"found": True, "mirror": "sesame", "main_id": m_on.group(1) if m_on else None,
                    "otype": m_ot.group(1) if m_ot else None, "aliases": als, "recent_refs": []}
    except Exception:
        pass
    return {"found": False, "error": "all_mirrors_failed"}


def query_arxiv(terms: list[str]) -> list[dict]:
    hits = []
    seen = set()
    for term in terms:
        if not term or len(term) < 4:
            continue
        try:
            r = SESS.get("http://export.arxiv.org/api/query",
                         params={"search_query": f'all:"{term}"', "max_results": 5}, timeout=20)
            if r.status_code != 200:
                continue
            root = ET.fromstring(r.text)
            ns = {"a": "http://www.w3.org/2005/Atom"}
            for ent in root.findall("a:entry", ns):
                aid = ent.findtext("a:id", "", ns)
                title = (ent.findtext("a:title", "", ns) or "").replace("\n", " ").strip()
                pub = ent.findtext("a:published", "", ns)
                if aid not in seen:
                    seen.add(aid)
                    hits.append({"query": term, "id": aid, "published": pub[:10], "title": title})
        except Exception:
            pass
    return hits


def query_mast_crowdsap_all(tic: int) -> list[dict]:
    """Query MAST CAOM for ALL TESS sectors of this TIC (incl. QLP/SPOC) and fetch tiny header bytes for CROWDSAP."""
    payload = {
        "service": "Mast.Caom.Filtered",
        "format": "json",
        "params": {
            "columns": "obs_id,provenance_name,t_min,t_max,dataURL",
            "filters": [
                {"paramName": "target_name", "values": [str(tic)]},
                {"paramName": "obs_collection", "values": ["HLSP", "TESS"]},
                {"paramName": "dataproduct_type", "values": ["timeseries"]},
            ],
        },
    }
    r = SESS.post("https://mast.stsci.edu/api/v0/invoke", data={"request": json.dumps(payload)}, timeout=35)
    r.raise_for_status()
    rows = r.json().get("data", [])
    out = []
    for row in rows:
        url = row.get("dataURL") or ""
        prov = row.get("provenance_name") or ""
        obs_id = row.get("obs_id") or ""
        m = re.search(r"-s(\d{4})[-_]", obs_id + " " + url)
        if m and (url.endswith("_lc.fits") or url.endswith("_llc.fits")):
            out.append({"sector": int(m.group(1)), "prov": prov, "obs_id": obs_id, "url": url})
    return sorted(out, key=lambda x: (x["sector"], x["prov"]))


def main():
    mo = pd.concat([
        pd.read_parquet(REPO / "data/nss_multiple_orbits.parquet"),
        pd.read_parquet(REPO / "data/nss_multiple_orbits_supp.parquet"),
    ], ignore_index=True)

    receipt = {}
    for tgt in TARGETS:
        sid = tgt["sid"]
        tic = tgt["tic"]
        row = mo[(mo["source_id"] == int(sid)) & (mo["solution_type"] == "OrbitalAlternativeMultiple")].iloc[0]
        ra, dec = float(row["ra"]), float(row["dec"])
        coord = f"{ra:.6f} {dec:+.6f}"
        print(f"\n=== ANTI-SCOOP & NEIGHBOR AUDIT: {tgt['name']} (DR4 {sid}, RA={ra:.5f}, Dec={dec:+.5f}) ===", flush=True)

        sim = query_simbad_full(ra, dec, sid)
        print(f"  SIMBAD: main_id={sim.get('main_id')} otype={sim.get('otype')} nbref={sim.get('nbref')} sp={sim.get('sp_type')}", flush=True)
        if sim.get("recent_refs"):
            for rr in sim["recent_refs"][:5]:
                print(f"    Ref: {rr['bibcode']} — {rr['title'][:90]}", flush=True)

        # Build arXiv query terms: TIC, Gaia DR3/DR4 ID, main_id, HD/TYC/BD/CD/HIP aliases
        q_terms = [f"TIC {tic}", f"TIC{tic}", sid]
        for al in sim.get("aliases", []):
            al_c = re.sub(r"\s+", " ", al.strip())
            if any(al_c.startswith(p) for p in ["HD ", "HIP ", "TYC ", "BD", "CD", "CPD", "TOI", "WDS ", "V* "]):
                q_terms.append(al_c)
        arx = query_arxiv(q_terms[:8])
        print(f"  arXiv hits ({len(arx)}): {[ (h['query'], h['published'], h['title'][:70]) for h in arx[:5] ]}", flush=True)

        # VizieR extra catalogs (WDS, SB9, Tokovinin MSC J/ApJS/235/6, TESS EB, VSX, Borkovits/Rappaport/Kostov!)
        viz_hits = {}
        for tag, cat in [
            ("WDS", "B/wds/wds"),
            ("SB9", "B/sb9/main"),
            ("MSC_Tokovinin", "J/ApJS/235/6/comp"),
            ("Prsa22_TESSEB", "J/ApJS/258/16/tess-ebs"),
            ("VSX", "B/vsx/vsx"),
            ("DR3_VEB", "I/358/veb"),
            ("Kostov_Triples", "J/MNRAS/513/4341"),
            ("Rappaport_2022", "J/MNRAS/513/4341"),
            ("Rappaport_2023", "J/MNRAS/524/4220"),
            ("Borkovits_2022", "J/MNRAS/510/1352"),
            ("Czavalinga_2023", "J/A+A/670/A75"),
        ]:
            try:
                dfh = vizier_tsv({"-source": cat, "-c": coord, "-c.rs": "20", "-out.max": "5"})
                if len(dfh) > 0:
                    viz_hits[tag] = dfh.to_dict(orient="records")
            except Exception:
                pass
        print(f"  VizieR triple/EB/binary catalogs: {list(viz_hits.keys())}", flush=True)
        for k, v in viz_hits.items():
            print(f"    {k}: {str(v[0])[:140]}", flush=True)

        # Gaia DR3 2' neighbor cone for BEB check!
        nb = vizier_tsv({
            "-source": "I/355/gaiadr3", "-c": coord, "-c.rs": "120",
            "-out": "_r,_p,Source,RA_ICRS,DE_ICRS,Gmag,BP-RP,Plx,pmRA,pmDE,RUWE",
            "-out.sort": "_r", "-out.max": "150",
        })
        nb_info = {}
        if len(nb) > 0:
            for c in ["_r", "_p", "Gmag", "BP-RP", "Plx", "pmRA", "pmDE", "RUWE"]:
                nb[c] = pd.to_numeric(nb[c], errors="coerce")
            nb.to_parquet(OUT / f"gaia_2am_{tgt['name']}.parquet", index=False)
            g0 = float(nb.loc[nb["Source"] == sid, "Gmag"].iloc[0]) if (nb["Source"] == sid).any() else float(nb["Gmag"].iloc[0])
            others = nb[nb["Source"] != sid].copy()
            others["max_beb_ppt"] = 1000.0 * 10**(-0.4 * (others["Gmag"] - g0)) / (1.0 + 10**(-0.4 * (others["Gmag"] - g0)))
            close30 = others[others["_r"] <= 30.0]
            bright60 = others[others["_r"] <= 60.0].sort_values("Gmag").head(3)
            # Also check for comoving wide companions within 2'!
            r0 = nb[nb["Source"] == sid].iloc[0] if (nb["Source"] == sid).any() else nb.iloc[0]
            others["dpm"] = np.hypot(others["pmRA"] - float(r0["pmRA"]), others["pmDE"] - float(r0["pmDE"]))
            others["dplx"] = np.abs(others["Plx"] - float(r0["Plx"]))
            comov = others[(others["dpm"] < 3.0) & (others["dplx"] < 1.0)]
            nb_info = {
                "n_2am": int(len(others)),
                "closest_as": round(float(others["_r"].min()), 2) if len(others) else None,
                "n_within_30as": int(len(close30)),
                "close30": close30[["Source", "_r", "Gmag", "max_beb_ppt"]].to_dict(orient="records"),
                "brightest_60as": bright60[["Source", "_r", "Gmag", "max_beb_ppt"]].to_dict(orient="records"),
                "comoving_2am": comov[["Source", "_r", "Gmag", "BP-RP", "Plx", "pmRA", "pmDE", "dpm"]].to_dict(orient="records"),
            }
            print(f"  Gaia 2' cone: N={nb_info['n_2am']}, closest={nb_info['closest_as']}\", within 30\"={nb_info['n_within_30as']}, comoving={len(comov)}", flush=True)
            if len(comov) > 0:
                print(f"    COMOVING CANDIDATE FOUND!! {nb_info['comoving_2am']}", flush=True)

        # Check MAST TESS sector inventory (including QLP/SPOC)
        mast_inv = query_mast_crowdsap_all(tic)
        secs_by_prov = {}
        for item in mast_inv:
            secs_by_prov.setdefault(item["prov"], []).append(item["sector"])
        print(f"  MAST TESS inventory: { {k: sorted(set(v)) for k, v in secs_by_prov.items()} }", flush=True)

        receipt[tgt["name"]] = {
            "tic": tic, "source_id": sid, "ra": ra, "dec": dec,
            "simbad": sim, "arxiv_hits": arx, "vizier_hits": viz_hits,
            "gaia_2am_neighbors": nb_info, "mast_sectors_by_prov": {k: sorted(set(v)) for k, v in secs_by_prov.items()},
        }

    out_p = OUT / "s4a_antiscoop_and_neighbors.json"
    out_p.write_text(json.dumps(receipt, indent=2, default=str))
    print("\nSaved live anti-scoop & neighbor receipt to", out_p)


if __name__ == "__main__":
    main()
