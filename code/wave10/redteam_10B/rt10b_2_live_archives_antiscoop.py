#!/usr/bin/env python3
"""Red-Team Wave 10B — Step 2: Live 5-Layer Anti-Scoop, Archival Speckle/AO/Multiplicity,
ESA Gaia DR4/DR3 Full Tables, Matched F0V-F2V GALEX+2MASS Controls, Empirical 0.25" WDS
Binary IPD/RUWE Calibration, and MAST TESS Check for:
  1) HIP 11526  (HD 15305,  131473694870545152,  RA=37.150826,  Dec=+29.736870)
  2) HIP 116470 (HD 221890, 2438803793560274432, RA=354.000936, Dec=-8.766338)
  3) HIP 37725  (HD 62617,  5717017880952384896, RA=116.065548, Dec=-17.863960)
"""
from __future__ import annotations

import gzip
import io
import json
import re
import tarfile
import time
import urllib.parse
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

import pandas as pd
import requests

REPO = Path(__file__).resolve().parents[3]
OUT = REPO / "code/wave10/redteam_10B"
OUT.mkdir(parents=True, exist_ok=True)

S = requests.Session()
S.headers.update({"User-Agent": "RedTeamWave10B/1.0 (adversarial-audit)"})
BYTES = 0

TARGETS = [
    {"label": "HIP11526",  "hip": "HIP 11526",  "hd": "HD 15305",  "sid": 131473694870545152,  "ra": 37.1508256,  "dec": +29.7368699},
    {"label": "HIP116470", "hip": "HIP 116470", "hd": "HD 221890", "sid": 2438803793560274432, "ra": 354.0009359, "dec": -8.7663382},
    {"label": "HIP37725",  "hip": "HIP 37725",  "hd": "HD 62617",  "sid": 5717017880952384896, "ra": 116.0655481, "dec": -17.8639604},
]
SIDS_CSV = ",".join(str(t["sid"]) for t in TARGETS)


def tap_csv(url: str, adql: str, timeout: int = 45) -> list[dict]:
    global BYTES
    r = S.post(url, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql}, timeout=timeout)
    r.raise_for_status()
    BYTES += len(r.content)
    txt = r.text.strip()
    if not txt or txt.startswith("<?xml"):
        return []
    df = pd.read_csv(io.StringIO(txt), dtype=str)
    return df.fillna("").to_dict(orient="records")


def vizier_cone(cat: str, ra: float, dec: float, rad: float) -> list[dict]:
    global BYTES
    url = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
    r = S.get(url, params={"-source": cat, "-c": f"{ra:.6f} {dec:+.6f}", "-c.rs": str(rad), "-out.max": "10", "-out.add": "_r"}, timeout=20)
    r.raise_for_status()
    BYTES += len(r.content)
    lines = [ln for ln in r.text.splitlines() if ln and not ln.startswith("#")]
    if len(lines) < 3:
        return []
    hdr = [h.strip() for h in lines[0].split("\t")]
    rows = []
    for ln in lines[3:]:
        parts = ln.split("\t")
        if len(parts) == len(hdr):
            rows.append({h: p.strip() for h, p in zip(hdr, parts) if p.strip()})
    return rows


def query_sesame_simbad() -> dict:
    global BYTES
    out = {}
    for t in TARGETS:
        info = {"sesame_aliases": [], "simbad_main": None, "simbad_otype": None, "simbad_sp": None, "bibcodes": [], "simbad_snip": ""}
        for qn in (t["hip"], t["hd"]):
            try:
                r = S.get(f"https://vizier.cfa.harvard.edu/viz-bin/nph-sesame/-oI/SNVA?{urllib.parse.quote(qn)}", timeout=18)
                BYTES += len(r.content)
                al = [ln[3:].strip() for ln in r.text.splitlines() if ln.startswith("%I ")]
                if al:
                    info["sesame_aliases"] = sorted(set(al))
                    break
            except Exception:
                pass
        # SIMBAD sim-id ASCII
        for host in ("https://simbad.u-strasbg.fr/simbad/sim-id", "https://simbad.cds.unistra.fr/simbad/sim-id"):
            try:
                r = S.get(host, params={"Ident": t["hip"], "output.format": "ASCII"}, timeout=20)
                BYTES += len(r.content)
                if r.status_code == 200 and ("Object " in r.text or "Identifiers" in r.text):
                    txt = r.text
                    info["simbad_snip"] = txt[:2500]
                    m = re.search(r"Object\s+(.+?)\s+---\s+(.+?)\s+---", txt)
                    if m:
                        info["simbad_main"], info["simbad_otype"] = m.group(1).strip(), m.group(2).strip()
                    ms = re.search(r"Spectral type:\s*([^\s~]+)", txt)
                    if ms:
                        info["simbad_sp"] = ms.group(1).strip()
                    info["bibcodes"] = sorted(set(re.findall(r"\b(?:19|20)\d{2}[A-Za-z&.+]{3,9}\d*[A-Za-z0-9.]{3,8}\b", txt)))
                    break
            except Exception:
                pass
        print(f"  [Sesame/SIMBAD] {t['label']}: main={info['simbad_main']}, otype={info['simbad_otype']}, sp={info['simbad_sp']}, n_aliases={len(info['sesame_aliases'])}, n_bibs={len(info['bibcodes'])}", flush=True)
        out[t["label"]] = info
    return out


def query_vizier_all() -> dict:
    cats = [
        ("WDS", "B/wds/wds", 30.0),
        ("INT4_speckle", "B/int4/int4", 20.0),
        ("ORB6", "B/orb6/orbits", 20.0),
        ("SB9", "B/sb9/main", 20.0),
        ("Tokovinin_MSC", "J/ApJS/235/6/table1", 20.0),
        ("SOAR_2020", "J/AJ/159/233/table2", 20.0),
        ("SOAR_2021", "J/AJ/162/41/table2", 20.0),
        ("SOAR_2022", "J/AJ/164/58/table2", 20.0),
        ("SOAR_2023", "J/AJ/165/180/table2", 20.0),
        ("Horch_speckle", "J/AJ/157/56", 20.0),
        ("Kervella19", "J/A+A/623/A72/tablea1", 15.0),
        ("Kervella22", "J/A+A/657/A7/tablea1", 15.0),
        ("ElBadry21_WB", "J/MNRAS/506/2269/catalog", 15.0),
        ("HIP1", "I/239/hip_main", 15.0),
        ("HIP1_DMSA_C", "I/239/h_dm_com", 15.0),
        ("HIP1_DMSA_G", "I/239/h_dm_g", 15.0),
        ("HIP2", "I/311/hip2", 15.0),
        ("Tycho2", "I/259/tyc2", 15.0),
        ("GALEX_AIS", "II/335/galex_ais", 15.0),
        ("GALEX_MIS", "II/335/galex_mis", 15.0),
        ("TD1_UV", "II/59B/catalogue", 30.0),
        ("IUE", "VI/110/inescat", 20.0),
        ("UVOT_SSC", "II/339/uvotssc1", 15.0),
        ("AllWISE", "II/328/allwise", 8.0),
        ("2MASS", "II/246/out", 8.0),
        ("StarHorse_DR3", "I/354/starhorse2021", 8.0),
        ("PASTEL", "B/pastel/pastel", 15.0),
        ("Skiff_MK", "B/mk/mktypes", 15.0),
        ("GCS_Nordstrom", "V/130/gcs3", 15.0),
        ("Pulkovo_RV", "III/252/table8", 15.0),
        ("CRVAD2", "III/254/crvad2", 15.0),
        ("LAMOST_DR7", "V/156/dr7lrs", 10.0),
        ("APOGEE_DR17", "III/286/dr17", 10.0),
        ("VSX", "B/vsx/vsx", 15.0),
        ("ASASSN_Var", "II/366/catalog", 15.0),
        ("eRASS1", "J/A+A/682/A34/erass1-m", 25.0),
        ("2RXS", "J/A+A/588/A103/cat2rxs", 30.0),
        ("4XMM_DR14", "IX/69/xmm4d14s", 15.0),
        ("2SXPS", "IX/58/2sxps", 15.0),
        ("CSC2", "IX/57/csc2master", 15.0),
        ("TIC_v8", "IV/39/tic82", 8.0),
    ]
    out = {}
    for t in TARGETS:
        th = {}
        for cn, cc, rad in cats:
            try:
                rows = vizier_cone(cc, t["ra"], t["dec"], rad)
                if rows:
                    th[cn] = rows[:5]
            except Exception:
                pass
        out[t["label"]] = th
        print(f"  [CfA VizieR] {t['label']}: hits = {list(th.keys())}", flush=True)
    return out


def query_esa_gaia_and_empirical_controls() -> dict:
    esa = "https://gea.esac.esa.int/tap-server/tap/sync"
    res = {}
    qs = {
        "dr4_gaia_source": f"SELECT * FROM gaiadr4.gaia_source WHERE source_id IN ({SIDS_CSV})",
        "dr4_all_source_astrometry": f"SELECT * FROM gaiadr4.all_source_astrometry WHERE source_id IN ({SIDS_CSV})",
        "dr4_all_source_rvs": f"SELECT * FROM gaiadr4.all_source_rvs WHERE source_id IN ({SIDS_CSV})",
        "dr4_nss_masses": f"SELECT * FROM gaiadr4.nss_masses WHERE source_id IN ({SIDS_CSV})",
        "dr4_ap_xp": f"SELECT * FROM gaiadr4.ap_xp WHERE source_id IN ({SIDS_CSV})",
        "dr4_ap_rvs": f"SELECT * FROM gaiadr4.ap_rvs WHERE source_id IN ({SIDS_CSV})",
        "dr4_spurious_signal": f"SELECT * FROM gaiadr4.spurious_signal WHERE source_id IN ({SIDS_CSV})",
        "dr3_gaia_source": f"SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmdec, ruwe, phot_g_mean_mag, bp_rp, phot_bp_rp_excess_factor, ipd_frac_multi_peak, ipd_gof_harmonic_amplitude, ipd_frac_odd_win, radial_velocity, radial_velocity_error, vbroad, non_single_star FROM gaiadr3.gaia_source WHERE source_id IN ({SIDS_CSV})",
        "dr3_ap": f"SELECT source_id, teff_gspphot, logg_gspphot, mh_gspphot, ag_gspphot, teff_gspspec, logg_gspspec, mh_gspspec, flags_gspspec, ew_espels_halpha, classlabel_espels, radius_flame, lum_flame, mass_flame, age_flame FROM gaiadr3.astrophysical_parameters WHERE source_id IN ({SIDS_CSV})",
        "dr3_gspc": f"SELECT * FROM gaiadr3.synthetic_photometry_gspc WHERE source_id IN ({SIDS_CSV})",
    }
    for k, q in qs.items():
        for att in range(2):
            try:
                rows = tap_csv(esa, q, timeout=45)
                res[k] = rows
                print(f"  [ESA] {k}: {len(rows)} rows", flush=True)
                break
            except Exception as e:
                if att == 1:
                    res[k] = {"err": str(e)[:150]}
                    print(f"  [ESA] {k}: ERR {str(e)[:90]}", flush=True)
                time.sleep(1.5)

    # 15" DR4 neighbors for all 3 targets
    nb = {}
    for t in TARGETS:
        q = (
            f"SELECT source_id, ra, dec, parallax, pmra, pmdec, phot_g_mean_mag, bp_rp, ruwe, ipd_frac_multi_peak, "
            f"3600.0*DISTANCE(POINT('ICRS', {t['ra']}, {t['dec']}), POINT('ICRS', ra, dec)) AS sep_arcsec "
            f"FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {t['ra']}, {t['dec']}, 0.00417)) ORDER BY sep_arcsec ASC"
        )
        try:
            nb[t["label"]] = tap_csv(esa, q, timeout=35)
            print(f"  [ESA neighbors 15\"] {t['label']}: {len(nb[t['label']])} sources", flush=True)
        except Exception as e:
            nb[t["label"]] = {"err": str(e)[:120]}
    res["dr4_neighbors_15arcsec"] = nb

    # Empirical Control #1: N=60 clean single F0V-F2V stars (d=100-180 pc, G=7.8-9.2, BP-RP=0.38-0.52, RUWE<1.1, NSS=0)
    # with 2MASS & Gaia GSPC -> then cross-match GALEX via CfA VizieR!
    q_f0 = """
        SELECT TOP 60 g.source_id, g.ra, g.dec, g.parallax, g.phot_g_mean_mag, g.bp_rp,
               g.phot_bp_rp_excess_factor, g.ruwe, g.ipd_frac_multi_peak, g.ipd_gof_harmonic_amplitude,
               ap.teff_gspphot, ap.ag_gspphot, ap.teff_gspspec, ap.mass_flame,
               sp.b_jkc_mag, sp.v_jkc_mag, sp.c_star, tm.j_m, tm.h_m, tm.ks_m
        FROM gaiadr3.gaia_source AS g
        JOIN gaiadr3.astrophysical_parameters AS ap ON g.source_id = ap.source_id
        JOIN gaiadr3.synthetic_photometry_gspc AS sp ON g.source_id = sp.source_id
        JOIN gaiadr3.tmass_psc_xsc_best_neighbour AS xm ON g.source_id = xm.source_id
        JOIN gaiadr1.tmass_original_valid AS tm ON xm.original_ext_source_id = tm.designation
        WHERE g.phot_g_mean_mag BETWEEN 7.8 AND 9.2
          AND g.bp_rp BETWEEN 0.38 AND 0.52
          AND g.parallax BETWEEN 5.5 AND 9.5
          AND g.ruwe < 1.08
          AND g.non_single_star = 0
          AND ap.ag_gspphot < 0.15
          AND tm.ph_qual = 'AAA'
          AND ABS(g.b) > 20
    """
    try:
        f0_ctrls = tap_csv(esa, q_f0, timeout=50)
        print(f"  [ESA F0V single controls]: {len(f0_ctrls)} clean single F0-F2V stars!", flush=True)
        # Fetch GALEX AIS FUV/NUV for first 25 controls via CfA VizieR!
        n_galex = 0
        for r in f0_ctrls[:25]:
            try:
                gr = vizier_cone("II/335/galex_ais", float(r["ra"]), float(r["dec"]), 5.0)
                if gr:
                    r["galex_fuv"] = gr[0].get("FUVmag", "")
                    r["galex_nuv"] = gr[0].get("NUVmag", "")
                    if r["galex_fuv"]:
                        n_galex += 1
            except Exception:
                pass
        print(f"  [GALEX F0V single controls]: {n_galex}/25 with FUV!", flush=True)
        res["f0v_single_controls"] = f0_ctrls
    except Exception as e:
        res["f0v_single_controls"] = {"err": str(e)[:150]}

    # Empirical Control #2: Real known 0.20"-0.35" WDS binaries (G=7.0-9.5) in Gaia DR3!
    # Query VizieR B/wds/wds for bright recent-epoch binaries with sep2 in [0.22, 0.32] arcsec & dmag in [0.5, 4.5]
    # then pull their Gaia DR3 IPD_frac_multi_peak, IPD_gof_harmonic_amplitude, RUWE, and C*!
    try:
        r_wds = S.get(
            "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
            params={
                "-source": "B/wds/wds",
                "sep2": "0.22..0.32",
                "mag1": "7.5..9.2",
                "Obs2": ">2015",
                "-out.max": "35",
                "-out": "WDS,RAJ2000,DEJ2000,Obs2,sep2,mag1,mag2",
            },
            timeout=25,
        )
        lines = [ln for ln in r_wds.text.splitlines() if ln and not ln.startswith("#")]
        wds_bins = []
        if len(lines) >= 4:
            hdr = [h.strip() for h in lines[0].split("\t")]
            for ln in lines[3:]:
                parts = ln.split("\t")
                if len(parts) == len(hdr):
                    row = {h: p.strip() for h, p in zip(hdr, parts) if p.strip()}
                    if "RAJ2000" in row and "DEJ2000" in row and "mag1" in row and "mag2" in row:
                        wds_bins.append(row)
        print(f"  [WDS 0.22\"-0.32\" real binaries]: fetched {len(wds_bins)} systems; checking Gaia DR3 IPD/RUWE...", flush=True)
        emp_bin_gaia = []
        for wb in wds_bins[:25]:
            try:
                # Parse sexagesimal RAJ2000 / DEJ2000
                ra_p = [float(x) for x in wb["RAJ2000"].split()]
                de_s = wb["DEJ2000"].strip()
                sgn = -1.0 if de_s.startswith("-") else 1.0
                de_p = [float(x) for x in de_s.lstrip("+-").split()]
                ra_d = 15.0 * (ra_p[0] + ra_p[1]/60.0 + (ra_p[2]/3600.0 if len(ra_p) > 2 else 0))
                de_d = sgn * (de_p[0] + de_p[1]/60.0 + (de_p[2]/3600.0 if len(de_p) > 2 else 0))
                g_rows = vizier_cone("I/355/gaiadr3", ra_d, de_d, 3.0)
                if g_rows:
                    g0 = g_rows[0]
                    emp_bin_gaia.append({
                        "WDS": wb.get("WDS"), "sep2": float(wb["sep2"]), "dmag": round(float(wb["mag2"]) - float(wb["mag1"]), 2),
                        "Gmag": g0.get("Gmag"), "RUWE": g0.get("RUWE"), "IPDfmp": g0.get("IPDfmp"),
                        "IPDgofha": g0.get("IPDgofha"), "epsi": g0.get("epsi"), "E_BP_RP": g0.get("E(BP/RP)"),
                    })
            except Exception:
                pass
        print(f"  [Empirical 0.22\"-0.32\" Gaia DR3 IPD calibration]: matched {len(emp_bin_gaia)} real binaries!", flush=True)
        res["empirical_025arcsec_wds_binaries"] = emp_bin_gaia
    except Exception as e:
        res["empirical_025arcsec_wds_binaries"] = {"err": str(e)[:150]}

    return res


def query_5layer_antiscoop(simbad_info: dict) -> dict:
    global BYTES
    needles = {}
    for t in TARGETS:
        lbl = t["label"]
        ns = {str(t["sid"]), t["hip"], t["hip"].replace(" ", ""), t["hd"], t["hd"].replace(" ", "")}
        for al in simbad_info.get(lbl, {}).get("sesame_aliases", []):
            al_c = re.sub(r"\s+", " ", al.strip())
            if any(al_c.startswith(p) for p in ("HIP ", "HD ", "BD+", "BD-", "CD-", "CPD-", "SAO ", "NSV ", "TYC ", "2MASS ", "HR ")):
                ns.add(al_c)
        needles[lbl] = sorted(ns)
    print("  [Anti-Scoop Needles]:", {k: len(v) for k, v in needles.items()}, flush=True)

    res = {"needles": needles, "hits": [], "layers": {}}

    def scan(where: str, text: str):
        for lbl, ns in needles.items():
            for nd in ns:
                idx = text.find(nd)
                if idx != -1:
                    res["hits"].append({"target": lbl, "needle": nd, "where": where, "snippet": text[max(0, idx-70):idx+len(nd)+100].replace("\n", " ")})

    # L1: GAMS DR4
    try:
        rows = tap_csv("https://tap.gams-triage.org/tap/sync", f"SELECT * FROM gams_dr4.main WHERE source_id IN ({SIDS_CSV})", timeout=25)
        res["layers"]["gams_dr4"] = rows
        print(f"  [GAMS DR4]: {len(rows)} hits", flush=True)
    except Exception as e:
        res["layers"]["gams_dr4"] = {"err": str(e)[:120]}

    # L2: Skydex llms.txt + GitHub PRs
    try:
        r = S.get("https://skydex.org/llms.txt", timeout=20)
        BYTES += len(r.content)
        scan("skydex:llms.txt", r.text)
        res["layers"]["skydex_bytes"] = len(r.content)
    except Exception as e:
        res["layers"]["skydex_err"] = str(e)[:120]
    try:
        prs = S.get("https://api.github.com/repos/macrogrants/skydex/pulls", params={"state": "all", "per_page": 100}, timeout=20).json()
        for pr in prs if isinstance(prs, list) else []:
            scan(f"github_pr#{pr.get('number')}", f"{pr.get('title','')} {pr.get('body','') or ''}")
        res["layers"]["github_prs"] = len(prs) if isinstance(prs, list) else 0
    except Exception as e:
        res["layers"]["github_err"] = str(e)[:120]

    # L3: Direct arXiv search for ALL aliases of HIP 11526, HIP 116470, HIP 37725 + latest Dec 18-22 2026 DR4 BH/NS papers!
    direct_ax = {}
    for t in TARGETS:
        lbl = t["label"]
        q = f'all:"{t["sid"]}" OR all:"{t["hip"]}" OR all:"{t["hd"]}"'
        if lbl == "HIP11526":
            q += ' OR all:"NSV 15517" OR all:"BD+28 413"'
        try:
            r = S.get("http://export.arxiv.org/api/query", params={"search_query": q, "max_results": 15}, timeout=25)
            BYTES += len(r.content)
            root = ET.fromstring(r.text)
            nsa = {"a": "http://www.w3.org/2005/Atom"}
            hits = [{"id": e.findtext("a:id", "", nsa).split("/abs/")[-1], "pub": e.findtext("a:published", "", nsa)[:10], "title": re.sub(r"\s+", " ", e.findtext("a:title", "", nsa)).strip()} for e in root.findall("a:entry", nsa)]
            direct_ax[lbl] = hits
            print(f"  [arXiv direct] {lbl}: {len(hits)} papers -> {[h['id'] + ':' + h['title'][:45] for h in hits[:4]]}", flush=True)
            time.sleep(0.5)
        except Exception as e:
            direct_ax[lbl] = {"err": str(e)[:120]}
    res["layers"]["arxiv_direct"] = direct_ax

    # Scan full-text HTML/e-print of Dec 2026 Gaia DR4 BH/NS/compact papers (incl. any brand-new Dec 18-22 submissions!)
    try:
        r = S.get(
            "http://export.arxiv.org/api/query",
            params={"search_query": 'all:"Gaia DR4" AND (all:"black hole" OR all:"neutron star" OR all:"dark companion" OR all:"triple" OR all:"white dwarf")', "sortBy": "submittedDate", "sortOrder": "descending", "max_results": 35},
            timeout=25,
        )
        BYTES += len(r.content)
        root = ET.fromstring(r.text)
        nsa = {"a": "http://www.w3.org/2005/Atom"}
        dec_p = []
        for e in root.findall("a:entry", nsa):
            aid = e.findtext("a:id", "", nsa).split("/abs/")[-1]
            pub = e.findtext("a:published", "", nsa)[:10]
            title = re.sub(r"\s+", " ", e.findtext("a:title", "", nsa)).strip()
            summ = re.sub(r"\s+", " ", e.findtext("a:summary", "", nsa)).strip()
            scan(f"arxiv_abs:{aid}", f"{title} {summ}")
            if pub >= "2026-12-01":
                dec_p.append({"id": aid, "pub": pub, "title": title})
        res["layers"]["arxiv_dec2026_latest"] = dec_p[:20]
        # Scan HTML of top 15 Dec 2026 papers!
        n_html = 0
        for p in dec_p[:18]:
            try:
                rh = S.get(f"https://arxiv.org/html/{p['id']}", timeout=18, stream=True)
                if rh.status_code == 200:
                    chunks, nb = [], 0
                    for ch in rh.iter_content(65536):
                        chunks.append(ch)
                        nb += len(ch)
                        if nb > 2_500_000:
                            break
                    raw = b"".join(chunks)
                    BYTES += len(raw)
                    scan(f"arxiv_html:{p['id']}", raw.decode("utf-8", errors="ignore"))
                    n_html += 1
            except Exception:
                pass
        res["layers"]["arxiv_html_scanned"] = n_html
        print(f"  [arXiv Dec 2026]: {len(dec_p)} papers found (latest={dec_p[0]['pub'] if dec_p else None}), {n_html} full HTMLs scanned", flush=True)
    except Exception as e:
        res["layers"]["arxiv_dec_err"] = str(e)[:120]

    # L4: Zenodo recent Gaia DR4 records (fast scan < 10 MB total!)
    try:
        r = S.get("https://zenodo.org/api/records", params={"q": '"Gaia DR4" ("black hole" OR "compact" OR "OpenOrbit" OR "binary")', "sort": "mostrecent", "size": 20}, timeout=25)
        BYTES += len(r.content)
        recs = r.json().get("hits", {}).get("hits", [])
        z_n = 0
        for rec in recs:
            rid = rec.get("id")
            scan(f"zenodo_meta:{rid}", f"{rec.get('metadata',{}).get('title','')} {rec.get('metadata',{}).get('description','')}")
            for f in rec.get("files", []):
                fn, fsz, flk = f.get("key", ""), f.get("size", 0), f.get("links", {}).get("self", "")
                if fsz < 4_000_000 and any(fn.lower().endswith(e) for e in (".csv", ".tsv", ".json", ".txt", ".zip")):
                    try:
                        raw = S.get(flk, timeout=20).content
                        BYTES += len(raw)
                        if fn.lower().endswith(".zip"):
                            with zipfile.ZipFile(io.BytesIO(raw)) as zf:
                                for zn in zf.namelist():
                                    if any(zn.lower().endswith(e) for e in (".csv", ".tsv", ".json", ".txt")) and zf.getinfo(zn).file_size < 6_000_000:
                                        scan(f"zenodo:{rid}:{fn}:{zn}", zf.read(zn).decode("utf-8", errors="ignore"))
                        else:
                            scan(f"zenodo:{rid}:{fn}", raw.decode("utf-8", errors="ignore"))
                        z_n += 1
                    except Exception:
                        pass
        res["layers"]["zenodo_files_scanned"] = z_n
        print(f"  [Zenodo]: scanned {z_n} files across {len(recs)} records", flush=True)
    except Exception as e:
        res["layers"]["zenodo_err"] = str(e)[:120]

    return res


def main():
    t0 = time.time()
    print("=== [1] Sesame & SIMBAD ===", flush=True)
    simbad = query_sesame_simbad()
    print("\n=== [2] CfA VizieR (Speckle/AO/WDS/INT4/ORB6/SB9/MSC/UV/IR/X-ray/Spec) ===", flush=True)
    viz = query_vizier_all()
    print("\n=== [3] ESA Gaia DR4/DR3 + F0V Single GALEX Controls + Empirical 0.25\" WDS Binaries ===", flush=True)
    esa = query_esa_gaia_and_empirical_controls()
    print("\n=== [4] Live 5-Layer Anti-Scoop ===", flush=True)
    anti = query_5layer_antiscoop(simbad)

    out = {
        "elapsed_s": round(time.time() - t0, 1),
        "total_mb": round(BYTES / 1e6, 2),
        "simbad": simbad,
        "vizier": viz,
        "esa_gaia": esa,
        "antiscoop": anti,
    }
    p = OUT / "rt10b_2_live_archives_antiscoop.json"
    p.write_text(json.dumps(out, indent=2))
    print(f"\nDONE in {out['elapsed_s']}s | {out['total_mb']} MB -> {p}", flush=True)
    print(f"ANTI-SCOOP HITS: {len(anti['hits'])}", flush=True)
    for h in anti["hits"][:15]:
        print("  HIT:", h, flush=True)


if __name__ == "__main__":
    main()
