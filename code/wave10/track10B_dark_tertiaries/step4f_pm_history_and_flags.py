#!/usr/bin/env python3
"""Wave 10B — Step 4F (Network): Check Tycho-2, Gaia DR2, Gaia DR3 full astrometric
& IPD quality flags, Hipparcos DMSA (I/239/h_dm_com), and Gaia DR3 variability
for HIP 11526 (HD 15305) and HIP 116470 (HD 221890)."""
from __future__ import annotations
import json
from pathlib import Path
import requests

CACHE = Path(__file__).resolve().parent / "cache"
VIZ = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"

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
    out = {}
    for hip in (11526, 116470):
        x = pool[hip]
        coord = f"{x['ra']:.6f} {x['dec']:+.6f}"
        rec = {}
        for name, cat, rad in [
            ("TYC2", "I/259/tyc2", 10.0),
            ("DR2", "I/345/gaia2", 5.0),
            ("DR3_full", "I/355/gaiadr3", 5.0),
            ("DMSA_C", "I/239/h_dm_com", 15.0),
            ("DMSA_G", "I/239/h_dm_acc", 15.0),
            ("DR3_VAR", "I/358/vclassre", 5.0),
            ("PASTEL", "B/pastel/pastel", 10.0),
            ("UCAC4", "I/322A/out", 10.0),
            ("LAMOST_DR7", "V/156/dr7lrs", 10.0),
        ]:
            try:
                r = sess.get(VIZ, params={"-source": cat, "-c": coord, "-c.rs": f"{rad:.1f}", "-out.max": "3", "-out.all": "1"}, timeout=18)
                rec[name] = parse_asu(r.text)
            except Exception as e:
                rec[name] = [{"err": str(e)}]
        out[str(hip)] = rec
        tyc = rec["TYC2"][0] if rec["TYC2"] else {}
        dr2 = rec["DR2"][0] if rec["DR2"] else {}
        dr3 = rec["DR3_full"][0] if rec["DR3_full"] else {}
        var = rec["DR3_VAR"][0] if rec["DR3_VAR"] else {}
        print(f"\n=== HIP {hip} ===", flush=True)
        print(f"  TYC2: pmRA={tyc.get('pmRA','-')} pmDE={tyc.get('pmDE','-')} (e={tyc.get('e_pmRA','-')},{tyc.get('e_pmDE','-')})", flush=True)
        print(f"  DR2 (2015.5): pmRA={dr2.get('pmRA','-')} pmDE={dr2.get('pmDE','-')} plx={dr2.get('Plx','-')} AEN={dr2.get('epsi','-')} chi2AL={dr2.get('chi2AL','-')}", flush=True)
        print(f"  DR3 (2016.0): pmRA={dr3.get('pmRA','-')} pmDE={dr3.get('pmDE','-')} plx={dr3.get('Plx','-')} RUWE={dr3.get('RUWE','-')} IPDfmp={dr3.get('IPDfmp','-')} IPDfow={dr3.get('IPDfow','-')} E(B/R)={dr3.get('E(BP/RP)','-')} AEN={dr3.get('epsi','-')} RV={dr3.get('RV','-')} eRV={dr3.get('e_RV','-')}", flush=True)
        print(f"  DMSA_C={len(rec['DMSA_C'])} DMSA_G={len(rec['DMSA_G'])} | DR3_VAR={var.get('Class','-')} (p={var.get('ClassSc','-')}) | PASTEL={len(rec['PASTEL'])} LAMOST={len(rec['LAMOST_DR7'])}", flush=True)
    (CACHE / "step4f_pm_history_and_flags.json").write_text(json.dumps(out, indent=2, default=str))

if __name__ == "__main__":
    main()
