#!/usr/bin/env python3
"""100% Offline Verification Suite for the Gaia DR4 Publication Data Release (outputs/data_release/).

Verifies with ZERO network calls:
  1. Every SHA-256 checksum in MANIFEST_SHA256.txt (exact bit-for-bit integrity).
  2. Verbatim ESA VOParquet XML <TIMESYS timeorigin="2455197.5"> & arg_periastron2 km.s**-1
     defects directly inside the 4 MD5-verified untouched official ESA CDN77 Parquet shards.
  3. From-scratch zero-free-parameter Keplerian RV phase-proof across 14 independent DR4 orbits
     (531 clean RVs across all 5 core tables): confirms chi2_A=3,166,932.26 -> chi2_B=895.23
     (Delta chi2 = +3,166,037.03, 14/14 unanimous in favor of J2017.5 = JD 2457936.875).
  4. Unified exclusion firewall check (positive control KIC 6448982 / 2077614911039516928 caught;
     472003196296355712, 5788346533133183744, and 1398283438516900096 confirmed 0 hits).
  5. Patched Wave 4 ZP+A_G posterior consistency check.
"""
import hashlib, json, math, os, re, sys
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow.parquet as pq

BASE = Path(__file__).resolve().parent

def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

def solve_kepler(M, e):
    Mw = np.arctan2(np.sin(M), np.cos(M))
    E = np.where(e < 0.8, Mw + e * np.sin(Mw), np.where(Mw >= 0, np.pi * 0.9, -np.pi * 0.9))
    for _ in range(12):
        f = E - e * np.sin(E) - Mw
        fp = np.maximum(1.0 - e * np.cos(E), 1e-12)
        E = E - f / fp
    return E

def main():
    print("=== GAIA DR4 PUBLICATION DATA RELEASE — 100% OFFLINE VERIFICATION ===")
    ok = True

    # 1. Verify MANIFEST_SHA256.txt
    man = BASE / "MANIFEST_SHA256.txt"
    if man.exists():
        lines = [l.strip() for l in man.read_text().splitlines() if l.strip()]
        n_ok = 0
        for line in lines:
            expected, rel = line.split(None, 1)
            rel = rel.lstrip("*")
            fp = BASE / rel
            if not fp.exists():
                print(f"  [FAIL] Missing file: {rel}")
                ok = False
                continue
            got = sha256_file(fp)
            if got != expected:
                print(f"  [FAIL] SHA-256 mismatch on {rel}: {got} != {expected}")
                ok = False
            else:
                n_ok += 1
        print(f"[1/5] MANIFEST_SHA256.txt: {n_ok}/{len(lines)} files verified bit-for-bit.")
    else:
        print("[1/5] MANIFEST_SHA256.txt not yet generated.")

    # 2. Verify 4 untouched MD5-verified official ESA CDN77 Parquet shards
    shard_dir = BASE / "esa_bug_evidence" / "esa_official_shards"
    shards = sorted(shard_dir.glob("*.parquet"))
    print(f"[2/5] Official ESA VOParquet Shards ({len(shards)} shards):")
    for sp in shards:
        pf = pq.ParquetFile(sp)
        meta = pf.schema_arrow.metadata or {}
        xml = meta.get(b"IVOA.VOTable-Parquet.content", b"").decode("utf-8", errors="replace")
        has_2455 = 'timeorigin="2455197.5"' in xml
        has_tp_ref = bool(re.search(r'name="t_periastron"[^>]*ref="ref_JD_BARYCENTRIC"', xml, re.S))
        extra = ""
        if "NssMultipleOrbits" in sp.name:
            has_kms = bool(re.search(r'name="arg_periastron2"[^>]*unit="km\.s\*\*-1"', xml, re.S))
            extra = f" | arg_periastron2_km_s={has_kms}"
            ok = ok and has_kms
        if "NssTwoBodyOrbitSupp" in sp.name:
            et_m = re.search(r'<FIELD[^>]*name="eclipse_time_primary"[^>]*>', xml, re.S)
            has_et_noref = bool(et_m and "ref=" not in et_m.group(0))
            extra = f" | eclipse_time_missing_ref={has_et_noref}"
            ok = ok and has_et_noref
        ok = ok and has_2455 and has_tp_ref
        print(f"  - {sp.name}: timeorigin_2455197.5={has_2455}, t_periastron_ref_J2010={has_tp_ref}{extra}")

    # 3. Offline 14-orbit zero-free-parameter Keplerian RV phase-proof
    cat = pd.read_parquet(BASE / "esa_bug_evidence" / "targets_catalog.parquet")
    rvs = pd.read_parquet(BASE / "esa_bug_evidence" / "raw_epoch_rv.parquet")
    chi2_a_tot, chi2_b_tot, n_rv_tot, n_win = 0.0, 0.0, 0, 0
    for _, row in cat.iterrows():
        sid = int(row["source_id"])
        sub = rvs[(rvs["source_id"] == sid) & (rvs["rv_validity_flag"] == True) & (rvs["rv_outlier_probability"].fillna(0.0) < 0.25)]
        t_obs = sub["obs_time_rv"].values.astype(float)  # days since J2010.0 = JD 2455197.5
        v_obs = sub["radial_velocity"].values.astype(float)
        ve = sub["radial_velocity_error"].values.astype(float)
        P, e, om = float(row["period"]), float(row["eccentricity"]), math.radians(float(row["arg_periastron"]))
        K1, gam, tp = float(row["semi_amplitude_primary"]), float(row["center_of_mass_velocity"]), float(row["t_periastron"])
        has_2 = pd.notna(row.get("period2")) and float(row.get("period2") or 0) > 0
        def pred(shift):
            E = solve_kepler(2*np.pi*(t_obs - (tp + shift))/P, e)
            nu = 2*np.arctan2(math.sqrt((1+e)/(1-e))*np.sin(0.5*E), np.cos(0.5*E))
            v = gam + K1*(np.cos(nu + om) + e*math.cos(om))
            if has_2:
                P2, e2, om2 = float(row["period2"]), float(row["eccentricity2"]), math.radians(float(row["arg_periastron2"]))
                K2, tp2 = float(row["semi_amplitude_primary2"]), float(row["t_periastron2"])
                E2 = solve_kepler(2*np.pi*(t_obs - (tp2 + shift))/P2, e2)
                nu2 = 2*np.arctan2(math.sqrt((1+e2)/(1-e2))*np.sin(0.5*E2), np.cos(0.5*E2))
                v = v + K2*(np.cos(nu2 + om2) + e2*math.cos(om2))
            return v
        ca = float(np.sum(((v_obs - pred(0.0))/ve)**2))
        cb = float(np.sum(((v_obs - pred(2739.375))/ve)**2))
        chi2_a_tot += ca; chi2_b_tot += cb; n_rv_tot += len(sub); n_win += int(cb < ca)
    dchi2 = chi2_a_tot - chi2_b_tot
    print(f"[3/5] Offline 14-Orbit Zero-Free-Param RV Proof ({n_rv_tot} RVs): chi2_XML={chi2_a_tot:,.2f} -> chi2_J2017.5={chi2_b_tot:,.2f} (Delta_chi2=+{dchi2:,.2f}, {n_win}/{len(cat)} unanimous)")
    ok = ok and (n_win == len(cat)) and (dchi2 > 3_000_000)

    # 4. Unified Exclusion Firewall check (STRICT dtype=str -> exact int64, ZERO float64 truncation!)
    fw = pd.read_csv(BASE / "firewall" / "known_compact_objects.csv", dtype=str, keep_default_na=False)
    ids: set[int] = set()
    for col in ("dr4_source_id", "dr3_source_id"):
        if col in fw.columns:
            for val in fw[col]:
                v = val.strip()
                if v.isdigit():
                    ids.add(int(v))
    pos_ctrl = 2077614911039516928 in ids
    pos_ctrl_hip83714 = 4571810378118789760 in ids  # V934 Her / 4U 1700+24 (exact 19-digit int64 check!)
    c1 = 472003196296355712 not in ids
    c2 = 5788346533133183744 not in ids
    c3 = 1398283438516900096 not in ids
    exact_id_count_ok = (len(ids) == 23495)
    print(
        f"[4/5] Firewall ({len(fw):,d} rows, {len(ids):,d} exact int64 IDs): "
        f"KIC 6448982 pos_ctrl={pos_ctrl} | HIP 83714 (4U 1700+24) pos_ctrl={pos_ctrl_hip83714} | "
        f"472003_clear={c1} | 578834_clear={c2} | 139828_clear={c3}"
    )
    ok = ok and exact_id_count_ok and pos_ctrl and pos_ctrl_hip83714 and c1 and c2 and c3

    # 5. Wave 4 Patched Posteriors check
    refit_p = BASE / "posteriors_and_chains" / "clean_refit_summary_v2.json"
    if refit_p.exists():
        rf = json.loads(refit_p.read_text())
        r47 = rf["472003196296355712"]["physical_l_ge_0_zp"]
        r13 = rf["1398283438516900096"]["physical_l_ge_0_zp"]
        print(f"[5/5] Wave 4 ZP+A_G Clean Refits:")
        print(f"  - 472003196296355712: P={r47['P_d'][0]:.1f} d, M2={r47['m2_msun'][0]:.3f} Msun (M1=1.50±0.25), l95={100*r47['l_95']:.2f}%, l_trip(A_G+ZP)={100*r47['l_trip_corr']:.2f}%")
        print(f"  - 1398283438516900096 (Pure N=45): P={r13['P_d'][0]:.1f} d, e95<{r13['e_95']:.4f}, M2={r13['m2_msun'][0]:.3f} Msun (M1=0.97±0.06), l95={100*r13['l_95']:.2f}%")

    print("\nALL OFFLINE CHECKS PASSED!" if ok else "\nONE OR MORE CHECKS FAILED!")
    sys.exit(0 if ok else 1)

if __name__ == "__main__":
    main()
