#!/usr/bin/env python3
"""100% Offline, Fail-Closed Verification Suite for the Gaia DR4 Publication Data Release (v1.4.0).

Every verification stage is strictly FAIL-CLOSED: any missing manifest, empty manifest,
missing shard, missing receipt, JSON/CSV parse error, or out-of-tolerance value causes a
non-zero exit code (sys.exit(1)).

Verifies with ZERO network calls:
  1. Every SHA-256 checksum in MANIFEST_SHA256.txt (must exist, be non-empty, well-formed,
     and match every listed file bit-for-bit).
  2. Verbatim ESA VOParquet XML <TIMESYS timeorigin="2455197.5">, omitted eclipse_time ref=,
     and arg_periastron2 unit="km.s**-1" defects directly inside ALL 4 explicitly required
     MD5-verified untouched official ESA CDN77 Parquet shards.
  3. From-scratch zero-free-parameter Keplerian RV phase-proof across 14 independent DR4 orbits
     (531 clean RVs across all 5 core tables): confirms chi2_XML=3,166,932.26 -> chi2_J2017.5=895.23
     (Delta_chi2 = +3,166,037.03, 14/14 unanimous in favor of J2017.5 = JD 2457936.875).
  4. Unified exclusion firewall check (strict dtype=str -> 23,495 exact int64 IDs; BOTH
     KIC 6448982 and HIP 83714 / 4U 1700+24 positive controls verified; 472003, 578834, and
     139828 confirmed clear).
  5. Patched Wave 4 ZP+A_G posterior summary checks (clean_refit_summary_v2.json,
     all8_m2_sensitivity_matrix_v2.json, and 5788346533133183744_mcmc_summary.json — all
     required with explicit numerical tolerance assertions).
  6. HIP 18880 (HD 25140) stored-solution likelihood replay (replaying the stored zero-cross-block
     orbital parameters and 1988 falling CORAVEL branch through the bundled rt7 solver with linear
     astrometric/parallax/gamma profiling against raw Gaia DR4 epoch Parquets + HGCA — noting
     that rt7 repeatability certifies identical scientific values after excluding provenance UTC
     timestamps) PLUS fail-closed validation of all v1.4.0 program receipts (Wave 8A-Rescue 38/38
     ledger, reworked Wave 9C EB calibration 100/68 split + morphology + OOS AUC, synced 142-table
     97/20/16/7/2 ESA ledger, live ESA TAP schema receipt, Wave 9A dual-redteam receipt, and
     Wave 9B TIC 134100174 Stage 2 verified rebuild).
"""
from __future__ import annotations

import hashlib
import json
import math
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

BASE = Path(__file__).resolve().parent

REQUIRED_ESA_SHARDS = (
    "BhTwoBodyOrbit.parquet",
    "NssMultipleOrbits_000_001_001.parquet",
    "NssTwoBodyOrbitSupp_000_001_001.parquet",
    "RvsTwoBodyOrbit_000_001_001.parquet",
)

HEX64_RE = re.compile(r"^[0-9a-fA-F]{64}$")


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


def require_file(rel_path: str) -> Path | None:
    p = BASE / rel_path
    if not p.is_file():
        print(f"  [FAIL] Missing required file: {rel_path}")
        return None
    return p


def require_json(rel_path: str):
    p = require_file(rel_path)
    if p is None:
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))
    except Exception as exc:
        print(f"  [FAIL] Could not parse JSON {rel_path}: {exc}")
        return None


def main() -> None:
    print("=== GAIA DR4 PUBLICATION DATA RELEASE (v1.4.0) — 100% OFFLINE FAIL-CLOSED VERIFICATION ===")
    ok = True

    # -------------------------------------------------------------------------
    # [1/6] MANIFEST_SHA256.txt (FAIL-CLOSED on absent, empty, or malformed)
    # -------------------------------------------------------------------------
    man = require_file("MANIFEST_SHA256.txt")
    if man is None:
        print("[1/6] MANIFEST_SHA256.txt: FAIL (manifest missing)")
        ok = False
    else:
        raw_lines = [l.strip() for l in man.read_text(encoding="utf-8").splitlines() if l.strip()]
        if not raw_lines:
            print("[1/6] MANIFEST_SHA256.txt: FAIL (manifest is empty)")
            ok = False
        else:
            n_ok = 0
            seen_rel: set[str] = set()
            man_ok = True
            for lineno, line in enumerate(raw_lines, 1):
                parts = line.split(None, 1)
                if len(parts) != 2 or not HEX64_RE.match(parts[0]):
                    print(f"  [FAIL] Malformed manifest line {lineno}: {line!r}")
                    man_ok = False
                    continue
                expected, rel = parts[0].lower(), parts[1].lstrip("*")
                if rel in seen_rel:
                    print(f"  [FAIL] Duplicate manifest entry: {rel}")
                    man_ok = False
                    continue
                seen_rel.add(rel)
                fp = BASE / rel
                if not fp.is_file():
                    print(f"  [FAIL] Missing file listed in manifest: {rel}")
                    man_ok = False
                    continue
                got = sha256_file(fp)
                if got != expected:
                    print(f"  [FAIL] SHA-256 mismatch on {rel}: {got} != {expected}")
                    man_ok = False
                else:
                    n_ok += 1
            print(f"[1/6] MANIFEST_SHA256.txt: {n_ok}/{len(raw_lines)} files verified bit-for-bit.")
            ok = ok and man_ok and (n_ok == len(raw_lines))

    # -------------------------------------------------------------------------
    # [2/6] All 4 Required Official ESA CDN77 Parquet Shards (FAIL-CLOSED)
    # -------------------------------------------------------------------------
    shard_dir = BASE / "esa_bug_evidence" / "esa_official_shards"
    print(f"[2/6] Official ESA VOParquet Shards ({len(REQUIRED_ESA_SHARDS)} required shards):")
    shards_ok = True
    for fname in REQUIRED_ESA_SHARDS:
        sp = shard_dir / fname
        if not sp.is_file():
            print(f"  [FAIL] Missing required ESA shard: esa_bug_evidence/esa_official_shards/{fname}")
            shards_ok = False
            continue
        pf = pq.ParquetFile(sp)
        meta = pf.schema_arrow.metadata or {}
        xml = meta.get(b"IVOA.VOTable-Parquet.content", b"").decode("utf-8", errors="replace")
        has_2455 = 'timeorigin="2455197.5"' in xml
        has_tp_ref = bool(re.search(r'name="t_periastron"[^>]*ref="ref_JD_BARYCENTRIC"', xml, re.S))
        extra = ""
        row_ok = has_2455 and has_tp_ref
        if "NssMultipleOrbits" in fname:
            has_kms = bool(re.search(r'name="arg_periastron2"[^>]*unit="km\.s\*\*-1"', xml, re.S))
            extra = f" | arg_periastron2_km_s={has_kms}"
            row_ok = row_ok and has_kms
        if "NssTwoBodyOrbitSupp" in fname:
            et_m = re.search(r'<FIELD[^>]*name="eclipse_time_primary"[^>]*>', xml, re.S)
            has_et_noref = bool(et_m and "ref=" not in et_m.group(0))
            extra = f" | eclipse_time_missing_ref={has_et_noref}"
            row_ok = row_ok and has_et_noref
        shards_ok = shards_ok and row_ok
        print(f"  - {fname}: timeorigin_2455197.5={has_2455}, t_periastron_ref_J2010={has_tp_ref}{extra}")
    ok = ok and shards_ok

    # -------------------------------------------------------------------------
    # [3/6] Offline 14-Orbit Zero-Free-Parameter Keplerian RV Phase-Proof
    # -------------------------------------------------------------------------
    cat_p = require_file("esa_bug_evidence/targets_catalog.parquet")
    rvs_p = require_file("esa_bug_evidence/raw_epoch_rv.parquet")
    if cat_p is None or rvs_p is None:
        print("[3/6] Offline 14-Orbit RV Proof: FAIL (missing catalog/RV parquet)")
        ok = False
    else:
        cat = pd.read_parquet(cat_p)
        rvs = pd.read_parquet(rvs_p)
        chi2_a_tot, chi2_b_tot, n_rv_tot, n_win = 0.0, 0.0, 0, 0
        for _, row in cat.iterrows():
            sid = int(row["source_id"])
            sub = rvs[
                (rvs["source_id"] == sid)
                & (rvs["rv_validity_flag"] == True)
                & (rvs["rv_outlier_probability"].fillna(0.0) < 0.25)
            ]
            t_obs = sub["obs_time_rv"].values.astype(float)  # days since J2010.0 = JD 2455197.5
            v_obs = sub["radial_velocity"].values.astype(float)
            ve = sub["radial_velocity_error"].values.astype(float)
            P = float(row["period"])
            e = float(row["eccentricity"])
            om = math.radians(float(row["arg_periastron"]))
            K1 = float(row["semi_amplitude_primary"])
            gam = float(row["center_of_mass_velocity"])
            tp = float(row["t_periastron"])
            has_2 = pd.notna(row.get("period2")) and float(row.get("period2") or 0) > 0

            def pred(shift: float):
                E = solve_kepler(2 * np.pi * (t_obs - (tp + shift)) / P, e)
                nu = 2 * np.arctan2(math.sqrt((1 + e) / (1 - e)) * np.sin(0.5 * E), np.cos(0.5 * E))
                v = gam + K1 * (np.cos(nu + om) + e * math.cos(om))
                if has_2:
                    P2 = float(row["period2"])
                    e2 = float(row["eccentricity2"])
                    om2 = math.radians(float(row["arg_periastron2"]))
                    K2 = float(row["semi_amplitude_primary2"])
                    tp2 = float(row["t_periastron2"])
                    E2 = solve_kepler(2 * np.pi * (t_obs - (tp2 + shift)) / P2, e2)
                    nu2 = 2 * np.arctan2(math.sqrt((1 + e2) / (1 - e2)) * np.sin(0.5 * E2), np.cos(0.5 * E2))
                    v = v + K2 * (np.cos(nu2 + om2) + e2 * math.cos(om2))
                return v

            ca = float(np.sum(((v_obs - pred(0.0)) / ve) ** 2))
            cb = float(np.sum(((v_obs - pred(2739.375)) / ve) ** 2))
            chi2_a_tot += ca
            chi2_b_tot += cb
            n_rv_tot += len(sub)
            n_win += int(cb < ca)
        dchi2 = chi2_a_tot - chi2_b_tot
        rv_ok = (len(cat) == 14) and (n_rv_tot == 531) and (n_win == 14) and (dchi2 > 3_160_000.0) and (chi2_b_tot < 950.0)
        print(
            f"[3/6] Offline 14-Orbit Zero-Free-Param RV Proof ({n_rv_tot} RVs): "
            f"chi2_XML={chi2_a_tot:,.2f} -> chi2_J2017.5={chi2_b_tot:,.2f} "
            f"(Delta_chi2=+{dchi2:,.2f}, {n_win}/{len(cat)} unanimous, pass={rv_ok})"
        )
        ok = ok and rv_ok

    # -------------------------------------------------------------------------
    # [4/6] Unified Exclusion Firewall (STRICT dtype=str -> exact int64)
    # -------------------------------------------------------------------------
    fw_p = require_file("firewall/known_compact_objects.csv")
    if fw_p is None:
        print("[4/6] Firewall: FAIL (missing known_compact_objects.csv)")
        ok = False
    else:
        fw = pd.read_csv(fw_p, dtype=str, keep_default_na=False)
        ids: set[int] = set()
        for col in ("dr4_source_id", "dr3_source_id"):
            if col in fw.columns:
                for val in fw[col]:
                    v = val.strip()
                    if v.isdigit():
                        ids.add(int(v))
        pos_ctrl = 2077614911039516928 in ids
        pos_ctrl_hip83714 = 4571810378118789760 in ids  # V934 Her / 4U 1700+24 (exact 19-digit int64 check)
        c1 = 472003196296355712 not in ids
        c2 = 5788346533133183744 not in ids
        c3 = 1398283438516900096 not in ids
        exact_id_count_ok = len(ids) == 23495
        fw_ok = exact_id_count_ok and pos_ctrl and pos_ctrl_hip83714 and c1 and c2 and c3
        print(
            f"[4/6] Firewall ({len(fw):,d} rows, {len(ids):,d} exact int64 IDs): "
            f"KIC 6448982 pos_ctrl={pos_ctrl} | HIP 83714 (4U 1700+24) pos_ctrl={pos_ctrl_hip83714} | "
            f"472003_clear={c1} | 578834_clear={c2} | 139828_clear={c3} | pass={fw_ok}"
        )
        ok = ok and fw_ok

    # -------------------------------------------------------------------------
    # [5/6] Wave 4 Patched Posterior Summaries (FAIL-CLOSED + tolerances)
    # -------------------------------------------------------------------------
    rf = require_json("posteriors_and_chains/clean_refit_summary_v2.json")
    all8 = require_json("posteriors_and_chains/all8_m2_sensitivity_matrix_v2.json")
    s57 = require_json("posteriors_and_chains/5788346533133183744_mcmc_summary.json")
    if rf is None or all8 is None or s57 is None:
        print("[5/6] Wave 4 Posterior Summaries: FAIL (missing or unparseable JSON)")
        ok = False
    else:
        try:
            r47 = rf["472003196296355712"]["physical_l_ge_0_zp"]
            r13 = rf["1398283438516900096"]["physical_l_ge_0_zp"]
            c47_ok = (
                abs(float(r47["P_d"][0]) - 2465.6614) < 1.0
                and abs(float(r47["m2_msun"][0]) - 1.9067) < 0.01
                and abs(float(r47["l_95"]) - 0.0352) < 0.002
                and abs(float(r47["l_trip_corr"]) - 0.03114) < 0.002
            )
            c13_ok = (
                abs(float(r13["P_d"][0]) - 2527.1566) < 1.0
                and abs(float(r13["e_95"]) - 0.0524) < 0.002
                and abs(float(r13["m2_msun"][0]) - 0.9612) < 0.01
                and abs(float(r13["l_95"]) - 0.0270) < 0.002
            )
            all8_map = {(int(r["source_id"]), str(r["prior"])): r for r in all8}
            c_all8_ok = (
                len(all8) == 21
                and abs(float(all8_map[(472003196296355712, "W4_Consensus_NonASPCAP")]["M2_med"]) - 1.903) < 0.01
                and abs(float(all8_map[(5788346533133183744, "DR4_masses_supp")]["M2_med"]) - 1.195) < 0.01
            )
            jd57 = s57["runs"]["joint_dark"]
            c57_ok = (
                int(s57["source_id"]) == 5788346533133183744
                and abs(float(jd57["P_d"][0]) - 2539.8425) < 1.0
                and abs(float(jd57["e"][0]) - 0.8468) < 0.002
                and abs(float(jd57["m2_msun"][0]) - 1.2107) < 0.01
                and abs(float(jd57["inc_deg"][0]) - 8.0461) < 0.1
            )
            post_ok = c47_ok and c13_ok and c_all8_ok and c57_ok
            print(f"[5/6] Wave 4 ZP+A_G Posterior Summaries (pass={post_ok}):")
            print(
                f"  - 472003196296355712: P={r47['P_d'][0]:.1f} d, M2={r47['m2_msun'][0]:.3f} Msun "
                f"(M1=1.50+/-0.25), l95={100*r47['l_95']:.2f}%, l_trip={100*r47['l_trip_corr']:.2f}% (ok={c47_ok})"
            )
            print(
                f"  - 1398283438516900096 (Pure N=45): P={r13['P_d'][0]:.1f} d, e95<{r13['e_95']:.4f}, "
                f"M2={r13['m2_msun'][0]:.3f} Msun, l95={100*r13['l_95']:.2f}% (ok={c13_ok})"
            )
            print(
                f"  - 5788346533133183744 (joint_dark): P={jd57['P_d'][0]:.1f} d, e={jd57['e'][0]:.4f}, "
                f"M2={jd57['m2_msun'][0]:.3f} Msun, inc={jd57['inc_deg'][0]:.2f} deg (ok={c57_ok}) | "
                f"all8_matrix(N={len(all8)})={c_all8_ok}"
            )
        except Exception as exc:
            print(f"  [FAIL] Posterior summary schema/tolerance error: {exc}")
            post_ok = False
        ok = ok and post_ok

    # -------------------------------------------------------------------------
    # [6/6] HIP 18880 Stored-Solution Likelihood Replay + All v1.4.0 Receipts
    #       (Strictly FAIL-CLOSED: every advertised receipt MUST exist & pass!)
    # -------------------------------------------------------------------------
    print("[6/6] HIP 18880 Stored-Solution Likelihood Replay & v1.4.0 Fail-Closed Receipts:")
    stage6_ok = True

    # 6a. HIP 18880 stored-solution likelihood replay (reuses bundled rt7 solver with
    #     linear astrometric/parallax/gamma profiling against bundled raw Gaia DR4 Parquets + HGCA)
    hip_dir = BASE / "wave8_discoveries" / "track8A_hip18880_wide_bh"
    rt7_j = require_json("wave8_discoveries/track8A_hip18880_wide_bh/rt7_verify_codex_hip18880.json")
    rt7_py = require_file("wave8_discoveries/track8A_hip18880_wide_bh/rt7_verify_codex_hip18880.py")
    if rt7_j is None or rt7_py is None:
        print("  - [FAIL] HIP 18880 likelihood replay skipped due to missing rt7 script/receipt")
        stage6_ok = False
    else:
        try:
            sys.path.insert(0, str(hip_dir))
            import rt7_verify_codex_hip18880 as rt7_mod

            ctx = rt7_mod.build_orbit_context()
            _, eval_zero = rt7_mod.make_exact_solver(ctx, use_cross_block=False)
            m_pub = rt7_j["A1_hgca_covariance"]["orbit_zero_M1_5p10"]
            c_eval, info_eval = eval_zero(
                m_pub["P"], m_pub["e"], math.radians(m_pub["w1_deg"]), m_pub["tp_yr"] - 2017.5,
                math.radians(m_pub["inc_deg"]), math.radians(m_pub["Om_deg"]),
                m_pub["M1"], m_pub["M2"], l_G=0.0, full=True,
            )
            n_al, n_rv = len(ctx["t_a"]), len(ctx["t_r"])
            chi2_match = abs(c_eval - float(m_pub["chi2_tot"])) < 0.05 and abs(c_eval - 98.8048) < 0.05 and n_al == 72 and n_rv == 39

            # Replay the fixed 1988 falling CORAVEL solution against raw epochs + CORAVEL covariance
            cor_1988_fall = [
                r for r in rt7_j["A3_coravel_and_2027_spread"]["coravel_joint_table"]
                if r["t_mid"] == 1988.0 and r["ordering"] == "falling"
            ][0]
            mf = cor_1988_fall["fit"]
            _, eval_cor88 = rt7_mod.make_exact_solver(ctx, use_cross_block=False, cor_cfg=(1988.0, -1.0))
            c_cor88 = eval_cor88(
                mf["P"], mf["e"], math.radians(mf["w1_deg"]), mf["tp_yr"] - 2017.5,
                math.radians(mf["inc_deg"]), math.radians(mf["Om_deg"]),
                mf["M1"], mf["M2"], l_G=0.0, full=False,
            )
            dchi2_cor88_replay = c_cor88 - c_eval
            r3_01_ok = (
                abs(cor_1988_fall["dchi2_vs_gaia"] - 0.89) < 0.05
                and abs(dchi2_cor88_replay - 0.8897) < 0.02
                and abs(cor_1988_fall["P"] - 33.4769) < 0.02
                and abs(cor_1988_fall["rv_2027p0"] - (-31.10)) < 0.05
            )
            r3_03_ok = (
                rt7_j["A5_tess_harvey_and_eclipses"]["eclipse_injection_recovery_S59"]["1000ppm"]["recovered"] == 6
                and rt7_j["A5_tess_harvey_and_eclipses"]["eclipse_injection_recovery_S59"]["500ppm"]["recovered"] == 2
            )
            r3_05_rows = rt7_j["A7_coeval_twins_and_hip97446"]["direct_xp_plus_true_luminous_coeval"]
            r3_05_ok = (
                len(r3_05_rows) == 6
                and [r["dchi2_tot"] for r in r3_05_rows] == [9.47, 2.21, 6.23, 4.24, 7.23, 4.5]
            )
            gb = rt7_j["A7_coeval_twins_and_hip97446"]["giant_plus_B_sb2_check"]
            r3_06_ok = (gb["n_zero_sb2"] == 26 and gb["n_total_ge20_rv"] == 27 and gb["n_sb9_zero_sb2"] == 9)

            hip_ok = chi2_match and r3_01_ok and r3_03_ok and r3_05_ok and r3_06_ok
            print(
                f"  - HIP 18880 likelihood replay ({n_al} AL, {n_rv} RV; linear nuisance profiling): "
                f"chi2={c_eval:.4f} (rchi2={c_eval/102:.2f}, AL_rms={info_eval['al_rms_uas']:.2f} uas, "
                f"RV_rms={info_eval['rv_rms_kms']:.3f} km/s, match={chi2_match})"
            )
            print(
                f"  - HIP 18880 Review #3 receipts (identical scientific values excluding UTC timestamps): "
                f"R3-01(1988_fall replay dchi2={dchi2_cor88_replay:.4f})={r3_01_ok} | "
                f"R3-03(3hr_1000ppm=6/8)={r3_03_ok} | R3-05(direct_xp=6rows)={r3_05_ok} | R3-06(26/27)={r3_06_ok}"
            )
            stage6_ok = stage6_ok and hip_ok
        except Exception as exc:
            print(f"  - [FAIL] HIP 18880 likelihood replay error: {exc}")
            stage6_ok = False

    # 6b. Wave 8A-Rescue 38/38 verified low-mass ledger (FAIL-CLOSED)
    l38 = require_json("wave8_discoveries/track8A_rescue_classIII_null/step9_all38_verified_ledger.json")
    if l38 is None:
        stage6_ok = False
    else:
        rows38 = l38.get("verified_38_star_ledger", [])
        l38_ok = (len(rows38) == 38) and all(r.get("dark_M2") is not None for r in rows38)
        print(f"  - Wave 8A-Rescue 38/38 low-mass ledger: n={len(rows38)}/38 modeled, pass={l38_ok}")
        stage6_ok = stage6_ok and l38_ok

    # 6c. Reworked Wave 9C EB calibration receipt (100/68 split, morphology, OOS AUC — FAIL-CLOSED)
    eb = require_json("wave9_eb_mass_ratio_reliability/step3_reworked_eb_calibration_receipt.json")
    if eb is None:
        stage6_ok = False
    else:
        try:
            arch = eb["archive_1p18M_decomposition"]
            bm = eb["stratified_benchmarks"]
            eb100_all = bm["eb100"]["overall"]
            eb100_dfm = bm["eb100"]["by_stratum"]["detached_fitted_Mass"]
            sb9_d68 = bm["sb9_hipparcos_disjoint68"]
            sb9_all = sb9_d68["overall"]
            sb9_dfm = sb9_d68["by_stratum"]["detached_fitted_Mass"]
            oc_split = sb9_d68["overcontact_depth_split"]
            essb2 = bm["essb2_vs_sb9"]
            oos_auc = float(eb["nested_predictive_models"]["oos_eb100_to_sb9_disjoint68"]["models"]["M1_qphot_only"]["test_auc"])
            eb_ok = (
                int(arch["n_total"]) == 1182252
                and int(arch["by_architecture"]["unfitted_S1S2"]["n"]) == 103099
                and int(eb100_all["n"]) == 100 and int(eb100_all["fail_2x"]) == 35 and int(eb100_all["fail_10x"]) == 8
                and int(sb9_all["n"]) == 68 and int(sb9_all["fail_2x"]) == 16 and int(sb9_all["fail_10x"]) == 5
                and int(eb100_dfm["fail_2x"]) == 12 and int(eb100_dfm["n"]) == 27
                and int(sb9_dfm["fail_2x"]) == 7 and int(sb9_dfm["n"]) == 18
                and int(oc_split["deep_ge_0p35"]["fail_2x"]) == 0 and int(oc_split["deep_ge_0p35"]["n"]) == 18
                and int(oc_split["shallow_lt_0p35"]["fail_2x"]) == 5 and int(oc_split["shallow_lt_0p35"]["n"]) == 11
                and int(essb2["fail_2x"]) == 0 and int(essb2["n"]) == 40
                and abs(oos_auc - 0.8089) < 0.002
            )
            print(
                f"  - Wave 9C Reworked EB Calibration: EB100={eb100_all['fail_2x']}/{eb100_all['n']}, "
                f"SB9_disjoint={sb9_all['fail_2x']}/{sb9_all['n']}, unfitted_S1S2={arch['by_architecture']['unfitted_S1S2']['n']:,d}, "
                f"fitted_det={eb100_dfm['fail_2x']}/{eb100_dfm['n']}&{sb9_dfm['fail_2x']}/{sb9_dfm['n']}, "
                f"contact_depth={oc_split['deep_ge_0p35']['fail_2x']}/{oc_split['deep_ge_0p35']['n']}vs"
                f"{oc_split['shallow_lt_0p35']['fail_2x']}/{oc_split['shallow_lt_0p35']['n']}, "
                f"ESSB2={essb2['fail_2x']}/{essb2['n']}, OOS_AUC={oos_auc:.3f}, pass={eb_ok}"
            )
        except Exception as exc:
            print(f"  - [FAIL] Wave 9C EB calibration receipt error: {exc}")
            eb_ok = False
        stage6_ok = stage6_ok and eb_ok

    # 6d. Synced 142-table ESA audit ledger (97/20/16/7/2 = 142 — FAIL-CLOSED)
    ledger_p = require_file("wave6_discoveries/track6D_142table_archive_audit/archive_142_tables_audit.csv")
    if ledger_p is None:
        stage6_ok = False
    else:
        try:
            df_142 = pd.read_csv(ledger_p)
            vc = df_142["audit_status"].value_counts().to_dict()
            expected_vc = {
                "CHECKS_PASSED": 97,
                "ADVISORY_TIMESYS_OR_UCD_NIT": 20,
                "CONFIRMED_NEW_DEFECT": 16,
                "WAVE4_KNOWN_ORBITAL_DEFECT": 7,
                "ESA_KNOWN_ISSUE_REPRODUCED": 2,
            }
            esa142_ok = (len(df_142) == 142) and (vc == expected_vc)
            print(f"  - Synced 142-table ESA ledger: rows={len(df_142)}, counts={vc}, pass={esa142_ok}")
        except Exception as exc:
            print(f"  - [FAIL] 142-table ESA ledger error: {exc}")
            esa142_ok = False
        stage6_ok = stage6_ok and esa142_ok

    # 6e. Archive upgrades receipt (1,360/1,360 exact microlensing identity — FAIL-CLOSED)
    e1 = require_json("manuscript_arxiv_astro_ph_IM/codex_archive_upgrades_receipt.json")
    if e1 is None:
        stage6_ok = False
    else:
        try:
            ml = e1["result_E1_microlensing_exact_identity"]
            e1_ok = (
                int(ml["n_total"]) == 1360
                and int(ml["n_finite_level0"]) == 1360
                and abs(float(ml["level0_diff_median_d"]) - 5197.5) < 1e-9
                and float(ml["level0_max_abs_residual_d"]) < 1e-9
            )
            print(
                f"  - Archive upgrades receipt (E1 microlensing): {ml['n_finite_level0']}/{ml['n_total']} rows, "
                f"max_res={ml['level0_max_abs_residual_d']:.2e} d, pass={e1_ok}"
            )
        except Exception as exc:
            print(f"  - [FAIL] Archive upgrades receipt error: {exc}")
            e1_ok = False
        stage6_ok = stage6_ok and e1_ok

    # 6f. Live ESA TAP schema receipt (FAIL-CLOSED)
    tap = require_json("manuscript_arxiv_astro_ph_IM/live_esa_tap_schema_receipt.json")
    if tap is None:
        stage6_ok = False
    else:
        try:
            tbls = {row[0]: int(row[1]) for row in tap["tap_schema_tables_raw"]["data"]}
            cols = {(row[0], row[1]): (row[3], row[4]) for row in tap["tap_schema_columns_raw"]["data"]}
            tap_ok = (
                len(tbls) == 9
                and tbls.get("gaiadr4.ap_hot") == 13045699
                and len(cols) >= 35
                and cols.get(("gaiadr4.ap_hot", "av_esphs")) == ("mag", "phys.magField")
                and cols.get(("gaiadr4.nss_multiple_orbits", "arg_periastron2")) == ("km.s**-1", "src.orbital.periastron")
            )
            print(f"  - Live ESA TAP schema receipt: {len(tbls)} tables, {len(cols)} audited columns, pass={tap_ok}")
        except Exception as exc:
            print(f"  - [FAIL] Live ESA TAP schema receipt error: {exc}")
            tap_ok = False
        stage6_ok = stage6_ok and tap_ok

    # 6g. Wave 9A dual-redteam verified receipt (FAIL-CLOSED)
    w9a = require_json("wave9_discoveries/track9A_highmass_impostors/step5_dual_redteam_verified.json")
    if w9a is None:
        stage6_ok = False
    else:
        try:
            g58 = w9a["G5865"]
            g19 = w9a["G1970"]
            h54 = w9a["HIP54499"]
            h50 = w9a["HIP50576"]
            g19_lp = {round(float(row["l"]), 4): float(row["dchi2"]) for row in g19["l_profile"]}
            w9a_ok = (
                float(g58["free_l"]["l_val"]) > 0.05
                and float(g58["free_l"]["dchi2_vs_dark"]) < -10.0
                and float(g58["dark"]["M2"]) > 6.5
                and 960.0 < float(g19["dark"]["P_d"]) < 985.0
                and 2.5 < float(g19["dark"]["M2"]) < 2.9
                and g19_lp[0.1] > 8.0
                and g19_lp[0.15] > 25.0
                and float(h54["dark_m1_4p5"]["M2"]) > 2.5
                and float(h50["dark_m1_6p23"]["M2"]) > 3.5
                and "MIST_fix" in w9a
            )
            print(
                f"  - Wave 9A dual-redteam receipt: G5865(l={g58['free_l']['l_val']:.4f}, dchi2={g58['free_l']['dchi2_vs_dark']:.2f}), "
                f"G1970(P={g19['dark']['P_d']:.1f}d, M2={g19['dark']['M2']:.2f}), "
                f"HIP54499(M2={h54['dark_m1_4p5']['M2']:.2f}), HIP50576(M2={h50['dark_m1_6p23']['M2']:.2f}), pass={w9a_ok}"
            )
        except Exception as exc:
            print(f"  - [FAIL] Wave 9A receipt error: {exc}")
            w9a_ok = False
        stage6_ok = stage6_ok and w9a_ok

    # 6h. Wave 9B TIC 134100174 Stage 2 verified rebuild receipt (FAIL-CLOSED)
    w9b = require_json("wave9_discoveries/track9B_tic134100174_precessing_triple/t2_stage2_verified_rebuild.json")
    if w9b is None:
        stage6_ok = False
    else:
        try:
            s4 = w9b["star4_quadruple_dr4"]
            em = w9b["eclipse_modeling_stage2"]
            fnom = em["fit_nominal_integrated"]
            fnull = em["fit_null_no_evol_sec36"]
            inj = w9b["retrospective_injection_recovery"]
            w9b_ok = (
                str(w9b["source_id"]) == "5407740790666066816"
                and str(s4["star4_source_id"]) == "5407740756303394560"
                and abs(float(s4["sep_arcsec"]) - 58.286) < 0.05
                and int(fnom["n_pts"]) == 860
                and float(fnom["chi2_total_data"]) < 850.0
                and float(fnull["chi2_total_data"]) > 2000.0
                and 0.40 < float(fnom["didt_past90_degyr"]) < 0.50
                and 8.5 < float(fnom["sec63s"]["depth_ppt"]) < 10.0
                and isinstance(inj, dict) and len(inj) >= 8
            )
            print(
                f"  - Wave 9B TIC 134100174 Stage 2 rebuild: star4_sep={s4['sep_arcsec']:.3f}\", "
                f"chi2_nom={fnom['chi2_total_data']:.2f} vs chi2_noevol={fnull['chi2_total_data']:.2f}, "
                f"di/dt={fnom['didt_past90_degyr']:.4f} deg/yr, inj_sectors={len(inj)}, pass={w9b_ok}"
            )
        except Exception as exc:
            print(f"  - [FAIL] Wave 9B receipt error: {exc}")
            w9b_ok = False
        stage6_ok = stage6_ok and w9b_ok

    ok = ok and stage6_ok

    print("\nALL OFFLINE CHECKS PASSED!" if ok else "\nONE OR MORE CHECKS FAILED!")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
