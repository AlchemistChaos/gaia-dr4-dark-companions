#!/usr/bin/env python3
"""Wave 8A-Rescue Step 1:
Re-run Stage 3 screening on the calibrated 115,167-star HGCA-DR4 master catalog
with the fixed luminosity-class regex `r"(?<!I)(?:Ia|Ib|Iab|II)(?!I)"` vs the buggy
Wave 8A regex `r"Ia|Ib|Iab|II(?!I)"`.

Audits:
1. Exact Stage 0-7 funnel comparison (buggy vs fixed) for M1 <= 3.0 Msun, M2_min >= 1.5 Msun.
2. Exact inventory of ALL 17 omitted Stage-7 Class III low-mass giants (+ positive control HIP 83714 = V934 Her / 4U 1700+24!).
3. Check whether ANY II/III or II-III transition giants were also dropped at Stage 4 (M1 <= 3.0, M2_min >= 1.5).
4. Complete inventory of omitted/unaudited M1 > 3.0 Msun cool Class III giants (M2_min >= 1.5 & >= 2.0, clean IPD/WDS/SB9/NSS2).
5. Bonus cohort check: 1.0 <= M2_min < 1.5 Msun omitted Class III giants with coherent DR4 acc/NLS/RV.
6. Strict dtype=str re-check against code/agy_gamma/known_compact_objects.csv & data/published_exclusions.parquet & data/bh_two_body_orbit.parquet!
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
W8A_CACHE = REPO / "code/wave8/track8A/cache"
DATA = REPO / "data"
OUT = REPO / "code/wave8/track8A_rescue"
CACHE = OUT / "cache"
CACHE.mkdir(parents=True, exist_ok=True)


def load_strict_known_compact() -> tuple[set[int], dict[int, str]]:
    """Load known_compact_objects.csv strictly with dtype=str (NEVER float64!)."""
    p = REPO / "code/agy_gamma/known_compact_objects.csv"
    sids: set[int] = set()
    info: dict[int, str] = {}
    if not p.exists():
        print(f"WARNING: {p} not found!")
        return sids, info
    df_kc = pd.read_csv(p, dtype=str, keep_default_na=False)
    print(f"Loaded {p.name}: {len(df_kc)} rows, cols={list(df_kc.columns)}")
    id_cols = [c for c in df_kc.columns if "source_id" in c.lower() or "gaia" in c.lower() or "dr3" in c.lower() or "dr4" in c.lower()]
    for idx, row in df_kc.iterrows():
        line_no = idx + 2
        row_str = " | ".join(f"{c}={row[c]}" for c in df_kc.columns if row[c])[:240]
        for c in id_cols:
            val = row[c].strip()
            if val.isdigit() and len(val) >= 14:
                sid = int(val)
                sids.add(sid)
                if sid not in info:
                    info[sid] = f"L{line_no}: {row_str}"
    print(f"  Strict int64 unique Gaia source_ids in known_compact_objects.csv (explicit ID columns only): {len(sids)}")
    return sids, info


def main():
    df = pd.read_parquet(W8A_CACHE / "hgca_dr4_master.parquet")
    df["dr4_source_id"] = df["dr4_source_id"].astype("int64")
    df["HIP"] = df["HIP"].astype("int64")
    print(f"Master rows: {len(df)}")

    kc_sids, kc_info = load_strict_known_compact()
    pub_excl = pd.read_parquet(DATA / "published_exclusions.parquet")
    pub_sids = set(pub_excl["source_id"].astype("int64")) if "source_id" in pub_excl.columns else set()
    bh_pv = pd.read_parquet(DATA / "bh_two_body_orbit.parquet")
    bh_sids = set(bh_pv["source_id"].astype("int64"))

    df["in_kc_strict"] = df["dr4_source_id"].isin(kc_sids)
    df["in_pub_strict"] = df["dr4_source_id"].isin(pub_sids)
    df["in_bh_strict"] = df["dr4_source_id"].isin(bh_sids)
    df["drv_d4_hg"] = df["rv_dr4"] - df["RV"]

    # Check if any star in master differed between old in_known_compact and strict int64!
    if "in_known_compact" in df.columns:
        diff_kc = df["in_kc_strict"] != df["in_known_compact"].astype(bool)
        print(f"  in_known_compact vs strict int64 discrepancies across 115,167 stars: {int(diff_kc.sum())}")
        if diff_kc.sum() > 0:
            print(df.loc[diff_kc, ["HIP", "dr4_source_id", "k22_name", "in_known_compact", "in_kc_strict"]].head(20).to_string(index=False))

    spt = df["k22_sptype"].fillna("").astype(str)
    is_ob = spt.str.match(r"^\s*(O|B[0-9]|WN|WC)", case=False)
    is_sg_buggy = is_ob | spt.str.contains(r"Ia|Ib|Iab|II(?!I)", regex=True)
    is_sg_fixed = is_ob | spt.str.contains(r"(?<!I)(?:Ia|Ib|Iab|II)(?!I)", regex=True)
    # Also check II/III or II-III transition class (matched by fixed because II followed by / or -)
    is_ii_iii_trans = (~is_ob) & spt.str.contains(r"(?<!I)II[-/]III", regex=True)
    is_sg_allow_ii_iii = is_sg_fixed & (~is_ii_iii_trans)

    deleted_by_bug = is_sg_buggy & (~is_sg_fixed)
    print(f"\n=== REGEX BUG GLOBAL IMPACT ===")
    print(f"  Buggy regex flagged:         {int(is_sg_buggy.sum()):7d}")
    print(f"  Fixed regex flagged:         {int(is_sg_fixed.sum()):7d}")
    print(f"  Accidentally deleted (III):  {int(deleted_by_bug.sum()):7d} ({100.0 * deleted_by_bug.sum() / len(df):.2f}%)")
    print(f"  II/III or II-III transition: {int(is_ii_iii_trans.sum()):7d}")

    # Common Stage 1-3 masks
    m1 = (df["plx_corr"] > 0) & (df["plx_snr"] >= 5.0) & df["snr_pma_dr4"].notna() & df["dv_tan"].notna()
    m2 = m1 & (df["snr_pma_dr4"] >= 10.0) & (df["dv_tan"] >= 3.0)
    m3_15 = m2 & (df["m2_min_pma"] >= 1.5)
    m3_20 = m2 & (df["m2_min_pma"] >= 2.0)

    # Common Stage 5-7 masks
    clean_ipd_wds = (
        (~df["wds_close_5as"])
        & (~df["in_res_pair_supp"])
        & (df["astrometry_origin"] != "gaia_source_environment")
        & (df["nss_mult_pairs"].isna())
        & (df["ipd_frac_multi_peak"].fillna(0) <= 5)
        & (df["ipd_gof_harmonic_amplitude"].fillna(0) < 0.20)
    )
    short_nss2 = df["in_nss2"] & (df["nss2_period_d"].fillna(9999) < 1826.25)
    short_sb9 = df["in_sb9"] & (df["sb9_period_d"].fillna(9999) < 1826.25)
    is_sb2 = (
        (df["rv_assumed_sb2"].astype(str).str.lower() == "true")
        | (df["fraction_double_lined"].fillna(0) > 0.1)
        | (df["sb9_K2"].notna())
    )
    clean_orb = (~short_nss2) & (~df["in_nss2_supp"]) & (~short_sb9) & (~is_sb2) & (~df["in_nss_mult_orb"])
    not_excl_old = (~df["in_bh_pv"]) & (~df["in_pub_excl"]) & (~df["in_known_compact"])
    not_excl_strict = (~df["in_bh_strict"]) & (~df["in_pub_strict"]) & (~df["in_kc_strict"])

    # Build Buggy vs Fixed funnels for M1 <= 3.0, M2_min >= 1.5
    funnel = {}
    for label, sg_mask, excl_mask in [
        ("buggy_w8a", is_sg_buggy, not_excl_old),
        ("fixed_regex", is_sg_fixed, not_excl_old),
        ("fixed_strict_kc", is_sg_fixed, not_excl_strict),
        ("fixed_plus_II_III", is_sg_allow_ii_iii, not_excl_strict),
    ]:
        s4 = m3_15 & (df["m1_best"] <= 3.0) & (~sg_mask)
        s5 = s4 & clean_ipd_wds
        s6 = s5 & clean_orb
        s7 = s6 & excl_mask
        funnel[label] = {
            "stage0": int(len(df)),
            "stage1": int(m1.sum()),
            "stage2": int(m2.sum()),
            "stage3_1p5": int(m3_15.sum()),
            "stage3_2p0": int(m3_20.sum()),
            "stage4": int(s4.sum()),
            "stage5": int(s5.sum()),
            "stage6": int(s6.sum()),
            "stage7": int(s7.sum()),
        }
        print(f"\nFunnel [{label}]: S4={s4.sum()} -> S5={s5.sum()} -> S6={s6.sum()} -> S7={s7.sum()}")

    # Extract the exact 17 omitted Stage-7 low-mass Class III giants (and check strict_kc too!)
    s7_buggy = m3_15 & (df["m1_best"] <= 3.0) & (~is_sg_buggy) & clean_ipd_wds & clean_orb & not_excl_old
    s7_fixed = m3_15 & (df["m1_best"] <= 3.0) & (~is_sg_fixed) & clean_ipd_wds & clean_orb & not_excl_old
    omitted_low = df[s7_fixed & (~s7_buggy)].sort_values("m2_min_pma", ascending=False).copy()

    # Check if any II/III transition giant also enters Stage 7!
    s7_ii_iii = m3_15 & (df["m1_best"] <= 3.0) & is_ii_iii_trans & clean_ipd_wds & clean_orb & not_excl_old
    df_ii_iii = df[s7_ii_iii].sort_values("m2_min_pma", ascending=False).copy()

    print(f"\n=== ALL {len(omitted_low)} OMITTED STAGE-7 LOW-MASS (M1 <= 3.0, M2_min >= 1.5) CLASS III GIANTS ===")
    show_cols = [
        "HIP", "dr4_source_id", "k22_name", "k22_sptype", "gmag_dr4", "bp_rp", "plx_corr", "plx_snr",
        "snr_pma_dr4", "dv_tan", "m1_best", "m1_src", "m2_min_pma", "r_opt_au",
        "astrometry_origin", "ruwe_dr4", "acc_sig", "cos_pma_acc",
        "rv_dr4", "RV", "drv_d4_hg", "rvs_amp_rob", "rv_rgof_dr4", "in_nls", "nls_dvdt",
        "in_nss2", "nss2_period_d", "in_sb9", "sb9_period_d",
        "ipd_frac_multi_peak", "ipd_gof_harmonic_amplitude", "wds_n_15as", "wds_min_sep_as",
        "teff_gspspec_calib", "logg_gspspec_calib", "mh_gspspec_calib", "teff_gspphot", "logg_gspphot",
        "in_kc_strict", "in_pub_strict", "in_bh_strict",
    ]
    show_cols = [c for c in show_cols if c in df.columns]
    for i, (_, r) in enumerate(omitted_low.iterrows(), 1):
        kc_note = f" [KC_STRICT: {kc_info.get(int(r['dr4_source_id']), '')[:70]}]" if r["in_kc_strict"] else ""
        acc_s = f"acc={r['acc_sig']:.0f}s" if pd.notna(r["acc_sig"]) else "no_acc"
        rv_s = f"RV={r['rv_dr4']:+.1f}(amp={r['rvs_amp_rob']:.1f},dRV={r['drv_d4_hg']:+.1f})" if pd.notna(r["rv_dr4"]) else "no_RV"
        nss2_s = f"NSS2(P={r['nss2_period_d']/365.25:.1f}y)" if bool(r["in_nss2"]) else ""
        sb9_s = f"SB9(P={r['sb9_period_d']/365.25:.1f}y)" if bool(r["in_sb9"]) else ""
        nls_s = f"NLS({r['nls_dvdt']:+.2f})" if bool(r["in_nls"]) and pd.notna(r["nls_dvdt"]) else ""
        print(
            f"  [{i:2d}] HIP {int(r['HIP']):6d} | DR4={int(r['dr4_source_id']):19d} | {str(r['k22_name']):14s} | {str(r['k22_sptype']):10s} | "
            f"G={r['gmag_dr4']:5.2f} plx={r['plx_corr']:5.2f}({r['plx_snr']:4.0f}s) | M1={r['m1_best']:4.2f}({str(r['m1_src'])[:4]}) "
            f"M2min={r['m2_min_pma']:4.2f}@{r['r_opt_au']:2.0f}AU | SNR={r['snr_pma_dr4']:5.1f} dV={r['dv_tan']:5.1f} | "
            f"{str(r['astrometry_origin'])[:12]:12s} {acc_s:9s} | {rv_s:27s} {nss2_s} {sb9_s} {nls_s}{kc_note}"
        )

    print(f"\n=== CHECK II/III OR II-III TRANSITION GIANTS AT STAGE 7 (M1 <= 3.0, M2_min >= 1.5): N={len(df_ii_iii)} ===")
    if len(df_ii_iii) > 0:
        for i, (_, r) in enumerate(df_ii_iii.iterrows(), 1):
            print(
                f"  [T{i}] HIP {int(r['HIP']):6d} | DR4={int(r['dr4_source_id']):19d} | {str(r['k22_name']):14s} | {str(r['k22_sptype']):12s} | "
                f"G={r['gmag_dr4']:5.2f} M1={r['m1_best']:4.2f} M2min={r['m2_min_pma']:4.2f} SNR={r['snr_pma_dr4']:5.1f} dV={r['dv_tan']:5.1f} | {r['astrometry_origin']}"
            )

    # Verify Positive Control HIP 83714 (V934 Her / 4U 1700+24)!
    pc = df[df["HIP"] == 83714]
    print(f"\n=== POSITIVE CONTROL VERIFICATION: HIP 83714 (V934 Her / 4U 1700+24) ===")
    if len(pc) == 1:
        r = pc.iloc[0]
        print(f"  Found HIP 83714: DR4={int(r['dr4_source_id'])}, SpT={r['k22_sptype']}, M1={r['m1_best']:.2f}, M2_min={r['m2_min_pma']:.2f}, SNR={r['snr_pma_dr4']:.1f}")
        print(f"  Buggy S7={bool(s7_buggy.loc[pc.index[0]])} -> Fixed S7={bool(s7_fixed.loc[pc.index[0]])} | in_kc_strict={bool(r['in_kc_strict'])}")
        if int(r["dr4_source_id"]) in kc_info:
            print(f"  KC strict entry: {kc_info[int(r['dr4_source_id'])]}")
    else:
        print("  NOT FOUND in master!")

    # Also check ALL M1 > 3.0 Msun Class III giants omitted by buggy regex (M2_min >= 1.5, clean IPD/WDS/orb, not_excl)!
    s7_hi_buggy = m3_15 & (df["m1_best"] > 3.0) & (~is_sg_buggy) & clean_ipd_wds & clean_orb & not_excl_old
    s7_hi_fixed = m3_15 & (df["m1_best"] > 3.0) & (~is_sg_fixed) & clean_ipd_wds & clean_orb & not_excl_old
    omitted_hi = df[s7_hi_fixed & (~s7_hi_buggy)].sort_values("m2_min_pma", ascending=False).copy()
    print(f"\n=== OMITTED STAGE-7 HIGH-MASS (M1 > 3.0, M2_min >= 1.5) CLASS III GIANTS: N={len(omitted_hi)} ===")
    for i, (_, r) in enumerate(omitted_hi.iterrows(), 1):
        teff = r["teff_gspspec_calib"] if pd.notna(r["teff_gspspec_calib"]) else r["teff_gspphot"]
        acc_s = f"acc={r['acc_sig']:.0f}s" if pd.notna(r["acc_sig"]) else "no_acc"
        rv_s = f"RV={r['rv_dr4']:+.1f}(amp={r['rvs_amp_rob']:.1f},dRV={r['drv_d4_hg']:+.1f})" if pd.notna(r["rv_dr4"]) else "no_RV"
        nss2_s = f"NSS2(P={r['nss2_period_d']/365.25:.1f}y)" if bool(r["in_nss2"]) else ""
        print(
            f"  [H{i:2d}] HIP {int(r['HIP']):6d} | DR4={int(r['dr4_source_id']):19d} | {str(r['k22_name']):14s} | {str(r['k22_sptype']):10s} | "
            f"G={r['gmag_dr4']:5.2f} Teff={teff if pd.notna(teff) else -1:5.0f} | M1={r['m1_best']:4.2f}({str(r['m1_src'])[:4]}) "
            f"M2min={r['m2_min_pma']:5.2f} | SNR={r['snr_pma_dr4']:5.1f} dV={r['dv_tan']:5.1f} | "
            f"{str(r['astrometry_origin'])[:12]:12s} {acc_s:9s} | {rv_s:27s} {nss2_s}"
        )

    # Also check ALL M1 > 3.0 cool giants (Teff < 6500 K) regardless of whether they had 'III' (incl. II, no lum class) that were NOT in Wave 8A vetting_pool!
    vet = pd.read_parquet(W8A_CACHE / "vetting_pool.parquet")
    vet_hips = set(vet["HIP"].astype("int64"))
    teff_any = df["teff_gspspec_calib"].fillna(df["teff_gspphot"])
    cool_hi_unaudited = df[
        m3_20 & (df["m1_best"] > 3.0) & (~is_ob) & (teff_any < 6500) & (teff_any > 3500)
        & clean_ipd_wds & clean_orb & not_excl_old & (~df["HIP"].isin(vet_hips))
    ].sort_values("m2_min_pma", ascending=False).copy()
    print(f"\n=== ALL UNAUDITED COOL (3500-6500K) M1 > 3.0 CLEAN GIANTS (M2_min >= 2.0, NOT in W8A vetting_pool): N={len(cool_hi_unaudited)} ===")
    for i, (_, r) in enumerate(cool_hi_unaudited.iterrows(), 1):
        teff = r["teff_gspspec_calib"] if pd.notna(r["teff_gspspec_calib"]) else r["teff_gspphot"]
        print(
            f"  [C{i:2d}] HIP {int(r['HIP']):6d} | DR4={int(r['dr4_source_id']):19d} | {str(r['k22_name']):14s} | {str(r['k22_sptype']):12s} | "
            f"G={r['gmag_dr4']:5.2f} Teff={teff:5.0f} | M1={r['m1_best']:4.2f}({str(r['m1_src'])[:4]}) M2min={r['m2_min_pma']:5.2f} | "
            f"SNR={r['snr_pma_dr4']:5.1f} dV={r['dv_tan']:5.1f} | {r['astrometry_origin']} | amp={r['rvs_amp_rob']}"
        )

    # Also check Bonus Cohort (1.0 <= M2_min < 1.5 with coherent DR4 acc/NLS/RV >= 8 km/s) omitted by buggy regex!
    has_coh = (df["acc_sig"].fillna(0) >= 5.0) | df["in_nls"].astype(bool) | (df["rvs_amp_rob"].fillna(0) >= 8.0)
    b_omitted = df[
        m1 & (df["snr_pma_dr4"] >= 10.0) & (df["dv_tan"] >= 2.5)
        & (df["m2_min_pma"] >= 1.0) & (df["m2_min_pma"] < 1.5)
        & (df["m1_best"] <= 3.0) & deleted_by_bug
        & clean_ipd_wds & clean_orb & not_excl_old & has_coh
    ].sort_values("m2_min_pma", ascending=False).copy()
    print(f"\n=== BONUS COHORT OMITTED CLASS III GIANTS (1.0 <= M2_min < 1.5 + coh acc/NLS/RV>=8): N={len(b_omitted)} ===")
    for i, (_, r) in enumerate(b_omitted.head(25).iterrows(), 1):
        print(
            f"  [B{i:2d}] HIP {int(r['HIP']):6d} | DR4={int(r['dr4_source_id']):19d} | {str(r['k22_name']):14s} | {str(r['k22_sptype']):10s} | "
            f"M1={r['m1_best']:4.2f} M2min={r['m2_min_pma']:4.2f} SNR={r['snr_pma_dr4']:5.1f} dV={r['dv_tan']:4.1f} | "
            f"acc={r['acc_sig']} amp={r['rvs_amp_rob']} | {r['astrometry_origin']}"
        )

    # Also inspect the 23 buggy S7 stars vs the 21 Wave 8A audited (confirm why 23 vs 21!)
    s7_bug_df = df[s7_buggy].sort_values("m2_min_pma", ascending=False)
    in_vet = s7_bug_df["HIP"].isin(vet_hips)
    print(f"\n=== BUGGY S7 ({len(s7_bug_df)}) vs W8A VETTING POOL ({int(in_vet.sum())} in vet) ===")
    if (~in_vet).any():
        print("  Buggy S7 NOT in vetting_pool:")
        print(s7_bug_df.loc[~in_vet, ["HIP", "dr4_source_id", "k22_name", "k22_sptype", "m1_best", "m2_min_pma"]].to_string(index=False))

    # Save master candidate lists for Step 2!
    omitted_low.to_parquet(CACHE / "omitted_17_low_m1_classIII.parquet", index=False)
    omitted_hi.to_parquet(CACHE / "omitted_hi_m1_classIII.parquet", index=False)
    df_ii_iii.to_parquet(CACHE / "omitted_ii_iii_trans_low_m1.parquet", index=False)
    b_omitted.to_parquet(CACHE / "omitted_bonus_1p0_1p5_classIII.parquet", index=False)
    cool_hi_unaudited.to_parquet(CACHE / "unaudited_cool_hi_m1.parquet", index=False)

    summary = {
        "master_rows": int(len(df)),
        "buggy_flagged": int(is_sg_buggy.sum()),
        "fixed_flagged": int(is_sg_fixed.sum()),
        "accidentally_deleted_classIII": int(deleted_by_bug.sum()),
        "accidentally_deleted_pct": round(100.0 * deleted_by_bug.sum() / len(df), 3),
        "funnel": funnel,
        "omitted_low_count": int(len(omitted_low)),
        "omitted_low_hips": [int(x) for x in omitted_low["HIP"].tolist()],
        "omitted_low_sids": [int(x) for x in omitted_low["dr4_source_id"].tolist()],
        "omitted_ii_iii_count": int(len(df_ii_iii)),
        "omitted_ii_iii_hips": [int(x) for x in df_ii_iii["HIP"].tolist()],
        "omitted_hi_count": int(len(omitted_hi)),
        "omitted_hi_hips": [int(x) for x in omitted_hi["HIP"].tolist()],
        "cool_hi_unaudited_count": int(len(cool_hi_unaudited)),
        "cool_hi_unaudited_hips": [int(x) for x in cool_hi_unaudited["HIP"].tolist()],
        "bonus_1p0_1p5_count": int(len(b_omitted)),
        "positive_control_hip83714_recovered": bool(83714 in set(omitted_low["HIP"])),
        "kc_strict_hits_in_omitted_low": {
            str(int(r["HIP"])): kc_info[int(r["dr4_source_id"])]
            for _, r in omitted_low[omitted_low["in_kc_strict"]].iterrows()
        },
        "kc_strict_hits_in_omitted_hi": {
            str(int(r["HIP"])): kc_info[int(r["dr4_source_id"])]
            for _, r in omitted_hi[omitted_hi["in_kc_strict"]].iterrows()
        },
    }
    (CACHE / "step1_rescreen_summary.json").write_text(json.dumps(summary, indent=2))
    print(f"\nSaved Step 1 outputs to {CACHE}")


if __name__ == "__main__":
    main()
