#!/usr/bin/env python3
"""Wave 10B — Step 1C: Unified Short-Period (P_in < 365 d) Massive Dark Outer-Tertiary Hunter
combining BOTH `nss_two_body_orbit` AND `nss_multiple_orbits` (`SB1TrendSB1`, `SB2TrendSB1`,
`OrbitalAlternativeJerk`, `OrbitalAcceleration`, `SB1SB1`, etc.!) across ALL 115,167 HGCA-DR4 stars!

Why include `nss_multiple_orbits`? Because `SB1TrendSB1` / `OrbitalAlternativeJerk` means Gaia DR4
detected a short-period inner binary PLUS an UNSOLVED outer RV/astrometric trend — NEVER solved for
outer companion mass M3! Combining with 26.7-yr HGCA-DR4 immediately reveals whether M3 > 2-5 Msun!
"""
from __future__ import annotations

import json
from pathlib import Path
import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[3]
CACHE = REPO / "code/wave10/track10B_dark_tertiaries/cache"
DATA = REPO / "data"
W8A = REPO / "code/wave8/track8A/cache"
FIREWALL = REPO / "outputs/data_release/firewall/known_compact_objects.csv"

AU_YR_TO_KMS = 4.740470463533349


def solve_m3_circular(dv_kms: float, M_in: float, P_yr: float) -> float:
    if not np.isfinite(dv_kms) or dv_kms <= 0 or not np.isfinite(M_in) or M_in <= 0:
        return np.nan
    target = dv_kms * (P_yr ** (1.0 / 3.0)) / 29.7847
    lo, hi = 1e-4, 200.0
    if hi / ((M_in + hi) ** (2.0 / 3.0)) < target:
        return 200.0
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        if mid / ((M_in + mid) ** (2.0 / 3.0)) < target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def main():
    master = pd.read_parquet(W8A / "hgca_dr4_master.parquet")
    master["sid_str"] = master["dr4_source_id"].astype("Int64").astype(str)
    valid_sids = set(master["sid_str"][master["dr4_source_id"].notna()])

    # Firewall strict int64
    fw = pd.read_csv(FIREWALL, dtype=str, low_memory=False)
    compact_ids = set()
    for c in fw.columns:
        if any(k in c.lower() for k in ("source_id", "gaia", "dr3", "dr4", "dr2")):
            for v in fw[c].dropna().astype(str).str.strip():
                if v.isdigit() and len(v) >= 14:
                    compact_ids.add(v)

    # Load nss_multiple_orbits (+ supp) with P_in < 365 d!
    m_rows = []
    for fname, tag in [("nss_multiple_orbits.parquet", "mult_main"), ("nss_multiple_orbits_supp.parquet", "mult_supp")]:
        p = DATA / fname
        if not p.exists():
            continue
        dm = pd.read_parquet(p)
        dm["sid_str"] = dm["source_id"].astype("int64").astype(str)
        sub = dm[dm["sid_str"].isin(valid_sids) & (dm["period"] > 0) & (dm["period"] < 365.0)].copy()
        sub["src_tbl"] = tag
        m_rows.append(sub)
    nm = pd.concat(m_rows, ignore_index=True) if m_rows else pd.DataFrame()
    print(f"nss_multiple_orbits (main+supp) x HGCA with P_in < 365 d: {len(nm)} rows ({nm['sid_str'].nunique()} unique)", flush=True)
    if len(nm) > 0:
        print("  Solution types:", nm["solution_type"].value_counts().to_dict(), flush=True)

    # Merge with master!
    dfm = nm.sort_values("significance", ascending=False).drop_duplicates("sid_str").merge(master, on="sid_str", how="inner", suffixes=("_m", ""))
    # Filter reliable plx, SNR_pma > 10, dv_tan > 3.0 km/s, no WDS<5", no firewall!
    # Also compute conservative inner chord max!
    P_in_yr = dfm["period"].to_numpy(dtype=float) / 365.25
    plx_c = dfm["plx_corr"].to_numpy(dtype=float)
    a0_m = pd.to_numeric(dfm.get("semi_major_axis", np.nan), errors="coerce").to_numpy(dtype=float)
    a0_est = np.where(np.isfinite(a0_m) & (a0_m > 0), a0_m, 0.5 * ((3.0 * P_in_yr**2) ** (1.0 / 3.0)) * np.maximum(plx_c, 0.0))
    dpm_ch = 2.0 * a0_est / 26.7
    dpm_net = np.maximum(0.0, dfm["dpm_tot"].to_numpy(dtype=float) - dpm_ch)
    e_along = np.sqrt((dfm["dpm_ra"] * dfm["e_dpm_ra"])**2 + (dfm["dpm_de"] * dfm["e_dpm_de"])**2) / np.maximum(dfm["dpm_tot"], 1e-9)
    dfm["snr_net"] = dpm_net / np.maximum(e_along, 1e-6)
    dfm["dv_net"] = np.where(plx_c > 0.2, AU_YR_TO_KMS * dpm_net / plx_c, np.nan)
    dfm["chord_rat"] = dfm["dpm_tot"] / np.maximum(dpm_ch, 1e-6)
    m1 = pd.to_numeric(dfm["m1_best"], errors="coerce").fillna(1.2).clip(0.5, 15.0).to_numpy(dtype=float)
    dfm["M_in_est"] = 1.5 * m1
    dfm["M3_10y"] = [solve_m3_circular(dv, mi, 10.0) for dv, mi in zip(dfm["dv_net"], dfm["M_in_est"])]
    dfm["M3_25y"] = [solve_m3_circular(dv, mi, 25.0) for dv, mi in zip(dfm["dv_net"], dfm["M_in_est"])]
    dfm["in_fw"] = dfm["sid_str"].isin(compact_ids)

    ok_m = (
        (dfm["plx_corr"] > 0.2) & (dfm["plx_snr"] > 10.0)
        & (~dfm["unreliable_astrometry"].astype(str).str.lower().isin(["true", "1"]))
        & (dfm["snr_net"] > 10.0) & (dfm["dv_net"] > 3.0)
        & (dfm["chord_rat"] >= 2.0)
        & (~dfm["wds_close_5as"].fillna(False).astype(bool))
        & (~dfm["in_fw"])
        & (dfm["gmag_dr4"] >= 3.5)
    )
    sub_m = dfm[ok_m].sort_values("dv_net", ascending=False).copy()
    print(f"\n=== CLEAN nss_multiple_orbits (P_in<365d, SNR>10, dv>3 km/s, no WDS<5\", no FW): N={len(sub_m)} ===", flush=True)
    for i, (_, r) in enumerate(sub_m.head(35).iterrows(), 1):
        acc_s = f"{r['acc_sig']:.0f}" if pd.notna(r["acc_sig"]) else "-"
        p2 = r.get("period2", np.nan)
        p2_s = f"{p2:.0f}d" if pd.notna(p2) else "-"
        print(f" {i:2d}. HIP {int(r['HIP']):6d} ({r['sid_str']}) | {str(r['k22_sptype'])[:11]:11s} G={r['gmag_dr4']:5.2f} d={r['dist_pc']:4.0f}pc M1={r['m1_best']:4.2f} | "
              f"{str(r['solution_type'])[:18]:18s} P1={r['period']:5.1f}d P2={p2_s:>5s} | "
              f"SNR={r['snr_net']:5.1f} dv={r['dv_net']:5.2f} | M3_10/25={r['M3_10y']:4.2f}/{r['M3_25y']:4.2f} | acc={acc_s:>3s} w15={int(r['wds_n_15as'] or 0)} sb9={int(bool(r['in_sb9']))}", flush=True)

    # Now combine CLEAN nss_two_body_orbit (step1_clean_candidates) + CLEAN nss_multiple_orbits (sub_m)
    # and rank ALL unique short-period stars by DARK-COMPANION POTENTIAL:
    # Score specifically highlights: (a) M3_25y / M1 > 1.0 (i.e. outer companion MORE MASSIVE than primary!!),
    # (b) dv_net > 4.5 km/s (massive kick!), and (c) clean low/intermediate-mass dwarfs/giants where a >1.5-3 Msun outer MS star would GLOW blatantly!
    c1 = pd.read_parquet(CACHE / "step1_clean_candidates.parquet")
    c1["channel"] = "nss2_" + c1["solution_type"].astype(str)
    c1 = c1.rename(columns={"dv_tan_net_kms": "dv_net", "M3_circ_10yr": "M3_10y", "M3_circ_25yr": "M3_25y"})
    c2 = sub_m.copy()
    c2["channel"] = "mult_" + c2["solution_type"].astype(str)

    common_cols = [
        "HIP", "sid_str", "k22_name", "k22_sptype", "ra_dr4", "dec_dr4", "gmag_dr4", "bprp_dr4",
        "plx_corr", "plx_snr", "dist_pc", "M_G_abs", "m1_best", "M_in_est", "teff_gs", "logg_gs",
        "astrometry_origin", "ruwe_dr4", "ipd_gof_harmonic_amplitude", "channel", "period",
        "snr_net", "dv_net", "M3_10y", "M3_25y", "acc_sig", "acc_mag", "cos_pma_acc",
        "nls_dvdt", "wds_n_15as", "in_sb9", "sb9_period_d",
    ]
    comb = pd.concat([c1[[c for c in common_cols if c in c1.columns]], c2[[c for c in common_cols if c in c2.columns]]], ignore_index=True)
    comb = comb.sort_values("dv_net", ascending=False).drop_duplicates("sid_str").reset_index(drop=True)
    comb["q3_over_m1_25y"] = comb["M3_25y"] / comb["m1_best"].clip(0.5)
    comb["q3_over_m1_10y"] = comb["M3_10y"] / comb["m1_best"].clip(0.5)

    print(f"\n=== UNIFIED TOP 25 HIGHEST DARK-TERTIARY RATIO (M3_25y / M1) ACROSS ALL {len(comb)} CLEAN SHORT-P HITS ===", flush=True)
    top_q = comb.sort_values("q3_over_m1_25y", ascending=False).head(25)
    for i, (_, r) in enumerate(top_q.iterrows(), 1):
        acc_s = f"{r['acc_sig']:.0f}" if pd.notna(r["acc_sig"]) else "-"
        print(f" {i:2d}. HIP {int(r['HIP']):6d} ({r['sid_str']}) | {str(r['k22_sptype'])[:11]:11s} G={r['gmag_dr4']:5.2f} d={r['dist_pc']:4.0f}pc M1={r['m1_best']:4.2f} | "
              f"{str(r['channel'])[:20]:20s} P={r['period']:5.1f}d | SNR={r['snr_net']:5.1f} dv={r['dv_net']:5.2f} | "
              f"M3_10/25={r['M3_10y']:4.2f}/{r['M3_25y']:4.2f} (M3/M1={r['q3_over_m1_25y']:.2f}!) | acc={acc_s:>3s} w15={int(r['wds_n_15as'] or 0)} sb9={int(bool(r['in_sb9']))}", flush=True)

    comb.to_parquet(CACHE / "step1c_unified_clean_short_p_hits.parquet", index=False)
    print(f"\nSaved unified {len(comb)} clean short-P outer-PMa hits -> step1c_unified_clean_short_p_hits.parquet", flush=True)


if __name__ == "__main__":
    main()
