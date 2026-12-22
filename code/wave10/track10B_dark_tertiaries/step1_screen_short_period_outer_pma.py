#!/usr/bin/env python3
"""Wave 10B — Step 1: Complete All-Sky Screening of ALL Short-Period (P_in < 365 d)
Gaia DR4 NSS Inner Binaries x Hipparcos-Gaia DR4 (HGCA-DR4) for Massive Dark Outer Tertiaries!

Strict Dual-Red-Team Rules:
  - dtype=str / int64 ONLY for all Gaia source_ids (ZERO float64 truncation!)
  - Direct individual-epoch Brandt HGCA coordinates (NO double-propagation from J2016.0!)
  - Official Gaia DR4 tentative_parallax_bias (`plx_corr`)
  - Conservative worst-case inner-orbit chord-leakage subtraction (`2 a_0 / dt_baseline`)
  - Immediate local cross-check against WDS, SB9, Gaia DR4 nss_multiple_orbits,
    nss_acceleration_astro, nss_non_linear_spectro, and strict int64 known_compact_objects.csv!
  - Always includes Codex-flagged targets HIP 21599, HIP 108551, HIP 257 for full inspection.
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[3]
W8A = REPO / "code/wave8/track8A/cache"
DATA = REPO / "data"
FIREWALL = REPO / "outputs/data_release/firewall/known_compact_objects.csv"
OUT_DIR = REPO / "code/wave10/track10B_dark_tertiaries"
CACHE = OUT_DIR / "cache"
CACHE.mkdir(parents=True, exist_ok=True)

AU_YR_TO_KMS = 4.740470463533349
CODEX_FLAGS = {21599, 108551, 257, 66081, 56582}


def solve_m3_circular(dv_kms: float, M_in: float, P_yr: float, factor: float = 1.0) -> float:
    """Solve v_bary * factor = dv_kms for outer tertiary mass M3 (Msun) on a circular orbit of period P_yr:
    29.7847 * factor * M3 / ((M_in + M3)^(2/3) * P_yr^(1/3)) = dv_kms.
    """
    if not np.isfinite(dv_kms) or dv_kms <= 0 or not np.isfinite(M_in) or M_in <= 0:
        return np.nan
    target = dv_kms * (P_yr ** (1.0 / 3.0)) / (29.7847 * factor)
    # Monotonic in M3: f(M3) = M3 / (M_in + M3)^(2/3)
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


def load_known_compact_ids() -> set[str]:
    """Strict dtype=str int64 loader for known_compact_objects.csv (all Gaia/HIP columns)."""
    df = pd.read_csv(FIREWALL, dtype=str, low_memory=False)
    ids: set[str] = set()
    for c in df.columns:
        cl = c.lower()
        if any(k in cl for k in ("source_id", "gaia", "dr3", "dr4", "dr2")):
            vals = df[c].dropna().astype(str).str.strip()
            for v in vals:
                if v.isdigit() and len(v) >= 14:
                    ids.add(v)
    return ids


def main():
    t0 = time.time()
    print("=== Wave 10B Step 1: Screening ALL P_in < 365 d Gaia DR4 NSS x HGCA-DR4 ===", flush=True)

    master = pd.read_parquet(W8A / "hgca_dr4_master.parquet")
    master["dr4_sid_str"] = master["dr4_source_id"].astype("Int64").astype(str)
    valid_sids = set(master["dr4_sid_str"][master["dr4_source_id"].notna()])
    print(f"Loaded hgca_dr4_master: {len(master):,} stars ({len(valid_sids):,} valid DR4 IDs)", flush=True)

    # Load BOTH main and supplementary Gaia DR4 nss_two_body_orbit (filtering strictly to HGCA IDs & P < 365 d!)
    cols_keep = [
        "source_id", "solution_type", "original_solution_types", "period", "period_error",
        "eccentricity", "eccentricity_error", "significance", "gof", "flags",
        "semi_major_axis", "semi_major_axis_error", "inclination", "inclination_error",
        "semi_amplitude_primary", "semi_amplitude_primary_error",
        "semi_amplitude_secondary", "semi_amplitude_secondary_error",
        "mass_function", "pmra", "pmra_error", "pmdec", "pmdec_error",
        "parallax", "parallax_error", "rv_n_good_obs_primary", "rv_n_good_obs_secondary",
        "astrometric_n_good_obs_al", "a_thiele_innes", "b_thiele_innes", "f_thiele_innes", "g_thiele_innes",
    ]
    nss_frames = []
    for fname, tag in [("nss_two_body_orbit.parquet", "main"), ("nss_two_body_orbit_supp.parquet", "supp")]:
        p = DATA / fname
        if not p.exists():
            continue
        df_n = pd.read_parquet(p, columns=[c for c in cols_keep if c in pd.read_parquet(p, columns=["source_id"]).columns or True])
        # Safe column subsetting via pyarrow schema
        import pyarrow.parquet as pq
        avail = set(pq.read_schema(p).names)
        use_c = [c for c in cols_keep if c in avail]
        df_n = pd.read_parquet(p, columns=use_c)
        df_n["sid_str"] = df_n["source_id"].astype("int64").astype(str)
        sub = df_n[df_n["sid_str"].isin(valid_sids)].copy()
        sub["nss_table"] = tag
        nss_frames.append(sub)
        print(f"  {fname}: {len(df_n):,} total -> {len(sub):,} in HGCA ({int((sub['period'] < 365.0).sum()):,} with P < 365 d)", flush=True)

    nss_all = pd.concat(nss_frames, ignore_index=True)
    # Count unique HGCA stars with P_in < 365 d (main only vs main+supp)
    nss_short_main = nss_all[(nss_all["nss_table"] == "main") & (nss_all["period"] < 365.0) & (nss_all["period"] > 0.0)].copy()
    nss_short = nss_all[(nss_all["period"] < 365.0) & (nss_all["period"] > 0.0)].copy()
    print(f"Unique HGCA stars with P_in < 365 d: main={nss_short_main['sid_str'].nunique():,}, main+supp={nss_short['sid_str'].nunique():,}", flush=True)

    # Also check nss_multiple_orbits (main + supp) & nss_masses!
    mult_ids: set[str] = set()
    for fname in ("nss_multiple_orbits.parquet", "nss_multiple_orbits_supp.parquet"):
        p = DATA / fname
        if p.exists():
            dm = pd.read_parquet(p, columns=["source_id"])
            mult_ids.update(dm["source_id"].astype("int64").astype(str))
    compact_ids = load_known_compact_ids()
    print(f"Loaded firewall: {len(compact_ids):,} compact-object IDs, {len(mult_ids):,} nss_multiple_orbits IDs", flush=True)

    # For each unique source_id in nss_short, pick the BEST inner solution:
    # Priority: main > supp, AstroSpectroSB2/SB1 > Orbital > SB2/SB1 > Eclipsing, highest significance!
    sol_prio = {
        "AstroSpectroSB2": 10, "AstroSpectroSB1": 9, "Orbital": 8,
        "OrbitalAlternative": 7, "OrbitalTargetedSearch": 7, "OrbitalPoorlyConstrained": 6,
        "SB2": 5, "SB2C": 5, "SB1": 4, "SB1C": 4, "EclipsingSpectro": 4,
        "EclipsingBinary": 3, "VIMF": 2,
    }
    nss_short["prio"] = nss_short["solution_type"].map(lambda s: sol_prio.get(str(s), 1)) + np.where(nss_short["nss_table"] == "main", 20, 0)
    # Also record ALL solution types for that source_id (e.g., if it ALSO has a longer-period row in nss_all!)
    all_sols_by_sid = nss_all.groupby("sid_str").apply(
        lambda g: "; ".join(f"{r['solution_type']}({r['period']:.1f}d,{r['nss_table']})" for _, r in g.iterrows()),
        include_groups=False,
    ).to_dict()
    has_long_nss = set(nss_all.loc[nss_all["period"] >= 365.0, "sid_str"])

    best_in = nss_short.sort_values(["prio", "significance"], ascending=[False, False]).drop_duplicates("sid_str").copy()
    best_in["all_nss_solutions"] = best_in["sid_str"].map(all_sols_by_sid)
    best_in["has_long_nss_row"] = best_in["sid_str"].isin(has_long_nss)

    # Compute exact inner photocenter semi-major axis a0_in_mas (directly from semi_major_axis or Thiele-Innes!)
    a0_cat = pd.to_numeric(best_in["semi_major_axis"], errors="coerce")
    # Compute Thiele-Innes semi-major axis if semi_major_axis is missing
    A = pd.to_numeric(best_in.get("a_thiele_innes", np.nan), errors="coerce")
    B = pd.to_numeric(best_in.get("b_thiele_innes", np.nan), errors="coerce")
    F = pd.to_numeric(best_in.get("f_thiele_innes", np.nan), errors="coerce")
    G = pd.to_numeric(best_in.get("g_thiele_innes", np.nan), errors="coerce")
    u_ti = 0.5 * (A**2 + B**2 + F**2 + G**2)
    v_ti = A * G - B * F
    a0_ti = np.sqrt(np.maximum(0.0, u_ti + np.sqrt(np.maximum(0.0, u_ti**2 - v_ti**2))))
    best_in["a0_in_mas"] = np.where(np.isfinite(a0_cat) & (a0_cat > 0), a0_cat, a0_ti)

    # Merge with hgca_dr4_master!
    df = best_in.merge(master, left_on="sid_str", right_on="dr4_sid_str", how="inner", suffixes=("_in", ""))
    print(f"Merged P_in < 365 d NSS x HGCA-DR4 table: {len(df):,} unique stars", flush=True)

    # Compute EXACT inner-orbit chord-leakage upper bound (2 * a0_in / dt_baseline)
    dt_base = 2017.5 - 0.5 * (df["EpochRAhip"].to_numpy(dtype=float) + df["EpochDEhip"].to_numpy(dtype=float))
    # For pure SB1/SB2 with no astrometric a0, estimate upper bound on a0 from K1 (or a_tot for M_in~3 Msun at P_in)!
    P_in_yr = df["period"].to_numpy(dtype=float) / 365.25
    e_in = np.clip(pd.to_numeric(df["eccentricity"], errors="coerce").fillna(0.0).to_numpy(dtype=float), 0.0, 0.95)
    K1_in = pd.to_numeric(df["semi_amplitude_primary"], errors="coerce").to_numpy(dtype=float)
    plx_c = df["plx_corr"].to_numpy(dtype=float)
    # a1_sini in AU = K1 * P_yr * sqrt(1-e^2) / (2*pi*4.74047)
    a1_sini_au = K1_in * P_in_yr * np.sqrt(1.0 - e_in**2) / (2.0 * np.pi * AU_YR_TO_KMS)
    # Conservative a0_est when a0_in_mas is NaN: max(2 * a1_sini * plx, 0.5 * (3 * P_yr^2)^(1/3) * plx)
    a0_est_sb = np.where(np.isfinite(a1_sini_au), 2.0 * a1_sini_au * np.maximum(plx_c, 0.0), 0.5 * ((3.0 * P_in_yr**2) ** (1.0 / 3.0)) * np.maximum(plx_c, 0.0))
    a0_use = np.where(np.isfinite(df["a0_in_mas"].to_numpy(dtype=float)) & (df["a0_in_mas"].to_numpy(dtype=float) > 0),
                      df["a0_in_mas"].to_numpy(dtype=float), a0_est_sb)
    df["a0_in_used_mas"] = a0_use
    df["dpm_chord_max_mas_yr"] = 2.0 * a0_use / np.maximum(dt_base, 20.0)

    # IMPORTANT: Check WHICH DR4 proper motion hgca_dr4_master used!
    # If astrometry_origin == 'nss_two_body_orbit', master's dpm_ra/dpm_de ALREADY uses the NSS barycentric PM!
    # If astrometry_origin == 'all_source_astrometry' or 'nss_acceleration_astro', master uses all_source / acc PM!
    # Compute net outer PMa after subtracting worst-case inner chord leakage (BOTH linear & quadrature conservative!)
    dpm_tot = df["dpm_tot"].to_numpy(dtype=float)
    e_dpm = np.hypot(df["e_dpm_ra"].to_numpy(dtype=float), df["e_dpm_de"].to_numpy(dtype=float)) / np.sqrt(2.0)
    # Exact directional error along dpm vector:
    dpm_ra = df["dpm_ra"].to_numpy(dtype=float)
    dpm_de = df["dpm_de"].to_numpy(dtype=float)
    e_ra = df["e_dpm_ra"].to_numpy(dtype=float)
    e_de = df["e_dpm_de"].to_numpy(dtype=float)
    e_along = np.sqrt((dpm_ra * e_ra)**2 + (dpm_de * e_de)**2) / np.maximum(dpm_tot, 1e-9)

    dpm_net = np.maximum(0.0, dpm_tot - df["dpm_chord_max_mas_yr"].to_numpy(dtype=float))
    snr_net = dpm_net / np.maximum(e_along, 1e-6)
    dv_net = np.where(plx_c > 0.05, AU_YR_TO_KMS * dpm_net / plx_c, np.nan)
    df["dpm_net_mas_yr"] = dpm_net
    df["snr_net"] = snr_net
    df["dv_tan_net_kms"] = dv_net
    df["chord_ratio"] = dpm_tot / np.maximum(df["dpm_chord_max_mas_yr"].to_numpy(dtype=float), 1e-6)

    # Also compute Hipparcos instantaneous PMa vs HG4 chord (independent check of outer motion at 1991!)
    dpm_hip_ra = df["pmRAhip"].to_numpy(dtype=float) - df["pmra_hg4"].to_numpy(dtype=float)
    dpm_hip_de = df["pmDEhip"].to_numpy(dtype=float) - df["pmdec_hg4"].to_numpy(dtype=float)
    e_hip_ra = np.hypot(df["e_pmRAhip"].to_numpy(dtype=float), df["e_pmRAhg"].to_numpy(dtype=float))
    e_hip_de = np.hypot(df["e_pmDEhip"].to_numpy(dtype=float), df["e_pmDEhg"].to_numpy(dtype=float))
    df["snr_hip_pma"] = np.hypot(dpm_hip_ra / np.maximum(e_hip_ra, 1e-4), dpm_hip_de / np.maximum(e_hip_de, 1e-4))
    # Cosine between DR4 PMa and Hipparcos PMa (for P_out ~ 30-100 yr, they often oppose or bend cleanly!)
    df["cos_dr4_hip"] = (dpm_ra * dpm_hip_ra + dpm_de * dpm_hip_de) / (np.maximum(dpm_tot, 1e-9) * np.maximum(np.hypot(dpm_hip_ra, dpm_hip_de), 1e-9))

    # Estimate inner binary total mass M_in (conservatively 1.5 * m1_best for SB1/Orbital, 1.8 * m1_best for SB2!)
    m1_est = pd.to_numeric(df["m1_best"], errors="coerce").fillna(1.2).clip(0.5, 15.0).to_numpy(dtype=float)
    is_sb2 = df["solution_type"].astype(str).str.contains("SB2") | (pd.to_numeric(df["fraction_double_lined"], errors="coerce").fillna(0) > 0.1)
    M_in_est = np.where(is_sb2, 1.8 * m1_est, 1.4 * m1_est)
    df["M_in_est"] = M_in_est

    # Estimate dynamical minimum outer tertiary mass M3_min at P_out = 10 yr, 25 yr, and 50 yr!
    df["M3_circ_10yr"] = [solve_m3_circular(dv, mi, 10.0, 1.0) for dv, mi in zip(dv_net, M_in_est)]
    df["M3_circ_25yr"] = [solve_m3_circular(dv, mi, 25.0, 1.0) for dv, mi in zip(dv_net, M_in_est)]
    df["M3_circ_50yr"] = [solve_m3_circular(dv, mi, 50.0, 1.0) for dv, mi in zip(dv_net, M_in_est)]
    df["M3_ecc_opt"] = [solve_m3_circular(dv, mi, 25.0, 1.5) for dv, mi in zip(dv_net, M_in_est)]

    # Local flags
    df["in_firewall_int64"] = df["sid_str"].isin(compact_ids)
    df["in_mult_orb_local"] = df["sid_str"].isin(mult_ids) | df["in_nss_mult_orb"].fillna(False).astype(bool) | df["in_nss_mult_orb_supp"].fillna(False).astype(bool)
    df["is_codex_flag"] = df["HIP"].isin(CODEX_FLAGS)

    # Summary funnel counts!
    m_plx = (df["plx_corr"] > 0.2) & (df["plx_snr"] > 10.0) & (~df["unreliable_astrometry"].fillna(False).astype(bool))
    m_snr10 = m_plx & (df["snr_net"] > 10.0)
    m_dv3 = m_snr10 & (df["dv_tan_net_kms"] > 3.0)
    m_clean_wds = m_dv3 & (~df["wds_close_5as"].fillna(False).astype(bool)) & (~df["in_mult_orb_local"]) & (~df["in_res_pair_supp"].fillna(False).astype(bool)) & (~df["in_firewall_int64"])
    # Also check clean WDS > 15" (no WDS companion at all within 15")!
    m_zero_wds = m_clean_wds & (df["wds_n_15as"].fillna(0) == 0)

    print("\n=== SCREENING FUNNEL (ALL P_in < 365 d NSS x HGCA-DR4) ===")
    print(f"  Total unique P_in < 365 d NSS x HGCA-DR4 stars : {len(df):5d}")
    print(f"  Reliable plx (plx>0.2, SNR>10, astro reliable) : {int(m_plx.sum()):5d}")
    print(f"  + Conservative net outer PMa SNR_net > 10      : {int(m_snr10.sum()):5d}")
    print(f"  + Net tangential kick dv_tan_net > 3.0 km/s    : {int(m_dv3.sum()):5d}")
    print(f"  + Clean (no WDS<5\", no mult_orb, no compact)   : {int(m_clean_wds.sum()):5d}")
    print(f"  + Zero WDS within 15\"                          : {int(m_zero_wds.sum()):5d}")
    print(f"    of which main-table NSS (not supp-only)      : {int((m_clean_wds & (df['nss_table']=='main')).sum()):5d}")
    print(f"    of which have DR4 acc_sig > 5 or nls_dvdt!   : {int((m_clean_wds & ((df['acc_sig'].fillna(0) > 5) | df['in_nls'].fillna(False))).sum()):5d}")

    # Inspect ALL Codex-flagged targets first!
    print("\n=== CODEX-FLAGGED SHORT-PERIOD TARGETS ===")
    cdf = df[df["is_codex_flag"]].sort_values("dv_tan_net_kms", ascending=False)
    for _, r in cdf.iterrows():
        print(f"  HIP {int(r['HIP']):6d} ({r['sid_str']}) | {r['k22_sptype']} G={r['gmag_dr4']:.2f} M1={r['m1_best']:.2f} | "
              f"{r['solution_type']}({r['nss_table']}) P={r['period']:.1f}d a0={r['a0_in_used_mas']:.2f}m | "
              f"SNR_net={r['snr_net']:.1f} dv_net={r['dv_tan_net_kms']:.2f} km/s (chord_rat={r['chord_ratio']:.1f}x) | "
              f"M3(25y)={r['M3_circ_25yr']:.2f} acc={r['acc_sig']} nls={r['nls_dvdt']} wds15={r['wds_n_15as']} sb9={r['in_sb9']}", flush=True)

    # Print TOP 40 clean candidates ranked by M3_circ_25yr (and separately top 25 by dv_tan_net_kms with M1 <= 3.0!)
    clean_df = df[m_clean_wds].copy()
    # Exclude obviously corrupt/saturated stars (G < 3.5 or chord_ratio < 2.0)
    clean_df = clean_df[(clean_df["gmag_dr4"] >= 3.5) & (clean_df["chord_ratio"] >= 2.0)].copy()

    print(f"\n=== TOP 35 CLEAN CANDIDATES (ALL MASSES, SNR_net>10, dv_net>3 km/s, chord>=2x) BY dv_tan_net ===")
    top_all = clean_df.sort_values("dv_tan_net_kms", ascending=False).head(35)
    for i, (_, r) in enumerate(top_all.iterrows(), 1):
        acc_s = f"{r['acc_sig']:.0f}" if pd.notna(r["acc_sig"]) else "-"
        nls_s = f"{r['nls_dvdt']:+.2f}" if pd.notna(r["nls_dvdt"]) else "-"
        sp = str(r["k22_sptype"])[:12]
        print(f" {i:2d}. HIP {int(r['HIP']):6d} ({r['sid_str']}) | {sp:12s} G={r['gmag_dr4']:5.2f} d={r['dist_pc']:5.0f}pc M1={r['m1_best']:4.2f} | "
              f"{r['solution_type'][:15]:15s}({r['nss_table'][0]}) P={r['period']:6.1f}d | "
              f"SNR={r['snr_net']:5.1f} dv={r['dv_tan_net_kms']:5.2f} ({r['chord_ratio']:4.1f}x) | "
              f"M3_10/25={r['M3_circ_10yr']:4.2f}/{r['M3_circ_25yr']:4.2f} | acc={acc_s:>4s} nls={nls_s:>6s} w15={int(r['wds_n_15as'] or 0)} sb9={int(bool(r['in_sb9']))} long={int(r['has_long_nss_row'])}", flush=True)

    print(f"\n=== TOP 25 CLEAN LOW/INTERMEDIATE-MASS CANDIDATES (M1 <= 2.5 Msun, main NSS, zero WDS<5\") BY M3_circ_25yr ===")
    low_df = clean_df[(clean_df["m1_best"] <= 2.5) & (clean_df["nss_table"] == "main")].sort_values("M3_circ_25yr", ascending=False).head(25)
    for i, (_, r) in enumerate(low_df.iterrows(), 1):
        acc_s = f"{r['acc_sig']:.0f}" if pd.notna(r["acc_sig"]) else "-"
        nls_s = f"{r['nls_dvdt']:+.2f}" if pd.notna(r["nls_dvdt"]) else "-"
        sp = str(r["k22_sptype"])[:12]
        print(f" {i:2d}. HIP {int(r['HIP']):6d} ({r['sid_str']}) | {sp:12s} G={r['gmag_dr4']:5.2f} d={r['dist_pc']:5.0f}pc M1={r['m1_best']:4.2f} | "
              f"{r['solution_type'][:15]:15s} P={r['period']:6.1f}d | "
              f"SNR={r['snr_net']:5.1f} dv={r['dv_tan_net_kms']:5.2f} ({r['chord_ratio']:4.1f}x) | "
              f"M3_10/25={r['M3_circ_10yr']:4.2f}/{r['M3_circ_25yr']:4.2f} | acc={acc_s:>4s} nls={nls_s:>6s} w15={int(r['wds_n_15as'] or 0)} sb9={int(bool(r['in_sb9']))} long={int(r['has_long_nss_row'])}", flush=True)

    # Save full screened table + shortlist JSON!
    keep_out = [
        "HIP", "sid_str", "k22_name", "k22_sptype", "ra_dr4", "dec_dr4", "gmag_dr4", "bprp_dr4",
        "plx_dr4", "plx_bias_dr4", "plx_corr", "plx_snr", "dist_pc", "M_G_abs", "m1_best", "M_in_est",
        "teff_gs", "logg_gs", "teff_gspspec_calib", "teff_gspphot", "astrometry_origin", "ruwe_dr4",
        "ipd_frac_multi_peak", "ipd_gof_harmonic_amplitude", "nss_table", "solution_type",
        "period", "period_error", "eccentricity", "significance", "gof", "a0_in_used_mas",
        "semi_amplitude_primary", "semi_amplitude_secondary", "rv_nb_dr4", "fraction_double_lined",
        "dpm_tot", "dpm_chord_max_mas_yr", "chord_ratio", "dpm_net_mas_yr", "snr_net", "dv_tan_net_kms",
        "snr_hip_pma", "cos_dr4_hip", "M3_circ_10yr", "M3_circ_25yr", "M3_circ_50yr", "M3_ecc_opt",
        "acc_sig", "acc_mag", "cos_pma_acc", "nls_dvdt", "nls_dvdt_err", "in_nls",
        "wds_n_15as", "wds_close_5as", "wds_summary", "in_sb9", "sb9_period_d",
        "in_mult_orb_local", "in_firewall_int64", "has_long_nss_row", "all_nss_solutions", "is_codex_flag",
    ]
    keep_out = [c for c in keep_out if c in df.columns]
    df[keep_out].to_parquet(CACHE / "step1_short_period_nss_hgca_all.parquet", index=False)
    clean_df[keep_out].sort_values("dv_tan_net_kms", ascending=False).to_parquet(CACHE / "step1_clean_candidates.parquet", index=False)

    summary = {
        "elapsed_s": round(time.time() - t0, 1),
        "n_total_short_nss_hgca": int(len(df)),
        "n_main_short_nss_hgca": int((df["nss_table"] == "main").sum()),
        "n_reliable_plx": int(m_plx.sum()),
        "n_snr_net_gt10": int(m_snr10.sum()),
        "n_dv_net_gt3": int(m_dv3.sum()),
        "n_clean_no_wds5_mult_compact": int(m_clean_wds.sum()),
        "n_zero_wds15": int(m_zero_wds.sum()),
        "n_clean_chord_ge2": int(len(clean_df)),
    }
    (CACHE / "step1_funnel_summary.json").write_text(json.dumps(summary, indent=2))
    print(f"\nSaved full screened tables in {time.time()-t0:.1f}s -> {CACHE}", flush=True)


if __name__ == "__main__":
    main()
