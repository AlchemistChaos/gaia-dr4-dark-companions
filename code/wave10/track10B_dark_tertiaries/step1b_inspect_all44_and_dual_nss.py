#!/usr/bin/env python3
"""Wave 10B — Step 1B: Deep Offline Triage of:
  (A) All 44 clean short-period NSS x HGCA-DR4 hits (SNR_net > 10, dv_net > 3 km/s),
  (B) Exact astrometric mass functions of ALL dual-row (short SB1/SB2 + long Orbital)
      and nss_multiple_orbits triples in HGCA-DR4,
  (C) Detailed comparison of Codex's HIP 21599, HIP 108551, HIP 257,
  (D) Checking high-M3_min candidates even at SNR_net > 7, dv_net > 2.5 km/s + acc_sig > 10!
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


def solve_m3_from_fast(f_ast: float, M_in: float) -> float:
    """Solve M3^3 / (M_in + M3)^2 = f_ast for dark outer companion mass M3 (Msun)."""
    if not np.isfinite(f_ast) or f_ast <= 0 or not np.isfinite(M_in) or M_in <= 0:
        return np.nan
    lo, hi = 1e-4, 200.0
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        if (mid**3) / ((M_in + mid)**2) < f_ast:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def main():
    clean = pd.read_parquet(CACHE / "step1_clean_candidates.parquet")
    all_df = pd.read_parquet(CACHE / "step1_short_period_nss_hgca_all.parquet")
    master = pd.read_parquet(W8A / "hgca_dr4_master.parquet")
    master["dr4_sid_str"] = master["dr4_source_id"].astype("Int64").astype(str)

    # Also load long-period rows from nss_two_body_orbit for any star in all_df with has_long_nss_row
    long_sids = set(all_df.loc[all_df["has_long_nss_row"], "sid_str"])
    n2 = pd.read_parquet(DATA / "nss_two_body_orbit.parquet", columns=[
        "source_id", "solution_type", "period", "eccentricity", "semi_major_axis", "inclination",
        "significance", "gof", "semi_amplitude_primary", "mass_function",
        "a_thiele_innes", "b_thiele_innes", "f_thiele_innes", "g_thiele_innes",
    ])
    n2["sid_str"] = n2["source_id"].astype("int64").astype(str)
    n2_long = n2[n2["sid_str"].isin(long_sids) & (n2["period"] >= 365.0)].copy()
    # Compute Thiele-Innes a0 if needed
    A, B, F, G = [pd.to_numeric(n2_long[c], errors="coerce") for c in ("a_thiele_innes", "b_thiele_innes", "f_thiele_innes", "g_thiele_innes")]
    u = 0.5 * (A**2 + B**2 + F**2 + G**2)
    v = A * G - B * F
    a0_ti = np.sqrt(np.maximum(0.0, u + np.sqrt(np.maximum(0.0, u**2 - v**2))))
    a0_c = pd.to_numeric(n2_long["semi_major_axis"], errors="coerce")
    n2_long["a0_out_mas"] = np.where(np.isfinite(a0_c) & (a0_c > 0), a0_c, a0_ti)

    # Compute exact dark M3_ast for ALL dual-row (short inner + long outer) HGCA systems!
    dual = n2_long.merge(all_df[["sid_str", "HIP", "k22_sptype", "gmag_dr4", "bprp_dr4", "plx_corr", "plx_snr", "dist_pc", "m1_best", "M_in_est", "solution_type", "period", "snr_net", "dv_tan_net_kms", "wds_close_5as", "in_firewall_int64", "in_mult_orb_local"]], on="sid_str", suffixes=("_out", "_in"))
    P_out_yr = dual["period_out"].to_numpy(dtype=float) / 365.25
    a0_au = dual["a0_out_mas"].to_numpy(dtype=float) / np.maximum(dual["plx_corr"].to_numpy(dtype=float), 1e-4)
    dual["a0_out_au"] = a0_au
    dual["f_ast_out"] = np.where((dual["plx_corr"] > 0.2) & (dual["plx_snr"] > 10) & np.isfinite(a0_au) & (a0_au > 0), (a0_au**3) / (P_out_yr**2), np.nan)
    dual["M3_ast_dark"] = [solve_m3_from_fast(fa, mi) for fa, mi in zip(dual["f_ast_out"], dual["M_in_est"])]
    dual["q_out_est"] = dual["M3_ast_dark"] / dual["M_in_est"]

    print(f"=== [A] DUAL-ROW TRIPLES IN HGCA (P_in < 365 d + P_out >= 365 d): N={len(dual)} ===")
    d_top = dual[(dual["plx_corr"] > 0.2) & (dual["plx_snr"] > 10) & (~dual["in_firewall_int64"]) & (~dual["wds_close_5as"].fillna(False).astype(bool))].sort_values("M3_ast_dark", ascending=False).head(25)
    for i, (_, r) in enumerate(d_top.iterrows(), 1):
        print(f" {i:2d}. HIP {int(r['HIP']):6d} ({r['sid_str']}) | {str(r['k22_sptype'])[:10]:10s} G={r['gmag_dr4']:5.2f} M1={r['m1_best']:4.2f} M_in={r['M_in_est']:4.2f} | "
              f"IN:{r['solution_type_in'][:8]:8s} {r['period_in']:5.1f}d + OUT:{r['solution_type_out'][:12]:12s} {r['period_out']:6.1f}d a0={r['a0_out_mas']:5.2f}m | "
              f"f_ast={r['f_ast_out']:6.3f} -> M3_dark={r['M3_ast_dark']:5.2f} (q={r['q_out_est']:.2f}) | HGCA dv={r['dv_tan_net_kms']:5.2f} SNR={r['snr_net']:5.1f}", flush=True)

    # Check ALL 44 clean candidates in detail!
    print(f"\n=== [B] ALL {len(clean)} CLEAN SHORT-P OUTER-PMa CANDIDATES (SNR_net>10, dv_net>3 km/s) ===")
    for i, (_, r) in enumerate(clean.iterrows(), 1):
        acc_s = f"{r['acc_sig']:.0f}({r['acc_mag']:.2f})" if pd.notna(r["acc_sig"]) else "-"
        nls_s = f"{r['nls_dvdt']:+.2f}" if pd.notna(r["nls_dvdt"]) else "-"
        print(f" {i:2d}. HIP {int(r['HIP']):6d} ({r['sid_str']}) | {str(r['k22_sptype'])[:11]:11s} G={r['gmag_dr4']:5.2f} d={r['dist_pc']:5.0f}pc M1={r['m1_best']:4.2f} | "
              f"orig={str(r['astrometry_origin'])[:10]:10s} ruwe={r['ruwe_dr4'] if pd.notna(r['ruwe_dr4']) else -1:4.1f} ipd={r['ipd_gof_harmonic_amplitude'] if pd.notna(r['ipd_gof_harmonic_amplitude']) else -1:4.2f} | "
              f"SNR={r['snr_net']:5.1f} dv={r['dv_tan_net_kms']:5.2f} hipSNR={r['snr_hip_pma']:4.1f} cos={r['cos_dr4_hip']:+.2f} | "
              f"M3(10/25)={r['M3_circ_10yr']:4.2f}/{r['M3_circ_25yr']:4.2f} | acc={acc_s:>11s} nls={nls_s:>6s} | sols={str(r['all_nss_solutions'])[:55]}", flush=True)

    # Also check nss_multiple_orbits x HGCA-DR4 just in case ANY solved triple has a dark massive outer BH!
    nm = pd.read_parquet(DATA / "nss_multiple_orbits.parquet")
    nm["sid_str"] = nm["source_id"].astype("int64").astype(str)
    nm_hg = nm.merge(master[["dr4_sid_str", "HIP", "k22_sptype", "gmag_dr4", "plx_corr", "plx_snr", "m1_best", "dv_tan", "snr_pma_dr4"]], left_on="sid_str", right_on="dr4_sid_str", how="inner")
    print(f"\n=== [C] Gaia DR4 nss_multiple_orbits x HGCA-DR4: N={len(nm_hg)} rows ===")
    print("  nss_multiple_orbits cols:", [c for c in nm.columns if any(k in c for k in ("period", "semi", "ecc", "mass", "sol", "incl", "amp"))])
    if len(nm_hg) > 0:
        for _, r in nm_hg.sort_values("dv_tan", ascending=False).head(15).iterrows():
            p1 = r.get("period", np.nan)
            p2 = r.get("period_2", np.nan)
            a1 = r.get("semi_major_axis", np.nan)
            a2 = r.get("semi_major_axis_2", np.nan)
            print(f"  HIP {int(r['HIP']):6d} ({r['sid_str']}) | {str(r['k22_sptype'])[:10]:10s} G={r['gmag_dr4']:5.2f} M1={r['m1_best']:4.2f} plx={r['plx_corr']:5.2f} | "
                  f"{r['solution_type']} P1={p1} P2={p2} a1={a1} a2={a2} | dv={r['dv_tan']:5.2f} SNR={r['snr_pma_dr4']:5.1f}", flush=True)

    # Also check ALL nss_masses x short-period HGCA!
    nmas = pd.read_parquet(DATA / "nss_masses.parquet")
    nmas["sid_str"] = nmas["source_id"].astype("int64").astype(str)
    nm_s = nmas.merge(all_df[["sid_str", "HIP", "k22_sptype", "gmag_dr4", "m1_best", "solution_type", "period", "dv_tan_net_kms", "snr_net"]], on="sid_str", how="inner")
    print(f"\n=== [D] nss_masses overlap with short-P HGCA: N={len(nm_s)} (top 10 by m2 or dv_tan) ===")
    if len(nm_s) > 0:
        print("  nss_masses cols:", list(nmas.columns))
        for _, r in nm_s.sort_values("dv_tan_net_kms", ascending=False).head(10).iterrows():
            print(f"  HIP {int(r['HIP']):6d} ({r['sid_str']}) | {r['solution_type']} P={r['period']:.1f}d | m1={r.get('m1')} m2={r.get('m2')} fr={r.get('fluxratio')} | dv={r['dv_tan_net_kms']:.2f} SNR={r['snr_net']:.1f}")


if __name__ == "__main__":
    main()
