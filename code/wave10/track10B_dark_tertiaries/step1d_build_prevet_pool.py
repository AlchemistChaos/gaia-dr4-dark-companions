#!/usr/bin/env python3
"""Wave 10B — Step 1D: Assemble the Top High-Priority Short-Period Outer-Tertiary
Pre-Vet Pool (combining highest M3_min, highest M3/M1 dark-excess ratio, strongest
DR4 acc_sig + HGCA kick, dual-row highest M3_ast_dark, and Codex's 3 targets!).
"""
from __future__ import annotations

import json
from pathlib import Path
import pandas as pd

REPO = Path(__file__).resolve().parents[3]
CACHE = REPO / "code/wave10/track10B_dark_tertiaries/cache"


def main():
    comb = pd.read_parquet(CACHE / "step1c_unified_clean_short_p_hits.parquet")
    all_df = pd.read_parquet(CACHE / "step1_short_period_nss_hgca_all.parquet")

    top_m3 = comb.sort_values("M3_25y", ascending=False).head(15)
    top_q = comb.sort_values("q3_over_m1_25y", ascending=False).head(15)
    top_acc = comb[(comb["m1_best"] <= 1.8) & (comb["acc_sig"].fillna(0) > 50) & (comb["dv_net"] > 4.0)].sort_values("dv_net", ascending=False).head(10)

    # Also include top 3 dual-row highest M3_ast_dark from step1b (HIP 28022, HIP 37698, HIP 7551) if not already in!
    hips = list(dict.fromkeys(
        list(top_m3["HIP"]) + list(top_q["HIP"]) + list(top_acc["HIP"]) + [21599, 108551, 257]
    ))

    rows = []
    for h in hips:
        r_c = comb[comb["HIP"] == h]
        if len(r_c) > 0:
            r = r_c.iloc[0]
            rows.append({
                "HIP": int(h), "sid": str(r["sid_str"]),
                "ra": float(r["ra_dr4"]), "dec": float(r["dec_dr4"]),
                "sptype": str(r["k22_sptype"]), "G": round(float(r["gmag_dr4"]), 2),
                "d_pc": round(float(r["dist_pc"]), 1), "plx_corr": round(float(r["plx_corr"]), 4),
                "M1": round(float(r["m1_best"]), 2), "channel": str(r["channel"]),
                "P_in": round(float(r["period"]), 2), "SNR": round(float(r["snr_net"]), 1),
                "dv": round(float(r["dv_net"]), 2),
                "M3_10": round(float(r["M3_10y"]), 2), "M3_25": round(float(r["M3_25y"]), 2),
                "acc_sig": round(float(r["acc_sig"]), 1) if pd.notna(r["acc_sig"]) else None,
                "wds_15": int(r["wds_n_15as"] or 0), "in_sb9": bool(r["in_sb9"]),
            })
        else:
            r = all_df[all_df["HIP"] == h].iloc[0]
            rows.append({
                "HIP": int(h), "sid": str(r["sid_str"]),
                "ra": float(r["ra_dr4"]), "dec": float(r["dec_dr4"]),
                "sptype": str(r["k22_sptype"]), "G": round(float(r["gmag_dr4"]), 2),
                "d_pc": round(float(r["dist_pc"]), 1), "plx_corr": round(float(r["plx_corr"]), 4),
                "M1": round(float(r["m1_best"]), 2), "channel": "codex_" + str(r["solution_type"]),
                "P_in": round(float(r["period"]), 2), "SNR": round(float(r["snr_net"]), 1),
                "dv": round(float(r["dv_tan_net_kms"]), 2),
                "M3_10": round(float(r["M3_circ_10yr"]), 2), "M3_25": round(float(r["M3_circ_25yr"]), 2),
                "acc_sig": round(float(r["acc_sig"]), 1) if pd.notna(r["acc_sig"]) else None,
                "wds_15": int(r["wds_n_15as"] or 0), "in_sb9": bool(r["in_sb9"]),
            })

    print(f"Assembled {len(rows)} high-priority short-period outer-tertiary pre-vet targets:")
    for i, x in enumerate(rows, 1):
        print(f" {i:2d}. HIP {x['HIP']:6d} ({x['sid']}) | {x['sptype'][:11]:11s} G={x['G']:5.2f} d={x['d_pc']:6.1f}pc M1={x['M1']:4.2f} | "
              f"{x['channel'][:22]:22s} P={x['P_in']:6.2f}d | SNR={x['SNR']:5.1f} dv={x['dv']:5.2f} M3={x['M3_10']:.2f}/{x['M3_25']:.2f} acc={x['acc_sig']}")

    p_out = CACHE / "step1d_prevet_pool.json"
    p_out.write_text(json.dumps(rows, indent=2))
    print(f"Saved -> {p_out}")


if __name__ == "__main__":
    main()
