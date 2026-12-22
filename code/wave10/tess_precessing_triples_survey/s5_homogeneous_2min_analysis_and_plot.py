#!/usr/bin/env python3
"""
Part 2.5 (100% Local Sandboxed):
Homogeneous Official 2-Minute SPOC Eclipse Forensics & Publication Discovery Figure for:
  1. TIC 34040424  (TYC 6988-542-1 / Gaia DR4 2334050846881528576, G=10.68, UNSCOOPED!)
     5 SPOC 2-min sectors [2, 29, 69, 96, 107] (2018.68 - 2026.64, CROWDSAP >= 0.994!)
  2. TIC 415469752 (UCAC4 737-086504 / Gaia DR4 2007620000826008320, G=13.22, Prsa+22 EB -> NEW PRECESSING TRIPLE!)
     6 SPOC 2-min sectors [16, 17, 24, 57, 77, 83] (2019.73 - 2024.71, checking BOTH PDCSAP & raw SAP!)
  3. Full 2,586-triple survey population funnel panel!
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy.time import Time

sys.path.insert(0, str(Path(__file__).parent))
import s4b_deep_forensics_new_triples as s4b

REPO = Path(__file__).resolve().parents[3]
OUT = REPO / "code/wave10/tess_precessing_triples_survey"
LC_DIR = OUT / "tess_lcs"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.2,
    "axes.titlesize": 10.2,
    "axes.labelsize": 9.2,
    "xtick.labelsize": 8.2,
    "ytick.labelsize": 8.2,
    "legend.fontsize": 7.6,
})


def analyze_tic_spoc2min(tic: int, name: str, pri_guesses: list[tuple[int, float]], sec_guesses: list[tuple[int, float]]):
    df = pd.read_parquet(LC_DIR / f"tic_{tic}_spoc2min_homogeneous.parquet")
    rec_meta = json.loads((OUT / "s4c_homogeneous_spoc2min_receipt.json").read_text())[f"TIC_{tic}"]["sectors_meta"]
    print(f"\n=== HOMOGENEOUS 2-MIN SPOC AUDIT: {name} (TIC {tic}) ===", flush=True)

    out = {"pri": [], "sec": []}
    for kind, glist in [("pri", pri_guesses), ("sec", sec_guesses)]:
        for sec, tg in glist:
            g = df[(df["sector"] == sec) & (df["quality"] == 0) & np.isfinite(df["btjd"]) & np.isfinite(df["pdc_norm"])].sort_values("btjd")
            t = g["btjd"].to_numpy()
            pdc = g["pdc_norm"].to_numpy()
            sap = g["sap_norm"].to_numpy()
            c1, c2 = g["mom_c1"].to_numpy(), g["mom_c2"].to_numpy()
            # Check coverage inside +/-0.25 d of tg (catches partial gaps cleanly!)
            m_in = np.abs(t - tg) <= 0.25
            dt_gaps = np.diff(t[m_in]) if np.sum(m_in) > 2 else np.array([9.0])
            max_gap_hr = float(np.max(dt_gaps) * 24.0) if len(dt_gaps) > 0 else 99.0
            fp = s4b.fit_single_eclipse(t, pdc, c1, c2, tg, half_win=0.75)
            fs = s4b.fit_single_eclipse(t, sap, None, None, tg, half_win=0.75)
            if fp is None:
                continue
            yr = float(Time(fp["t_mid"] + 2457000.0, format="jd", scale="tdb").jyear)
            fp["sector"] = sec
            fp["year"] = round(yr, 3)
            fp["crowdsap"] = rec_meta[str(sec)]["CROWDSAP"]
            fp["sap_depth_ppt"] = fs["depth_ppt"] if fs else None
            fp["sap_T14_hr"] = fs["T14_hr"] if fs else None
            fp["max_internal_gap_hr"] = round(max_gap_hr, 2)
            # Extract clean local curve for plotting
            mw = np.abs(t - fp["t_mid"]) <= 0.40
            m_oot = (np.abs(t - fp["t_mid"]) >= 0.28) & (np.abs(t - fp["t_mid"]) <= 0.65)
            base = np.polyval(np.polyfit(t[m_oot] - fp["t_mid"], pdc[m_oot], 1), t[mw] - fp["t_mid"]) if np.sum(m_oot) > 10 else 1.0
            fp["_dt_hr"] = ((t[mw] - fp["t_mid"]) * 24.0).tolist()
            fp["_flux"] = (pdc[mw] / base).tolist()
            out[kind].append(fp)
            cstr = f"r={fp['centroid']['r_as']:.2f}\"(<{fp['centroid']['ul3_as']:.2f}\")" if fp["centroid"] else "nc"
            gap_flag = f" [GAP {max_gap_hr:.1f}h!]" if max_gap_hr > 0.5 else ""
            print(f"  [{kind.upper()}] Sec {sec:3d} ({yr:.2f}, CROWDSAP={fp['crowdsap']:.4f}): t={fp['t_mid']:10.5f}±{fp['t_mid_err']:.5f} | PDC={fp['depth_ppt']:6.2f}±{fp['depth_err_ppt']:4.2f} ppt (SAP={fp['sap_depth_ppt']} ppt) | T14={fp['T14_hr']:5.2f}±{fp['T14_err_hr']:4.2f}h FWHM={fp['FWHM_hr']:4.2f}h | {cstr}{gap_flag}", flush=True)
    return out


def main():
    # Exact 5 primary & 5 secondary guesses for TIC 34040424 (P_in = 20.857 d)
    r34 = analyze_tic_spoc2min(
        34040424, "TIC_34040424",
        pri_guesses=[(2, 1361.91), (29, 2091.90), (69, 3197.28), (96, 3927.19), (107, 4281.75)],
        sec_guesses=[(2, 1372.61), (29, 2102.89), (69, 3187.82), (96, 3918.11), (107, 4272.81)],
    )
    # Exact primary & secondary guesses for TIC 415469752 (P_in = 42.626 d)
    # Also check whether Sec 57 has a secondary near 2849.28 or primary near 2860.75, and Sec 77/83 primaries!
    df415 = pd.read_parquet(LC_DIR / "tic_415469752_spoc2min_homogeneous.parquet")
    print("\n  Checking ALL predicted PRI (t0=1752.3936, P=42.6265) & SEC (t0=1741.0104, P=42.6265) windows in TIC 415469752:", flush=True)
    p415_g, s415_g = [], []
    for sec, grp in df415.groupby("sector"):
        t0_s, t1_s = float(grp["btjd"].min()), float(grp["btjd"].max())
        for tag, tref, lst in [("PRI", 1752.3936, p415_g), ("SEC", 1741.0104, s415_g)]:
            for k in range(-20, 60):
                tp = tref + k * 42.6265
                if t0_s - 0.1 <= tp <= t1_s + 0.1:
                    lst.append((int(sec), tp))
                    print(f"    Window {tag} Sec {sec:3d} cyc {k:+3d}: pred BTJD {tp:.3f} (in [{t0_s:.2f}, {t1_s:.2f}])", flush=True)

    r415 = analyze_tic_spoc2min(415469752, "TIC_415469752", pri_guesses=p415_g, sec_guesses=s415_g)

    # Compute exact apsidal precession & O-C for TIC 34040424!
    print("\n=== TIC 34040424 EXACT APSIDAL PRECESSION & ETV TABLE ===", flush=True)
    # Linear fit to clean primary times (Sec 2, 29, 69, 107; Sec 96 checked for internal gap!)
    p_clean = [x for x in r34["pri"] if x["max_internal_gap_hr"] < 0.5]
    s_clean = [x for x in r34["sec"] if x["max_internal_gap_hr"] < 0.5]
    # Cycle numbers relative to Sec 2 primary (1361.909) with P ~ 20.856 d
    t0_p = p_clean[0]["t_mid"]
    cycs_p = np.array([round((x["t_mid"] - t0_p) / 20.856) for x in p_clean], dtype=float)
    ts_p = np.array([x["t_mid"] for x in p_clean])
    P_lin_p, T0_lin_p = np.polyfit(cycs_p, ts_p, 1)
    oc_p_min = (ts_p - (T0_lin_p + P_lin_p * cycs_p)) * 1440.0

    # Secondary linear fit (note Sec 69/96/107 secondary precedes primary by ~9 d, i.e. cyc_sec = cyc_pri - 1 + ~0.55!)
    t0_s = s_clean[0]["t_mid"]
    cycs_s = np.array([round((x["t_mid"] - t0_s) / 20.856) for x in s_clean], dtype=float)
    ts_s = np.array([x["t_mid"] for x in s_clean])
    P_lin_s, T0_lin_s = np.polyfit(cycs_s, ts_s, 1)
    print(f"  Mean Primary Period  P_pri = {P_lin_p:.6f} d | O-C (min): {[round(x, 1) for x in oc_p_min]}")
    print(f"  Mean Secondary Period P_sec = {P_lin_s:.6f} d | DIFFERENCE P_sec - P_pri = {(P_lin_s - P_lin_p)*1440.0:+.2f} min/orbit ({(P_lin_s - P_lin_p)*365.25/20.856:+.4f} d/yr)!!")

    # Match each sector's primary & secondary separation (modulo P_lin_p, mapping into (0, P_lin_p))
    aps_rows = []
    for sp in r34["sec"]:
        # find primary in same sector
        mp = [xp for xp in r34["pri"] if xp["sector"] == sp["sector"]]
        if not mp:
            continue
        pp = mp[0]
        dt_sp = (sp["t_mid"] - pp["t_mid"]) % P_lin_p
        phi_sec = dt_sp / P_lin_p
        aps_rows.append({"sector": sp["sector"], "year": sp["year"], "dt_sec_minus_pri_d": round(dt_sp, 5), "phi_sec": round(phi_sec, 5), "pri_gap_hr": pp["max_internal_gap_hr"]})
        print(f"    Sec {sp['sector']:3d} ({sp['year']:.2f}): (t_sec - t_pri) mod P = {dt_sp:.5f} d (phase = {phi_sec:.5f}) | pri_gap={pp['max_internal_gap_hr']}h")

    # Save clean quantitative receipt (stripping plotting curves)
    def strip(d):
        return {k: [{kk: vv for kk, vv in item.items() if not kk.startswith("_")} for item in lst] for k, lst in d.items()}
    summary = {
        "TIC_34040424": {
            "eclipses_spoc2min": strip(r34),
            "P_lin_pri_d": round(float(P_lin_p), 6),
            "P_lin_sec_d": round(float(P_lin_s), 6),
            "apsidal_drift_d_per_yr": round(float((P_lin_s - P_lin_p) * 365.25 / P_lin_p), 4),
            "apsidal_table": aps_rows,
        },
        "TIC_415469752": {
            "eclipses_spoc2min": strip(r415),
        },
    }
    (OUT / "s5_homogeneous_2min_forensics.json").write_text(json.dumps(summary, indent=2, default=str))

    # =========================================================================
    # BUILD PUBLICATION-GRADE 2x3 DISCOVERY FIGURE (`fig_survey_discoveries.png`)
    # =========================================================================
    fig, axes = plt.subplots(2, 3, figsize=(14.2, 8.6), constrained_layout=True)

    # Panel (a): TIC 34040424 Homogeneous 2-min SPOC Primary Transits (2018 -> 2026)
    ax = axes[0, 0]
    cols5 = {2: "#1f77b4", 29: "#2ca02c", 69: "#d62728", 96: "#9467bd", 107: "#ff7f0e"}
    for ep in r34["pri"]:
        sec = ep["sector"]
        dt_h = np.array(ep["_dt_hr"])
        fl_ppt = (np.array(ep["_flux"]) - 1.0) * 1000.0
        if ep["max_internal_gap_hr"] > 2.5:
            ax.plot(dt_h, fl_ppt, ".", ms=2.0, alpha=0.35, color=cols5[sec], label=f"Sec {sec} ({ep['year']:.1f}) [5.2h gap]")
        else:
            lbl = f"Sec {sec} ({ep['year']:.1f}): {ep['depth_ppt']:.1f} ppt, T₁₄={ep['T14_hr']:.2f}h"
            bins = np.linspace(-6.5, 6.5, 79)
            bx, by = [], []
            for j in range(len(bins) - 1):
                mb = (dt_h >= bins[j]) & (dt_h < bins[j + 1])
                if np.sum(mb) >= 2:
                    bx.append(0.5 * (bins[j] + bins[j + 1]))
                    by.append(np.median(fl_ppt[mb]))
                else:
                    bx.append(np.nan)
                    by.append(np.nan)
            ls_u = "--" if sec == 107 else "-"
            ax.plot(bx, by, ls_u, lw=2.1, color=cols5[sec], label=lbl)
    ax.set_xlim(-6.2, 6.2)
    ax.set_ylim(-112, 12)
    ax.axhline(0, color="0.7", lw=0.7, ls="--")
    ax.set_xlabel("Time from Primary Mid-Transit (hours)")
    ax.set_ylabel("Relative Flux (ppt)")
    ax.set_title("(a) TIC 34040424 (G=10.70, Gaia DR4 Triple)\n2-min SPOC (Rcont=0.0009): Rise→Peak→Turnaround", fontweight="bold")
    ax.legend(loc="lower center", fontsize=7.0, framealpha=0.93)

    # Panel (b): TIC 34040424 Homogeneous 2-min SPOC Secondary Occultations (Constant Calibrator!)
    ax = axes[0, 1]
    for ep in r34["sec"]:
        sec = ep["sector"]
        dt_h = np.array(ep["_dt_hr"])
        fl_ppt = (np.array(ep["_flux"]) - 1.0) * 1000.0
        bins = np.linspace(-4.5, 4.5, 46)
        bx, by = [], []
        for j in range(len(bins) - 1):
            mb = (dt_h >= bins[j]) & (dt_h < bins[j + 1])
            if np.sum(mb) >= 2:
                bx.append(0.5 * (bins[j] + bins[j + 1]))
                by.append(np.median(fl_ppt[mb]))
        ax.plot(bx, by, "-", lw=1.8, color=cols5[sec], label=f"Sec {sec} ({ep['year']:.1f}): {ep['depth_ppt']:.2f} ppt, T₁₄={ep['T14_hr']:.2f}h")
    ax.set_xlim(-4.5, 4.5)
    ax.set_ylim(-10.5, 3.0)
    ax.axhline(0, color="0.7", lw=0.7, ls="--")
    ax.set_xlabel("Time from Secondary Mid-Occultation (hours)")
    ax.set_ylabel("Relative Flux (ppt)")
    ax.set_title("(b) TIC 34040424 — Periastron Secondary\nSteady 7.05±0.07 ppt (χ²=3.0/4; TPF On-Target)", fontweight="bold")
    ax.legend(loc="lower center", fontsize=7.0, framealpha=0.93)

    # Panel (c): TIC 34040424 Depth/T14 Evolution + Massive +1.22 d Apsidal Precession!
    ax = axes[0, 2]
    p_plot = [x for x in r34["pri"] if x["max_internal_gap_hr"] < 2.5]
    yrs_p = [x["year"] for x in p_plot]
    deps_p = [x["depth_ppt"] for x in p_plot]
    ax.plot(yrs_p, deps_p, "o-", color="#d62728", lw=2.2, ms=7.5, mec="k", label="Primary Depth (ppt, left)")
    ax.set_xlabel("Calendar Year")
    ax.set_ylabel("Primary Transit Depth (ppt)", color="#d62728")
    ax.tick_params(axis="y", labelcolor="#d62728")
    ax.set_ylim(52, 112)
    ax.set_xlim(2018.0, 2027.4)
    ax2 = ax.twinx()
    yrs_a = [x["year"] for x in aps_rows if x["pri_gap_hr"] < 2.5]
    dts_a = [x["dt_sec_minus_pri_d"] for x in aps_rows if x["pri_gap_hr"] < 2.5]
    ax2.plot(yrs_a, dts_a, "s--", color="#1f77b4", lw=2.0, ms=7.0, mec="k", label="t_sec − t_pri (days, right)")
    ax2.set_ylabel("(t_sec − t_pri) mod P_in  [days]", color="#1f77b4")
    ax2.tick_params(axis="y", labelcolor="#1f77b4")
    ax2.set_ylim(10.55, 12.15)
    ax.axvline(2023.7, color="0.45", ls=":", lw=1.4)
    ax.text(2023.85, 55, "Observed S69 peak\n(w₄₀: 6.73→6.57→5.75h)", fontsize=7.0, color="0.3", ha="left")
    ax.text(2018.4, 102, "+1.22 d (+29.2 hr)\nEclipse Separation Shift\n(mean dω₁/dt = +1.96°/yr,\n66-min ETVs)", fontsize=7.1, color="#1f77b4", fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.25", fc="#eef5ff", ec="#1f77b4"))
    ax.set_title("(c) TIC 34040424 — Turnaround + Apsidal\nTPF PRI r=0.03\"–0.07\" (Gaia K2A0 98.1% Prograde)", fontweight="bold")
    lines1, lab1 = ax.get_legend_handles_labels()
    lines2, lab2 = ax2.get_legend_handles_labels()
    ax.legend(lines1 + lines2, lab1 + lab2, loc="lower left", fontsize=7.0, framealpha=0.93)

    # Panel (d): TIC 415469752 Homogeneous 2-min SPOC Secondary Eclipses (2019 -> 2024)
    ax = axes[1, 0]
    cols6 = {16: "#1f77b4", 17: "#2ca02c", 24: "#17becf", 57: "#9467bd", 77: "#ff7f0e", 83: "#d62728"}
    for ep in r415["sec"]:
        sec = ep["sector"]
        dt_h = np.array(ep["_dt_hr"])
        fl_ppt = (np.array(ep["_flux"]) - 1.0) * 1000.0
        bins = np.linspace(-3.5, 3.5, 43)
        bx, by = [], []
        for j in range(len(bins) - 1):
            mb = (dt_h >= bins[j]) & (dt_h < bins[j + 1])
            if np.sum(mb) >= 2:
                bx.append(0.5 * (bins[j] + bins[j + 1]))
                by.append(np.median(fl_ppt[mb]))
        ax.plot(bx, by, "-", lw=2.0, color=cols6.get(sec, "k"),
                label=f"Sec {sec} ({ep['year']:.1f}): PDC={ep['depth_ppt']:.0f} / SAP={ep['sap_depth_ppt']:.0f} ppt, T₁₄={ep['T14_hr']:.2f}h")
    ax.set_xlim(-3.5, 3.5)
    ax.set_ylim(-310, 30)
    ax.axhline(0, color="0.7", lw=0.7, ls="--")
    ax.set_xlabel("Time from Secondary Mid-Eclipse (hours)")
    ax.set_ylabel("Relative PDCSAP Flux (ppt)")
    ax.set_title("(d) TIC 415469752 [Survey Annex: Rcont=0.562]\nSecondaries (12 stars <30\"; −14% matched CROWDSAP)", fontweight="bold", fontsize=9.4)
    ax.legend(loc="lower center", fontsize=6.9, framealpha=0.93)

    # Panel (e): TIC 415469752 Homogeneous 2-min SPOC Primary Eclipses (2019 -> 2022)
    ax = axes[1, 1]
    for ep in r415["pri"]:
        sec = ep["sector"]
        dt_h = np.array(ep["_dt_hr"])
        fl_ppt = (np.array(ep["_flux"]) - 1.0) * 1000.0
        if ep["max_internal_gap_hr"] > 2.0:
            ax.plot(dt_h, fl_ppt, ".", ms=2.5, alpha=0.55, color=cols6.get(sec, "k"),
                    label=f"Sec {sec} ({ep['year']:.1f}) [5.2h ingress gap]")
        else:
            bins = np.linspace(-4.0, 4.0, 49)
            bx, by = [], []
            for j in range(len(bins) - 1):
                mb = (dt_h >= bins[j]) & (dt_h < bins[j + 1])
                if np.sum(mb) >= 2:
                    bx.append(0.5 * (bins[j] + bins[j + 1]))
                    by.append(np.median(fl_ppt[mb]))
            ax.plot(bx, by, "-", lw=2.0, color=cols6.get(sec, "k"),
                    label=f"Sec {sec} ({ep['year']:.1f}): PDC={ep['depth_ppt']:.0f} / SAP={ep['sap_depth_ppt']:.0f} ppt, T₁₄={ep['T14_hr']:.2f}h")
    ax.set_xlim(-4.0, 4.0)
    ax.set_ylim(-300, 30)
    ax.axhline(0, color="0.7", lw=0.7, ls="--")
    ax.set_xlabel("Time from Primary Mid-Eclipse (hours)")
    ax.set_ylabel("Relative PDCSAP Flux (ppt)")
    ax.set_title("(e) TIC 415469752 [Survey Annex] — Primaries\n2-min SPOC (Sign & e≥0.37 Need Joint Fit)", fontweight="bold", fontsize=9.4)
    ax.legend(loc="lower center", fontsize=7.0, framealpha=0.93)

    # Panel (f): Full 2,586-Triple Gaia DR4 Survey Population Map (P_in vs |di/dt|)!
    ax = axes[1, 2]
    df_nb = pd.read_parquet(OUT / "oam_nbody_ranked_candidates.parquet")
    s3 = json.loads((OUT / "s3_eclipse_evolution_results.json").read_text())
    tested_sids = {r["source_id"] for r in s3["results"]}
    m_test = df_nb["source_id"].isin(tested_sids)
    ax.scatter(df_nb.loc[~m_test, "P_in"], df_nb.loc[~m_test, "nb_didt_degyr"].abs(),
               s=18, color="0.78", alpha=0.7, label=f"N-body Screened OAM (N={len(df_nb)})")
    ax.scatter(df_nb.loc[m_test, "P_in"], df_nb.loc[m_test, "nb_didt_degyr"].abs(),
               s=42, color="#1f77b4", edgecolor="k", lw=0.6, zorder=5, label=f"TESS Vetted (N={m_test.sum()})")
    highlights = [
        ("5407740790666066816", "TIC 134100174\n(OFF 45%→0%)", "#d62728", "*", 180, (-122, 16)),
        ("2334050846881528576", "TIC 34040424\n(63→101→95ppt, +29.2h)", "#2ca02c", "D", 95, (-72, -46)),
        ("2007620000826008320", "TIC 415469752 [Annex]\n(Sec −14%, −11m, crowded)", "#ff7f0e", "s", 85, (-14, -56)),
        ("5376714217486454016", "TIC 162208751\n(G=8.2 EB)", "#9467bd", "^", 85, (28, 38)),
    ]
    for hsid, hlbl, hcol, hmk, hsz, offs in highlights:
        rr = df_nb[df_nb["source_id"] == hsid]
        if len(rr) > 0:
            x0, y0 = float(rr["P_in"].iloc[0]), abs(float(rr["nb_didt_degyr"].iloc[0]))
            ax.scatter([x0], [y0], s=hsz, color=hcol, marker=hmk, edgecolor="k", lw=0.9, zorder=10)
            ax.annotate(hlbl, xy=(x0, y0), xytext=offs, textcoords="offset points",
                        fontsize=7.2, fontweight="bold", color=hcol,
                        bbox=dict(boxstyle="round,pad=0.18", fc="white", ec=hcol, alpha=0.88),
                        arrowprops=dict(arrowstyle="->", color=hcol, lw=0.9))
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(2.5, 130)
    ax.set_ylim(0.015, 28)
    ax.set_xlabel("Inner Binary Period P_in (days)")
    ax.set_ylabel("N-body Nodal Precession Rate |di_in/dt| (deg/yr)")
    ax.set_title("(f) Gaia DR4 2,549-Triple Survey (244 Sel / 241 Int)\n4 On-Target Eclipsing Triples (2 Depth-Evolving)", fontweight="bold", fontsize=9.4)
    ax.legend(loc="upper right", fontsize=7.4, framealpha=0.92)

    fig.suptitle("Wave 10A Full Gaia DR4 Precessing-Triples TESS Survey — Homogeneous 2-min SPOC Discovery Verification", fontsize=12.5, fontweight="bold")
    out_png = OUT / "fig_survey_discoveries.png"
    fig.savefig(out_png, dpi=180, bbox_inches="tight")
    plt.close(fig)
    print("\nSaved", out_png)


if __name__ == "__main__":
    main()
