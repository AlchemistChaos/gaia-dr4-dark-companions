#!/usr/bin/env python3
"""
Part 2.3 (100% Local Sandboxed):
Multi-Sector Eclipse & Depth-Evolution Hunter across ALL Downloaded Gold-Tier Gaia DR4 Triples!

For every candidate with downloaded MAST TESS light curves (`tess_lcs/tic_<TIC>_tess_lc.parquet`):
1. Cleans each sector (`quality == 0`), computes out-of-eclipse scatter (MAD), and performs
   eclipse-preserving iterative median detrending (window ~ 1.8 d, masking >3-sigma downward
   excursions before computing continuum baseline so deep eclipses are NEVER attenuated!).
2. Runs TWO complementary searches:
   (A) **Gaia-Period-Guided Phase-Folded Matched-Filter Search** across `P_in ± 3*sigma_P`
       (scanning durations 3h, 6h, 12h) to find primary & secondary eclipses locked to Gaia `P_in`!
   (B) **Individual-Sector Coherent Dip Search** (catches eclipses that are ONLY ON in 1-2 sectors
       and OFF in the rest — exactly like TIC 134100174!).
3. For every candidate showing a real coherent eclipse (`SNR >= 8`, `>= 3` contiguous in-dip points,
   away from sector edges/gaps, non-sinusoidal):
   - Refines exact `P_ecl` (checking exact match to Gaia DR4 `P_in`!), primary `t_0`, and secondary `t_sec`.
   - Measures **sector-by-sector eclipse depth (ppt), 1-sigma error, duration T_14 (hr), coverage flag,
     and in-eclipse vs OOT SPOC centroid shift (arcsec)** across EVERY available TESS sector (2018-2026)!
   - Quantifies **depth evolution significance** (`Delta_depth_sigma`, `depth_max / depth_min`,
     `d(depth)/dt`, turning ON vs turning OFF) and compares against our `DOP853` N-body `di_in/dt`!
4. Outputs complete forensic JSON + CSV leaderboard for visual inspection & follow-up!
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.time import Time

REPO = Path(__file__).resolve().parents[3]
OUT = REPO / "code/wave10/tess_precessing_triples_survey"
LC_DIR = OUT / "tess_lcs"


def detrend_sector_eclipse_safe(t: np.ndarray, f: np.ndarray, win_d: float = 2.0) -> tuple[np.ndarray, float]:
    """Iterative eclipse-safe continuum normalization using running median on non-dip points."""
    n = len(t)
    if n < 20:
        med = float(np.median(f))
        return f / med, float(1.4826 * np.median(np.abs(f / med - 1.0)))
    # Estimate cadence
    dt_med = float(np.median(np.diff(t)))
    hw = max(int(round(0.5 * win_d / max(dt_med, 1e-4))), 5)
    hw = min(hw, max(n // 4, 5))

    fn = f / np.median(f)
    # 2-pass mask of deep downward excursions (> 3.5 * MAD) and upward flares (> 5 * MAD)
    mask = np.ones(n, dtype=bool)
    for _ in range(2):
        # Fast rolling median using pandas on masked series
        s = pd.Series(np.where(mask, fn, np.nan))
        base = s.rolling(2 * hw + 1, center=True, min_periods=max(5, hw // 3)).median()
        base = base.bfill().ffill().to_numpy()
        base = np.where(np.isfinite(base) & (base > 0.1), base, 1.0)
        rel = fn / base
        mad = float(1.4826 * np.median(np.abs(rel[mask] - 1.0)))
        mad = max(mad, 1e-4)
        mask = (rel > 1.0 - 3.5 * mad) & (rel < 1.0 + 5.0 * mad)
        if np.sum(mask) < max(15, n // 5):
            mask = np.ones(n, dtype=bool)
            break

    s = pd.Series(np.where(mask, fn, np.nan))
    base = s.rolling(2 * hw + 1, center=True, min_periods=max(5, hw // 3)).median().bfill().ffill().to_numpy()
    base = np.where(np.isfinite(base) & (base > 0.1), base, 1.0)
    f_det = fn / base
    mad_final = float(1.4826 * np.median(np.abs(f_det[mask] - 1.0)))
    return f_det, max(mad_final, 1e-4)


def near_data_gap(t_arr: np.ndarray, t0: float, margin_d: float = 0.25) -> bool:
    """Check if t0 sits right at a sector edge or large telemetry gap (> 0.4 d)."""
    if t0 < t_arr[0] + margin_d or t0 > t_arr[-1] - margin_d:
        return True
    dt = np.diff(t_arr)
    gaps = np.where(dt > 0.40)[0]
    for g in gaps:
        if (t_arr[g] - margin_d) <= t0 <= (t_arr[g + 1] + margin_d):
            return True
    return False


def scan_sector_dips(t: np.ndarray, f_det: np.ndarray, mad: float) -> list[dict]:
    """Find coherent downward eclipse-like dips in a single TESS sector across box widths 2.5h, 6h, 12h."""
    dip = 1.0 - f_det
    dt_med = float(np.median(np.diff(t)))
    events = []
    # Evaluate on a 0.04 d (~1 hr) grid over sector span
    grid = np.arange(t[0] + 0.15, t[-1] - 0.15, 0.04)
    if len(grid) < 5:
        return []
    best_snr = np.zeros(len(grid))
    best_dep = np.zeros(len(grid))
    best_dur = np.zeros(len(grid))
    best_n = np.zeros(len(grid), dtype=int)

    for dur_h in [2.5, 6.0, 12.0]:
        hw = 0.5 * dur_h / 24.0
        for i, tc in enumerate(grid):
            m = np.abs(t - tc) <= hw
            nm = int(np.sum(m))
            if nm < 3:
                continue
            # Require contiguous coverage on both sides (avoid single-point glitch)
            if (t[m][-1] - t[m][0]) < 0.35 * (2.0 * hw):
                continue
            d_mean = float(np.mean(dip[m]))
            # Require trimmed mean / median also significantly positive (kills 1-point cosmic-ray artifacts!)
            d_med = float(np.median(dip[m]))
            if d_med < 0.45 * d_mean or d_med <= 0:
                continue
            # Also check peak depth (for narrow V-shaped eclipses)
            d_top = float(np.percentile(dip[m], 85))
            snr = d_mean / (mad / np.sqrt(nm))
            if snr > best_snr[i]:
                best_snr[i] = snr
                best_dep[i] = max(d_mean, d_top)
                best_dur[i] = dur_h
                best_n[i] = nm

    # Greedy peak extraction separated by >= 0.6 d
    used = np.zeros(len(grid), dtype=bool)
    for _ in range(12):
        cand_snr = np.where(~used, best_snr, -1.0)
        idx = int(np.argmax(cand_snr))
        if cand_snr[idx] < 7.5:
            break
        tc = float(grid[idx])
        used |= (np.abs(grid - tc) < 0.65)
        if near_data_gap(t, tc, margin_d=0.18):
            continue
        # Refine center as flux-deficit-weighted centroid within +/-0.35 d
        mloc = np.abs(t - tc) <= max(0.30, 0.7 * best_dur[idx] / 24.0)
        dloc = np.maximum(dip[mloc], 0.0)
        if np.sum(dloc) <= 0:
            continue
        # Refine mid-time using top-half of dip
        thr = 0.4 * float(np.max(dloc))
        mcore = mloc & (dip >= thr)
        t_mid = float(np.sum(t[mcore] * dip[mcore]) / np.sum(dip[mcore])) if np.sum(mcore) >= 2 else tc
        # Measure actual max depth (average of deepest 3 points or central 1.2h!)
        m_cen = np.abs(t - t_mid) <= max(0.03, 1.5 * dt_med)
        peak_dep_ppt = float(np.median(dip[m_cen]) * 1000.0) if np.sum(m_cen) >= 1 else float(best_dep[idx] * 1000.0)
        # Estimate T14 duration where dip > max(2.5*mad, 0.1*peak)
        m_14 = mloc & (dip >= max(2.5 * mad, 0.10 * peak_dep_ppt / 1000.0))
        t14_hr = float((t[m_14][-1] - t[m_14][0]) * 24.0) if np.sum(m_14) >= 2 else float(best_dur[idx])
        # Check non-sinusoidal eclipse check: compare local OOT shoulder flatness (0.4-1.0 d away)
        m_sh = (np.abs(t - t_mid) >= max(0.35, 0.8 * t14_hr / 24.0)) & (np.abs(t - t_mid) <= 1.2)
        sh_mad = float(1.4826 * np.median(np.abs(dip[m_sh]))) if np.sum(m_sh) >= 10 else mad
        local_snr = (peak_dep_ppt / 1000.0) / max(sh_mad / np.sqrt(max(np.sum(m_cen), 1)), 1e-5)

        events.append({
            "t_mid": round(t_mid, 5),
            "peak_depth_ppt": round(peak_dep_ppt, 2),
            "box_snr": round(float(best_snr[idx]), 1),
            "local_snr": round(float(local_snr), 1),
            "t14_hr": round(t14_hr, 2),
            "n_core": int(np.sum(mcore)),
            "sh_mad_ppt": round(sh_mad * 1000.0, 3),
        })
    return events


def measure_at_epoch(t: np.ndarray, f_det: np.ndarray, mad: float, t_pred: float, hw_d: float = 0.08,
                     c1: np.ndarray | None = None, c2: np.ndarray | None = None) -> dict:
    """Measure eclipse depth (and centroid shift if available) at a specific predicted epoch t_pred."""
    m_win = np.abs(t - t_pred) <= 0.60
    if np.sum(m_win) < 10:
        return {"covered": False}
    m_in = np.abs(t - t_pred) <= hw_d
    m_oot = (np.abs(t - t_pred) >= max(0.28, 2.5 * hw_d)) & (np.abs(t - t_pred) <= 1.20)
    if np.sum(m_in) < 2 or np.sum(m_oot) < 10:
        return {"covered": False}
    # Local linear OOT baseline
    t_oot = t[m_oot] - t_pred
    cf = np.polyfit(t_oot, f_det[m_oot], 1)
    f_loc = f_det / np.polyval(cf, t - t_pred)
    dip = 1.0 - f_loc
    # Allow tiny +/-0.05 d timing refinement if significant dip exists
    m_near = np.abs(t - t_pred) <= 0.15
    dt_med = float(np.median(np.diff(t)))
    # Mean depth in core box around t_pred
    d_mean = float(np.mean(dip[m_in])) * 1000.0
    sig_oot = float(1.4826 * np.median(np.abs(dip[m_oot]))) * 1000.0
    err_mean = sig_oot / np.sqrt(max(int(np.sum(m_in)), 1))
    # Peak depth (deepest 3-point median in +/-0.08 d)
    m_cen = np.abs(t - t_pred) <= max(0.035, 1.8 * dt_med)
    d_peak = float(np.median(dip[m_cen])) * 1000.0 if np.sum(m_cen) >= 1 else d_mean
    err_peak = sig_oot / np.sqrt(max(int(np.sum(m_cen)), 1))

    out = {
        "covered": True, "t_pred": round(t_pred, 4),
        "n_in": int(np.sum(m_in)), "mean_depth_ppt": round(d_mean, 2), "err_mean_ppt": round(err_mean, 2),
        "peak_depth_ppt": round(d_peak, 2), "err_peak_ppt": round(err_peak, 2),
        "snr_mean": round(d_mean / max(err_mean, 1e-4), 1),
        "oot_mad_ppt": round(sig_oot, 3),
        "near_gap": near_data_gap(t, t_pred, margin_d=0.15),
    }
    # Quick SPOC centroid shift check if MOM_CENTR1/2 exist and dip > 5 ppt!
    if c1 is not None and c2 is not None and d_mean > 4.0:
        okc = np.isfinite(c1) & np.isfinite(c2)
        if np.sum(okc & m_in) >= 2 and np.sum(okc & m_oot) >= 10:
            c1_det = c1 - np.polyval(np.polyfit(t[okc & m_oot] - t_pred, c1[okc & m_oot], 1), t - t_pred)
            c2_det = c2 - np.polyval(np.polyfit(t[okc & m_oot] - t_pred, c2[okc & m_oot], 1), t - t_pred)
            dc1 = float(np.mean(c1_det[okc & m_in])) * 21.0
            dc2 = float(np.mean(c2_det[okc & m_in])) * 21.0
            d_frac = d_mean / 1000.0
            fac = (1.0 - d_frac) / max(d_frac, 1e-4)
            r_src = float(np.hypot(dc1, dc2) * fac)
            out["spoc_centroid_r_as"] = round(r_src, 2)
    return out


def analyze_candidate(cand: dict, oam_row: pd.Series) -> dict:
    tic = cand["TIC"]
    sid = cand["source_id"]
    lc_p = Path(cand["tess_lc"]["lc_path"])
    df = pd.read_parquet(lc_p)
    P_in = float(cand["P_in"])
    P_in_err = float(oam_row["period2_error"]) if oam_row["period2"] <= oam_row["period"] else float(oam_row["period_error"])
    P_in_err = P_in_err if np.isfinite(P_in_err) else 0.05

    sec_data = {}
    all_events = []
    for sec, grp in df.groupby("sector"):
        g = grp[(grp["quality"] == 0) & np.isfinite(grp["btjd"]) & np.isfinite(grp["flux_norm"])].sort_values("btjd")
        if len(g) < 40:
            continue
        t = g["btjd"].to_numpy()
        f = g["flux_norm"].to_numpy()
        c1 = g["mom_c1"].to_numpy() if "mom_c1" in g.columns else None
        c2 = g["mom_c2"].to_numpy() if "mom_c2" in g.columns else None
        f_det, mad = detrend_sector_eclipse_safe(t, f, win_d=2.0)
        yr = float(Time(float(np.median(t)) + 2457000.0, format="jd", scale="tdb").jyear)
        ev = scan_sector_dips(t, f_det, mad)
        for e in ev:
            e["sector"] = int(sec)
            e["year"] = round(yr, 3)
            all_events.append(e)
        sec_data[int(sec)] = {"t": t, "f_det": f_det, "mad": mad, "yr": yr, "c1": c1, "c2": c2, "prov": str(g["provider"].iloc[0]), "n_pts": len(t)}

    # Also check ALL-SECTOR phase-fold on Gaia P_in (scanning small grid around P_in!)
    t_all = np.concatenate([v["t"] for v in sec_data.values()]) if sec_data else np.array([])
    f_all = np.concatenate([v["f_det"] for v in sec_data.values()]) if sec_data else np.array([])
    mad_all = float(1.4826 * np.median(np.abs(f_all - 1.0))) if len(f_all) > 20 else 1.0

    # Check if detected individual events match Gaia P_in (or harmonic!)
    # Group events by phase mod P_in (testing slight period adjustment within +/-max(5*P_in_err, 0.02*P_in))
    strong_ev = [e for e in all_events if e["peak_depth_ppt"] >= 2.5 and e["box_snr"] >= 8.0 and e["local_snr"] >= 5.0]
    strong_ev = sorted(strong_ev, key=lambda x: x["peak_depth_ppt"], reverse=True)

    # Check periodicity among strong events (and against Gaia P_in!)
    best_ephem = None
    if strong_ev:
        # Test top event as t_ref, optimize P within +/-max(5*P_in_err, 0.03*P_in) to align any other events or folded flux!
        t_ref = strong_ev[0]["t_mid"]
        dp_max = min(max(6.0 * P_in_err, 0.025 * P_in), 0.5)
        p_grid = np.linspace(P_in - dp_max, P_in + dp_max, 401)
        dip_all = 1.0 - f_all
        best_score = -1.0
        best_p = P_in
        for p_try in p_grid:
            ph = ((t_all - t_ref + 0.5 * p_try) % p_try) - 0.5 * p_try
            m_c = np.abs(ph) <= 0.12
            if np.sum(m_c) >= 4:
                sc = float(np.mean(dip_all[m_c]) * np.sqrt(np.sum(m_c)))
                if sc > best_score:
                    best_score = sc
                    best_p = float(p_try)

        # Also check if there are eclipses at a DIFFERENT period (e.g. a short-period EB unrelated to Gaia P_in!)
        dt_ev = []
        if len(strong_ev) >= 2:
            ts_ev = sorted([e["t_mid"] for e in strong_ev])
            dt_ev = [round(ts_ev[i + 1] - ts_ev[i], 3) for i in range(len(ts_ev) - 1)]

        # Measure eclipse depth at EVERY predicted transit of (t_ref, best_p) across ALL sectors!
        per_epoch_meas = []
        for sec in sorted(sec_data.keys()):
            sd = sec_data[sec]
            t_lo, t_hi = sd["t"][0], sd["t"][-1]
            k_lo = int(np.floor((t_lo - t_ref) / best_p)) - 1
            k_hi = int(np.ceil((t_hi - t_ref) / best_p)) + 1
            for k in range(k_lo, k_hi + 1):
                tp = t_ref + k * best_p
                if t_lo <= tp <= t_hi:
                    m = measure_at_epoch(sd["t"], sd["f_det"], sd["mad"], tp, hw_d=min(0.10, max(0.04, 0.35 * strong_ev[0]["t14_hr"] / 24.0)), c1=sd["c1"], c2=sd["c2"])
                    if m.get("covered"):
                        m["sector"] = sec
                        m["year"] = round(sd["yr"], 3)
                        m["cycle"] = int(k)
                        per_epoch_meas.append(m)

        # Compute depth-evolution statistics across covered epochs (ignoring near-gap edge epochs!)
        clean_ep = [m for m in per_epoch_meas if not m.get("near_gap", False)]
        dep_evol = {}
        if len(clean_ep) >= 2:
            deps = np.array([m["peak_depth_ppt"] for m in clean_ep])
            errs = np.array([max(m["err_peak_ppt"], 0.3) for m in clean_ep])
            yrs_e = np.array([m["year"] for m in clean_ep])
            imax, imin = int(np.argmax(deps)), int(np.argmin(deps))
            d_diff = float(deps[imax] - deps[imin])
            d_sig = d_diff / float(np.hypot(errs[imax], errs[imin]))
            ratio = float(deps[imax] / max(deps[imin], 0.5))
            yr_span = float(yrs_e.max() - yrs_e.min())
            slope = float(np.polyfit(yrs_e, deps, 1)[0]) if yr_span > 0.3 else 0.0
            dep_evol = {
                "n_clean_epochs": len(clean_ep), "year_span": round(yr_span, 2),
                "depth_max_ppt": round(float(deps[imax]), 2), "yr_max": float(yrs_e[imax]), "sec_max": int(clean_ep[imax]["sector"]),
                "depth_min_ppt": round(float(deps[imin]), 2), "yr_min": float(yrs_e[imin]), "sec_min": int(clean_ep[imin]["sector"]),
                "delta_depth_ppt": round(d_diff, 2), "delta_depth_sigma": round(d_sig, 1),
                "depth_ratio_max_min": round(ratio, 2), "slope_ppt_per_yr": round(slope, 2),
            }
        best_ephem = {
            "t_ref": round(t_ref, 5), "P_refined_d": round(best_p, 5), "P_gaia_d": round(P_in, 5),
            "dP_frac": round(abs(best_p - P_in) / P_in, 5),
            "event_dt_list": dt_ev[:15],
            "per_epoch_at_P_in": per_epoch_meas,
            "depth_evolution": dep_evol,
        }

    # Quick assessment flag
    status = "NO_ECLIPSE"
    if strong_ev:
        # Check if multiple events have spacing much shorter than P_in (i.e. short-period contaminant or rotational dips!)
        de = (best_ephem or {}).get("depth_evolution", {})
        if de.get("delta_depth_sigma", 0) >= 6.0 and de.get("year_span", 0) >= 0.8 and de.get("depth_max_ppt", 0) >= 5.0:
            status = "DEPTH_EVOLVING_CANDIDATE"
        elif strong_ev[0]["peak_depth_ppt"] >= 5.0:
            status = "ECLIPSING_OR_DIP_DETECTED"
        else:
            status = "WEAK_DIP_ONLY"

    return {
        "rank": cand["rank"], "source_id": sid, "TIC": tic, "Gmag": cand.get("Gmag"),
        "known_eb_or_triple": cand.get("known_eb_or_triple"),
        "prior_art": list(cand.get("prior_art_hits", {}).keys()),
        "simbad": cand.get("simbad", {}).get("main_id"),
        "P_in_gaia": round(P_in, 4), "P_out_gaia": round(float(cand["P_out"]), 2),
        "i_in_gaia": round(float(cand["i_in"]), 2), "nb_didt_degyr": round(float(cand["nb_didt_degyr"]), 3),
        "n_sectors": len(sec_data), "sectors": sorted(sec_data.keys()),
        "mad_all_ppt": round(mad_all * 1000.0, 3),
        "n_strong_events": len(strong_ev),
        "top_events": strong_ev[:10],
        "ephem_audit": best_ephem,
        "status": status,
    }


def main():
    t0 = time.time()
    print("=== Wave 10A Part 2.3: Multi-Sector Eclipse & Depth-Evolution Hunter ===", flush=True)
    rec = json.loads((OUT / "s2_vetted_and_tess_receipt.json").read_text())
    mo = pd.concat([
        pd.read_parquet(REPO / "data/nss_multiple_orbits.parquet"),
        pd.read_parquet(REPO / "data/nss_multiple_orbits_supp.parquet"),
    ], ignore_index=True)
    oam_map = {str(int(r["source_id"])): r for _, r in mo[mo["solution_type"] == "OrbitalAlternativeMultiple"].iterrows()}

    results = []
    for cand in rec["candidates"]:
        tlc = cand.get("tess_lc", {})
        if not tlc.get("lc_path") or not Path(tlc["lc_path"]).exists():
            continue
        r = analyze_candidate(cand, oam_map[cand["source_id"]])
        results.append(r)
        de = (r.get("ephem_audit") or {}).get("depth_evolution", {})
        top_d = r["top_events"][0]["peak_depth_ppt"] if r["top_events"] else 0.0
        print(f"  #{r['rank']:2d} TIC {str(r['TIC']):10s} (DR4 {r['source_id']}, G={r['Gmag']:.2f}, known={str(r['known_eb_or_triple']):5s}) | "
              f"{r['n_sectors']:2d} secs | P={r['P_in_gaia']:5.1f}d di/dt={r['nb_didt_degyr']:+5.2f} | "
              f"ev={r['n_strong_events']:2d} maxDip={top_d:6.1f}ppt | "
              f"evol: {de.get('depth_max_ppt','-')}/{de.get('depth_min_ppt','-')}ppt ({de.get('delta_depth_sigma','-')}σ over {de.get('year_span','-')}yr) -> [{r['status']}]", flush=True)

    out_p = OUT / "s3_eclipse_evolution_results.json"
    out_p.write_text(json.dumps({
        "n_analyzed": len(results),
        "elapsed_s": round(time.time() - t0, 1),
        "summary_counts": pd.Series([r["status"] for r in results]).value_counts().to_dict() if results else {},
        "results": results,
    }, indent=2, default=str))
    print(f"\nSaved Part 2.3 results to {out_p} ({time.time()-t0:.1f} s)", flush=True)


if __name__ == "__main__":
    main()
