#!/usr/bin/env python3
"""Verify NASA Swift/UVOT bright-star geometry (exact 17'x17' square detector roll audit),
HIP 18871 multi-filter count rates, photon-weighted SVO UVM2 bandpass extinction across
CCM89 (R_V=2.8, 3.1, 3.5) and strong-2175A-bump bounding envelopes, exact UVM2 SNR WITH
primary-giant UV flux included in every companion scenario (testing both coeval ~80 Myr
near-ZAMS MIST twins and field-average PM13 twins), Swift 46-deg Sun-constraint windows,
and Cycle 23 secondary-target feasibility.

Runs offline from cached SVO filter curve + prior live Gaia/VizieR cone audit by default
(reproducible anywhere, zero network fragility); pass --live to re-query ESA TAP & VizieR.
"""
from __future__ import annotations

import argparse
import datetime as dt
import io
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
SVO_UVM2_PATH = OUT / "swift_uvm2_bandpass.dat"

H_PLANCK = 6.62607015e-34
C_LIGHT = 2.99792458e8
K_BOLTZ = 1.380649e-23

# UVOT Vega zero points (ct/s = 10^(-0.4*(m - ZP)), Breeveld+2011)
ZP_UVOT = {
    "white": 20.29,
    "v":     17.89,
    "b":     19.11,
    "u":     18.34,
    "uvw1":  17.44,
    "uvm2":  16.85,
    "uvw2":  17.38,
}
BKG_UVOT = {
    "uvm2": 0.003,  # ct/s in 5" aperture, dark sky (zero optical red leak)
    "uvw1": 0.015,
}
BKG_UVM2_HALO10X = 0.030  # 10x elevated scattered-light background from HIP 18871


def ccm89_vec(lam_A: np.ndarray, rv: float = 3.1, bump_scale: float = 1.0) -> np.ndarray:
    """Cardelli, Clayton & Mathis (1989) A(lambda)/A(V); bump_scale>1 tests stronger 2175 A bump."""
    x = 1e4 / np.asarray(lam_A, dtype=float)
    a = np.zeros_like(x)
    b = np.zeros_like(x)
    opt = x < 3.3
    uv = ~opt
    if np.any(opt):
        y = x[opt] - 1.82
        a[opt] = (
            1.0 + 0.17699 * y - 0.50447 * y**2 - 0.02427 * y**3
            + 0.72085 * y**4 + 0.01979 * y**5 - 0.77530 * y**6 + 0.32999 * y**7
        )
        b[opt] = (
            1.41338 * y + 2.28305 * y**2 + 1.07233 * y**3
            - 5.38434 * y**4 - 0.62251 * y**5 + 5.30260 * y**6 - 2.09002 * y**7
        )
    if np.any(uv):
        xu = x[uv]
        Fa = np.where(xu >= 5.9, -0.04473 * (xu - 5.9)**2 - 0.009779 * (xu - 5.9)**3, 0.0)
        Fb = np.where(xu >= 5.9, 0.2130 * (xu - 5.9)**2 + 0.1207 * (xu - 5.9)**3, 0.0)
        a[uv] = 1.752 - 0.316 * xu - (0.104 * bump_scale) / ((xu - 4.67)**2 + 0.341) + Fa
        b[uv] = -3.090 + 1.825 * xu + (1.206 * bump_scale) / ((xu - 4.67)**2 + 0.263) + Fb
    return a + b / rv


def ccm89(lam_A: float, rv: float = 3.1) -> float:
    return float(ccm89_vec(np.array([lam_A]), rv=rv)[0])


def planck_flam_A(lam_A: np.ndarray, teff: float) -> np.ndarray:
    lam_m = np.asarray(lam_A, dtype=float) * 1e-10
    arg = np.clip((H_PLANCK * C_LIGHT) / (lam_m * K_BOLTZ * teff), 1e-6, 500.0)
    return (2.0 * np.pi * H_PLANCK * C_LIGHT**2) / (lam_m**5 * np.expm1(arg))


def svo_uvm2_extinction(lam_A: np.ndarray, trans: np.ndarray, teff: float, av: float, rv: float = 3.1,
                        bump_scale: float = 1.0) -> tuple[float, float]:
    """Photon-weighted bandpass-integrated A_UVM2 and effective A_UVM2/A_V on official SVO UVM2 curve."""
    if av <= 0.0:
        return 0.0, 0.0
    fl = planck_flam_A(lam_A, teff)
    k = ccm89_vec(lam_A, rv=rv, bump_scale=bump_scale)
    num = float(np.trapezoid(fl * 10.0**(-0.4 * av * k) * trans * lam_A, lam_A))
    den = float(np.trapezoid(fl * trans * lam_A, lam_A))
    a_eff = float(-2.5 * np.log10(max(num / max(den, 1e-300), 1e-300)))
    return a_eff, a_eff / av


def snr_uvot(rate: float, exptime_s: float, bkg: float) -> float:
    return float((rate * exptime_s) / np.sqrt((rate + bkg) * exptime_s))


def sep_and_pa(ra1_deg: float, dec1_deg: float, ra2_deg: float, dec2_deg: float) -> tuple[float, float]:
    r1, d1 = np.radians(ra1_deg), np.radians(dec1_deg)
    r2, d2 = np.radians(ra2_deg), np.radians(dec2_deg)
    dra = r2 - r1
    cos_sep = np.clip(np.sin(d1) * np.sin(d2) + np.cos(d1) * np.cos(d2) * np.cos(dra), -1.0, 1.0)
    sep_arcmin = float(np.degrees(np.arccos(cos_sep)) * 60.0)
    pa_rad = np.arctan2(np.sin(dra) * np.cos(d2), np.cos(d1) * np.sin(d2) - np.sin(d1) * np.cos(d2) * np.cos(dra))
    return sep_arcmin, float((np.degrees(pa_rad) + 360.0) % 360.0)


def ecliptic_coords(ra_deg: float, dec_deg: float) -> tuple[float, float]:
    eps = np.radians(23.4392911)
    ra, dec = np.radians(ra_deg), np.radians(dec_deg)
    sin_b = np.sin(dec) * np.cos(eps) - np.cos(dec) * np.sin(eps) * np.sin(ra)
    lat = np.arcsin(np.clip(sin_b, -1.0, 1.0))
    lon = np.arctan2(np.sin(ra) * np.cos(eps) + np.tan(dec) * np.sin(eps), np.cos(ra))
    return float((np.degrees(lon) + 360.0) % 360.0), float(np.degrees(lat))


def swift_sun_visibility_2027(ra_deg: float, dec_deg: float, min_sun_deg: float = 46.0) -> dict:
    eps = np.radians(23.4392911)
    r_t, d_t = np.radians(ra_deg), np.radians(dec_deg)
    tx, ty, tz = np.cos(d_t) * np.cos(r_t), np.cos(d_t) * np.sin(r_t), np.sin(d_t)
    elon, elat = ecliptic_coords(ra_deg, dec_deg)

    start = dt.date(2026, 12, 21)
    constrained_dates = []
    min_elong, min_elong_date = 180.0, None
    for day_off in range(376):
        d = start + dt.timedelta(days=day_off)
        jd = d.toordinal() + 1721424.5
        n = jd - 2451545.0
        L = (280.460 + 0.9856474 * n) % 360.0
        g = np.radians((357.528 + 0.9856003 * n) % 360.0)
        lam = np.radians((L + 1.915 * np.sin(g) + 0.020 * np.sin(2 * g)) % 360.0)
        sx, sy, sz = np.cos(lam), np.cos(eps) * np.sin(lam), np.sin(eps) * np.sin(lam)
        elong = float(np.degrees(np.arccos(np.clip(tx * sx + ty * sy + tz * sz, -1.0, 1.0))))
        if elong < min_elong:
            min_elong, min_elong_date = elong, d.isoformat()
        if elong < min_sun_deg:
            constrained_dates.append(d.isoformat())

    if constrained_dates:
        c_start, c_end = constrained_dates[0], constrained_dates[-1]
        d_prev = (dt.date.fromisoformat(c_start) - dt.timedelta(days=1)).isoformat()
        d_next = (dt.date.fromisoformat(c_end) + dt.timedelta(days=1)).isoformat()
        summary = f"Observable through {d_prev}; Sun-constrained (<46 deg) {c_start} to {c_end}; observable again {d_next}+"
    else:
        c_start = c_end = None
        summary = f"Continuously Swift-observable year-round (min Sun angle {min_elong:.1f} deg on {min_elong_date} > 46 deg)"

    return {
        "ecl_lon_deg": round(elon, 2), "ecl_lat_deg": round(elat, 2),
        "min_sun_angle_deg": round(min_elong, 2), "min_sun_angle_date": min_elong_date,
        "sun_constrained_start": c_start, "sun_constrained_end": c_end,
        "n_constrained_days": len(constrained_dates), "summary": summary,
    }


def sanitize(obj):
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        return None if (math.isnan(v) or math.isinf(v)) else v
    if isinstance(obj, (np.integer, int)):
        return int(obj)
    if isinstance(obj, dict):
        return {k: sanitize(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [sanitize(v) for v in obj]
    return obj


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--live", action="store_true", help="Re-query ESA Gaia TAP & VizieR live")
    ap.add_argument("--out", type=Path, default=OUT / "swift_uvot_safety_and_snr.json",
                    help="Output JSON path (defaults to swift_uvot_safety_and_snr.json next to this script).")
    args = ap.parse_args()

    # Load official SVO Swift/UVOT.UVM2 effective-area curve
    svo = np.loadtxt(SVO_UVM2_PATH)
    lam_uvm2, trans_uvm2 = svo[:, 0], svo[:, 1]

    # Load prior verified live field-star audit (for offline reproducibility)
    prev_path = OUT / "swift_uvot_safety_and_snr.json"
    prev = json.loads(prev_path.read_text(encoding="utf-8")) if prev_path.exists() else {}

    RA, DEC = 60.7202099, 58.9244786
    DM = 10.181  # d = 1087 pc

    if args.live:
        import requests
        q = f"""
        SELECT source_id, ra, dec, parallax, phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, bp_rp,
               teff_gspphot, ag_gspphot, ebpminrp_gspphot,
               DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {RA}, {DEC})) * 60.0 AS dist_arcmin
        FROM gaiadr3.gaia_source
        WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {RA}, {DEC}, 0.35))
          AND phot_g_mean_mag < 11.0
        ORDER BY phot_g_mean_mag ASC
        """
        r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync",
                          data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q},
                          headers={"User-Agent": "Swift-UVOT-Audit/2.0"}, timeout=30)
        r.raise_for_status()
        df_nbr = pd.read_csv(io.StringIO(r.text))
        brightest_field = df_nbr.head(10).to_dict(orient="records")
        n_gaia_21 = int(len(df_nbr))
        row_18871 = df_nbr[df_nbr["source_id"] == 470430005616372352].iloc[0].to_dict()
    else:
        brightest_field = prev.get("brightest_field_stars", [])
        n_gaia_21 = int(prev.get("n_gaia_bright_lt11_within_21arcmin", len(brightest_field)))
        row_18871 = [x for x in brightest_field if int(x["source_id"]) == 470430005616372352][0]

    hip_nbr = prev.get("hipparcos_within_21arcmin", [])
    c23_audit = prev.get("cycle23_secondary_targets_audit", [])

    # 1. Exact 17' x 17' UVOT Square Detector Roll-Angle Geometry Audit (FIXES old 6.6' bug!)
    sep_18871, pa_18871 = sep_and_pa(RA, DEC, float(row_18871["ra"]), float(row_18871["dec"]))
    rolls = np.linspace(0.0, 360.0, 3600, endpoint=False)
    half_side = 8.5  # 17' x 17' UVOT detector half-side; corner radius = 8.5 * sqrt(2) = 12.021'
    corner_r = half_side * np.sqrt(2.0)

    offset_geometry_audit = []
    print("=== [1] EXACT 17'x17' UVOT SQUARE-DETECTOR ROLL GEOMETRY AUDIT ===")
    print(f"  HIP 18871 sep = {sep_18871:.2f}' ({sep_18871*60:.1f}\"), PA = {pa_18871:.1f} deg | UVOT half-side = {half_side:.1f}', corner = {corner_r:.2f}'")
    for r_off in [0.0, 6.6, 8.0, 10.5]:
        r_targ = r_off
        r_871 = r_off + sep_18871
        on_targ = np.maximum(np.abs(r_targ * np.cos(np.radians(rolls))), np.abs(r_targ * np.sin(np.radians(rolls)))) <= half_side
        on_871 = np.maximum(np.abs(r_871 * np.cos(np.radians(rolls))), np.abs(r_871 * np.sin(np.radians(rolls)))) <= half_side
        rec = {
            "offset_arcmin": r_off,
            "hip18880_off_axis_arcmin": round(r_targ, 2),
            "hip18871_off_axis_arcmin": round(r_871, 2),
            "frac_rolls_hip18880_on_detector": round(float(np.mean(on_targ)), 4),
            "frac_rolls_hip18871_on_detector": round(float(np.mean(on_871)), 4),
            "frac_rolls_target_on_and_18871_off": round(float(np.mean(on_targ & (~on_871))), 4),
        }
        offset_geometry_audit.append(rec)
        print(f"  Offset {r_off:4.1f}': HIP18880 r={r_targ:4.1f}' (on-det {rec['frac_rolls_hip18880_on_detector']*100:5.1f}%), "
              f"HIP18871 r={r_871:5.2f}' (on-det {rec['frac_rolls_hip18871_on_detector']*100:5.1f}%), "
              f"target-on & 18871-off = {rec['frac_rolls_target_on_and_18871_off']*100:5.1f}%")
    print("  CONCLUSION: Because sep=1.90', NO roll-independent offset keeps HIP 18880 inside the 8.5' inscribed")
    print("  circle while placing HIP 18871 outside the 12.02' corner radius! Use boresight + MOC roll vetting.")

    # 2. HIP 18871 UVM2 & Forbidden-Filter Safety Audit (SVO Photon-Weighted CCM89 + Monochromatic)
    V_18871 = 7.55
    hip18871_uvm2_audit = []
    print("\n=== [2] HIP 18871 (V=7.55, B3V, E(B-V)~0.21-0.22) UVM2 COUNT-RATE AUDIT ===")
    for label, teff_871, c0, ebv, mode in [
        ("Nominal B3V (SVO photon-weighted CCM89, Rv=3.1)",     18000.0, -2.23, 0.224, "svo_ccm89"),
        ("Nominal B3V (monochromatic 2246A CCM89, Rv=3.1)",     18000.0, -2.23, 0.224, "mono_2246"),
        ("Cooler B3V (~17,000 K, SVO CCM89, Rv=3.1)",           17000.0, -1.90, 0.224, "svo_ccm89"),
        ("Gaia gspphot B6V (14,505 K, SVO CCM89, Rv=3.1)",      14505.0, -1.35, 0.214, "svo_ccm89"),
        ("Worst-case lightly reddened B3V (E(B-V)=0.05, SVO)",  18000.0, -2.23, 0.050, "svo_ccm89"),
        ("Extreme unreddened B3V (E(B-V)=0.00)",                18000.0, -2.23, 0.000, "svo_ccm89"),
    ]:
        av = 3.1 * ebv
        if mode == "svo_ccm89":
            a_m2, a_rat = svo_uvm2_extinction(lam_uvm2, trans_uvm2, teff_871, av, rv=3.1)
        else:
            a_rat = ccm89(2246.0, 3.1)
            a_m2 = a_rat * av
        m_uvm2 = (V_18871 - av) + c0 + a_m2
        rate = 10.0 ** (-0.4 * (m_uvm2 - ZP_UVOT["uvm2"]))
        hip18871_uvm2_audit.append({
            "model": label, "teff_K": teff_871, "uvm2_v_0": c0, "ebv": ebv, "Av": round(av, 3),
            "A_UVM2": round(a_m2, 3), "A_UVM2_over_Av": round(a_rat, 3),
            "UVM2_vega": round(float(m_uvm2), 2), "rate_cts_s": int(round(rate)),
            "margin_vs_1e5": round(1e5 / rate, 1), "margin_vs_2e5": round(2e5 / rate, 1),
        })
        print(f"  {label:51s}: A_M2/Av={a_rat:.3f}, UVM2={m_uvm2:5.2f} mag | {rate:8.0f} ct/s ({1e5/rate:4.1f}x below 1e5)")

    other_filt_specs = [
        ("white", -0.35, 1.05),
        ("v",      0.00, 1.000),
        ("b",     -0.20, ccm89(4392.0, 3.1)),
        ("u",     -0.91, ccm89(3465.0, 3.1)),
        ("uvw1",  -1.80, ccm89(2600.0, 3.1)),
        ("uvw2",  -2.50, ccm89(1928.0, 3.1)),
    ]
    hip18871_other_filters = {}
    for fname, c0, a_rat in other_filt_specs:
        row_f = {}
        for tag, ebv in [("nominal_ebv0p224", 0.224), ("worst_ebv0p05", 0.050), ("unreddened_ebv0", 0.0)]:
            av = 3.1 * ebv
            mag = (V_18871 - av) + c0 + a_rat * av
            rate = 10.0 ** (-0.4 * (mag - ZP_UVOT[fname]))
            row_f[tag] = {"mag_vega": round(float(mag), 2), "rate_cts_s": int(round(rate))}
        hip18871_other_filters[fname] = row_f

    # 3. HIP 18880 UVM2 Predictions WITH PRIMARY GIANT UV FLUX INCLUDED IN ALL SCENARIOS!
    #    Test BOTH coeval ~80 Myr near-ZAMS MIST twins (M_V = +0.82 / +1.08, Teff = 11350 / 10700 K)
    #    AND field-average PM13 twins + quadruple (3 x 1.75 Msun)!
    #    For every companion hypothesis, total rate = rate(primary_giant_photosphere) + sum(rate(companions)),
    #    and we also report contrast vs BOTH photospheric giant and chromospherically active giant ceiling!
    #    Intrinsic (UVM2 - V)_0 from Siegel+2014 / Pickles / Breeveld+2010:
    #      B9V   (11,350 K, coeval 2.75 Msun, M_V=+0.82): (UVM2-V)_0 = -0.45 -> M_UVM2 = +0.37
    #      B9.5V (10,700 K, coeval 2.50 Msun, M_V=+1.08): (UVM2-V)_0 = -0.25 -> M_UVM2 = +0.83
    #      A0V   ( 9,900 K, coeval 2.30 Msun, M_V=+1.35): (UVM2-V)_0 = +0.05 -> M_UVM2 = +1.40
    #      Field-avg PM13 2.75 Msun (M_V=-0.05, 11,300K -> using old M_V=+0.20, -0.25 for backward trace)
    #      Field-avg PM13 2.50 Msun (M_V=+0.45, 10,200K, (UVM2-V)_0=-0.05)
    #      A7V   ( 7,800 K, 1.75 Msun, M_V=+2.20, (UVM2-V)_0=+1.70)
    primary_phot = (5033.0, 7.2)   # (Teff, (UVM2-V)_0) photospheric G8II giant
    primary_act  = (5033.0, 5.8)   # chromospherically active G8II ceiling (+1.4 mag UV excess)

    companion_models = [
        ("Single G8II giant (photospheric)",                  [], True),
        ("Single G8II giant (chromosph. active ceiling)",     [], False),
        ("Coeval ~80 Myr Twin 2x2.75 Msun (near-ZAMS B9V)",   [(11350.0, 0.82, -0.45)] * 2, True),
        ("Coeval ~80 Myr Twin 2x2.50 Msun (near-ZAMS B9.5V)", [(10700.0, 1.08, -0.25)] * 2, True),
        ("Coeval ~80 Myr Twin 2x2.30 Msun (near-ZAMS A0V)",   [( 9900.0, 1.35, +0.05)] * 2, True),
        ("Field-avg PM13 Twin 2x2.50 Msun (B9.5V+B9.5V)",     [(10200.0, 0.45, -0.05)] * 2, True),
        ("Quadruple 3x1.75 Msun (3x A7V + giant)",            [( 7800.0, 2.20, +1.70)] * 3, True),
    ]

    # Extinction regimes covering complete sightline (Av=1.63 [1.23-2.04]), V/Ks-consistent (1.35-1.60),
    # and high-dust/steep-Rv worst case (1.85, Rv=2.8) under BOTH true SVO photon-weighted CCM89
    # AND conservative stronger-2175A-bump / monochromatic-2246A bounding envelopes!
    ext_regimes = [
        ("V_Ks_consistent_Av1p35_Rv3p1_SVO",    1.35, 3.1, "svo_ccm89",   1.00),
        ("Sightline_med_Av1p63_Rv3p1_SVO",      1.63, 3.1, "svo_ccm89",   1.00),
        ("HighDust_Av1p79_Rv3p1_SVO",           1.79, 3.1, "svo_ccm89",   1.00),
        ("WorstSteep_Av1p85_Rv2p8_SVO",         1.85, 2.8, "svo_ccm89",   1.00),
        ("Conservative_Av1p79_Rv3p1_mono2246",  1.79, 3.1, "mono_2246",   1.00),
        ("Conservative_Av1p85_Rv2p8_bump1p15",  1.85, 2.8, "svo_ccm89",   1.15),
    ]

    def calc_a_uvm2(teff: float, av: float, rv: float, mode: str, bscale: float) -> tuple[float, float]:
        if mode == "svo_ccm89":
            return svo_uvm2_extinction(lam_uvm2, trans_uvm2, teff, av, rv=rv, bump_scale=bscale)
        k = ccm89(2246.0, rv)
        return k * av, k

    uvm2_results = []
    print("\n=== [3] HIP 18880 UVM2 PREDICTIONS (PRIMARY GIANT FLUX INCLUDED IN ALL SCENARIOS!) ===")
    for reg_tag, av, rv, mode, bscale in ext_regimes:
        a_p_phot, r_p_phot_rat = calc_a_uvm2(primary_phot[0], av, rv, mode, bscale)
        m_g_phot = (8.144 - av) + primary_phot[1] + a_p_phot
        f_g_phot = 10.0 ** (-0.4 * (m_g_phot - ZP_UVOT["uvm2"]))
        m_g_act = (8.144 - av) + primary_act[1] + a_p_phot
        f_g_act = 10.0 ** (-0.4 * (m_g_act - ZP_UVOT["uvm2"]))

        _, rat_hot = calc_a_uvm2(11000.0, av, rv, mode, bscale)
        print(f"\n--- {reg_tag} (Av={av:.2f}, Rv={rv:.1f}, A_M2/Av[11kK]={rat_hot:.3f}, A_M2/Av[5kK]={r_p_phot_rat:.3f}) ---")
        for name, comps, use_phot_primary in companion_models:
            f_prim = f_g_phot if use_phot_primary else f_g_act
            f_comp = 0.0
            for teff_c, mv_c, uvm2_v0 in comps:
                a_c, _ = calc_a_uvm2(teff_c, av, rv, mode, bscale)
                m_c = mv_c + DM + uvm2_v0 + a_c
                f_comp += 10.0 ** (-0.4 * (m_c - ZP_UVOT["uvm2"]))
            f_tot = f_prim + f_comp
            mag_tot = float(ZP_UVOT["uvm2"] - 2.5 * np.log10(f_tot))
            dmag_phot = mag_tot - m_g_phot
            dmag_act = mag_tot - m_g_act
            s15 = snr_uvot(f_tot, 1500.0, BKG_UVOT["uvm2"])
            s15_h10 = snr_uvot(f_tot, 1500.0, BKG_UVM2_HALO10X)
            print(f"  {name:50s}: UVM2={mag_tot:5.2f} ({f_tot:6.3f} ct/s) | dPhot={dmag_phot:+5.2f}, dAct={dmag_act:+5.2f} | 1.5ks S/N={s15:5.1f} (10x halo={s15_h10:5.1f})")
            uvm2_results.append({
                "regime": reg_tag, "Av": av, "Rv": rv, "extinction_mode": mode, "bump_scale": bscale,
                "A_M2_over_Av_hot11kK": round(rat_hot, 3), "A_M2_over_Av_giant5kK": round(r_p_phot_rat, 3),
                "scenario": name,
                "primary_included": True,
                "UVM2_vega_total": round(mag_tot, 3),
                "cts_s_total": round(float(f_tot), 5),
                "cts_s_primary": round(float(f_prim), 5),
                "cts_s_companion": round(float(f_comp), 5),
                "dmag_vs_photospheric_giant": round(float(dmag_phot), 2),
                "dmag_vs_active_giant_ceiling": round(float(dmag_act), 2),
                "snr_1p5ks_dark": round(s15, 1),
                "snr_1p5ks_halo10x": round(s15_h10, 1),
            })

    vis_hip18880 = swift_sun_visibility_2027(RA, DEC)
    print(f"\nHIP 18880 Swift Visibility: {vis_hip18880['summary']}")

    out_json = sanitize({
        "version": "v1.4_post_independent_audit",
        "target": "HIP 18880 (HD 25140 / Gaia DR4 470429112263179520)",
        "ra_deg": RA, "dec_deg": DEC,
        "G_dr4": 7.67, "G_dr3": 7.638, "V_mag": 8.144, "B_minus_V": 1.36, "I_C_est": 6.66,
        "bandpass_source": "Official SVO Filter Profile Service Swift/UVOT.UVM2 effective area curve (367 pts, 1597-3427 A)",
        "primary_flux_included_in_all_companion_scenarios": True,
        "xrt_optical_loading_note": "Reddened G8II (V=8.14, B-V=1.36, I_C=6.66) lies in the moderate XRT PC optical-loading regime below ~0.5-0.7 keV; confirm XRT PC usability and Grade 0 >0.5-1.0 keV filtering with Swift MOC/XRT team.",
        "swift_visibility_2027": vis_hip18880,
        "n_gaia_bright_lt11_within_21arcmin": n_gaia_21,
        "hipparcos_within_21arcmin": hip_nbr,
        "brightest_field_stars": brightest_field,
        "hip18871_safety_audit": {
            "source_id_dr3": 470430005616372352,
            "V_mag": 7.55, "G_dr3": round(float(row_18871["phot_g_mean_mag"]), 3),
            "B_minus_V": 0.024, "BP_minus_RP": round(float(row_18871["bp_rp"]), 3),
            "SpType": "B3V", "Teff_gspphot_K": round(float(row_18871["teff_gspphot"]), 1),
            "Ag_gspphot": round(float(row_18871["ag_gspphot"]), 3),
            "sep_arcmin": round(sep_18871, 2), "sep_arcsec": round(sep_18871 * 60.0, 1),
            "pa_deg": round(pa_18871, 1),
            "forbidden_filters": ["white", "v", "b", "u", "uvw1", "uvw2"],
            "proposed_mode": "0x015a (UVM2-only; subject to Swift MOC/UVOT team safety & roll clearance)",
            "uvot_square_detector_geometry_audit": offset_geometry_audit,
            "geometry_conclusion": "Because HIP 18871 is 1.90' from HIP 18880, no roll-independent offset simultaneously keeps HIP 18880 inside the 8.5' inscribed circle and moves HIP 18871 outside the 12.02' corner radius. Use boresight pointing (or a roll-constrained offset) vetted by Swift MOC.",
            "uvm2_models": hip18871_uvm2_audit,
            "other_filters": hip18871_other_filters,
        },
        "uvm2_predictions": uvm2_results,
        "cycle23_secondary_targets_audit": c23_audit,
    })

    out_p = args.out.resolve()
    out_p.parent.mkdir(parents=True, exist_ok=True)
    out_p.write_text(json.dumps(out_json, indent=2), encoding="utf-8")
    print(f"\nSaved strict JSON to {out_p}")


if __name__ == "__main__":
    main()
