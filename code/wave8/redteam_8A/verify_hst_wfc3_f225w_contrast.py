#!/usr/bin/env python3
"""Standalone, portable HST/WFC3 UVIS1 F225W synthetic-photometry & red-leak
verification for HIP 18880 (HD 25140; Gaia DR4 470429112263179520).

Computes photon-weighted WFC3/UVIS1 F225W count rates, >400 nm optical red-leak
shares (giant-only vs. composite giant + coeval late-B twins), and brightening
contrasts across the V-K_s-consistent extinction/temperature grid (A_V = 1.23-1.61,
R_V = 3.1; T_eff = 5,000-5,250 K) plus the high-extinction sensitivity case
(A_V = 1.85, R_V = 2.8), along with whole-PSF rates for the 114" neighbor HIP 18871.

Public STScI reference inputs (auto-cached in code/wave8/redteam_8A/f225w_cache/):
  - WFC3/UVIS1 F225W throughput (UVIS.zip -> wfc3_uvis1_f225w.txt):
      https://www.stsci.edu/files/live/sites/www/files/home/hst/instrumentation/wfc3/performance/throughputs/_documents/UVIS.zip
  - Castelli & Kurucz (2004) solar-metallicity atmospheres (ckp00):
      https://ssb.stsci.edu/trds/grid/ck04models/ckp00/ckp00_<Teff>.fits
  - Johnson V passband:
      https://ssb.stsci.edu/trds/comp/nonhst/johnson_v_004_syn.fits
  - CALSPEC Vega reference (alpha_lyr_stis_011.fits, V = 0.03):
      https://ssb.stsci.edu/trds/calspec/alpha_lyr_stis_011.fits
  - Extinction law: Cardelli, Clayton & Mathis (1989, ApJ, 345, 245; CCM89).

Usage:
  python3 code/wave8/redteam_8A/verify_hst_wfc3_f225w_contrast.py          # offline from cache
  python3 code/wave8/redteam_8A/verify_hst_wfc3_f225w_contrast.py --fetch  # download missing cache files first
"""
from __future__ import annotations

import argparse
import hashlib
import json
import ssl
import urllib.request
import zipfile
from pathlib import Path

import numpy as np
from astropy.io import fits

ROOT = Path(__file__).resolve().parents[3]
CACHE_DIR = ROOT / "code/wave8/redteam_8A/f225w_cache"
OUT_JSON = ROOT / "outputs/wave8/track8A_hip18880_wide_bh/hst_wfc3_f225w_contrast_verification.json"

# Physical & telescope constants
H_CGS = 6.62607015e-27        # erg s
C_CGS = 2.99792458e10         # cm s^-1
A_HST_CM2 = 45239.0           # HST primary mirror collecting area (cm^2)
VEGA_V_MAG = 0.03             # CALSPEC Vega Johnson V zeropoint
COMBINED_V_MAG = 8.14         # HIP 18880 combined Johnson V magnitude
DM_HIP18880 = 10.181          # Distance modulus (d = 1087 pc)
WL_MIN_A = 1150.0             # Integration lower bound (Angstrom)
WL_MAX_A = 11000.0            # Integration upper bound (Angstrom)
WL_STEP_A = 1.0               # Integration grid step (Angstrom)
RED_LEAK_CUT_A = 4000.0       # Optical red-leak cutoff (400 nm = 4000 Angstrom)
WFC3_SAT_PLANNING_E = 56700.0 # 63,000 e-/pix ETC ceiling with >=10% headroom

URLS = {
    "UVIS.zip": "https://www.stsci.edu/files/live/sites/www/files/home/hst/instrumentation/wfc3/performance/throughputs/_documents/UVIS.zip",
    "johnson_v_004_syn.fits": "https://ssb.stsci.edu/trds/comp/nonhst/johnson_v_004_syn.fits",
    "alpha_lyr_stis_011.fits": "https://ssb.stsci.edu/trds/calspec/alpha_lyr_stis_011.fits",
    "ckp00_5000.fits": "https://ssb.stsci.edu/trds/grid/ck04models/ckp00/ckp00_5000.fits",
    "ckp00_5250.fits": "https://ssb.stsci.edu/trds/grid/ck04models/ckp00/ckp00_5250.fits",
    "ckp00_10750.fits": "https://ssb.stsci.edu/trds/grid/ck04models/ckp00/ckp00_10750.fits",
    "ckp00_11250.fits": "https://ssb.stsci.edu/trds/grid/ck04models/ckp00/ckp00_11250.fits",
    "ckp00_12000.fits": "https://ssb.stsci.edu/trds/grid/ck04models/ckp00/ckp00_12000.fits",
    "ckp00_14000.fits": "https://ssb.stsci.edu/trds/grid/ck04models/ckp00/ckp00_14000.fits",
    "ckp00_15000.fits": "https://ssb.stsci.edu/trds/grid/ck04models/ckp00/ckp00_15000.fits",
    "ckp00_19000.fits": "https://ssb.stsci.edu/trds/grid/ck04models/ckp00/ckp00_19000.fits",
}

# Coeval 80 Myr MIST v1.2 near-ZAMS twins (from rt7_verify_codex_hip18880.json A7)
TWINS = [
    {"mass_msun": 2.50, "M_V": 1.08, "ck04_teff_K": 10750, "ck04_file": "ckp00_10750.fits"},
    {"mass_msun": 2.75, "M_V": 0.82, "ck04_teff_K": 11250, "ck04_file": "ckp00_11250.fits"},
    {"mass_msun": 3.00, "M_V": 0.56, "ck04_teff_K": 12000, "ck04_file": "ckp00_12000.fits"},
]

CASES = [
    {"label": "T5000_Av1p23_Rv3p1", "giant_teff_K": 5000, "A_V": 1.23, "R_V": 3.1, "in_preferred_Av_range": True},
    {"label": "T5000_Av1p50_Rv3p1", "giant_teff_K": 5000, "A_V": 1.50, "R_V": 3.1, "in_preferred_Av_range": True},
    {"label": "T5250_Av1p50_Rv3p1", "giant_teff_K": 5250, "A_V": 1.50, "R_V": 3.1, "in_preferred_Av_range": True},
    {"label": "T5250_Av1p61_Rv3p1", "giant_teff_K": 5250, "A_V": 1.61, "R_V": 3.1, "in_preferred_Av_range": True},
    {"label": "T5250_Av1p85_Rv2p8", "giant_teff_K": 5250, "A_V": 1.85, "R_V": 2.8, "in_preferred_Av_range": False},
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def ensure_inputs(fetch: bool) -> dict[str, dict[str, object]]:
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    ctx = None
    if fetch:
        try:
            import certifi  # type: ignore
            ctx = ssl.create_default_context(cafile=certifi.where())
        except ImportError:
            ctx = ssl.create_default_context()
    provenance: dict[str, dict[str, object]] = {}
    for fname, url in URLS.items():
        dst = CACHE_DIR / fname
        if not dst.exists():
            if not fetch:
                raise FileNotFoundError(
                    f"Missing cached STScI input {dst}. Re-run with --fetch to download from {url}."
                )
            req = urllib.request.Request(url, headers={"User-Agent": "HIP18880-F225W-Verify/1.0"})
            with urllib.request.urlopen(req, timeout=60, context=ctx) as resp:
                dst.write_bytes(resp.read())
        provenance[fname] = {
            "url": url,
            "bytes": dst.stat().st_size,
            "sha256_16": sha256_file(dst)[:16],
        }
    # Extract wfc3_uvis1_f225w.txt from UVIS.zip if not already extracted
    f225_txt = CACHE_DIR / "wfc3_uvis1_f225w.txt"
    if not f225_txt.exists():
        with zipfile.ZipFile(CACHE_DIR / "UVIS.zip") as zf:
            matches = [n for n in zf.namelist() if Path(n).name.lower() == "wfc3_uvis1_f225w.txt"]
            if not matches:
                raise RuntimeError("wfc3_uvis1_f225w.txt not found inside UVIS.zip")
            f225_txt.write_bytes(zf.read(matches[0]))
    provenance["wfc3_uvis1_f225w.txt"] = {
        "extracted_from": "UVIS.zip",
        "bytes": f225_txt.stat().st_size,
        "sha256_16": sha256_file(f225_txt)[:16],
    }
    return provenance


def ccm89_a_over_av(wl_angstrom: np.ndarray, r_v: float) -> np.ndarray:
    """Cardelli, Clayton & Mathis (1989, ApJ, 345, 245) extinction law A(lambda)/A_V."""
    x = 1.0e4 / np.asarray(wl_angstrom, dtype=float)  # inverse microns
    a = np.zeros_like(x)
    b = np.zeros_like(x)

    # Infrared: 0.3 <= x < 1.1
    m_ir = (x >= 0.3) & (x < 1.1)
    if np.any(m_ir):
        xi = x[m_ir]
        a[m_ir] = 0.574 * (xi ** 1.61)
        b[m_ir] = -0.527 * (xi ** 1.61)

    # Optical / NIR: 1.1 <= x < 3.3
    m_opt = (x >= 1.1) & (x < 3.3)
    if np.any(m_opt):
        y = x[m_opt] - 1.82
        a[m_opt] = (
            1.0
            + 0.17699 * y
            - 0.50447 * y**2
            - 0.02427 * y**3
            + 0.72085 * y**4
            + 0.01979 * y**5
            - 0.77530 * y**6
            + 0.32999 * y**7
        )
        b[m_opt] = (
            1.41338 * y
            + 2.28305 * y**2
            + 1.07233 * y**3
            - 5.38434 * y**4
            - 0.62251 * y**5
            + 5.30260 * y**6
            - 2.09002 * y**7
        )

    # Ultraviolet: 3.3 <= x < 8.0
    m_uv = (x >= 3.3) & (x < 8.0)
    if np.any(m_uv):
        xu = x[m_uv]
        fa = np.zeros_like(xu)
        fb = np.zeros_like(xu)
        m_hi = xu >= 5.9
        if np.any(m_hi):
            d = xu[m_hi] - 5.9
            fa[m_hi] = -0.04473 * d**2 - 0.009779 * d**3
            fb[m_hi] = 0.2130 * d**2 + 0.1207 * d**3
        denom = (xu - 4.67) ** 2 + 0.341
        denom_b = (xu - 4.62) ** 2 + 0.263
        a[m_uv] = 1.752 - 0.316 * xu - 0.104 / denom + fa
        b[m_uv] = -3.090 + 1.825 * xu + 1.206 / denom_b + fb

    # Far-UV: 8.0 <= x <= 10.0 (extrapolated smoothly to 1150 A, x = 8.696)
    m_fuv = x >= 8.0
    if np.any(m_fuv):
        xf = x[m_fuv] - 8.0
        a[m_fuv] = -1.073 - 0.628 * xf + 0.137 * xf**2 - 0.070 * xf**3
        b[m_fuv] = 13.670 + 4.257 * xf - 0.420 * xf**2 + 0.374 * xf**3

    return a + b / r_v


def load_throughput_txt(path: Path) -> tuple[np.ndarray, np.ndarray]:
    rows = []
    for ln in path.read_text().splitlines():
        s = ln.strip()
        if not s or s.startswith("#"):
            continue
        parts = s.split()
        if len(parts) >= 2:
            try:
                rows.append((float(parts[0]), float(parts[1])))
            except ValueError:
                continue
    arr = np.asarray(rows, dtype=float)
    order = np.argsort(arr[:, 0])
    return arr[order, 0], arr[order, 1]


def load_fits_xy(path: Path, xcol: str, ycols: list[str]) -> tuple[np.ndarray, np.ndarray]:
    with fits.open(path) as hdul:
        tab = hdul[1].data
        x = np.asarray(tab[xcol], dtype=float)
        ys = [np.asarray(tab[c], dtype=float) for c in ycols]
        y = np.mean(ys, axis=0)
    order = np.argsort(x)
    return x[order], y[order]


def photon_rate(wl_a: np.ndarray, flambda: np.ndarray, thru: np.ndarray) -> float:
    """Integrate A_HST * lambda * F_lambda * T_lambda / (h c) dlambda (e-/s)."""
    # lambda in cm = wl_a * 1e-8; F_lambda in erg s^-1 cm^-2 A^-1; dlambda in A
    integrand = (wl_a * 1.0e-8) * flambda * thru / (H_CGS * C_CGS) * A_HST_CM2
    return float(np.trapezoid(integrand, wl_a))


def main() -> None:
    ap = argparse.ArgumentParser(description="Verify HST/WFC3 UVIS1 F225W contrast & red leak for HIP 18880.")
    ap.add_argument("--fetch", action="store_true", help="Download missing STScI inputs into local cache.")
    args = ap.parse_args()

    provenance = ensure_inputs(fetch=args.fetch)

    wl = np.arange(WL_MIN_A, WL_MAX_A + 0.5 * WL_STEP_A, WL_STEP_A, dtype=float)
    m_red = wl > RED_LEAK_CUT_A

    # Load passbands & Vega
    f225_wl, f225_t = load_throughput_txt(CACHE_DIR / "wfc3_uvis1_f225w.txt")
    jv_wl, jv_t = load_fits_xy(CACHE_DIR / "johnson_v_004_syn.fits", "WAVELENGTH", ["THROUGHPUT"])
    vega_wl, vega_f = load_fits_xy(CACHE_DIR / "alpha_lyr_stis_011.fits", "WAVELENGTH", ["FLUX"])

    t_f225 = np.interp(wl, f225_wl, f225_t, left=0.0, right=0.0)
    t_v = np.interp(wl, jv_wl, jv_t, left=0.0, right=0.0)
    f_vega = np.interp(wl, vega_wl, vega_f, left=0.0, right=0.0)

    # F225W pivot wavelength: sqrt(int T lambda dlambda / int (T / lambda) dlambda)
    pos = t_f225 > 0.0
    pivot_a = float(np.sqrt(np.trapezoid(t_f225[pos] * wl[pos], wl[pos]) / np.trapezoid(t_f225[pos] / wl[pos], wl[pos])))

    # Reference Vega Johnson V photon integral (V = 0.03)
    vega_v_rate = photon_rate(wl, f_vega, t_v)
    total_v_rate = vega_v_rate * (10.0 ** (-0.4 * (COMBINED_V_MAG - VEGA_V_MAG)))

    # Load CK04 templates on unified 1 A grid
    ck_giants = {}
    for teff in (5000, 5250):
        x, y = load_fits_xy(CACHE_DIR / f"ckp00_{teff}.fits", "WAVELENGTH", ["g20"])
        ck_giants[teff] = np.interp(wl, x, y, left=0.0, right=0.0)

    ck_twins = {}
    for tw in TWINS:
        x, y = load_fits_xy(CACHE_DIR / tw["ck04_file"], "WAVELENGTH", ["g40", "g45"])
        ck_twins[tw["mass_msun"]] = np.interp(wl, x, y, left=0.0, right=0.0)

    # Evaluate the 5 (T_giant, A_V, R_V) cases
    case_results = []
    pref_brights = []
    pref_giant_rl = []
    pref_comp_rl = []
    hiav_brights = []
    hiav_giant_rl = []
    hiav_comp_rl = []
    max_composite_rate = 0.0

    for case in CASES:
        teff_g = case["giant_teff_K"]
        av = case["A_V"]
        rv = case["R_V"]
        att = 10.0 ** (-0.4 * av * ccm89_a_over_av(wl, rv))

        # Giant-only baseline (scaled to full V = 8.14 for pure-giant reference)
        fg_raw_red = ck_giants[teff_g] * att
        fg_unit_v = photon_rate(wl, fg_raw_red, t_v)
        fg_full = fg_raw_red * (total_v_rate / fg_unit_v)
        g_rate_full = photon_rate(wl, fg_full, t_f225)
        g_rate_red = photon_rate(wl[m_red], fg_full[m_red], t_f225[m_red])
        g_rl_frac = g_rate_red / g_rate_full

        twin_rows = []
        for tw in TWINS:
            m_tw = tw["mass_msun"]
            v0_single = tw["M_V"] + DM_HIP18880
            # Scale unreddened single twin to V0 = M_V + DM, then redden and double for twin pair
            ft_unred = ck_twins[m_tw]
            ft_unred_v = photon_rate(wl, ft_unred, t_v)
            single_target_v0 = vega_v_rate * (10.0 ** (-0.4 * (v0_single - VEGA_V_MAG)))
            ft_pair_obs = 2.0 * ft_unred * (single_target_v0 / ft_unred_v) * att

            # Subtract twin pair's observed Johnson V flux before normalizing residual giant
            pair_v_rate = photon_rate(wl, ft_pair_obs, t_v)
            resid_giant_v_rate = total_v_rate - pair_v_rate
            assert resid_giant_v_rate > 0.0, "Twins exceed total V flux"
            fg_resid = fg_raw_red * (resid_giant_v_rate / fg_unit_v)

            f_comp = fg_resid + ft_pair_obs
            comp_rate = photon_rate(wl, f_comp, t_f225)
            comp_rate_red = photon_rate(wl[m_red], f_comp[m_red], t_f225[m_red])
            comp_rl_frac = comp_rate_red / comp_rate
            bright_mag = 2.5 * np.log10(comp_rate / g_rate_full)

            max_composite_rate = max(max_composite_rate, comp_rate)
            twin_rows.append({
                "twin_mass_msun": m_tw,
                "twin_ck04_teff_K": tw["ck04_teff_K"],
                "twin_M_V": tw["M_V"],
                "pair_V_flux_fraction": round(pair_v_rate / total_v_rate, 6),
                "composite_e_per_s": round(comp_rate, 2),
                "composite_red_leak_gt400nm_pct": round(100.0 * comp_rl_frac, 2),
                "brightening_mag": round(bright_mag, 4),
            })
            if case["in_preferred_Av_range"]:
                pref_brights.append(bright_mag)
                pref_comp_rl.append(100.0 * comp_rl_frac)
            else:
                hiav_brights.append(bright_mag)
                hiav_comp_rl.append(100.0 * comp_rl_frac)

        if case["in_preferred_Av_range"]:
            pref_giant_rl.append(100.0 * g_rl_frac)
        else:
            hiav_giant_rl.append(100.0 * g_rl_frac)

        case_results.append({
            **case,
            "giant_only_e_per_s": round(g_rate_full, 2),
            "giant_only_red_leak_gt400nm_pct": round(100.0 * g_rl_frac, 2),
            "twins": twin_rows,
        })

    # Neighbor HIP 18871 (114" away, PA 321.7 deg, V = 7.55) whole-PSF count-rate check
    x14, y14 = load_fits_xy(CACHE_DIR / "ckp00_14000.fits", "WAVELENGTH", ["g40"])
    x15, y15 = load_fits_xy(CACHE_DIR / "ckp00_15000.fits", "WAVELENGTH", ["g40"])
    x19, y19 = load_fits_xy(CACHE_DIR / "ckp00_19000.fits", "WAVELENGTH", ["g40"])
    f_14500 = 0.5 * (np.interp(wl, x14, y14, left=0.0, right=0.0) + np.interp(wl, x15, y15, left=0.0, right=0.0))
    f_19000 = np.interp(wl, x19, y19, left=0.0, right=0.0)
    v_18871_rate = vega_v_rate * (10.0 ** (-0.4 * (7.55 - VEGA_V_MAG)))
    neighbor_checks = []
    for name, spec, ebv in [
        ("14500K_EBV0p224", f_14500, 0.224),
        ("19000K_EBV0p224", f_19000, 0.224),
        ("19000K_EBV0p050", f_19000, 0.050),
    ]:
        att_n = 10.0 ** (-0.4 * (3.1 * ebv) * ccm89_a_over_av(wl, 3.1))
        fn_red = spec * att_n
        fn_obs = fn_red * (v_18871_rate / photon_rate(wl, fn_red, t_v))
        rate_n = photon_rate(wl, fn_obs, t_f225)
        e_0p5s = 0.5 * rate_n
        peak_thresh_pct = 100.0 * WFC3_SAT_PLANNING_E / e_0p5s
        neighbor_checks.append({
            "case": name,
            "V_mag": 7.55,
            "E_BV": ebv,
            "whole_psf_e_per_s": round(rate_n, 1),
            "electrons_in_0p5s": round(e_0p5s, 1),
            "peak_pixel_frac_exceeding_56700e_pct": round(peak_thresh_pct, 2),
        })

    summary = {
        "target": "HIP 18880 (HD 25140; Gaia DR4 470429112263179520)",
        "filter": "HST/WFC3 UVIS1 F225W",
        "pivot_wavelength_nm": round(pivot_a / 10.0, 2),
        "grid": {
            "wl_min_A": WL_MIN_A,
            "wl_max_A": WL_MAX_A,
            "wl_step_A": WL_STEP_A,
            "red_leak_cutoff_nm": RED_LEAK_CUT_A / 10.0,
            "collecting_area_cm2": A_HST_CM2,
            "combined_V_mag": COMBINED_V_MAG,
            "DM_mag": DM_HIP18880,
            "vega_V_mag": VEGA_V_MAG,
        },
        "headline_ranges": {
            "preferred_Av_1p23_to_1p61_Rv3p1": {
                "brightening_mag_range": [round(min(pref_brights), 3), round(max(pref_brights), 3)],
                "giant_only_red_leak_gt400nm_pct_range": [round(min(pref_giant_rl), 2), round(max(pref_giant_rl), 2)],
                "composite_red_leak_gt400nm_pct_range": [round(min(pref_comp_rl), 2), round(max(pref_comp_rl), 2)],
            },
            "high_extinction_Av1p85_Rv2p8": {
                "brightening_mag_range": [round(min(hiav_brights), 3), round(max(hiav_brights), 3)],
                "giant_only_red_leak_gt400nm_pct": round(hiav_giant_rl[0], 2),
                "composite_red_leak_gt400nm_pct_range": [round(min(hiav_comp_rl), 2), round(max(hiav_comp_rl), 2)],
            },
            "max_target_composite_e_per_s": round(max_composite_rate, 1),
            "max_target_electrons_in_0p5s": round(0.5 * max_composite_rate, 1),
        },
        "cases": case_results,
        "neighbor_hip18871_114arcsec": neighbor_checks,
        "input_provenance": provenance,
    }

    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(summary, indent=2) + "\n")
    print(f"Wrote {OUT_JSON} (pivot = {summary['pivot_wavelength_nm']} nm)")
    print(json.dumps(summary["headline_ranges"], indent=2))
    for c in case_results:
        bs = " / ".join(f"{t['brightening_mag']:.2f}" for t in c["twins"])
        rls = " / ".join(f"{t['composite_red_leak_gt400nm_pct']:.1f}%" for t in c["twins"])
        print(
            f"  {c['label']:20s}: giant={c['giant_only_e_per_s']:7.1f} e-/s "
            f"(giant>400nm={c['giant_only_red_leak_gt400nm_pct']:5.1f}%) | "
            f"bright={bs} mag | comp>400nm={rls}"
        )
    for n in neighbor_checks:
        print(
            f"  HIP 18871 {n['case']:16s}: {n['whole_psf_e_per_s']/1e6:.2f}M e-/s "
            f"(>56.7k e- in 0.5s if peak > {n['peak_pixel_frac_exceeding_56700e_pct']:.1f}%)"
        )


if __name__ == "__main__":
    main()
