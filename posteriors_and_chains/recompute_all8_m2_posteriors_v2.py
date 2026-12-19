"""Wave 4 Bug-Fix Script #1: Patched All-8 M1-M2 Sensitivity & Extinction/ZP-Corrected Flux-Ratio Matrix.

Fixes two bugs caught by Wave 3 Blind Referees #1 & #2 in Wave 2 recompute_all8_m2_posteriors.py:
  BUG #1 FIX: Applies exact Gaia DR4 tentative_parallax_bias (Lindegren+21 ZP) to parallax & distance modulus.
  BUG #2 FIX: Subtracts Gaia DR4 A_G extinction when computing M_{G,0} = G - DM_ZP - max(0, A_G),
              AND fixes Pecaut & Mamajek (2013/2022) M_G(M) knots (e.g., M_G(0.60 Msun) = 8.03 instead of 6.80).
Also adopts Referee #2's revised primary-mass consensus (472003196296355712: M1=1.50±0.25 Msun excluding
VMICRO_WARN ASPCAP logg; 1398283438516900096: M1=0.97±0.06 Msun across 4 agreeing clocks).
"""
import argparse, json, math, os
from pathlib import Path
import numpy as np
import pandas as pd

BASE = Path(__file__).resolve().parents[1]
RAW_DIR = BASE / "raw_finalists"
POST_DIR = BASE / "posteriors_and_chains"

parser = argparse.ArgumentParser(description="Recompute ZP+A_G corrected M2 sensitivity matrix across all 8 finalists.")
parser.add_argument("--out-dir", type=Path, default=Path.cwd() / "repro_m2_output",
                    help="Output directory (defaults to ./repro_m2_output to preserve frozen release checksums).")
args = parser.parse_args()
OUT = args.out_dir.resolve()
OUT.mkdir(parents=True, exist_ok=True)

def solve_m2_vec(C_arr, m1_arr):
    m2 = np.maximum(C_arr, (C_arr * m1_arr**2)**(1.0/3.0)) + 0.5 * C_arr
    for _ in range(12):
        f = m2**3 - C_arr * (m1_arr + m2)**2
        fp = 3.0 * m2**2 - 2.0 * C_arr * (m1_arr + m2)
        m2 = np.maximum(1e-4, m2 - f / np.maximum(fp, 1e-12))
    return m2

def ms_MG_pecaut_mamajek(m):
    """Accurate Pecaut & Mamajek (2013/2022) M_G vs stellar mass (0.35-5.0 Msun)."""
    m = np.asarray(m, dtype=float)
    knots_m  = np.array([0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70, 0.75, 0.80,
                         0.85, 0.90, 0.95, 1.00, 1.08, 1.15, 1.20, 1.30, 1.40, 1.50,
                         1.65, 1.80, 2.00, 2.20, 2.50, 3.00, 4.00, 5.00])
    knots_MG = np.array([10.95, 10.35, 9.75, 9.15, 8.58, 8.03, 7.52, 7.05, 6.59, 6.15,
                         5.74, 5.36, 5.00, 4.65, 4.18, 3.78, 3.50, 3.05, 2.70, 2.40,
                         2.00, 1.65, 1.20, 0.82, 0.40, -0.25, -1.20, -1.90])
    return np.interp(m, knots_m, knots_MG)

def q50(x):
    a, b, c = np.percentile(x, [16, 50, 84])
    return round(float(b), 3), round(float(b - a), 3), round(float(c - b), 3)

with open(POST_DIR / "final8_mcmc_posteriors.json") as f:
    r1_list = {r["source_id"]: r for r in json.load(f)}
gs8 = pd.read_parquet(RAW_DIR / "final8_gaia_source_dr4.parquet").set_index("source_id")
gam_npz = np.load(POST_DIR / "5788346533133183744_mcmc_chains.npz")

rng = np.random.default_rng(20261219)
N = 40000

M1_GRID = {
    472003196296355712: [
        ("W4_Consensus_NonASPCAP", 1.50, 0.25),
        ("GSP_Spec_FLAME_SPEC",    1.48, 0.18),
        ("ZGR_XP_FLAME_XP",        1.66, 0.20),
        ("StarHorse_EDR3",         1.24, 0.18),
        ("Upper_if_logg_ge_2p75",  2.44, 0.20),
    ],
    518251644656349056: [
        ("StarHorse_Adopted",      1.17, 0.20),
        ("DR4_nss_masses_inflated",2.48, 0.25),
    ],
    671852560064157440: [
        ("Adopted_LowFeH_Giant",   1.25, 0.22),
        ("StarHorse_EDR3",         1.07, 0.18),
        ("DR4_nss_masses",         1.66, 0.20),
    ],
    2077614911039516928: [
        ("Combined_APOGEE_RC",     1.69, 0.24),
        ("StarHorse_EDR3",         1.39, 0.20),
    ],
    453848476917961344: [
        ("Adopted_RGB",            1.35, 0.25),
        ("DR4_nss_masses",         2.44, 0.25),
    ],
    1398283438516900096: [
        ("W4_4Clock_Consensus",    0.97, 0.06),
        ("FLAME_SPEC",             1.03, 0.06),
    ],
    4059904358752983296: [
        ("Stripped_Algol_Donor",   0.75, 0.15),
        ("Adopted_Ell_Giant",      1.15, 0.25),
    ],
    5788346533133183744: [
        ("DR4_masses_supp",        0.98, 0.06),
        ("ZAMS_SolarTwin",         1.05, 0.05),
        ("StarHorse_EDR3",         0.91, 0.06),
    ],
}

results = []
print(f"{'Source ID':20s} {'Prior':24s} {'M_G0(ZP)':8s} {'M1':10s} {'M2 (med -/+ )':18s} {'P>1.38':6s} {'P>2.0':6s} {'P>2.2':6s} {'l_MS':6s} {'l_trp':6s}")
print("-" * 124)

for sid, priors in M1_GRID.items():
    gs = gs8.loc[sid]
    G_mag = float(gs["phot_g_mean_mag"])
    ag_val = max(0.0, float(gs["ag"])) if pd.notna(gs["ag"]) else 0.0
    plx_bias = float(gs["tentative_parallax_bias"]) if pd.notna(gs["tentative_parallax_bias"]) else 0.0

    if sid == 5788346533133183744:
        plx_raw = 7.183
        plx_zp = plx_raw - plx_bias  # 7.241 mas
        DM_zp = 5.0 * math.log10(1000.0 / plx_zp) - 5.0
        MG0 = G_mag - DM_zp - ag_val
        ch = gam_npz["ch_jd"]
        P_s = np.exp(ch[:, 0])
        a0_s = np.exp(ch[:, 6])
        plx_s = rng.normal(plx_zp, 0.030, len(P_s))
        C_s = ((a0_s / plx_s)**3) / ((P_s / 365.25)**2)
        mode_name = "joint_dark_zp"
    else:
        r1 = r1_list[sid]
        plx_raw = float(r1["plx_dr4_mas"])
        plx_zp = plx_raw - plx_bias
        DM_zp = 5.0 * math.log10(1000.0 / plx_zp) - 5.0
        MG0 = G_mag - DM_zp - ag_val
        P_s = np.clip(rng.normal(r1["P_mcmc_d"], max(r1["P_err"], 1e-4), N), 1.0, 20000.0)
        K1_s = np.clip(rng.normal(r1["K1_kms"], max(r1["K1_err"], 0.05), N), 0.1, 300.0)
        e_s = np.clip(rng.normal(r1["e_mcmc"], max(r1["e_err"], 1e-4), N), 0.0, 0.95)
        fm_s = 1.0361e-7 * P_s * (K1_s**3) * ((1.0 - e_s**2)**1.5)
        if np.isfinite(r1["inc_deg"]):
            inc_s = np.clip(rng.normal(r1["inc_deg"], max(r1["inc_err"], 0.2), N), 5.0, 175.0)
            sin_i_s = np.sin(np.radians(inc_s))
            mode_name = "joint_astro_rv_zp"
        else:
            cosi_s = rng.uniform(0.0, math.cos(math.radians(45.0)), N)
            sin_i_s = np.sqrt(1.0 - cosi_s**2)
            mode_name = "vcc_ell_rv_zp"
        C_s = fm_s / np.maximum(sin_i_s**3, 1e-5)

    for pname, m1_mu, m1_sd in priors:
        m1_s = np.clip(rng.normal(m1_mu, m1_sd, len(C_s)), 0.45, 5.00)
        m2_s = solve_m2_vec(C_s, m1_s)
        med, lo, hi = q50(m2_s)
        p138 = float(np.mean(m2_s > 1.38))
        p20 = float(np.mean(m2_s > 2.0))
        p22 = float(np.mean(m2_s > 2.2))
        l_ms = float(10**(-0.4 * (ms_MG_pecaut_mamajek(med) - MG0)))
        l_trp = float(2.0 * 10**(-0.4 * (ms_MG_pecaut_mamajek(med/2.0) - MG0)))
        print(f"{sid:<20d} {pname:24s} {MG0:+7.3f}  {m1_mu:4.2f}±{m1_sd:4.2f}  {med:5.3f} (-{lo:.3f}/+{hi:.3f})  {p138:5.3f}  {p20:5.3f}  {p22:5.3f}  {l_ms:5.3f}  {l_trp:5.4f}")
        results.append({
            "source_id": sid, "mode": mode_name, "prior": pname,
            "G_mag": round(G_mag, 3), "A_G": round(ag_val, 4),
            "plx_raw_mas": round(plx_raw, 4), "plx_bias_mas": round(plx_bias, 5), "plx_zp_mas": round(plx_zp, 4),
            "M_G0_zp": round(MG0, 3),
            "M1_mu": m1_mu, "M1_sd": m1_sd,
            "M2_med": med, "M2_lo": lo, "M2_hi": hi,
            "P_gt_1p38": round(p138, 4), "P_gt_2p0": round(p20, 4), "P_gt_2p2": round(p22, 4),
            "l_MS_zp_ag": round(l_ms, 4), "l_trip_zp_ag": round(l_trp, 5),
        })

with open(OUT / "all8_m2_sensitivity_matrix_v2.json", "w") as f:
    json.dump(results, f, indent=2)
pd.DataFrame(results).to_parquet(OUT / "all8_m2_sensitivity_matrix_v2.parquet", index=False)
print(f"\nSaved {len(results)} corrected rows to {OUT}/all8_m2_sensitivity_matrix_v2.{{json,parquet}}")
