#!/usr/bin/env python3
"""
Quick 3-second forensic check:
1. PROVE why p3b got chi2=302.24 (t_ecl=35.39) while MCMC chain had min chi2=269.34: test rtol=1e-8 vs 1e-10 vs 1e-12!
2. Run exact DOP853 N-body on TIC 34040424's TRUE SB1SB1-locked M3 prograde branch (i_mut=14.6°, e_out=0.1095, w_out=293.1°)!
"""
import json, sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp

REPO = Path(__file__).resolve().parents[3]
W10_P1 = REPO / "code/wave10/tic134100174_referee_prep"
OUT = REPO / "code/wave10/redteam_10A"
sys.path.insert(0, str(W10_P1))
import p3_joint_photodynamical_fit as p3

print("=== [1] rtol=1e-8 vs 1e-9 vs 1e-10 vs 1e-12 NUMERICAL DRIFT TEST ON p3 MCMC BEST DRAW ===")
data = p3.load_all_data()
mc = np.load(W10_P1 / "cache/photodyn_mcmc_M0_prograde.npz")
p_best = mc["chain"][int(np.argmax(mc["log_prob"]))]
lp_saved = float(np.max(mc["log_prob"]))
print(f"  Saved MCMC max log_prob = {lp_saved:.3f} (chi2 = {-2*lp_saved:.2f})")
rtol_res = {}
for rt in [1e-8, 1e-9, 1e-10, 1e-12]:
    _, d = p3.eval_residuals_and_detail(p_best, data, flip_in_deg=0.0, return_detail=True, rtol=rt)
    rtol_res[str(rt)] = {"chi2_tot": d["chi2_tot"], "chi2_t_ecl": d["chi2_t_ecl"], "sec63_dt_min": d["eclipses_fit"]["sec63_sec"]["dt_min"], "sec10_btjd": d["oos_sec10_sec"]["btjd"]}
    print(f"  rtol={rt:.0e}: chi2_tot={d['chi2_tot']:6.2f}, chi2_t_ecl={d['chi2_t_ecl']:5.2f}, dt_min(S9/S36/S63)=({d['eclipses_fit']['sec9_pri']['dt_min']:+.2f}, {d['eclipses_fit']['sec36_pri']['dt_min']:+.2f}, {d['eclipses_fit']['sec63_sec']['dt_min']:+.2f}) min | Sec10={d['oos_sec10_sec']['btjd']}")

print("\n=== [2] TIC 34040424 TRUE SB1SB1-LOCKED PROGRADE BRANCH (M3_flip_both, i_mut=14.6°) N-BODY CHECK ===")
G = 2.959122082855911e-4
m1, m2, m3 = 1.0342, 0.3427, 0.1673
m12, mtot = m1 + m2, m1 + m2 + m3
gm1, gm2, gm3 = G * m1, G * m2, G * m3
mu_in, mu_out = G * m12, G * mtot

mo = pd.concat([pd.read_parquet(REPO / "data/nss_multiple_orbits.parquet"), pd.read_parquet(REPO / "data/nss_multiple_orbits_supp.parquet")], ignore_index=True)
sub = mo[mo["source_id"].astype("int64") == 2334050846881528576]
oam = sub[sub["solution_type"] == "OrbitalAlternativeMultiple"].iloc[0]
sb = sub[sub["solution_type"] == "SB1SB1"].iloc[0]

def rhs(t, y):
    x1, x2, x3 = y[0:3], y[3:6], y[6:9]
    u1, u2, u3 = y[9:12], y[12:15], y[15:18]
    d12, d13, d23 = x2 - x1, x3 - x1, x3 - x2
    r12_3 = (d12[0]**2 + d12[1]**2 + d12[2]**2) ** 1.5
    r13_3 = (d13[0]**2 + d13[1]**2 + d13[2]**2) ** 1.5
    r23_3 = (d23[0]**2 + d23[1]**2 + d23[2]**2) ** 1.5
    return np.concatenate([u1, u2, u3, gm2*d12/r12_3 + gm3*d13/r13_3, -gm1*d12/r12_3 + gm3*d23/r23_3, -gm1*d13/r13_3 - gm2*d23/r23_3])

P_in, e_in, w_in, tp_in = float(sb["period"]), float(sb["eccentricity"]), float(sb["arg_periastron"]), float(sb["t_periastron"])
P_out, e_out_sb, w_out_sb, tp_out_sb = float(sb["period2"]), float(sb["eccentricity2"]), float(sb["arg_periastron2"]), float(sb["t_periastron2"])
i_out, Om_out_oam, Om_in_oam = float(oam["inclination"]), float(oam["pos_ascending_node"]), float(oam["pos_ascending_node2"])
a_in = (mu_in * (P_in / (2 * np.pi)) ** 2) ** (1.0 / 3.0)
a_out = (mu_out * (P_out / (2 * np.pi)) ** 2) ** (1.0 / 3.0)
t_eval = np.linspace(0.0, 10.0 * 365.25, 201)
yrs = 2017.5 + t_eval / 365.25
mt = (yrs >= 2018.5) & (yrs <= 2026.8)

nb_out = {}
# Test M3_prograde (Om_in+180, Om_out+180, SB1 e_out=0.1095 & w_out=293.1!) with i_in=90.67 AND i_in=89.0 (within 0.7sig of 90.67±2.43!)
# Also test M2_retrograde (Om_in unflipped, Om_out+180) for comparison!
for tag, Om_i, Om_o, i_i, e_o, w_o, tp_o in [
    ("M3_PROGRADE_SB1_i90p67", (Om_in_oam + 180) % 360, (Om_out_oam + 180) % 360, 90.673, e_out_sb, w_out_sb, tp_out_sb),
    ("M3_PROGRADE_SB1_i89p0",  (Om_in_oam + 180) % 360, (Om_out_oam + 180) % 360, 89.000, e_out_sb, w_out_sb, tp_out_sb),
    ("M3_PROGRADE_OAMe_i89p0", (Om_in_oam + 180) % 360, (Om_out_oam + 180) % 360, 89.000, float(oam["eccentricity"]), (float(oam["arg_periastron"]) + 180) % 360, float(oam["t_periastron"])),
    ("M2_RETRO_SB1_i90p67",    Om_in_oam,               (Om_out_oam + 180) % 360, 90.673, e_out_sb, w_out_sb, tp_out_sb),
]:
    ri0, vi0 = p3.elements_to_cartesian(a_in, e_in, np.radians(i_i), np.radians(Om_i), np.radians(w_in + 180), -2*np.pi*tp_in/P_in, mu_in)
    ro0, vo0 = p3.elements_to_cartesian(a_out, e_o, np.radians(i_out), np.radians(Om_o), np.radians(w_o + 180), -2*np.pi*tp_o/P_out, mu_out)
    r12, v12 = -(m3/mtot)*ro0, -(m3/mtot)*vo0
    r3, v3 = +(m12/mtot)*ro0, +(m12/mtot)*vo0
    y0 = np.concatenate([r12-(m2/m12)*ri0, r12+(m1/m12)*ri0, r3, v12-(m2/m12)*vi0, v12+(m1/m12)*vi0, v3])
    sol = solve_ivp(rhs, (0.0, float(t_eval[-1])), y0, method="DOP853", t_eval=t_eval, rtol=1e-11, atol=1e-13)
    ia, wa, imuta = [], [], []
    for k in range(len(yrs)):
        yk = sol.y[:, k]
        ri, vi = yk[3:6]-yk[0:3], yk[12:15]-yk[9:12]
        r12k = (m1*yk[0:3]+m2*yk[3:6])/m12; v12k = (m1*yk[9:12]+m2*yk[12:15])/m12
        ro, vo = yk[6:9]-r12k, yk[15:18]-v12k
        h = np.cross(ri, vi); hm = np.linalg.norm(h); ho = np.cross(ro, vo); ho /= np.linalg.norm(ho)
        ii = np.arccos(np.clip(h[2]/hm, -1, 1)); Omi = np.arctan2(h[0], -h[1]) % (2*np.pi)
        ev = np.cross(vi, h)/mu_in - ri/np.linalg.norm(ri); ei = np.linalg.norm(ev)
        nv = np.array([np.cos(Omi), np.sin(Omi), 0.0])
        wi = np.arctan2(np.dot(np.cross(h/hm, nv), ev)/ei, np.dot(nv, ev)/ei) % (2*np.pi)
        ia.append(np.degrees(ii)); wa.append(np.degrees((wi - np.pi) % (2*np.pi))); imuta.append(np.degrees(np.arccos(np.clip(np.dot(h/hm, ho), -1, 1))))
    ia, wa = np.array(ia), np.degrees(np.unwrap(np.radians(wa)))
    didt = float(np.polyfit(yrs[mt], ia[mt], 1)[0])
    dwdt = float(np.polyfit(yrs[mt], wa[mt], 1)[0])
    nb_out[tag] = {"i_mut": round(imuta[0], 2), "didt": round(didt, 4), "dwdt": round(dwdt, 3), "i_18p7": round(float(np.interp(2018.68, yrs, ia)), 3), "i_23p7": round(float(np.interp(2023.68, yrs, ia)), 3), "i_26p6": round(float(np.interp(2026.64, yrs, ia)), 3)}
    print(f"  [{tag:24s}] i_mut={imuta[0]:6.2f}° | di/dt={didt:+.4f}°/yr | dw/dt={dwdt:+.3f}°/yr (OBS=+1.854°/yr!) | i(18.7/23.7/26.6)=({nb_out[tag]['i_18p7']:.2f}, {nb_out[tag]['i_23p7']:.2f}, {nb_out[tag]['i_26p6']:.2f})°")

(OUT / "rt10a_4_rtol_and_tic34_nbody.json").write_text(json.dumps({"rtol_test": rtol_res, "tic34_nbody": nb_out}, indent=2))
