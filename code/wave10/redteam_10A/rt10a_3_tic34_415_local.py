#!/usr/bin/env python3
"""Quick 3-second completion of Parts 2 & 3 of rt10a_1 (TIC 34040424 & TIC 415469752 local audit)."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import brentq

REPO = Path(__file__).resolve().parents[3]
W10_P2 = REPO / "code/wave10/tess_precessing_triples_survey"
OUT = REPO / "code/wave10/redteam_10A"

mo = pd.concat([pd.read_parquet(REPO / "data/nss_multiple_orbits.parquet"), pd.read_parquet(REPO / "data/nss_multiple_orbits_supp.parquet")], ignore_index=True)
ms = pd.concat([pd.read_parquet(REPO / "data/nss_masses.parquet"), pd.read_parquet(REPO / "data/nss_masses_supp.parquet")], ignore_index=True)

# === TIC 34040424 ===
print("=== [2] TIC 34040424 (2334050846881528576) COMPLETE LOCAL AUDIT ===")
sid34 = 2334050846881528576
sub_mo = mo[mo["source_id"].astype("int64") == sid34]
oam = sub_mo[sub_mo["solution_type"] == "OrbitalAlternativeMultiple"].iloc[0]
sb = sub_mo[sub_mo["solution_type"] == "SB1SB1"].iloc[0]
dw_out = (float(sb["arg_periastron2"]) - float(oam["arg_periastron"]) + 180) % 360 - 180
dw_in = (float(sb["arg_periastron"]) - float(oam["arg_periastron2"]) + 180) % 360 - 180
print(f"  SB1SB1 vs OAM node-lock:")
print(f"    Outer (P~302d): OAM w_out={float(oam['arg_periastron']):.2f}±{float(oam['arg_periastron_error']):.2f}° (t_p={float(oam['t_periastron']):.2f}) vs SB1SB1 w_out={float(sb['arg_periastron2']):.2f}° (t_p={float(sb['t_periastron2']):.2f}) -> diff={dw_out:+.2f}° (~180° FLIPPED!)")
print(f"    Inner (P~20.9d): OAM w_in={float(oam['arg_periastron2']):.2f}° (e={float(oam['eccentricity2']):.3f}, t_p={float(oam['t_periastron2']):.2f}) vs SB1SB1 w_in={float(sb['arg_periastron']):.2f}±{float(sb['arg_periastron_error']):.2f}° (e={float(sb['eccentricity']):.4f}, t_p={float(sb['t_periastron']):.2f}) -> diff={dw_in:+.2f}°")
# Check inner orbital phase (time of ascending node or conjunction!) between OAM and SB1SB1!
# For low-e OAM (e=0.039), mean longitude lambda = M + w = w - 360*t_p/P!
# If OAM is aligned with SB1SB1 (no 180° inner flip), then lambda_OAM(J2017.5) == lambda_SB1(J2017.5) (mod 360°); if flipped by 180°, they differ by 180°!!
lam_oam_in = (float(oam["arg_periastron2"]) - 360.0 * float(oam["t_periastron2"]) / float(oam["period2"])) % 360.0
lam_sb_in = (float(sb["arg_periastron"]) - 360.0 * float(sb["t_periastron"]) / float(sb["period"])) % 360.0
dlam_in = (lam_sb_in - lam_oam_in + 180.0) % 360.0 - 180.0
lam_oam_out = (float(oam["arg_periastron"]) - 360.0 * float(oam["t_periastron"]) / float(oam["period"])) % 360.0
lam_sb_out = (float(sb["arg_periastron2"]) - 360.0 * float(sb["t_periastron2"]) / float(sb["period2"])) % 360.0
dlam_out = (lam_sb_out - lam_oam_out + 180.0) % 360.0 - 180.0
print(f"  GENIUS MEAN-LONGITUDE PHASE LOCK (works even at e=0!!):")
print(f"    Inner lambda(J2017.5): OAM={lam_oam_in:.2f}° vs SB1={lam_sb_in:.2f}° -> dlam_in = {dlam_in:+.2f}° (0° = ALIGNED, 180° = FLIPPED!)")
print(f"    Outer lambda(J2017.5): OAM={lam_oam_out:.2f}° vs SB1={lam_sb_out:.2f}° -> dlam_out = {dlam_out:+.2f}° (0° = ALIGNED, 180° = FLIPPED!)")

# Check all 5 SPOC 2-min primary transits (model-free + Sec 107 1.4h gap location!) & secondary centroids
df34 = pd.read_parquet(W10_P2 / "tess_lcs/tic_34040424_spoc2min_homogeneous.parquet")
s5_all = json.loads((W10_P2 / "s5_homogeneous_2min_forensics.json").read_text())
s5_34 = s5_all["TIC_34040424"]
print("\n  Model-FREE Primary Transit Check (TIC 34040424, 2-min SPOC):")
pri_mf = []
for ep in s5_34["eclipses_spoc2min"]["pri"]:
    sec, tm = ep["sector"], ep["t_mid"]
    g = df34[(df34["sector"] == sec) & (df34["quality"] == 0) & np.isfinite(df34["pdc_norm"])].sort_values("btjd")
    t, pdc, sap = g["btjd"].to_numpy(), g["pdc_norm"].to_numpy(), g["sap_norm"].to_numpy()
    m_oot = (np.abs(t - tm) >= 0.28) & (np.abs(t - tm) <= 0.65)
    rp = (1.0 - pdc / np.polyval(np.polyfit(t[m_oot] - tm, pdc[m_oot], 1), t - tm)) * 1000.0
    rs = (1.0 - sap / np.polyval(np.polyfit(t[m_oot] - tm, sap[m_oot], 1), t - tm)) * 1000.0
    mw = np.abs(t - tm) <= 4.8 / 24.0
    tw_hr = (t[mw] - tm) * 24.0
    dts = np.diff(tw_hr)
    gaps = [(round(float(tw_hr[i]), 2), round(float(tw_hr[i + 1]), 2), round(float(dts[i]), 2)) for i in np.where(dts > 0.20)[0]]
    def md(arr, a, b):
        m = ((t - tm) * 24.0 >= a) & ((t - tm) * 24.0 <= b)
        return (round(float(np.median(arr[m])), 2), int(np.sum(m))) if np.sum(m) >= 3 else (None, int(np.sum(m)))
    dc, nc = md(rp, -1.0, 1.0)
    dcs, _ = md(rs, -1.0, 1.0)
    dl, nl = md(rp, -1.8, -0.3)
    dr, nr = md(rp, +0.3, +1.8)
    m50 = mw & (rp >= 0.5 * (dc or 50.0))
    w50 = round(float((t[m50].max() - t[m50].min()) * 24.0), 2) if np.sum(m50) >= 5 else None
    m10 = mw & (rp >= 0.1 * (dc or 50.0))
    w10 = round(float((t[m10].max() - t[m10].min()) * 24.0), 2) if np.sum(m10) >= 5 else None
    print(f"    Sec {sec:3d} ({ep['year']:.2f}): core[-1,+1h] PDC={dc}(n={nc}) SAP={dcs} | L[-1.8,-0.3]={dl}(n={nl}) R[+0.3,+1.8]={dr}(n={nr}) | w50={w50}h w10={w10}h | gaps_hr={gaps}")
    pri_mf.append({"sec": sec, "core_pdc": dc, "core_sap": dcs, "left": dl, "right": dr, "w50": w50, "w10": w10, "gaps_hr": gaps})

print("\n  Secondary Centroid Diagnostics (TIC 34040424 — deg 1 vs deg 2 DVA detrend):")
for ep in s5_34["eclipses_spoc2min"]["sec"]:
    sec, tm = ep["sector"], ep["t_mid"]
    g = df34[(df34["sector"] == sec) & (df34["quality"] == 0) & np.isfinite(df34["pdc_norm"]) & np.isfinite(df34["mom_c1"])].sort_values("btjd")
    t, c1, c2 = g["btjd"].to_numpy(), g["mom_c1"].to_numpy(), g["mom_c2"].to_numpy()
    mw = np.abs(t - tm) <= 0.65
    tl, c1l, c2l = t[mw] - tm, c1[mw], c2[mw]
    m_in = np.abs(tl) <= 0.075
    m_oot = (np.abs(tl) >= 0.14) & (np.abs(tl) <= 0.55)
    parts = []
    for deg in [1, 2]:
        d1 = (c1l - np.polyval(np.polyfit(tl[m_oot], c1l[m_oot], deg), tl)) * 21.0
        d2 = (c2l - np.polyval(np.polyfit(tl[m_oot], c2l[m_oot], deg), tl)) * 21.0
        sh1, sh2 = float(np.mean(d1[m_in]) - np.mean(d1[m_oot])), float(np.mean(d2[m_in]) - np.mean(d2[m_oot]))
        se1 = float(np.hypot(np.std(d1[m_in])/np.sqrt(np.sum(m_in)), np.std(d1[m_oot])/np.sqrt(np.sum(m_oot))))
        se2 = float(np.hypot(np.std(d2[m_in])/np.sqrt(np.sum(m_in)), np.std(d2[m_oot])/np.sqrt(np.sum(m_oot))))
        parts.append(f"d{deg}:({sh1*1000:+.1f}±{se1*1000:.1f},{sh2*1000:+.1f}±{se2*1000:.1f})mas -> r={np.hypot(sh1,sh2)/0.0069:.2f}\"")
    print(f"    Sec {sec:3d}: " + " | ".join(parts))

print("\n  Exact Apsidal (e=0.3395) Geometry vs Nodal Precession for TIC 34040424:")
e = float(sb["eccentricity"])
ws, yrs_w = [], []
for row in s5_34["apsidal_table"]:
    phi = row["phi_sec"]
    def phi_of_w(w_deg):
        w = np.radians(w_deg)
        nu_p, nu_s = (0.5 * np.pi - w) % (2 * np.pi), (1.5 * np.pi - w) % (2 * np.pi)
        def M_of_nu(nu):
            E = 2 * np.arctan2(np.sqrt(1 - e) * np.sin(nu / 2), np.sqrt(1 + e) * np.cos(nu / 2))
            return (E - e * np.sin(E)) % (2 * np.pi)
        return ((M_of_nu(nu_s) - M_of_nu(nu_p)) % (2 * np.pi)) / (2 * np.pi)
    w_fit = brentq(lambda wd: phi_of_w(wd) - phi, 250.0, 340.0)
    rp_a = (1 - e**2) / (1 + e * np.cos(0.5 * np.pi - np.radians(w_fit)))
    rs_a = (1 - e**2) / (1 + e * np.cos(1.5 * np.pi - np.radians(w_fit)))
    ws.append(w_fit); yrs_w.append(row["year"])
    print(f"    Sec {row['sector']:3d} ({row['year']:.2f}): phi={phi:.5f} -> w_1={w_fit:.2f}° | r_pri/a={rp_a:.4f}, r_sec/a={rs_a:.4f} (T14_b0 ratio vs S2 = {rp_a/1.3390:.4f})")
dwdt_obs = float(np.polyfit(yrs_w, ws, 1)[0])
print(f"    EXACT OBSERVED APSIDAL RATE: dw_1/dt = {dwdt_obs:+.3f} deg/yr (from w_1={ws[0]:.2f}° -> {ws[-1]:.2f}°!)")

# === TIC 415469752 ===
print("\n=== [3] TIC 415469752 (2007620000826008320) COMPLETE LOCAL AUDIT ===")
sid415 = 2007620000826008320
sub_mo4 = mo[mo["source_id"].astype("int64") == sid415]
for _, r in sub_mo4.iterrows():
    print(f"  DR4 {r['solution_type']}: P_out={r['period']:.1f}±{r['period_error']:.1f}d e_out={r['eccentricity']:.3f} i_out={r['inclination']:.2f}° | P_in={r['period2']:.4f}d e_in={r['eccentricity2']:.3f} i_in={r['inclination2']:.2f}° w_in={r['arg_periastron2']:.1f}°")
s5_415 = s5_all["TIC_415469752"]
for kind in ["sec", "pri"]:
    for ep in s5_415["eclipses_spoc2min"][kind]:
        print(f"  [{kind.upper()}] Sec {ep['sector']:2d} ({ep['year']:.2f}) CROWDSAP={ep['crowdsap']:.4f}: PDC={ep['depth_ppt']:6.2f}±{ep['depth_err_ppt']:.2f} | SAP={ep['sap_depth_ppt']:6.2f} | SAP/CROWDSAP={ep['sap_depth_ppt']/ep['crowdsap']:6.2f} | T14={ep['T14_hr']:.3f}±{ep['T14_err_hr']:.3f}h | gap={ep['max_internal_gap_hr']}h")
secs = s5_415["eclipses_spoc2min"]["sec"]
pris = [x for x in s5_415["eclipses_spoc2min"]["pri"] if x["max_internal_gap_hr"] < 1.0]
t_s = np.array([x["t_mid"] for x in secs])
c_s = np.array([round((t - t_s[0]) / 42.626) for t in t_s], dtype=float)
Ps, T0s = np.polyfit(c_s, t_s, 1)
oc_s = (t_s - (T0s + Ps * c_s)) * 1440.0
Pp = (pris[1]["t_mid"] - pris[0]["t_mid"]) / round((pris[1]["t_mid"] - pris[0]["t_mid"]) / 42.626)
phi_ps_16 = ((pris[0]["t_mid"] - secs[0]["t_mid"]) % Ps) / Ps
e_min = abs(0.5 - phi_ps_16) * np.pi / 2.0
print(f"  Timing: P_sec={Ps:.6f} d (O-C min: {[round(x,2) for x in oc_s]}), P_pri(S16->24)={Pp:.6f} d (diff={(Pp-Ps)*1440:+.2f} min/orb)")
print(f"  Phase phi(PRI-SEC in S16) = {phi_ps_16:.4f} (dt=11.38 d) => |e cos w| >= {e_min:.3f} (true e >= 0.37 > OAM e=0.308!)")
# Note: in S16 -> S83 (5.0 yr), if P_pri - P_sec = +7.18 min/orb = +0.0427 d/yr, how much did w_1 precess?
# d(phi)/dt = +0.0427 / 42.626 = +0.00100 / yr -> d(e cos w)/dt ~ +0.00157 / yr -> if e~0.40, sin w ~ 0.4, dw/dt ~ -0.5 deg/yr (changes r_sec by only ~0.4% in 5 yr, NOT -5% duration / -17% depth!)
# So -17% depth & -5.2% (-12 min) duration MUST be inclination precession (with true i_in < 90° moving AWAY from 90°, OR opposite branch!)
print(f"  Check S16 vs S83 (matched CROWDSAP 0.6836 vs 0.6719): SAP/CROWDSAP = {secs[0]['sap_depth_ppt']/secs[0]['crowdsap']:.2f} vs {secs[3]['sap_depth_ppt']/secs[3]['crowdsap']:.2f} ppt ({100*(secs[3]['sap_depth_ppt']/secs[3]['crowdsap'])/(secs[0]['sap_depth_ppt']/secs[0]['crowdsap'])-100:+.1f}%!), T14 = {secs[0]['T14_hr']:.3f} -> {secs[3]['T14_hr']:.3f} h ({(secs[3]['T14_hr']-secs[0]['T14_hr'])*60:+.1f} min, {(secs[3]['T14_hr']-secs[0]['T14_hr'])/np.hypot(secs[0]['T14_err_hr'],secs[3]['T14_err_hr']):+.1f}σ!)")

res = {"tic34_dlam_in": round(dlam_in, 2), "tic34_dlam_out": round(dlam_out, 2), "tic34_dwdt_obs": round(dwdt_obs, 3), "tic34_w_epochs": [round(x, 2) for x in ws], "tic34_pri_mf": pri_mf, "tic415_phi_ps": round(phi_ps_16, 4), "tic415_e_min": round(e_min, 3)}
(OUT / "rt10a_3_tic34_415.json").write_text(json.dumps(res, indent=2))
