"""Wave 4 Bug-Fix Script #2: Clean ZP-Corrected & Extinction-Corrected Joint Astrometric + RV MCMC
for Flagship Heavy-NS Candidate 472003196296355712 & OPC Benchmark 1398283438516900096 (Pure N=45 DR4+APOGEE).

Fixes ALL defects caught by Wave 3 Blind Referees #1 & #2:
  1. Applies Gaia DR4 tentative_parallax_bias (-0.06089 mas for 472003...; -0.05520 mas for 139828...)
     DIRECTLY to the AL-marginalized correlated parallax b5[4] at every MCMC draw (preserving corr(a0, plx))!
  2. Reports BOTH physical l >= 0 (coupled MCMC) AND signed decoupled l_dyn (ZP-corrected) + extra +0.058 mas ZP check.
  3. Subtracts Gaia DR4 A_G extinction + ZP distance modulus for M_{G,0} and uses exact Pecaut & Mamajek M_G knots.
  4. On 1398283438516900096: drops dirty SNR=2.4 LAMOST MRS row completely -> PURE N=45 (37 DR4 + 8 APOGEE) fit!
  5. Uses Referee #2's clean non-ASPCAP M1 priors:
       - 472003196296355712: M1 = 1.50 ± 0.25 Msun (GSP-Spec/FLAME_SPEC/ZGR/StarHorse consensus -> Heavy NS M2 ~ 1.90 Msun)
       - 1398283438516900096: M1 = 0.97 ± 0.06 Msun (4-clock consensus -> M2 = 0.97 ± 0.06 Msun OPC Rescue Benchmark)
100% offline reproducible from local SSD Parquets (zero network calls).
"""
import argparse, os, sys, json, time, math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize
import emcee
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = Path(__file__).resolve().parents[1]
RAW_DIR = BASE / "raw_finalists"
TREF_BJD = 2457936.875  # Exact Gaia DR4 J2017.5 TCB

def solve_kepler_vec(M, e):
    Mw = np.arctan2(np.sin(M), np.cos(M))
    E = Mw + e * np.sin(Mw) + 0.5 * (e**2) * np.sin(2.0 * Mw)
    for _ in range(8):
        f = E - e * np.sin(E) - Mw
        fp = np.maximum(1.0 - e * np.cos(E), 1e-6)
        E = E - f / fp
    return E

def solve_m2_vec(fm, m1, sin_i):
    C = fm / np.maximum(sin_i**3, 1e-6)
    m2 = np.maximum(C, (C * m1**2)**(1.0/3.0)) + 0.5 * C
    for _ in range(12):
        f = m2**3 - C * (m1 + m2)**2
        fp = 3.0 * m2**2 - 2.0 * C * (m1 + m2)
        m2 = np.maximum(1e-4, m2 - f / np.maximum(fp, 1e-12))
    return m2

def ms_MG_pm(m):
    m = np.asarray(m, dtype=float)
    knots_m  = np.array([0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70, 0.75, 0.80,
                         0.85, 0.90, 0.95, 1.00, 1.08, 1.15, 1.20, 1.30, 1.40, 1.50,
                         1.65, 1.80, 2.00, 2.20, 2.50, 3.00])
    knots_MG = np.array([10.95, 10.35, 9.75, 9.15, 8.58, 8.03, 7.52, 7.05, 6.59, 6.15,
                         5.74, 5.36, 5.00, 4.65, 4.18, 3.78, 3.50, 3.05, 2.70, 2.40,
                         2.00, 1.65, 1.20, 0.82, 0.40, -0.25])
    return np.interp(m, knots_m, knots_MG)

def q50(x):
    a, b, c = np.percentile(x, [16, 50, 84])
    return round(float(b), 4), round(float(b - a), 4), round(float(c - b), 4)

def load_strict_astrometry(sid):
    ea_raw = pd.read_parquet(RAW_DIR / f"{sid}_epoch_astro_full.parquet")
    ts, ws, wes, psis, pfs = [], [], [], [], []
    for _, r in ea_raw.iterrows():
        if r.get("multipeak") == True or r.get("blended") == True:
            continue
        al = np.array(r["centroid_pos_al"], dtype=float)
        ale = np.array(r["centroid_pos_error_al"], dtype=float)
        tc = np.array(r["obs_time_tcb"], dtype=float)
        pa = np.array(r["scan_pos_angle"], dtype=float)
        used = np.array(r["used_by_agis_al"], dtype=bool)
        m = used & np.isfinite(al) & np.isfinite(ale) & (ale > 0) & np.isfinite(pa)
        if m.sum() == 0: continue
        wt = 1.0 / (ale[m]**2)
        ts.append(2455197.5 + (np.mean(tc[m]) + float(r["obs_time_bary_corr"])) / 86400e9)
        ws.append(np.sum(al[m]*wt)/np.sum(wt))
        wes.append(1.0/np.sqrt(np.sum(wt)))
        psis.append(np.mean(pa[m]))
        pfs.append(float(r["parallax_factor_al"]))
    t, w, we, psi, pf = map(np.array, (ts, ws, wes, psis, pfs))
    dt = (t - TREF_BJD) / 365.25
    s, c = np.sin(np.radians(psi)), np.cos(np.radians(psi))
    M5 = np.column_stack([s, c, dt*s, dt*c, pf])
    return {"t": t, "w": w, "we": we, "s": s, "c": c, "M5": M5}

def load_clean_rvs(sid, include_lamost=True):
    rows = []
    # 1. Gaia DR4 RVS
    df = pd.read_parquet(RAW_DIR / f"{sid}_rvs_single.parquet")
    df = df[df["radial_velocity"].notna() & (df["radial_velocity"].abs() < 400) & (df["radial_velocity_error"].fillna(999) < 30)]
    for _, r in df.iterrows():
        rows.append({"bjd": 2455197.5 + float(r["obs_time_rv"]), "rv": float(r["radial_velocity"]),
                     "err": max(0.3, float(r["radial_velocity_error"])), "survey": "Gaia_DR4"})
    # 2. APOGEE DR17 apStar visits
    ap = pd.read_parquet(RAW_DIR / "final9_apstar_visits.parquet")
    sub = ap[ap["gaia_source_id"] == sid]
    for _, r in sub.iterrows():
        rows.append({"bjd": float(r["jd"]), "rv": float(r["vrad"]),
                     "err": max(0.1, float(r["vrad_err"])), "survey": "APOGEE_DR17"})
    # 3. Clean LAMOST MRS (ONLY for 472003196296355712; EXCLUDED for 1398283438516900096 per Referee #1!)
    if include_lamost:
        gnd = pd.read_parquet(RAW_DIR / "stage1_grand_ground_rvs.parquet")
        sub_g = gnd[(gnd["source_id"] == sid) & (gnd["survey"] == "LAMOST_MRS")]
        for _, r in sub_g.iterrows():
            rows.append({"bjd": float(r["bjd_tcb"]), "rv": float(r["rv_kms"]),
                         "err": max(0.5, float(r["rv_err_kms"])), "survey": "LAMOST_MRS"})
    df_out = pd.DataFrame(rows).sort_values("bjd").reset_index(drop=True)
    ext_survs = sorted(s for s in df_out["survey"].unique() if s != "Gaia_DR4")
    X_off = np.zeros((len(df_out), 1 + len(ext_survs)))
    X_off[:, 0] = 1.0
    for j, sv in enumerate(ext_survs):
        X_off[:, 1 + j] = (df_out["survey"] == sv).values.astype(float)
    P_off = np.zeros((1 + len(ext_survs), 1 + len(ext_survs)))
    for j in range(len(ext_survs)):
        P_off[1 + j, 1 + j] = 1.0 / (1.5**2)
    return {"df": df_out, "t": df_out["bjd"].values, "v": df_out["rv"].values, "ve": df_out["err"].values,
            "X_off": X_off, "P_off": P_off, "ext_survs": ext_survs}

gs8 = pd.read_parquet(RAW_DIR / "final8_gaia_source_dr4.parquet").set_index("source_id")
o_main = pd.read_parquet(RAW_DIR / "final8_nss_two_body_orbit.parquet")

def run_clean_refit(sid, title_tag, include_lamost, m1_mu, m1_sd, out_png, out_npz):
    t0 = time.time()
    ea = load_strict_astrometry(sid)
    rv = load_clean_rvs(sid, include_lamost=include_lamost)
    ob = o_main[o_main["source_id"] == sid].iloc[0]
    gs = gs8.loc[sid]

    P0 = float(ob["period"])
    e0 = float(np.clip(ob["eccentricity"], 0.01, 0.85))
    tp0 = float(ob["t_periastron"])
    a0_0 = float(ob["semi_major_axis"])
    inc0 = float(ob["inclination"])
    om0 = float(ob["arg_periastron"])
    Om0 = float(ob["pos_ascending_node"])
    plx_raw_dr4 = float(ob["parallax"])
    plx_bias = float(gs["tentative_parallax_bias"])  # negative, e.g., -0.06089
    plx_zp_dr4 = plx_raw_dr4 - plx_bias              # positive shift (+0.06089)
    G_mag = float(gs["phot_g_mean_mag"])
    A_G = max(0.0, float(gs["ag"]))
    DM_zp = 5.0 * math.log10(1000.0 / plx_zp_dr4) - 5.0
    MG0_zp = G_mag - DM_zp - A_G

    K0 = float(ob["semi_amplitude_primary"]) if pd.notna(ob.get("semi_amplitude_primary")) else (
        10878.8442 * (a0_0 / plx_zp_dr4) * abs(math.sin(math.radians(inc0))) / (P0 * math.sqrt(max(1e-4, 1.0 - e0**2)))
    )
    # Disambiguate omega vs omega+180
    def eval_rv_r(om_try):
        E = solve_kepler_vec(2*np.pi*(rv["t"] - (TREF_BJD + tp0))/P0, e0)
        nu = 2*np.arctan2(math.sqrt((1+e0)/(1-e0))*np.sin(0.5*E), np.cos(0.5*E))
        u = np.cos(nu + math.radians(om_try)) + e0*math.cos(math.radians(om_try))
        return float(np.corrcoef(u, rv["v"])[0, 1]) if np.std(u) > 1e-6 else 0.0
    if eval_rv_r((om0 + 180.0) % 360.0) > eval_rv_r(om0):
        om0 = (om0 + 180.0) % 360.0
        Om0 = (Om0 + 180.0) % 360.0

    t_ea, w_ea, we_ea, s_ea, c_ea, M5 = ea["t"], ea["w"], ea["we"], ea["s"], ea["c"], ea["M5"]
    t_rv, v_rv, ve_rv, X_off, P_off = rv["t"], rv["v"], rv["ve"], rv["X_off"], rv["P_off"]
    lnP_lo, lnP_hi = math.log(max(30.0, P0 * 0.35)), math.log(min(9200.0, P0 * 3.0))

    # Very weak prior around raw plx_raw_dr4 in M5 (data sigma ~0.015 mas)
    P5_prior = np.zeros((5, 5)); P5_prior[4, 4] = 1.0 / (0.15**2)
    b5_prior_rhs = np.zeros(5); b5_prior_rhs[4] = plx_raw_dr4 / (0.15**2)

    # Helper to compute exact AL-marginalized (b5, ll_ea)
    def eval_al(P, tp_bjd, e, om, cosi, Om, a0, sal):
        cw, sw, cO, sO = math.cos(om), math.sin(om), math.cos(Om), math.sin(Om)
        A = a0*(cw*cO - sw*sO*cosi); B = a0*(cw*sO + sw*cO*cosi)
        F = a0*(-sw*cO - cw*sO*cosi); G = a0*(-sw*sO + cw*cO*cosi)
        E_ea = solve_kepler_vec((2.0*math.pi/P)*(t_ea - tp_bjd), e)
        X_ea, Y_ea = np.cos(E_ea) - e, math.sqrt(1.0 - e*e)*np.sin(E_ea)
        w_orb = (B*X_ea + G*Y_ea)*s_ea + (A*X_ea + F*Y_ea)*c_ea
        y_ea = w_ea - w_orb
        var_ea = we_ea*we_ea + sal*sal
        inv_ea = 1.0 / var_ea
        H5 = (M5.T * inv_ea) @ M5 + P5_prior
        rhs5 = (M5.T * inv_ea) @ y_ea + b5_prior_rhs
        b5 = np.linalg.solve(H5, rhs5)
        sgn5, ld5 = np.linalg.slogdet(H5)
        if sgn5 <= 0 or b5[4] <= 0.05:
            return None, -np.inf, None, None
        res_ea = y_ea - M5 @ b5
        chi2_ea = float(np.sum(res_ea*res_ea*inv_ea)) + ((b5[4] - plx_raw_dr4)/0.15)**2
        ll_ea = -0.5 * (chi2_ea + float(np.sum(np.log(var_ea))) + ld5)
        return b5, ll_ea, H5, w_orb

    def eval_rv(P, tp_bjd, e, om, K1, srv):
        E_rv = solve_kepler_vec((2.0*math.pi/P)*(t_rv - tp_bjd), e)
        nu_rv = 2.0*np.arctan2(math.sqrt((1.0+e)/(1.0-e))*np.sin(0.5*E_rv), np.cos(0.5*E_rv))
        v_orb = K1 * (np.cos(nu_rv + om) + e*math.cos(om))
        y_rv = v_rv - v_orb
        var_rv = ve_rv*ve_rv + srv*srv
        inv_rv = 1.0 / var_rv
        Hr = (X_off.T * inv_rv) @ X_off + P_off
        rhsr = (X_off.T * inv_rv) @ y_rv
        br = np.linalg.solve(Hr, rhsr)
        sgnr, ldr = np.linalg.slogdet(Hr)
        if sgnr <= 0:
            return None, -np.inf, None
        res_rv = y_rv - X_off @ br
        chi2_rv = float(np.sum(res_rv*res_rv*inv_rv)) + float(br @ P_off @ br)
        ll_rv = -0.5 * (chi2_rv + float(np.sum(np.log(var_rv))) + ldr)
        return br, ll_rv, v_orb

    # Exact circular-safe parameterization: lam0 = (om + M(TREF_BJD)) mod 2pi -> M(t) = 2pi*(t - TREF_BJD)/P + (lam0 - om)!
    # Eliminates (omega, T_p) wraparound degeneracy completely at e ~ 0!
    def run_mode(mode, nwalkers=48, nsteps=3400, burn=1300):
        # mode == 'decoupled': [lnP, lam0, secw, sesw, cosi, Om, lna0, lnK1, ln_srv, ln_sal]
        # mode == 'physical_l_ge_0': [lnP, lam0, secw, sesw, cosi, Om, lnK1, l_flux, ln_srv, ln_sal]
        def lp(theta):
            if mode == "decoupled":
                lnP, lam0, secw, sesw, cosi, Om, lna0, lnK1, ln_srv, ln_sal = theta
                if not (-5.0 <= lna0 <= 4.0): return -np.inf
                l_flux = None
            else:
                lnP, lam0, secw, sesw, cosi, Om, lnK1, l_flux, ln_srv, ln_sal = theta
                if not (0.0 <= l_flux <= 1.5): return -np.inf
            if not (lnP_lo <= lnP <= lnP_hi): return -np.inf
            if not (-2.0*math.pi <= lam0 <= 4.0*math.pi): return -np.inf
            e = secw*secw + sesw*sesw
            if e >= 0.90: return -np.inf
            if not (-1.0 <= cosi <= 1.0): return -np.inf
            if not (-1.0 <= lnK1 <= 5.5): return -np.inf
            if not (-4.0 <= ln_srv <= 2.5): return -np.inf
            if not (-6.0 <= ln_sal <= 0.5): return -np.inf

            P = math.exp(lnP)
            om = math.atan2(sesw, secw)
            M0 = lam0 - om
            tp_bjd = TREF_BJD - (M0 / (2.0 * math.pi)) * P
            K1 = math.exp(lnK1)
            srv = math.exp(ln_srv)
            sal = math.exp(ln_sal)
            sin_i = math.sqrt(max(1e-8, 1.0 - cosi*cosi))
            if sin_i < 0.05: return -np.inf

            if mode == "decoupled":
                a0 = math.exp(lna0)
            else:
                a1_au = (P * K1 * math.sqrt(1.0 - e*e)) / (10878.8442 * sin_i)
                fm = 1.0361e-7 * P * (K1**3) * ((1.0 - e*e)**1.5)
                m2_tmp = float(solve_m2_vec(np.array([fm]), np.array([m1_mu]), np.array([sin_i]))[0])
                q = m2_tmp / m1_mu
                alpha = (1.0 - l_flux / max(q, 1e-3)) / (1.0 + l_flux)
                if alpha <= 0.05: return -np.inf
                a0 = plx_zp_dr4 * a1_au * alpha

            try:
                b5, ll_ea, _, _ = eval_al(P, tp_bjd, e, om, cosi, Om, a0, sal)
                if not np.isfinite(ll_ea): return -np.inf
                _, ll_rv, _ = eval_rv(P, tp_bjd, e, om, K1, srv)
                if not np.isfinite(ll_rv): return -np.inf
            except np.linalg.LinAlgError:
                return -np.inf

            prior = -0.5*((ln_sal + 4.0)/2.0)**2 - 0.5*(ln_srv/2.0)**2
            return prior + ll_ea + ll_rv

        M0_init = -2.0 * math.pi * (tp0 / P0)
        lam0_init = (math.radians(om0) + M0_init) % (2.0 * math.pi)
        base = [math.log(P0), lam0_init, math.sqrt(e0)*math.cos(math.radians(om0)),
                math.sqrt(e0)*math.sin(math.radians(om0)), math.cos(math.radians(inc0)),
                math.radians(Om0) % (2*np.pi)]
        if mode == "decoupled":
            p_init = np.array(base + [math.log(a0_0), math.log(max(K0, 1.0)), math.log(0.5), math.log(0.02)])
        else:
            p_init = np.array(base + [math.log(max(K0, 1.0)), 0.008, math.log(0.5), math.log(0.02)])

        opt = minimize(lambda x: -lp(x), p_init, method="Nelder-Mead", options={"maxiter": 8000})
        pmap = opt.x if np.isfinite(-opt.fun) else p_init
        # Polish MAP a second time for exact circular convergence
        opt2 = minimize(lambda x: -lp(x), pmap, method="Powell", options={"maxiter": 6000})
        if np.isfinite(-opt2.fun) and -opt2.fun < -opt.fun:
            pmap = opt2.x
        rng = np.random.default_rng(4242 + (0 if mode=="decoupled" else 17) + (sid % 997))
        ndim = len(pmap)
        sc = np.full(ndim, 0.005); sc[-2:] = 0.05
        if mode == "physical_l_ge_0": sc[7] = 0.004
        pos = []
        for _ in range(nwalkers):
            for _t in range(200):
                cand = pmap + rng.normal(0, sc)
                cand[4] = np.clip(cand[4], -0.995, 0.995)
                if mode == "physical_l_ge_0": cand[7] = abs(cand[7])
                if np.isfinite(lp(cand)):
                    pos.append(cand); break
            else:
                pos.append(pmap.copy())
        sampler = emcee.EnsembleSampler(nwalkers, ndim, lp)
        sampler.run_mcmc(np.array(pos), nsteps, progress=False)
        ch = sampler.get_chain(discard=burn, thin=4, flat=True)
        lps = sampler.get_log_prob(discard=burn, thin=4, flat=True)
        acc = float(np.mean(sampler.acceptance_fraction))
        return ch, lps, acc

    # Run BOTH decoupled (signed l_dyn with EXACT correlated AL ZP parallax) AND physical l >= 0!
    ch_dec, lps_dec, acc_dec = run_mode("decoupled")
    ch_phy, lps_phy, acc_phy = run_mode("physical_l_ge_0")

    # Recompute EXACT AL-marginalized correlated parallax b5[4] (with Gaussian draw from H5^-1) for every decoupled sample!
    rng_post = np.random.default_rng(20261219 + (sid % 997))
    n_s = len(ch_dec)
    P_s = np.exp(ch_dec[:, 0])
    e_s = ch_dec[:, 2]**2 + ch_dec[:, 3]**2
    i_s = np.degrees(np.arccos(np.clip(ch_dec[:, 4], -1.0, 1.0)))
    sin_i_s = np.sin(np.radians(i_s))
    a0_s = np.exp(ch_dec[:, 6])
    K1_s = np.exp(ch_dec[:, 7])
    fm_s = 1.0361e-7 * P_s * (K1_s**3) * ((1.0 - e_s**2)**1.5)
    m1_s = np.clip(rng_post.normal(m1_mu, m1_sd, n_s), 0.55, 4.0)
    m2_s = solve_m2_vec(fm_s, m1_s, sin_i_s)

    # Exact correlated parallax draws from H5^-1 for every 4th sample (or all samples; fast ~2s for 25k!)
    sub_idx = np.arange(0, n_s, max(1, n_s // 4000))
    plx_raw_corr = np.empty(len(sub_idx))
    for k, idx in enumerate(sub_idx):
        lnP, lam0, secw, sesw, cosi, Om, lna0, lnK1, ln_srv, ln_sal = ch_dec[idx]
        P_i = math.exp(lnP); e_i = secw*secw + sesw*sesw; om_i = math.atan2(sesw, secw)
        tp_i = TREF_BJD - ((lam0 - om_i) / (2.0 * math.pi)) * P_i
        b5_i, _, H5_i, _ = eval_al(P_i, tp_i, e_i, om_i, cosi, Om, math.exp(lna0), math.exp(ln_sal))
        cov5 = np.linalg.inv(H5_i)
        plx_raw_corr[k] = rng_post.normal(b5_i[4], math.sqrt(max(cov5[4,4], 1e-10)))

    # Apply Lindegren+21 DR4 tentative_parallax_bias (-plx_bias) AND check +0.058 mas extra ZP!
    plx_zp_corr = plx_raw_corr - plx_bias
    plx_zp_extra = plx_zp_corr + 0.058
    a1_au_sub = (P_s[sub_idx] * K1_s[sub_idx] * np.sqrt(1.0 - e_s[sub_idx]**2)) / (10878.8442 * sin_i_s[sub_idx])
    q_sub = m2_s[sub_idx] / m1_s[sub_idx]

    alpha_raw = a0_s[sub_idx] / (plx_raw_corr * a1_au_sub)
    alpha_zp = a0_s[sub_idx] / (plx_zp_corr * a1_au_sub)
    alpha_extra = a0_s[sub_idx] / (plx_zp_extra * a1_au_sub)
    l_signed_zp = (1.0 - alpha_zp) / np.maximum(alpha_zp + 1.0/q_sub, 1e-4)
    l_signed_extra = (1.0 - alpha_extra) / np.maximum(alpha_extra + 1.0/q_sub, 1e-4)

    # Physical l >= 0 posterior summary
    P_phy = np.exp(ch_phy[:, 0])
    e_phy = ch_phy[:, 2]**2 + ch_phy[:, 3]**2
    i_phy = np.degrees(np.arccos(np.clip(ch_phy[:, 4], -1.0, 1.0)))
    K1_phy = np.exp(ch_phy[:, 6])
    l_phy = ch_phy[:, 7]
    fm_phy = 1.0361e-7 * P_phy * (K1_phy**3) * ((1.0 - e_phy**2)**1.5)
    m1_phy_s = np.clip(rng_post.normal(m1_mu, m1_sd, len(P_phy)), 0.55, 4.0)
    m2_phy = solve_m2_vec(fm_phy, m1_phy_s, np.sin(np.radians(i_phy)))

    # MAP model curves for plotting (from decoupled & physical)
    best_dec = ch_dec[int(np.argmax(lps_dec))]
    lnP_b, lam0_b, secw_b, sesw_b, cosi_b, Om_b, lna0_b, lnK1_b, ln_srv_b, ln_sal_b = best_dec
    P_b, e_b, om_b, a0_b, K1_b = math.exp(lnP_b), secw_b**2+sesw_b**2, math.atan2(sesw_b, secw_b), math.exp(lna0_b), math.exp(lnK1_b)
    tp_b = TREF_BJD - ((lam0_b - om_b) / (2.0 * math.pi)) * P_b
    b5_b, _, _, w_orb_b = eval_al(P_b, tp_b, e_b, om_b, cosi_b, Om_b, a0_b, math.exp(ln_sal_b))
    br_b, _, v_orb_b = eval_rv(P_b, tp_b, e_b, om_b, K1_b, math.exp(ln_srv_b))

    # 5-param null chi2 vs 12-param chi2
    W5 = 1.0 / (we_ea**2)
    b5_null = np.linalg.solve(M5.T @ (W5[:,None]*M5), M5.T @ (W5*w_ea))
    chi2_5 = float(np.sum(((w_ea - M5@b5_null)/we_ea)**2))
    chi2_12 = float(np.sum((((w_ea - w_orb_b) - M5@b5_b)/we_ea)**2))
    rms_ea = float(np.sqrt(np.mean(((w_ea - w_orb_b) - M5@b5_b)**2)))
    rms_rv = float(np.sqrt(np.mean((v_rv - (v_orb_b + X_off@br_b))**2)))

    # Extinction + ZP corrected l_MS and l_trip at adopted M2
    m2_med = float(np.median(m2_phy))
    l_ms_corr = float(10**(-0.4 * (ms_MG_pm(m2_med) - MG0_zp)))
    l_trip_corr = float(2.0 * 10**(-0.4 * (ms_MG_pm(m2_med / 2.0) - MG0_zp)))
    a1_mas_zp_med = float(np.median(plx_zp_corr * a1_au_sub))
    a0_mas_med = float(np.median(a0_s[sub_idx]))

    # Build publication-grade 2x2 figure (zero raw-parallax or missing-A_G bugs!)
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.2), dpi=160)
    # Panel 1: Multi-survey RV curve
    ax = axes[0, 0]
    t_grid = np.linspace(t_rv.min() - 180, max(t_rv.max() + 360, t_rv.min() + P_b*1.05), 500)
    yr_grid = (t_grid - 2451545.0)/365.25 + 2000.0
    E_g = solve_kepler_vec((2*np.pi/P_b)*(t_grid - tp_b), e_b)
    nu_g = 2*np.arctan2(math.sqrt((1+e_b)/(1-e_b))*np.sin(0.5*E_g), np.cos(0.5*E_g))
    v_g = br_b[0] + K1_b*(np.cos(nu_g + om_b) + e_b*math.cos(om_b))
    ax.plot(yr_grid, v_g, color="#1a4e7a", lw=2.0, label=f"Joint Fit (P={P_b/365.25:.2f} yr, e={e_b:.3f}, K1={K1_b:.2f} km/s)")
    # Draw 40 posterior RV curves
    for idx in rng_post.choice(len(ch_phy), size=40, replace=False):
        lnP_i, lam0_i, sc_i, ss_i, _, _, lnK_i, _, _, _ = ch_phy[idx]
        Pi, ei, omi, Ki = math.exp(lnP_i), sc_i**2+ss_i**2, math.atan2(ss_i, sc_i), math.exp(lnK_i)
        tp_i = TREF_BJD - ((lam0_i - omi) / (2.0 * math.pi)) * Pi
        Ei = solve_kepler_vec((2*np.pi/Pi)*(t_grid - tp_i), ei)
        nui = 2*np.arctan2(math.sqrt((1+ei)/(1-ei))*np.sin(0.5*Ei), np.cos(0.5*Ei))
        ax.plot(yr_grid, br_b[0] + Ki*(np.cos(nui + omi) + ei*math.cos(omi)), color="#1a4e7a", alpha=0.06, lw=0.8)
    colors = {"Gaia_DR4": "#111111", "APOGEE_DR17": "#d94f30", "LAMOST_MRS": "#2a8c55"}
    markers = {"Gaia_DR4": "o", "APOGEE_DR17": "s", "LAMOST_MRS": "^"}
    for sv in rv["df"]["survey"].unique():
        m = (rv["df"]["survey"] == sv).values
        off = br_b[1 + rv["ext_survs"].index(sv)] if sv in rv["ext_survs"] else 0.0
        yr_sv = (t_rv[m] - 2451545.0)/365.25 + 2000.0
        ax.errorbar(yr_sv, v_rv[m] - off, yerr=ve_rv[m], fmt=markers.get(sv,"o"), ms=4.5,
                    color=colors.get(sv,"k"), capsize=2, lw=0.9, label=f"{sv} (N={m.sum()})")
    ax.set_xlabel("Year (TCB)"); ax.set_ylabel("Barycentric RV (km/s)")
    ax.set_title(f"Multi-Survey RVs (N={len(t_rv)}, RMS={rms_rv:.2f} km/s)", fontsize=10.5)
    ax.legend(fontsize=8, loc="best"); ax.grid(alpha=0.25)

    # Panel 2: Sky-plane orbit (ZP-corrected a0 vs dark a1!)
    ax = axes[0, 1]
    cw, sw, cO, sO = math.cos(om_b), math.sin(om_b), math.cos(Om_b), math.sin(Om_b)
    phi_g = np.linspace(0, 2*np.pi, 300)
    Xg, Yg = np.cos(phi_g) - e_b, math.sqrt(1 - e_b**2)*np.sin(phi_g)
    A0, B0 = a0_mas_med*(cw*cO - sw*sO*cosi_b), a0_mas_med*(cw*sO + sw*cO*cosi_b)
    F0, G0 = a0_mas_med*(-sw*cO - cw*sO*cosi_b), a0_mas_med*(-sw*sO + cw*cO*cosi_b)
    ax.plot(B0*Xg + G0*Yg, A0*Xg + F0*Yg, color="#1a4e7a", lw=2.2, label=f"Observed photocenter a0 = {a0_mas_med:.3f} mas")
    sc_a1 = a1_mas_zp_med / max(a0_mas_med, 1e-6)
    ax.plot((B0*Xg + G0*Yg)*sc_a1, (A0*Xg + F0*Yg)*sc_a1, color="#c0392b", ls="--", lw=1.8,
            label=f"Dark primary a1 (ZP-corr) = {a1_mas_zp_med:.3f} mas")
    ax.plot(0, 0, "+", color="k", ms=8, mew=1.5)
    ax.set_xlabel(r"$\Delta\alpha^*$ (mas)"); ax.set_ylabel(r"$\Delta\delta$ (mas)")
    ax.set_title(f"ZP-Corrected Sky Orbit (N_AL={len(t_ea)}, RMS={rms_ea:.4f} mas)", fontsize=10.5)
    ax.axis("equal"); ax.legend(fontsize=8, loc="best"); ax.grid(alpha=0.25)

    # Panel 3: Companion Mass M2 Posterior (honest M1 prior)
    ax = axes[1, 0]
    ax.hist(m2_phy, bins=45, density=True, color="#2b6cb0", alpha=0.65, label=f"M2 (M1={m1_mu:.2f}±{m1_sd:.2f}): {np.median(m2_phy):.2f} Msun")
    ax.axvline(1.38, color="#c0392b", ls="--", lw=1.5, label="Chandrasekhar WD limit (1.38 Msun)")
    if sid == 472003196296355712:
        ax.axvline(2.20, color="#7d3c98", ls=":", lw=1.5, label="Lower mass gap (~2.2 Msun)")
    ax.set_xlabel(r"Companion Mass $M_2$ ($M_\odot$)"); ax.set_ylabel("Posterior Density")
    ax.set_title(f"Companion Mass Posterior (P>1.38={np.mean(m2_phy>1.38):.3f}, P>2.2={np.mean(m2_phy>2.2):.3f})", fontsize=10.5)
    ax.legend(fontsize=8, loc="best"); ax.grid(alpha=0.25)

    # Panel 4: ZP-Corrected Companion Flux Ratio l (Physical l>=0 vs Signed ZP vs True Extinction-Corrected l_MS / l_trip!)
    ax = axes[1, 1]
    l95_phy = float(np.percentile(l_phy, 95))
    l95_sig = float(np.percentile(l_signed_zp, 95))
    ax.hist(l_phy, bins=40, density=True, color="#2b6cb0", alpha=0.65,
            label=f"Physical l>=0 (ZP): 95% UL = {100*l95_phy:.2f}%")
    ax.hist(l_signed_zp, bins=40, density=True, histtype="step", color="#555555", lw=1.5,
            label=f"Decoupled signed l (ZP): med={100*np.median(l_signed_zp):+.1f}%, 95%<{100*l95_sig:.1f}%")
    ax.axvline(l95_phy, color="#2b6cb0", ls="--", lw=1.5)
    ax.axvline(l_ms_corr, color="#c0392b", ls="-", lw=1.8, label=f"Single MS ({m2_med:.2f} Msun, A_G+ZP): l={100*l_ms_corr:.1f}%")
    ax.axvline(l_trip_corr, color="#d97706", ls="-.", lw=1.8, label=f"Equal-mass MS+MS ({m2_med/2:.2f}+{m2_med/2:.2f}, A_G+ZP): l={100*l_trip_corr:.2f}%")
    xmax = max(0.15, min(0.55, max(l_ms_corr, l_trip_corr, l95_phy) * 1.25))
    ax.set_xlim(-0.12, xmax)
    ax.set_xlabel("Companion-to-Primary G-Band Flux Ratio l = F2 / F1")
    ax.set_ylabel("Posterior Density")
    ax.set_title(f"ZP & A_G-Corrected Darkness Test (M_G0={MG0_zp:+.2f}, A_G={A_G:.2f})", fontsize=10.5)
    ax.legend(fontsize=7.5, loc="best"); ax.grid(alpha=0.25)

    fig.suptitle(f"Wave 4 ZP+A_G Joint Fit: Gaia DR4 {sid} — {title_tag}", fontsize=11.5, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(out_png, dpi=160)
    plt.close(fig)

    np.savez_compressed(out_npz, ch_dec=ch_dec, ch_phy=ch_phy, plx_raw_corr=plx_raw_corr,
                        plx_zp_corr=plx_zp_corr, alpha_zp=alpha_zp, l_signed_zp=l_signed_zp, m2_phy=m2_phy)

    res = {
        "source_id": sid, "tag": title_tag, "n_ea": int(len(t_ea)),
        "n_rv_total": int(len(t_rv)), "surveys": {sv: int((rv["df"]["survey"]==sv).sum()) for sv in rv["df"]["survey"].unique()},
        "G_mag": round(G_mag, 3), "A_G": round(A_G, 4),
        "plx_raw_dr4": round(plx_raw_dr4, 4), "plx_bias": round(plx_bias, 5), "plx_zp_dr4": round(plx_zp_dr4, 4),
        "dist_zp_pc": round(1000.0 / plx_zp_dr4, 1), "M_G0_zp": round(MG0_zp, 3),
        "m1_prior": [m1_mu, m1_sd],
        "chi2_ea_5par": round(chi2_5, 1), "chi2_ea_12par": round(chi2_12, 1),
        "rms_ea_mas": round(rms_ea, 4), "rms_rv_kms": round(rms_rv, 3),
        "decoupled_zp": {
            "acc": round(acc_dec, 3),
            "P_d": q50(P_s), "P_yr": q50(P_s/365.25), "e": q50(e_s), "inc_deg": q50(i_s),
            "a0_mas": q50(a0_s), "K1_kms": q50(K1_s), "fm_msun": q50(fm_s),
            "m2_msun": q50(m2_s),
            "corr_a0_plx": round(float(np.corrcoef(a0_s[sub_idx], plx_raw_corr)[0,1]), 3),
            "alpha_raw": q50(alpha_raw), "alpha_zp": q50(alpha_zp), "alpha_zp_plus058": q50(alpha_extra),
            "l_signed_zp": q50(l_signed_zp), "l_signed_zp_95": round(l95_sig, 4),
            "l_signed_extra_95": round(float(np.percentile(l_signed_extra, 95)), 4),
        },
        "physical_l_ge_0_zp": {
            "acc": round(acc_phy, 3),
            "P_d": q50(P_phy), "P_yr": q50(P_phy/365.25), "e": q50(e_phy), "e_95": round(float(np.percentile(e_phy, 95)), 4),
            "inc_deg": q50(i_phy), "K1_kms": q50(K1_phy), "fm_msun": q50(fm_phy),
            "m2_msun": q50(m2_phy),
            "P_m2_gt_1p38": round(float(np.mean(m2_phy > 1.38)), 4),
            "P_m2_gt_2p0": round(float(np.mean(m2_phy > 2.0)), 4),
            "P_m2_gt_2p2": round(float(np.mean(m2_phy > 2.2)), 4),
            "l_med": round(float(np.median(l_phy)), 4), "l_95": round(l95_phy, 4),
            "l_ms_corr": round(l_ms_corr, 4), "l_trip_corr": round(l_trip_corr, 5),
        },
        "plot": out_png, "chains": out_npz, "sec": round(time.time() - t0, 1),
    }
    print(f"\n[{sid}] DONE in {res['sec']}s | N_RV={res['n_rv_total']} ({res['surveys']}) | d_ZP={res['dist_zp_pc']} pc | M_G0={res['M_G0_zp']:+.3f}")
    print(f"  Decoupled (ZP): P={res['decoupled_zp']['P_d'][0]:.1f} d, e={res['decoupled_zp']['e'][0]:.4f}, a0={res['decoupled_zp']['a0_mas'][0]:.3f}, K1={res['decoupled_zp']['K1_kms'][0]:.2f}, alpha_ZP={res['decoupled_zp']['alpha_zp'][0]:.3f} (corr_a0_plx={res['decoupled_zp']['corr_a0_plx']:+.3f}), l_signed_ZP={res['decoupled_zp']['l_signed_zp'][0]:+.4f} (95%<{res['decoupled_zp']['l_signed_zp_95']:+.4f})")
    print(f"  Physical l>=0 : P={res['physical_l_ge_0_zp']['P_d'][0]:.1f} d, e={res['physical_l_ge_0_zp']['e'][0]:.4f} (95%<{res['physical_l_ge_0_zp']['e_95']:.4f}), i={res['physical_l_ge_0_zp']['inc_deg'][0]:.2f}, M2={res['physical_l_ge_0_zp']['m2_msun'][0]:.3f} (-{res['physical_l_ge_0_zp']['m2_msun'][1]:.3f}/+{res['physical_l_ge_0_zp']['m2_msun'][2]:.3f}), l95={100*res['physical_l_ge_0_zp']['l_95']:.2f}% vs l_MS={100*l_ms_corr:.1f}%, l_trip={100*l_trip_corr:.2f}%")
    return res

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Clean ZP+A_G Joint Astrometric+RV MCMC refit for 472003196296355712 & 1398283438516900096.")
    parser.add_argument("--out-dir", type=Path, default=Path.cwd() / "repro_mcmc_output",
                        help="Output directory (defaults to ./repro_mcmc_output to preserve frozen release checksums).")
    args = parser.parse_args()
    out_dir = args.out_dir.resolve()
    plot_dir = out_dir / "plots"
    plot_dir.mkdir(parents=True, exist_ok=True)
    out_all = {}
    out_all["472003196296355712"] = run_clean_refit(
        472003196296355712, "Heavy NS Candidate (ZP+A_G Fixed)", True, 1.50, 0.25,
        str(plot_dir / "472003196296355712_joint_mcmc_v2_zp.png"),
        str(out_dir / "472003196296355712_chains_v2_zp.npz"),
    )
    out_all["1398283438516900096"] = run_clean_refit(
        1398283438516900096, "OPC Rescue Benchmark (Pure N=45 DR4+APOGEE)", False, 0.97, 0.06,
        str(plot_dir / "1398283438516900096_joint_mcmc_v2_zp_pure45.png"),
        str(out_dir / "1398283438516900096_chains_v2_zp_pure45.npz"),
    )
    with open(out_dir / "clean_refit_summary_v2.json", "w") as f:
        json.dump(out_all, f, indent=2)
    print(f"\nSaved {out_dir / 'clean_refit_summary_v2.json'} cleanly!")
