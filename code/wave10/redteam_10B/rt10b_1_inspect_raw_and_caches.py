#!/usr/bin/env python3
"""Red-Team Wave 10B — Step 1: Deep local zero-trust inspection of Wave 10B caches,
raw Gaia DR4 epochs (AL, RV1, RV2, Phot, XP), HGCA epochs, and exact Track 10B claims
for HIP 11526 (131473694870545152), HIP 116470 (2438803793560274432), and HIP 37725 (5717017880952384896).
"""
from __future__ import annotations

import json
from pathlib import Path
import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[3]
W10 = REPO / "code/wave10/track10B_dark_tertiaries/cache"
RAW = W10 / "raw_epochs"
W8A = REPO / "code/wave8/track8A/cache"
OUT = REPO / "code/wave10/redteam_10B"
OUT.mkdir(parents=True, exist_ok=True)

TARGETS = [
    ("HIP11526",  11526,  131473694870545152),
    ("HIP116470", 116470, 2438803793560274432),
    ("HIP37725",  37725,  5717017880952384896),
]


def main():
    hg_edr3 = pd.read_parquet(W8A / "hgca_edr3.parquet")
    hg_m = pd.read_parquet(W8A / "hgca_dr4_master.parquet")
    nss2 = pd.concat([
        pd.read_parquet(REPO / "data/nss_two_body_orbit.parquet"),
        pd.read_parquet(REPO / "data/nss_two_body_orbit_supp.parquet"),
    ], ignore_index=True)
    nssm = pd.concat([
        pd.read_parquet(REPO / "data/nss_multiple_orbits.parquet"),
        pd.read_parquet(REPO / "data/nss_multiple_orbits_supp.parquet"),
    ], ignore_index=True)

    for lbl, hip, sid in TARGETS:
        print(f"\n==================== {lbl} (HIP {hip}, {sid}) ====================", flush=True)
        h3 = hg_edr3[hg_edr3["HIP"] == hip].iloc[0]
        hm = hg_m[hg_m["dr4_source_id"] == sid].iloc[0]
        print(f"  HGCA-EDR3: RA_ICRS={h3['RA_ICRS']:.7f}, DE_ICRS={h3['DE_ICRS']:.7f}, EpG=({h3['EpochRAgaia']},{h3['EpochDEgaia']}), EpH=({h3['EpochRAhip']},{h3['EpochDEhip']})")
        print(f"  HGCA pm: EDR3=({h3['pmRA']:.3f},{h3['pmDE']:.3f}), HG=({h3['pmRAhg']:.3f},{h3['pmDEhg']:.3f})±({h3['e_pmRAhg']:.3f},{h3['e_pmDEhg']:.3f}), HIP=({h3['pmRAhip']:.3f},{h3['pmDEhip']:.3f})±({h3['e_pmRAhip']:.3f},{h3['e_pmDEhip']:.3f}), chi2={h3['chi2']}")
        print(f"  Master DR4: origin={hm['astrometry_origin']}, plx={hm['plx_dr4']:.4f}, zp={hm['plx_bias_dr4']*1000:.2f} uas, pmDR4=({hm['pmra_dr4']:.3f},{hm['pmdec_dr4']:.3f}), ra_dr4={hm['ra_dr4']:.7f}, dec_dr4={hm['dec_dr4']:.7f}, gmag={hm['gmag_dr4']:.3f}, bprp={hm['bprp_dr4']:.3f}, ruwe={hm['ruwe_dr4']}")
        # Compare master DR4 (2017.5) - HGCA (RA_ICRS, DE_ICRS) vs 1.5*pm_EDR3 to check exact epoch of HGCA RA_ICRS/DE_ICRS!
        cosd = np.cos(np.radians(float(hm["dec_dr4"])))
        dx_43 = (float(hm["ra_dr4"]) - float(h3["RA_ICRS"])) * cosd * 3.6e6
        dy_43 = (float(hm["dec_dr4"]) - float(h3["DE_ICRS"])) * 3.6e6
        print(f"  DIRECT DR4(2017.5)-HGCA_ICRS: dx={dx_43:+.2f} mas (1.5*pmRA={1.5*float(h3['pmRA']):+.2f}, (2017.5-EpG)*pmRA={(2017.5-float(h3['EpochRAgaia']))*float(h3['pmRA']):+.2f})")
        print(f"                                dy={dy_43:+.2f} mas (1.5*pmDE={1.5*float(h3['pmDE']):+.2f}, (2017.5-EpG)*pmDE={(2017.5-float(h3['EpochDEgaia']))*float(h3['pmDE']):+.2f})")

        # Check EpochRAgaia offset if RA_ICRS is at J2016.0!
        dt_ra, dt_de = 2017.5 - float(h3["EpochRAhip"]), 2017.5 - float(h3["EpochDEhip"])
        dpm_ra_ep = (2016.0 - float(h3["EpochRAgaia"])) * float(h3["pmRA"]) / dt_ra
        dpm_de_ep = (2016.0 - float(h3["EpochDEgaia"])) * float(h3["pmDE"]) / dt_de
        print(f"  (2016.0-EpG)*pm / dt_HD4: d_pmRA={dpm_ra_ep:+.4f} mas/yr ({abs(dpm_ra_ep)/float(h3['e_pmRAhg']):.2f} sig), d_pmDE={dpm_de_ep:+.4f} mas/yr ({abs(dpm_de_ep)/float(h3['e_pmDEhg']):.2f} sig)")

        # NSS local parquets
        s2 = nss2[nss2["source_id"] == sid]
        sm = nssm[nssm["source_id"] == sid]
        for tag, sub in [("nss_two_body", s2), ("nss_multiple", sm)]:
            for idx in range(len(sub)):
                r = sub.iloc[idx]
                print(f"  [{tag}] sol={r.get('solution_type')} P={r.get('period')}±{r.get('period_error')} e={r.get('eccentricity')} K1={r.get('semi_amplitude_primary')} gof={r.get('gof')} sig={r.get('significance')} flags={r.get('flags')}")

        # Raw AL, RV1, RV2, Phot
        da = pd.read_parquet(RAW / f"{sid}_epoch_astrometry.parquet")
        dr = pd.read_parquet(RAW / f"{sid}_epoch_rv.parquet")
        dr2_p = RAW / f"{sid}_epoch_rv_double.parquet"
        dp = pd.read_parquet(RAW / f"{sid}_epoch_photometry.parquet")
        f_errs, emp_errs = [], []
        for i in range(len(da)):
            r = da.iloc[i]
            if bool(r["multipeak"]) or bool(r["blended"]):
                continue
            used = np.asarray(r["used_by_agis_al"], dtype=bool)
            al = np.asarray(r["centroid_pos_al"], dtype=float)
            er = np.asarray(r["centroid_pos_error_al"], dtype=float)
            ok = used & np.isfinite(al) & np.isfinite(er) & (er > 0)
            if ok.sum() == 0:
                continue
            al, er = al[ok], er[ok]
            f_errs.append(1000.0 / np.sqrt(np.sum(1.0 / er**2)))
            emp_errs.append(1000.0 * np.std(al, ddof=1) / np.sqrt(len(al)) if len(al) >= 2 else f_errs[-1])
        print(f"  AL: tot={len(da)}, clean={len(f_errs)}, mp={int(da['multipeak'].astype(bool).sum())}, bl={int(da['blended'].astype(bool).sum())}, formal_med={np.median(f_errs):.1f} uas, emp_med={np.median(emp_errs):.1f} uas, agis_aen={da['agis_source_excess_noise'].median()*1000:.1f} uas")

        ok_r = (dr["rv_validity_flag"].astype(str).str.lower() == "true") & np.isfinite(dr["radial_velocity"])
        dr_ok = dr[ok_r]
        st = dr_ok["radial_velocity_status"].to_numpy(dtype=np.int64)
        debl = int((((st >> 56) & 1) == 1).sum())
        outl = int((dr_ok["outlier_status"].to_numpy(dtype=np.int64) != 0).sum())
        vb = dr_ok["vbroad"].dropna() if "vbroad" in dr_ok else pd.Series([])
        vb_s = f"med={vb.median():.1f} std={vb.std():.1f} [{vb.min():.1f},{vb.max():.1f}]" if len(vb) else "none"
        print(f"  RV1: tot={len(dr)}, valid={len(dr_ok)}, debl={debl}, outl={outl}, med_err={dr_ok['radial_velocity_error'].median():.3f} km/s, span={dr_ok['radial_velocity'].max()-dr_ok['radial_velocity'].min():.2f} km/s, vbroad={vb_s}")
        if dr2_p.exists():
            dr2 = pd.read_parquet(dr2_p)
            print(f"  RV2 (double): rows={len(dr2)}")
            if len(dr2) > 0:
                print(dr2[["obs_time_rv", "radial_velocity_primary", "radial_velocity_secondary"]].head(6).to_string(index=False) if "radial_velocity_primary" in dr2 else dr2.head(4).to_dict(orient="records"))
        g_m = dp["g_mag"].dropna()
        print(f"  Phot: N_G={len(g_m)}, med={g_m.median():.3f}, MAD={1.4826*np.median(np.abs(g_m-g_m.median()))*1000:.1f} mmag, P2P={(g_m.quantile(0.98)-g_m.quantile(0.02))*1000:.1f} mmag")

    # Dump key Track 10B cached conclusions for HIP 11526 & HIP 116470
    print("\n=== Track 10B Cached JSON Highlights ===")
    for fn in ("step4e_ultimate_stress.json", "step4f_pm_history_and_flags.json", "step4g_barycenter_and_ephem.json", "step5_xp_sed_luminous_audit.json"):
        p = W10 / fn
        if p.exists():
            d = json.loads(p.read_text())
            print(f"\n[{fn}] keys={list(d.keys())[:10]}")
            for k in ("11526", "116470", "37725", "HIP11526", "HIP116470", "HIP11526_full_hgca", "HIP11526_hg_pos_only", "HIP11526_al_only", "HIP11526_phot", "HIP11526_mist", "HIP116470_mist"):
                if k in d:
                    print(f"  {k}: {json.dumps(d[k])[:420]}")


if __name__ == "__main__":
    main()
