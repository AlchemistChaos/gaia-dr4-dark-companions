#!/usr/bin/env python3
"""100% Offline, Fail-Closed Verification Suite for the Gaia DR4 Publication Data Release (v1.6.0).

Every verification stage is strictly FAIL-CLOSED (with explicit runtime checks, zero assert
statements, so behavior is identical under python3 -O). Any missing manifest, unlisted file,
symlink, missing shard, missing receipt, JSON/CSV/XML parse error, or out-of-tolerance value
causes a non-zero exit code (sys.exit(1)).

Verifies with ZERO network calls:
  1. Exact bidirectional inventory equality and full 64-hex SHA-256 parity against
     MANIFEST_SHA256.txt (every regular file in the tree except MANIFEST_SHA256.txt and
     target_packets/MANIFEST_SHA256.txt must be listed with a matching digest; zero missing
     files, zero unlisted files, zero symlinks).
  2. Verbatim ESA VOParquet XML <TIMESYS timeorigin="2455197.5">, omitted eclipse_time ref=,
     and arg_periastron2 unit="km.s**-1" defects directly inside ALL 4 explicitly required
     MD5-verified untouched official ESA CDN77 Parquet shards.
  3. From-scratch zero-free-parameter Keplerian RV phase-proof across 14 independent DR4 orbits
     (531 clean RVs across all 5 core tables): confirms chi2_XML=3,166,932.26 -> chi2_J2017.5=895.23
     (Delta_chi2 = +3,166,037.03, 14/14 unanimous in favor of J2017.5 = JD 2457936.875).
  4. Unified exclusion firewall check (strict dtype=str -> 23,495 exact int64 IDs; BOTH
     KIC 6448982 and HIP 83714 / 4U 1700+24 positive controls verified; 472003, 578834, 139828,
     and HIP 11526 confirmed clear).
  5. Patched Wave 4 ZP+A_G posterior summary checks (clean_refit_summary_v2.json,
     all8_m2_sensitivity_matrix_v2.json, and 5788346533133183744_mcmc_summary.json — all
     required with explicit numerical tolerance checks).
  6. HIP 18880 (HD 25140) stored-solution likelihood replay PLUS fail-closed validation of
     Wave 8A-Rescue 38/38 ledger, Wave 9C & Step-4 exclusion-aware EB mass-ratio calibration
     receipts (100/68 split, 0/35 ESA-cleaned EclipsingSpectroSB2, 11/27 unconditional >3sigma
     miscoverage, 1.64% look-elsewhere permutation rate) + EB manuscript 64-hex SHA-256 parity,
     synced 142-table 97/20/16/7/2 ESA ledger, live ESA TAP schema receipt, Wave 9A receipt,
     and Wave 9B TIC 134100174 Stage 2 rebuild.
  7. Gaia DR4 142-header audit, Wave 10A, Wave 10B, and archive hygiene checks:
     (a) dr4_client_sanitize.py self-tests + exact 6,076-field classification across ALL 142/142
         raw Gaia DR4 VOParquet XML headers (6,030 UNREVIEWED, 2 OBMT_NS,
         1 CANDIDATE_OBMT_UNCONFIRMED, 36 OK, 3 QUARANTINE, 4 NO_ORIGIN), all 17/17 figure
         inputs, and full 64-hex SHA-256 parity across all 16 Gaia DR4 audit artifacts (plus
         duplicate-directory parity);
     (b) Wave 10A TIC 134100174 photodynamical defense (p3c hard f3>=0 M0/M2 replay receipts +
         80/80 Sec 10 concealment) and TIC 34040424 (14/14 Skydex PR #2974 files, s6b LD fit,
         s6c M3_pro_cross_lt90 fit + full 64-hex SHA-256 parity);
     (c) Wave 10B HIP 11526 (7/7 Skydex PR #2975 files, step6 multi-branch & VIM receipts +
         full 64-hex SHA-256 parity, step6a anti-scoop zero hits);
     (d) Archived review files present (4/4), PACKET_06 duplicate byte-parity, and LICENSE /
         CITATION.cff attribution & dual-license metadata checks.
"""
from __future__ import annotations

import sys

sys.dont_write_bytecode = True

import hashlib
import json
import math
import os
import re
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

BASE = Path(__file__).resolve().parent

MANIFEST_EXEMPT_FILES = frozenset(
    {
        "MANIFEST_SHA256.txt",
        "target_packets/MANIFEST_SHA256.txt",
    }
)

REQUIRED_ESA_SHARDS = (
    "BhTwoBodyOrbit.parquet",
    "NssMultipleOrbits_000_001_001.parquet",
    "NssTwoBodyOrbitSupp_000_001_001.parquet",
    "RvsTwoBodyOrbit_000_001_001.parquet",
)

PR8_REPRODUCE_FILES = (
    "code/agy_alpha/infra/datalink_fetch.py",
    "data/schemas/dza_healpix_tiles.csv",
    "code/wave10/tess_precessing_triples_survey/s6a_fetch_tic34040424_tpfs_and_dr4.py",
    "code/wave10/tess_precessing_triples_survey/s6b_tic34040424_tpf_and_eclipses.py",
    "code/wave10/tess_precessing_triples_survey/s6c_tic34040424_photodyn_fit.py",
    "code/wave10/tess_precessing_triples_survey/s6c_global_polish.py",
    "code/wave10/tess_precessing_triples_survey/s6d_make_tic34040424_and_pr8_figures.py",
    "code/wave10/tess_precessing_triples_survey/tess_lcs/tic_34040424_spoc2min_homogeneous.parquet",
    "code/wave10/tess_precessing_triples_survey/gaia_2am_TIC_34040424.parquet",
    "code/wave10/tess_precessing_triples_survey/s4c_homogeneous_spoc2min_receipt.json",
    "code/wave10/tess_precessing_triples_survey/tic34040424_package/s6a_fetch_receipt.json",
    "code/wave10/tess_precessing_triples_survey/tic34040424_package/s6b_tpf_and_ld_eclipses.json",
    "code/wave10/tess_precessing_triples_survey/tic34040424_package/s6c_photodyn_fit.json",
    "code/wave10/tess_precessing_triples_survey/tic34040424_package/tic34040424_photodyn_curves.npz",
)

PR9_REPRODUCE_FILES = (
    "code/wave10/redteam_10B/rt10b_3_independent_orbits_and_resolved_window.py",
    "code/wave10/track10B_dark_tertiaries/step6_hip11526_dual_audit_rebuild.py",
    "code/wave10/track10B_dark_tertiaries/step6a_bd29_419_antiscoop_and_galex.py",
    "code/wave10/track10B_dark_tertiaries/step7_rebuild_wave10b_plots.py",
    "code/wave10/track10B_dark_tertiaries/cache/step6_hip11526_dual_audit_rebuild.json",
    "code/wave10/track10B_dark_tertiaries/cache/step6a_bd29_419_antiscoop_and_galex.json",
    "outputs/publication/hip11526_ao_package/HIP11526_2027_OBSERVING_BRIEF.md",
)

ARXIV_17_FIGURE_INPUTS = (
    "outputs/data_release/esa_bug_evidence/targets_catalog.parquet",
    "outputs/data_release/esa_bug_evidence/raw_epoch_rv.parquet",
    "outputs/data_release/esa_bug_evidence/gate4_empirical_results.json",
    "outputs/data_release/esa_bug_evidence/raw_epoch_astrometry.parquet",
    "outputs/data_release/esa_bug_evidence/astrom_targets_catalog.parquet",
    "code/wave6/trackD/empirical_verification_part2.json",
    "code/wave6/trackD/esa_tap_bright_and_rpo.json",
    "code/wave6/trackD/pv_and_dr3_dr4_scale_audit.json",
    "code/wave6/trackD/allsky_bright_dr3_dr4_patch.json",
    "code/wave6/trackD/cache/RvConstrainedSingleSystems.parquet",
    "code/wave6/trackD/cache/vari_microlensing_all_1360.parquet",
    "code/wave6/trackD/cache/dr3_dr4_bright_allsky_clean.parquet",
    "code/wave6/trackD/cache/dr3_dr4_g13_14_allsky_clean.parquet",
    "code/wave6/trackD/cache/dr3_dr4_clean_matched.parquet",
    "code/wave8/track8A/cache/hgca_dr4_master.parquet",
    "outputs/publication/arxiv_gaia_dr4_audit/pass5_phase_cdf.json",
    "outputs/publication/arxiv_gaia_dr4_audit/pass5_receipts.json",
)

ARXIV_SHA256_EXACT = {
    "manuscript_arxiv_astro_ph_IM/main.tex": "1a75b4dd064d2b25f0c2754164ce7422a9f3068799e693c004995b592bb5fcac",
    "manuscript_arxiv_astro_ph_IM/ARXIV_SUBMISSION_METADATA.txt": "b456e211ee6fa8055d09088b5ab69619be1d5ba29b803fcd0f01b75e36ca63e9",
    "manuscript_arxiv_astro_ph_IM/Gaia_DR4_Archive_Audit_Preview.pdf": "99c849e9f0724034573417e6f7557740ef9b64b8b94d4096f1f009ab1d5794a7",
    "manuscript_arxiv_astro_ph_IM/arxiv_gaia_dr4_audit_submit.tar.gz": "f5961460643c1dfb85c71fc34a0dae913296a7fa90ad81fd135983ed3b2f67f2",
    "manuscript_arxiv_astro_ph_IM/build_arxiv_figures.py": "1f432b8c36c3e780bd74fd95e4b5421510b6d14ce0247c26881c2f7abe9ff6f9",
    "manuscript_arxiv_astro_ph_IM/fig1_tperi_proof.pdf": "a5ead16e639cfc5fb668471f7ca55c2ec492bcd562b7684df004d797bcf146b0",
    "manuscript_arxiv_astro_ph_IM/fig2_bh1_and_phase_cdf.pdf": "fab7de5611a368a403bbf51fd3b519059f010fea4f1bd1a045b13bae5a1c5d05",
    "manuscript_arxiv_astro_ph_IM/fig3_archive_defects_overview.pdf": "ec81960a53af6f23bf3b77d349e49cdfbefc23fadc3277b22d0c9e32ba370fd5",
    "manuscript_arxiv_astro_ph_IM/fig4_dr3_dr4_scale_shifts.pdf": "bd2678865b5966bbb42893ca7d0f97975f3d04228bb6f3735057a94b01e90d11",
    "manuscript_arxiv_astro_ph_IM/fig5_g13_ecliptic_and_hgca.pdf": "a2d56efa5a38a7ae5d82ccd20b3c86874dc95f7eb4f4d496f6954e525812ea7c",
    "manuscript_arxiv_astro_ph_IM/dr4_metadata_rules.json": "86cf555ac32a64b97f9fc82e60c1cf0851dc53dad7f1f74e9aa991b01db9b432",
    "manuscript_arxiv_astro_ph_IM/dr4_metadata_rules.schema.json": "f4d48bd3b0c3cd61a96293d2564071fb976b6d93e331416f4c529d40138f7403",
    "manuscript_arxiv_astro_ph_IM/dr4_client_sanitize.py": "ab65330efc9ed0731ee121c50db4ec7dc997773e1ae5395bbe5c54c37821b2f3",
    "manuscript_arxiv_astro_ph_IM/pass5_phase_cdf.json": "a91a9c9f3634652d62cd18239ceb886fe66082659a2a61590d3fd7e9a1999e43",
    "manuscript_arxiv_astro_ph_IM/pass5_ipd_percentiles.json": "c344d48ccce469fc6d041aad33e82c2c104d258cecba3474146e8d6400c9f303",
    "manuscript_arxiv_astro_ph_IM/pass5_receipts.json": "0f2ea7c8dfed587fc8f438b8611e9be1c754a75b6063c3826cb571b0714c7e3e",
}

EB_SHA256_EXACT = {
    "manuscript_rnaas_eb_mass_ratio/main.tex": "b52df4750fb401bd56369052d3030ea9cdd11ee1ad0f343d4939c2bd20ef2a29",
    "manuscript_rnaas_eb_mass_ratio/fig1_eb_mass_ratio_calibration.pdf": "0308ae9bcebddefd4e891d493ba2017531ec2645ba8be7a99af20a8e7cb31df7",
    "manuscript_rnaas_eb_mass_ratio/rnaas_gaia_dr4_eb_mass_ratio_submit.tar.gz": "ac72795eaa6dc0ff4d0fb0dc5985ff09bad4fce6fc38f3c9270df4d4bfc313a1",
    "wave9_eb_mass_ratio_reliability/step4_exclusion_aware_eb_calibration.py": "8a72f8dd2831bb6ffc6472c218edddc2568a21e0ff720eeac8053f464d7a0517",
    "wave9_eb_mass_ratio_reliability/step4_exclusion_aware_eb_calibration_receipt.json": "2d38df3a8ef8a0de72e97037d219a2853c5af18c722cb62391b20103baf3d40c",
}

HIP11526_RNAAS_SHA256_EXACT = {
    "manuscript_rnaas_hip11526/main.tex": "061c94b3e8e5b54dd438bb84fd4aeb54212258e97a108c7b2d8268c08b7a3977",
    "manuscript_rnaas_hip11526/build_rnaas_figure.py": "21387357b7b111211eeb77374bc400b9e08606721d6a3fd21f9bad3f49bbcace",
    "manuscript_rnaas_hip11526/fig1_hip11526_rnaas.pdf": "3abd27df2abc56c803aa3e62e35cbac0a6e5e9b59446c4c44ef5aa7a07c93757",
    "manuscript_rnaas_hip11526/HIP11526_TianXin_RNAAS_Preview.pdf": "93d093feb832600fe296b4e18d944dd9c594308d901a6206bf844e616a908397",
    "manuscript_rnaas_hip11526/rnaas_hip11526_submit.tar.gz": "8d7c76ffa6bf536ee4814edb232ddc351780a191ddd4dbe8ec27e8a0ed09808c",
    "outputs/publication/hip11526_ao_package/HIP11526_2027_OBSERVING_BRIEF.md": "fcd8105d0c66b2e85e5565bc2dca862ef2b28c9116c8a55e8d0621b2427efe4c",
}

HIP18880_RNAAS_F225W_SHA256_EXACT = {
    "manuscript_rnaas_hip18880/main.tex": "34568653396dd7524f1c380d2012afd8184c54e7c24c1d04d28e647c278d2002",
    "manuscript_rnaas_hip18880/build_rnaas_figure.py": "59c9f19bed36cba80a2cd99fac06ee04977e32638fef25a5b8ae2aefab80d8d3",
    "manuscript_rnaas_hip18880/fig1_hip18880_rnaas.pdf": "46ddeac305b5731244edc879e77c28e697a3b810ea9efd298ae6b77cb36a60a8",
    "manuscript_rnaas_hip18880/HIP18880_RNAAS_Preview.pdf": "757f1705f90344d5ec9324c787401ae382d8e87a2b4d065c24ec8c705ab3a977",
    "manuscript_rnaas_hip18880/rnaas_hip18880_submit.tar.gz": "a97e90b162b803dd8a8fb13090ad226038c2bf2fc5bd191fb509567200a30dda",
    "code/wave8/redteam_8A/verify_hst_wfc3_f225w_contrast.py": "bd2605cf1cc20fddc496afe190ad336aa8c94a3d32ecc33a288bd255593e0785",
    "outputs/wave8/track8A_hip18880_wide_bh/hst_wfc3_f225w_contrast_verification.json": "38cb1500f59f4a28472e0e8c71af9c1b7d63f8aa495742240e74d97c0f2f41e5",
}

TIC134100174_ARXIV_SHA256_EXACT = {
    "manuscript_letter_tic134100174/main.tex": "2e364b2cfc92e9daed7d1a329132d2a29203891b48b487d90a6d3abc456b60a3",
    "manuscript_letter_tic134100174/TIC134100174_arXiv_Preprint_Preview.pdf": "0805c9b16b8f9097de8ac47c7e885653c8a3f9d133499465a522ea44c2d3c66b",
    "manuscript_letter_tic134100174/letter_tic134100174_arxiv_submit.tar.gz": "93cb514b0568be1b0d5fa427b929b29aeff0a34df5f199ea62c68a3669fa6eea",
}

TIC34040424_OJAP_SHA256_EXACT = {
    "manuscript_ojap_tic34040424/main.tex": "bd606d6d4a828af94c5c218ffa38bd713c60be8c4d02ed1382159ac6be8eb559",
    "manuscript_ojap_tic34040424/ARXIV_OJAP_METADATA.txt": "6a523ba8face600256a90a36c7e48edb059b9c99e781b609a13ea38f6d073cf2",
    "manuscript_ojap_tic34040424/ARXIV_ABSTRACT_ONLY.txt": "fd388abb0331326225a1635650269abb5f13e2f318e21b96e8b39d31cbbd488c",
    "manuscript_ojap_tic34040424/build_paper_figures.py": "19c1dc48edd826de6e7aba636dceae386088a13303cccc89a216261c0589d0f2",
    "manuscript_ojap_tic34040424/fig1_tess_eclipses_and_tpf.pdf": "fb11cf2bacda09e058a2b7fcf98c5e812f06d21ec76275f2e9386d690add98c9",
    "manuscript_ojap_tic34040424/fig2_imaging_cutouts_and_contrast.pdf": "d125ba867283d6bc5aebcc044cc37d4cbf54612dca1c89c72a0991addd7c5cc7",
    "manuscript_ojap_tic34040424/fig3_harps_nirps_rv_and_spectra.pdf": "210b0948afab36ae5116080ee01a1b34478b9d8d259018b3d89398d83194cca3",
    "manuscript_ojap_tic34040424/fig4_19yr_photodyn_and_turnoff.pdf": "571bff4fdb53c24e174c886517fa12a00b6bc8e7aa1458d94a6efa2008560546",
    "manuscript_ojap_tic34040424/fig5_survey_context.pdf": "70fad1dc612f029624f06085d9a5ce2115ac0b5703a1888d04a7310f1954e768",
    "manuscript_ojap_tic34040424/TIC34040424_OJAp_Preview.pdf": "c40500cd4aa1299e0f6c0b7e77e3f4cdffa0026722dbe7d75f4d89f139f4cac4",
    "manuscript_ojap_tic34040424/paper_tic34040424_submit.tar.gz": "e452e7d012629738f3103b2b6a11db17d77b6471177281731adb3d027872c5e9",
    "code/wave10/tess_precessing_triples_survey/s6c_reconverge_rtol1e12.py": "f75ed8a5b7529c13e32fec136f448e055d72eeb313f0d6a22c52f271420ff937",
    "code/wave10/tess_precessing_triples_survey/tic34040424_package/s6c_photodyn_converged_rtol1e12.json": "4e9c5780fd0e2b42399f6b6ceee8fa489d7cab425a7e1d104da89335c014bdb2",
    "code/wave10/tess_precessing_triples_survey/tic34040424_package/tic34040424_photodyn_curves_rtol1e12.npz": "27c5e094c85e2a871dcdc094927c56f09280aa4ca9a1f7e7eff56588fd042042",
}

HEX64_RE = re.compile(r"^[0-9a-fA-F]{64}$")


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def solve_kepler(M, e):
    Mw = np.arctan2(np.sin(M), np.cos(M))
    E = np.where(e < 0.8, Mw + e * np.sin(Mw), np.where(Mw >= 0, np.pi * 0.9, -np.pi * 0.9))
    for _ in range(12):
        f = E - e * np.sin(E) - Mw
        fp = np.maximum(1.0 - e * np.cos(E), 1e-12)
        E = E - f / fp
    return E


def require_file(rel_path: str) -> Path | None:
    p = BASE / rel_path
    if p.is_symlink() or not p.is_file():
        print(f"  [FAIL] Missing or non-regular required file: {rel_path}")
        return None
    return p


def require_json(rel_path: str):
    p = require_file(rel_path)
    if p is None:
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))
    except Exception as exc:
        print(f"  [FAIL] Could not parse JSON {rel_path}: {exc}")
        return None


def enumerate_release_files(base: Path) -> tuple[set[str], list[str]]:
    """Enumerate all non-exempt regular files and detect any symlinks in the release tree."""
    disk_files: set[str] = set()
    symlinks: list[str] = []
    for root_str, dirnames, filenames in os.walk(base, followlinks=False):
        root_p = Path(root_str)
        # Skip .git directory cleanly when verifying inside a git checkout
        if ".git" in dirnames:
            dirnames.remove(".git")
        kept_dirs: list[str] = []
        for d in sorted(dirnames):
            dp = root_p / d
            if dp.is_symlink():
                symlinks.append(dp.relative_to(base).as_posix())
            else:
                kept_dirs.append(d)
        dirnames[:] = kept_dirs
        for fname in sorted(filenames):
            fp = root_p / fname
            rel = fp.relative_to(base).as_posix()
            if fp.is_symlink():
                symlinks.append(rel)
                continue
            if rel in MANIFEST_EXEMPT_FILES:
                continue
            if fp.is_file():
                disk_files.add(rel)
    return disk_files, symlinks


def main() -> None:
    print("=== GAIA DR4 PUBLICATION DATA RELEASE (v1.6.0) — 100% OFFLINE FAIL-CLOSED VERIFICATION ===")
    ok = True

    # -------------------------------------------------------------------------
    # [1/7] MANIFEST_SHA256.txt (EXACT BIDIRECTIONAL INVENTORY EQUALITY)
    # -------------------------------------------------------------------------
    man = require_file("MANIFEST_SHA256.txt")
    if man is None:
        print("[1/7] MANIFEST_SHA256.txt: FAIL (manifest missing)")
        ok = False
    else:
        disk_files, symlinks = enumerate_release_files(BASE)
        raw_lines = [l.strip() for l in man.read_text(encoding="utf-8").splitlines() if l.strip()]
        if symlinks:
            print(f"  [FAIL] Symlinks detected in release tree ({len(symlinks)}): {symlinks[:10]}")
        if not raw_lines:
            print("[1/7] MANIFEST_SHA256.txt: FAIL (manifest is empty)")
            ok = False
        else:
            n_ok = 0
            seen_rel: set[str] = set()
            man_ok = len(symlinks) == 0
            for lineno, line in enumerate(raw_lines, 1):
                parts = line.split(None, 1)
                if len(parts) != 2 or not HEX64_RE.match(parts[0]):
                    print(f"  [FAIL] Malformed manifest line {lineno}: {line!r}")
                    man_ok = False
                    continue
                expected, rel = parts[0].lower(), parts[1].lstrip("*")
                rel_path_obj = Path(rel)
                if rel.startswith("/") or ".." in rel_path_obj.parts:
                    print(f"  [FAIL] Unsafe manifest path on line {lineno}: {rel!r}")
                    man_ok = False
                    continue
                if rel in MANIFEST_EXEMPT_FILES:
                    print(f"  [FAIL] Exempt manifest file must not appear in MANIFEST_SHA256.txt: {rel}")
                    man_ok = False
                    continue
                if rel in seen_rel:
                    print(f"  [FAIL] Duplicate manifest entry: {rel}")
                    man_ok = False
                    continue
                seen_rel.add(rel)
                fp = BASE / rel
                if fp.is_symlink() or not fp.is_file():
                    print(f"  [FAIL] Missing or non-regular file listed in manifest: {rel}")
                    man_ok = False
                    continue
                got = sha256_file(fp)
                if got != expected:
                    print(f"  [FAIL] SHA-256 mismatch on {rel}: {got} != {expected}")
                    man_ok = False
                else:
                    n_ok += 1

            unlisted = sorted(disk_files - seen_rel)
            missing_on_disk = sorted(seen_rel - disk_files)
            if unlisted:
                print(f"  [FAIL] Unlisted files on disk not covered by MANIFEST_SHA256.txt ({len(unlisted)}): {unlisted[:15]}")
                man_ok = False
            if missing_on_disk:
                print(f"  [FAIL] Manifest files missing on disk ({len(missing_on_disk)}): {missing_on_disk[:15]}")
                man_ok = False

            exact_inv = (seen_rel == disk_files) and (n_ok == len(raw_lines)) and (len(symlinks) == 0)
            print(
                f"[1/7] MANIFEST_SHA256.txt: {n_ok}/{len(raw_lines)} files verified bit-for-bit "
                f"(disk={len(disk_files)}, unlisted={len(unlisted)}, missing={len(missing_on_disk)}, "
                f"symlinks={len(symlinks)}, exact_inventory={exact_inv})."
            )
            ok = ok and man_ok and exact_inv

    # -------------------------------------------------------------------------
    # [2/7] All 4 Required Official ESA CDN77 Parquet Shards (FAIL-CLOSED)
    # -------------------------------------------------------------------------
    shard_dir = BASE / "esa_bug_evidence" / "esa_official_shards"
    print(f"[2/7] Official ESA VOParquet Shards ({len(REQUIRED_ESA_SHARDS)} required shards):")
    shards_ok = True
    for fname in REQUIRED_ESA_SHARDS:
        sp = shard_dir / fname
        if sp.is_symlink() or not sp.is_file():
            print(f"  [FAIL] Missing required ESA shard: esa_bug_evidence/esa_official_shards/{fname}")
            shards_ok = False
            continue
        pf = pq.ParquetFile(sp)
        meta = pf.schema_arrow.metadata or {}
        xml = meta.get(b"IVOA.VOTable-Parquet.content", b"").decode("utf-8", errors="replace")
        has_2455 = 'timeorigin="2455197.5"' in xml
        has_tp_ref = bool(re.search(r'name="t_periastron"[^>]*ref="ref_JD_BARYCENTRIC"', xml, re.S))
        extra = ""
        row_ok = has_2455 and has_tp_ref
        if "NssMultipleOrbits" in fname:
            has_kms = bool(re.search(r'name="arg_periastron2"[^>]*unit="km\.s\*\*-1"', xml, re.S))
            extra = f" | arg_periastron2_km_s={has_kms}"
            row_ok = row_ok and has_kms
        if "NssTwoBodyOrbitSupp" in fname:
            et_m = re.search(r'<FIELD[^>]*name="eclipse_time_primary"[^>]*>', xml, re.S)
            has_et_noref = bool(et_m and "ref=" not in et_m.group(0))
            extra = f" | eclipse_time_missing_ref={has_et_noref}"
            row_ok = row_ok and has_et_noref
        shards_ok = shards_ok and row_ok
        print(f"  - {fname}: timeorigin_2455197.5={has_2455}, t_periastron_ref_J2010={has_tp_ref}{extra}")
    ok = ok and shards_ok

    # -------------------------------------------------------------------------
    # [3/7] Offline 14-Orbit Zero-Free-Parameter Keplerian RV Phase-Proof
    # -------------------------------------------------------------------------
    cat_p = require_file("esa_bug_evidence/targets_catalog.parquet")
    rvs_p = require_file("esa_bug_evidence/raw_epoch_rv.parquet")
    if cat_p is None or rvs_p is None:
        print("[3/7] Offline 14-Orbit RV Proof: FAIL (missing catalog/RV parquet)")
        ok = False
    else:
        cat = pd.read_parquet(cat_p)
        rvs = pd.read_parquet(rvs_p)
        chi2_a_tot, chi2_b_tot, n_rv_tot, n_win = 0.0, 0.0, 0, 0
        for _, row in cat.iterrows():
            sid = int(row["source_id"])
            sub = rvs[
                (rvs["source_id"] == sid)
                & (rvs["rv_validity_flag"] == True)  # noqa: E712
                & (rvs["rv_outlier_probability"].fillna(0.0) < 0.25)
            ]
            t_obs = sub["obs_time_rv"].values.astype(float)
            v_obs = sub["radial_velocity"].values.astype(float)
            ve = sub["radial_velocity_error"].values.astype(float)
            P = float(row["period"])
            e = float(row["eccentricity"])
            om = math.radians(float(row["arg_periastron"]))
            K1 = float(row["semi_amplitude_primary"])
            gam = float(row["center_of_mass_velocity"])
            tp = float(row["t_periastron"])
            has_2 = pd.notna(row.get("period2")) and float(row.get("period2") or 0) > 0

            def pred(shift: float):
                E = solve_kepler(2 * np.pi * (t_obs - (tp + shift)) / P, e)
                nu = 2 * np.arctan2(math.sqrt((1 + e) / (1 - e)) * np.sin(0.5 * E), np.cos(0.5 * E))
                v = gam + K1 * (np.cos(nu + om) + e * math.cos(om))
                if has_2:
                    P2 = float(row["period2"])
                    e2 = float(row["eccentricity2"])
                    om2 = math.radians(float(row["arg_periastron2"]))
                    K2 = float(row["semi_amplitude_primary2"])
                    tp2 = float(row["t_periastron2"])
                    E2 = solve_kepler(2 * np.pi * (t_obs - (tp2 + shift)) / P2, e2)
                    nu2 = 2 * np.arctan2(math.sqrt((1 + e2) / (1 - e2)) * np.sin(0.5 * E2), np.cos(0.5 * E2))
                    v = v + K2 * (np.cos(nu2 + om2) + e2 * math.cos(om2))
                return v

            ca = float(np.sum(((v_obs - pred(0.0)) / ve) ** 2))
            cb = float(np.sum(((v_obs - pred(2739.375)) / ve) ** 2))
            chi2_a_tot += ca
            chi2_b_tot += cb
            n_rv_tot += len(sub)
            n_win += int(cb < ca)
        dchi2 = chi2_a_tot - chi2_b_tot
        rv_ok = (len(cat) == 14) and (n_rv_tot == 531) and (n_win == 14) and (dchi2 > 3_160_000.0) and (chi2_b_tot < 950.0)
        print(
            f"[3/7] Offline 14-Orbit Zero-Free-Param RV Proof ({n_rv_tot} RVs): "
            f"chi2_XML={chi2_a_tot:,.2f} -> chi2_J2017.5={chi2_b_tot:,.2f} "
            f"(Delta_chi2=+{dchi2:,.2f}, {n_win}/{len(cat)} unanimous, pass={rv_ok})"
        )
        ok = ok and rv_ok

    # -------------------------------------------------------------------------
    # [4/7] Unified Exclusion Firewall (STRICT dtype=str -> exact int64)
    # -------------------------------------------------------------------------
    fw_p = require_file("firewall/known_compact_objects.csv")
    if fw_p is None:
        print("[4/7] Firewall: FAIL (missing known_compact_objects.csv)")
        ok = False
    else:
        fw = pd.read_csv(fw_p, dtype=str, keep_default_na=False)
        ids: set[int] = set()
        for col in ("dr4_source_id", "dr3_source_id"):
            if col in fw.columns:
                for val in fw[col]:
                    v = val.strip()
                    if v.isdigit():
                        ids.add(int(v))
        pos_ctrl = 2077614911039516928 in ids
        pos_ctrl_hip83714 = 4571810378118789760 in ids
        c1 = 472003196296355712 not in ids
        c2 = 5788346533133183744 not in ids
        c3 = 1398283438516900096 not in ids
        c_hip11526 = 131473694870545152 not in ids
        exact_id_count_ok = len(ids) == 23495
        fw_ok = exact_id_count_ok and pos_ctrl and pos_ctrl_hip83714 and c1 and c2 and c3 and c_hip11526
        print(
            f"[4/7] Firewall ({len(fw):,d} rows, {len(ids):,d} exact int64 IDs): "
            f"KIC 6448982={pos_ctrl} | HIP 83714={pos_ctrl_hip83714} | "
            f"472003/578834/139828/HIP11526_clear={c1 and c2 and c3 and c_hip11526} | pass={fw_ok}"
        )
        ok = ok and fw_ok

    # -------------------------------------------------------------------------
    # [5/7] Wave 4 Patched Posterior Summaries (FAIL-CLOSED + tolerances)
    # -------------------------------------------------------------------------
    rf = require_json("posteriors_and_chains/clean_refit_summary_v2.json")
    all8 = require_json("posteriors_and_chains/all8_m2_sensitivity_matrix_v2.json")
    s57 = require_json("posteriors_and_chains/5788346533133183744_mcmc_summary.json")
    if rf is None or all8 is None or s57 is None:
        print("[5/7] Wave 4 Posterior Summaries: FAIL (missing or unparseable JSON)")
        ok = False
    else:
        try:
            r47 = rf["472003196296355712"]["physical_l_ge_0_zp"]
            r13 = rf["1398283438516900096"]["physical_l_ge_0_zp"]
            c47_ok = (
                abs(float(r47["P_d"][0]) - 2465.6614) < 1.0
                and abs(float(r47["m2_msun"][0]) - 1.9067) < 0.01
                and abs(float(r47["l_95"]) - 0.0352) < 0.002
                and abs(float(r47["l_trip_corr"]) - 0.03114) < 0.002
            )
            c13_ok = (
                abs(float(r13["P_d"][0]) - 2527.1566) < 1.0
                and abs(float(r13["e_95"]) - 0.0524) < 0.002
                and abs(float(r13["m2_msun"][0]) - 0.9612) < 0.01
                and abs(float(r13["l_95"]) - 0.0270) < 0.002
            )
            all8_map = {(int(r["source_id"]), str(r["prior"])): r for r in all8}
            c_all8_ok = (
                len(all8) == 21
                and abs(float(all8_map[(472003196296355712, "W4_Consensus_NonASPCAP")]["M2_med"]) - 1.903) < 0.01
                and abs(float(all8_map[(5788346533133183744, "DR4_masses_supp")]["M2_med"]) - 1.195) < 0.01
            )
            jd57 = s57["runs"]["joint_dark"]
            c57_ok = (
                int(s57["source_id"]) == 5788346533133183744
                and abs(float(jd57["P_d"][0]) - 2539.8425) < 1.0
                and abs(float(jd57["e"][0]) - 0.8468) < 0.002
                and abs(float(jd57["m2_msun"][0]) - 1.2107) < 0.01
                and abs(float(jd57["inc_deg"][0]) - 8.0461) < 0.1
            )
            post_ok = c47_ok and c13_ok and c_all8_ok and c57_ok
            print(f"[5/7] Wave 4 ZP+A_G Posterior Summaries (pass={post_ok}):")
            print(
                f"  - 472003196296355712: P={r47['P_d'][0]:.1f} d, M2={r47['m2_msun'][0]:.3f} Msun "
                f"(M1=1.50+/-0.25), l95={100*r47['l_95']:.2f}%, l_trip={100*r47['l_trip_corr']:.2f}% (ok={c47_ok})"
            )
            print(
                f"  - 1398283438516900096 (Pure N=45): P={r13['P_d'][0]:.1f} d, e95<{r13['e_95']:.4f}, "
                f"M2={r13['m2_msun'][0]:.3f} Msun, l95={100*r13['l_95']:.2f}% (ok={c13_ok})"
            )
            print(
                f"  - 5788346533133183744 (joint_dark): P={jd57['P_d'][0]:.1f} d, e={jd57['e'][0]:.4f}, "
                f"M2={jd57['m2_msun'][0]:.3f} Msun, inc={jd57['inc_deg'][0]:.2f} deg (ok={c57_ok}) | "
                f"all8_matrix(N={len(all8)})={c_all8_ok}"
            )
        except Exception as exc:
            print(f"  [FAIL] Posterior summary schema/tolerance error: {exc}")
            post_ok = False
        ok = ok and post_ok

    # -------------------------------------------------------------------------
    # [6/7] HIP 18880 Stored-Solution Replay + Wave 8A/9/Step-4 EB Receipts
    # -------------------------------------------------------------------------
    print("[6/7] HIP 18880 Stored-Solution Likelihood Replay & Program Receipts:")
    stage6_ok = True

    hip_dir = BASE / "wave8_discoveries" / "track8A_hip18880_wide_bh"
    rt7_j = require_json("wave8_discoveries/track8A_hip18880_wide_bh/rt7_verify_codex_hip18880.json")
    rt7_py = require_file("wave8_discoveries/track8A_hip18880_wide_bh/rt7_verify_codex_hip18880.py")
    if rt7_j is None or rt7_py is None:
        print("  - [FAIL] HIP 18880 likelihood replay skipped due to missing rt7 script/receipt")
        stage6_ok = False
    else:
        try:
            sys.path.insert(0, str(hip_dir))
            import rt7_verify_codex_hip18880 as rt7_mod

            ctx = rt7_mod.build_orbit_context()
            _, eval_zero = rt7_mod.make_exact_solver(ctx, use_cross_block=False)
            m_pub = rt7_j["A1_hgca_covariance"]["orbit_zero_M1_5p10"]
            c_eval, info_eval = eval_zero(
                m_pub["P"], m_pub["e"], math.radians(m_pub["w1_deg"]), m_pub["tp_yr"] - 2017.5,
                math.radians(m_pub["inc_deg"]), math.radians(m_pub["Om_deg"]),
                m_pub["M1"], m_pub["M2"], l_G=0.0, full=True,
            )
            n_al, n_rv = len(ctx["t_a"]), len(ctx["t_r"])
            chi2_match = abs(c_eval - float(m_pub["chi2_tot"])) < 0.05 and abs(c_eval - 98.8048) < 0.05 and n_al == 72 and n_rv == 39

            cor_1988_fall = [
                r for r in rt7_j["A3_coravel_and_2027_spread"]["coravel_joint_table"]
                if r["t_mid"] == 1988.0 and r["ordering"] == "falling"
            ][0]
            mf = cor_1988_fall["fit"]
            _, eval_cor88 = rt7_mod.make_exact_solver(ctx, use_cross_block=False, cor_cfg=(1988.0, -1.0))
            c_cor88 = eval_cor88(
                mf["P"], mf["e"], math.radians(mf["w1_deg"]), mf["tp_yr"] - 2017.5,
                math.radians(mf["inc_deg"]), math.radians(mf["Om_deg"]),
                mf["M1"], mf["M2"], l_G=0.0, full=False,
            )
            dchi2_cor88_replay = c_cor88 - c_eval
            r3_01_ok = (
                abs(cor_1988_fall["dchi2_vs_gaia"] - 0.89) < 0.05
                and abs(dchi2_cor88_replay - 0.8897) < 0.02
                and abs(cor_1988_fall["P"] - 33.4769) < 0.02
                and abs(cor_1988_fall["rv_2027p0"] - (-31.10)) < 0.05
            )
            r3_03_ok = (
                rt7_j["A5_tess_harvey_and_eclipses"]["eclipse_injection_recovery_S59"]["1000ppm"]["recovered"] == 6
                and rt7_j["A5_tess_harvey_and_eclipses"]["eclipse_injection_recovery_S59"]["500ppm"]["recovered"] == 2
            )
            r3_05_rows = rt7_j["A7_coeval_twins_and_hip97446"]["direct_xp_plus_true_luminous_coeval"]
            r3_05_ok = (
                len(r3_05_rows) == 6
                and [r["dchi2_tot"] for r in r3_05_rows] == [9.47, 2.21, 6.23, 4.24, 7.23, 4.5]
            )
            gb = rt7_j["A7_coeval_twins_and_hip97446"]["giant_plus_B_sb2_check"]
            r3_06_ok = (gb["n_zero_sb2"] == 26 and gb["n_total_ge20_rv"] == 27 and gb["n_sb9_zero_sb2"] == 9)

            hip_ok = chi2_match and r3_01_ok and r3_03_ok and r3_05_ok and r3_06_ok
            print(
                f"  - HIP 18880 likelihood replay ({n_al} AL, {n_rv} RV): "
                f"chi2={c_eval:.4f} (rchi2={c_eval/102:.2f}, AL_rms={info_eval['al_rms_uas']:.2f} uas, "
                f"RV_rms={info_eval['rv_rms_kms']:.3f} km/s, match={chi2_match})"
            )
            print(
                f"  - HIP 18880 Review #3 receipts: R3-01(dchi2={dchi2_cor88_replay:.4f})={r3_01_ok} | "
                f"R3-03={r3_03_ok} | R3-05={r3_05_ok} | R3-06={r3_06_ok}"
            )
            stage6_ok = stage6_ok and hip_ok
        except Exception as exc:
            print(f"  - [FAIL] HIP 18880 likelihood replay error: {exc}")
            stage6_ok = False

    f225 = require_json("outputs/wave8/track8A_hip18880_wide_bh/hst_wfc3_f225w_contrast_verification.json")
    if f225 is None:
        stage6_ok = False
    else:
        try:
            hl = f225["headline_ranges"]
            pref = hl["preferred_Av_1p23_to_1p61_Rv3p1"]
            hiav = hl["high_extinction_Av1p85_Rv2p8"]
            h18_sha_ok = all(
                require_file(rel) is not None and sha256_file(BASE / rel) == exact_sha
                for rel, exact_sha in HIP18880_RNAAS_F225W_SHA256_EXACT.items()
            )
            f225_ok = (
                abs(float(f225["pivot_wavelength_nm"]) - 237.21) < 0.05
                and pref["brightening_mag_range"] == [1.15, 2.797]
                and pref["giant_only_red_leak_gt400nm_pct_range"] == [33.38, 49.0]
                and pref["composite_red_leak_gt400nm_pct_range"] == [3.03, 12.58]
                and hiav["brightening_mag_range"] == [0.735, 1.272]
                and abs(float(hl["max_target_composite_e_per_s"]) - 11842.5) < 1.0
                and len(f225.get("cases", [])) == 5
                and len(f225.get("neighbor_hip18871_114arcsec", [])) == 3
                and h18_sha_ok
            )
            print(
                f"  - HIP 18880 RNAAS & HST/WFC3 F225W contrast receipt: pivot={f225['pivot_wavelength_nm']} nm, "
                f"pref_bright={pref['brightening_mag_range']} mag, hip18880_5sha={h18_sha_ok}, pass={f225_ok}"
            )
        except Exception as exc:
            print(f"  - [FAIL] HIP 18880 HST/WFC3 F225W receipt error: {exc}")
            f225_ok = False
        stage6_ok = stage6_ok and f225_ok

    l38 = require_json("wave8_discoveries/track8A_rescue_classIII_null/step9_all38_verified_ledger.json")
    if l38 is None:
        stage6_ok = False
    else:
        rows38 = l38.get("verified_38_star_ledger", [])
        l38_ok = (len(rows38) == 38) and all(r.get("dark_M2") is not None for r in rows38)
        print(f"  - Wave 8A-Rescue 38/38 low-mass ledger: n={len(rows38)}/38 modeled, pass={l38_ok}")
        stage6_ok = stage6_ok and l38_ok

    eb = require_json("wave9_eb_mass_ratio_reliability/step3_reworked_eb_calibration_receipt.json")
    eb4 = require_json("wave9_eb_mass_ratio_reliability/step4_exclusion_aware_eb_calibration_receipt.json")
    if eb is None or eb4 is None:
        stage6_ok = False
    else:
        try:
            arch = eb["archive_1p18M_decomposition"]
            bm = eb["stratified_benchmarks"]
            eb100_all = bm["eb100"]["overall"]
            eb100_dfm = bm["eb100"]["by_stratum"]["detached_fitted_Mass"]
            sb9_d68 = bm["sb9_hipparcos_disjoint68"]
            sb9_all = sb9_d68["overall"]
            sb9_dfm = sb9_d68["by_stratum"]["detached_fitted_Mass"]
            oc_split = sb9_d68["overcontact_depth_split"]
            essb2 = bm["essb2_vs_sb9"]
            oos_auc = float(eb["nested_predictive_models"]["oos_eb100_to_sb9_disjoint68"]["models"]["M1_qphot_only"]["test_auc"])
            eb3_ok = (
                int(arch["n_total"]) == 1182252
                and int(arch["by_architecture"]["unfitted_S1S2"]["n"]) == 103099
                and int(eb100_all["n"]) == 100 and int(eb100_all["fail_2x"]) == 35 and int(eb100_all["fail_10x"]) == 8
                and int(sb9_all["n"]) == 68 and int(sb9_all["fail_2x"]) == 16 and int(sb9_all["fail_10x"]) == 5
                and int(eb100_dfm["fail_2x"]) == 12 and int(eb100_dfm["n"]) == 27
                and int(sb9_dfm["fail_2x"]) == 7 and int(sb9_dfm["n"]) == 18
                and int(oc_split["deep_ge_0p35"]["fail_2x"]) == 0 and int(oc_split["deep_ge_0p35"]["n"]) == 18
                and int(oc_split["shallow_lt_0p35"]["fail_2x"]) == 5 and int(oc_split["shallow_lt_0p35"]["n"]) == 11
                and int(essb2["fail_2x"]) == 0 and int(essb2["n"]) == 40
                and abs(oos_auc - 0.8089) < 0.002
            )

            ki = eb4["esa_known_issues_archives"]
            jc = eb4["essb2_joint_control_sample"]
            fm = eb4["folded_error_propagation_and_miscoverage"]
            lp = eb4["contact_like_depth_split_and_look_elsewhere"]["exact_look_elsewhere_permutation"]
            eb4_ok = (
                int(ki["excluded_unique_count"]) == 560
                and int(ki["swap_unique_count"]) == 686
                and int(ki["archive_429_essb2_excluded"]) == 24
                and int(ki["archive_429_essb2_swapped"]) == 104
                and int(jc["raw_40"]["n"]) == 40 and int(jc["raw_40"]["fail_2x"]) == 0
                and int(jc["cleaned_35"]["n"]) == 35 and int(jc["cleaned_35"]["fail_2x"]) == 0
                and int(jc["strict_unflagged_28"]["n"]) == 28 and int(jc["strict_unflagged_28"]["fail_2x"]) == 0
                and int(fm["eb100_fitted_detached_all_n"]) == 27
                and int(fm["eb100_fitted_detached_unconditional_gt3sig"]) == 11
                and abs(float(fm["eb100_fitted_detached_fail_folded_median"]) - 5.241923) < 0.01
                and abs(float(fm["eb100_fitted_all_fail_folded_median"]) - 14.628594) < 0.01
                and int(lp["total_placements"]) == 118755
                and int(lp["n_placements_hitting"]) == 1950
                and abs(float(lp["look_elsewhere_pct"]) - 1.642036) < 0.01
            )
            eb_sha_ok = all(
                require_file(rel) is not None and sha256_file(BASE / rel) == exact_sha
                for rel, exact_sha in EB_SHA256_EXACT.items()
            )
            eb_ok = eb3_ok and eb4_ok and eb_sha_ok
            print(
                f"  - Wave 9C & Step-4 Exclusion-Aware EB Calibration: EB100={eb100_all['fail_2x']}/{eb100_all['n']}, "
                f"SB9_disjoint={sb9_all['fail_2x']}/{sb9_all['n']}, ESSB2_clean=0/{jc['cleaned_35']['n']}, "
                f"perm={lp['look_elsewhere_pct']:.2f}%, OOS_AUC={oos_auc:.3f}, eb_5sha={eb_sha_ok}, pass={eb_ok}"
            )
        except Exception as exc:
            print(f"  - [FAIL] Wave 9C/Step-4 EB calibration receipt error: {exc}")
            eb_ok = False
        stage6_ok = stage6_ok and eb_ok

    ledger_p = require_file("wave6_discoveries/track6D_142table_archive_audit/archive_142_tables_audit.csv")
    if ledger_p is None:
        stage6_ok = False
    else:
        try:
            df_142 = pd.read_csv(ledger_p)
            vc = df_142["audit_status"].value_counts().to_dict()
            expected_vc = {
                "CHECKS_PASSED": 97,
                "ADVISORY_TIMESYS_OR_UCD_NIT": 20,
                "CONFIRMED_NEW_DEFECT": 16,
                "WAVE4_KNOWN_ORBITAL_DEFECT": 7,
                "ESA_KNOWN_ISSUE_REPRODUCED": 2,
            }
            esa142_ok = (len(df_142) == 142) and (vc == expected_vc)
            print(f"  - Synced 142-table ESA ledger: rows={len(df_142)}, pass={esa142_ok}")
        except Exception as exc:
            print(f"  - [FAIL] 142-table ESA ledger error: {exc}")
            esa142_ok = False
        stage6_ok = stage6_ok and esa142_ok

    e1 = require_json("manuscript_arxiv_astro_ph_IM/codex_archive_upgrades_receipt.json")
    if e1 is None:
        stage6_ok = False
    else:
        try:
            ml = e1["result_E1_microlensing_exact_identity"]
            e1_ok = (
                int(ml["n_total"]) == 1360
                and int(ml["n_finite_level0"]) == 1360
                and abs(float(ml["level0_diff_median_d"]) - 5197.5) < 1e-9
                and float(ml["level0_max_abs_residual_d"]) < 1e-9
            )
            print(f"  - Archive upgrades receipt (E1 microlensing): {ml['n_finite_level0']}/{ml['n_total']} rows, pass={e1_ok}")
        except Exception as exc:
            print(f"  - [FAIL] Archive upgrades receipt error: {exc}")
            e1_ok = False
        stage6_ok = stage6_ok and e1_ok

    tap = require_json("manuscript_arxiv_astro_ph_IM/live_esa_tap_schema_receipt.json")
    if tap is None:
        stage6_ok = False
    else:
        try:
            tbls = {row[0]: int(row[1]) for row in tap["tap_schema_tables_raw"]["data"]}
            cols = {(row[0], row[1]): (row[3], row[4]) for row in tap["tap_schema_columns_raw"]["data"]}
            tap_ok = (
                len(tbls) == 9
                and tbls.get("gaiadr4.ap_hot") == 13045699
                and len(cols) >= 35
                and cols.get(("gaiadr4.ap_hot", "av_esphs")) == ("mag", "phys.magField")
                and cols.get(("gaiadr4.nss_multiple_orbits", "arg_periastron2")) == ("km.s**-1", "src.orbital.periastron")
            )
            print(f"  - Live ESA TAP schema receipt: {len(tbls)} tables, {len(cols)} audited columns, pass={tap_ok}")
        except Exception as exc:
            print(f"  - [FAIL] Live ESA TAP schema receipt error: {exc}")
            tap_ok = False
        stage6_ok = stage6_ok and tap_ok

    w9a = require_json("wave9_discoveries/track9A_highmass_impostors/step5_dual_redteam_verified.json")
    if w9a is None:
        stage6_ok = False
    else:
        try:
            g58 = w9a["G5865"]
            g19 = w9a["G1970"]
            h54 = w9a["HIP54499"]
            h50 = w9a["HIP50576"]
            g19_lp = {round(float(row["l"]), 4): float(row["dchi2"]) for row in g19["l_profile"]}
            w9a_ok = (
                float(g58["free_l"]["l_val"]) > 0.05
                and float(g58["free_l"]["dchi2_vs_dark"]) < -10.0
                and float(g58["dark"]["M2"]) > 6.5
                and 960.0 < float(g19["dark"]["P_d"]) < 985.0
                and 2.5 < float(g19["dark"]["M2"]) < 2.9
                and g19_lp[0.1] > 8.0
                and g19_lp[0.15] > 25.0
                and float(h54["dark_m1_4p5"]["M2"]) > 2.5
                and float(h50["dark_m1_6p23"]["M2"]) > 3.5
                and "MIST_fix" in w9a
            )
            print(f"  - Wave 9A dual-redteam receipt: G5865/G1970/HIP54499/HIP50576 pass={w9a_ok}")
        except Exception as exc:
            print(f"  - [FAIL] Wave 9A receipt error: {exc}")
            w9a_ok = False
        stage6_ok = stage6_ok and w9a_ok

    w9b = require_json("wave9_discoveries/track9B_tic134100174_precessing_triple/t2_stage2_verified_rebuild.json")
    if w9b is None:
        stage6_ok = False
    else:
        try:
            s4 = w9b["star4_quadruple_dr4"]
            em = w9b["eclipse_modeling_stage2"]
            fnom = em["fit_nominal_integrated"]
            fnull = em["fit_null_no_evol_sec36"]
            inj = w9b["retrospective_injection_recovery"]
            w9b_ok = (
                str(w9b["source_id"]) == "5407740790666066816"
                and str(s4["star4_source_id"]) == "5407740756303394560"
                and abs(float(s4["sep_arcsec"]) - 58.286) < 0.05
                and int(fnom["n_pts"]) == 860
                and float(fnom["chi2_total_data"]) < 850.0
                and float(fnull["chi2_total_data"]) > 2000.0
                and 0.40 < float(fnom["didt_past90_degyr"]) < 0.50
                and 8.5 < float(fnom["sec63s"]["depth_ppt"]) < 10.0
                and isinstance(inj, dict) and len(inj) >= 8
            )
            print(f"  - Wave 9B TIC 134100174 Stage 2 rebuild: pass={w9b_ok}")
        except Exception as exc:
            print(f"  - [FAIL] Wave 9B receipt error: {exc}")
            w9b_ok = False
        stage6_ok = stage6_ok and w9b_ok

    ok = ok and stage6_ok

    # -------------------------------------------------------------------------
    # [7/7] Gaia DR4 Audit (142 Headers + Schema + Sanitizer), Wave 10A/10B, & Hygiene
    # -------------------------------------------------------------------------
    print("[7/7] Gaia DR4 142-Header Sanitizer, Wave 10A/10B & Metadata Verification:")
    stage7_ok = True

    # 7a. dr4_client_sanitize.py self-tests + 142-header 6,076-field audit + 17/17 inputs + full 64-hex SHA-256
    san_p = require_file("outputs/publication/arxiv_gaia_dr4_audit/dr4_client_sanitize.py")
    xml_dir = BASE / "code" / "wave6" / "trackD" / "xml_headers"
    if san_p is None or not xml_dir.is_dir():
        print("  - [FAIL] Missing outputs/publication/arxiv_gaia_dr4_audit/dr4_client_sanitize.py or code/wave6/trackD/xml_headers/")
        stage7_ok = False
    else:
        try:
            sys.path.insert(0, str(san_p.parent))
            import dr4_client_sanitize as dcs

            dcs._run_self_tests()
            xml_files = sorted(xml_dir.glob("*.xml"))
            ns = {"v": "http://www.ivoa.net/xml/VOTable/v1.3"}
            counts: Counter[str] = Counter()
            n_fields = 0
            for xf in xml_files:
                prod = xf.stem.split("__", 1)[-1]
                sres = dcs.sanitize_dr4_xml(xf.read_text(encoding="utf-8", errors="replace"), product=prod)
                if sres.status not in ("SANITIZED", "NO_RULE_FOR_PRODUCT"):
                    raise RuntimeError(f"Unexpected XML sanitize status for {xf.name}: {sres.status}")
                root = ET.fromstring(sres.xml)
                tbl_el = root.find(".//v:TABLE", ns)
                if tbl_el is None:
                    raise RuntimeError(f"Missing TABLE element in sanitized XML {xf.name}")
                tname = tbl_el.attrib.get("name", "")
                ts_map = {ts.attrib.get("ID"): ts.attrib for ts in root.findall(".//v:TIMESYS", ns)}
                for el in root.findall(".//v:FIELD", ns):
                    n_fields += 1
                    col = el.attrib.get("name", "")
                    ref = el.attrib.get("ref")
                    ts = ts_map.get(ref, {}) if ref else {}
                    res = dcs.convert_dr4_day_epoch(
                        tname,
                        col,
                        1.0,
                        release="gaiadr4",
                        interface="voparquet",
                        input_state="raw_catalog",
                        declared_unit=el.attrib.get("unit") or None,
                        declared_ref=ref,
                        declared_origin=ts.get("timeorigin"),
                        declared_timescale=ts.get("timescale"),
                        declared_refposition=ts.get("refposition"),
                    )
                    counts[res.status] += 1
            expected_counts = {
                "UNREVIEWED": 6030,
                "OBMT_NS": 2,
                "OK": 36,
                "QUARANTINE": 3,
                "NO_ORIGIN": 4,
                "CANDIDATE_OBMT_UNCONFIRMED": 1,
            }
            inputs_ok = all(require_file(rel) is not None for rel in ARXIV_17_FIGURE_INPUTS)
            sha_arxiv_ok = all(
                require_file(rel) is not None and sha256_file(BASE / rel) == exact_sha
                for rel, exact_sha in ARXIV_SHA256_EXACT.items()
            )
            # Confirm outputs/publication/arxiv_gaia_dr4_audit mirrors manuscript_arxiv_astro_ph_IM
            mirror_names = (
                "main.tex",
                "ARXIV_SUBMISSION_METADATA.txt",
                "Gaia_DR4_Archive_Audit_Preview.pdf",
                "build_arxiv_figures.py",
                "dr4_client_sanitize.py",
                "dr4_metadata_rules.json",
                "dr4_metadata_rules.schema.json",
            )
            mirror_ok = all(
                require_file(f"outputs/publication/arxiv_gaia_dr4_audit/{nm}") is not None
                and sha256_file(BASE / "outputs/publication/arxiv_gaia_dr4_audit" / nm)
                == sha256_file(BASE / "manuscript_arxiv_astro_ph_IM" / nm)
                for nm in mirror_names
            )
            no_stale_fig2 = (
                not (BASE / "manuscript_arxiv_astro_ph_IM" / "fig2_bh1_and_rvcombined.pdf").exists()
                and not (BASE / "outputs/publication/arxiv_gaia_dr4_audit/fig2_bh1_and_rvcombined.pdf").exists()
            )
            arxiv_ok = (
                (len(xml_files) == 142)
                and (n_fields == 6076)
                and (dict(counts) == expected_counts)
                and inputs_ok
                and sha_arxiv_ok
                and mirror_ok
                and no_stale_fig2
            )
            print(
                f"  - Gaia DR4 Audit & dr4_client_sanitize.py: {len(xml_files)}/142 XMLs, "
                f"{n_fields} fields ({dict(counts)}), 17_inputs={inputs_ok}, 16_full_sha={sha_arxiv_ok}, "
                f"mirror_parity={mirror_ok}, no_stale_fig2={no_stale_fig2}, pass={arxiv_ok}"
            )
        except Exception as exc:
            print(f"  - [FAIL] Gaia DR4 audit / dr4_client_sanitize verification error: {exc}")
            arxiv_ok = False
        stage7_ok = stage7_ok and arxiv_ok

    # 7b. Wave 10A (TIC 134100174 Photodynamical Defense + TIC 34040424 / Skydex PR #2974)
    pr8_ok = all(require_file(rel) is not None for rel in PR8_REPRODUCE_FILES)
    p3c = require_json("code/wave10/tic134100174_referee_prep/cache/p3c_calibrated_photodyn_rebuild.json")
    s6b = require_json("code/wave10/tess_precessing_triples_survey/tic34040424_package/s6b_tpf_and_ld_eclipses.json")
    s6c = require_json("code/wave10/tess_precessing_triples_survey/tic34040424_package/s6c_photodyn_fit.json")
    s6c_conv_rel = "code/wave10/tess_precessing_triples_survey/tic34040424_package/s6c_photodyn_converged_rtol1e12.json"
    s6c_conv_p = require_file(s6c_conv_rel)
    s6c_conv = require_json(s6c_conv_rel)
    if not pr8_ok or p3c is None or s6b is None or s6c is None or s6c_conv_p is None or s6c_conv is None:
        print(f"  - [FAIL] Wave 10A missing required files/receipts (pr8_14={pr8_ok})")
        stage7_ok = False
    else:
        try:
            mir = p3c["mirror_branch_audit_physical_f3_nonneg"]
            sec10 = p3c["oos_sec10_80draws_1e10"]
            p3c_ok = (
                abs(float(mir["M0_chi2_data_fixed_jit"]) - 149.571085) < 0.005
                and abs(float(mir["M2_f3_nonneg_chi2_data_fixed_jit"]) - 2298.283092) < 0.05
                and abs(float(mir["M2_two_stage_delta_neg2lnL"]) - 149.51066) < 0.05
                and abs(float(mir["M2_alternating_delta_neg2lnL"]) - 149.45380) < 0.05
                and int(sec10["n_fully_concealed_of_80"]) == 80
            )
            pdc = s6b["ld_primary_fits"]["pdc_free_ld"]
            s6b_ok = (
                float(s6b["ld_quadrature_max_err_ppm"]) <= 0.004
                and int(pdc["dof"]) == 4309
                and abs(float(pdc["red_chi2"]) - 0.9793) < 0.005
                and abs(float(pdc["k_R2_over_R1"]) - 0.29821) < 0.001
            )
            bf = s6c["best_fit"]
            s6c_sha_ok = (
                sha256_file(BASE / "code/wave10/tess_precessing_triples_survey/tic34040424_package/s6c_photodyn_fit.json")
                == "e2c5a47376f17fb470ecb3c83f4aacc79d234ecf7e8a8250400518bc73f69dc9"
                and sha256_file(BASE / "code/wave10/tess_precessing_triples_survey/tic34040424_package/tic34040424_photodyn_curves.npz")
                == "4cebe4f48db677b2484777bd9db0ead28254eec3f2c90dba39f2bfe5120ca95b"
            )
            s6c_ok = (
                s6c["best_branch"] == "M3_pro_cross_lt90"
                and abs(float(bf["chi2_data"]) - 86.7408) < 0.01
                and int(bf["dof_nominal"]) == 99
                and abs(float(bf["i_mut_deg"]) - 16.20) < 0.1
                and float(s6c["all_branch_comparison"]["M3_pro_nocross_gt90"]["chi2_data"]) > 500.0
                and s6c_sha_ok
            )
            tic134_arxiv_ok = all(
                require_file(rel) is not None and sha256_file(BASE / rel) == exact_sha
                for rel, exact_sha in TIC134100174_ARXIV_SHA256_EXACT.items()
            ) and not (BASE / "manuscript_letter_tic134100174" / "letter_tic134100174_submit.tar.gz").exists()
            tic34_ojap_ok = all(
                require_file(rel) is not None and sha256_file(BASE / rel) == exact_sha
                for rel, exact_sha in TIC34040424_OJAP_SHA256_EXACT.items()
            )
            s6c_conv_raw = s6c_conv_p.read_text(encoding="utf-8")
            m1_scan = s6c_conv.get("m1_profile_likelihood_scan", [])
            s6c_conv_chi2 = float(s6c_conv["best_fit"]["chi2_data"])
            s6c_conv_ok = (
                abs(s6c_conv_chi2 - 86.58847) < 1e-4
                and isinstance(m1_scan, list)
                and len(m1_scan) == 10
                and all(
                    isinstance(row.get("p_vec_float64"), list)
                    and len(row["p_vec_float64"]) == 16
                    and all(isinstance(v, (int, float)) and math.isfinite(float(v)) for v in row["p_vec_float64"])
                    for row in m1_scan
                )
                and ("iso_utc" not in s6c_conv_raw)
            )
            w10a_ok = pr8_ok and p3c_ok and s6b_ok and s6c_ok and tic134_arxiv_ok and tic34_ojap_ok and s6c_conv_ok
            print(
                f"  - Wave 10A (TIC 134100174 + TIC 34040424): 14/14_PR2974={pr8_ok}, p3c={p3c_ok}, "
                f"s6b={s6b_ok}, s6c(chi2={bf['chi2_data']:.2f}, full_sha={s6c_sha_ok})={s6c_ok}, "
                f"s6c_rtol1e12(chi2={s6c_conv_chi2:.5f}, scan={len(m1_scan)}x16)={s6c_conv_ok}, "
                f"tic134_arxiv_3sha={tic134_arxiv_ok}, tic34_ojap_11sha={tic34_ojap_ok}, pass={w10a_ok}"
            )
        except Exception as exc:
            print(f"  - [FAIL] Wave 10A receipt error: {exc}")
            w10a_ok = False
        stage7_ok = stage7_ok and w10a_ok

    # 7c. Wave 10B (HIP 11526 / Skydex PR #2975)
    pr9_ok = all(require_file(rel) is not None for rel in PR9_REPRODUCE_FILES)
    h6 = require_json("code/wave10/track10B_dark_tertiaries/cache/step6_hip11526_dual_audit_rebuild.json")
    h6a = require_json("code/wave10/track10B_dark_tertiaries/cache/step6a_bd29_419_antiscoop_and_galex.json")
    if not pr9_ok or h6 is None or h6a is None:
        print(f"  - [FAIL] Wave 10B missing required files/receipts (pr9_7={pr9_ok})")
        stage7_ok = False
    else:
        try:
            ptab = h6["profile_tabulated_M1_1.50"]
            pfin = h6["profile_finer_dr3_M1_1.50"]
            h6_sha_ok = (
                sha256_file(BASE / "code/wave10/track10B_dark_tertiaries/cache/step6_hip11526_dual_audit_rebuild.json")
                == "f8285799aace2f25f0d4812442a81b032989142d1bf1be87601b61f55629e38d"
            )
            h11_rnaas_sha_ok = all(
                require_file(rel) is not None and sha256_file(BASE / rel) == exact_sha
                for rel, exact_sha in HIP11526_RNAAS_SHA256_EXACT.items()
            )
            w10b_ok = (
                pr9_ok
                and str(h6["identity"]["gaia_dr4_source_id"]) == "131473694870545152"
                and abs(float(ptab["chi2_min"]) - 68.440) < 0.01
                and abs(float(ptab["M3_best_cont"]) - 2.1845) < 0.01
                and abs(float(ptab["M3_3sig_continuous"]) - 1.8678) < 0.002
                and abs(float(ptab["dchi2_at_145"]) - 64.246) < 0.05
                and abs(float(pfin["M3_3sig_continuous"]) - 1.8584) < 0.002
                and int(h6["vim_test"]["n_high_sn_vim"]) == 48
                and len(h6a["skydex_hits"]) == 0
                and h6_sha_ok
                and h11_rnaas_sha_ok
            )
            print(
                f"  - Wave 10B (HIP 11526): 7/7_PR2975={pr9_ok}, M3_3sig={ptab['M3_3sig_continuous']:.4f} Msun "
                f"(finer={pfin['M3_3sig_continuous']:.4f}), VIM_N={h6['vim_test']['n_high_sn_vim']}, "
                f"full_sha={h6_sha_ok}, rnaas_4sha={h11_rnaas_sha_ok}, pass={w10b_ok}"
            )
        except Exception as exc:
            print(f"  - [FAIL] Wave 10B receipt error: {exc}")
            w10b_ok = False
        stage7_ok = stage7_ok and w10b_ok

    # 7d. Measured Archive Metadata & Duplicate Parity Checks (factual scope only)
    review_files = (
        "peer_review/codex63_arxiv_final_signoff.md",
        "peer_review/codex63_arxiv_pass7_signoff.md",
        "peer_review/codex63_wave10A_final_signoff.md",
        "peer_review/codex63_hip11526_final_signoff.md",
    )
    reviews_present = all(
        (vp := require_file(vf)) is not None and len(vp.read_text(encoding="utf-8").strip()) > 0
        for vf in review_files
    )
    p6_a = require_file("target_packets/PACKET_06_HIP18880_HD25140_WideBH_Candidate.md")
    p6_b = require_file("wave8_discoveries/track8A_hip18880_wide_bh/PACKET_06_HIP18880_HD25140_WideBH_Candidate.md")
    packet6_parity = (p6_a is not None and p6_b is not None and sha256_file(p6_a) == sha256_file(p6_b))

    lic_p = require_file("LICENSE")
    cff_p = require_file("CITATION.cff")
    meta_ok = False
    if lic_p is not None and cff_p is not None:
        lic_txt = lic_p.read_text(encoding="utf-8")
        cff_txt = cff_p.read_text(encoding="utf-8")
        meta_ok = (
            "River Tamoor Baig" in lic_txt
            and "0009-0007-9272-9577" in lic_txt
            and "River Tamoor" in cff_txt
            and "0009-0007-9272-9577" in cff_txt
            and "CC-BY-4.0" in cff_txt
            and "MIT" in cff_txt
        )
    print(
        f"  - Archived review files present (4/4)={reviews_present} | "
        f"PACKET_06 duplicate parity={packet6_parity} | LICENSE/CITATION metadata={meta_ok}"
    )
    stage7_ok = stage7_ok and reviews_present and packet6_parity and meta_ok

    ok = ok and stage7_ok

    print("\nALL OFFLINE CHECKS PASSED!" if ok else "\nONE OR MORE CHECKS FAILED!")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
