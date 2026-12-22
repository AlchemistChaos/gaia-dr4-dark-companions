#!/usr/bin/env python3
"""Reusable Gaia DR4 raw epoch astrometry / RV / photometry fetcher.

Primary backend (fast, free, live):
  ESA DR4 CDN77 VOParquet archive (`https://cdn.gea.esac.esa.int/Gaia/gdr4/`)
  indexed via the 1,788-region HEALPix tile map (`data/schemas/dza_healpix_tiles.csv`)
  and HTTP Range requests via `fsspec` + `pyarrow.parquet` (reads ONLY the matching
  Parquet row group(s) using `source_id` column min/max statistics).

Supported products:
  - `epoch_astrometry`: `Golden_sample/EpochAstrometryGoldenSample/data/` (all G < 16 sources)
  - `epoch_rv`:         `Spectroscopy/RvsEpochParametersSingle/data/` (all RVS sources)
  - `epoch_rv_double`:  `Spectroscopy/RvsEpochParametersDouble/data/` (SB2 RVS sources)
  - `epoch_photometry`: `Photometry/EpochPhotometry/data/` (all sources)

Fallback backend:
  - ESA ESAC DataLink (`https://gea.esac.esa.int/data-server/datalink/links`) when online
    (useful for faint G >= 16 sources not in `EpochAstrometryGoldenSample`).

CLI example:
  .venv/bin/python code/agy_alpha/infra/datalink_fetch.py \
      --source-ids 4373465352415301632 \
      --products epoch_astrometry epoch_rv epoch_photometry \
      --out-dir data/sample_epochs
"""

from __future__ import annotations

import argparse
import concurrent.futures
import json
import re
import time
from pathlib import Path
from typing import Iterable, Sequence

import aiohttp
import fsspec
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import requests

REPO_ROOT = Path(__file__).resolve().parents[3]
DEFAULT_TILE_CSV = REPO_ROOT / "data" / "schemas" / "dza_healpix_tiles.csv"
CDN_BASE = "https://cdn.gea.esac.esa.int"
S3_LIST_BASE = "https://gaia-dr4.eu-1.cdn77-storage.com/"
ARI_ASTROMETRY_REST = "https://gaia.ari.uni-heidelberg.de/astrometry/gaiadr4"
ARI_DATALINK = "https://gaia.ari.uni-heidelberg.de/datalink/links"
ESAC_DATALINK = "https://gea.esac.esa.int/data-server/datalink/links"
HEADERS = {"User-Agent": "AGY-Alpha-DR4-EpochFetcher/1.0"}

PRODUCT_PREFIXES = {
    "epoch_astrometry": "Gaia/gdr4/Golden_sample/EpochAstrometryGoldenSample/data",
    "epoch_rv": "Gaia/gdr4/Spectroscopy/RvsEpochParametersSingle/data",
    "epoch_rv_double": "Gaia/gdr4/Spectroscopy/RvsEpochParametersDouble/data",
    "epoch_photometry": "Gaia/gdr4/Photometry/EpochPhotometry/data",
    "gaia_source": "Gaia/gdr4/GaiaSource/data",
    "gaia_source_with_rv": "Gaia/gdr4/GaiaSourceWithRv/data",
    "spurious_signal": "Gaia/gdr4/SpuriousSignal/data",
    "nss_epoch_flags": "Gaia/gdr4/Non-single_stars/NssEpochFlags/data",
}

# In-memory caches to speed up multi-source / repeated queries
_TILE_DF: pd.DataFrame | None = None
_REGION_FILES_CACHE: dict[tuple[str, str], list[str]] = {}
_FILE_META_CACHE: dict[str, tuple[int, int, list[tuple[int, int, int]]]] = {}


def load_tile_map(tile_csv: Path = DEFAULT_TILE_CSV) -> pd.DataFrame:
    global _TILE_DF
    if _TILE_DF is None:
        df = pd.read_csv(
            tile_csv,
            dtype={"region": "string", "min_source_id": "int64", "max_source_id": "int64"},
        )
        df = df.sort_values("min_source_id").reset_index(drop=True)
        _TILE_DF = df
    return _TILE_DF


def source_id_to_region(source_id: int, tile_csv: Path = DEFAULT_TILE_CSV) -> str:
    """Map an exact int64 Gaia DR4 source_id to its HEALPix `region=...` folder."""
    sid = int(source_id)
    df = load_tile_map(tile_csv)
    mins = df["min_source_id"].to_numpy()
    maxs = df["max_source_id"].to_numpy()
    idx = int(np.searchsorted(mins, sid, side="right")) - 1
    if 0 <= idx < len(df) and mins[idx] <= sid <= maxs[idx]:
        return str(df.iloc[idx]["region"])
    # Fallback linear check in case of boundary gap between min/max of observed sources
    if 0 <= idx < len(df):
        return str(df.iloc[idx]["region"])
    raise ValueError(f"source_id {sid} outside DZA tile map bounds [{mins[0]}, {maxs[-1]}]")


def list_region_parquet_keys(product: str, region: str) -> list[str]:
    """List all Parquet keys in a given product & region on ESA CDN77."""
    cache_key = (product, region)
    if cache_key in _REGION_FILES_CACHE:
        return _REGION_FILES_CACHE[cache_key]

    prefix = f"{PRODUCT_PREFIXES[product]}/{region}/"
    keys: list[str] = []
    marker: str | None = None
    while True:
        params: dict[str, str] = {"prefix": prefix, "max-keys": "1000"}
        if marker:
            params["marker"] = marker
        r = requests.get(S3_LIST_BASE, params=params, headers=HEADERS, timeout=20)
        r.raise_for_status()
        batch = re.findall(r"<Key>([^<]+)</Key>", r.text)
        keys.extend(k for k in batch if k.endswith(".parquet"))
        if "<IsTruncated>true</IsTruncated>" in r.text and batch:
            marker = batch[-1]
        else:
            break
    keys = sorted(set(keys))
    _REGION_FILES_CACHE[cache_key] = keys
    return keys


def _inspect_parquet_rg_bounds(url: str, fs: fsspec.AbstractFileSystem) -> tuple[int, int, list[tuple[int, int, int]]]:
    """Return (file_min_sid, file_max_sid, [(rg_idx, rg_min, rg_max), ...]) via footer-only range read."""
    if url in _FILE_META_CACHE:
        return _FILE_META_CACHE[url]
    with fs.open(url, "rb") as f:
        pf = pq.ParquetFile(f)
        sid_idx = pf.schema_arrow.names.index("source_id")
        bounds: list[tuple[int, int, int]] = []
        for rg in range(pf.num_row_groups):
            st = pf.metadata.row_group(rg).column(sid_idx).statistics
            if st is not None and st.has_min_max:
                bounds.append((rg, int(st.min), int(st.max)))
            else:
                bounds.append((rg, 0, (1 << 63) - 1))
    fmin = min(b[1] for b in bounds) if bounds else 0
    fmax = max(b[2] for b in bounds) if bounds else 0
    res = (fmin, fmax, bounds)
    _FILE_META_CACHE[url] = res
    return res


def _make_https_fs() -> fsspec.AbstractFileSystem:
    return fsspec.filesystem(
        "https",
        client_kwargs={"timeout": aiohttp.ClientTimeout(total=60, connect=15, sock_read=30)},
        block_size=2 * 1024 * 1024,
    )


def extract_voparquet_metadata(url: str) -> dict:
    """Read VOParquet footer metadata (column units, UCDs, descriptions) without downloading data."""
    fs = _make_https_fs()
    with fs.open(url, "rb") as f:
        pf = pq.ParquetFile(f)
        meta = pf.schema_arrow.metadata or {}
        out: dict = {
            "url": url,
            "columns": [
                {"name": field.name, "arrow_type": str(field.type)}
                for field in pf.schema_arrow
            ],
        }
        if b"IVOA.VOTable-Parquet.content" in meta:
            out["ivoa_votable_xml"] = meta[b"IVOA.VOTable-Parquet.content"].decode("utf-8", errors="replace")
        else:
            out["raw_meta_keys"] = [k.decode("utf-8", errors="replace") for k in meta.keys()]
        return out


def fetch_product_for_sources(
    source_ids: Sequence[int],
    product: str,
    columns: Sequence[str] | None = None,
    max_workers: int = 4,
    retries: int = 2,
) -> pd.DataFrame:
    """Fetch raw DR4 epoch product rows for a batch of int64 source_ids via CDN77 HTTP Range requests."""
    if product not in PRODUCT_PREFIXES:
        raise ValueError(f"Unknown product '{product}'. Valid: {sorted(PRODUCT_PREFIXES)}")

    sids = sorted({int(s) for s in source_ids})
    if not sids:
        return pd.DataFrame()

    # Group source_ids by HEALPix region so each region/file is touched at most once
    by_region: dict[str, list[int]] = {}
    for s in sids:
        reg = source_id_to_region(s)
        by_region.setdefault(reg, []).append(s)

    cols_arg = list(columns) if columns is not None else None
    if cols_arg is not None and "source_id" not in cols_arg:
        cols_arg = ["source_id"] + cols_arg

    def _fetch_region(reg: str, reg_sids: list[int]) -> list[pd.DataFrame]:
        keys = list_region_parquet_keys(product, reg)
        if not keys:
            return []
        fs = _make_https_fs()
        reg_sid_set = set(reg_sids)
        dfs: list[pd.DataFrame] = []

        # Binary search files when a region has multiple sorted Parquet shards (>3 files)
        def get_bounds_with_retry(url: str):
            last_err: Exception | None = None
            for attempt in range(retries + 1):
                try:
                    return _inspect_parquet_rg_bounds(url, fs)
                except Exception as exc:
                    last_err = exc
                    if attempt < retries:
                        time.sleep(1.0 * (attempt + 1))
                    else:
                        raise RuntimeError(f"Failed footer read {url}: {last_err}") from last_err

        candidate_files: dict[str, list[int]] = {}
        if len(keys) <= 3:
            for key in keys:
                url = f"{CDN_BASE}/{key}"
                fmin, fmax, rg_bounds = get_bounds_with_retry(url)
                if max(reg_sids) < fmin:
                    break
                if min(reg_sids) > fmax:
                    continue
                matched_rgs = [
                    rg for (rg, rmin, rmax) in rg_bounds if any(rmin <= s <= rmax for s in reg_sids)
                ]
                if matched_rgs:
                    candidate_files[url] = matched_rgs
        else:
            # Binary search each target source_id across sorted region files (O(log N) footer reads),
            # checking adjacent shards when s == fmin or s == fmax in case a source straddles a shard boundary!
            for s in reg_sids:
                lo, hi = 0, len(keys) - 1
                hit_idx: int | None = None
                while lo <= hi:
                    mid = (lo + hi) // 2
                    url = f"{CDN_BASE}/{keys[mid]}"
                    fmin, fmax, rg_bounds = get_bounds_with_retry(url)
                    if s < fmin:
                        hi = mid - 1
                    elif s > fmax:
                        lo = mid + 1
                    else:
                        hit_idx = mid
                        rgs = [rg for (rg, rmin, rmax) in rg_bounds if rmin <= s <= rmax]
                        if rgs:
                            candidate_files.setdefault(url, []).extend(rgs)
                        break
                if hit_idx is not None:
                    for adj in (hit_idx - 1, hit_idx + 1):
                        if 0 <= adj < len(keys):
                            aurl = f"{CDN_BASE}/{keys[adj]}"
                            afmin, afmax, arg_bounds = get_bounds_with_retry(aurl)
                            if afmin <= s <= afmax:
                                args_hit = [rg for (rg, rmin, rmax) in arg_bounds if rmin <= s <= rmax]
                                if args_hit:
                                    candidate_files.setdefault(aurl, []).extend(args_hit)

        for url, rgs in candidate_files.items():
            uniq_rgs = sorted(set(rgs))
            last_err: Exception | None = None
            for attempt in range(retries + 1):
                try:
                    with fs.open(url, "rb") as f:
                        pf = pq.ParquetFile(f)
                        tbl = pf.read_row_groups(uniq_rgs, columns=cols_arg)
                    sub = tbl.to_pandas()
                    sub["source_id"] = sub["source_id"].astype("int64")
                    sub = sub[sub["source_id"].isin(reg_sid_set)]
                    if len(sub) > 0:
                        dfs.append(sub)
                    break
                except Exception as exc:
                    last_err = exc
                    if attempt < retries:
                        time.sleep(1.0 * (attempt + 1))
                    else:
                        raise RuntimeError(f"Failed reading {url}: {last_err}") from last_err
        return dfs

    all_dfs: list[pd.DataFrame] = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=min(max_workers, max(1, len(by_region)))) as ex:
        futs = {ex.submit(_fetch_region, reg, rs): reg for reg, rs in by_region.items()}
        for fut in concurrent.futures.as_completed(futs):
            all_dfs.extend(fut.result())

    if not all_dfs:
        return pd.DataFrame()
    out = pd.concat(all_dfs, ignore_index=True)
    out["source_id"] = out["source_id"].astype("int64")
    return out


def flatten_epoch_astrometry_transits(
    df_raw: pd.DataFrame,
    clip_sigma: float = 4.0,
) -> pd.DataFrame:
    """Convert raw CCD-array EpochAstrometry rows into clean 1-row-per-transit summary observables.

    Exact ESA Gaia DR4 VOParquet units (verified against Gaia BH1 `4373465352415301632`):
      - `obs_time_tcb`: nanoseconds (`ns`) since 2010.0 TCB (`J2010.0` = JD 2455197.5)
      - `obs_time_bary_corr`: nanoseconds (`ns`), barycentric correction (`t_bary = obs_time_tcb + obs_time_bary_corr`)
      - `scan_pos_angle`: degrees (`deg`, East of North along-scan direction)
      - `centroid_pos_al`, `centroid_pos_error_al`: milliarcseconds (`mas`)

    Computes inverse-variance weighted mean along-scan centroid (`centroid_pos_al_mean`,
    `centroid_pos_al_err`) over CCDs where `used_by_agis_al` is True and finite, after
    optional within-transit MAD/median CCD outlier clipping (`clip_sigma`, default 4.0,
    to reject isolated 10-25 sigma single-CCD glitches present in raw DR4 `used_by_agis_al==True`),
    plus circular weighted mean `scan_pos_angle_mean_deg` (also aliased as `scan_pos_angle_mean`)
    & `scan_pos_angle_mean_rad`, and convenience day-unit timestamps `obs_time_tcb_days` &
    `obs_time_bary_days` = `(obs_time_tcb_mean + obs_time_bary_corr) / 86400e9`.
    """
    if df_raw.empty:
        return pd.DataFrame()

    NS_PER_DAY = 86400.0e9
    records: list[dict] = []
    for row in df_raw.itertuples(index=False):
        t_arr = np.asarray(row.obs_time_tcb, dtype=float)
        psi_deg_arr = np.asarray(row.scan_pos_angle, dtype=float)
        al_arr = np.asarray(row.centroid_pos_al, dtype=float)
        err_arr = np.asarray(row.centroid_pos_error_al, dtype=float)
        used_arr = np.asarray(row.used_by_agis_al, dtype=bool)

        finite = (
            np.isfinite(t_arr)
            & np.isfinite(psi_deg_arr)
            & np.isfinite(al_arr)
            & np.isfinite(err_arr)
            & (err_arr > 0)
        )
        good = finite & used_arr
        n_total = int(finite.sum())
        n_used_raw = int(good.sum())
        mask = good if n_used_raw > 0 else finite
        n_clipped = 0

        # Within-transit MAD/median clipping for isolated single-CCD glitches
        if clip_sigma is not None and clip_sigma > 0 and mask.sum() >= 4:
            vals = al_arr[mask]
            errs = err_arr[mask]
            med = float(np.median(vals))
            mad_sig = 1.4826 * float(np.median(np.abs(vals - med)))
            scale = np.maximum(errs, mad_sig)
            keep_local = np.abs(vals - med) <= (clip_sigma * scale)
            if keep_local.sum() >= 2 and keep_local.sum() < mask.sum():
                n_clipped = int(mask.sum() - keep_local.sum())
                idx_true = np.flatnonzero(mask)
                new_mask = np.zeros_like(mask, dtype=bool)
                new_mask[idx_true[keep_local]] = True
                mask = new_mask

        n_used = int(mask.sum())
        bary_ns = float(row.obs_time_bary_corr) if pd.notna(row.obs_time_bary_corr) else np.nan
        if n_used == 0:
            t_mean_ns = np.nan
            psi_mean_rad = np.nan
            psi_mean_deg = np.nan
            al_mean = np.nan
            al_err = np.nan
            al_scatter = np.nan
        else:
            w = 1.0 / (err_arr[mask] ** 2)
            wsum = float(w.sum())
            t_mean_ns = float(np.sum(w * t_arr[mask]) / wsum)
            # Circular weighted mean on scan_pos_angle (input is in DEGREES per VOParquet XML!)
            psi_rad = np.radians(psi_deg_arr[mask])
            psi_mean_rad = float(np.arctan2(np.sum(w * np.sin(psi_rad)), np.sum(w * np.cos(psi_rad))))
            psi_mean_deg = float(np.degrees(psi_mean_rad) % 360.0)
            al_mean = float(np.sum(w * al_arr[mask]) / wsum)
            al_err = float(np.sqrt(1.0 / wsum))
            al_scatter = float(np.std(al_arr[mask], ddof=1)) if n_used > 1 else np.nan

        t_days = t_mean_ns / NS_PER_DAY if np.isfinite(t_mean_ns) else np.nan
        t_bary_days = (t_mean_ns + bary_ns) / NS_PER_DAY if (np.isfinite(t_mean_ns) and np.isfinite(bary_ns)) else np.nan

        records.append(
            {
                "source_id": np.int64(row.source_id),
                "transit_id": np.int64(row.transit_id),
                "ra0": float(row.ra0),
                "dec0": float(row.dec0),
                "obs_time_tcb_mean": t_mean_ns,
                "obs_time_bary_corr": bary_ns,
                "obs_time_tcb_days": t_days,
                "obs_time_bary_days": t_bary_days,
                "scan_pos_angle_mean": psi_mean_deg,
                "scan_pos_angle_mean_deg": psi_mean_deg,
                "scan_pos_angle_mean_rad": psi_mean_rad,
                "parallax_factor_al": float(row.parallax_factor_al),
                "parallax_factor_ac": float(row.parallax_factor_ac),
                "zeta": float(row.zeta) if pd.notna(row.zeta) else np.nan,
                "centroid_pos_al_mean": al_mean,
                "centroid_pos_al_err": al_err,
                "centroid_pos_al_ccd_std": al_scatter,
                "n_ccd_finite": n_total,
                "n_ccd_used_agis": n_used_raw,
                "n_ccd_used_final": n_used,
                "n_ccd_clipped": n_clipped,
                "agis_source_excess_noise": float(row.agis_source_excess_noise) if pd.notna(row.agis_source_excess_noise) else np.nan,
                "g_mag": float(row.g_mag) if pd.notna(row.g_mag) else np.nan,
                "multipeak": bool(row.multipeak) if pd.notna(row.multipeak) else False,
                "blended": bool(row.blended) if pd.notna(row.blended) else False,
                "transit_acq_flags": int(row.transit_acq_flags) if pd.notna(row.transit_acq_flags) else -1,
                "transit_proc_flags": int(row.transit_proc_flags) if pd.notna(row.transit_proc_flags) else -1,
            }
        )

    out = pd.DataFrame.from_records(records)
    out["source_id"] = out["source_id"].astype("int64")
    out["transit_id"] = out["transit_id"].astype("int64")
    return out.sort_values(["source_id", "obs_time_tcb_mean"]).reset_index(drop=True)


def fetch_ari_epoch_astrometry_fallback(source_id: int, timeout: int = 25) -> pd.DataFrame:
    """Fetch full-depth DR4 EpochAstrometry (all G magnitudes, including G >= 16) via ARI REST VOTable.

    Uses `https://gaia.ari.uni-heidelberg.de/astrometry/gaiadr4?sourceid=<ID>`.
    Returns an empty DataFrame if ARI is temporarily unreachable.
    """
    import io
    from astropy.io.votable import parse_single_table

    try:
        r = requests.get(
            ARI_ASTROMETRY_REST,
            params={"sourceid": str(int(source_id))},
            headers=HEADERS,
            timeout=timeout,
        )
        if not r.ok or len(r.content) < 200:
            return pd.DataFrame()
        vt = parse_single_table(io.BytesIO(r.content))
        df = vt.to_table().to_pandas()
        if "source_id" in df.columns:
            df["source_id"] = df["source_id"].astype("int64")
        return df
    except Exception:
        return pd.DataFrame()


def check_esac_datalink_fallback(source_id: int, retrieval_type: str = "EPOCH_ASTROMETRY") -> dict:
    """Probe ESA ESAC DataLink as fallback (e.g., for faint G >= 16 sources)."""
    try:
        r = requests.get(
            ESAC_DATALINK,
            params={"ID": f"Gaia DR4 {int(source_id)}", "RETRIEVAL_TYPE": retrieval_type},
            headers=HEADERS,
            timeout=15,
        )
        return {"ok": r.ok, "status": r.status_code, "len": len(r.content), "preview": r.text[:300]}
    except Exception as exc:
        return {"ok": False, "status": None, "error": repr(exc)}


def main() -> None:
    ap = argparse.ArgumentParser(description="Fetch Gaia DR4 raw epoch products via ESA CDN77 HTTP Range Parquet.")
    ap.add_argument("--source-ids", nargs="+", type=int, required=True, help="Exact int64 Gaia DR4 source_ids")
    ap.add_argument(
        "--products",
        nargs="+",
        default=["epoch_astrometry", "epoch_rv", "epoch_photometry"],
        choices=sorted(PRODUCT_PREFIXES.keys()),
    )
    ap.add_argument("--out-dir", type=Path, required=True, help="Output directory for Parquet files")
    ap.add_argument("--flatten-astrometry", action="store_true", help="Also write transit-level summary Parquet")
    ap.add_argument("--save-voparquet-meta", action="store_true", help="Save official ESA VOParquet XML metadata")
    args = ap.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    manifest: dict = {"source_ids": [int(s) for s in args.source_ids], "products": {}}

    for prod in args.products:
        t0 = time.monotonic()
        df = fetch_product_for_sources(args.source_ids, prod)
        elapsed = round(time.monotonic() - t0, 2)
        out_path = args.out_dir / f"{prod}.parquet"
        if not df.empty:
            df.to_parquet(out_path, index=False, compression="zstd")
        manifest["products"][prod] = {
            "rows": int(len(df)),
            "unique_sources": int(df["source_id"].nunique()) if not df.empty else 0,
            "elapsed_s": elapsed,
            "file": str(out_path) if not df.empty else None,
        }
        print(f"[{prod}] fetched {len(df)} rows for {manifest['products'][prod]['unique_sources']}/{len(args.source_ids)} sources in {elapsed}s", flush=True)

        if prod == "epoch_astrometry" and args.flatten_astrometry and not df.empty:
            df_tr = flatten_epoch_astrometry_transits(df)
            tr_path = args.out_dir / "epoch_astrometry_transits.parquet"
            df_tr.to_parquet(tr_path, index=False, compression="zstd")
            manifest["products"]["epoch_astrometry_transits"] = {
                "rows": int(len(df_tr)),
                "unique_sources": int(df_tr["source_id"].nunique()),
                "file": str(tr_path),
            }
            print(f"[epoch_astrometry_transits] wrote {len(df_tr)} transit rows -> {tr_path}", flush=True)

        if args.save_voparquet_meta:
            reg = source_id_to_region(args.source_ids[0])
            keys = list_region_parquet_keys(prod, reg)
            if keys:
                meta = extract_voparquet_metadata(f"{CDN_BASE}/{keys[0]}")
                meta_path = args.out_dir / f"{prod}_voparquet_meta.json"
                meta_path.write_text(json.dumps(meta, indent=2))
                print(f"[{prod}] saved VOParquet XML metadata -> {meta_path}", flush=True)

    (args.out_dir / "manifest.json").write_text(json.dumps(manifest, indent=2))
    print(f"Wrote manifest -> {args.out_dir / 'manifest.json'}", flush=True)


if __name__ == "__main__":
    main()
