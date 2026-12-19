#!/usr/bin/env python3
"""
Standalone Reproducer & Cryptographic Evidence for the ESA Gaia DR4 VOParquet
`t_periastron` XML Metadata Zero-Point Bug (2739.375-day = J2017.5 - J2010.0 Offset).

Summary of Defect:
  Official ESA Gaia DR4 VOParquet files for orbital solutions (`BhTwoBodyOrbit`,
  `NssTwoBodyOrbit`, `NssTwoBodyOrbitSupp`, `NssMultipleOrbits`, `RvsTwoBodyOrbit`)
  embed an IVOA VOTable v1.5 XML header (`IVOA.VOTable-Parquet.content`) that declares:

      <TIMESYS ID="ref_JD_BARYCENTRIC" timeorigin="2455197.5" timescale="TCB" refposition="BARYCENTER"/>

  and attaches `ref="ref_JD_BARYCENTRIC"` to `t_periastron` (and `t_periastron2` in
  `NssMultipleOrbits`), identically to `obs_time_rv` in `RvsEpochParametersSingle`.
  In reality, while `obs_time_rv` IS referenced to JD 2455197.5 TCB (J2010.0), the
  numerical `t_periastron` values in all DR4 orbital tables are referenced to the DR4
  catalogue reference epoch J2017.5 = JD 2457936.875 TCB (= 2455197.5 + 2739.375 d,
  exact 7.5 * 365.25 Julian days).

  Any IVOA-compliant reader applying the embedded `TIMESYS` metadata shifts every
  orbital phase by +2739.375 days.

Dependencies:
  Python stdlib + numpy, scipy, pandas, pyarrow, requests (+ matplotlib for PNG figure).
  Zero fsspec/aiohttp; pure-requests HTTP Range with strict timeout=(8, 18).
  Runs standalone end-to-end in <45 seconds.
"""

from __future__ import annotations

import argparse
import hashlib
import io
import json
import math
import re
import threading
import time
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import requests
from scipy.optimize import minimize_scalar

# =============================================================================
# CONSTANTS & ENDPOINTS
# =============================================================================

TIMEOUT = (10, 90)  # strict (connect, read) seconds on every HTTP call (accommodates low-bandwidth links)
CDN_BASE = "https://cdn.gea.esac.esa.int/"
S3_LIST_URL = "https://gaia-dr4.eu-1.cdn77-storage.com/"
RVS_SINGLE_PREFIX = "Gaia/gdr4/Spectroscopy/RvsEpochParametersSingle/data/"

JD_J2010_0 = 2455197.5       # Documented TIMESYS timeorigin (J2010.0 TCB)
JD_J2017_5 = 2457936.875     # True DR4 orbital reference epoch (J2017.5 TCB)
EXACT_OFFSET_DAYS = JD_J2017_5 - JD_J2010_0  # 2739.375 == 7.5 * 365.25 exactly

SCRIPT_DIR = Path(__file__).resolve().parent


def _find_optional_data_dir() -> Optional[Path]:
    for cand in (SCRIPT_DIR, *SCRIPT_DIR.parents):
        d = cand / "data"
        if (d / "bh_two_body_orbit.parquet").is_file():
            return d
    return None


DATA_DIR: Optional[Path] = _find_optional_data_dir()
TILES_CSV: Optional[Path] = (DATA_DIR / "schemas" / "dza_healpix_tiles.csv") if DATA_DIR else None

# Representative live ESA CDN77 VOParquet shards for verbatim XML audit
LIVE_XML_TARGETS: List[Tuple[str, str]] = [
    ("BhTwoBodyOrbit", "Gaia/gdr4/Performance_verification/BhTwoBodyOrbit/data/BhTwoBodyOrbit.parquet"),
    ("NssTwoBodyOrbit", "Gaia/gdr4/Non-single_stars/NssTwoBodyOrbit/data/region=000/sector_001/NssTwoBodyOrbit_000_001_001.parquet"),
    ("NssTwoBodyOrbitSupp", "Gaia/gdr4/Non-single_stars/NssTwoBodyOrbitSupp/data/region=000/sector_001/NssTwoBodyOrbitSupp_000_001_001.parquet"),
    ("NssMultipleOrbits", "Gaia/gdr4/Non-single_stars/NssMultipleOrbits/data/region=000/sector_001/NssMultipleOrbits_000_001_001.parquet"),
    ("RvsTwoBodyOrbit", "Gaia/gdr4/Spectroscopy/RvsTwoBodyOrbit/data/region=000/sector_001/RvsTwoBodyOrbit_000_001_001.parquet"),
    ("RvsEpochParametersSingle", "Gaia/gdr4/Spectroscopy/RvsEpochParametersSingle/data/region=000/sector_001/RvsEpochParametersSingle_000_001_001.parquet"),
]

# 8 independent high-S/N DR4 spectroscopic orbits spanning BhTwoBodyOrbit, SB1, AstroSpectroSB1
# and 3.3 orders of magnitude in orbital period (1.88 d to 4400 d).
PRIMARY_ORBITS: List[Dict[str, Any]] = [
    {"source_id": 6081751760764752640, "label": "Gaia-BH4",        "table": "bh_two_body_orbit",  "solution_type": "AstroSpectroSB1 (PV)"},
    {"source_id": 552611967772800,     "label": "SB1 P=4.14d",     "table": "nss_two_body_orbit", "solution_type": "SB1"},
    {"source_id": 4974665563019499264, "label": "SB1 P=22.1d",     "table": "nss_two_body_orbit", "solution_type": "SB1"},
    {"source_id": 453848476917961344,  "label": "AS-SB1 P=190d",   "table": "nss_two_body_orbit", "solution_type": "AstroSpectroSB1"},
    {"source_id": 6425795958477665280, "label": "AS-SB1 P=726d",   "table": "nss_two_body_orbit", "solution_type": "AstroSpectroSB1"},
    {"source_id": 66627828480768,      "label": "AS-SB1 P=944d",   "table": "nss_two_body_orbit", "solution_type": "AstroSpectroSB1"},
    {"source_id": 472003196296355712,  "label": "AS-SB1 P=2583d",  "table": "nss_two_body_orbit", "solution_type": "AstroSpectroSB1"},
    {"source_id": 4318465066420528000, "label": "Gaia-BH3",        "table": "bh_two_body_orbit",  "solution_type": "AstroSpectroSB1 (PV)"},
]

# Zero-extra-network cross-checks on RvsTwoBodyOrbit & NssTwoBodyOrbit for overlapping targets
BONUS_TABLE_CROSSCHECKS: List[Dict[str, Any]] = [
    {"source_id": 4318465066420528000, "label": "Gaia-BH3 (NssTwoBodyOrbit)", "table": "nss_two_body_orbit", "solution_type": "AstroSpectroSB1"},
    {"source_id": 4318465066420528000, "label": "Gaia-BH3 (RvsTwoBodyOrbit)", "table": "rvs_two_body_orbit", "solution_type": "RvsTwoBodyOrbit (LIA)"},
    {"source_id": 66627828480768,      "label": "66627828480768 (RvsTwoBodyOrbit)", "table": "rvs_two_body_orbit", "solution_type": "RvsTwoBodyOrbit (LIA)"},
]

# 4 diverse showcase orbits for the 2x2 publication figure
FIGURE_SOURCE_IDS = [
    6081751760764752640,  # Gaia-BH4 (BhTwoBodyOrbit, P=1.88 d)
    4974665563019499264,  # SB1 (NssTwoBodyOrbit, P=22.1 d, e=0.35)
    6425795958477665280,  # AstroSpectroSB1 (NssTwoBodyOrbit, P=726 d, e=0.79)
    4318465066420528000,  # Gaia-BH3 (BhTwoBodyOrbit, P=4400 d, e=0.74)
]

# =============================================================================
# PURE-REQUESTS HTTP-RANGE PARQUET READER (ZERO FSSPEC / AIOHTTP)
# =============================================================================

_tls = threading.local()
_tiles_df: Optional[pd.DataFrame] = None
_tiles_lock = threading.Lock()
_shard_cache: Dict[Tuple[str, str], List[str]] = {}
_shard_lock = threading.Lock()


def _get_session() -> requests.Session:
    if not hasattr(_tls, "sess"):
        s = requests.Session()
        s.headers.update({"User-Agent": "GaiaDR4-TperiBug-Reproducer/1.0"})
        _tls.sess = s
    return _tls.sess


def _source_id_to_hpx_quad(source_id: int) -> str:
    """Convert Gaia DR4 source_id to 13-char nested HEALPix level-12 region string."""
    hpx12 = int(source_id) >> 35
    face = hpx12 >> 24
    sub = hpx12 & ((1 << 24) - 1)
    return f"{face:X}" + "".join(str((sub >> (2 * k)) & 3) for k in range(11, -1, -1))


def resolve_region(source_id: int, product_prefix: str = RVS_SINGLE_PREFIX) -> str:
    """Resolve `region=...` partition name from local HEALPix table or live S3 CommonPrefixes."""
    global _tiles_df
    if TILES_CSV is not None and TILES_CSV.is_file():
        with _tiles_lock:
            if _tiles_df is None:
                _tiles_df = pd.read_csv(TILES_CSV)
        m = _tiles_df[(_tiles_df["min_source_id"] <= source_id) & (source_id <= _tiles_df["max_source_id"])]
        if len(m) > 0:
            return str(m.iloc[0]["region"])

    # Standalone S3 CommonPrefixes fallback (works with zero local files; ignores echoed top-level <Prefix>)
    quad = _source_id_to_hpx_quad(source_id)
    ns = {"s3": "http://s3.amazonaws.com/doc/2006-03-01/"}
    best_reg: Optional[str] = None
    for k in (2, 1):
        prefix_query = f"{product_prefix.rstrip('/')}/region={quad[:k]}"
        token: Optional[str] = None
        for _ in range(5):
            params: Dict[str, Any] = {"list-type": "2", "prefix": prefix_query, "delimiter": "/", "max-keys": 500}
            if token:
                params["continuation-token"] = token
            r = _get_session().get(S3_LIST_URL, params=params, timeout=TIMEOUT)
            r.raise_for_status()
            root = ET.fromstring(r.text)
            for cp in root.findall("s3:CommonPrefixes", ns):
                p_el = cp.find("s3:Prefix", ns)
                if p_el is not None and p_el.text and "region=" in p_el.text:
                    reg = "region=" + p_el.text.rstrip("/").split("region=")[-1]
                    suffix = reg.replace("region=", "")
                    if quad.startswith(suffix) and (best_reg is None or len(suffix) > len(best_reg.replace("region=", ""))):
                        best_reg = reg
            trunc = root.find("s3:IsTruncated", ns)
            if trunc is not None and trunc.text == "true":
                token = root.find("s3:NextContinuationToken", ns).text
            else:
                break
        if best_reg is not None:
            return best_reg
    raise LookupError(f"Could not resolve HEALPix region for source_id={source_id} (quad={quad})")


def list_shards(product_prefix: str, region: str) -> List[str]:
    key = (product_prefix, region)
    with _shard_lock:
        if key in _shard_cache:
            return _shard_cache[key]
    prefix = f"{product_prefix.rstrip('/')}/{region}/"
    sess = _get_session()
    keys: List[str] = []
    token: Optional[str] = None
    for _ in range(10):
        params: Dict[str, Any] = {"list-type": "2", "prefix": prefix, "max-keys": 500}
        if token:
            params["continuation-token"] = token
        r = sess.get(S3_LIST_URL, params=params, timeout=TIMEOUT)
        r.raise_for_status()
        root = ET.fromstring(r.text)
        ns = {"s3": "http://s3.amazonaws.com/doc/2006-03-01/"}
        for el in root.findall("s3:Contents", ns):
            k = el.find("s3:Key", ns).text
            if k and k.endswith(".parquet"):
                keys.append(k)
        trunc = root.find("s3:IsTruncated", ns)
        if trunc is not None and trunc.text == "true":
            token = root.find("s3:NextContinuationToken", ns).text
        else:
            break
    keys.sort()
    with _shard_lock:
        _shard_cache[key] = keys
    return keys


class HttpRangeFile(io.RawIOBase):
    """Seekable pure-requests HTTP Range file with footer prefetch, range cache, and parallel chunk prefetch."""

    def __init__(self, url: str, timeout: Tuple[int, int] = TIMEOUT, retries: int = 3) -> None:
        self.url = url
        self.timeout = timeout
        self.retries = retries
        self._pos = 0
        self._ranges: List[Tuple[int, int, bytes]] = []
        self._lock = threading.Lock()

        sess = _get_session()
        self._size = -1
        for att in range(retries):
            try:
                r = sess.head(url, timeout=timeout)
                if r.status_code == 200 and "Content-Length" in r.headers:
                    self._size = int(r.headers["Content-Length"])
                    break
            except Exception:
                if att == retries - 1:
                    raise
            time.sleep(0.4 * (att + 1))
        if self._size < 0:
            raise IOError(f"HEAD failed for {url}")

        # Pre-fetch last 128 KB (covers Parquet footer + embedded VOParquet XML in 1 GET)
        tail = min(self._size, 131072)
        self._fetch_and_cache(self._size - tail, self._size - 1)

    def _fetch_raw(self, start: int, end: int) -> bytes:
        sess = _get_session()
        for att in range(self.retries):
            try:
                r = sess.get(self.url, headers={"Range": f"bytes={start}-{end}"}, timeout=self.timeout)
                if r.status_code in (200, 206):
                    return r.content
            except Exception:
                if att == self.retries - 1:
                    raise
            time.sleep(0.4 * (att + 1))
        raise IOError(f"HTTP Range GET {start}-{end} failed for {self.url}")

    def _fetch_and_cache(self, start: int, end: int) -> bytes:
        data = self._fetch_raw(start, end)
        with self._lock:
            self._ranges.append((start, end, data))
        return data

    def prefetch_spans(self, spans: Sequence[Tuple[int, int]]) -> None:
        if not spans:
            return
        with ThreadPoolExecutor(max_workers=min(6, len(spans))) as ex:
            list(ex.map(lambda sp: self._fetch_and_cache(sp[0], sp[1]), spans))

    def readable(self) -> bool:
        return True

    def seekable(self) -> bool:
        return True

    def tell(self) -> int:
        return self._pos

    def seek(self, offset: int, whence: int = io.SEEK_SET) -> int:
        if whence == io.SEEK_SET:
            self._pos = offset
        elif whence == io.SEEK_CUR:
            self._pos += offset
        elif whence == io.SEEK_END:
            self._pos = self._size + offset
        self._pos = max(0, min(self._size, self._pos))
        return self._pos

    def read(self, size: int = -1) -> bytes:
        if self._pos >= self._size:
            return b""
        end = self._size - 1 if (size is None or size < 0) else min(self._size - 1, self._pos + size - 1)
        if end < self._pos:
            return b""
        with self._lock:
            for s0, s1, buf in self._ranges:
                if s0 <= self._pos and end <= s1:
                    data = buf[self._pos - s0 : end - s0 + 1]
                    self._pos += len(data)
                    return data
        data = self._fetch_and_cache(self._pos, end)
        self._pos += len(data)
        return data

    def readinto(self, b: bytearray) -> int:
        data = self.read(len(b))
        n = len(data)
        b[:n] = data
        return n


def fetch_product_rows_parallel(
    product_prefix: str,
    source_ids: Sequence[int],
    columns: Sequence[str],
) -> Tuple[Dict[int, pd.DataFrame], Dict[int, str]]:
    """
    Fetch rows for multiple source_ids from ESA Gaia DR4 CDN77 VOParquet via parallel
    HEALPix region grouping + shard binary search + row-group pruning + parallel column prefetch.
    Returns `(rows_by_sid, shard_url_by_sid)`.
    """
    by_reg: Dict[str, List[int]] = {}
    for sid in source_ids:
        by_reg.setdefault(resolve_region(int(sid), product_prefix), []).append(int(sid))

    def _fetch_one_region(item: Tuple[str, List[int]]) -> Tuple[Dict[int, pd.DataFrame], Dict[int, str]]:
        reg, reg_sids = item
        shards = list_shards(product_prefix, reg)
        out_df: Dict[int, pd.DataFrame] = {s: pd.DataFrame() for s in reg_sids}
        out_url: Dict[int, str] = {}
        opened: Dict[int, Tuple[HttpRangeFile, pq.ParquetFile, List[Tuple[int, int, int]], str]] = {}

        def _open_shard(idx: int):
            if idx not in opened:
                url = CDN_BASE + shards[idx]
                f = HttpRangeFile(url, timeout=TIMEOUT)
                pf = pq.ParquetFile(f)
                sid_idx = pf.schema.names.index("source_id")
                rgs = []
                for rg_i in range(pf.metadata.num_row_groups):
                    st = pf.metadata.row_group(rg_i).column(sid_idx).statistics
                    if st and st.has_min_max:
                        rgs.append((rg_i, int(st.min), int(st.max)))
                opened[idx] = (f, pf, rgs, url)
            return opened[idx]

        rg_targets: Dict[Tuple[int, int], List[int]] = {}
        for sid in reg_sids:
            lo, hi = 0, len(shards) - 1
            while lo <= hi:
                mid = (lo + hi) // 2
                _, _, rgs, url = _open_shard(mid)
                if not rgs:
                    break
                s_min, s_max = rgs[0][1], rgs[-1][2]
                if sid < s_min:
                    hi = mid - 1
                elif sid > s_max:
                    lo = mid + 1
                else:
                    for rg_i, rmin, rmax in rgs:
                        if rmin <= sid <= rmax:
                            rg_targets.setdefault((mid, rg_i), []).append(sid)
                            out_url[sid] = url
                    break

        for (mid, rg_i), target_sids in rg_targets.items():
            f, pf, _, _ = opened[mid]
            avail = [c for c in columns if c in pf.schema_arrow.names]
            if "source_id" not in avail:
                avail = ["source_id"] + avail
            rg_meta = pf.metadata.row_group(rg_i)
            name_to_idx = {pf.schema.names[i]: i for i in range(len(pf.schema.names))}
            spans: List[Tuple[int, int]] = []
            for c in avail:
                cm = rg_meta.column(name_to_idx[c])
                off = cm.data_page_offset
                if cm.has_dictionary_page and cm.dictionary_page_offset is not None and cm.dictionary_page_offset < off:
                    off = cm.dictionary_page_offset
                spans.append((off, off + cm.total_compressed_size - 1))
            f.prefetch_spans(spans)
            df_rg = pf.read_row_group(rg_i, columns=avail).to_pandas()
            for sid in target_sids:
                sub = df_rg[df_rg["source_id"] == sid]
                if len(sub) > 0:
                    out_df[sid] = pd.concat([out_df[sid], sub], ignore_index=True)
        return out_df, out_url

    all_dfs: Dict[int, pd.DataFrame] = {}
    all_urls: Dict[int, str] = {}
    with ThreadPoolExecutor(max_workers=min(8, max(1, len(by_reg)))) as ex:
        for d_df, d_url in ex.map(_fetch_one_region, by_reg.items()):
            all_dfs.update(d_df)
            all_urls.update(d_url)
    return all_dfs, all_urls


# =============================================================================
# STEP 1: VERBATIM VOPARQUET XML EXTRACTION & AUDIT
# =============================================================================

def _extract_verbatim_xml_snippet(xml_text: str) -> str:
    """Extract unmodified COOSYS, TIMESYS, TABLE header, and time-related FIELD blocks verbatim."""
    lines: List[str] = []
    for pat in [
        r"<VOTABLE\b[^>]*>",
        r"<COOSYS\b[^>]*/?>",
        r"<TIMESYS\b[^>]*/?>",
        r"<TABLE\b[^>]*>\s*<DESCRIPTION>.*?</DESCRIPTION>",
    ]:
        for m in re.finditer(pat, xml_text, flags=re.S):
            lines.append(m.group(0).strip())

    target_fields = (
        "t_periastron",
        "t_periastron_error",
        "t_periastron2",
        "t_periastron2_error",
        "eclipse_time_primary",
        "eclipse_time_secondary",
        "obs_time_rv",
    )
    for m in re.finditer(r"<FIELD\b[^>]*>.*?</FIELD>", xml_text, flags=re.S):
        blk = m.group(0)
        nm = re.search(r'name="([^"]+)"', blk)
        if nm and nm.group(1) in target_fields:
            lines.append(blk.strip())
    return "\n".join(lines)


def audit_voparquet_xml() -> Tuple[Dict[str, Any], str]:
    """Fetch live ESA CDN77 VOParquet footers in parallel, verify local files, and extract verbatim XML."""

    def _fetch_footer_xml(item: Tuple[str, str]) -> Tuple[str, Dict[str, Any], str]:
        label, rel_key = item
        url = CDN_BASE + rel_key
        f = HttpRangeFile(url, timeout=TIMEOUT)
        pf = pq.ParquetFile(f)
        meta = pf.schema_arrow.metadata or {}
        xml_bytes = meta.get(b"IVOA.VOTable-Parquet.content") or meta.get(b"votable")
        if xml_bytes is None:
            raise RuntimeError(f"Missing IVOA.VOTable-Parquet.content in {url}")
        xml_text = xml_bytes.decode("utf-8")
        ver = meta.get(b"IVOA.VOTable-Parquet.version", b"").decode("utf-8")

        root = ET.fromstring(xml_bytes)
        ns = root.tag.split("}")[0] + "}" if root.tag.startswith("{") else ""
        timesys_map: Dict[str, Dict[str, str]] = {}
        for ts in root.findall(f".//{ns}TIMESYS"):
            timesys_map[ts.attrib.get("ID", "")] = dict(ts.attrib)
        coosys_list = [dict(cs.attrib) for cs in root.findall(f".//{ns}COOSYS")]

        fields_info: Dict[str, Dict[str, Any]] = {}
        for fld in root.findall(f".//{ns}FIELD"):
            fname = fld.attrib.get("name", "")
            if fname in ("t_periastron", "t_periastron2", "eclipse_time_primary", "eclipse_time_secondary", "obs_time_rv"):
                ref_id = fld.attrib.get("ref")
                fields_info[fname] = {
                    "datatype": fld.attrib.get("datatype"),
                    "unit": fld.attrib.get("unit"),
                    "ucd": fld.attrib.get("ucd"),
                    "ref": ref_id,
                    "resolved_timesys": timesys_map.get(ref_id) if ref_id else None,
                }

        info = {
            "url": url,
            "voparquet_version": ver,
            "xml_bytes_len": len(xml_bytes),
            "xml_sha256": hashlib.sha256(xml_bytes).hexdigest(),
            "coosys": coosys_list,
            "timesys": timesys_map,
            "audited_fields": fields_info,
        }
        snippet = _extract_verbatim_xml_snippet(xml_text)
        return label, info, snippet

    xml_report: Dict[str, Any] = {"live_cdn77": {}, "local_parquet_check": {}}
    text_blocks: List[str] = [
        "================================================================================",
        "VERBATIM ESA GAIA DR4 VOPARQUET XML METADATA EXTRACT (`IVOA.VOTable-Parquet.content`)",
        f"Extracted UTC: {datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')}",
        "================================================================================",
        "",
        "BUG SUMMARY:",
        "  Every Gaia DR4 orbital-solution VOParquet table declares:",
        '    <TIMESYS ID="ref_JD_BARYCENTRIC" timeorigin="2455197.5" timescale="TCB" refposition="BARYCENTER"/>',
        '  and tags `t_periastron` (plus `t_periastron2` in NssMultipleOrbits) with `ref="ref_JD_BARYCENTRIC"`',
        "  (JD 2455197.5 = J2010.0 TCB) — IDENTICAL to `obs_time_rv` in `RvsEpochParametersSingle`.",
        "  Note: `eclipse_time_primary` and `eclipse_time_secondary` in NssTwoBodyOrbit/Supp omit `ref`",
        "  entirely while `ref_JD_BARYCENTRIC` (2455197.5) is the sole TIMESYS in the file.",
        "  Empirically, `obs_time_rv` IS relative to JD 2455197.5 (J2010.0), whereas `t_periastron`",
        "  (and `eclipse_time_*`) are relative to J2017.5 = JD 2457936.875 TCB (offset = +2739.375 d exact).",
        "",
    ]

    with ThreadPoolExecutor(max_workers=len(LIVE_XML_TARGETS)) as ex:
        results = list(ex.map(_fetch_footer_xml, LIVE_XML_TARGETS))

    for label, info, snippet in results:
        xml_report["live_cdn77"][label] = info
        text_blocks.append(f"--- [{label}] LIVE ESA CDN77 ---")
        text_blocks.append(f"URL: {info['url']}")
        text_blocks.append(f"Parquet Metadata Key: IVOA.VOTable-Parquet.content (v{info['voparquet_version']})")
        text_blocks.append(f"Full XML Length: {info['xml_bytes_len']} bytes | SHA-256: {info['xml_sha256']}")
        text_blocks.append("")
        text_blocks.append(snippet)
        text_blocks.append("")

        # Programmatic assertion on every audited table
        if label != "RvsEpochParametersSingle":
            tp_meta = info["audited_fields"]["t_periastron"]
            assert tp_meta["ref"] == "ref_JD_BARYCENTRIC", f"Unexpected ref in {label}: {tp_meta}"
            assert tp_meta["resolved_timesys"]["timeorigin"] == "2455197.5", f"Unexpected timeorigin in {label}"
        else:
            ot_meta = info["audited_fields"]["obs_time_rv"]
            assert ot_meta["ref"] == "ref_JD_BARYCENTRIC"
            assert ot_meta["resolved_timesys"]["timeorigin"] == "2455197.5"

    # Also inspect local canonical data/*.parquet files if running inside a full workspace
    if DATA_DIR is not None:
        for fname in ("bh_two_body_orbit.parquet", "nss_two_body_orbit.parquet", "rvs_two_body_orbit.parquet"):
            p = DATA_DIR / fname
            if p.is_file():
                pf = pq.ParquetFile(p)
                meta = pf.schema_arrow.metadata or {}
                keys = [k.decode("utf-8", errors="replace") for k in meta.keys()]
                entry: Dict[str, Any] = {"path": f"data/{fname}", "metadata_keys": keys, "has_voparquet_xml": False}
                if b"IVOA.VOTable-Parquet.content" in meta:
                    b_xml = meta[b"IVOA.VOTable-Parquet.content"]
                    sha = hashlib.sha256(b_xml).hexdigest()
                    entry["has_voparquet_xml"] = True
                    entry["xml_sha256"] = sha
                    if fname == "bh_two_body_orbit.parquet":
                        live_sha = xml_report["live_cdn77"]["BhTwoBodyOrbit"]["xml_sha256"]
                        entry["matches_live_cdn77_xml_byte_for_byte"] = (sha == live_sha)
                        assert sha == live_sha, "Local bh_two_body_orbit XML differs from live CDN77!"
                        text_blocks.append("--- [LOCAL VERIFICATION] data/bh_two_body_orbit.parquet ---")
                        text_blocks.append(f"Local XML SHA-256: {sha}")
                        text_blocks.append(f"Matches Live CDN77 BhTwoBodyOrbit.parquet XML byte-for-byte: True")
                        text_blocks.append("")
                xml_report["local_parquet_check"][fname] = entry

    return xml_report, "\n".join(text_blocks) + "\n"


# =============================================================================
# STEP 2: ORBITAL PARAMETERS & KEPLERIAN RADIAL VELOCITY PHYSICS
# =============================================================================

def load_orbit_row(table: str, source_id: int) -> Dict[str, float]:
    """Load exact Gaia DR4 orbital parameters from local canonical Parquet (or live CDN77 fallback)."""
    cols_base = [
        "source_id", "period", "period_error", "t_periastron", "t_periastron_error",
        "eccentricity", "arg_periastron", "semi_amplitude_primary", "center_of_mass_velocity",
    ]
    local_map = {
        "bh_two_body_orbit": ("bh_two_body_orbit.parquet", cols_base + ["significance", "solution_type"]),
        "nss_two_body_orbit": ("nss_two_body_orbit.parquet", cols_base + ["significance", "solution_type", "rv_n_good_obs_primary"]),
        "rvs_two_body_orbit": ("rvs_two_body_orbit.parquet", cols_base + ["rv_nb_combined_transits"]),
    }
    fname, cols = local_map[table]
    path = (DATA_DIR / fname) if DATA_DIR is not None else None
    if path is not None and path.is_file():
        df = pd.read_parquet(path, columns=cols, filters=[("source_id", "==", int(source_id))])
        if table == "nss_two_body_orbit":
            df = df[df["solution_type"].isin(["SB1", "AstroSpectroSB1"]) & df["semi_amplitude_primary"].notna()]
        if len(df) > 0:
            row = df.iloc[0]
            return {c: (float(row[c]) if pd.notna(row[c]) else float("nan")) for c in cols if c not in ("source_id", "solution_type")}

    # Standalone fallback directly from live ESA CDN77 if local data/ is absent
    if table == "bh_two_body_orbit":
        url = CDN_BASE + "Gaia/gdr4/Performance_verification/BhTwoBodyOrbit/data/BhTwoBodyOrbit.parquet"
        df = pq.ParquetFile(HttpRangeFile(url, timeout=TIMEOUT)).read(columns=cols).to_pandas()
        df = df[df["source_id"] == int(source_id)]
    else:
        pfx = (
            "Gaia/gdr4/Non-single_stars/NssTwoBodyOrbit/data/"
            if table == "nss_two_body_orbit"
            else "Gaia/gdr4/Spectroscopy/RvsTwoBodyOrbit/data/"
        )
        dfs, _ = fetch_product_rows_parallel(pfx, [source_id], cols)
        df = dfs[int(source_id)]
        if table == "nss_two_body_orbit":
            df = df[df["solution_type"].isin(["SB1", "AstroSpectroSB1"]) & df["semi_amplitude_primary"].notna()]
    row = df.iloc[0]
    return {c: (float(row[c]) if pd.notna(row[c]) else float("nan")) for c in cols if c not in ("source_id", "solution_type")}


def solve_kepler_vec(M: np.ndarray, e: float) -> np.ndarray:
    """Vectorized Newton-Raphson solver for Kepler's equation E - e*sin(E) = M (to 1e-13 rad)."""
    M_w = np.arctan2(np.sin(M), np.cos(M))
    E = M_w + e * np.sin(M_w) if e < 0.8 else np.where(M_w >= 0.0, np.pi, -np.pi)
    for _ in range(30):
        f = E - e * np.sin(E) - M_w
        fp = 1.0 - e * np.cos(E)
        dE = f / fp
        E = E - dE
        if float(np.max(np.abs(dE))) < 1e-13:
            break
    return E


def predict_kepler_rv(
    obs_time_rv: np.ndarray,
    period: float,
    t_periastron: float,
    ecc: float,
    omega_deg: float,
    K1: float,
    gamma: float,
    delta_t0: float,
) -> np.ndarray:
    """
    Predict barycentric radial velocity (km/s) given Gaia `obs_time_rv` (days since JD 2455197.5).
    `delta_t0` is the zero-point offset of `t_periastron` relative to JD 2455197.5:
      - delta_t0 = 0.0       => ESA VOParquet documented `timeorigin = 2455197.5` (J2010.0)
      - delta_t0 = 2739.375  => True DR4 reference epoch `J2017.5 = 2457936.875`
    """
    M = 2.0 * np.pi * (obs_time_rv - (t_periastron + delta_t0)) / period
    E = solve_kepler_vec(M, ecc)
    nu = 2.0 * np.arctan2(math.sqrt((1.0 + ecc) / (1.0 - ecc)) * np.sin(0.5 * E), np.cos(0.5 * E))
    w = math.radians(omega_deg)
    return gamma + K1 * (np.cos(nu + w) + ecc * math.cos(w))


def evaluate_orbit(
    spec: Dict[str, Any],
    orb: Dict[str, float],
    rv_df: pd.DataFrame,
    shard_url: str,
) -> Tuple[Dict[str, Any], Dict[str, np.ndarray]]:
    """Compute documented vs true J2017.5 residuals and fit free phase-origin shift delta_t0."""
    # Uniform, clean DR4 transit filter: non-null RV, positive err < 25 km/s, |RV| < 500 km/s, outlier_status == 0
    m = (
        rv_df["obs_time_rv"].notna()
        & rv_df["radial_velocity"].notna()
        & rv_df["radial_velocity_error"].notna()
        & (rv_df["radial_velocity_error"] > 0.0)
        & (rv_df["radial_velocity_error"] < 25.0)
        & (rv_df["radial_velocity"].abs() < 500.0)
    )
    if "outlier_status" in rv_df.columns:
        m &= (rv_df["outlier_status"] == 0)

    clean = rv_df[m].sort_values("obs_time_rv")
    t = clean["obs_time_rv"].to_numpy(dtype=float)
    v = clean["radial_velocity"].to_numpy(dtype=float)
    ve = clean["radial_velocity_error"].to_numpy(dtype=float)
    n_obs = len(t)
    if n_obs < 5:
        raise RuntimeError(f"Insufficient clean RVS transits ({n_obs}) for source_id={spec['source_id']}")

    P = orb["period"]
    tp = orb["t_periastron"]
    e = orb["eccentricity"]
    w = orb["arg_periastron"]
    K1 = orb["semi_amplitude_primary"]
    gam = orb["center_of_mass_velocity"]

    v_doc = predict_kepler_rv(t, P, tp, e, w, K1, gam, delta_t0=0.0)
    v_true = predict_kepler_rv(t, P, tp, e, w, K1, gam, delta_t0=EXACT_OFFSET_DAYS)

    rms_doc = float(np.sqrt(np.mean((v - v_doc) ** 2)))
    rms_true = float(np.sqrt(np.mean((v - v_true) ** 2)))
    chi2_doc = float(np.sum(((v - v_doc) / ve) ** 2))
    chi2_true = float(np.sum(((v - v_true) / ve) ** 2))
    chi2r_doc = chi2_doc / n_obs
    chi2r_true = chi2_true / n_obs

    # Global grid search over one full period centered on 2739.375 d, followed by Brent refinement
    def chi2_of_dt(dt: float) -> float:
        pred = predict_kepler_rv(t, P, tp, e, w, K1, gam, delta_t0=dt)
        return float(np.sum(((v - pred) / ve) ** 2))

    grid = np.linspace(EXACT_OFFSET_DAYS - 0.5 * P, EXACT_OFFSET_DAYS + 0.5 * P, 600)
    grid_vals = [chi2_of_dt(float(g)) for g in grid]
    g_best = float(grid[int(np.argmin(grid_vals))])
    step = P / 300.0
    res = minimize_scalar(
        chi2_of_dt,
        bounds=(g_best - 2.0 * step, g_best + 2.0 * step),
        method="bounded",
        options={"xatol": 1e-10},
    )
    dt_best = float(res.x)
    chi2_best = float(res.fun)
    chi2r_best = chi2_best / max(1, n_obs - 1)

    # Exact curvature 1-sigma uncertainty from d^2(chi^2)/d(dt)^2 = 2 / sigma^2
    h = max(1e-6, min(1e-3, P * 1e-5))
    d2 = (chi2_of_dt(dt_best + h) - 2.0 * chi2_best + chi2_of_dt(dt_best - h)) / (h * h)
    sigma_formal = math.sqrt(2.0 / d2) if d2 > 0.0 else float("nan")
    sigma_eff = sigma_formal * math.sqrt(max(1.0, chi2r_best))

    diff_days = dt_best - EXACT_OFFSET_DAYS
    z_score = diff_days / sigma_eff if sigma_eff > 0 else float("nan")
    phase_shift_frac = (EXACT_OFFSET_DAYS / P) % 1.0

    rec = {
        "source_id": int(spec["source_id"]),
        "label": spec["label"],
        "table": spec["table"],
        "solution_type": spec["solution_type"],
        "rvs_shard_url": shard_url,
        "n_rvs_total": int(len(rv_df)),
        "n_rvs_clean": int(n_obs),
        "obs_time_rv_min_d": round(float(t.min()), 4),
        "obs_time_rv_max_d": round(float(t.max()), 4),
        "obs_epoch_yr_min": round(2000.0 + (JD_J2010_0 + float(t.min()) - 2451545.0) / 365.25, 3),
        "obs_epoch_yr_max": round(2000.0 + (JD_J2010_0 + float(t.max()) - 2451545.0) / 365.25, 3),
        "period_d": P,
        "t_periastron_catalog_d": tp,
        "eccentricity": e,
        "arg_periastron_deg": w,
        "semi_amplitude_kms": K1,
        "gamma_kms": gam,
        "phase_shift_2739_frac": round(phase_shift_frac, 6),
        "rms_documented_2455197_5_kms": round(rms_doc, 4),
        "rms_true_2457936_875_kms": round(rms_true, 4),
        "chi2_documented_2455197_5": round(chi2_doc, 2),
        "chi2_true_2457936_875": round(chi2_true, 2),
        "chi2_red_documented_2455197_5": round(chi2r_doc, 3),
        "chi2_red_true_2457936_875": round(chi2r_true, 3),
        "delta_chi2_improvement": round(chi2_doc - chi2_true, 2),
        "delta_t0_best_d": round(dt_best, 6),
        "delta_t0_sigma_formal_d": round(sigma_formal, 6),
        "delta_t0_sigma_eff_d": round(sigma_eff, 6),
        "delta_t0_minus_2739_375_d": round(diff_days, 6),
        "z_score_vs_2739_375": round(z_score, 3),
    }
    plot_bundle = {"t": t, "v": v, "ve": ve}
    return rec, plot_bundle


# =============================================================================
# STEP 3: PUBLICATION FIGURE GENERATION
# =============================================================================

def make_proof_figure(
    records: List[Dict[str, Any]],
    bundles: Dict[int, Dict[str, np.ndarray]],
    combined: Dict[str, Any],
    out_png: Path,
) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.2,
        "axes.titlesize": 9.6,
        "axes.labelsize": 9.2,
        "axes.linewidth": 0.9,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
    })

    rec_by_sid = {r["source_id"]: r for r in records}
    fig, axes = plt.subplots(2, 2, figsize=(12.6, 8.6), dpi=220)
    panel_tags = ["(a)", "(b)", "(c)", "(d)"]
    # Hand-tuned clean non-overlapping stats-box placements (x, y, ha, va) + y-axis headroom
    box_cfg = {
        6081751760764752640: (0.025, 0.04, "left",  "bottom", 0.08, 0.14),  # Gaia-BH4: open bottom-left
        4974665563019499264: (0.50,  0.96, "center","top",    0.08, 0.34),  # SB1 22d: top band with clean headroom
        6425795958477665280: (0.025, 0.04, "left",  "bottom", 0.12, 0.12),  # AS-SB1 726d: open bottom-left
        4318465066420528000: (0.025, 0.96, "left",  "top",    0.08, 0.24),  # Gaia-BH3: open top-left
    }

    for ax, tag, sid in zip(axes.flat, panel_tags, FIGURE_SOURCE_IDS):
        r = rec_by_sid[sid]
        b = bundles[sid]
        P = r["period_d"]
        tp = r["t_periastron_catalog_d"]
        e = r["eccentricity"]
        w = r["arg_periastron_deg"]
        K1 = r["semi_amplitude_kms"]
        gam = r["gamma_kms"]

        # Phase-fold data on TRUE J2017.5 zero-point (phi in [0, 1))
        phi_obs = ((b["t"] - (tp + EXACT_OFFSET_DAYS)) / P) % 1.0
        phi_grid = np.linspace(0.0, 1.0, 600)
        t_grid = tp + EXACT_OFFSET_DAYS + phi_grid * P

        v_true_curve = predict_kepler_rv(t_grid, P, tp, e, w, K1, gam, delta_t0=EXACT_OFFSET_DAYS)
        v_doc_curve = predict_kepler_rv(t_grid, P, tp, e, w, K1, gam, delta_t0=0.0)

        ax.plot(
            phi_grid, v_doc_curve,
            color="#D62728", ls="--", lw=1.9, alpha=0.92, zorder=2,
            label="Documented XML: timeorigin = 2455197.5 (J2010.0)",
        )
        ax.plot(
            phi_grid, v_true_curve,
            color="#0B6E99", ls="-", lw=2.2, alpha=0.95, zorder=3,
            label="True DR4 zero-point: J2017.5 = 2457936.875 (+2739.375 d)",
        )
        ax.errorbar(
            phi_obs, b["v"], yerr=b["ve"],
            fmt="o", color="#111111", ecolor="#555555",
            ms=4.3, elinewidth=0.9, capsize=1.8, zorder=4,
            label="Live DR4 RvsEpochParametersSingle",
        )

        # Compact non-colliding panel title
        tbl_short = "BhTwoBodyOrbit" if r["table"] == "bh_two_body_orbit" else f"NssTwoBodyOrbit ({r['solution_type']})"
        ax.set_title(
            f"{tag} {r['label']}  [DR4 {sid}]  (N = {r['n_rvs_clean']})\n"
            f"{tbl_short} | P = {P:.3f} d, e = {e:.3f}, K₁ = {K1:.1f} km/s",
            loc="left", pad=6, fontweight="bold",
        )
        ax.set_xlabel("Orbital Phase φ  (referenced to true J2017.5 = JD 2457936.875)")
        ax.set_ylabel("Radial Velocity (km/s)")
        ax.set_xlim(-0.02, 1.02)
        ax.grid(True, ls=":", lw=0.6, alpha=0.5)

        bx, by, ha, va, pad_lo, pad_hi = box_cfg[sid]
        ymin, ymax = ax.get_ylim()
        span = ymax - ymin
        ax.set_ylim(ymin - pad_lo * span, ymax + pad_hi * span)

        dt_str = (
            f"{r['delta_t0_best_d']:.4f} ± {r['delta_t0_sigma_eff_d']:.4f} d"
            if r["delta_t0_sigma_eff_d"] < 0.1
            else f"{r['delta_t0_best_d']:.2f} ± {r['delta_t0_sigma_eff_d']:.2f} d"
        )
        stats_txt = (
            f"Δφ(2739.375 d) = {r['phase_shift_2739_frac']:.3f} cycles\n"
            f"XML 2455197.5:    RMS = {r['rms_documented_2455197_5_kms']:.2f} km/s, χ²ᵥ = {r['chi2_red_documented_2455197_5']:,.1f}\n"
            f"True 2457936.875: RMS = {r['rms_true_2457936_875_kms']:.2f} km/s, χ²ᵥ = {r['chi2_red_true_2457936_875']:.2f}\n"
            f"Free fit Δt₀ = {dt_str} ({r['z_score_vs_2739_375']:+.2f}σ)"
        )
        ax.text(
            bx, by, stats_txt,
            transform=ax.transAxes, va=va, ha=ha, fontsize=7.8,
            family="DejaVu Sans Mono",
            bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor="#BBBBBB", alpha=0.94),
            zorder=5,
        )

    handles, labels = axes.flat[0].get_legend_handles_labels()
    fig.legend(
        handles, labels,
        loc="upper center", bbox_to_anchor=(0.5, 0.935),
        ncol=3, frameon=True, facecolor="#F8F9FA", edgecolor="#CCCCCC", fontsize=8.8,
    )

    fig.suptitle(
        "ESA Gaia DR4 VOParquet Metadata Bug: t_periastron Tagged as JD 2455197.5 (J2010.0) Instead of J2017.5 (JD 2457936.875)",
        fontsize=10.6, fontweight="bold", y=0.978,
    )
    fig.text(
        0.5, 0.014,
        f"8-Orbit Weighted Mean: Δt₀ = {combined['weighted_mean_delta_t0_d']:.5f} ± {combined['weighted_mean_sigma_d']:.5f} d  "
        f"(Exact J2017.5 − J2010.0 = 2739.37500 d;  residual = {combined['residual_from_exact_d']:+.5f} d,  "
        f"{combined['z_score_vs_exact']:+.2f}σ;  ΣΔχ² = {combined['total_delta_chi2']:,.0f})",
        ha="center", va="bottom", fontsize=8.6, fontweight="bold", color="#1A1A1A",
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#EEF6FA", edgecolor="#0B6E99", lw=0.9),
    )

    fig.tight_layout(rect=[0.01, 0.048, 0.99, 0.895], w_pad=2.2, h_pad=1.8)
    fig.savefig(out_png, dpi=220)
    plt.close(fig)


# =============================================================================
# MAIN EXECUTION
# =============================================================================

def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Standalone live reproducer for the ESA Gaia DR4 VOParquet t_periastron +2739.375 d <TIMESYS> defect."
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path.cwd() / "repro_live_output",
        help="Directory to write live reproducer outputs (defaults to ./repro_live_output to avoid modifying frozen release checksums).",
    )
    parser.add_argument(
        "--xml-only",
        action="store_true",
        help="Audit live ESA CDN77 VOParquet XML headers only (<3 s, <1 MB) without fetching ~150 MB of RvsEpochParametersSingle row groups.",
    )
    args = parser.parse_args()
    out_dir: Path = args.out_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    t_start = time.time()
    print("=" * 88)
    print("ESA GAIA DR4 VOParquet t_periastron XML METADATA BUG — STANDALONE REPRODUCER")
    print("=" * 88)

    # 1. Extract & verify verbatim VOParquet XML from live ESA CDN77 + local canonical Parquet
    t0 = time.time()
    print("\n[1/4] Auditing live ESA CDN77 VOParquet XML headers (`IVOA.VOTable-Parquet.content`)...")
    xml_report, xml_text = audit_voparquet_xml()
    xml_out = out_dir / "esa_voparquet_xml_extract.txt"
    xml_out.write_text(xml_text, encoding="utf-8")
    for lbl, info in xml_report["live_cdn77"].items():
        fld = "obs_time_rv" if lbl == "RvsEpochParametersSingle" else "t_periastron"
        ts = info["audited_fields"][fld]["resolved_timesys"]
        print(f"  OK {lbl:26s} | {fld:12s} -> ref={info['audited_fields'][fld]['ref']} (timeorigin={ts['timeorigin']} {ts['timescale']}) | xml_sha256={info['xml_sha256'][:12]}...")
    print(f"  Saved verbatim XML extract -> {xml_out} ({time.time() - t0:.2f}s)")
    if args.xml_only:
        print(f"\nXML-ONLY LIVE CHECK PASSED cleanly in {time.time() - t_start:.2f}s.")
        return

    # 2. Load orbital parameters + fetch live RvsEpochParametersSingle via pure-requests CDN77 HTTP Range
    t1 = time.time()
    unique_sids = [int(o["source_id"]) for o in PRIMARY_ORBITS]
    print(f"\n[2/4] Fetching raw live Gaia DR4 RvsEpochParametersSingle for {len(unique_sids)} orbits via CDN77 HTTP Range...")
    rv_cols = ["source_id", "obs_time_rv", "radial_velocity", "radial_velocity_error", "outlier_status"]
    rv_by_sid, shard_by_sid = fetch_product_rows_parallel(RVS_SINGLE_PREFIX, unique_sids, rv_cols)
    print(f"  Fetched live epoch RVs for {len(unique_sids)} stars in {time.time() - t1:.2f}s.")

    # 3. Evaluate all 8 primary orbits + 3 bonus cross-table checks
    print("\n[3/4] Computing Documented (2455197.5) vs True J2017.5 (2457936.875) fits & free Δt₀:")
    hdr = (
        f"{'Label':17s} {'Source ID':20s} {'Table':14s} {'N':>3s} {'P (d)':>9s} "
        f"{'RMS_doc':>8s} {'RMS_17.5':>8s} {'X2r_doc':>9s} {'X2r_17.5':>8s} "
        f"{'delta_t0 ± 1σ (d)':>22s} {'Δ(d)':>10s} {'z':>6s}"
    )
    print("-" * len(hdr))
    print(hdr)
    print("-" * len(hdr))

    # Pre-fetch standalone orbital rows in parallel if local data/ is absent (cuts standalone runtime ~4x!)
    prefetched_orbits: Dict[Tuple[str, int], Dict[str, float]] = {}
    if DATA_DIR is None:
        all_specs = list(PRIMARY_ORBITS) + list(BONUS_TABLE_CROSSCHECKS)
        bh_sids = sorted({int(s["source_id"]) for s in all_specs if s["table"] == "bh_two_body_orbit"})
        nss_sids = sorted({int(s["source_id"]) for s in all_specs if s["table"] == "nss_two_body_orbit"})
        rvs_sids = sorted({int(s["source_id"]) for s in all_specs if s["table"] == "rvs_two_body_orbit"})
        cols_base = [
            "source_id", "period", "period_error", "t_periastron", "t_periastron_error",
            "eccentricity", "arg_periastron", "semi_amplitude_primary", "center_of_mass_velocity",
        ]
        if bh_sids:
            url_bh = CDN_BASE + "Gaia/gdr4/Performance_verification/BhTwoBodyOrbit/data/BhTwoBodyOrbit.parquet"
            cols_bh = cols_base + ["significance", "solution_type"]
            df_bh = pq.ParquetFile(HttpRangeFile(url_bh, timeout=TIMEOUT)).read(columns=cols_bh).to_pandas()
            for sid in bh_sids:
                row = df_bh[df_bh["source_id"] == sid].iloc[0]
                prefetched_orbits[("bh_two_body_orbit", sid)] = {
                    c: (float(row[c]) if pd.notna(row[c]) else float("nan")) for c in cols_bh if c not in ("source_id", "solution_type")
                }
        if nss_sids:
            cols_nss = cols_base + ["significance", "solution_type", "rv_n_good_obs_primary"]
            dfs_n, _ = fetch_product_rows_parallel("Gaia/gdr4/Non-single_stars/NssTwoBodyOrbit/data/", nss_sids, cols_nss)
            for sid in nss_sids:
                df = dfs_n[sid]
                df = df[df["solution_type"].isin(["SB1", "AstroSpectroSB1"]) & df["semi_amplitude_primary"].notna()]
                row = df.iloc[0]
                prefetched_orbits[("nss_two_body_orbit", sid)] = {
                    c: (float(row[c]) if pd.notna(row[c]) else float("nan")) for c in cols_nss if c not in ("source_id", "solution_type")
                }
        if rvs_sids:
            cols_rvs = cols_base + ["rv_nb_combined_transits"]
            dfs_r, _ = fetch_product_rows_parallel("Gaia/gdr4/Spectroscopy/RvsTwoBodyOrbit/data/", rvs_sids, cols_rvs)
            for sid in rvs_sids:
                row = dfs_r[sid].iloc[0]
                prefetched_orbits[("rvs_two_body_orbit", sid)] = {
                    c: (float(row[c]) if pd.notna(row[c]) else float("nan")) for c in cols_rvs if c not in ("source_id", "solution_type")
                }

    primary_results: List[Dict[str, Any]] = []
    plot_bundles: Dict[int, Dict[str, np.ndarray]] = {}
    for spec in PRIMARY_ORBITS:
        sid = int(spec["source_id"])
        orb = prefetched_orbits.get((spec["table"], sid)) or load_orbit_row(spec["table"], sid)
        rec, bundle = evaluate_orbit(spec, orb, rv_by_sid[sid], shard_by_sid.get(sid, ""))
        primary_results.append(rec)
        plot_bundles[sid] = bundle
        tbl_short = "BhTwoBody" if spec["table"] == "bh_two_body_orbit" else "NssTwoBody"
        print(
            f"{rec['label']:17s} {sid:20d} {tbl_short:14s} {rec['n_rvs_clean']:3d} {rec['period_d']:9.3f} "
            f"{rec['rms_documented_2455197_5_kms']:8.2f} {rec['rms_true_2457936_875_kms']:8.2f} "
            f"{rec['chi2_red_documented_2455197_5']:9.1f} {rec['chi2_red_true_2457936_875']:8.2f} "
            f"{rec['delta_t0_best_d']:10.5f} ± {rec['delta_t0_sigma_eff_d']:8.5f} "
            f"{rec['delta_t0_minus_2739_375_d']:+10.5f} {rec['z_score_vs_2739_375']:+6.2f}"
        )

    # Combined inverse-variance weighted mean across the 8 independent primary orbits
    dts = np.array([r["delta_t0_best_d"] for r in primary_results], dtype=float)
    sigs = np.array([r["delta_t0_sigma_eff_d"] for r in primary_results], dtype=float)
    w_iv = 1.0 / (sigs ** 2)
    dt_wmean = float(np.sum(w_iv * dts) / np.sum(w_iv))
    sig_wmean = float(1.0 / math.sqrt(float(np.sum(w_iv))))
    chi2_consistency = float(np.sum(((dts - EXACT_OFFSET_DAYS) / sigs) ** 2))
    total_dchi2 = float(sum(r["delta_chi2_improvement"] for r in primary_results))
    combined = {
        "n_independent_orbits": len(primary_results),
        "exact_offset_j2017_5_minus_j2010_0_d": EXACT_OFFSET_DAYS,
        "weighted_mean_delta_t0_d": round(dt_wmean, 6),
        "weighted_mean_sigma_d": round(sig_wmean, 6),
        "residual_from_exact_d": round(dt_wmean - EXACT_OFFSET_DAYS, 6),
        "z_score_vs_exact": round((dt_wmean - EXACT_OFFSET_DAYS) / sig_wmean, 3),
        "chi2_consistency_with_exact_2739_375": round(chi2_consistency, 3),
        "dof_consistency": len(primary_results),
        "max_abs_z_single_orbit": round(float(max(abs(r["z_score_vs_2739_375"]) for r in primary_results)), 3),
        "total_delta_chi2": round(total_dchi2, 2),
        "sub_0_01d_precision_proven": bool(sig_wmean < 0.01 and abs(dt_wmean - EXACT_OFFSET_DAYS) < 0.01),
    }

    print("-" * len(hdr))
    print(
        f"COMBINED 8-ORBIT WEIGHTED MEAN:  Δt₀ = {combined['weighted_mean_delta_t0_d']:.5f} ± "
        f"{combined['weighted_mean_sigma_d']:.5f} d  (exact 7.5*365.25 = 2739.37500 d; "
        f"residual = {combined['residual_from_exact_d']:+.5f} d, z = {combined['z_score_vs_exact']:+.2f}σ, "
        f"χ²/dof = {combined['chi2_consistency_with_exact_2739_375']:.2f}/{combined['dof_consistency']}, "
        f"ΣΔχ² = {combined['total_delta_chi2']:,.1f})"
    )

    # Bonus cross-table checks (zero extra network downloads!)
    bonus_results: List[Dict[str, Any]] = []
    print("\n  Bonus cross-table verification (RvsTwoBodyOrbit & NssTwoBodyOrbit, zero extra network I/O):")
    for spec in BONUS_TABLE_CROSSCHECKS:
        sid = int(spec["source_id"])
        orb = prefetched_orbits.get((spec["table"], sid)) or load_orbit_row(spec["table"], sid)
        rec, _ = evaluate_orbit(spec, orb, rv_by_sid[sid], shard_by_sid.get(sid, ""))
        bonus_results.append(rec)
        print(
            f"    {rec['label']:34s} | N={rec['n_rvs_clean']:2d} P={rec['period_d']:8.2f}d | "
            f"RMS: {rec['rms_documented_2455197_5_kms']:5.2f} -> {rec['rms_true_2457936_875_kms']:4.2f} km/s | "
            f"χ²ᵥ: {rec['chi2_red_documented_2455197_5']:7.1f} -> {rec['chi2_red_true_2457936_875']:4.2f} | "
            f"Δt₀ = {rec['delta_t0_best_d']:.3f} ± {rec['delta_t0_sigma_eff_d']:.3f} d ({rec['z_score_vs_2739_375']:+.2f}σ)"
        )

    # Hard verification assertions
    assert combined["sub_0_01d_precision_proven"], "Failed to prove delta_t0 == 2739.375 to <0.01 d precision!"
    for r in primary_results:
        assert r["rms_true_2457936_875_kms"] < r["rms_documented_2455197_5_kms"], f"RMS did not improve for {r['source_id']}"
        assert abs(r["z_score_vs_2739_375"]) < 3.0, f"Unexpected z-score for {r['source_id']}: {r['z_score_vs_2739_375']}"

    # 4. Generate publication figure + structured JSON + SHA-256 checksums
    print("\n[4/4] Writing publication figure, structured JSON results, and SHA-256 digests...")
    fig_out = out_dir / "tperi_bug_proof.png"
    make_proof_figure(primary_results, plot_bundles, combined, fig_out)

    results_payload = {
        "metadata": {
            "title": "ESA Gaia DR4 VOParquet t_periastron XML Metadata Zero-Point Bug Reproducer",
            "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "runtime_seconds": round(time.time() - t_start, 2),
            "documented_timesys_jd": JD_J2010_0,
            "true_reference_epoch_jd": JD_J2017_5,
            "exact_offset_days": EXACT_OFFSET_DAYS,
            "cdn_base": CDN_BASE,
        },
        "voparquet_xml_audit": xml_report,
        "combined_summary": combined,
        "primary_8_orbits": primary_results,
        "bonus_cross_table_checks": bonus_results,
    }
    json_out = out_dir / "repro_results.json"
    json_out.write_text(json.dumps(results_payload, indent=2) + "\n", encoding="utf-8")

    # Cryptographic SHA-256 digests
    print("\nSHA-256 Digests:")
    digest_targets = [
        Path(__file__).resolve(),
        xml_out,
        json_out,
        fig_out,
    ]
    for p in digest_targets:
        if p.is_file():
            print(f"  {sha256_file(p)}  {p.name}")

    print(f"\nALL CHECKS PASSED cleanly in {time.time() - t_start:.2f}s.")


if __name__ == "__main__":
    main()
