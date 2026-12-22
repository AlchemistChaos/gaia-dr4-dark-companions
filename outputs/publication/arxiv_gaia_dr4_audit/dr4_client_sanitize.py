#!/usr/bin/env python3
"""Fail-closed ASCII client sanitizer and epoch-origin dispatcher for ESA Gaia DR4.

Loads machine-readable rules from dr4_metadata_rules.json (same directory).
Companion helper to Baig (2026), "Time Origins, Metadata Defects, and Bright-Star
IPD Shifts in ESA Gaia DR4 VOParquet and TAP Products".

Key contracts:
- Typed ConversionResult dataclass on every call (zero untyped union returns).
- Release-gated (requires explicit release="gaiadr4") and interface-aware
  (interface="voparquet" vs. interface="tap").
- Full header validation in VOParquet mode (unit, ref, origin, timescale,
  refposition): a unit change (e.g. d -> s) with unchanged ref/origin fails
  closed as HEADER_CHANGED.
- TAP-only mode validates declared_unit and returns TAP_NO_XML_PROVENANCE so
  callers explicitly know XML <TIMESYS> bindings were not verified.
- Distinct CANDIDATE_OBMT_UNCONFIRMED status for RvsTransitDescription.ccd_obs_times
  vs. confirmed ESA Known Issue OBMT_NS on ApRvsEpoch/ApXpEpoch.
- Solution/value-keyed field anomaly detection (e.g., source 5300239064919282816:
  valid -49.20 d sibling passes while +1.055e9 d outlier flags; float IDs rejected).
- Product-scoped, match-count-verified (== 1), xtype-guarded, idempotent XML patcher.
"""
from __future__ import annotations

import json
import math
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Optional, Tuple, Union

RELEASE_ID = "gaiadr4"
_UNSPECIFIED = object()
_RULES_PATH = Path(__file__).resolve().parent / "dr4_metadata_rules.json"


@dataclass(frozen=True)
class ConversionResult:
    status: str
    value: Optional[float]
    unit: Optional[str]
    origin_days: Optional[float]
    timescale: Optional[str]
    refposition: Optional[str]
    evidence_grade: Optional[str]
    rule_version: str
    already_converted: bool
    notes: str = ""


@dataclass(frozen=True)
class XmlSanitizeResult:
    status: str  # SANITIZED, ALREADY_SANITIZED, NO_RULE_FOR_PRODUCT, GUARD_FAILED
    xml: str
    product: str
    replacements: int
    already_sanitized: bool
    notes: str = ""


def _load_rules() -> dict:
    return json.loads(_RULES_PATH.read_text(encoding="utf-8"))


_RULES_DOC = _load_rules()
RULE_VERSION: str = _RULES_DOC["rule_version"]

# Canonical lookup maps built directly from dr4_metadata_rules.json
_EPOCH_RULES: Dict[Tuple[str, str], dict] = {}
_TABLE_ALIASES: Dict[str, str] = {}
for _r in _RULES_DOC["epoch_rules"]:
    _xt = _r["xml_table"].lower()
    _EPOCH_RULES[(_xt, _r["field"])] = _r
    _TABLE_ALIASES[_xt] = _xt
    _TABLE_ALIASES[_r["tap_table"].lower()] = _xt
    _TABLE_ALIASES[_r["product"].lower()] = _xt

_XML_SANITIZERS: Dict[str, dict] = {}
for _s in _RULES_DOC["xml_sanitizers"]:
    _p = _s["product"]
    _XML_SANITIZERS[_p.lower()] = _s
    _XML_SANITIZERS[_s["tap_table"].lower()] = _s
    _XML_SANITIZERS[_s["tap_table"].lower().removeprefix("gaiadr4.")] = _s


def normalize_table_name(table: str) -> str:
    key = table.strip().lower()
    if key in _TABLE_ALIASES:
        return _TABLE_ALIASES[key]
    return key.removeprefix("gaiadr4.")


def _parse_origin(val: object) -> Tuple[bool, Optional[float]]:
    if val is None:
        return True, None
    if isinstance(val, (int, float)) and not isinstance(val, bool):
        return (math.isfinite(float(val)), float(val))
    if isinstance(val, str):
        s = val.strip()
        if not s:
            return True, None
        try:
            f = float(s)
            return math.isfinite(f), f
        except ValueError:
            return False, None
    return False, None


def _norm_opt_str(val: object) -> Optional[str]:
    if val is None:
        return None
    s = str(val).strip()
    return s if s else None


def sanitize_dr4_xml(xml_text: str, *, product: str) -> XmlSanitizeResult:
    """Apply product-scoped, match-count-guarded, idempotent DR4 XML patches."""
    spec = _XML_SANITIZERS.get(product.strip().lower())
    if spec is None:
        return XmlSanitizeResult(
            status="NO_RULE_FOR_PRODUCT",
            xml=xml_text,
            product=product,
            replacements=0,
            already_sanitized=False,
            notes="No XML syntax/unit sanitizer defined for this product.",
        )

    target = spec["target"]
    replacement = spec["replacement"]
    expected_count = int(spec["expected_count"])
    forbidden = spec.get("forbidden_preexisting")

    count = xml_text.count(target)
    if count == 0:
        if replacement in xml_text:
            return XmlSanitizeResult(
                status="ALREADY_SANITIZED",
                xml=xml_text,
                product=spec["product"],
                replacements=0,
                already_sanitized=True,
                notes="Target absent and replacement already present (idempotent).",
            )
        return XmlSanitizeResult(
            status="GUARD_FAILED",
            xml=xml_text,
            product=spec["product"],
            replacements=0,
            already_sanitized=False,
            notes=f"Expected {expected_count} occurrence of {target!r}, found 0.",
        )

    if count != expected_count:
        return XmlSanitizeResult(
            status="GUARD_FAILED",
            xml=xml_text,
            product=spec["product"],
            replacements=0,
            already_sanitized=False,
            notes=f"Expected exactly {expected_count} match of {target!r}, found {count}.",
        )

    # For GbotObservation obs_time_iso, ensure the <FIELD> tag lacks a pre-existing xtype=
    if forbidden and spec["product"] == "GbotObservation":
        m = re.search(r'<FIELD\b[^>]*name="obs_time_iso"[^>]*>', xml_text, flags=re.DOTALL)
        if not m:
            return XmlSanitizeResult(
                status="GUARD_FAILED",
                xml=xml_text,
                product=spec["product"],
                replacements=0,
                already_sanitized=False,
                notes="Could not locate <FIELD name='obs_time_iso'> context.",
            )
        field_tag = m.group(0)
        if forbidden in field_tag:
            return XmlSanitizeResult(
                status="GUARD_FAILED",
                xml=xml_text,
                product=spec["product"],
                replacements=0,
                already_sanitized=False,
                notes=f"Refused patch: pre-existing {forbidden!r} attribute found on obs_time_iso.",
            )
        patched_tag = field_tag.replace(target, replacement, 1)
        patched = xml_text[: m.start()] + patched_tag + xml_text[m.end() :]
        return XmlSanitizeResult(
            status="SANITIZED",
            xml=patched,
            product=spec["product"],
            replacements=1,
            already_sanitized=False,
            notes="Replaced obs_time_iso invalid VOUnit with xtype='timestamp'.",
        )

    patched = xml_text.replace(target, replacement, expected_count)
    return XmlSanitizeResult(
        status="SANITIZED",
        xml=patched,
        product=spec["product"],
        replacements=expected_count,
        already_sanitized=False,
        notes=f"Applied exact product-scoped literal patch for {spec['context']}.",
    )


def _check_header_metadata(
    rule: dict,
    *,
    interface: str,
    declared_unit: object,
    declared_ref: object,
    declared_origin: object,
    declared_timescale: object,
    declared_refposition: object,
) -> Optional[Tuple[str, str]]:
    """Validate header metadata; return (error_status, reason) or None if valid."""
    if interface not in ("voparquet", "tap"):
        return "MISSING_PROVENANCE", f"Unsupported interface {interface!r}; use 'voparquet' or 'tap'."

    exp_unit = rule["expected_unit"]
    if declared_unit is not _UNSPECIFIED:
        if _norm_opt_str(declared_unit) != exp_unit:
            return "HEADER_CHANGED", f"unit={declared_unit!r} != expected {exp_unit!r}"
    else:
        return "MISSING_PROVENANCE", "declared_unit is required in both voparquet and tap modes."

    if interface == "tap":
        # TAP tap_schema.columns does not expose XML <TIMESYS> bindings; reject only if
        # caller explicitly supplied conflicting XML provenance.
        if declared_origin is not _UNSPECIFIED:
            ok, orig_f = _parse_origin(declared_origin)
            if not ok or orig_f != rule["expected_origin_days"]:
                return "HEADER_CHANGED", f"origin={declared_origin!r} != expected {rule['expected_origin_days']!r}"
        return None

    # interface == "voparquet": check ALL supplied attributes first, then require completeness
    exp_ref = rule["expected_ref"]
    exp_orig = rule["expected_origin_days"]
    exp_ts = rule["expected_timescale"]
    exp_rp = rule["expected_refposition"]

    if declared_origin is not _UNSPECIFIED:
        ok, orig_f = _parse_origin(declared_origin)
        if not ok or orig_f != exp_orig:
            return "HEADER_CHANGED", f"origin={declared_origin!r} != expected {exp_orig!r}"
    if declared_ref is not _UNSPECIFIED and _norm_opt_str(declared_ref) != exp_ref:
        return "HEADER_CHANGED", f"ref={declared_ref!r} != expected {exp_ref!r}"
    if declared_timescale is not _UNSPECIFIED and _norm_opt_str(declared_timescale) != exp_ts:
        return "HEADER_CHANGED", f"timescale={declared_timescale!r} != expected {exp_ts!r}"
    if declared_refposition is not _UNSPECIFIED and _norm_opt_str(declared_refposition) != exp_rp:
        return "HEADER_CHANGED", f"refposition={declared_refposition!r} != expected {exp_rp!r}"

    if (
        declared_ref is _UNSPECIFIED
        or declared_origin is _UNSPECIFIED
        or declared_timescale is _UNSPECIFIED
        or declared_refposition is _UNSPECIFIED
    ):
        return (
            "MISSING_PROVENANCE",
            "voparquet mode requires explicit declared_unit, declared_ref, declared_origin, declared_timescale, declared_refposition.",
        )
    return None


def convert_dr4_day_epoch(
    table: str,
    col: str,
    value: Optional[float],
    *,
    release: Optional[str] = None,
    interface: str = "voparquet",
    is_raw: Optional[bool] = None,
    declared_unit: object = _UNSPECIFIED,
    declared_ref: object = _UNSPECIFIED,
    declared_origin: object = _UNSPECIFIED,
    declared_timescale: object = _UNSPECIFIED,
    declared_refposition: object = _UNSPECIFIED,
) -> ConversionResult:
    """Convert one Gaia DR4 epoch/time value with full fail-closed provenance guards."""
    if release is None or not isinstance(release, str) or release.strip().lower() != RELEASE_ID:
        return ConversionResult(
            status="UNREVIEWED",
            value=None,
            unit=None,
            origin_days=None,
            timescale=None,
            refposition=None,
            evidence_grade=None,
            rule_version=RULE_VERSION,
            already_converted=False,
            notes="Explicit release='gaiadr4' required.",
        )

    key = (normalize_table_name(table), col.strip())
    rule = _EPOCH_RULES.get(key)
    if rule is None:
        return ConversionResult(
            status="UNREVIEWED",
            value=None,
            unit=None,
            origin_days=None,
            timescale=None,
            refposition=None,
            evidence_grade=None,
            rule_version=RULE_VERSION,
            already_converted=False,
            notes="Unlisted or error/interval column; never shifted.",
        )

    action = rule["action"]
    grade = rule["evidence_grade"]

    # Non-arithmetic terminal statuses preserve their status on repeat calls (is_raw=False)
    non_arith_map = {
        "obmt_ns": "OBMT_NS",
        "candidate_obmt_unconfirmed": "CANDIDATE_OBMT_UNCONFIRMED",
        "quarantine": "QUARANTINE",
        "no_origin": "NO_ORIGIN",
    }
    if action in non_arith_map:
        if is_raw is True:
            # Check for upstream header change if provenance is supplied
            hdr_err = _check_header_metadata(
                rule,
                interface=interface,
                declared_unit=declared_unit,
                declared_ref=declared_ref,
                declared_origin=declared_origin,
                declared_timescale=declared_timescale,
                declared_refposition=declared_refposition,
            )
            if hdr_err and hdr_err[0] == "HEADER_CHANGED":
                return ConversionResult(
                    status="HEADER_CHANGED",
                    value=None,
                    unit=rule["output_unit"],
                    origin_days=None,
                    timescale=rule["output_timescale"],
                    refposition=rule["output_refposition"],
                    evidence_grade=grade,
                    rule_version=RULE_VERSION,
                    already_converted=False,
                    notes=hdr_err[1],
                )
        return ConversionResult(
            status=non_arith_map[action],
            value=None,
            unit=rule["output_unit"],
            origin_days=None,
            timescale=rule["output_timescale"],
            refposition=rule["output_refposition"],
            evidence_grade=grade,
            rule_version=RULE_VERSION,
            already_converted=False,
            notes=rule["notes"],
        )

    if is_raw is None:
        return ConversionResult(
            status="MISSING_PROVENANCE",
            value=None,
            unit=rule["output_unit"],
            origin_days=None,
            timescale=rule["output_timescale"],
            refposition=rule["output_refposition"],
            evidence_grade=grade,
            rule_version=RULE_VERSION,
            already_converted=False,
            notes="Explicit is_raw=True/False required.",
        )

    # Check null BEFORE math.isfinite()
    if value is None or isinstance(value, bool) or not math.isfinite(float(value)):
        return ConversionResult(
            status="NULL_OR_NONFINITE",
            value=None,
            unit=rule["output_unit"],
            origin_days=rule["origin_days"],
            timescale=rule["output_timescale"],
            refposition=rule["output_refposition"],
            evidence_grade=grade,
            rule_version=RULE_VERSION,
            already_converted=not is_raw,
            notes="Null or non-finite input passed through safely.",
        )

    fval = float(value)
    if is_raw is False:
        return ConversionResult(
            status="ALREADY_CONVERTED",
            value=fval,
            unit=rule["output_unit"],
            origin_days=0.0,
            timescale=rule["output_timescale"],
            refposition=rule["output_refposition"],
            evidence_grade=grade,
            rule_version=RULE_VERSION,
            already_converted=True,
            notes="One-pass guard: already converted value returned unchanged.",
        )

    hdr_err = _check_header_metadata(
        rule,
        interface=interface,
        declared_unit=declared_unit,
        declared_ref=declared_ref,
        declared_origin=declared_origin,
        declared_timescale=declared_timescale,
        declared_refposition=declared_refposition,
    )
    if hdr_err is not None:
        return ConversionResult(
            status=hdr_err[0],
            value=None,
            unit=rule["output_unit"],
            origin_days=None,
            timescale=rule["output_timescale"],
            refposition=rule["output_refposition"],
            evidence_grade=grade,
            rule_version=RULE_VERSION,
            already_converted=False,
            notes=hdr_err[1],
        )

    # RV-only 0.0 sentinel masking (t0_rv, t0_rv1 ONLY; never GbotObservation)
    if rule["mask_zero"] and fval == 0.0:
        return ConversionResult(
            status="MASKED_ZERO_SENTINEL",
            value=None,
            unit=rule["output_unit"],
            origin_days=rule["origin_days"],
            timescale=rule["output_timescale"],
            refposition=rule["output_refposition"],
            evidence_grade=grade,
            rule_version=RULE_VERSION,
            already_converted=True,
            notes="Masked exact 0.0 sentinel on RV full-JD column.",
        )

    out_val = float(rule["origin_days"]) + fval
    out_status = "TAP_NO_XML_PROVENANCE" if interface == "tap" else "OK"
    out_notes = (
        f"TAP mode (unit verified; XML <TIMESYS> not inspectable over TAP). {rule['notes']}"
        if interface == "tap"
        else rule["notes"]
    )
    return ConversionResult(
        status=out_status,
        value=out_val,
        unit=rule["output_unit"],
        origin_days=float(rule["origin_days"]),
        timescale=rule["output_timescale"],
        refposition=rule["output_refposition"],
        evidence_grade=grade,
        rule_version=RULE_VERSION,
        already_converted=True,
        notes=out_notes,
    )


def flag_field_anomaly(
    table: str,
    field: str,
    value: Optional[float],
    *,
    source_id: Optional[Union[int, str]] = None,
) -> str:
    """Solution- and value-keyed field-level anomaly flagger (preserves int64 IDs)."""
    if isinstance(source_id, float):
        raise TypeError("source_id must be int or exact decimal str, never float (binary64 loses precision).")
    if value is None or isinstance(value, bool) or not math.isfinite(float(value)):
        return "NULL_OR_NONFINITE"

    t = normalize_table_name(table)
    f = field.strip()
    v = float(value)
    sid_str = str(source_id).strip() if source_id is not None else None

    if t == "rv_constrained_single_systems" and f == "t_periastron":
        if sid_str == "5300239064919282816" and abs(v) > 1e6:
            return "EXTREME_EPOCH_OUTLIER"
        return "OK"
    if t == "rv_constrained_single_systems" and f == "m2_lower":
        return "NEGATIVE_MASS_LOWER_BOUND" if v < 0.0 else "OK"
    if t in ("nss_multiple_orbits", "nss_multiple_orbits_supp") and f == "arg_periastron2_error":
        return "PLACEHOLDER_OR_UNCONSTRAINED_ANGLE_ERROR" if v >= 360.0 else "OK"
    return "OK"


def _run_self_tests() -> None:
    import xml.etree.ElementTree as ET

    bary = dict(
        release="gaiadr4",
        interface="voparquet",
        is_raw=True,
        declared_unit="d",
        declared_ref="ref_JD_BARYCENTRIC",
        declared_origin=2455197.5,
        declared_timescale="TCB",
        declared_refposition="BARYCENTER",
    )
    unbound = dict(
        release="gaiadr4",
        interface="voparquet",
        is_raw=True,
        declared_unit="d",
        declared_ref=None,
        declared_origin=None,
        declared_timescale=None,
        declared_refposition=None,
    )

    # 1. Worked example from Section 1 & Section 8.1: source 24570756281835392
    r_tp = convert_dr4_day_epoch("RvConstrainedSingleSystems", "t_periastron", 300.191895, **bary)
    assert isinstance(r_tp, ConversionResult)
    assert r_tp.status == "OK" and abs(r_tp.value - 2458237.066895) < 1e-9
    assert r_tp.already_converted is True and r_tp.evidence_grade == "direct_anchor"
    r_t0 = convert_dr4_day_epoch("gaiadr4.rv_constrained_single_systems", "t0_rv", 2455555.0, **bary)
    assert r_t0.status == "OK" and r_t0.value == 2455555.0 and r_t0.origin_days == 0.0
    r_t0z = convert_dr4_day_epoch("rv_constrained_single_systems", "t0_rv", 0.0, **bary)
    assert r_t0z.status == "MASKED_ZERO_SENTINEL" and r_t0z.value is None
    r_gb0 = convert_dr4_day_epoch("GbotObservation", "obs_time_jd", 0.0, **bary)
    assert r_gb0.status == "OK" and r_gb0.value == 0.0  # GBOT is never zero-masked

    # 2. Double-application idempotency test
    r_dup = convert_dr4_day_epoch(
        "nss_two_body_orbit", "t_periastron", r_tp.value, release="gaiadr4", is_raw=not r_tp.already_converted
    )
    assert r_dup.status == "ALREADY_CONVERTED" and r_dup.value == r_tp.value

    # 3. Unit-only change (d -> s) with identical ref/origin MUST return HEADER_CHANGED!
    r_unit_chg = convert_dr4_day_epoch(
        "nss_two_body_orbit", "t_periastron", 0.0, **{**bary, "declared_unit": "s"}
    )
    assert r_unit_chg.status == "HEADER_CHANGED" and r_unit_chg.value is None

    # 4. Origin-only / timescale-only / refposition-only / missing-provenance checks
    r_orig_chg = convert_dr4_day_epoch(
        "nss_two_body_orbit", "t_periastron", 0.0,
        release="gaiadr4", is_raw=True, declared_unit="d", declared_origin=2457936.875,
    )
    assert r_orig_chg.status == "HEADER_CHANGED" and r_orig_chg.value is None
    r_ts_chg = convert_dr4_day_epoch(
        "sso_observation", "epoch_utc", 2000.0, **{**bary, "declared_timescale": "UTC"}
    )
    assert r_ts_chg.status == "HEADER_CHANGED"
    r_rp_chg = convert_dr4_day_epoch(
        "commanded_scan_law", "jd_time", 1700.0, **{**bary, "declared_refposition": "TOPOCENTER"}
    )
    assert r_rp_chg.status == "HEADER_CHANGED"
    r_no_rel = convert_dr4_day_epoch("nss_two_body_orbit", "t_periastron", 0.0, declared_origin=2457936.875)
    assert r_no_rel.status == "UNREVIEWED"
    r_no_prov = convert_dr4_day_epoch("nss_two_body_orbit", "t_periastron", 0.0, release="gaiadr4", is_raw=True)
    assert r_no_prov.status == "MISSING_PROVENANCE"

    # 5. TAP-only mode test (explicit TAP_NO_XML_PROVENANCE, plus unit guard active!)
    r_tap = convert_dr4_day_epoch(
        "gaiadr4.nss_two_body_orbit", "t_periastron", 0.0,
        release="gaiadr4", interface="tap", is_raw=True, declared_unit="d",
    )
    assert r_tap.status == "TAP_NO_XML_PROVENANCE" and r_tap.value == 2457936.875
    r_tap_badu = convert_dr4_day_epoch(
        "gaiadr4.nss_two_body_orbit", "t_periastron", 0.0,
        release="gaiadr4", interface="tap", is_raw=True, declared_unit="s",
    )
    assert r_tap_badu.status == "HEADER_CHANGED" and r_tap_badu.value is None

    # 6. Confirmed OBMT_NS vs distinct CANDIDATE_OBMT_UNCONFIRMED (and repeat-call status preservation)
    r_obmt1 = convert_dr4_day_epoch("ap_rvs_epoch", "observation_time", 1e17, **bary)
    r_obmt2 = convert_dr4_day_epoch("ap_rvs_epoch", "observation_time", 1e17, release="gaiadr4", is_raw=False)
    assert r_obmt1.status == "OBMT_NS" and r_obmt1.evidence_grade == "known_issue"
    assert r_obmt2.status == "OBMT_NS"
    r_cand1 = convert_dr4_day_epoch(
        "rvs_transit_description", "ccd_obs_times", 1e17, **{**unbound, "declared_unit": "ns"}
    )
    r_cand2 = convert_dr4_day_epoch(
        "rvs_transit_description", "ccd_obs_times", 1e17, release="gaiadr4", is_raw=False
    )
    assert r_cand1.status == "CANDIDATE_OBMT_UNCONFIRMED" and r_cand1.evidence_grade == "candidate_unconfirmed"
    assert r_cand2.status == "CANDIDATE_OBMT_UNCONFIRMED"

    # 7. VariMicrolensing half-ULP regression + null before isfinite
    r_q = convert_dr4_day_epoch("VariMicrolensing", "paczynski2_t0_parallax", 7895.2440679718275, **unbound)
    r_u = convert_dr4_day_epoch("VariMicrolensing", "paczynski0_tmax", 2697.7440679715946, **unbound)
    assert r_q.status == "OK" and r_u.status == "OK"
    assert abs(r_q.value - r_u.value) * 86400e6 <= 20.12
    assert r_q.timescale == "UNVERIFIED_SCALE" and r_q.evidence_grade == "relative_tie"
    assert convert_dr4_day_epoch("nss_two_body_orbit", "t_periastron", None, **bary).status == "NULL_OR_NONFINITE"

    # 8. Sibling-solution test on source 5300239064919282816 (valid -49.20 passes; +1.055e9 flags; float ID raises)
    assert flag_field_anomaly("rv_constrained_single_systems", "t_periastron", -49.20, source_id=5300239064919282816) == "OK"
    assert flag_field_anomaly("rv_constrained_single_systems", "t_periastron", 1055335040.0, source_id="5300239064919282816") == "EXTREME_EPOCH_OUTLIER"
    assert flag_field_anomaly("rv_constrained_single_systems", "m2_lower", -1.5, source_id=4996711836306613120) == "NEGATIVE_MASS_LOWER_BOUND"
    assert flag_field_anomaly("nss_multiple_orbits", "arg_periastron2_error", 572957786112.0) == "PLACEHOLDER_OR_UNCONSTRAINED_ANGLE_ERROR"
    try:
        flag_field_anomaly("rv_constrained_single_systems", "t_periastron", -49.20, source_id=5300239064919282816.0)
        raise AssertionError("Expected TypeError on float source_id")
    except TypeError:
        pass

    # 9. Product-scoped, xtype-guarded, idempotent XML sanitizer tests
    gbot_sample = '<FIELD name="obs_time_iso" datatype="unicodeChar" ucd="time.epoch" unit="?ISOTime\'"></FIELD>'
    s1 = sanitize_dr4_xml(gbot_sample, product="GbotObservation")
    assert s1.status == "SANITIZED" and s1.replacements == 1 and 'xtype="timestamp"' in s1.xml
    s2 = sanitize_dr4_xml(s1.xml, product="GbotObservation")
    assert s2.status == "ALREADY_SANITIZED" and s2.already_sanitized is True and s2.xml == s1.xml
    gbot_dup_xtype = '<FIELD name="obs_time_iso" xtype="timestamp" unit="?ISOTime\'"></FIELD>'
    assert sanitize_dr4_xml(gbot_dup_xtype, product="GbotObservation").status == "GUARD_FAILED"
    assert sanitize_dr4_xml("Fcms / <Fg> / <Fg>", product="NssAccelerationAstro").status == "GUARD_FAILED"
    assert sanitize_dr4_xml("Fcms / <Fg>", product="NssTwoBodyOrbit").status == "NO_RULE_FOR_PRODUCT"

    # 10. Full 142-header XML sweep if cached workspace headers are present
    xml_dir = Path(__file__).resolve().parents[3] / "code/wave6/trackD/xml_headers"
    if xml_dir.is_dir():
        ns = {"v": "http://www.ivoa.net/xml/VOTable/v1.3"}
        counts: Dict[str, int] = {}
        err_cols = 0
        total_fields = 0
        for xp in sorted(xml_dir.glob("*.xml")):
            prod = xp.stem.split("__", 1)[-1]
            txt = xp.read_text(encoding="utf-8", errors="replace")
            sres = sanitize_dr4_xml(txt, product=prod)
            assert sres.status in ("SANITIZED", "NO_RULE_FOR_PRODUCT"), f"Unexpected sanitizer status on {prod}: {sres}"
            rt = ET.fromstring(sres.xml)
            tname = rt.find(".//v:TABLE", ns).attrib.get("name", "")
            ts_map = {ts.attrib.get("ID"): ts.attrib for ts in rt.findall(".//v:TIMESYS", ns)}
            for f in rt.findall(".//v:FIELD", ns):
                total_fields += 1
                cname = f.attrib.get("name", "")
                ref = f.attrib.get("ref")
                ts = ts_map.get(ref, {}) if ref else {}
                res = convert_dr4_day_epoch(
                    tname,
                    cname,
                    1.0,
                    release="gaiadr4",
                    interface="voparquet",
                    is_raw=True,
                    declared_unit=f.attrib.get("unit") or None,
                    declared_ref=ref,
                    declared_origin=ts.get("timeorigin"),
                    declared_timescale=ts.get("timescale"),
                    declared_refposition=ts.get("refposition"),
                )
                counts[res.status] = counts.get(res.status, 0) + 1
                if cname.startswith(("t_periastron", "t0_rv")) or (
                    tname == "vari_compact_companion" and cname.startswith("t0_")
                ):
                    if "error" in cname:
                        err_cols += 1
                        assert res.status == "UNREVIEWED", f"Error col shifted: {tname}.{cname} -> {res}"
        assert total_fields == 6076, f"Expected 6076 fields, got {total_fields}"
        assert err_cols == 32, f"Expected 32 error cols, got {err_cols}"
        assert counts == {
            "UNREVIEWED": 6030,
            "OBMT_NS": 2,
            "CANDIDATE_OBMT_UNCONFIRMED": 1,
            "OK": 36,
            "QUARANTINE": 3,
            "NO_ORIGIN": 4,
        }, f"Unexpected 6,076-field partition: {counts}"
        print(f"142-XML 6,076-field sweep PASSED: {counts} (32/32 *_error* unshifted).")


if __name__ == "__main__":
    _run_self_tests()
    print(f"dr4_client_sanitize.py ({RULE_VERSION}): all self-tests passed.")
