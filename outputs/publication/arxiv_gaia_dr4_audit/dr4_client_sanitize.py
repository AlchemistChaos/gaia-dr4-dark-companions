#!/usr/bin/env python3
"""Fail-closed ASCII client sanitizer and epoch-origin dispatcher for ESA Gaia DR4.

Loads machine-readable rules from dr4_metadata_rules.json and validates them
against dr4_metadata_rules.schema.json at module load time (including Draft
2020-12 conditional constraints and composite key uniqueness). Companion helper
to Baig (2026), "Time Origins, Metadata Defects, and Bright-Star IPD Shifts in
ESA Gaia DR4 VOParquet and TAP Products".

Key contracts (Pass-5 final hardened):
- Scalar elementwise API: passing non-scalar values (e.g., list/ndarray from
  array columns such as RvsTransitDescription.ccd_obs_times) fails closed with
  NON_SCALAR_INPUT rather than raising TypeError. Callers iterate elementwise.
- Typed ConversionResult dataclass on every call (zero untyped union returns),
  recording table_key, field_name, original_origin_days, and provenance.
- Explicit release gate (release="gaiadr4"), explicit interface validation
  ("voparquet" or "tap"; invalid -> UNSUPPORTED_INTERFACE), and explicit
  3-state input provenance enum:
    * "raw_catalog": rejects prior is not None (INVALID_PRIOR_IN_RAW_MODE);
      validates header metadata -> scalar/null/finiteness -> action dispatch.
    * "converted_by_helper": rejects non-arithmetic actions (INVALID_INPUT_STATE);
      when prior is supplied, verifies prior matches the exact normalized
      (table, field), rule_version, compatible status, and value
      (PRIOR_MISMATCH on any mismatch), preserves MASKED_ZERO_SENTINEL without
      emitting 0.0, and preserves prior.original_origin_days and TAP warning
      provenance; when prior is None, marks provenance="caller_asserted".
    * "client_applied_xml": refuses third-party XML-shifted values
      (CLIENT_SHIFTED_UNSAFE, value=None).
- Separate flag_field_anomaly() routine: strict integral or ASCII decimal str
  source_id check (rejects float / np.float32), exact equality == 572957786112.0
  for CANDIDATE_SENTINEL_ANGLE_ERROR vs. complementary LARGE_ANGLE_ERROR_REVIEW.
- Product-scoped, parsed-attribute-guarded, reparsed, idempotent XML patcher.
"""
from __future__ import annotations

import json
import math
import numbers
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Optional, Tuple, Union

RELEASE_ID = "gaiadr4"
VALID_INTERFACES = ("voparquet", "tap")
VALID_INPUT_STATES = ("raw_catalog", "converted_by_helper", "client_applied_xml")
_UNSPECIFIED = object()
_HERE = Path(__file__).resolve().parent
_RULES_PATH = _HERE / "dr4_metadata_rules.json"
_SCHEMA_PATH = _HERE / "dr4_metadata_rules.schema.json"

_NON_ARITH_STATUS = {
    "obmt_ns": "OBMT_NS",
    "candidate_obmt_unconfirmed": "CANDIDATE_OBMT_UNCONFIRMED",
    "quarantine": "QUARANTINE",
    "no_origin": "NO_ORIGIN",
}
_EXACT_SENTINEL_DEG = 572957786112.0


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
    table_key: Optional[str] = None
    field_name: Optional[str] = None
    original_origin_days: Optional[float] = None
    provenance: Optional[str] = None
    notes: str = ""


@dataclass(frozen=True)
class XmlSanitizeResult:
    status: str  # SANITIZED, ALREADY_SANITIZED, NO_RULE_FOR_PRODUCT, GUARD_FAILED
    xml: str
    product: str
    replacements: int
    already_sanitized: bool
    notes: str = ""


def _parse_origin(val: object) -> Tuple[bool, Optional[float]]:
    """Coerce declared_origin from ElementTree str or astropy float to float."""
    if val is None:
        return True, None
    if isinstance(val, bool):
        return False, None
    if isinstance(val, numbers.Real):
        f = float(val)
        return math.isfinite(f), f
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


def _check_scalar_value(value: object) -> Tuple[str, Optional[float]]:
    """Classify scalar input strictly: ('OK', float), ('NULL_OR_NONFINITE', None), or ('NON_SCALAR_INPUT', None)."""
    if value is None:
        return "NULL_OR_NONFINITE", None
    if isinstance(value, bool):
        return "NON_SCALAR_INPUT", None
    if isinstance(value, numbers.Real):
        f = float(value)
        if not math.isfinite(f):
            return "NULL_OR_NONFINITE", None
        return "OK", f
    return "NON_SCALAR_INPUT", None


def validate_rules_against_schema(
    rules_doc: Optional[dict] = None,
    schema_doc: Optional[dict] = None,
) -> None:
    """Validate dr4_metadata_rules.json against Draft 2020-12 schema including allOf/if/then and key uniqueness."""
    doc = _RULES_DOC if rules_doc is None else rules_doc
    schema = json.loads(_SCHEMA_PATH.read_text(encoding="utf-8")) if schema_doc is None else schema_doc

    def _matches_type(val: object, spec_type: Union[str, list]) -> bool:
        allowed = [spec_type] if isinstance(spec_type, str) else list(spec_type)
        for t in allowed:
            if t == "null" and val is None:
                return True
            if t == "boolean" and isinstance(val, bool):
                return True
            if t == "integer" and isinstance(val, int) and not isinstance(val, bool):
                return True
            if t == "number" and isinstance(val, (int, float)) and not isinstance(val, bool):
                return True
            if t == "string" and isinstance(val, str):
                return True
            if t == "array" and isinstance(val, list):
                return True
            if t == "object" and isinstance(val, dict):
                return True
        return False

    def _node_valid(val: object, sch: dict) -> bool:
        try:
            _check_node(val, sch, "<cond>")
            return True
        except AssertionError:
            return False

    def _check_node(val: object, sch: dict, path: str) -> None:
        if "type" in sch and not _matches_type(val, sch["type"]):
            raise AssertionError(f"{path}: expected type {sch['type']}, got {type(val).__name__}")
        if "const" in sch and val != sch["const"]:
            raise AssertionError(f"{path}: expected const {sch['const']!r}, got {val!r}")
        if "enum" in sch and val not in sch["enum"]:
            raise AssertionError(f"{path}: value {val!r} not in enum {sch['enum']}")
        if isinstance(val, str):
            if "minLength" in sch and len(val) < sch["minLength"]:
                raise AssertionError(f"{path}: string shorter than minLength {sch['minLength']}")
            if "pattern" in sch and re.search(sch["pattern"], val) is None:
                raise AssertionError(f"{path}: {val!r} fails pattern {sch['pattern']!r}")
        if isinstance(val, (int, float)) and not isinstance(val, bool):
            if "minimum" in sch and val < sch["minimum"]:
                raise AssertionError(f"{path}: {val} < minimum {sch['minimum']}")
        if isinstance(val, dict):
            for k in sch.get("required", []):
                if k not in val:
                    raise AssertionError(f"{path}: missing required key {k!r}")
            props = sch.get("properties", {})
            if sch.get("additionalProperties") is False:
                extra = set(val.keys()) - set(props.keys())
                if extra:
                    raise AssertionError(f"{path}: unexpected extra keys {sorted(extra)}")
            for k, v in val.items():
                if k in props:
                    _check_node(v, props[k], f"{path}.{k}")
        if isinstance(val, list):
            if "minItems" in sch and len(val) < sch["minItems"]:
                raise AssertionError(f"{path}: fewer than {sch['minItems']} items")
            item_sch = sch.get("items")
            if item_sch:
                for i, item in enumerate(val):
                    _check_node(item, item_sch, f"{path}[{i}]")
        if "if" in sch:
            if _node_valid(val, sch["if"]):
                if "then" in sch:
                    _check_node(val, sch["then"], f"{path}(then)")
            elif "else" in sch:
                _check_node(val, sch["else"], f"{path}(else)")
        for idx, sub in enumerate(sch.get("allOf", [])):
            _check_node(val, sub, f"{path}.allOf[{idx}]")

    _check_node(doc, schema, "$")
    for sec, n_decl in doc["counts"].items():
        if len(doc[sec]) != n_decl:
            raise AssertionError(f"counts.{sec}={n_decl} != len({sec})={len(doc[sec])}")

    # Enforce unique normalized (xml_table, field) keys before map construction
    seen_keys = set()
    for i, r in enumerate(doc["epoch_rules"]):
        k = (r["xml_table"].strip().lower(), r["field"].strip())
        if k in seen_keys:
            raise AssertionError(f"Duplicate normalized epoch_rules key at index {i}: {k}")
        seen_keys.add(k)


def _load_and_validate_rules() -> dict:
    doc = json.loads(_RULES_PATH.read_text(encoding="utf-8"))
    validate_rules_against_schema(doc)
    return doc


_RULES_DOC = _load_and_validate_rules()
RULE_VERSION: str = _RULES_DOC["rule_version"]

# Canonical lookup maps built strictly after runtime schema + uniqueness validation
_EPOCH_RULES: Dict[Tuple[str, str], dict] = {}
_TABLE_ALIASES: Dict[str, str] = {}
for _r in _RULES_DOC["epoch_rules"]:
    _xt = _r["xml_table"].strip().lower()
    _EPOCH_RULES[(_xt, _r["field"].strip())] = _r
    _TABLE_ALIASES[_xt] = _xt
    _TABLE_ALIASES[_r["tap_table"].strip().lower()] = _xt
    _TABLE_ALIASES[_r["product"].strip().lower()] = _xt

_XML_SANITIZERS: Dict[str, dict] = {}
for _s in _RULES_DOC["xml_sanitizers"]:
    _p = _s["product"].strip()
    _XML_SANITIZERS[_p.lower()] = _s
    _XML_SANITIZERS[_s["tap_table"].strip().lower()] = _s
    _XML_SANITIZERS[_s["tap_table"].strip().lower().removeprefix("gaiadr4.")] = _s


def normalize_table_name(table: str) -> str:
    key = table.strip().lower()
    if key in _TABLE_ALIASES:
        return _TABLE_ALIASES[key]
    return key.removeprefix("gaiadr4.")


def sanitize_dr4_xml(xml_text: str, *, product: str) -> XmlSanitizeResult:
    """Apply product-scoped, parsed-attribute-guarded, reparsed, idempotent DR4 XML patches."""
    import xml.etree.ElementTree as ET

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

    if spec["product"] == "GbotObservation":
        try:
            rt = ET.fromstring(xml_text)
        except ET.ParseError as exc:
            return XmlSanitizeResult(
                status="GUARD_FAILED",
                xml=xml_text,
                product=spec["product"],
                replacements=0,
                already_sanitized=False,
                notes=f"Refused patch: GbotObservation XML failed initial parse ({exc}).",
            )
        fields = [
            el for el in rt.iter()
            if el.tag.endswith("FIELD") and el.attrib.get("name") == "obs_time_iso"
        ]
        if len(fields) != 1:
            return XmlSanitizeResult(
                status="GUARD_FAILED",
                xml=xml_text,
                product=spec["product"],
                replacements=0,
                already_sanitized=False,
                notes=f"Expected exactly 1 <FIELD name='obs_time_iso'>, found {len(fields)}.",
            )
        f_el = fields[0]
        has_xtype = "xtype" in f_el.attrib
        cur_unit = f_el.attrib.get("unit")
        if cur_unit != "?ISOTime'":
            if has_xtype and f_el.attrib.get("xtype") == "timestamp" and cur_unit is None:
                return XmlSanitizeResult(
                    status="ALREADY_SANITIZED",
                    xml=xml_text,
                    product=spec["product"],
                    replacements=0,
                    already_sanitized=True,
                    notes="obs_time_iso already carries xtype='timestamp' with invalid unit removed.",
                )
            return XmlSanitizeResult(
                status="GUARD_FAILED",
                xml=xml_text,
                product=spec["product"],
                replacements=0,
                already_sanitized=False,
                notes=f"Unexpected obs_time_iso attributes: unit={cur_unit!r}, xtype={f_el.attrib.get('xtype')!r}.",
            )
        if has_xtype:
            return XmlSanitizeResult(
                status="GUARD_FAILED",
                xml=xml_text,
                product=spec["product"],
                replacements=0,
                already_sanitized=False,
                notes=f"Refused patch: obs_time_iso already carries parsed attribute xtype={f_el.attrib.get('xtype')!r}.",
            )

        tag_matches = list(re.finditer(r'<FIELD\b[^>]*\bname\s*=\s*"obs_time_iso"[^>]*>', xml_text, flags=re.DOTALL))
        if len(tag_matches) != 1:
            return XmlSanitizeResult(
                status="GUARD_FAILED",
                xml=xml_text,
                product=spec["product"],
                replacements=0,
                already_sanitized=False,
                notes=f"Expected 1 literal <FIELD name='obs_time_iso'> opening tag, found {len(tag_matches)}.",
            )
        m = tag_matches[0]
        field_tag = m.group(0)
        patched_tag, n_sub = re.subn(r'\bunit\s*=\s*"\?ISOTime\'"', replacement, field_tag, count=2)
        if n_sub != 1 or patched_tag == field_tag:
            return XmlSanitizeResult(
                status="GUARD_FAILED",
                xml=xml_text,
                product=spec["product"],
                replacements=0,
                already_sanitized=False,
                notes=f"Expected exactly 1 replacement inside obs_time_iso tag, performed {n_sub}.",
            )
        patched = xml_text[: m.start()] + patched_tag + xml_text[m.end() :]
        try:
            rt2 = ET.fromstring(patched)
        except ET.ParseError as exc:
            return XmlSanitizeResult(
                status="GUARD_FAILED",
                xml=xml_text,
                product=spec["product"],
                replacements=0,
                already_sanitized=False,
                notes=f"Post-patch XML reparse failed ({exc}).",
            )
        fields2 = [
            el for el in rt2.iter()
            if el.tag.endswith("FIELD") and el.attrib.get("name") == "obs_time_iso"
        ]
        if len(fields2) != 1 or fields2[0].attrib.get("xtype") != "timestamp" or "unit" in fields2[0].attrib:
            return XmlSanitizeResult(
                status="GUARD_FAILED",
                xml=xml_text,
                product=spec["product"],
                replacements=0,
                already_sanitized=False,
                notes="Post-patch obs_time_iso attribute verification failed.",
            )
        return XmlSanitizeResult(
            status="SANITIZED",
            xml=patched,
            product=spec["product"],
            replacements=1,
            already_sanitized=False,
            notes="Replaced obs_time_iso invalid VOUnit with xtype='timestamp' and verified reparse.",
        )

    count = xml_text.count(target)
    if count == 0:
        if replacement in xml_text:
            try:
                ET.fromstring(xml_text)
            except ET.ParseError as exc:
                return XmlSanitizeResult(
                    status="GUARD_FAILED",
                    xml=xml_text,
                    product=spec["product"],
                    replacements=0,
                    already_sanitized=False,
                    notes=f"Target absent but XML still fails parse ({exc}).",
                )
            return XmlSanitizeResult(
                status="ALREADY_SANITIZED",
                xml=xml_text,
                product=spec["product"],
                replacements=0,
                already_sanitized=True,
                notes="Target absent, replacement present, and XML parses cleanly.",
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

    patched = xml_text.replace(target, replacement, expected_count)
    if patched == xml_text:
        return XmlSanitizeResult(
            status="GUARD_FAILED",
            xml=xml_text,
            product=spec["product"],
            replacements=0,
            already_sanitized=False,
            notes="No actual replacement occurred.",
        )
    try:
        ET.fromstring(patched)
    except ET.ParseError as exc:
        return XmlSanitizeResult(
            status="GUARD_FAILED",
            xml=xml_text,
            product=spec["product"],
            replacements=0,
            already_sanitized=False,
            notes=f"Post-patch XML reparse failed ({exc}).",
        )
    return XmlSanitizeResult(
        status="SANITIZED",
        xml=patched,
        product=spec["product"],
        replacements=expected_count,
        already_sanitized=False,
        notes=f"Applied exact product-scoped literal patch for {spec['context']} and verified reparse.",
    )


def check_header_metadata(
    rule: dict,
    *,
    interface: str,
    declared_unit: object,
    declared_ref: object = _UNSPECIFIED,
    declared_origin: object = _UNSPECIFIED,
    declared_timescale: object = _UNSPECIFIED,
    declared_refposition: object = _UNSPECIFIED,
) -> Optional[Tuple[str, str]]:
    """Validate header metadata; return (error_status, reason) or None if valid."""
    if interface not in VALID_INTERFACES:
        return "UNSUPPORTED_INTERFACE", f"Unsupported interface {interface!r}; use 'voparquet' or 'tap'."

    exp_unit = rule["expected_unit"]
    if declared_unit is _UNSPECIFIED:
        return "MISSING_PROVENANCE", "declared_unit is required in both voparquet and tap modes."
    if _norm_opt_str(declared_unit) != exp_unit:
        return "HEADER_CHANGED", f"unit={declared_unit!r} != expected {exp_unit!r}"

    if declared_origin is not _UNSPECIFIED:
        ok, orig_f = _parse_origin(declared_origin)
        if not ok or orig_f != rule["expected_origin_days"]:
            return "HEADER_CHANGED", f"origin={declared_origin!r} != expected {rule['expected_origin_days']!r}"
    if declared_ref is not _UNSPECIFIED and _norm_opt_str(declared_ref) != rule["expected_ref"]:
        return "HEADER_CHANGED", f"ref={declared_ref!r} != expected {rule['expected_ref']!r}"
    if declared_timescale is not _UNSPECIFIED and _norm_opt_str(declared_timescale) != rule["expected_timescale"]:
        return "HEADER_CHANGED", f"timescale={declared_timescale!r} != expected {rule['expected_timescale']!r}"
    if declared_refposition is not _UNSPECIFIED and _norm_opt_str(declared_refposition) != rule["expected_refposition"]:
        return "HEADER_CHANGED", f"refposition={declared_refposition!r} != expected {rule['expected_refposition']!r}"

    if interface == "tap":
        return None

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
    value: object,
    *,
    release: Optional[str] = None,
    interface: str = "voparquet",
    input_state: str = "raw_catalog",
    prior: Optional[ConversionResult] = None,
    declared_unit: object = _UNSPECIFIED,
    declared_ref: object = _UNSPECIFIED,
    declared_origin: object = _UNSPECIFIED,
    declared_timescale: object = _UNSPECIFIED,
    declared_refposition: object = _UNSPECIFIED,
) -> ConversionResult:
    """Convert one scalar Gaia DR4 epoch/time value with fail-closed provenance guards.

    Array-valued columns such as RvsTransitDescription.ccd_obs_times must be passed
    elementwise; passing a list/ndarray returns NON_SCALAR_INPUT safely.
    """
    if not isinstance(release, str) or release.strip().lower() != RELEASE_ID:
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

    if not isinstance(input_state, str) or input_state not in VALID_INPUT_STATES:
        return ConversionResult(
            status="INVALID_INPUT_STATE",
            value=None,
            unit=None,
            origin_days=None,
            timescale=None,
            refposition=None,
            evidence_grade=None,
            rule_version=RULE_VERSION,
            already_converted=False,
            notes=f"input_state must be one of {VALID_INPUT_STATES}; got {input_state!r}.",
        )

    if input_state == "client_applied_xml":
        return ConversionResult(
            status="CLIENT_SHIFTED_UNSAFE",
            value=None,
            unit=None,
            origin_days=None,
            timescale=None,
            refposition=None,
            evidence_grade=None,
            rule_version=RULE_VERSION,
            already_converted=False,
            notes="Refused value pre-shifted by downstream XML <TIMESYS> application; reload raw catalog column.",
        )

    if not isinstance(interface, str) or interface not in VALID_INTERFACES:
        return ConversionResult(
            status="UNSUPPORTED_INTERFACE",
            value=None,
            unit=None,
            origin_days=None,
            timescale=None,
            refposition=None,
            evidence_grade=None,
            rule_version=RULE_VERSION,
            already_converted=False,
            notes=f"Unsupported interface {interface!r}; use 'voparquet' or 'tap'.",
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
            table_key=key[0],
            field_name=key[1],
            notes="Unlisted or error/interval column; never shifted.",
        )

    action = rule["action"]
    grade = rule["evidence_grade"]

    if input_state == "converted_by_helper":
        if action in _NON_ARITH_STATUS:
            return ConversionResult(
                status="INVALID_INPUT_STATE",
                value=None,
                unit=rule["output_unit"],
                origin_days=None,
                timescale=rule["output_timescale"],
                refposition=rule["output_refposition"],
                evidence_grade=grade,
                rule_version=RULE_VERSION,
                already_converted=False,
                table_key=key[0],
                field_name=key[1],
                notes=f"Action {action!r} does not produce a converted numeric date; cannot use input_state='converted_by_helper'.",
            )

        v_state, fval = _check_scalar_value(value)
        if v_state == "NON_SCALAR_INPUT":
            return ConversionResult(
                status="NON_SCALAR_INPUT",
                value=None,
                unit=rule["output_unit"],
                origin_days=None,
                timescale=rule["output_timescale"],
                refposition=rule["output_refposition"],
                evidence_grade=grade,
                rule_version=RULE_VERSION,
                already_converted=False,
                table_key=key[0],
                field_name=key[1],
                notes="Non-scalar value rejected; pass elements individually.",
            )

        if prior is not None:
            if (
                not isinstance(prior, ConversionResult)
                or prior.rule_version != RULE_VERSION
                or prior.table_key != key[0]
                or prior.field_name != key[1]
            ):
                return ConversionResult(
                    status="PRIOR_MISMATCH",
                    value=None,
                    unit=rule["output_unit"],
                    origin_days=None,
                    timescale=rule["output_timescale"],
                    refposition=rule["output_refposition"],
                    evidence_grade=grade,
                    rule_version=RULE_VERSION,
                    already_converted=False,
                    table_key=key[0],
                    field_name=key[1],
                    notes="prior ConversionResult does not match this normalized (table, field) and rule_version.",
                )

            if prior.status == "MASKED_ZERO_SENTINEL":
                if value is None or (v_state == "OK" and fval == 0.0):
                    return ConversionResult(
                        status="MASKED_ZERO_SENTINEL",
                        value=None,
                        unit=prior.unit,
                        origin_days=0.0,
                        timescale=prior.timescale,
                        refposition=prior.refposition,
                        evidence_grade=prior.evidence_grade,
                        rule_version=prior.rule_version,
                        already_converted=False,
                        table_key=key[0],
                        field_name=key[1],
                        original_origin_days=prior.original_origin_days,
                        provenance=prior.provenance,
                        notes="Preserved MASKED_ZERO_SENTINEL from prior (never emits numeric 0.0).",
                    )
                return ConversionResult(
                    status="PRIOR_MISMATCH",
                    value=None,
                    unit=rule["output_unit"],
                    origin_days=None,
                    timescale=rule["output_timescale"],
                    refposition=rule["output_refposition"],
                    evidence_grade=grade,
                    rule_version=RULE_VERSION,
                    already_converted=False,
                    table_key=key[0],
                    field_name=key[1],
                    notes="Inconsistent value passed with prior MASKED_ZERO_SENTINEL.",
                )

            if (
                prior.status not in ("OK", "TAP_NO_XML_PROVENANCE", "ALREADY_CONVERTED")
                or not prior.already_converted
                or prior.value is None
                or v_state != "OK"
                or not math.isclose(fval, float(prior.value), rel_tol=0.0, abs_tol=1e-12)
            ):
                return ConversionResult(
                    status="PRIOR_MISMATCH",
                    value=None,
                    unit=rule["output_unit"],
                    origin_days=None,
                    timescale=rule["output_timescale"],
                    refposition=rule["output_refposition"],
                    evidence_grade=grade,
                    rule_version=RULE_VERSION,
                    already_converted=False,
                    table_key=key[0],
                    field_name=key[1],
                    notes="prior must be a successful numeric conversion matching the supplied value.",
                )

            tap_note = (
                " Original conversion lacked XML <TIMESYS> provenance (TAP mode)."
                if prior.provenance == "tap_no_xml_provenance"
                else ""
            )
            return ConversionResult(
                status="ALREADY_CONVERTED",
                value=fval,
                unit=prior.unit,
                origin_days=0.0,
                timescale=prior.timescale,
                refposition=prior.refposition,
                evidence_grade=prior.evidence_grade,
                rule_version=prior.rule_version,
                already_converted=True,
                table_key=key[0],
                field_name=key[1],
                original_origin_days=prior.original_origin_days,
                provenance=prior.provenance,
                notes=f"One-pass guard verified against prior; original origin_days={prior.original_origin_days}.{tap_note}",
            )

        # prior is None: caller-asserted already-converted value
        if v_state == "NULL_OR_NONFINITE":
            return ConversionResult(
                status="NULL_OR_NONFINITE",
                value=None,
                unit=rule["output_unit"],
                origin_days=0.0,
                timescale=rule["output_timescale"],
                refposition=rule["output_refposition"],
                evidence_grade=grade,
                rule_version=RULE_VERSION,
                already_converted=True,
                table_key=key[0],
                field_name=key[1],
                original_origin_days=None,
                provenance="caller_asserted",
                notes="Null or non-finite caller-asserted converted input passed through safely.",
            )
        if rule["mask_zero"] and fval == 0.0:
            return ConversionResult(
                status="MASKED_ZERO_SENTINEL",
                value=None,
                unit=rule["output_unit"],
                origin_days=0.0,
                timescale=rule["output_timescale"],
                refposition=rule["output_refposition"],
                evidence_grade=grade,
                rule_version=RULE_VERSION,
                already_converted=False,
                table_key=key[0],
                field_name=key[1],
                original_origin_days=None,
                provenance="caller_asserted",
                notes="Masked exact 0.0 sentinel on caller-asserted RV full-JD input (never echoes 0.0).",
            )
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
            table_key=key[0],
            field_name=key[1],
            original_origin_days=None,
            provenance="caller_asserted",
            notes="Caller-asserted already-converted value returned unchanged (no prior supplied; original origin/TAP status unverified).",
        )

    # input_state == "raw_catalog": NEVER accept a prior ConversionResult!
    if prior is not None:
        return ConversionResult(
            status="INVALID_PRIOR_IN_RAW_MODE",
            value=None,
            unit=rule["output_unit"],
            origin_days=None,
            timescale=rule["output_timescale"],
            refposition=rule["output_refposition"],
            evidence_grade=grade,
            rule_version=RULE_VERSION,
            already_converted=False,
            table_key=key[0],
            field_name=key[1],
            notes="prior ConversionResult is forbidden when input_state='raw_catalog' (prevents double-shifting).",
        )

    # Uniform raw validation precedence: header -> scalar/null/finiteness -> non-arithmetic / arithmetic
    hdr_err = check_header_metadata(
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
            table_key=key[0],
            field_name=key[1],
            notes=hdr_err[1],
        )

    v_state, fval = _check_scalar_value(value)
    if v_state != "OK":
        return ConversionResult(
            status=v_state,
            value=None,
            unit=rule["output_unit"],
            origin_days=rule["origin_days"],
            timescale=rule["output_timescale"],
            refposition=rule["output_refposition"],
            evidence_grade=grade,
            rule_version=RULE_VERSION,
            already_converted=False,
            table_key=key[0],
            field_name=key[1],
            notes="Non-scalar input rejected; pass array elements individually."
            if v_state == "NON_SCALAR_INPUT"
            else "Null or non-finite raw input passed through safely.",
        )

    if action in _NON_ARITH_STATUS:
        return ConversionResult(
            status=_NON_ARITH_STATUS[action],
            value=None,
            unit=rule["output_unit"],
            origin_days=None,
            timescale=rule["output_timescale"],
            refposition=rule["output_refposition"],
            evidence_grade=grade,
            rule_version=RULE_VERSION,
            already_converted=False,
            table_key=key[0],
            field_name=key[1],
            notes=rule["notes"],
        )

    prov = "tap_no_xml_provenance" if interface == "tap" else "voparquet_verified"
    if rule["mask_zero"] and fval == 0.0:
        return ConversionResult(
            status="MASKED_ZERO_SENTINEL",
            value=None,
            unit=rule["output_unit"],
            origin_days=float(rule["origin_days"]),
            timescale=rule["output_timescale"],
            refposition=rule["output_refposition"],
            evidence_grade=grade,
            rule_version=RULE_VERSION,
            already_converted=False,
            table_key=key[0],
            field_name=key[1],
            original_origin_days=float(rule["origin_days"]),
            provenance=prov,
            notes="Masked exact 0.0 sentinel on RV full-JD column.",
        )

    orig = float(rule["origin_days"])
    out_val = orig + fval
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
        origin_days=orig,
        timescale=rule["output_timescale"],
        refposition=rule["output_refposition"],
        evidence_grade=grade,
        rule_version=RULE_VERSION,
        already_converted=True,
        table_key=key[0],
        field_name=key[1],
        original_origin_days=orig,
        provenance=prov,
        notes=out_notes,
    )


def _validate_exact_source_id(source_id: object) -> Optional[str]:
    """Require exact integral ID or strict ASCII decimal str (rejects float / np.float32 / bool)."""
    if source_id is None:
        return None
    if isinstance(source_id, bool):
        raise TypeError("source_id must be exact integer or ASCII decimal str, never bool.")
    if isinstance(source_id, numbers.Integral):
        return str(int(source_id))
    if isinstance(source_id, str):
        s = source_id.strip()
        if re.fullmatch(r"[0-9]+", s):
            return str(int(s))
        raise TypeError(f"source_id string must be strict ASCII decimal digits, got {source_id!r}.")
    raise TypeError(
        f"source_id must be exact integer or ASCII decimal str, never {type(source_id).__name__} (floats lose int64 precision)."
    )


def flag_field_anomaly(
    table: str,
    field: str,
    value: object,
    *,
    source_id: Optional[Union[int, str]] = None,
) -> str:
    """Solution- and value-keyed field-level anomaly flagger (preserves all numeric values and int64 IDs)."""
    sid_str = _validate_exact_source_id(source_id)
    v_state, v = _check_scalar_value(value)
    if v_state != "OK":
        return v_state

    t = normalize_table_name(table)
    f = field.strip()

    if t == "rv_constrained_single_systems" and f == "t_periastron":
        if sid_str is None:
            return "MISSING_SOURCE_ID"
        if sid_str == "5300239064919282816" and abs(v) > 1e6:
            return "EXTREME_EPOCH_OUTLIER"
        return "OK"
    if t == "rv_constrained_single_systems" and f == "m2_lower":
        return "NEGATIVE_MASS_LOWER_BOUND" if v < 0.0 else "OK"
    if t in ("nss_multiple_orbits", "nss_multiple_orbits_supp") and f == "arg_periastron2_error":
        if v == _EXACT_SENTINEL_DEG:
            return "CANDIDATE_SENTINEL_ANGLE_ERROR"
        if v >= 360.0:
            return "LARGE_ANGLE_ERROR_REVIEW"
        return "OK"
    return "OK"


def _run_self_tests() -> None:
    import copy
    import xml.etree.ElementTree as ET

    # 0. Runtime schema validation + negative conditional & uniqueness tests
    validate_rules_against_schema()
    bad_src = copy.deepcopy(_RULES_DOC)
    del bad_src["field_anomaly_rules"][0]["source_id_str"]
    try:
        validate_rules_against_schema(bad_src)
    except AssertionError as e:
        assert "source_id_str" in str(e)
    else:
        raise AssertionError("Expected schema failure on missing source_id_str")

    bad_orig = copy.deepcopy(_RULES_DOC)
    bad_orig["epoch_rules"][0]["origin_days"] = None
    try:
        validate_rules_against_schema(bad_orig)
    except AssertionError as e:
        assert "origin_days" in str(e)
    else:
        raise AssertionError("Expected schema failure on null origin_days for add_origin")

    bad_dup = copy.deepcopy(_RULES_DOC)
    bad_dup["epoch_rules"].append(copy.deepcopy(bad_dup["epoch_rules"][0]))
    bad_dup["counts"]["epoch_rules"] += 1
    try:
        validate_rules_against_schema(bad_dup)
    except AssertionError as e:
        assert "Duplicate" in str(e)
    else:
        raise AssertionError("Expected uniqueness failure on duplicate normalized key")

    bary = dict(
        release="gaiadr4",
        interface="voparquet",
        input_state="raw_catalog",
        declared_unit="d",
        declared_ref="ref_JD_BARYCENTRIC",
        declared_origin="2455197.5",
        declared_timescale="TCB",
        declared_refposition="BARYCENTER",
    )
    unbound = dict(
        release="gaiadr4",
        interface="voparquet",
        input_state="raw_catalog",
        declared_unit="d",
        declared_ref=None,
        declared_origin=None,
        declared_timescale=None,
        declared_refposition=None,
    )

    # 1. Advertised base orbital & RVS assertions + worked example 24570756281835392
    assert convert_dr4_day_epoch("nss_two_body_orbit", "t_periastron", 0.0, **bary).value == 2457936.875
    assert convert_dr4_day_epoch("nss_two_body_orbit", "t_periastron", -1.0, **bary).value == 2457935.875
    assert convert_dr4_day_epoch("rvs_epoch_parameters_single", "obs_time_rv", 0.0, **bary).value == 2455197.5

    r_tp = convert_dr4_day_epoch("RvConstrainedSingleSystems", "t_periastron", 300.191895, **bary)
    assert isinstance(r_tp, ConversionResult)
    assert r_tp.status == "OK" and abs(r_tp.value - 2458237.066895) < 1e-9
    assert r_tp.already_converted is True and r_tp.original_origin_days == 2457936.875
    assert r_tp.table_key == "rv_constrained_single_systems" and r_tp.field_name == "t_periastron"
    r_t0 = convert_dr4_day_epoch("gaiadr4.rv_constrained_single_systems", "t0_rv", 2455555.0, **bary)
    assert r_t0.status == "OK" and r_t0.value == 2455555.0 and r_t0.origin_days == 0.0
    assert convert_dr4_day_epoch("RvConstrainedSingleSystems", "t_periastron_error_p", 26.161346, **unbound).status == "UNREVIEWED"
    assert convert_dr4_day_epoch("RvConstrainedSingleSystems", "t0_rv_error_p", 49.0, **unbound).status == "UNREVIEWED"
    r_t0z = convert_dr4_day_epoch("rv_constrained_single_systems", "t0_rv", 0.0, **bary)
    assert r_t0z.status == "MASKED_ZERO_SENTINEL" and r_t0z.value is None and r_t0z.already_converted is False
    assert convert_dr4_day_epoch("GbotObservation", "obs_time_jd", 0.0, **bary).value == 0.0

    # 2. Adversarial repeat-conversion guards (P5-01!)
    # 2a. prior in raw_catalog mode MUST fail closed (never double-shift!)
    r_raw_prior = convert_dr4_day_epoch("RvConstrainedSingleSystems", "t_periastron", r_tp.value, prior=r_tp, **bary)
    assert r_raw_prior.status == "INVALID_PRIOR_IN_RAW_MODE" and r_raw_prior.value is None

    # 2b. Cross-table prior reuse (SsoObservation with RvConstrainedSingleSystems prior) MUST fail closed!
    r_cross = convert_dr4_day_epoch(
        "SsoObservation", "epoch_utc", r_tp.value,
        release="gaiadr4", input_state="converted_by_helper", prior=r_tp,
    )
    assert r_cross.status == "PRIOR_MISMATCH" and r_cross.value is None

    # 2c. Mismatched numeric value with valid prior MUST fail closed!
    r_val_mis = convert_dr4_day_epoch(
        "RvConstrainedSingleSystems", "t_periastron", r_tp.value + 1.0,
        release="gaiadr4", input_state="converted_by_helper", prior=r_tp,
    )
    assert r_val_mis.status == "PRIOR_MISMATCH" and r_val_mis.value is None

    # 2d. MASKED_ZERO_SENTINEL repeat MUST preserve mask (never return 0.0!) and reject non-zero
    r_mask_rep = convert_dr4_day_epoch(
        "rv_constrained_single_systems", "t0_rv", 0.0,
        release="gaiadr4", input_state="converted_by_helper", prior=r_t0z,
    )
    assert r_mask_rep.status == "MASKED_ZERO_SENTINEL" and r_mask_rep.value is None
    r_mask_bad = convert_dr4_day_epoch(
        "rv_constrained_single_systems", "t0_rv", 2455555.0,
        release="gaiadr4", input_state="converted_by_helper", prior=r_t0z,
    )
    assert r_mask_bad.status == "PRIOR_MISMATCH" and r_mask_bad.value is None

    # 2e. Valid repeat with prior preserves original_origin_days and TAP provenance!
    r_dup = convert_dr4_day_epoch(
        "RvConstrainedSingleSystems", "t_periastron", r_tp.value,
        release="gaiadr4", input_state="converted_by_helper", prior=r_tp,
    )
    assert r_dup.status == "ALREADY_CONVERTED" and r_dup.value == r_tp.value
    assert r_dup.origin_days == 0.0 and r_dup.original_origin_days == 2457936.875
    assert r_dup.provenance == "voparquet_verified"

    r_tap = convert_dr4_day_epoch("gaiadr4.nss_two_body_orbit", "t_periastron", 0.0, release="gaiadr4", interface="tap", declared_unit="d")
    assert r_tap.status == "TAP_NO_XML_PROVENANCE" and r_tap.value == 2457936.875 and r_tap.provenance == "tap_no_xml_provenance"
    r_tap_rep = convert_dr4_day_epoch(
        "gaiadr4.nss_two_body_orbit", "t_periastron", r_tap.value,
        release="gaiadr4", interface="tap", input_state="converted_by_helper", prior=r_tap,
    )
    assert r_tap_rep.status == "ALREADY_CONVERTED" and r_tap_rep.provenance == "tap_no_xml_provenance"
    assert r_tap_rep.original_origin_days == 2457936.875 and r_tap_rep.origin_days == 0.0

    # 2f. Caller-asserted repeat (prior=None) explicitly labeled caller_asserted; RV zero still masked!
    r_assert = convert_dr4_day_epoch(
        "RvConstrainedSingleSystems", "t_periastron", r_tp.value,
        release="gaiadr4", input_state="converted_by_helper",
    )
    assert r_assert.status == "ALREADY_CONVERTED" and r_assert.provenance == "caller_asserted" and r_assert.original_origin_days is None
    r_assert_z1 = convert_dr4_day_epoch(
        "rv_constrained_single_systems", "t0_rv", 0.0,
        release="gaiadr4", input_state="converted_by_helper",
    )
    assert r_assert_z1.status == "MASKED_ZERO_SENTINEL" and r_assert_z1.value is None and r_assert_z1.already_converted is False
    r_assert_z2 = convert_dr4_day_epoch(
        "rv_constrained_multiple_systems", "t0_rv1", 0.0,
        release="gaiadr4", input_state="converted_by_helper",
    )
    assert r_assert_z2.status == "MASKED_ZERO_SENTINEL" and r_assert_z2.value is None and r_assert_z2.already_converted is False

    # 2g. Third-party XML-shifted input, invalid states, invalid interfaces, non-scalar arrays
    r_xml_shifted = convert_dr4_day_epoch(
        "RvConstrainedSingleSystems", "t_periastron", 2455497.691895,
        release="gaiadr4", input_state="client_applied_xml",
    )
    assert r_xml_shifted.status == "CLIENT_SHIFTED_UNSAFE" and r_xml_shifted.value is None
    assert convert_dr4_day_epoch("nss_two_body_orbit", "t_periastron", 0.0, release="gaiadr4", input_state="maybe").status == "INVALID_INPUT_STATE"
    assert convert_dr4_day_epoch("nss_two_body_orbit", "t_periastron", 0.0, release="gaiadr4", interface="csv").status == "UNSUPPORTED_INTERFACE"
    assert convert_dr4_day_epoch("rvs_transit_description", "ccd_obs_times", [1e17, 1.1e17], **{**unbound, "declared_unit": "ns"}).status == "NON_SCALAR_INPUT"

    # 3. Uniform raw header/null checks BEFORE non-arithmetic actions + reject converted_by_helper on non-arithmetic
    assert convert_dr4_day_epoch("ap_rvs_epoch", "observation_time", 1e17, release="gaiadr4").status == "MISSING_PROVENANCE"
    assert convert_dr4_day_epoch("ap_rvs_epoch", "observation_time", None, **bary).status == "NULL_OR_NONFINITE"
    assert convert_dr4_day_epoch("ap_rvs_epoch", "observation_time", 1e17, **bary).status == "OBMT_NS"
    assert convert_dr4_day_epoch("ap_rvs_epoch", "observation_time", 1e17, release="gaiadr4", input_state="converted_by_helper").status == "INVALID_INPUT_STATE"
    assert convert_dr4_day_epoch("rvs_transit_description", "ccd_obs_times", 1e17, **{**unbound, "declared_unit": "ns"}).status == "CANDIDATE_OBMT_UNCONFIRMED"
    assert convert_dr4_day_epoch("rvs_transit_description", "ccd_obs_times", 1e17, release="gaiadr4", input_state="converted_by_helper").status == "INVALID_INPUT_STATE"

    # 4. Header mutation & TAP guards + shared XML name gaia_source
    assert convert_dr4_day_epoch("nss_two_body_orbit", "t_periastron", 0.0, **{**bary, "declared_unit": "s"}).status == "HEADER_CHANGED"
    assert convert_dr4_day_epoch("nss_two_body_orbit", "t_periastron", 0.0, release="gaiadr4", declared_unit="d", declared_origin=2457936.875).status == "HEADER_CHANGED"
    assert convert_dr4_day_epoch("sso_observation", "epoch_utc", 2000.0, **{**bary, "declared_timescale": "UTC"}).status == "HEADER_CHANGED"
    assert convert_dr4_day_epoch("commanded_scan_law", "jd_time", 1700.0, **{**bary, "declared_refposition": "TOPOCENTER"}).status == "HEADER_CHANGED"
    assert convert_dr4_day_epoch("gaiadr4.nss_two_body_orbit", "t_periastron", 0.0, release="gaiadr4", interface="tap", declared_unit="s").status == "HEADER_CHANGED"
    assert convert_dr4_day_epoch("gaiadr4.nss_two_body_orbit", "t_periastron", 0.0, release="gaiadr4", interface="tap", declared_unit="d", declared_timescale="UTC").status == "HEADER_CHANGED"
    assert convert_dr4_day_epoch("GaiaSource", "ref_epoch", 2017.5, release="gaiadr4", declared_unit="yr").status == "UNREVIEWED"
    assert convert_dr4_day_epoch("GaiaSourceWithRv", "ref_epoch", 2017.5, release="gaiadr4", declared_unit="yr").status == "UNREVIEWED"

    # 5. VariMicrolensing half-ULP regression + range_and_model grade check
    r_q = convert_dr4_day_epoch("VariMicrolensing", "paczynski2_t0_parallax", 7895.2440679718275, **unbound)
    r_u = convert_dr4_day_epoch("VariMicrolensing", "paczynski0_tmax", 2697.7440679715946, **unbound)
    assert r_q.status == "OK" and r_u.status == "OK" and r_u.evidence_grade == "range_and_model"
    assert abs((7895.2440679718275 - 2697.7440679715946) - 5197.5) * 86400e6 <= 20.12

    # 6. Exact sentinel equality (572957786112.5 != sentinel!), required ID on source-keyed check, canonicalized digits & strict types!
    assert flag_field_anomaly("rv_constrained_single_systems", "t_periastron", 1055335040.0) == "MISSING_SOURCE_ID"
    assert flag_field_anomaly("rv_constrained_single_systems", "t_periastron", -98.673462) == "MISSING_SOURCE_ID"
    assert flag_field_anomaly("rv_constrained_single_systems", "t_periastron", -98.673462, source_id=5300239064919282816) == "OK"
    assert flag_field_anomaly("rv_constrained_single_systems", "t_periastron", -49.198647, source_id=5300239064919282816) == "OK"
    assert flag_field_anomaly("rv_constrained_single_systems", "t_periastron", 1055335040.0, source_id="5300239064919282816") == "EXTREME_EPOCH_OUTLIER"
    assert flag_field_anomaly("rv_constrained_single_systems", "t_periastron", 1055335040.0, source_id="05300239064919282816") == "EXTREME_EPOCH_OUTLIER"
    assert flag_field_anomaly("rv_constrained_single_systems", "m2_lower", -1.5) == "NEGATIVE_MASS_LOWER_BOUND"
    assert flag_field_anomaly("rv_constrained_single_systems", "m2_lower", -1.5, source_id=4996711836306613120) == "NEGATIVE_MASS_LOWER_BOUND"
    assert flag_field_anomaly("nss_multiple_orbits", "arg_periastron2_error", 572957786112.0) == "CANDIDATE_SENTINEL_ANGLE_ERROR"
    assert flag_field_anomaly("nss_multiple_orbits_supp", "arg_periastron2_error", 572957786112.0) == "CANDIDATE_SENTINEL_ANGLE_ERROR"
    assert flag_field_anomaly("nss_multiple_orbits", "arg_periastron2_error", 572957786112.5) == "LARGE_ANGLE_ERROR_REVIEW"
    assert flag_field_anomaly("nss_multiple_orbits", "arg_periastron2_error", 412.5) == "LARGE_ANGLE_ERROR_REVIEW"
    assert flag_field_anomaly("nss_multiple_orbits", "arg_periastron2_error", 120.0) == "OK"
    bad_ids = [5300239064919282816.0, "5300239064919282816.0", True]
    try:
        import numpy as np
        bad_ids.extend([np.float32(5300239064919282816), np.float64(5300239064919282816)])
        # Valid np.int64 MUST still pass!
        assert flag_field_anomaly("rv_constrained_single_systems", "t_periastron", 1055335040.0, source_id=np.int64(5300239064919282816)) == "EXTREME_EPOCH_OUTLIER"
    except ImportError:
        pass
    for bid in bad_ids:
        try:
            flag_field_anomaly("rv_constrained_single_systems", "t_periastron", 1055335040.0, source_id=bid)
        except TypeError:
            pass
        else:
            raise AssertionError(f"Expected TypeError on invalid source_id {bid!r} ({type(bid).__name__})")

    # 7. XML sanitizer tests
    gbot_sample = '<VOTABLE><FIELD name="obs_time_iso" datatype="unicodeChar" ucd="time.epoch" unit="?ISOTime\'"></FIELD></VOTABLE>'
    s1 = sanitize_dr4_xml(gbot_sample, product="GbotObservation")
    assert s1.status == "SANITIZED" and s1.replacements == 1 and 'xtype="timestamp"' in s1.xml
    assert sanitize_dr4_xml(s1.xml, product="GbotObservation").status == "ALREADY_SANITIZED"
    assert sanitize_dr4_xml('<VOTABLE><FIELD name="obs_time_iso" xtype = "timestamp" unit="?ISOTime\'"></FIELD></VOTABLE>', product="GbotObservation").status == "GUARD_FAILED"
    assert sanitize_dr4_xml('<VOTABLE><FIELD name="obs_time_iso" xtype = "timestamp"></FIELD></VOTABLE>', product="GbotObservation").status == "ALREADY_SANITIZED"
    assert sanitize_dr4_xml("<VOTABLE><DESCRIPTION>Fcms / <Fg> / <Fg></DESCRIPTION></VOTABLE>", product="NssAccelerationAstro").status == "GUARD_FAILED"
    assert sanitize_dr4_xml("<VOTABLE><DESCRIPTION>Fcms / <Fg></DESCRIPTION></VOTABLE>", product="NssTwoBodyOrbit").status == "NO_RULE_FOR_PRODUCT"

    # 8. Full 142-header XML sweep (6,076 fields, 32/32 *_error* unshifted, exact 46/46 dispatched)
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
            if sres.status == "SANITIZED":
                assert sanitize_dr4_xml(sres.xml, product=prod).status == "ALREADY_SANITIZED"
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
                    input_state="raw_catalog",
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
        }, f"Unexpected 142-header dispatch breakdown: {counts}"
        print(f"142-header sweep OK: {total_fields} fields, {err_cols}/32 *_error* unshifted, 46/46 rules matched -> {counts}")

    print(f"ALL dr4_client_sanitize.py self-tests PASSED (rule_version={RULE_VERSION}, schema + conditionals + adversarial repeats validated).")


if __name__ == "__main__":
    _run_self_tests()
