"""Phase 1 HGVS coding-sequence (c.) parser and reference validator."""

import re

from app.engine.types import (
    HGVSParseError,
    HGVSValidationError,
    OutOfBoundsError,
    ParsedVariant,
    ReferenceMismatchError,
    VariantType,
)

_ACCESSION_RE = re.compile(r"^(?P<accession>[A-Za-z0-9_.-]+):(?P<body>.+)$")

_SUB_RE = re.compile(r"^c\.(?P<pos>[1-9]\d*)(?P<ref>[ACGT])>(?P<alt>[ACGT])$")
_SINGLE_DEL_RE = re.compile(r"^c\.(?P<pos>[1-9]\d*)del(?P<ref>[ACGT]+)?$")
_RANGE_DEL_RE = re.compile(
    r"^c\.(?P<start>[1-9]\d*)_(?P<end>[1-9]\d*)del(?P<ref>[ACGT]+)?$"
)
_INS_RE = re.compile(r"^c\.(?P<left>[1-9]\d*)_(?P<right>[1-9]\d*)ins(?P<seq>[ACGT]+)$")
_SINGLE_DUP_RE = re.compile(r"^c\.(?P<pos>[1-9]\d*)dup(?P<ref>[ACGT]+)?$")
_RANGE_DUP_RE = re.compile(
    r"^c\.(?P<start>[1-9]\d*)_(?P<end>[1-9]\d*)dup(?P<ref>[ACGT]+)?$"
)
_SINGLE_DELINS_RE = re.compile(r"^c\.(?P<pos>[1-9]\d*)delins(?P<seq>[ACGT]+)$")
_RANGE_DELINS_RE = re.compile(
    r"^c\.(?P<start>[1-9]\d*)_(?P<end>[1-9]\d*)delins(?P<seq>[ACGT]+)$"
)


def _check_bounds(pos: int, cds_length: int, label: str = "position") -> None:
    """Ensure a 1-based CDS position falls within 1..cds_length."""
    if pos < 1 or pos > cds_length:
        raise OutOfBoundsError(
            f"HGVS c. {label} {pos} is out of bounds for CDS length {cds_length} "
            f"(valid: 1..{cds_length}).",
            details={"position": pos, "cds_length": cds_length, "label": label},
        )


def _check_reference_match(
    cds_sequence: str,
    start: int,
    end: int,
    supplied_ref: str,
) -> None:
    """Verify user-supplied reference bases match the reference CDS slice."""
    expected_ref = cds_sequence[start - 1 : end]
    if supplied_ref != expected_ref:
        location = f"c.{start}" if start == end else f"c.{start}_{end}"
        raise ReferenceMismatchError(
            f"Reference base mismatch at {location}: transcript has '{expected_ref}', "
            f"but input specified '{supplied_ref}'.",
            details={
                "start": start,
                "end": end,
                "expected_ref": expected_ref,
                "supplied_ref": supplied_ref,
            },
        )


def _reject_unsupported_constructs(body: str) -> None:
    """Emit actionable errors for recognized HGVS constructs outside Phase 1 scope."""
    if not body.startswith("c."):
        prefix = body[:2] if len(body) >= 2 else body
        raise HGVSParseError(
            f"Only coding-sequence 'c.' notation is supported in Phase 1 (received '{prefix}').",
            code="UNSUPPORTED_NOTATION",
            details={"expression": body},
        )

    coord_body = body[2:]
    if not coord_body:
        raise HGVSParseError(
            "HGVS expression is incomplete after 'c.'.",
            details={"expression": body},
        )

    if "[" in coord_body or "]" in coord_body or ";" in coord_body:
        raise HGVSParseError(
            "Phased alleles, mosaic notation, and repeat-count brackets are not "
            "supported in Phase 1.",
            code="UNSUPPORTED_NOTATION",
            details={"expression": body},
        )

    if "(" in coord_body or ")" in coord_body:
        raise HGVSParseError(
            "Uncertain breakpoints in parentheses are not supported in Phase 1.",
            code="UNSUPPORTED_NOTATION",
            details={"expression": body},
        )

    if coord_body.startswith("-") or "_-" in coord_body:
        raise HGVSParseError(
            "5' UTR coordinates (c.-N) are not supported in Phase 1 CDS-only analysis.",
            code="UNSUPPORTED_NOTATION",
            details={"expression": body},
        )

    if "*" in coord_body:
        raise HGVSParseError(
            "3' UTR coordinates (c.*N) are not supported in Phase 1 CDS-only analysis.",
            code="UNSUPPORTED_NOTATION",
            details={"expression": body},
        )

    if "+" in coord_body or "-" in coord_body:
        raise HGVSParseError(
            "Intronic offset coordinates (e.g., c.123+1G>A) are not supported "
            "in Phase 1 CDS-only analysis.",
            code="UNSUPPORTED_NOTATION",
            details={"expression": body},
        )

    if re.search(r"inv", coord_body, flags=re.IGNORECASE):
        raise HGVSParseError(
            "Inversions (inv) are not supported in Phase 1.",
            code="UNSUPPORTED_NOTATION",
            details={"expression": body},
        )

    # Reject RNA uracil bases in DNA c. notation with a clear hint.
    # Strip known keywords (delins, del, ins, dup) before checking nucleotide characters.
    bases_only = re.sub(r"(delins|del|ins|dup)", "", coord_body, flags=re.IGNORECASE)
    if "u" in bases_only.lower():
        raise HGVSParseError(
            "RNA base 'U' is not valid in DNA 'c.' notation; use 'T' instead.",
            code="INVALID_SYNTAX",
            details={"expression": body},
        )


def _normalize_body_case(body: str) -> str:
    """Normalize DNA bases to uppercase while preserving lowercase HGVS keywords."""
    # Keep prefix 'c.' lowercase, keywords lowercase, and nucleotide bases uppercase.
    rest = body[2:]
    tokens = re.split(r"(delins|del|ins|dup)", rest, flags=re.IGNORECASE)
    rebuilt: list[str] = ["c."]
    for token in tokens:
        lower = token.lower()
        if lower in {"delins", "del", "ins", "dup"}:
            rebuilt.append(lower)
        else:
            rebuilt.append(token.upper())
    return "".join(rebuilt)


def parse_hgvs_c(
    expression: str,
    cds_sequence: str,
    *,
    expected_accession: str | None = None,
) -> ParsedVariant:
    """Parse and validate a Phase 1 HGVS c. expression against a reference CDS sequence."""
    if not isinstance(expression, str) or not expression.strip():
        raise HGVSParseError("HGVS c. expression cannot be empty.")

    raw_input = expression.strip()
    if any(ch.isspace() for ch in raw_input):
        raise HGVSParseError(
            f"HGVS expression '{raw_input}' must not contain internal whitespace.",
            details={"raw_input": raw_input},
        )

    accession: str | None = None
    body = raw_input
    acc_match = _ACCESSION_RE.match(raw_input)
    if acc_match:
        accession = acc_match.group("accession")
        body = acc_match.group("body")
        if expected_accession is not None and accession != expected_accession:
            raise HGVSValidationError(
                f"Transcript accession mismatch: expression specifies '{accession}', "
                f"but selected transcript is '{expected_accession}'.",
                code="ACCESSION_MISMATCH",
                details={
                    "supplied_accession": accession,
                    "expected_accession": expected_accession,
                },
            )

    _reject_unsupported_constructs(body)
    canonical_body = _normalize_body_case(body)
    cds_length = len(cds_sequence)

    # 1. Substitution: c.123A>G
    if match := _SUB_RE.match(canonical_body):
        pos = int(match.group("pos"))
        ref = match.group("ref")
        alt = match.group("alt")
        _check_bounds(pos, cds_length, "position")
        _check_reference_match(cds_sequence, pos, pos, ref)
        if ref == alt:
            raise HGVSValidationError(
                f"Substitution c.{pos}{ref}>{alt} has identical reference and alternate bases.",
                code="NO_OP_VARIANT",
                details={"position": pos, "ref": ref, "alt": alt},
            )
        return ParsedVariant(
            raw_input=raw_input,
            accession=accession,
            hgvs_c=canonical_body,
            variant_type=VariantType.SUBSTITUTION,
            start=pos,
            end=pos,
            ref_seq=ref,
            alt_seq=alt,
            supplied_ref=ref,
        )

    # 2. Single-base delins: c.123delinsAT (must be checked before single del)
    if match := _SINGLE_DELINS_RE.match(canonical_body):
        pos = int(match.group("pos"))
        seq = match.group("seq")
        _check_bounds(pos, cds_length, "position")
        ref_seq = cds_sequence[pos - 1 : pos]
        if seq == ref_seq:
            raise HGVSValidationError(
                f"Delins {canonical_body} replaces '{ref_seq}' with identical sequence '{seq}'.",
                code="NO_OP_VARIANT",
                details={"start": pos, "end": pos, "ref_seq": ref_seq, "alt_seq": seq},
            )
        return ParsedVariant(
            raw_input=raw_input,
            accession=accession,
            hgvs_c=canonical_body,
            variant_type=VariantType.DELINS,
            start=pos,
            end=pos,
            ref_seq=ref_seq,
            alt_seq=seq,
            supplied_ref=None,
        )

    # 3. Range delins: c.123_125delinsG (must be checked before range del)
    if match := _RANGE_DELINS_RE.match(canonical_body):
        start = int(match.group("start"))
        end = int(match.group("end"))
        seq = match.group("seq")
        if start >= end:
            raise HGVSValidationError(
                f"Delins range start ({start}) must be strictly less than end ({end}).",
                details={"start": start, "end": end},
            )
        _check_bounds(start, cds_length, "start")
        _check_bounds(end, cds_length, "end")
        ref_seq = cds_sequence[start - 1 : end]
        if seq == ref_seq:
            raise HGVSValidationError(
                f"Delins {canonical_body} replaces '{ref_seq}' with identical sequence '{seq}'.",
                code="NO_OP_VARIANT",
                details={"start": start, "end": end, "ref_seq": ref_seq, "alt_seq": seq},
            )
        return ParsedVariant(
            raw_input=raw_input,
            accession=accession,
            hgvs_c=canonical_body,
            variant_type=VariantType.DELINS,
            start=start,
            end=end,
            ref_seq=ref_seq,
            alt_seq=seq,
            supplied_ref=None,
        )

    # 4. Single-base deletion: c.123del or c.123delA
    if match := _SINGLE_DEL_RE.match(canonical_body):
        pos = int(match.group("pos"))
        supplied_ref = match.group("ref")
        _check_bounds(pos, cds_length, "position")
        if supplied_ref is not None:
            _check_reference_match(cds_sequence, pos, pos, supplied_ref)
        ref_seq = cds_sequence[pos - 1 : pos]
        return ParsedVariant(
            raw_input=raw_input,
            accession=accession,
            hgvs_c=canonical_body,
            variant_type=VariantType.DELETION,
            start=pos,
            end=pos,
            ref_seq=ref_seq,
            alt_seq="",
            supplied_ref=supplied_ref,
        )

    # 5. Range deletion: c.123_125del or c.123_125delATG
    if match := _RANGE_DEL_RE.match(canonical_body):
        start = int(match.group("start"))
        end = int(match.group("end"))
        supplied_ref = match.group("ref")
        if start >= end:
            raise HGVSValidationError(
                f"Deletion range start ({start}) must be strictly less than end ({end}).",
                details={"start": start, "end": end},
            )
        _check_bounds(start, cds_length, "start")
        _check_bounds(end, cds_length, "end")
        if start == 1 and end == cds_length:
            raise HGVSValidationError(
                "Deleting the entire CDS sequence is not supported in Phase 1.",
                details={"start": start, "end": end, "cds_length": cds_length},
            )
        if supplied_ref is not None:
            _check_reference_match(cds_sequence, start, end, supplied_ref)
        ref_seq = cds_sequence[start - 1 : end]
        return ParsedVariant(
            raw_input=raw_input,
            accession=accession,
            hgvs_c=canonical_body,
            variant_type=VariantType.DELETION,
            start=start,
            end=end,
            ref_seq=ref_seq,
            alt_seq="",
            supplied_ref=supplied_ref,
        )

    # 6. Insertion: c.123_124insA
    if match := _INS_RE.match(canonical_body):
        left = int(match.group("left"))
        right = int(match.group("right"))
        seq = match.group("seq")
        _check_bounds(left, cds_length, "left")
        _check_bounds(right, cds_length, "right")
        if right != left + 1:
            raise HGVSValidationError(
                f"Insertion coordinates must be adjacent "
                f"(expected {left}_{left + 1}, got {left}_{right}).",
                details={"left": left, "right": right},
            )
        return ParsedVariant(
            raw_input=raw_input,
            accession=accession,
            hgvs_c=canonical_body,
            variant_type=VariantType.INSERTION,
            start=left,
            end=right,
            ref_seq="",
            alt_seq=seq,
            supplied_ref=None,
        )

    # 7. Single-base duplication: c.123dup or c.123dupG
    if match := _SINGLE_DUP_RE.match(canonical_body):
        pos = int(match.group("pos"))
        supplied_ref = match.group("ref")
        _check_bounds(pos, cds_length, "position")
        if supplied_ref is not None:
            _check_reference_match(cds_sequence, pos, pos, supplied_ref)
        ref_seq = cds_sequence[pos - 1 : pos]
        return ParsedVariant(
            raw_input=raw_input,
            accession=accession,
            hgvs_c=canonical_body,
            variant_type=VariantType.DUPLICATION,
            start=pos,
            end=pos,
            ref_seq=ref_seq,
            alt_seq=ref_seq,
            supplied_ref=supplied_ref,
        )

    # 8. Range duplication: c.123_125dup or c.123_125dupCAG
    if match := _RANGE_DUP_RE.match(canonical_body):
        start = int(match.group("start"))
        end = int(match.group("end"))
        supplied_ref = match.group("ref")
        if start >= end:
            raise HGVSValidationError(
                f"Duplication range start ({start}) must be strictly less than end ({end}).",
                details={"start": start, "end": end},
            )
        _check_bounds(start, cds_length, "start")
        _check_bounds(end, cds_length, "end")
        if supplied_ref is not None:
            _check_reference_match(cds_sequence, start, end, supplied_ref)
        ref_seq = cds_sequence[start - 1 : end]
        return ParsedVariant(
            raw_input=raw_input,
            accession=accession,
            hgvs_c=canonical_body,
            variant_type=VariantType.DUPLICATION,
            start=start,
            end=end,
            ref_seq=ref_seq,
            alt_seq=ref_seq,
            supplied_ref=supplied_ref,
        )

    raise HGVSParseError(
        f"Unrecognized HGVS c. syntax: '{raw_input}'. Expected substitution (c.123A>G), "
        "deletion (c.123del, c.123_125del), insertion (c.123_124insA), "
        "duplication (c.123dup, c.123_125dup), or delins (c.123delinsAT).",
        details={"raw_input": raw_input},
    )
