"""Deterministic CDS sequence editing and HGVS 3'-rule right-shift normalization."""

from app.engine.types import EditResult, ParsedVariant, VariantType


def _apply_edit_coords(
    wt_cds: str,
    variant_type: VariantType,
    start: int,
    end: int,
    alt_seq: str,
) -> str:
    """Apply a validated 1-based CDS edit directly to `wt_cds`."""
    if variant_type == VariantType.SUBSTITUTION:
        return wt_cds[: start - 1] + alt_seq + wt_cds[end:]
    if variant_type == VariantType.DELETION:
        return wt_cds[: start - 1] + wt_cds[end:]
    if variant_type == VariantType.INSERTION:
        # Insert strictly between 1-based `start` (left) and `end` (right = left + 1).
        return wt_cds[:start] + alt_seq + wt_cds[start:]
    if variant_type == VariantType.DUPLICATION:
        # Insert a tandem copy of wt[start..end] immediately 3' of `end`.
        dup_seq = wt_cds[start - 1 : end]
        return wt_cds[:end] + dup_seq + wt_cds[end:]
    if variant_type == VariantType.DELINS:
        return wt_cds[: start - 1] + alt_seq + wt_cds[end:]
    raise ValueError(f"Unsupported variant type: {variant_type}")


def apply_variant_edit(cds_sequence: str, variant: ParsedVariant) -> str:
    """Apply a parsed Phase 1 variant to `cds_sequence` and return the mutant CDS."""
    return _apply_edit_coords(
        cds_sequence,
        variant.variant_type,
        variant.start,
        variant.end,
        variant.alt_seq,
    )


def _format_deletion(start: int, end: int) -> str:
    return f"c.{start}del" if start == end else f"c.{start}_{end}del"


def _format_duplication(start: int, end: int) -> str:
    return f"c.{start}dup" if start == end else f"c.{start}_{end}dup"


def _format_delins(start: int, end: int, seq: str) -> str:
    return f"c.{start}delins{seq}" if start == end else f"c.{start}_{end}delins{seq}"


def _normalize_deletion(
    wt_cds: str,
    start: int,
    end: int,
) -> tuple[VariantType, int, int, str, str, str, bool, list[str]]:
    """Right-shift a deletion to its 3'-most equivalent position per HGVS rules."""
    cds_len = len(wt_cds)
    s, e = start, end
    while e < cds_len and wt_cds[s - 1] == wt_cds[e]:
        s += 1
        e += 1

    notes: list[str] = []
    was_shifted = s != start
    if was_shifted:
        notes.append(
            f"3'-rule right-shifted deletion from c.{start}"
            f"{'' if start == end else f'_{end}'}del to {_format_deletion(s, e)}."
        )
    return (
        VariantType.DELETION,
        s,
        e,
        wt_cds[s - 1 : e],
        "",
        _format_deletion(s, e),
        was_shifted,
        notes,
    )


def _normalize_duplication(
    wt_cds: str,
    start: int,
    end: int,
) -> tuple[VariantType, int, int, str, str, str, bool, list[str]]:
    """Right-shift a duplication to its 3'-most equivalent position per HGVS rules."""
    cds_len = len(wt_cds)
    s, e = start, end
    while e < cds_len and wt_cds[s - 1] == wt_cds[e]:
        s += 1
        e += 1

    notes: list[str] = []
    was_shifted = s != start
    if was_shifted:
        notes.append(
            f"3'-rule right-shifted duplication from c.{start}"
            f"{'' if start == end else f'_{end}'}dup to {_format_duplication(s, e)}."
        )
    dup_seq = wt_cds[s - 1 : e]
    return (
        VariantType.DUPLICATION,
        s,
        e,
        dup_seq,
        dup_seq,
        _format_duplication(s, e),
        was_shifted,
        notes,
    )


def _normalize_insertion(
    wt_cds: str,
    left: int,
    seq: str,
) -> tuple[VariantType, int, int, str, str, str, bool, list[str]]:
    """Right-shift an insertion per HGVS 3'-rule and promote tandem copies to duplications."""
    cds_len = len(wt_cds)
    k = len(seq)
    pos = left  # 0-based insertion point (immediately after 1-based `left`).
    cur_seq = seq
    last_valid_ins: tuple[int, str] = (pos, cur_seq)

    while pos < cds_len and cur_seq[0] == wt_cds[pos]:
        pos += 1
        cur_seq = cur_seq[1:] + cur_seq[0]
        if pos < cds_len:
            last_valid_ins = (pos, cur_seq)

    notes: list[str] = []

    # Per HGVS rules, if the maximally 3'-shifted insertion equals the immediately preceding k
    # reference bases, it is canonically a tandem duplication.
    if pos >= k and wt_cds[pos - k : pos] == cur_seq:
        dup_start = pos - k + 1
        dup_end = pos
        hgvs_norm = _format_duplication(dup_start, dup_end)
        was_shifted = pos != left
        notes.append(
            f"Normalized insertion c.{left}_{left + 1}ins{seq} to tandem duplication {hgvs_norm}."
        )
        return (
            VariantType.DUPLICATION,
            dup_start,
            dup_end,
            cur_seq,
            cur_seq,
            hgvs_norm,
            True,
            notes,
        )

    ins_left, ins_seq = last_valid_ins
    ins_right = ins_left + 1
    hgvs_norm = f"c.{ins_left}_{ins_right}ins{ins_seq}"
    was_shifted = ins_left != left or ins_seq != seq
    if was_shifted:
        notes.append(
            f"3'-rule right-shifted insertion from c.{left}_{left + 1}ins{seq} to {hgvs_norm}."
        )
    return (
        VariantType.INSERTION,
        ins_left,
        ins_right,
        "",
        ins_seq,
        hgvs_norm,
        was_shifted,
        notes,
    )


def _normalize_delins(
    wt_cds: str,
    start: int,
    end: int,
    ref_seq: str,
    alt_seq: str,
) -> tuple[VariantType, int, int, str, str, str, bool, list[str]]:
    """Trim redundant prefix/suffix bases of a delins and delegate if simplified."""
    orig_start, orig_end = start, end
    s, e = start, end
    ref_trimmed = ref_seq
    alt_trimmed = alt_seq

    while ref_trimmed and alt_trimmed and ref_trimmed[0] == alt_trimmed[0]:
        s += 1
        ref_trimmed = ref_trimmed[1:]
        alt_trimmed = alt_trimmed[1:]

    while ref_trimmed and alt_trimmed and ref_trimmed[-1] == alt_trimmed[-1]:
        e -= 1
        ref_trimmed = ref_trimmed[:-1]
        alt_trimmed = alt_trimmed[:-1]

    notes: list[str] = []

    if not ref_trimmed and alt_trimmed:
        # Pure insertion only when a valid 1-based left anchor (s - 1 >= 1) exists.
        if s >= 2:
            norm = _normalize_insertion(wt_cds, s - 1, alt_trimmed)
            notes.append(
                f"Simplified delins {_format_delins(orig_start, orig_end, alt_seq)} "
                f"after trimming shared flanking bases to {norm[5]}."
            )
            return (norm[0], norm[1], norm[2], norm[3], norm[4], norm[5], True, notes + norm[7])
        # Keep minimal 1-based delins anchored at position 1 when insertion is before nt 1.
        s = 1
        e = 1
        ref_trimmed = wt_cds[0:1]
        alt_trimmed = alt_trimmed + wt_cds[0:1]

    if not alt_trimmed and ref_trimmed:
        norm = _normalize_deletion(wt_cds, s, e)
        notes.append(
            f"Simplified delins {_format_delins(orig_start, orig_end, alt_seq)} "
            f"after trimming shared flanking bases to {norm[5]}."
        )
        return (norm[0], norm[1], norm[2], norm[3], norm[4], norm[5], True, notes + norm[7])

    if len(ref_trimmed) == 1 and len(alt_trimmed) == 1:
        hgvs_norm = f"c.{s}{ref_trimmed}>{alt_trimmed}"
        notes.append(
            f"Normalized single-base delins {_format_delins(orig_start, orig_end, alt_seq)} "
            f"to substitution {hgvs_norm}."
        )
        return (
            VariantType.SUBSTITUTION,
            s,
            s,
            ref_trimmed,
            alt_trimmed,
            hgvs_norm,
            True,
            notes,
        )

    hgvs_norm = _format_delins(s, e, alt_trimmed)
    was_trimmed = (s != orig_start) or (e != orig_end) or (alt_trimmed != alt_seq)
    if was_trimmed:
        notes.append(
            f"Trimmed shared flanking bases in delins to canonical {hgvs_norm}."
        )
    return (
        VariantType.DELINS,
        s,
        e,
        ref_trimmed,
        alt_trimmed,
        hgvs_norm,
        was_trimmed,
        notes,
    )


def normalize_and_apply_edit(cds_sequence: str, variant: ParsedVariant) -> EditResult:
    """Apply `variant` to `cds_sequence` and compute canonical HGVS 3'-rule normalization."""
    mut_cds = apply_variant_edit(cds_sequence, variant)
    delta_nt = len(mut_cds) - len(cds_sequence)

    if variant.variant_type == VariantType.SUBSTITUTION:
        norm_type = VariantType.SUBSTITUTION
        norm_start = variant.start
        norm_end = variant.end
        norm_ref = variant.ref_seq
        norm_alt = variant.alt_seq
        hgvs_norm = f"c.{norm_start}{norm_ref}>{norm_alt}"
        was_shifted = False
        notes: list[str] = []
    elif variant.variant_type == VariantType.DELETION:
        (
            norm_type,
            norm_start,
            norm_end,
            norm_ref,
            norm_alt,
            hgvs_norm,
            was_shifted,
            notes,
        ) = _normalize_deletion(cds_sequence, variant.start, variant.end)
        if variant.supplied_ref is not None and not was_shifted:
            notes.append(f"Omitted redundant deleted bases in canonical form {hgvs_norm}.")
    elif variant.variant_type == VariantType.DUPLICATION:
        (
            norm_type,
            norm_start,
            norm_end,
            norm_ref,
            norm_alt,
            hgvs_norm,
            was_shifted,
            notes,
        ) = _normalize_duplication(cds_sequence, variant.start, variant.end)
        if variant.supplied_ref is not None and not was_shifted:
            notes.append(f"Omitted redundant duplicated bases in canonical form {hgvs_norm}.")
    elif variant.variant_type == VariantType.INSERTION:
        (
            norm_type,
            norm_start,
            norm_end,
            norm_ref,
            norm_alt,
            hgvs_norm,
            was_shifted,
            notes,
        ) = _normalize_insertion(cds_sequence, variant.start, variant.alt_seq)
    elif variant.variant_type == VariantType.DELINS:
        (
            norm_type,
            norm_start,
            norm_end,
            norm_ref,
            norm_alt,
            hgvs_norm,
            was_shifted,
            notes,
        ) = _normalize_delins(
            cds_sequence,
            variant.start,
            variant.end,
            variant.ref_seq,
            variant.alt_seq,
        )
    else:
        raise ValueError(f"Unsupported variant type: {variant.variant_type}")

    # Invariance verification: normalized edit must produce the exact same mutant CDS.
    verified_mut = _apply_edit_coords(cds_sequence, norm_type, norm_start, norm_end, norm_alt)
    if verified_mut != mut_cds:
        raise RuntimeError(
            f"Normalization invariance failure: '{variant.hgvs_c}' and '{hgvs_norm}' "
            "produced different mutant CDS sequences."
        )

    return EditResult(
        hgvs_c_input=variant.raw_input,
        hgvs_c_normalized=hgvs_norm,
        normalized_variant_type=norm_type,
        normalized_start=norm_start,
        normalized_end=norm_end,
        normalized_ref_seq=norm_ref,
        normalized_alt_seq=norm_alt,
        wt_cds=cds_sequence,
        mut_cds=mut_cds,
        delta_nt=delta_nt,
        was_shifted=was_shifted,
        normalization_notes=tuple(notes),
    )
