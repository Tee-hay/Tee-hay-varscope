"""Wild-type vs. mutant CDS translation, frameshift/PTC detection, and HGVS p. formatting."""

from app.engine.genetic_code import aa1_to_aa3, seq1_to_seq3, translate_codon
from app.engine.types import (
    CodonDiff,
    ConsequenceClass,
    EditResult,
    ParsedVariant,
    TranslationResult,
    VariantType,
)

_MAX_DIFF_WINDOW_CODONS = 120
_DIFF_FLANK_CODONS = 3


def _translate_orf(cds: str) -> tuple[list[str], list[str], int | None, int]:
    """Translate a CDS from position 1 until the first stop codon or end of sequence.

    Returns:
        codons: List of translated 3-nt DNA codons (including the terminating stop codon if hit).
        residues: List of 1-letter amino acids prior to the terminating stop codon.
        stop_codon_index: 1-based codon index of the first stop codon, or None if not reached.
        trailing_nt: Remaining nucleotides (<3) if CDS ended without hitting a stop codon.
    """
    codons: list[str] = []
    residues: list[str] = []
    stop_codon_index: int | None = None

    complete_end = (len(cds) // 3) * 3
    for offset in range(0, complete_end, 3):
        codon = cds[offset : offset + 3]
        aa1 = translate_codon(codon)
        codons.append(codon)
        if aa1 == "*":
            stop_codon_index = (offset // 3) + 1
            break
        residues.append(aa1)

    trailing_nt = 0 if stop_codon_index is not None else len(cds) % 3
    return codons, residues, stop_codon_index, trailing_nt


def _build_codon_diffs(
    wt_codons: list[str],
    wt_residues: list[str],
    mut_codons: list[str],
    mut_residues: list[str],
    mut_stop_codon: int | None,
    *,
    force_codon_index: int | None = None,
) -> tuple[CodonDiff, ...]:
    """Build a compact window of 1-based codon comparisons around the altered region."""
    wt_stream = wt_residues + ["*"]
    mut_stream = mut_residues + (["*"] if mut_stop_codon is not None else [])
    total_codons = max(len(wt_codons), len(mut_codons))

    changed_indices: list[int] = []
    for idx in range(total_codons):
        wt_c = wt_codons[idx] if idx < len(wt_codons) else None
        mut_c = mut_codons[idx] if idx < len(mut_codons) else None
        wt_a = wt_stream[idx] if idx < len(wt_stream) else None
        mut_a = mut_stream[idx] if idx < len(mut_stream) else None
        if wt_c != mut_c or wt_a != mut_a:
            changed_indices.append(idx)

    if not changed_indices:
        if force_codon_index is None:
            return ()
        anchor = max(0, min(force_codon_index - 1, total_codons - 1))
        win_start = max(0, anchor - _DIFF_FLANK_CODONS)
        win_end = min(total_codons, anchor + _DIFF_FLANK_CODONS + 1)
    else:
        win_start = max(0, changed_indices[0] - _DIFF_FLANK_CODONS)
        win_end = min(total_codons, changed_indices[-1] + _DIFF_FLANK_CODONS + 1)

    if win_end - win_start > _MAX_DIFF_WINDOW_CODONS:
        win_end = win_start + _MAX_DIFF_WINDOW_CODONS

    diffs: list[CodonDiff] = []
    for idx in range(win_start, win_end):
        codon_index = idx + 1
        wt_c = wt_codons[idx] if idx < len(wt_codons) else None
        mut_c = mut_codons[idx] if idx < len(mut_codons) else None
        wt_a = wt_stream[idx] if idx < len(wt_stream) else None
        mut_a = mut_stream[idx] if idx < len(mut_stream) else None
        diffs.append(
            CodonDiff(
                codon_index=codon_index,
                cds_start=(codon_index - 1) * 3 + 1,
                cds_end=codon_index * 3,
                wt_codon=wt_c,
                mut_codon=mut_c,
                wt_aa_one=wt_a,
                mut_aa_one=mut_a,
                wt_aa_three=aa1_to_aa3(wt_a) if wt_a is not None else None,
                mut_aa_three=aa1_to_aa3(mut_a) if mut_a is not None else None,
                changed=(wt_c != mut_c or wt_a != mut_a),
            )
        )
    return tuple(diffs)


def _find_first_diverging_codon(
    wt_residues: list[str],
    mut_residues: list[str],
    mut_stop_codon: int | None,
) -> int | None:
    """Return the 1-based index of the first diverging residue (or stop) between WT and mutant."""
    wt_stream = wt_residues + ["*"]
    mut_stream = mut_residues + (["*"] if mut_stop_codon is not None else [])
    max_len = max(len(wt_stream), len(mut_stream))
    for idx in range(max_len):
        wt_a = wt_stream[idx] if idx < len(wt_stream) else None
        mut_a = mut_stream[idx] if idx < len(mut_stream) else None
        if wt_a != mut_a:
            return idx + 1
    return None


def _format_inframe_change(
    wt_residues: list[str],
    mut_residues: list[str],
) -> tuple[ConsequenceClass, str, str, list[str]]:
    """Classify and format an in-frame amino acid change without a PTC or stop-loss."""
    notes: list[str] = []
    wt_len = len(wt_residues)
    mut_len = len(mut_residues)

    prefix = 0
    min_len = min(wt_len, mut_len)
    while prefix < min_len and wt_residues[prefix] == mut_residues[prefix]:
        prefix += 1

    suffix = 0
    while (
        suffix < (min_len - prefix)
        and wt_residues[wt_len - 1 - suffix] == mut_residues[mut_len - 1 - suffix]
    ):
        suffix += 1

    wt_diff = wt_residues[prefix : wt_len - suffix]
    mut_diff = mut_residues[prefix : mut_len - suffix]

    # Single-residue missense substitution.
    if len(wt_diff) == 1 and len(mut_diff) == 1:
        pos = prefix + 1
        wt1 = wt_diff[0]
        mut1 = mut_diff[0]
        return (
            ConsequenceClass.MISSENSE,
            f"p.{aa1_to_aa3(wt1)}{pos}{aa1_to_aa3(mut1)}",
            f"p.{wt1}{pos}{mut1}",
            notes,
        )

    # In-frame deletion with HGVS protein 3'-shift.
    if len(wt_diff) > 0 and len(mut_diff) == 0:
        start = prefix + 1
        end = prefix + len(wt_diff)
        while end < wt_len and wt_residues[start - 1] == wt_residues[end]:
            start += 1
            end += 1
        if start == end:
            aa1 = wt_residues[start - 1]
            return (
                ConsequenceClass.INFRAME_DELETION,
                f"p.{aa1_to_aa3(aa1)}{start}del",
                f"p.{aa1}{start}del",
                notes,
            )
        start_aa = wt_residues[start - 1]
        end_aa = wt_residues[end - 1]
        return (
            ConsequenceClass.INFRAME_DELETION,
            f"p.{aa1_to_aa3(start_aa)}{start}_{aa1_to_aa3(end_aa)}{end}del",
            f"p.{start_aa}{start}_{end_aa}{end}del",
            notes,
        )

    # In-frame insertion or tandem amino acid duplication with HGVS protein 3'-shift.
    if len(wt_diff) == 0 and len(mut_diff) > 0:
        ins_pos = prefix  # 0-based insertion index in wt_residues (after 1-based `ins_pos`).
        ins_seq = list(mut_diff)
        k = len(ins_seq)
        while ins_pos < wt_len and ins_seq[0] == wt_residues[ins_pos]:
            ins_pos += 1
            ins_seq = ins_seq[1:] + [ins_seq[0]]

        if ins_pos >= k and wt_residues[ins_pos - k : ins_pos] == ins_seq:
            dup_start = ins_pos - k + 1
            dup_end = ins_pos
            if dup_start == dup_end:
                aa1 = wt_residues[dup_start - 1]
                return (
                    ConsequenceClass.INFRAME_DUPLICATION,
                    f"p.{aa1_to_aa3(aa1)}{dup_start}dup",
                    f"p.{aa1}{dup_start}dup",
                    notes,
                )
            start_aa = wt_residues[dup_start - 1]
            end_aa = wt_residues[dup_end - 1]
            return (
                ConsequenceClass.INFRAME_DUPLICATION,
                f"p.{aa1_to_aa3(start_aa)}{dup_start}_{aa1_to_aa3(end_aa)}{dup_end}dup",
                f"p.{start_aa}{dup_start}_{end_aa}{dup_end}dup",
                notes,
            )

        ins_one = "".join(ins_seq)
        ins_three = seq1_to_seq3(ins_one)
        if ins_pos == wt_len:
            left_aa = wt_residues[wt_len - 1]
            stop_pos = wt_len + 1
            return (
                ConsequenceClass.INFRAME_INSERTION,
                f"p.{aa1_to_aa3(left_aa)}{wt_len}_Ter{stop_pos}ins{ins_three}",
                f"p.{left_aa}{wt_len}_*{stop_pos}ins{ins_one}",
                notes,
            )
        left_aa = wt_residues[ins_pos - 1]
        right_aa = wt_residues[ins_pos]
        return (
            ConsequenceClass.INFRAME_INSERTION,
            f"p.{aa1_to_aa3(left_aa)}{ins_pos}_{aa1_to_aa3(right_aa)}{ins_pos + 1}ins{ins_three}",
            f"p.{left_aa}{ins_pos}_{right_aa}{ins_pos + 1}ins{ins_one}",
            notes,
        )

    # In-frame delins (replacing >=1 residues with >=1 different residues).
    start = prefix + 1
    end = prefix + len(wt_diff)
    mut_one = "".join(mut_diff)
    mut_three = seq1_to_seq3(mut_one)
    if start == end:
        aa1 = wt_residues[start - 1]
        return (
            ConsequenceClass.INFRAME_DELINS,
            f"p.{aa1_to_aa3(aa1)}{start}delins{mut_three}",
            f"p.{aa1}{start}delins{mut_one}",
            notes,
        )
    start_aa = wt_residues[start - 1]
    end_aa = wt_residues[end - 1]
    return (
        ConsequenceClass.INFRAME_DELINS,
        f"p.{aa1_to_aa3(start_aa)}{start}_{aa1_to_aa3(end_aa)}{end}delins{mut_three}",
        f"p.{start_aa}{start}_{end_aa}{end}delins{mut_one}",
        notes,
    )


def simulate_translation(
    edit: EditResult,
    parsed: ParsedVariant,
) -> TranslationResult:
    """Translate wild-type and mutant CDS, classify consequence, detect PTC, and format HGVS p."""
    wt_codons, wt_residues, wt_stop_codon_opt, _ = _translate_orf(edit.wt_cds)
    if wt_stop_codon_opt is None:
        raise ValueError("Reference CDS does not contain a terminal stop codon.")
    wt_stop_codon = wt_stop_codon_opt
    wt_protein = "".join(wt_residues)

    notes: list[str] = []

    # 1. Start-codon loss check (positions 1..3 of mutant CDS).
    if len(edit.mut_cds) < 3 or edit.mut_cds[:3] != "ATG":
        mut_codons, mut_residues, mut_stop_codon, trailing_nt = _translate_orf(edit.mut_cds)
        notes.append(
            "Initiation codon (c.1_3 ATG) was disrupted; Phase 1 reports p.Met1? without "
            "speculative downstream re-initiation."
        )
        diffs = _build_codon_diffs(
            wt_codons,
            wt_residues,
            mut_codons,
            mut_residues,
            mut_stop_codon,
            force_codon_index=1,
        )
        return TranslationResult(
            consequence_class=ConsequenceClass.START_LOSS,
            hgvs_p_three_letter="p.Met1?",
            hgvs_p_one_letter="p.M1?",
            is_frameshift=False,
            has_ptc=False,
            wt_protein=wt_protein,
            mut_protein="",
            wt_stop_codon=wt_stop_codon,
            mut_stop_codon=None,
            ptc_codon_index=None,
            ptc_start_mut=None,
            ptc_end_mut=None,
            first_diverging_codon=1,
            frameshift_stop_offset=None,
            reached_cds_end_without_stop=False,
            trailing_nt=trailing_nt,
            codon_diffs=diffs,
            notes=tuple(notes),
        )

    mut_codons, mut_residues, mut_stop_codon, trailing_nt = _translate_orf(edit.mut_cds)
    mut_protein = "".join(mut_residues)
    reached_end_no_stop = mut_stop_codon is None

    first_div = _find_first_diverging_codon(wt_residues, mut_residues, mut_stop_codon)
    affected_codon = ((edit.normalized_start - 1) // 3) + 1
    diffs = _build_codon_diffs(
        wt_codons,
        wt_residues,
        mut_codons,
        mut_residues,
        mut_stop_codon,
        force_codon_index=affected_codon,
    )

    # 2. Identical translated protein and preserved termination position -> synonymous.
    if first_div is None:
        if (
            edit.normalized_variant_type == VariantType.SUBSTITUTION
            and affected_codon <= wt_stop_codon
        ):
            if affected_codon == wt_stop_codon:
                hgvs_p3 = f"p.Ter{wt_stop_codon}="
                hgvs_p1 = f"p.*{wt_stop_codon}="
            else:
                aa1 = wt_residues[affected_codon - 1]
                hgvs_p3 = f"p.{aa1_to_aa3(aa1)}{affected_codon}="
                hgvs_p1 = f"p.{aa1}{affected_codon}="
        else:
            hgvs_p3 = "p.(=)"
            hgvs_p1 = "p.(=)"

        return TranslationResult(
            consequence_class=ConsequenceClass.SYNONYMOUS,
            hgvs_p_three_letter=hgvs_p3,
            hgvs_p_one_letter=hgvs_p1,
            is_frameshift=False,
            has_ptc=False,
            wt_protein=wt_protein,
            mut_protein=mut_protein,
            wt_stop_codon=wt_stop_codon,
            mut_stop_codon=mut_stop_codon,
            ptc_codon_index=None,
            ptc_start_mut=None,
            ptc_end_mut=None,
            first_diverging_codon=None,
            frameshift_stop_offset=None,
            reached_cds_end_without_stop=False,
            trailing_nt=0,
            codon_diffs=diffs,
            notes=tuple(notes),
        )

    # 3. Stop-loss when all coding residues 1..(wt_stop_codon - 1) are unchanged and only the
    #    native stop codon is disrupted (including indels directly within the native stop codon).
    if first_div == wt_stop_codon:
        if mut_stop_codon is None:
            if len(mut_residues) >= wt_stop_codon:
                new_aa1 = mut_residues[wt_stop_codon - 1]
                hgvs_p3 = f"p.Ter{wt_stop_codon}{aa1_to_aa3(new_aa1)}ext*?"
                hgvs_p1 = f"p.*{wt_stop_codon}{new_aa1}ext*?"
            else:
                hgvs_p3 = f"p.Ter{wt_stop_codon}?"
                hgvs_p1 = f"p.*{wt_stop_codon}?"
            notes.append(
                "Native stop codon was lost; downstream 3' UTR stop position is unknown in "
                "Phase 1 CDS-only mode."
            )
            return TranslationResult(
                consequence_class=ConsequenceClass.STOP_LOSS,
                hgvs_p_three_letter=hgvs_p3,
                hgvs_p_one_letter=hgvs_p1,
                is_frameshift=False,
                has_ptc=False,
                wt_protein=wt_protein,
                mut_protein=mut_protein,
                wt_stop_codon=wt_stop_codon,
                mut_stop_codon=None,
                ptc_codon_index=None,
                ptc_start_mut=None,
                ptc_end_mut=None,
                first_diverging_codon=wt_stop_codon,
                frameshift_stop_offset=None,
                reached_cds_end_without_stop=True,
                trailing_nt=trailing_nt,
                codon_diffs=diffs,
                notes=tuple(notes),
            )
        # In-frame insertion right before the native stop codon that preserves termination.
        if edit.delta_nt % 3 == 0 and mut_stop_codon == wt_stop_codon + (edit.delta_nt // 3):
            consequence, hgvs_p3, hgvs_p1, extra_notes = _format_inframe_change(
                wt_residues,
                mut_residues,
            )
            notes.extend(extra_notes)
            return TranslationResult(
                consequence_class=consequence,
                hgvs_p_three_letter=hgvs_p3,
                hgvs_p_one_letter=hgvs_p1,
                is_frameshift=False,
                has_ptc=False,
                wt_protein=wt_protein,
                mut_protein=mut_protein,
                wt_stop_codon=wt_stop_codon,
                mut_stop_codon=mut_stop_codon,
                ptc_codon_index=None,
                ptc_start_mut=None,
                ptc_end_mut=None,
                first_diverging_codon=first_div,
                frameshift_stop_offset=None,
                reached_cds_end_without_stop=False,
                trailing_nt=0,
                codon_diffs=diffs,
                notes=tuple(notes),
            )
        # Native stop replaced by sense codons then hitting a later stop inside an inserted tail.
        new_aa1 = mut_residues[wt_stop_codon - 1]
        ext_len = mut_stop_codon - wt_stop_codon
        return TranslationResult(
            consequence_class=ConsequenceClass.STOP_LOSS,
            hgvs_p_three_letter=f"p.Ter{wt_stop_codon}{aa1_to_aa3(new_aa1)}extTer{ext_len}",
            hgvs_p_one_letter=f"p.*{wt_stop_codon}{new_aa1}ext*{ext_len}",
            is_frameshift=(edit.delta_nt % 3 != 0),
            has_ptc=False,
            wt_protein=wt_protein,
            mut_protein=mut_protein,
            wt_stop_codon=wt_stop_codon,
            mut_stop_codon=mut_stop_codon,
            ptc_codon_index=None,
            ptc_start_mut=None,
            ptc_end_mut=None,
            first_diverging_codon=wt_stop_codon,
            frameshift_stop_offset=None,
            reached_cds_end_without_stop=False,
            trailing_nt=0,
            codon_diffs=diffs,
            notes=tuple(notes),
        )

    # 4. Frameshift variants (delta_nt not divisible by 3, diverging before native stop).
    if edit.delta_nt % 3 != 0:
        wt_aa1 = wt_residues[first_div - 1]
        wt_aa3 = aa1_to_aa3(wt_aa1)

        if mut_stop_codon == first_div:
            # Immediate termination codon at the first altered residue: HGVS omits 'fs'.
            ptc_start = (mut_stop_codon - 1) * 3 + 1
            ptc_end = mut_stop_codon * 3
            notes.append(
                f"Frameshift introduces an immediate termination codon at codon {mut_stop_codon}; "
                "HGVS nomenclature omits the 'fs' suffix."
            )
            return TranslationResult(
                consequence_class=ConsequenceClass.FRAMESHIFT,
                hgvs_p_three_letter=f"p.{wt_aa3}{first_div}Ter",
                hgvs_p_one_letter=f"p.{wt_aa1}{first_div}*",
                is_frameshift=True,
                has_ptc=True,
                wt_protein=wt_protein,
                mut_protein=mut_protein,
                wt_stop_codon=wt_stop_codon,
                mut_stop_codon=mut_stop_codon,
                ptc_codon_index=mut_stop_codon,
                ptc_start_mut=ptc_start,
                ptc_end_mut=ptc_end,
                first_diverging_codon=first_div,
                frameshift_stop_offset=1,
                reached_cds_end_without_stop=False,
                trailing_nt=0,
                codon_diffs=diffs,
                notes=tuple(notes),
            )

        if mut_stop_codon is not None:
            new_aa1 = mut_residues[first_div - 1]
            new_aa3 = aa1_to_aa3(new_aa1)
            stop_offset = mut_stop_codon - first_div + 1
            ptc_start = (mut_stop_codon - 1) * 3 + 1
            ptc_end = mut_stop_codon * 3

            # Confirm PTC terminates upstream of the native stop boundary.
            native_stop_start_ref = len(edit.wt_cds) - 2
            edit_before_stop = (
                parsed.start < native_stop_start_ref
                if parsed.variant_type == VariantType.INSERTION
                else parsed.end < native_stop_start_ref
            )
            native_stop_start_mut = (
                len(edit.mut_cds) - 2 if edit_before_stop else native_stop_start_ref
            )
            has_ptc = ptc_start < native_stop_start_mut

            return TranslationResult(
                consequence_class=ConsequenceClass.FRAMESHIFT,
                hgvs_p_three_letter=f"p.{wt_aa3}{first_div}{new_aa3}fsTer{stop_offset}",
                hgvs_p_one_letter=f"p.{wt_aa1}{first_div}{new_aa1}fs*{stop_offset}",
                is_frameshift=True,
                has_ptc=has_ptc,
                wt_protein=wt_protein,
                mut_protein=mut_protein,
                wt_stop_codon=wt_stop_codon,
                mut_stop_codon=mut_stop_codon,
                ptc_codon_index=mut_stop_codon if has_ptc else None,
                ptc_start_mut=ptc_start if has_ptc else None,
                ptc_end_mut=ptc_end if has_ptc else None,
                first_diverging_codon=first_div,
                frameshift_stop_offset=stop_offset,
                reached_cds_end_without_stop=False,
                trailing_nt=0,
                codon_diffs=diffs,
                notes=tuple(notes),
            )

        # Frameshift reads through the end of the annotated CDS without encountering a stop codon.
        if first_div <= len(mut_residues):
            new_aa1 = mut_residues[first_div - 1]
            new_aa3 = aa1_to_aa3(new_aa1)
            hgvs_p3 = f"p.{wt_aa3}{first_div}{new_aa3}fsTer?"
            hgvs_p1 = f"p.{wt_aa1}{first_div}{new_aa1}fs*?"
        else:
            hgvs_p3 = f"p.{wt_aa3}{first_div}fsTer?"
            hgvs_p1 = f"p.{wt_aa1}{first_div}fs*?"

        notes.append(
            "Frameshift reaches the end of the annotated CDS without hitting a termination codon; "
            "downstream 3' UTR stop position is unknown in Phase 1."
        )
        return TranslationResult(
            consequence_class=ConsequenceClass.FRAMESHIFT,
            hgvs_p_three_letter=hgvs_p3,
            hgvs_p_one_letter=hgvs_p1,
            is_frameshift=True,
            has_ptc=False,
            wt_protein=wt_protein,
            mut_protein=mut_protein,
            wt_stop_codon=wt_stop_codon,
            mut_stop_codon=None,
            ptc_codon_index=None,
            ptc_start_mut=None,
            ptc_end_mut=None,
            first_diverging_codon=first_div,
            frameshift_stop_offset=None,
            reached_cds_end_without_stop=True,
            trailing_nt=trailing_nt,
            codon_diffs=diffs,
            notes=tuple(notes),
        )

    # 5. In-frame variants (delta_nt % 3 == 0).
    expected_native_stop_codon = wt_stop_codon + (edit.delta_nt // 3)

    # 5a. In-frame premature termination codon (nonsense substitution or stop-creating indel).
    if mut_stop_codon is not None and mut_stop_codon < expected_native_stop_codon:
        ptc_start = (mut_stop_codon - 1) * 3 + 1
        ptc_end = mut_stop_codon * 3

        if first_div == mut_stop_codon and mut_stop_codon <= len(wt_residues):
            wt_aa1 = wt_residues[mut_stop_codon - 1]
            hgvs_p3 = f"p.{aa1_to_aa3(wt_aa1)}{mut_stop_codon}Ter"
            hgvs_p1 = f"p.{wt_aa1}{mut_stop_codon}*"
        else:
            inserted_before_stop = "".join(mut_residues[first_div - 1 : mut_stop_codon - 1])
            wt_start_aa = wt_residues[first_div - 1]
            if mut_stop_codon <= len(wt_residues) and first_div < mut_stop_codon:
                wt_end_aa = wt_residues[mut_stop_codon - 1]
                hgvs_p3 = (
                    f"p.{aa1_to_aa3(wt_start_aa)}{first_div}_"
                    f"{aa1_to_aa3(wt_end_aa)}{mut_stop_codon}"
                    f"delins{seq1_to_seq3(inserted_before_stop)}Ter"
                )
                hgvs_p1 = (
                    f"p.{wt_start_aa}{first_div}_{wt_end_aa}{mut_stop_codon}"
                    f"delins{inserted_before_stop}*"
                )
            else:
                hgvs_p3 = (
                    f"p.{aa1_to_aa3(wt_start_aa)}{first_div}"
                    f"delins{seq1_to_seq3(inserted_before_stop)}Ter"
                )
                hgvs_p1 = f"p.{wt_start_aa}{first_div}delins{inserted_before_stop}*"

        return TranslationResult(
            consequence_class=ConsequenceClass.NONSENSE,
            hgvs_p_three_letter=hgvs_p3,
            hgvs_p_one_letter=hgvs_p1,
            is_frameshift=False,
            has_ptc=True,
            wt_protein=wt_protein,
            mut_protein=mut_protein,
            wt_stop_codon=wt_stop_codon,
            mut_stop_codon=mut_stop_codon,
            ptc_codon_index=mut_stop_codon,
            ptc_start_mut=ptc_start,
            ptc_end_mut=ptc_end,
            first_diverging_codon=first_div,
            frameshift_stop_offset=None,
            reached_cds_end_without_stop=False,
            trailing_nt=0,
            codon_diffs=diffs,
            notes=tuple(notes),
        )

    # 5b. In-frame edit that eliminates the native stop codon (e.g., deletion across the stop).
    if mut_stop_codon is None:
        wt_aa1 = wt_residues[first_div - 1]
        new_aa1 = mut_residues[first_div - 1] if first_div <= len(mut_residues) else None
        if new_aa1 is not None:
            hgvs_p3 = f"p.{aa1_to_aa3(wt_aa1)}{first_div}{aa1_to_aa3(new_aa1)}ext*?"
            hgvs_p1 = f"p.{wt_aa1}{first_div}{new_aa1}ext*?"
        else:
            hgvs_p3 = f"p.{aa1_to_aa3(wt_aa1)}{first_div}_Ter{wt_stop_codon}del"
            hgvs_p1 = f"p.{wt_aa1}{first_div}_*{wt_stop_codon}del"
        notes.append(
            "In-frame edit disrupted the native stop codon; downstream 3' UTR stop position "
            "is unknown in Phase 1 CDS-only mode."
        )
        return TranslationResult(
            consequence_class=ConsequenceClass.STOP_LOSS,
            hgvs_p_three_letter=hgvs_p3,
            hgvs_p_one_letter=hgvs_p1,
            is_frameshift=False,
            has_ptc=False,
            wt_protein=wt_protein,
            mut_protein=mut_protein,
            wt_stop_codon=wt_stop_codon,
            mut_stop_codon=None,
            ptc_codon_index=None,
            ptc_start_mut=None,
            ptc_end_mut=None,
            first_diverging_codon=first_div,
            frameshift_stop_offset=None,
            reached_cds_end_without_stop=reached_end_no_stop,
            trailing_nt=trailing_nt,
            codon_diffs=diffs,
            notes=tuple(notes),
        )

    # 5c. Standard in-frame missense, deletion, duplication, insertion, or delins.
    consequence, hgvs_p3, hgvs_p1, extra_notes = _format_inframe_change(wt_residues, mut_residues)
    notes.extend(extra_notes)
    return TranslationResult(
        consequence_class=consequence,
        hgvs_p_three_letter=hgvs_p3,
        hgvs_p_one_letter=hgvs_p1,
        is_frameshift=False,
        has_ptc=False,
        wt_protein=wt_protein,
        mut_protein=mut_protein,
        wt_stop_codon=wt_stop_codon,
        mut_stop_codon=mut_stop_codon,
        ptc_codon_index=None,
        ptc_start_mut=None,
        ptc_end_mut=None,
        first_diverging_codon=first_div,
        frameshift_stop_offset=None,
        reached_cds_end_without_stop=False,
        trailing_nt=0,
        codon_diffs=diffs,
        notes=tuple(notes),
    )
