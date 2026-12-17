"""Nonsense-mediated mRNA decay (NMD) prediction engine using the EJC distance model."""

from collections.abc import Sequence

from app.engine.types import (
    EditResult,
    ExonCoordinate,
    NMDPrediction,
    NMDResult,
    ParsedVariant,
    TranslationResult,
    VariantType,
)

# Threshold constants from ARCHITECTURE.md Section 6.3.
NMD_ESCAPE_LOWER_NT = 50
NMD_ESCAPE_UPPER_NT = 55
START_PROXIMAL_WINDOW_NT = 150

# Canonical identifiers recorded in NMDResult.escape_rules_triggered.
ESCAPE_RULE_SINGLE_EXON = "SINGLE_EXON"
ESCAPE_RULE_LAST_EXON = "LAST_EXON"
ESCAPE_RULE_50_55_NT = "RULE_50_55_NT"
ESCAPE_RULE_START_PROXIMAL = "START_PROXIMAL"


def _detect_crossed_junctions(
    ordered_exons: list[ExonCoordinate],
    parsed: ParsedVariant,
) -> tuple[int, ...]:
    """Identify any exon-exon junction coordinates crossed or directly abutted by the edit."""
    if len(ordered_exons) < 2:
        return ()

    junctions = [exon.cds_end for exon in ordered_exons[:-1]]
    crossed: list[int] = []
    for j_pos in junctions:
        if parsed.variant_type == VariantType.INSERTION:
            if parsed.start == j_pos:
                crossed.append(j_pos)
        elif parsed.variant_type == VariantType.DUPLICATION:
            if parsed.start <= j_pos <= parsed.end:
                crossed.append(j_pos)
        else:
            # Substitution, deletion, or delins spanning across j_pos|j_pos+1.
            if parsed.start <= j_pos < parsed.end:
                crossed.append(j_pos)
    return tuple(crossed)


def _map_last_junction_to_mutant(
    j_ref: int,
    parsed: ParsedVariant,
    delta_nt: int,
) -> int:
    """Map the reference last exon-exon junction coordinate `j_ref` into mutant CDS coordinates."""
    if parsed.variant_type == VariantType.INSERTION:
        # Insertion lies strictly between `parsed.start` (left) and `parsed.end` (left + 1).
        if parsed.start <= j_ref:
            return j_ref + delta_nt
        return j_ref

    if parsed.variant_type == VariantType.DUPLICATION:
        # Tandem copy is inserted immediately 3' of `parsed.end`.
        if parsed.end <= j_ref:
            return j_ref + delta_nt
        return j_ref

    # Substitution, deletion, or delins spanning [parsed.start, parsed.end].
    if parsed.end <= j_ref:
        return j_ref + delta_nt
    if parsed.start > j_ref:
        return j_ref

    # Variant spans directly across j_ref|j_ref+1: preserve bases upstream of parsed.start plus
    # any inserted replacement sequence as the conservative mapped junction position.
    return max(0, (parsed.start - 1) + len(parsed.alt_seq))


def predict_nmd(
    exons: Sequence[ExonCoordinate],
    parsed: ParsedVariant,
    edit: EditResult,
    translation: TranslationResult,
) -> NMDResult:
    """Predict NMD sensitivity or escape for a simulated variant against transcript exons."""
    if not exons:
        raise ValueError("At least one coding exon is required for NMD prediction.")

    ordered_exons = sorted(exons, key=lambda exon: exon.exon_number)
    exon_count = len(ordered_exons)
    crossed_junctions = _detect_crossed_junctions(ordered_exons, parsed)
    spans_junction = len(crossed_junctions) > 0

    warnings: list[str] = []
    if spans_junction:
        junction_list = ", ".join(f"{j}|{j + 1}" for j in crossed_junctions)
        warnings.append(
            f"Variant crosses or directly abuts annotated exon-exon junction(s) ({junction_list}); "
            "splice-site effects are not modeled in Phase 1 CDS-only analysis."
        )

    last_ejc_ref: int | None = ordered_exons[-2].cds_end if exon_count >= 2 else None
    last_ejc_mut: int | None = (
        _map_last_junction_to_mutant(last_ejc_ref, parsed, edit.delta_nt)
        if last_ejc_ref is not None
        else None
    )

    # 1. No PTC detected -> NOT_APPLICABLE.
    if not translation.has_ptc:
        return NMDResult(
            prediction=NMDPrediction.NOT_APPLICABLE,
            distance_to_last_ejc_nt=None,
            last_ejc_ref_pos=last_ejc_ref,
            last_ejc_mut_pos=last_ejc_mut,
            escape_rules_triggered=(),
            spans_exon_junction=spans_junction,
            junctions_crossed=crossed_junctions,
            warnings=tuple(warnings),
            rationale=(
                f"NMD prediction is not applicable because consequence "
                f"'{translation.consequence_class.value}' does not introduce a premature "
                "termination codon."
            ),
        )

    if (
        translation.ptc_start_mut is None
        or translation.ptc_end_mut is None
        or translation.ptc_codon_index is None
    ):
        raise ValueError("TranslationResult marked has_ptc=True without PTC coordinates.")

    ptc_start_mut = translation.ptc_start_mut
    ptc_end_mut = translation.ptc_end_mut
    ptc_codon = translation.ptc_codon_index
    is_start_proximal = ptc_start_mut <= START_PROXIMAL_WINDOW_NT

    # 2. Single-exon transcript -> NMD_ESCAPE_SINGLE_EXON.
    if exon_count == 1:
        triggered: list[str] = [ESCAPE_RULE_SINGLE_EXON]
        if is_start_proximal:
            triggered.append(ESCAPE_RULE_START_PROXIMAL)
        rationale = (
            f"PTC at codon {ptc_codon} (mutant CDS nt {ptc_start_mut}..{ptc_end_mut}) is "
            "predicted to escape NMD because this transcript has a single coding exon and no "
            "exon-exon junctions for EJC deposition."
        )
        if is_start_proximal:
            rationale += (
                f" Start-proximal escape (ptc_start_mut {ptc_start_mut} <= "
                f"{START_PROXIMAL_WINDOW_NT} nt) also applies."
            )
        return NMDResult(
            prediction=NMDPrediction.NMD_ESCAPE_SINGLE_EXON,
            distance_to_last_ejc_nt=None,
            last_ejc_ref_pos=None,
            last_ejc_mut_pos=None,
            escape_rules_triggered=tuple(triggered),
            spans_exon_junction=False,
            junctions_crossed=(),
            warnings=tuple(warnings),
            rationale=rationale,
        )

    # Multi-exon transcript: compute d = J_mut - ptc_end_mut.
    assert last_ejc_mut is not None
    assert last_ejc_ref is not None
    distance_nt = last_ejc_mut - ptc_end_mut

    is_last_exon = ptc_end_mut > last_ejc_mut
    is_under_50_nt = 0 <= distance_nt < NMD_ESCAPE_LOWER_NT
    is_borderline_50_55 = NMD_ESCAPE_LOWER_NT <= distance_nt <= NMD_ESCAPE_UPPER_NT

    # Record ALL triggered biological escape rules for full curator transparency.
    triggered_rules: list[str] = []
    if is_last_exon:
        triggered_rules.append(ESCAPE_RULE_LAST_EXON)
    if is_under_50_nt:
        triggered_rules.append(ESCAPE_RULE_50_55_NT)
    if is_start_proximal:
        triggered_rules.append(ESCAPE_RULE_START_PROXIMAL)

    junction_note = (
        f"last exon-exon junction at mutant nt {last_ejc_mut} "
        f"(reference J_ref={last_ejc_ref}, delta_nt={edit.delta_nt:+d})"
        if last_ejc_mut != last_ejc_ref
        else f"last exon-exon junction at nt {last_ejc_mut}"
    )

    if is_last_exon:
        prediction = NMDPrediction.NMD_ESCAPE_LAST_EXON
        rationale = (
            f"PTC at codon {ptc_codon} (mutant CDS nt {ptc_start_mut}..{ptc_end_mut}) extends "
            f"downstream of the {junction_note} (d = {distance_nt} nt), leaving no downstream "
            "EJC to trigger NMD (last-exon escape)."
        )
    elif is_under_50_nt:
        prediction = NMDPrediction.NMD_ESCAPE_50_55_RULE
        rationale = (
            f"PTC at codon {ptc_codon} (mutant CDS nt {ptc_start_mut}..{ptc_end_mut}) lies "
            f"{distance_nt} nt (< {NMD_ESCAPE_LOWER_NT} nt) upstream of the {junction_note}, "
            "predicted to escape NMD via the 50-55 nt penultimate-exon rule."
        )
        if is_start_proximal:
            rationale += (
                f" Start-proximal escape (ptc_start_mut {ptc_start_mut} <= "
                f"{START_PROXIMAL_WINDOW_NT} nt) also applies."
            )
    elif is_start_proximal:
        prediction = NMDPrediction.NMD_ESCAPE_START_PROXIMAL
        rationale = (
            f"PTC at codon {ptc_codon} (mutant CDS nt {ptc_start_mut}..{ptc_end_mut}) lies "
            f"within the first {START_PROXIMAL_WINDOW_NT} nt of the CDS (start-proximal escape), "
            f"despite sitting {distance_nt} nt upstream of the {junction_note}."
        )
    elif is_borderline_50_55:
        prediction = NMDPrediction.NMD_BORDERLINE_50_55_RULE
        rationale = (
            f"PTC at codon {ptc_codon} (mutant CDS nt {ptc_start_mut}..{ptc_end_mut}) lies "
            f"{distance_nt} nt upstream of the {junction_note}, within the empirical "
            f"{NMD_ESCAPE_LOWER_NT}-{NMD_ESCAPE_UPPER_NT} nt NMD transition zone; manual curator "
            "review is recommended."
        )
    else:
        prediction = NMDPrediction.NMD_TRIGGERED
        rationale = (
            f"PTC at codon {ptc_codon} (mutant CDS nt {ptc_start_mut}..{ptc_end_mut}) lies "
            f"{distance_nt} nt (> {NMD_ESCAPE_UPPER_NT} nt) upstream of the {junction_note} "
            f"and downstream of the {START_PROXIMAL_WINDOW_NT} nt start-proximal window, "
            "predicted to trigger EJC-dependent NMD."
        )

    if warnings:
        rationale += f" Warning: {warnings[0]}"

    return NMDResult(
        prediction=prediction,
        distance_to_last_ejc_nt=distance_nt,
        last_ejc_ref_pos=last_ejc_ref,
        last_ejc_mut_pos=last_ejc_mut,
        escape_rules_triggered=tuple(triggered_rules),
        spans_exon_junction=spans_junction,
        junctions_crossed=crossed_junctions,
        warnings=tuple(warnings),
        rationale=rationale,
    )
