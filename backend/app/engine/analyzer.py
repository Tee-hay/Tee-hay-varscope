"""End-to-end pure-Python orchestrator for VarScope variant analysis."""

from collections.abc import Sequence

from app.engine.hgvs_parser import parse_hgvs_c
from app.engine.nmd import predict_nmd
from app.engine.normalizer import normalize_and_apply_edit
from app.engine.translator import simulate_translation
from app.engine.types import AnalysisResult, ExonCoordinate


def analyze_variant(
    cds_sequence: str,
    exons: Sequence[ExonCoordinate],
    hgvs_c: str,
    *,
    accession: str | None = None,
    engine_version: str = "0.1.0",
) -> AnalysisResult:
    """Run the full deterministic Phase 1 pipeline: parse, normalize, translate, and predict NMD."""
    parsed = parse_hgvs_c(
        hgvs_c,
        cds_sequence,
        expected_accession=accession,
    )
    edit = normalize_and_apply_edit(cds_sequence, parsed)
    translation = simulate_translation(edit, parsed)
    nmd = predict_nmd(exons, parsed, edit, translation)

    trace: list[str] = [
        (
            f"Parsed '{parsed.raw_input}' as {parsed.variant_type.value} "
            f"at c.{parsed.start}"
            f"{'' if parsed.start == parsed.end else f'_{parsed.end}'} "
            f"(ref='{parsed.ref_seq or '-'}', alt='{parsed.alt_seq or '-'}')."
        ),
        (
            f"Applied edit to {len(edit.wt_cds)} nt CDS: normalized to '{edit.hgvs_c_normalized}', "
            f"mutant length {len(edit.mut_cds)} nt (delta_nt={edit.delta_nt:+d})."
        ),
    ]
    trace.extend(edit.normalization_notes)

    if translation.has_ptc:
        trace.append(
            f"Translated mutant ORF: consequence='{translation.consequence_class.value}', "
            f"protein='{translation.hgvs_p_three_letter}' ({translation.hgvs_p_one_letter}), "
            f"is_frameshift={translation.is_frameshift}, "
            f"PTC at codon {translation.ptc_codon_index} "
            f"(mutant nt {translation.ptc_start_mut}..{translation.ptc_end_mut})."
        )
    else:
        trace.append(
            f"Translated mutant ORF: consequence='{translation.consequence_class.value}', "
            f"protein='{translation.hgvs_p_three_letter}' ({translation.hgvs_p_one_letter}), "
            f"is_frameshift={translation.is_frameshift}, has_ptc=False."
        )
    trace.extend(translation.notes)

    trace.append(f"NMD prediction: {nmd.prediction.value}. {nmd.rationale}")

    return AnalysisResult(
        engine_version=engine_version,
        accession=accession or parsed.accession,
        parsed=parsed,
        edit=edit,
        translation=translation,
        nmd=nmd,
        reasoning_trace=tuple(trace),
    )
