"""Service operations bridging the pure bioinformatics engine with VariantAnalysis storage."""

from sqlalchemy import select
from sqlalchemy.orm import Session, joinedload

from app.db.models import Transcript, VariantAnalysis
from app.engine.analyzer import analyze_variant
from app.engine.types import ExonCoordinate
from app.schemas.analysis import (
    AnalysisPayload,
    AnalyzeVariantRequest,
    SavedAnalysisDetail,
    SavedAnalysisSummary,
    VariantAnalysisResponse,
)
from app.services.exceptions import ResourceNotFoundError
from app.services.transcript_service import get_transcript_by_accession


def _to_saved_summary(record: VariantAnalysis) -> SavedAnalysisSummary:
    """Map a VariantAnalysis ORM row (with loaded transcript) to SavedAnalysisSummary."""
    return SavedAnalysisSummary(
        id=record.id,
        transcript_id=record.transcript_id,
        transcript_accession=record.transcript.accession,
        gene_symbol=record.transcript.gene_symbol,
        hgvs_c_input=record.hgvs_c_input,
        hgvs_c_normalized=record.hgvs_c_normalized,
        variant_type=record.variant_type,
        consequence_class=record.consequence_class,
        hgvs_p_three_letter=record.hgvs_p_three_letter,
        hgvs_p_one_letter=record.hgvs_p_one_letter,
        is_frameshift=record.is_frameshift,
        has_ptc=record.has_ptc,
        ptc_codon_index=record.ptc_codon_index,
        ptc_cds_position=record.ptc_cds_position,
        nmd_prediction=record.nmd_prediction,
        nmd_distance_to_last_ejc_nt=record.nmd_distance_to_last_ejc_nt,
        nmd_rationale=record.nmd_rationale,
        engine_version=record.engine_version,
        created_at=record.created_at,
    )


def _to_saved_detail(record: VariantAnalysis) -> SavedAnalysisDetail:
    """Map a VariantAnalysis ORM row to SavedAnalysisDetail including full result_payload."""
    summary = _to_saved_summary(record)
    return SavedAnalysisDetail(
        **summary.model_dump(),
        result_payload=AnalysisPayload.model_validate(record.result_payload),
    )


def run_variant_analysis(
    db: Session,
    payload: AnalyzeVariantRequest,
    *,
    engine_version: str,
) -> VariantAnalysisResponse:
    """Execute the pure-Python analysis pipeline for a transcript and optionally save the run."""
    transcript = get_transcript_by_accession(db, payload.transcript_accession)
    exon_coords = [
        ExonCoordinate(
            exon_number=exon.exon_number,
            cds_start=exon.cds_start,
            cds_end=exon.cds_end,
        )
        for exon in transcript.exons
    ]

    result = analyze_variant(
        transcript.cds_sequence,
        exon_coords,
        payload.hgvs_c,
        accession=transcript.accession,
        engine_version=engine_version,
    )
    result_dict = result.to_dict()

    analysis_id: int | None = None
    created_at = None

    if payload.save:
        record = VariantAnalysis(
            transcript_id=transcript.id,
            hgvs_c_input=result.edit.hgvs_c_input,
            hgvs_c_normalized=result.edit.hgvs_c_normalized,
            variant_type=result.edit.normalized_variant_type.value,
            consequence_class=result.translation.consequence_class.value,
            hgvs_p_three_letter=result.translation.hgvs_p_three_letter,
            hgvs_p_one_letter=result.translation.hgvs_p_one_letter,
            is_frameshift=result.translation.is_frameshift,
            has_ptc=result.translation.has_ptc,
            ptc_codon_index=result.translation.ptc_codon_index,
            ptc_cds_position=result.translation.ptc_start_mut,
            nmd_prediction=result.nmd.prediction.value,
            nmd_distance_to_last_ejc_nt=result.nmd.distance_to_last_ejc_nt,
            nmd_rationale=result.nmd.rationale,
            result_payload=result_dict,
            engine_version=result.engine_version,
        )
        db.add(record)
        db.commit()
        db.refresh(record)
        analysis_id = record.id
        created_at = record.created_at

    return VariantAnalysisResponse(
        analysis_id=analysis_id,
        saved=payload.save,
        transcript_id=transcript.id,
        transcript_accession=transcript.accession,
        gene_symbol=transcript.gene_symbol,
        created_at=created_at,
        **result_dict,
    )


def list_analyses(
    db: Session,
    *,
    transcript_accession: str | None = None,
    consequence: str | None = None,
    nmd_prediction: str | None = None,
) -> list[SavedAnalysisSummary]:
    """List saved analysis runs ordered newest first with optional filters."""
    stmt = (
        select(VariantAnalysis)
        .join(Transcript, VariantAnalysis.transcript_id == Transcript.id)
        .options(joinedload(VariantAnalysis.transcript))
    )

    if transcript_accession:
        stmt = stmt.where(Transcript.accession == transcript_accession)
    if consequence:
        stmt = stmt.where(VariantAnalysis.consequence_class == consequence)
    if nmd_prediction:
        stmt = stmt.where(VariantAnalysis.nmd_prediction == nmd_prediction)

    stmt = stmt.order_by(VariantAnalysis.created_at.desc(), VariantAnalysis.id.desc())
    rows = list(db.scalars(stmt).all())
    return [_to_saved_summary(row) for row in rows]


def get_analysis_by_id(db: Session, analysis_id: int) -> SavedAnalysisDetail:
    """Retrieve a single saved analysis run including its persisted result_payload trace."""
    stmt = (
        select(VariantAnalysis)
        .options(joinedload(VariantAnalysis.transcript))
        .where(VariantAnalysis.id == analysis_id)
    )
    record = db.scalars(stmt).first()
    if record is None:
        raise ResourceNotFoundError(
            f"Saved variant analysis with id={analysis_id} was not found.",
            details={"analysis_id": analysis_id},
        )
    return _to_saved_detail(record)


def delete_analysis_by_id(db: Session, analysis_id: int) -> None:
    """Delete a saved variant analysis run by ID or raise ResourceNotFoundError."""
    record = db.get(VariantAnalysis, analysis_id)
    if record is None:
        raise ResourceNotFoundError(
            f"Saved variant analysis with id={analysis_id} was not found.",
            details={"analysis_id": analysis_id},
        )
    db.delete(record)
    db.commit()
