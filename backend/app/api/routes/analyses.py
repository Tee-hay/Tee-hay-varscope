"""REST endpoints for executing variant analyses and managing saved analysis history."""

from fastapi import APIRouter, Depends, Query, Response, status
from sqlalchemy.orm import Session

from app.config import Settings, get_settings
from app.db.session import get_db
from app.schemas.analysis import (
    AnalyzeVariantRequest,
    SavedAnalysisDetail,
    SavedAnalysisSummary,
    VariantAnalysisResponse,
)
from app.schemas.errors import ErrorResponse
from app.services import analysis_service

router = APIRouter(tags=["analyses"])


@router.post(
    "/analyze",
    response_model=VariantAnalysisResponse,
    responses={
        404: {"model": ErrorResponse},
        422: {"model": ErrorResponse},
    },
    summary="Run HGVS c. parsing, translation simulation, and NMD prediction",
)
def analyze_variant_endpoint(
    payload: AnalyzeVariantRequest,
    db: Session = Depends(get_db),
    settings: Settings = Depends(get_settings),
) -> VariantAnalysisResponse:
    """Run the deterministic Phase 1 pipeline against a stored transcript and optionally persist."""
    return analysis_service.run_variant_analysis(
        db,
        payload,
        engine_version=settings.engine_version,
    )


@router.get(
    "/analyses",
    response_model=list[SavedAnalysisSummary],
    summary="List saved variant analysis runs",
)
def list_analyses_endpoint(
    transcript_accession: str | None = Query(
        default=None,
        description="Filter by reference transcript accession.",
    ),
    consequence: str | None = Query(
        default=None,
        description="Filter by predicted consequence class (e.g., frameshift, nonsense, missense).",
    ),
    nmd_prediction: str | None = Query(
        default=None,
        description=(
            "Filter by NMD prediction enum (e.g., NMD_TRIGGERED, NMD_BORDERLINE_50_55_RULE)."
        ),
    ),
    db: Session = Depends(get_db),
) -> list[SavedAnalysisSummary]:
    """Return saved variant analyses ordered newest first with optional filters."""
    return analysis_service.list_analyses(
        db,
        transcript_accession=transcript_accession,
        consequence=consequence,
        nmd_prediction=nmd_prediction,
    )


@router.get(
    "/analyses/{analysis_id}",
    response_model=SavedAnalysisDetail,
    responses={404: {"model": ErrorResponse}},
    summary="Get full saved variant analysis detail",
)
def get_analysis_endpoint(
    analysis_id: int,
    db: Session = Depends(get_db),
) -> SavedAnalysisDetail:
    """Return a saved variant analysis record including its full result_payload trace."""
    return analysis_service.get_analysis_by_id(db, analysis_id)


@router.delete(
    "/analyses/{analysis_id}",
    status_code=status.HTTP_204_NO_CONTENT,
    responses={404: {"model": ErrorResponse}},
    summary="Delete a saved variant analysis run",
)
def delete_analysis_endpoint(
    analysis_id: int,
    db: Session = Depends(get_db),
) -> Response:
    """Delete a saved analysis run or return HTTP 404 if it does not exist."""
    analysis_service.delete_analysis_by_id(db, analysis_id)
    return Response(status_code=status.HTTP_204_NO_CONTENT)
