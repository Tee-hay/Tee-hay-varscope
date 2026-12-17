"""REST endpoints for listing, inspecting, and registering reference transcripts."""

from fastapi import APIRouter, Depends, status
from sqlalchemy.orm import Session

from app.db.session import get_db
from app.schemas.errors import ErrorResponse
from app.schemas.transcript import TranscriptCreate, TranscriptDetail, TranscriptSummary
from app.services import transcript_service

router = APIRouter(prefix="/transcripts", tags=["transcripts"])


@router.get(
    "",
    response_model=list[TranscriptSummary],
    summary="List reference transcripts",
)
def list_transcripts_endpoint(db: Session = Depends(get_db)) -> list[TranscriptSummary]:
    """List all stored reference transcripts ordered by accession."""
    transcripts = transcript_service.list_transcripts(db)
    return [TranscriptSummary.model_validate(item) for item in transcripts]


@router.get(
    "/{accession}",
    response_model=TranscriptDetail,
    responses={404: {"model": ErrorResponse}},
    summary="Get reference transcript detail by accession",
)
def get_transcript_endpoint(
    accession: str,
    db: Session = Depends(get_db),
) -> TranscriptDetail:
    """Return full transcript metadata, CDS sequence, and ordered coding exons."""
    transcript = transcript_service.get_transcript_by_accession(db, accession)
    return TranscriptDetail.model_validate(transcript)


@router.post(
    "",
    response_model=TranscriptDetail,
    status_code=status.HTTP_201_CREATED,
    responses={
        409: {"model": ErrorResponse},
        422: {"model": ErrorResponse},
    },
    summary="Register a custom reference transcript",
)
def create_transcript_endpoint(
    payload: TranscriptCreate,
    db: Session = Depends(get_db),
) -> TranscriptDetail:
    """Create a new custom reference transcript after validating CDS and exon contiguity."""
    transcript = transcript_service.create_transcript(db, payload)
    return TranscriptDetail.model_validate(transcript)
