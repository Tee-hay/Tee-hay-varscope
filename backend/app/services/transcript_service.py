"""Service operations for listing, retrieving, and registering reference transcripts."""

from sqlalchemy import select
from sqlalchemy.exc import IntegrityError
from sqlalchemy.orm import Session, selectinload

from app.db.models import Exon, Transcript
from app.db.validators import validate_cds_sequence, validate_exons_contiguity
from app.schemas.transcript import TranscriptCreate
from app.services.exceptions import DuplicateResourceError, ResourceNotFoundError


def list_transcripts(db: Session) -> list[Transcript]:
    """Return all stored reference transcripts ordered alphabetically by accession."""
    stmt = select(Transcript).order_by(Transcript.accession.asc())
    return list(db.scalars(stmt).all())


def get_transcript_by_accession(db: Session, accession: str) -> Transcript:
    """Fetch a single reference transcript and its ordered exons by accession."""
    stmt = (
        select(Transcript)
        .options(selectinload(Transcript.exons))
        .where(Transcript.accession == accession)
    )
    transcript = db.scalars(stmt).first()
    if transcript is None:
        raise ResourceNotFoundError(
            f"Reference transcript '{accession}' was not found.",
            details={"accession": accession},
        )
    return transcript


def create_transcript(db: Session, payload: TranscriptCreate) -> Transcript:
    """Validate and persist a new public or synthetic reference transcript with exons."""
    existing_id = db.scalars(
        select(Transcript.id).where(Transcript.accession == payload.accession)
    ).first()
    if existing_id is not None:
        raise DuplicateResourceError(
            f"Transcript with accession '{payload.accession}' already exists.",
            details={"accession": payload.accession},
        )

    # Validate CDS invariants and contiguous exon coverage before issuing SQL writes.
    validate_cds_sequence(payload.cds_sequence)
    validate_exons_contiguity(
        payload.exons,
        cds_length=len(payload.cds_sequence),
        expected_exon_count=len(payload.exons),
    )

    ordered_exons = sorted(payload.exons, key=lambda exon: exon.exon_number)
    transcript = Transcript(
        accession=payload.accession,
        gene_symbol=payload.gene_symbol,
        description=payload.description,
        source=payload.source,
        cds_sequence=payload.cds_sequence,
        cds_length=len(payload.cds_sequence),
        exon_count=len(ordered_exons),
        exons=[
            Exon(
                exon_number=exon.exon_number,
                cds_start=exon.cds_start,
                cds_end=exon.cds_end,
                genomic_start=exon.genomic_start,
                genomic_end=exon.genomic_end,
            )
            for exon in ordered_exons
        ],
    )
    db.add(transcript)
    try:
        db.commit()
    except IntegrityError as exc:
        db.rollback()
        raise DuplicateResourceError(
            f"Transcript with accession '{payload.accession}' already exists.",
            details={"accession": payload.accession},
        ) from exc

    return get_transcript_by_accession(db, transcript.accession)
