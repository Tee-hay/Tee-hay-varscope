"""SQLAlchemy 2.x ORM models for Transcript, Exon, and VariantAnalysis."""

from datetime import UTC, datetime
from typing import Any

from sqlalchemy import (
    JSON,
    Boolean,
    CheckConstraint,
    DateTime,
    ForeignKey,
    Index,
    Integer,
    String,
    Text,
    UniqueConstraint,
    event,
    select,
)
from sqlalchemy.orm import Mapped, Session, mapped_column, relationship

from app.db.base import Base
from app.db.validators import (
    VALID_SOURCES,
    TranscriptValidationError,
    validate_cds_sequence,
    validate_exons_contiguity,
)

ALLOWED_VARIANT_TYPES = (
    "substitution",
    "deletion",
    "insertion",
    "duplication",
    "delins",
)

ALLOWED_CONSEQUENCE_CLASSES = (
    "synonymous",
    "missense",
    "nonsense",
    "frameshift",
    "inframe_deletion",
    "inframe_insertion",
    "inframe_duplication",
    "inframe_delins",
    "start_loss",
    "stop_loss",
)

ALLOWED_NMD_PREDICTIONS = (
    "NOT_APPLICABLE",
    "NMD_ESCAPE_SINGLE_EXON",
    "NMD_ESCAPE_LAST_EXON",
    "NMD_ESCAPE_50_55_RULE",
    "NMD_ESCAPE_START_PROXIMAL",
    "NMD_BORDERLINE_50_55_RULE",
    "NMD_TRIGGERED",
)


def _utcnow() -> datetime:
    """Return a timezone-aware UTC timestamp."""
    return datetime.now(UTC)


def _sql_in_list(values: tuple[str, ...]) -> str:
    """Format a tuple of string literals for SQLite CHECK IN clauses."""
    return ", ".join(f"'{value}'" for value in values)


class Transcript(Base):
    """Public or synthetic reference coding transcript."""

    __tablename__ = "transcripts"
    __table_args__ = (
        CheckConstraint(
            "source IN ('public', 'synthetic')",
            name="source_valid",
        ),
        CheckConstraint("cds_length >= 6", name="cds_length_min"),
        CheckConstraint("cds_length % 3 = 0", name="cds_length_divisible_by_3"),
        CheckConstraint("length(cds_sequence) = cds_length", name="cds_sequence_matches_length"),
        CheckConstraint("exon_count >= 1", name="exon_count_positive"),
    )

    id: Mapped[int] = mapped_column(Integer, primary_key=True, autoincrement=True)
    accession: Mapped[str] = mapped_column(String(64), nullable=False, unique=True, index=True)
    gene_symbol: Mapped[str] = mapped_column(String(64), nullable=False, index=True)
    description: Mapped[str] = mapped_column(Text, nullable=False, default="")
    source: Mapped[str] = mapped_column(String(32), nullable=False, default="synthetic")
    cds_sequence: Mapped[str] = mapped_column(Text, nullable=False)
    cds_length: Mapped[int] = mapped_column(Integer, nullable=False)
    exon_count: Mapped[int] = mapped_column(Integer, nullable=False)
    created_at: Mapped[datetime] = mapped_column(
        DateTime(timezone=True),
        nullable=False,
        default=_utcnow,
    )
    updated_at: Mapped[datetime] = mapped_column(
        DateTime(timezone=True),
        nullable=False,
        default=_utcnow,
        onupdate=_utcnow,
    )

    exons: Mapped[list["Exon"]] = relationship(
        back_populates="transcript",
        cascade="all, delete-orphan",
        passive_deletes=True,
        order_by="Exon.exon_number",
    )
    variant_analyses: Mapped[list["VariantAnalysis"]] = relationship(
        back_populates="transcript",
        cascade="all, delete-orphan",
        passive_deletes=True,
        order_by="VariantAnalysis.created_at.desc()",
    )

    def validate_integrity(self, exons_override: list["Exon"] | None = None) -> None:
        """Validate source, CDS sequence invariants, and exon contiguity."""
        if self.source not in VALID_SOURCES:
            raise TranscriptValidationError(
                f"Invalid transcript source '{self.source}'. Allowed: {sorted(VALID_SOURCES)}."
            )
        validate_cds_sequence(self.cds_sequence, expected_length=self.cds_length)
        exon_list = self.exons if exons_override is None else exons_override
        validate_exons_contiguity(
            exon_list,
            cds_length=self.cds_length,
            expected_exon_count=self.exon_count,
        )


class Exon(Base):
    """Coding exon with 1-based inclusive CDS coordinates belonging to a Transcript."""

    __tablename__ = "exons"
    __table_args__ = (
        UniqueConstraint("transcript_id", "exon_number", name="uq_exons_transcript_exon_number"),
        CheckConstraint("exon_number >= 1", name="exon_number_positive"),
        CheckConstraint("cds_start >= 1", name="cds_start_positive"),
        CheckConstraint("cds_end >= cds_start", name="cds_end_gte_start"),
        CheckConstraint(
            "(genomic_start IS NULL AND genomic_end IS NULL) OR "
            "(genomic_start IS NOT NULL AND genomic_end IS NOT NULL "
            "AND genomic_start >= 1 AND genomic_end >= genomic_start)",
            name="genomic_coords_valid",
        ),
    )

    id: Mapped[int] = mapped_column(Integer, primary_key=True, autoincrement=True)
    transcript_id: Mapped[int] = mapped_column(
        Integer,
        ForeignKey("transcripts.id", ondelete="CASCADE"),
        nullable=False,
        index=True,
    )
    exon_number: Mapped[int] = mapped_column(Integer, nullable=False)
    cds_start: Mapped[int] = mapped_column(Integer, nullable=False)
    cds_end: Mapped[int] = mapped_column(Integer, nullable=False)
    genomic_start: Mapped[int | None] = mapped_column(Integer, nullable=True)
    genomic_end: Mapped[int | None] = mapped_column(Integer, nullable=True)

    transcript: Mapped[Transcript] = relationship(back_populates="exons")


class VariantAnalysis(Base):
    """Persisted HGVS c. simulation, protein consequence, and NMD prediction run."""

    __tablename__ = "variant_analyses"
    __table_args__ = (
        CheckConstraint(
            f"variant_type IN ({_sql_in_list(ALLOWED_VARIANT_TYPES)})",
            name="variant_type_valid",
        ),
        CheckConstraint(
            f"consequence_class IN ({_sql_in_list(ALLOWED_CONSEQUENCE_CLASSES)})",
            name="consequence_class_valid",
        ),
        CheckConstraint(
            f"nmd_prediction IN ({_sql_in_list(ALLOWED_NMD_PREDICTIONS)})",
            name="nmd_prediction_valid",
        ),
        CheckConstraint(
            "ptc_codon_index IS NULL OR ptc_codon_index >= 1",
            name="ptc_codon_index_positive",
        ),
        CheckConstraint(
            "ptc_cds_position IS NULL OR ptc_cds_position >= 1",
            name="ptc_cds_position_positive",
        ),
        Index("ix_variant_analyses_transcript_created", "transcript_id", "created_at"),
    )

    id: Mapped[int] = mapped_column(Integer, primary_key=True, autoincrement=True)
    transcript_id: Mapped[int] = mapped_column(
        Integer,
        ForeignKey("transcripts.id", ondelete="CASCADE"),
        nullable=False,
        index=True,
    )
    hgvs_c_input: Mapped[str] = mapped_column(String(255), nullable=False)
    hgvs_c_normalized: Mapped[str] = mapped_column(String(255), nullable=False, index=True)
    variant_type: Mapped[str] = mapped_column(String(32), nullable=False)
    consequence_class: Mapped[str] = mapped_column(String(32), nullable=False, index=True)
    hgvs_p_three_letter: Mapped[str] = mapped_column(String(255), nullable=False)
    hgvs_p_one_letter: Mapped[str] = mapped_column(String(255), nullable=False)
    is_frameshift: Mapped[bool] = mapped_column(Boolean, nullable=False)
    has_ptc: Mapped[bool] = mapped_column(Boolean, nullable=False)
    ptc_codon_index: Mapped[int | None] = mapped_column(Integer, nullable=True)
    ptc_cds_position: Mapped[int | None] = mapped_column(Integer, nullable=True)
    nmd_prediction: Mapped[str] = mapped_column(String(64), nullable=False, index=True)
    nmd_distance_to_last_ejc_nt: Mapped[int | None] = mapped_column(Integer, nullable=True)
    nmd_rationale: Mapped[str] = mapped_column(Text, nullable=False)
    result_payload: Mapped[dict[str, Any]] = mapped_column(JSON, nullable=False)
    engine_version: Mapped[str] = mapped_column(String(32), nullable=False)
    created_at: Mapped[datetime] = mapped_column(
        DateTime(timezone=True),
        nullable=False,
        default=_utcnow,
    )

    transcript: Mapped[Transcript] = relationship(back_populates="variant_analyses")


@event.listens_for(Session, "after_flush")
def _track_touched_transcripts(session: Session, _flush_context: Any) -> None:
    """Record transcript IDs modified in this transaction for commit-time integrity checks."""
    touched: set[int] = session.info.setdefault("_touched_transcript_ids", set())
    deleted_ids: set[int] = session.info.setdefault("_deleted_transcript_ids", set())

    for obj in session.deleted:
        if isinstance(obj, Transcript) and obj.id is not None:
            deleted_ids.add(obj.id)
        elif isinstance(obj, Exon) and obj.transcript_id is not None:
            touched.add(obj.transcript_id)

    for obj in (*session.new, *session.dirty):
        if isinstance(obj, Transcript) and obj.id is not None:
            touched.add(obj.id)
        elif isinstance(obj, Exon) and obj.transcript_id is not None:
            touched.add(obj.transcript_id)


@event.listens_for(Session, "before_commit")
def _validate_touched_transcripts_before_commit(session: Session) -> None:
    """Validate CDS and exon contiguity for every transcript modified before commit."""
    if session.new or session.dirty or session.deleted:
        session.flush()

    touched: set[int] = session.info.pop("_touched_transcript_ids", set())
    deleted_ids: set[int] = session.info.pop("_deleted_transcript_ids", set())

    for transcript_id in sorted(touched - deleted_ids):
        transcript = session.get(Transcript, transcript_id)
        if transcript is None:
            continue
        exons = list(
            session.scalars(
                select(Exon)
                .where(Exon.transcript_id == transcript_id)
                .order_by(Exon.exon_number)
            ).all()
        )
        transcript.validate_integrity(exons_override=exons)


@event.listens_for(Session, "after_rollback")
def _clear_touched_transcripts_on_rollback(session: Session) -> None:
    """Clear tracked transcript IDs when a transaction rolls back."""
    session.info.pop("_touched_transcript_ids", None)
    session.info.pop("_deleted_transcript_ids", None)
