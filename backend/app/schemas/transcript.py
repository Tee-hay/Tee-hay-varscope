"""Pydantic v2 schemas for reference transcripts and coding exons."""

from datetime import datetime
from typing import Literal

from pydantic import BaseModel, ConfigDict, Field, field_validator


class ExonCreate(BaseModel):
    """Input schema for a single coding exon in a custom reference transcript."""

    exon_number: int = Field(ge=1, description="1-based sequential coding exon number.")
    cds_start: int = Field(ge=1, description="1-based inclusive CDS start coordinate.")
    cds_end: int = Field(ge=1, description="1-based inclusive CDS end coordinate.")
    genomic_start: int | None = Field(
        default=None,
        ge=1,
        description="Optional 1-based genomic start coordinate (reserved for Phase 2).",
    )
    genomic_end: int | None = Field(
        default=None,
        ge=1,
        description="Optional 1-based genomic end coordinate (reserved for Phase 2).",
    )


class ExonRead(BaseModel):
    """Serialized coding exon returned by transcript endpoints."""

    model_config = ConfigDict(from_attributes=True)

    id: int
    exon_number: int
    cds_start: int
    cds_end: int
    genomic_start: int | None = None
    genomic_end: int | None = None


class TranscriptCreate(BaseModel):
    """Input schema for registering a public or synthetic reference transcript."""

    accession: str = Field(min_length=1, max_length=64)
    gene_symbol: str = Field(min_length=1, max_length=64)
    description: str = Field(default="", max_length=2000)
    source: Literal["public", "synthetic"] = "synthetic"
    cds_sequence: str = Field(min_length=6)
    exons: list[ExonCreate] = Field(min_length=1)

    @field_validator("accession", "gene_symbol")
    @classmethod
    def _strip_required_identifier(cls, value: str) -> str:
        stripped = value.strip()
        if not stripped:
            raise ValueError("Field must not be blank.")
        return stripped

    @field_validator("cds_sequence")
    @classmethod
    def _strip_cds(cls, value: str) -> str:
        return value.strip()


class TranscriptSummary(BaseModel):
    """Compact transcript metadata returned by GET /api/v1/transcripts."""

    model_config = ConfigDict(from_attributes=True)

    id: int
    accession: str
    gene_symbol: str
    description: str
    source: str
    cds_length: int
    exon_count: int
    created_at: datetime
    updated_at: datetime


class TranscriptDetail(TranscriptSummary):
    """Full transcript record including CDS sequence and ordered coding exons."""

    cds_sequence: str
    exons: list[ExonRead]
