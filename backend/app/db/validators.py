"""Validation helpers for reference CDS sequences and coding exon coordinates."""

from collections.abc import Sequence
from typing import Protocol

VALID_DNA_BASES = frozenset({"A", "C", "G", "T"})
STOP_CODONS = frozenset({"TAA", "TAG", "TGA"})
VALID_SOURCES = frozenset({"public", "synthetic"})


class TranscriptValidationError(ValueError):
    """Raised when a reference transcript violates CDS or exon contiguity invariants."""


class ExonLike(Protocol):
    """Protocol for any exon object or record carrying CDS coordinates."""

    exon_number: int
    cds_start: int
    cds_end: int
    genomic_start: int | None
    genomic_end: int | None


def validate_cds_sequence(cds_sequence: str, expected_length: int | None = None) -> str:
    """Validate canonical Phase 1 coding sequence invariants and return the sequence.

    Rules enforced:
    - Uppercase DNA alphabet only (A, C, G, T).
    - Length >= 6 nucleotides and divisible by 3.
    - Starts with canonical initiation codon ATG.
    - Ends with a canonical stop codon (TAA, TAG, or TGA).
    - Contains no internal stop codons before the terminal codon.
    - Matches expected_length when provided.
    """
    if not isinstance(cds_sequence, str) or not cds_sequence:
        raise TranscriptValidationError("CDS sequence must be a non-empty string.")

    if cds_sequence != cds_sequence.upper():
        raise TranscriptValidationError("CDS sequence must be uppercase DNA (A, C, G, T).")

    invalid_bases = sorted(set(cds_sequence) - VALID_DNA_BASES)
    if invalid_bases:
        raise TranscriptValidationError(
            f"CDS sequence contains invalid bases: {', '.join(invalid_bases)}."
        )

    length = len(cds_sequence)
    if expected_length is not None and length != expected_length:
        raise TranscriptValidationError(
            f"CDS length mismatch: expected {expected_length}, got {length}."
        )

    if length < 6:
        raise TranscriptValidationError(
            f"CDS sequence must be at least 6 nucleotides (start + stop), got {length}."
        )

    if length % 3 != 0:
        raise TranscriptValidationError(
            f"CDS sequence length must be divisible by 3, got {length}."
        )

    if not cds_sequence.startswith("ATG"):
        raise TranscriptValidationError(
            f"CDS sequence must start with ATG, got {cds_sequence[:3]}."
        )

    terminal_codon = cds_sequence[-3:]
    if terminal_codon not in STOP_CODONS:
        raise TranscriptValidationError(
            f"CDS sequence must end with a stop codon (TAA, TAG, TGA), got {terminal_codon}."
        )

    for offset in range(3, length - 3, 3):
        codon = cds_sequence[offset : offset + 3]
        if codon in STOP_CODONS:
            codon_index = (offset // 3) + 1
            raise TranscriptValidationError(
                f"CDS sequence contains an internal stop codon ({codon}) at codon {codon_index}."
            )

    return cds_sequence


def validate_exons_contiguity(
    exons: Sequence[ExonLike],
    cds_length: int,
    expected_exon_count: int | None = None,
) -> None:
    """Verify coding exons form a contiguous, non-overlapping 1..cds_length partition."""
    if not exons:
        raise TranscriptValidationError("Transcript must define at least one coding exon.")

    if expected_exon_count is not None and len(exons) != expected_exon_count:
        raise TranscriptValidationError(
            f"Exon count mismatch: transcript declares {expected_exon_count}, got {len(exons)}."
        )

    ordered = sorted(exons, key=lambda exon: exon.exon_number)
    expected_numbers = list(range(1, len(ordered) + 1))
    actual_numbers = [exon.exon_number for exon in ordered]
    if actual_numbers != expected_numbers:
        raise TranscriptValidationError(
            f"Exon numbers must be sequential 1..{len(ordered)}, got {actual_numbers}."
        )

    expected_start = 1
    for exon in ordered:
        if exon.cds_start < 1:
            raise TranscriptValidationError(
                f"Exon {exon.exon_number} cds_start must be >= 1, got {exon.cds_start}."
            )
        if exon.cds_end < exon.cds_start:
            raise TranscriptValidationError(
                f"Exon {exon.exon_number} cds_end ({exon.cds_end}) cannot precede "
                f"cds_start ({exon.cds_start})."
            )
        if exon.cds_start != expected_start:
            raise TranscriptValidationError(
                f"Exon {exon.exon_number} must start at CDS position {expected_start}, "
                f"got {exon.cds_start}."
            )
        if (exon.genomic_start is None) != (exon.genomic_end is None):
            raise TranscriptValidationError(
                f"Exon {exon.exon_number} must set both genomic_start and genomic_end or neither."
            )
        if (
            exon.genomic_start is not None
            and exon.genomic_end is not None
            and (exon.genomic_start < 1 or exon.genomic_end < exon.genomic_start)
        ):
            raise TranscriptValidationError(
                f"Exon {exon.exon_number} has invalid genomic coordinates "
                f"({exon.genomic_start}, {exon.genomic_end})."
            )
        expected_start = exon.cds_end + 1

    final_end = ordered[-1].cds_end
    if final_end != cds_length:
        raise TranscriptValidationError(
            f"Final exon ends at CDS position {final_end}, expected cds_length {cds_length}."
        )
