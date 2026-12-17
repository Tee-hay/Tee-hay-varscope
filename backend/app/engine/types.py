"""Immutable dataclasses, enums, and domain exceptions for the VarScope engine."""

from dataclasses import asdict, dataclass, field
from enum import StrEnum
from typing import Any


class VariantType(StrEnum):
    """Supported Phase 1 HGVS c. variant categories."""

    SUBSTITUTION = "substitution"
    DELETION = "deletion"
    INSERTION = "insertion"
    DUPLICATION = "duplication"
    DELINS = "delins"


class ConsequenceClass(StrEnum):
    """Closed Phase 1 set of predicted protein consequence categories."""

    SYNONYMOUS = "synonymous"
    MISSENSE = "missense"
    NONSENSE = "nonsense"
    FRAMESHIFT = "frameshift"
    INFRAME_DELETION = "inframe_deletion"
    INFRAME_INSERTION = "inframe_insertion"
    INFRAME_DUPLICATION = "inframe_duplication"
    INFRAME_DELINS = "inframe_delins"
    START_LOSS = "start_loss"
    STOP_LOSS = "stop_loss"


class NMDPrediction(StrEnum):
    """Deterministic NMD prediction statuses from ARCHITECTURE.md Section 6."""

    NOT_APPLICABLE = "NOT_APPLICABLE"
    NMD_ESCAPE_SINGLE_EXON = "NMD_ESCAPE_SINGLE_EXON"
    NMD_ESCAPE_LAST_EXON = "NMD_ESCAPE_LAST_EXON"
    NMD_ESCAPE_50_55_RULE = "NMD_ESCAPE_50_55_RULE"
    NMD_ESCAPE_START_PROXIMAL = "NMD_ESCAPE_START_PROXIMAL"
    NMD_BORDERLINE_50_55_RULE = "NMD_BORDERLINE_50_55_RULE"
    NMD_TRIGGERED = "NMD_TRIGGERED"


class HGVSValidationError(ValueError):
    """Base structured domain error raised when HGVS c. parsing or validation fails."""

    def __init__(
        self,
        message: str,
        *,
        code: str = "VALIDATION_ERROR",
        details: dict[str, Any] | None = None,
    ) -> None:
        super().__init__(message)
        self.message = message
        self.code = code
        self.details: dict[str, Any] = details or {}

    def to_dict(self) -> dict[str, Any]:
        """Serialize error details for structured API responses."""
        return {
            "code": self.code,
            "message": self.message,
            "details": self.details,
        }


class HGVSParseError(HGVSValidationError):
    """Raised on malformed or unsupported Phase 1 HGVS c. syntax."""

    def __init__(
        self,
        message: str,
        *,
        code: str = "INVALID_SYNTAX",
        details: dict[str, Any] | None = None,
    ) -> None:
        super().__init__(message, code=code, details=details)


class OutOfBoundsError(HGVSValidationError):
    """Raised when one or more HGVS c. coordinates fall outside 1..cds_length."""

    def __init__(self, message: str, *, details: dict[str, Any] | None = None) -> None:
        super().__init__(message, code="OUT_OF_BOUNDS", details=details)


class ReferenceMismatchError(HGVSValidationError):
    """Raised when user-supplied reference bases do not match the reference CDS."""

    def __init__(self, message: str, *, details: dict[str, Any] | None = None) -> None:
        super().__init__(message, code="REFERENCE_MISMATCH", details=details)


@dataclass(frozen=True)
class ExonCoordinate:
    """Pure 1-based inclusive coding exon coordinate slice."""

    exon_number: int
    cds_start: int
    cds_end: int

    def to_dict(self) -> dict[str, int]:
        return {
            "exon_number": self.exon_number,
            "cds_start": self.cds_start,
            "cds_end": self.cds_end,
        }


@dataclass(frozen=True)
class ParsedVariant:
    """Validated Phase 1 HGVS c. AST representing a single coding-sequence edit."""

    raw_input: str
    accession: str | None
    hgvs_c: str
    variant_type: VariantType
    start: int
    end: int
    ref_seq: str
    alt_seq: str
    supplied_ref: str | None = None

    def to_dict(self) -> dict[str, Any]:
        data = asdict(self)
        data["variant_type"] = self.variant_type.value
        return data


@dataclass(frozen=True)
class EditResult:
    """Deterministic mutant CDS sequence together with HGVS 3'-rule normalization details."""

    hgvs_c_input: str
    hgvs_c_normalized: str
    normalized_variant_type: VariantType
    normalized_start: int
    normalized_end: int
    normalized_ref_seq: str
    normalized_alt_seq: str
    wt_cds: str
    mut_cds: str
    delta_nt: int
    was_shifted: bool
    normalization_notes: tuple[str, ...] = ()

    def to_dict(self) -> dict[str, Any]:
        data = asdict(self)
        data["normalized_variant_type"] = self.normalized_variant_type.value
        data["normalization_notes"] = list(self.normalization_notes)
        return data


@dataclass(frozen=True)
class CodonDiff:
    """Single 1-based codon comparison between wild-type and mutant translations."""

    codon_index: int
    cds_start: int
    cds_end: int
    wt_codon: str | None
    mut_codon: str | None
    wt_aa_one: str | None
    mut_aa_one: str | None
    wt_aa_three: str | None
    mut_aa_three: str | None
    changed: bool

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True)
class TranslationResult:
    """Wild-type vs. mutant translation, consequence classification, and HGVS p. output."""

    consequence_class: ConsequenceClass
    hgvs_p_three_letter: str
    hgvs_p_one_letter: str
    is_frameshift: bool
    has_ptc: bool
    wt_protein: str
    mut_protein: str
    wt_stop_codon: int
    mut_stop_codon: int | None
    ptc_codon_index: int | None
    ptc_start_mut: int | None
    ptc_end_mut: int | None
    first_diverging_codon: int | None
    frameshift_stop_offset: int | None
    reached_cds_end_without_stop: bool
    trailing_nt: int
    codon_diffs: tuple[CodonDiff, ...] = ()
    notes: tuple[str, ...] = ()

    def to_dict(self) -> dict[str, Any]:
        return {
            "consequence_class": self.consequence_class.value,
            "hgvs_p_three_letter": self.hgvs_p_three_letter,
            "hgvs_p_one_letter": self.hgvs_p_one_letter,
            "is_frameshift": self.is_frameshift,
            "has_ptc": self.has_ptc,
            "wt_protein": self.wt_protein,
            "mut_protein": self.mut_protein,
            "wt_stop_codon": self.wt_stop_codon,
            "mut_stop_codon": self.mut_stop_codon,
            "ptc_codon_index": self.ptc_codon_index,
            "ptc_start_mut": self.ptc_start_mut,
            "ptc_end_mut": self.ptc_end_mut,
            "first_diverging_codon": self.first_diverging_codon,
            "frameshift_stop_offset": self.frameshift_stop_offset,
            "reached_cds_end_without_stop": self.reached_cds_end_without_stop,
            "trailing_nt": self.trailing_nt,
            "codon_diffs": [diff.to_dict() for diff in self.codon_diffs],
            "notes": list(self.notes),
        }


@dataclass(frozen=True)
class NMDResult:
    """Transparent NMD prediction including shifted junction math and all triggered escape rules."""

    prediction: NMDPrediction
    distance_to_last_ejc_nt: int | None
    last_ejc_ref_pos: int | None
    last_ejc_mut_pos: int | None
    escape_rules_triggered: tuple[str, ...] = ()
    spans_exon_junction: bool = False
    junctions_crossed: tuple[int, ...] = ()
    warnings: tuple[str, ...] = ()
    rationale: str = ""

    def to_dict(self) -> dict[str, Any]:
        return {
            "prediction": self.prediction.value,
            "distance_to_last_ejc_nt": self.distance_to_last_ejc_nt,
            "last_ejc_ref_pos": self.last_ejc_ref_pos,
            "last_ejc_mut_pos": self.last_ejc_mut_pos,
            "escape_rules_triggered": list(self.escape_rules_triggered),
            "spans_exon_junction": self.spans_exon_junction,
            "junctions_crossed": list(self.junctions_crossed),
            "warnings": list(self.warnings),
            "rationale": self.rationale,
        }


@dataclass(frozen=True)
class AnalysisResult:
    """Complete serializable output of an end-to-end VarScope variant analysis run."""

    engine_version: str
    accession: str | None
    parsed: ParsedVariant
    edit: EditResult
    translation: TranslationResult
    nmd: NMDResult
    reasoning_trace: tuple[str, ...] = field(default_factory=tuple)

    def to_dict(self) -> dict[str, Any]:
        """Convert the complete analysis result into a JSON-serializable dictionary."""
        return {
            "engine_version": self.engine_version,
            "accession": self.accession,
            "parsed": self.parsed.to_dict(),
            "edit": self.edit.to_dict(),
            "translation": self.translation.to_dict(),
            "nmd": self.nmd.to_dict(),
            "reasoning_trace": list(self.reasoning_trace),
        }
