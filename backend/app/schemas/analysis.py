"""Pydantic v2 schemas for variant analysis execution and saved history retrieval."""

from datetime import datetime

from pydantic import BaseModel, ConfigDict, Field, field_validator


class AnalyzeVariantRequest(BaseModel):
    """Request payload for POST /api/v1/analyze."""

    transcript_accession: str = Field(
        min_length=1,
        max_length=64,
        description="Accession of the stored reference transcript to analyze against.",
    )
    hgvs_c: str = Field(
        min_length=1,
        max_length=255,
        description="Phase 1 HGVS coding-sequence variant notation (e.g., c.238C>T).",
    )
    save: bool = Field(
        default=True,
        description="Persist this analysis run to variant_analyses when true.",
    )

    @field_validator("transcript_accession", "hgvs_c")
    @classmethod
    def _strip_non_empty(cls, value: str) -> str:
        stripped = value.strip()
        if not stripped:
            raise ValueError("Field must not be blank.")
        return stripped


class ParsedVariantPayload(BaseModel):
    """Serialized HGVS c. parsed AST."""

    raw_input: str
    accession: str | None
    hgvs_c: str
    variant_type: str
    start: int
    end: int
    ref_seq: str
    alt_seq: str
    supplied_ref: str | None = None


class EditResultPayload(BaseModel):
    """Serialized CDS edit and HGVS 3'-rule normalization output."""

    hgvs_c_input: str
    hgvs_c_normalized: str
    normalized_variant_type: str
    normalized_start: int
    normalized_end: int
    normalized_ref_seq: str
    normalized_alt_seq: str
    wt_cds: str
    mut_cds: str
    delta_nt: int
    was_shifted: bool
    normalization_notes: list[str] = Field(default_factory=list)


class CodonDiffPayload(BaseModel):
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


class TranslationResultPayload(BaseModel):
    """Serialized translation simulation, consequence classification, and HGVS p. output."""

    consequence_class: str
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
    codon_diffs: list[CodonDiffPayload] = Field(default_factory=list)
    notes: list[str] = Field(default_factory=list)


class NMDResultPayload(BaseModel):
    """Serialized EJC-based NMD prediction and escape rule breakdown."""

    prediction: str
    distance_to_last_ejc_nt: int | None
    last_ejc_ref_pos: int | None
    last_ejc_mut_pos: int | None
    escape_rules_triggered: list[str] = Field(default_factory=list)
    spans_exon_junction: bool
    junctions_crossed: list[int] = Field(default_factory=list)
    warnings: list[str] = Field(default_factory=list)
    rationale: str


class AnalysisPayload(BaseModel):
    """Complete deterministic engine output stored in VariantAnalysis.result_payload."""

    engine_version: str
    accession: str | None
    parsed: ParsedVariantPayload
    edit: EditResultPayload
    translation: TranslationResultPayload
    nmd: NMDResultPayload
    reasoning_trace: list[str] = Field(default_factory=list)


class VariantAnalysisResponse(AnalysisPayload):
    """Response returned by POST /api/v1/analyze containing AnalysisResult plus persistence info."""

    analysis_id: int | None = None
    saved: bool
    transcript_id: int
    transcript_accession: str
    gene_symbol: str
    created_at: datetime | None = None


class SavedAnalysisSummary(BaseModel):
    """Indexed summary of a persisted variant analysis run."""

    model_config = ConfigDict(from_attributes=True)

    id: int
    transcript_id: int
    transcript_accession: str
    gene_symbol: str
    hgvs_c_input: str
    hgvs_c_normalized: str
    variant_type: str
    consequence_class: str
    hgvs_p_three_letter: str
    hgvs_p_one_letter: str
    is_frameshift: bool
    has_ptc: bool
    ptc_codon_index: int | None
    ptc_cds_position: int | None
    nmd_prediction: str
    nmd_distance_to_last_ejc_nt: int | None
    nmd_rationale: str
    engine_version: str
    created_at: datetime


class SavedAnalysisDetail(SavedAnalysisSummary):
    """Full saved variant analysis record including the persisted result_payload trace."""

    result_payload: AnalysisPayload
