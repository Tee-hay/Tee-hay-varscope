export type VariantType =
  | "substitution"
  | "deletion"
  | "insertion"
  | "duplication"
  | "delins";

export type ConsequenceClass =
  | "synonymous"
  | "missense"
  | "nonsense"
  | "frameshift"
  | "inframe_deletion"
  | "inframe_insertion"
  | "inframe_duplication"
  | "inframe_delins"
  | "start_loss"
  | "stop_loss";

export type NMDPrediction =
  | "NOT_APPLICABLE"
  | "NMD_ESCAPE_SINGLE_EXON"
  | "NMD_ESCAPE_LAST_EXON"
  | "NMD_ESCAPE_50_55_RULE"
  | "NMD_ESCAPE_START_PROXIMAL"
  | "NMD_BORDERLINE_50_55_RULE"
  | "NMD_TRIGGERED";

export interface AnalyzeVariantRequest {
  transcript_accession: string;
  hgvs_c: string;
  save: boolean;
}

export interface ParsedVariantPayload {
  raw_input: string;
  accession: string | null;
  hgvs_c: string;
  variant_type: VariantType | string;
  start: number;
  end: number;
  ref_seq: string;
  alt_seq: string;
  supplied_ref: string | null;
}

export interface EditResultPayload {
  hgvs_c_input: string;
  hgvs_c_normalized: string;
  normalized_variant_type: VariantType | string;
  normalized_start: number;
  normalized_end: number;
  normalized_ref_seq: string;
  normalized_alt_seq: string;
  wt_cds: string;
  mut_cds: string;
  delta_nt: number;
  was_shifted: boolean;
  normalization_notes: string[];
}

export interface CodonDiffPayload {
  codon_index: number;
  cds_start: number;
  cds_end: number;
  wt_codon: string | null;
  mut_codon: string | null;
  wt_aa_one: string | null;
  mut_aa_one: string | null;
  wt_aa_three: string | null;
  mut_aa_three: string | null;
  changed: boolean;
}

export interface TranslationResultPayload {
  consequence_class: ConsequenceClass | string;
  hgvs_p_three_letter: string;
  hgvs_p_one_letter: string;
  is_frameshift: boolean;
  has_ptc: boolean;
  wt_protein: string;
  mut_protein: string;
  wt_stop_codon: number;
  mut_stop_codon: number | null;
  ptc_codon_index: number | null;
  ptc_start_mut: number | null;
  ptc_end_mut: number | null;
  first_diverging_codon: number | null;
  frameshift_stop_offset: number | null;
  reached_cds_end_without_stop: boolean;
  trailing_nt: number;
  codon_diffs: CodonDiffPayload[];
  notes: string[];
}

export interface NMDResultPayload {
  prediction: NMDPrediction | string;
  distance_to_last_ejc_nt: number | null;
  last_ejc_ref_pos: number | null;
  last_ejc_mut_pos: number | null;
  escape_rules_triggered: string[];
  spans_exon_junction: boolean;
  junctions_crossed: number[];
  warnings: string[];
  rationale: string;
}

export interface AnalysisPayload {
  engine_version: string;
  accession: string | null;
  parsed: ParsedVariantPayload;
  edit: EditResultPayload;
  translation: TranslationResultPayload;
  nmd: NMDResultPayload;
  reasoning_trace: string[];
}

export interface VariantAnalysisResponse extends AnalysisPayload {
  analysis_id: number | null;
  saved: boolean;
  transcript_id: number;
  transcript_accession: string;
  gene_symbol: string;
  created_at: string | null;
}

export interface SavedAnalysisSummary {
  id: number;
  transcript_id: number;
  transcript_accession: string;
  gene_symbol: string;
  hgvs_c_input: string;
  hgvs_c_normalized: string;
  variant_type: string;
  consequence_class: string;
  hgvs_p_three_letter: string;
  hgvs_p_one_letter: string;
  is_frameshift: boolean;
  has_ptc: boolean;
  ptc_codon_index: number | null;
  ptc_cds_position: number | null;
  nmd_prediction: string;
  nmd_distance_to_last_ejc_nt: number | null;
  nmd_rationale: string;
  engine_version: string;
  created_at: string;
}

export interface SavedAnalysisDetail extends SavedAnalysisSummary {
  result_payload: AnalysisPayload;
}

export interface AnalysisFilterParams {
  transcript_accession?: string;
  consequence?: string;
  nmd_prediction?: string;
}

export interface HealthResponse {
  status: string;
  service: string;
  engine_version: string;
  database: {
    connected: boolean;
    journal_mode: string;
    foreign_keys: boolean;
  };
}
