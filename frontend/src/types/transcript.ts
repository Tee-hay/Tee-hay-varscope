export type TranscriptSource = "public" | "synthetic";

export interface ExonCreate {
  exon_number: number;
  cds_start: number;
  cds_end: number;
  genomic_start?: number | null;
  genomic_end?: number | null;
}

export interface ExonRead {
  id: number;
  exon_number: number;
  cds_start: number;
  cds_end: number;
  genomic_start: number | null;
  genomic_end: number | null;
}

export interface TranscriptCreate {
  accession: string;
  gene_symbol: string;
  description: string;
  source: TranscriptSource;
  cds_sequence: string;
  exons: ExonCreate[];
}

export interface TranscriptSummary {
  id: number;
  accession: string;
  gene_symbol: string;
  description: string;
  source: TranscriptSource | string;
  cds_length: number;
  exon_count: number;
  created_at: string;
  updated_at: string;
}

export interface TranscriptDetail extends TranscriptSummary {
  cds_sequence: string;
  exons: ExonRead[];
}
