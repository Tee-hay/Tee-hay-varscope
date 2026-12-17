import { useCallback, useEffect, useState } from "react";
import {
  ArrowUpRight,
  Clock,
  Filter,
  Loader2,
  RefreshCw,
  Trash2,
  X,
} from "lucide-react";

import { deleteAnalysis, getAnalysis, listAnalyses } from "../../api/client";
import type {
  SavedAnalysisDetail,
  SavedAnalysisSummary,
} from "../../types/analysis";
import type { TranscriptSummary } from "../../types/transcript";
import {
  ConsequenceBadge,
  NmdBadge,
  StructuredErrorAlert,
} from "../common/Badges";
import { AnalysisResultView } from "../results/AnalysisResultView";

const CONSEQUENCE_OPTIONS = [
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
];

const NMD_OPTIONS = [
  "NMD_TRIGGERED",
  "NMD_BORDERLINE_50_55_RULE",
  "NMD_ESCAPE_50_55_RULE",
  "NMD_ESCAPE_LAST_EXON",
  "NMD_ESCAPE_SINGLE_EXON",
  "NMD_ESCAPE_START_PROXIMAL",
  "NOT_APPLICABLE",
];

interface HistoryTabProps {
  transcripts: TranscriptSummary[];
  refreshToken: number;
  onCountChange: (count: number) => void;
  onReopenInAnalyzer: (accession: string, hgvsC: string) => void;
}

function formatTimestamp(iso: string): string {
  const date = new Date(iso);
  if (Number.isNaN(date.getTime())) return iso;
  return date.toLocaleString(undefined, {
    month: "short",
    day: "numeric",
    hour: "2-digit",
    minute: "2-digit",
  });
}

export function HistoryTab({
  transcripts,
  refreshToken,
  onCountChange,
  onReopenInAnalyzer,
}: HistoryTabProps) {
  const [filterTranscript, setFilterTranscript] = useState("");
  const [filterConsequence, setFilterConsequence] = useState("");
  const [filterNmd, setFilterNmd] = useState("");

  const [rows, setRows] = useState<SavedAnalysisSummary[]>([]);
  const [loading, setLoading] = useState(false);
  const [error, setError] = useState<unknown>(null);

  const [selectedId, setSelectedId] = useState<number | null>(null);
  const [selectedDetail, setSelectedDetail] = useState<SavedAnalysisDetail | null>(null);
  const [detailLoading, setDetailLoading] = useState(false);
  const [deletingId, setDeletingId] = useState<number | null>(null);

  const hasFilters = Boolean(filterTranscript || filterConsequence || filterNmd);

  const loadRows = useCallback(async () => {
    setLoading(true);
    setError(null);
    try {
      const data = await listAnalyses({
        transcript_accession: filterTranscript || undefined,
        consequence: filterConsequence || undefined,
        nmd_prediction: filterNmd || undefined,
      });
      setRows(data);
      if (!filterTranscript && !filterConsequence && !filterNmd) {
        onCountChange(data.length);
      }
    } catch (err) {
      setError(err);
    } finally {
      setLoading(false);
    }
  }, [filterTranscript, filterConsequence, filterNmd, onCountChange]);

  useEffect(() => {
    void loadRows();
  }, [loadRows, refreshToken]);

  const handleSelectRow = async (analysisId: number) => {
    if (selectedId === analysisId && selectedDetail) return;
    setSelectedId(analysisId);
    setDetailLoading(true);
    setError(null);
    try {
      const detail = await getAnalysis(analysisId);
      setSelectedDetail(detail);
    } catch (err) {
      setError(err);
      setSelectedDetail(null);
    } finally {
      setDetailLoading(false);
    }
  };

  const handleDelete = async (analysisId: number) => {
    setDeletingId(analysisId);
    setError(null);
    try {
      await deleteAnalysis(analysisId);
      setRows((prev) => prev.filter((item) => item.id !== analysisId));
      if (selectedId === analysisId) {
        setSelectedId(null);
        setSelectedDetail(null);
      }
      if (!hasFilters) {
        onCountChange(Math.max(0, rows.length - 1));
      } else {
        const unfiltered = await listAnalyses();
        onCountChange(unfiltered.length);
      }
    } catch (err) {
      setError(err);
    } finally {
      setDeletingId(null);
    }
  };

  const handleResetFilters = () => {
    setFilterTranscript("");
    setFilterConsequence("");
    setFilterNmd("");
  };

  return (
    <div className="space-y-5">
      {/* Filter Controls */}
      <section className="wb-panel p-4">
        <div className="grid grid-cols-1 items-end gap-3 md:grid-cols-12">
          <div className="md:col-span-3">
            <label htmlFor="history-filter-transcript" className="wb-label mb-1 block">
              Transcript
            </label>
            <select
              id="history-filter-transcript"
              value={filterTranscript}
              onChange={(e) => setFilterTranscript(e.target.value)}
              className="wb-input font-mono text-xs"
            >
              <option value="">All transcripts</option>
              {transcripts.map((tx) => (
                <option key={tx.accession} value={tx.accession}>
                  {tx.accession} ({tx.gene_symbol})
                </option>
              ))}
            </select>
          </div>

          <div className="md:col-span-3">
            <label htmlFor="history-filter-consequence" className="wb-label mb-1 block">
              Consequence
            </label>
            <select
              id="history-filter-consequence"
              value={filterConsequence}
              onChange={(e) => setFilterConsequence(e.target.value)}
              className="wb-input text-xs"
            >
              <option value="">All consequences</option>
              {CONSEQUENCE_OPTIONS.map((opt) => (
                <option key={opt} value={opt}>
                  {opt}
                </option>
              ))}
            </select>
          </div>

          <div className="md:col-span-4">
            <label htmlFor="history-filter-nmd" className="wb-label mb-1 block">
              NMD Prediction
            </label>
            <select
              id="history-filter-nmd"
              value={filterNmd}
              onChange={(e) => setFilterNmd(e.target.value)}
              className="wb-input font-mono text-xs"
            >
              <option value="">All NMD statuses</option>
              {NMD_OPTIONS.map((opt) => (
                <option key={opt} value={opt}>
                  {opt}
                </option>
              ))}
            </select>
          </div>

          <div className="flex items-center justify-end gap-2 md:col-span-2">
            {hasFilters && (
              <button
                type="button"
                onClick={handleResetFilters}
                className="wb-btn-secondary py-2 text-xs"
              >
                Clear
              </button>
            )}
            <button
              type="button"
              onClick={() => void loadRows()}
              disabled={loading}
              aria-label="Refresh saved analyses"
              className="wb-btn-secondary py-2 text-xs"
            >
              <RefreshCw className={`h-3.5 w-3.5 ${loading ? "animate-spin" : ""}`} />
              Refresh
            </button>
          </div>
        </div>
      </section>

      {error !== null && (
        <StructuredErrorAlert error={error} title="Saved Analyses Error" />
      )}

      {/* Saved Runs Table */}
      <section className="wb-panel overflow-hidden">
        <div className="flex items-center justify-between border-b border-slate-200 px-5 py-3">
          <div className="flex items-center gap-2">
            <Filter className="h-4 w-4 text-slate-400" />
            <h2 className="text-sm font-semibold text-slate-900">
              Saved Variant Analyses
            </h2>
            <span className="rounded bg-slate-100 px-2 py-0.5 font-mono text-xs text-slate-600">
              {rows.length} {rows.length === 1 ? "run" : "runs"}
            </span>
          </div>
          <span className="text-xs text-slate-500">
            Click any row to inspect the persisted trace
          </span>
        </div>

        {loading && rows.length === 0 ? (
          <div className="flex items-center justify-center gap-2 p-10 text-sm text-slate-500">
            <Loader2 className="h-4 w-4 animate-spin text-teal-700" />
            Loading saved analyses...
          </div>
        ) : rows.length === 0 ? (
          <div className="flex flex-col items-center justify-center px-6 py-12 text-center">
            <Clock className="h-6 w-6 text-slate-400" />
            <h3 className="mt-2 text-sm font-semibold text-slate-800">
              {hasFilters ? "No Saved Runs Match Current Filters" : "No Saved Analyses Yet"}
            </h3>
            <p className="mt-1 max-w-md text-xs text-slate-500">
              {hasFilters
                ? "Try clearing one or more filter criteria above."
                : "Run a variant in the Variant Analyzer tab with Save to history enabled to persist auditable traces here."}
            </p>
          </div>
        ) : (
          <div className="overflow-x-auto">
            <table className="w-full border-collapse text-left text-xs">
              <thead>
                <tr className="border-b border-slate-200 bg-slate-50/80 text-[11px] font-semibold uppercase tracking-wider text-slate-500">
                  <th className="px-4 py-2.5">ID</th>
                  <th className="px-4 py-2.5">Transcript</th>
                  <th className="px-4 py-2.5">HGVS c.</th>
                  <th className="px-4 py-2.5">Consequence</th>
                  <th className="px-4 py-2.5">Protein (p.)</th>
                  <th className="px-4 py-2.5">NMD Prediction</th>
                  <th className="px-4 py-2.5">Saved</th>
                  <th className="px-4 py-2.5 text-right">Action</th>
                </tr>
              </thead>
              <tbody className="divide-y divide-slate-100">
                {rows.map((row) => {
                  const isSelected = selectedId === row.id;
                  return (
                    <tr
                      key={row.id}
                      onClick={() => void handleSelectRow(row.id)}
                      className={`cursor-pointer transition-colors ${
                        isSelected ? "bg-teal-50/70" : "bg-white hover:bg-slate-50"
                      }`}
                    >
                      <td className="px-4 py-2.5 font-mono text-slate-500">#{row.id}</td>
                      <td className="px-4 py-2.5">
                        <div className="font-mono font-semibold text-slate-900">
                          {row.transcript_accession}
                        </div>
                        <div className="text-[11px] text-slate-500">{row.gene_symbol}</div>
                      </td>
                      <td className="px-4 py-2.5 font-mono">
                        <div className="font-semibold text-slate-900">
                          {row.hgvs_c_normalized}
                        </div>
                        {row.hgvs_c_input !== row.hgvs_c_normalized && (
                          <div className="text-[11px] text-slate-500">
                            from {row.hgvs_c_input}
                          </div>
                        )}
                      </td>
                      <td className="px-4 py-2.5">
                        <ConsequenceBadge value={row.consequence_class} />
                      </td>
                      <td className="px-4 py-2.5 font-mono">
                        <div className="font-semibold text-slate-900">
                          {row.hgvs_p_three_letter}
                        </div>
                        <div className="text-[11px] text-slate-500">
                          {row.hgvs_p_one_letter}
                        </div>
                      </td>
                      <td className="px-4 py-2.5">
                        <div className="flex flex-wrap items-center gap-1.5">
                          <NmdBadge value={row.nmd_prediction} />
                          {row.nmd_distance_to_last_ejc_nt !== null && (
                            <span className="font-mono text-[11px] text-slate-500">
                              d={row.nmd_distance_to_last_ejc_nt} nt
                            </span>
                          )}
                        </div>
                      </td>
                      <td className="whitespace-nowrap px-4 py-2.5 text-slate-500">
                        {formatTimestamp(row.created_at)}
                      </td>
                      <td
                        className="px-4 py-2.5 text-right"
                        onClick={(e) => e.stopPropagation()}
                      >
                        <button
                          type="button"
                          disabled={deletingId === row.id}
                          onClick={() => void handleDelete(row.id)}
                          aria-label={`Delete analysis ${row.id}`}
                          className="inline-flex items-center gap-1 rounded-md border border-slate-200 bg-white px-2 py-1 text-xs font-medium text-slate-600 transition-colors hover:border-rose-200 hover:bg-rose-50 hover:text-rose-700 disabled:opacity-40"
                        >
                          {deletingId === row.id ? (
                            <Loader2 className="h-3.5 w-3.5 animate-spin" />
                          ) : (
                            <Trash2 className="h-3.5 w-3.5" />
                          )}
                          Delete
                        </button>
                      </td>
                    </tr>
                  );
                })}
              </tbody>
            </table>
          </div>
        )}
      </section>

      {/* Persisted Analysis Trace Inspector */}
      {detailLoading && (
        <div className="wb-panel flex items-center justify-center gap-2 p-8 text-sm text-slate-500">
          <Loader2 className="h-4 w-4 animate-spin text-teal-700" />
          Loading saved analysis trace...
        </div>
      )}

      {!detailLoading && selectedDetail && (
        <div className="space-y-3">
          <div className="flex flex-wrap items-center justify-between gap-2 px-1">
            <h3 className="text-sm font-semibold text-slate-900">
              Saved Run #{selectedDetail.id}: {selectedDetail.transcript_accession}{" "}
              <span className="font-mono text-teal-800">
                {selectedDetail.hgvs_c_normalized}
              </span>
            </h3>
            <div className="flex items-center gap-2">
              <button
                type="button"
                onClick={() =>
                  onReopenInAnalyzer(
                    selectedDetail.transcript_accession,
                    selectedDetail.hgvs_c_input,
                  )
                }
                className="wb-btn-secondary py-1 text-xs"
              >
                Open in Analyzer
                <ArrowUpRight className="h-3.5 w-3.5" />
              </button>
              <button
                type="button"
                onClick={() => {
                  setSelectedId(null);
                  setSelectedDetail(null);
                }}
                className="wb-btn-secondary py-1 text-xs"
              >
                <X className="h-3.5 w-3.5" />
                Close
              </button>
            </div>
          </div>

          <AnalysisResultView
            analysis={selectedDetail.result_payload}
            meta={{
              analysisId: selectedDetail.id,
              saved: true,
              transcriptAccession: selectedDetail.transcript_accession,
              geneSymbol: selectedDetail.gene_symbol,
              createdAt: selectedDetail.created_at,
            }}
          />
        </div>
      )}
    </div>
  );
}
