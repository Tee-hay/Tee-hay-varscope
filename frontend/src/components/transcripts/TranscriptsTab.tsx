import { type FormEvent, useEffect, useState } from "react";
import {
  ArrowUpRight,
  Check,
  ChevronDown,
  ChevronRight,
  Copy,
  Database,
  Loader2,
  Plus,
  Trash2,
} from "lucide-react";

import { createTranscript, getTranscript } from "../../api/client";
import type {
  ExonCreate,
  TranscriptDetail,
  TranscriptSource,
  TranscriptSummary,
} from "../../types/transcript";
import { StructuredErrorAlert } from "../common/Badges";

interface TranscriptsTabProps {
  transcripts: TranscriptSummary[];
  onTranscriptCreated: (created: TranscriptDetail) => void;
  onAnalyzeTranscript: (accession: string) => void;
}

interface ExonDraft {
  exon_number: string;
  cds_start: string;
  cds_end: string;
}

function formatCdsBlocks(sequence: string, blockSize = 60): Array<{ start: number; line: string }> {
  const rows: Array<{ start: number; line: string }> = [];
  for (let offset = 0; offset < sequence.length; offset += blockSize) {
    const slice = sequence.slice(offset, offset + blockSize);
    // Group into 10-nt chunks for visual scanability.
    const grouped = slice.match(/.{1,10}/g)?.join(" ") ?? slice;
    rows.push({ start: offset + 1, line: grouped });
  }
  return rows;
}

export function TranscriptsTab({
  transcripts,
  onTranscriptCreated,
  onAnalyzeTranscript,
}: TranscriptsTabProps) {
  const [selectedAccession, setSelectedAccession] = useState<string>(
    transcripts[0]?.accession ?? "",
  );
  const [detail, setDetail] = useState<TranscriptDetail | null>(null);
  const [detailLoading, setDetailLoading] = useState(false);
  const [detailError, setDetailError] = useState<unknown>(null);
  const [copiedCds, setCopiedCds] = useState(false);

  // Add Custom Transcript collapsible form state.
  const [formOpen, setFormOpen] = useState(false);
  const [accession, setAccession] = useState("");
  const [geneSymbol, setGeneSymbol] = useState("");
  const [source, setSource] = useState<TranscriptSource>("synthetic");
  const [description, setDescription] = useState("");
  const [cdsSequence, setCdsSequence] = useState("");
  const [exonDrafts, setExonDrafts] = useState<ExonDraft[]>([
    { exon_number: "1", cds_start: "1", cds_end: "" },
  ]);
  const [submitting, setSubmitting] = useState(false);
  const [formError, setFormError] = useState<unknown>(null);

  useEffect(() => {
    if (!selectedAccession && transcripts.length > 0) {
      setSelectedAccession(transcripts[0].accession);
    }
  }, [transcripts, selectedAccession]);

  useEffect(() => {
    if (!selectedAccession) {
      setDetail(null);
      return;
    }
    let cancelled = false;
    setDetailLoading(true);
    setDetailError(null);
    getTranscript(selectedAccession)
      .then((data) => {
        if (!cancelled) {
          setDetail(data);
        }
      })
      .catch((err) => {
        if (!cancelled) {
          setDetailError(err);
          setDetail(null);
        }
      })
      .finally(() => {
        if (!cancelled) {
          setDetailLoading(false);
        }
      });
    return () => {
      cancelled = true;
    };
  }, [selectedAccession]);

  const cleanedCds = cdsSequence.replace(/\s+/g, "").toUpperCase();

  const handleAddExonRow = () => {
    setExonDrafts((prev) => {
      const nextNum = prev.length + 1;
      const lastEnd = Number.parseInt(prev[prev.length - 1]?.cds_end ?? "", 10);
      const nextStart = Number.isFinite(lastEnd) ? String(lastEnd + 1) : "";
      return [
        ...prev,
        { exon_number: String(nextNum), cds_start: nextStart, cds_end: "" },
      ];
    });
  };

  const handleRemoveExonRow = (index: number) => {
    setExonDrafts((prev) =>
      prev
        .filter((_, idx) => idx !== index)
        .map((row, idx) => ({ ...row, exon_number: String(idx + 1) })),
    );
  };

  const handleUpdateExon = (index: number, field: keyof ExonDraft, value: string) => {
    setExonDrafts((prev) =>
      prev.map((row, idx) => (idx === index ? { ...row, [field]: value } : row)),
    );
  };

  const handleSetSingleExon = () => {
    setExonDrafts([
      {
        exon_number: "1",
        cds_start: "1",
        cds_end: cleanedCds.length > 0 ? String(cleanedCds.length) : "",
      },
    ]);
  };

  const handleCreateSubmit = async (event: FormEvent) => {
    event.preventDefault();
    setSubmitting(true);
    setFormError(null);

    try {
      const exons: ExonCreate[] = exonDrafts.map((row) => ({
        exon_number: Number.parseInt(row.exon_number, 10),
        cds_start: Number.parseInt(row.cds_start, 10),
        cds_end: Number.parseInt(row.cds_end, 10),
      }));

      const created = await createTranscript({
        accession: accession.trim(),
        gene_symbol: geneSymbol.trim(),
        description: description.trim(),
        source,
        cds_sequence: cleanedCds,
        exons,
      });

      onTranscriptCreated(created);
      setSelectedAccession(created.accession);
      setDetail(created);
      setAccession("");
      setGeneSymbol("");
      setDescription("");
      setCdsSequence("");
      setExonDrafts([{ exon_number: "1", cds_start: "1", cds_end: "" }]);
      setFormOpen(false);
    } catch (err) {
      setFormError(err);
    } finally {
      setSubmitting(false);
    }
  };

  const handleCopyCds = async () => {
    if (!detail) return;
    try {
      await navigator.clipboard.writeText(detail.cds_sequence);
      setCopiedCds(true);
      window.setTimeout(() => setCopiedCds(false), 1600);
    } catch {
      // Clipboard unavailable.
    }
  };

  const lastEjcRef =
    detail && detail.exons.length >= 2
      ? detail.exons[detail.exons.length - 2].cds_end
      : null;

  return (
    <div className="space-y-5">
      {/* Collapsible Add Custom Transcript Form */}
      <section className="wb-panel overflow-hidden">
        <button
          id="toggle-add-transcript-btn"
          type="button"
          onClick={() => setFormOpen((prev) => !prev)}
          aria-expanded={formOpen}
          className="flex w-full items-center justify-between gap-3 px-5 py-3.5 text-left transition-colors hover:bg-slate-50"
        >
          <div className="flex items-center gap-2">
            <Plus className="h-4 w-4 text-teal-700" />
            <span className="text-sm font-semibold text-slate-900">
              Add Custom Reference Transcript
            </span>
            <span className="text-xs text-slate-500">
              Public or synthetic CDS with contiguous coding exons
            </span>
          </div>
          {formOpen ? (
            <ChevronDown className="h-4 w-4 text-slate-500" />
          ) : (
            <ChevronRight className="h-4 w-4 text-slate-500" />
          )}
        </button>

        {formOpen && (
          <form
            onSubmit={handleCreateSubmit}
            className="space-y-4 border-t border-slate-200 bg-slate-50/40 p-5"
          >
            {formError !== null && (
              <StructuredErrorAlert error={formError} title="Could Not Register Transcript" />
            )}

            <div className="grid grid-cols-1 gap-4 sm:grid-cols-3">
              <div>
                <label htmlFor="custom-tx-accession" className="wb-label mb-1.5 block">
                  Accession
                </label>
                <input
                  id="custom-tx-accession"
                  type="text"
                  required
                  value={accession}
                  onChange={(e) => setAccession(e.target.value)}
                  placeholder="e.g., SYN_CUSTOM.1"
                  className="wb-input font-mono"
                />
              </div>

              <div>
                <label htmlFor="custom-tx-gene" className="wb-label mb-1.5 block">
                  Gene Symbol
                </label>
                <input
                  id="custom-tx-gene"
                  type="text"
                  required
                  value={geneSymbol}
                  onChange={(e) => setGeneSymbol(e.target.value)}
                  placeholder="e.g., SYNCUST"
                  className="wb-input font-mono"
                />
              </div>

              <div>
                <label htmlFor="custom-tx-source" className="wb-label mb-1.5 block">
                  Source
                </label>
                <select
                  id="custom-tx-source"
                  value={source}
                  onChange={(e) => setSource(e.target.value as TranscriptSource)}
                  className="wb-input"
                >
                  <option value="synthetic">synthetic</option>
                  <option value="public">public</option>
                </select>
              </div>
            </div>

            <div>
              <label htmlFor="custom-tx-description" className="wb-label mb-1.5 block">
                Description
              </label>
              <input
                id="custom-tx-description"
                type="text"
                value={description}
                onChange={(e) => setDescription(e.target.value)}
                placeholder="Brief summary of the reference transcript or test scenario"
                className="wb-input"
              />
            </div>

            <div>
              <div className="mb-1.5 flex flex-wrap items-center justify-between gap-2">
                <label htmlFor="custom-tx-cds" className="wb-label">
                  Reference CDS Sequence (Uppercase A/C/G/T, ATG...Stop)
                </label>
                <span className="font-mono text-xs text-slate-500">
                  {cleanedCds.length} nt
                  {cleanedCds.length > 0 && (
                    <>
                      {" "}
                      ({cleanedCds.length % 3 === 0 ? `${cleanedCds.length / 3} codons` : "not divisible by 3"})
                    </>
                  )}
                </span>
              </div>
              <textarea
                id="custom-tx-cds"
                required
                rows={3}
                value={cdsSequence}
                onChange={(e) => setCdsSequence(e.target.value)}
                placeholder="ATGGCTCGTAACGACTAA"
                spellCheck={false}
                className="wb-input font-mono text-xs"
              />
            </div>

            <div className="space-y-2.5">
              <div className="flex flex-wrap items-center justify-between gap-2">
                <span className="wb-label">Coding Exons (1-based Contiguous CDS Ranges)</span>
                <div className="flex items-center gap-2">
                  <button
                    type="button"
                    onClick={handleSetSingleExon}
                    className="wb-btn-secondary py-1 text-xs"
                  >
                    Fill Single Exon (1..L)
                  </button>
                  <button
                    type="button"
                    onClick={handleAddExonRow}
                    className="wb-btn-secondary py-1 text-xs"
                  >
                    <Plus className="h-3.5 w-3.5" />
                    Add Exon
                  </button>
                </div>
              </div>

              <div className="space-y-2">
                {exonDrafts.map((row, idx) => (
                  <div
                    key={idx}
                    className="grid grid-cols-12 items-center gap-2 rounded-lg border border-slate-200 bg-white p-2.5"
                  >
                    <div className="col-span-3">
                      <label className="mb-1 block text-[11px] font-medium text-slate-500">
                        Exon #
                      </label>
                      <input
                        type="number"
                        min={1}
                        required
                        value={row.exon_number}
                        onChange={(e) => handleUpdateExon(idx, "exon_number", e.target.value)}
                        className="wb-input py-1.5 font-mono text-xs"
                      />
                    </div>
                    <div className="col-span-4">
                      <label className="mb-1 block text-[11px] font-medium text-slate-500">
                        CDS Start
                      </label>
                      <input
                        type="number"
                        min={1}
                        required
                        value={row.cds_start}
                        onChange={(e) => handleUpdateExon(idx, "cds_start", e.target.value)}
                        className="wb-input py-1.5 font-mono text-xs"
                      />
                    </div>
                    <div className="col-span-4">
                      <label className="mb-1 block text-[11px] font-medium text-slate-500">
                        CDS End
                      </label>
                      <input
                        type="number"
                        min={1}
                        required
                        value={row.cds_end}
                        onChange={(e) => handleUpdateExon(idx, "cds_end", e.target.value)}
                        className="wb-input py-1.5 font-mono text-xs"
                      />
                    </div>
                    <div className="col-span-1 flex justify-end pt-5">
                      <button
                        type="button"
                        disabled={exonDrafts.length <= 1}
                        onClick={() => handleRemoveExonRow(idx)}
                        aria-label={`Remove exon ${row.exon_number}`}
                        className="rounded p-1.5 text-slate-400 transition-colors hover:bg-rose-50 hover:text-rose-700 disabled:cursor-not-allowed disabled:opacity-30"
                      >
                        <Trash2 className="h-4 w-4" />
                      </button>
                    </div>
                  </div>
                ))}
              </div>
            </div>

            <div className="flex justify-end gap-2 pt-2">
              <button
                type="button"
                onClick={() => setFormOpen(false)}
                className="wb-btn-secondary"
              >
                Cancel
              </button>
              <button
                id="submit-custom-transcript-btn"
                type="submit"
                disabled={submitting}
                className="wb-btn-primary"
              >
                {submitting ? (
                  <>
                    <Loader2 className="h-4 w-4 animate-spin" />
                    Saving
                  </>
                ) : (
                  "Register Transcript"
                )}
              </button>
            </div>
          </form>
        )}
      </section>

      {/* Master-Detail Transcript Explorer */}
      <div className="grid grid-cols-1 gap-5 lg:grid-cols-12">
        {/* Transcript List */}
        <section className="wb-panel overflow-hidden lg:col-span-5">
          <div className="flex items-center justify-between border-b border-slate-200 px-4 py-3">
            <h2 className="text-sm font-semibold text-slate-900">
              Stored Reference Transcripts
            </h2>
            <span className="rounded bg-slate-100 px-2 py-0.5 font-mono text-xs text-slate-600">
              {transcripts.length}
            </span>
          </div>

          <div className="divide-y divide-slate-100">
            {transcripts.map((tx) => {
              const isSelected = tx.accession === selectedAccession;
              return (
                <button
                  key={tx.accession}
                  type="button"
                  onClick={() => setSelectedAccession(tx.accession)}
                  className={`flex w-full flex-col gap-1.5 px-4 py-3.5 text-left transition-colors ${
                    isSelected
                      ? "bg-teal-50/70"
                      : "bg-white hover:bg-slate-50"
                  }`}
                >
                  <div className="flex flex-wrap items-center justify-between gap-2">
                    <div className="flex items-center gap-2">
                      <span
                        className={`font-mono text-sm font-semibold ${
                          isSelected ? "text-teal-900" : "text-slate-900"
                        }`}
                      >
                        {tx.accession}
                      </span>
                      <span className="rounded bg-slate-100 px-1.5 py-0.5 font-mono text-[11px] font-medium text-slate-700">
                        {tx.gene_symbol}
                      </span>
                    </div>
                    <span className="font-mono text-xs text-slate-500">
                      {tx.cds_length} nt | {tx.exon_count}{" "}
                      {tx.exon_count === 1 ? "exon" : "exons"}
                    </span>
                  </div>
                  {tx.description && (
                    <p className="line-clamp-2 text-xs leading-relaxed text-slate-600">
                      {tx.description}
                    </p>
                  )}
                </button>
              );
            })}
          </div>
        </section>

        {/* Transcript Detail Inspector */}
        <section className="space-y-4 lg:col-span-7">
          {detailError !== null && (
            <StructuredErrorAlert error={detailError} title="Failed to Load Transcript" />
          )}

          {detailLoading ? (
            <div className="wb-panel flex items-center justify-center gap-2 p-12 text-sm text-slate-500">
              <Loader2 className="h-4 w-4 animate-spin text-teal-700" />
              Loading transcript coordinates...
            </div>
          ) : detail ? (
            <>
              <div className="wb-panel p-5">
                <div className="flex flex-wrap items-start justify-between gap-3">
                  <div>
                    <div className="flex flex-wrap items-center gap-2">
                      <h3 className="font-mono text-lg font-semibold text-slate-900">
                        {detail.accession}
                      </h3>
                      <span className="rounded bg-slate-100 px-2 py-0.5 font-mono text-xs font-semibold text-slate-700">
                        {detail.gene_symbol}
                      </span>
                      <span className="rounded border border-slate-200 bg-slate-50 px-2 py-0.5 text-[11px] font-medium uppercase tracking-wide text-slate-600">
                        {detail.source}
                      </span>
                    </div>
                    <p className="mt-1.5 text-sm leading-relaxed text-slate-600">
                      {detail.description || "No description provided."}
                    </p>
                  </div>

                  <button
                    type="button"
                    onClick={() => onAnalyzeTranscript(detail.accession)}
                    className="wb-btn-secondary shrink-0 text-xs"
                  >
                    Analyze Variant
                    <ArrowUpRight className="h-3.5 w-3.5" />
                  </button>
                </div>

                <div className="mt-4 grid grid-cols-3 gap-3 border-t border-slate-100 pt-4 text-xs">
                  <div>
                    <span className="wb-label block">CDS Length</span>
                    <span className="mt-0.5 block font-mono text-sm font-semibold text-slate-900">
                      {detail.cds_length} nt ({detail.cds_length / 3} codons)
                    </span>
                  </div>
                  <div>
                    <span className="wb-label block">Coding Exons</span>
                    <span className="mt-0.5 block font-mono text-sm font-semibold text-slate-900">
                      {detail.exon_count}
                    </span>
                  </div>
                  <div>
                    <span className="wb-label block">Last EJC (J_ref)</span>
                    <span className="mt-0.5 block font-mono text-sm font-semibold text-slate-900">
                      {lastEjcRef !== null ? `nt ${lastEjcRef}|${lastEjcRef + 1}` : "None (1 exon)"}
                    </span>
                  </div>
                </div>
              </div>

              {/* Exon Coordinates Table */}
              <div className="wb-panel overflow-hidden">
                <div className="border-b border-slate-200 px-5 py-3">
                  <h4 className="text-sm font-semibold text-slate-900">
                    Coding Exon Coordinates (1-Based CDS)
                  </h4>
                </div>
                <div className="overflow-x-auto">
                  <table className="w-full border-collapse text-left text-xs">
                    <thead>
                      <tr className="border-b border-slate-200 bg-slate-50/80 text-[11px] font-semibold uppercase tracking-wider text-slate-500">
                        <th className="px-4 py-2.5">Exon</th>
                        <th className="px-4 py-2.5">CDS Start</th>
                        <th className="px-4 py-2.5">CDS End</th>
                        <th className="px-4 py-2.5">Length</th>
                        <th className="px-4 py-2.5">NMD Landmark</th>
                      </tr>
                    </thead>
                    <tbody className="divide-y divide-slate-100 font-mono">
                      {detail.exons.map((exon, idx) => {
                        const lengthNt = exon.cds_end - exon.cds_start + 1;
                        const isPenultimate =
                          detail.exons.length >= 2 && idx === detail.exons.length - 2;
                        const isLast = detail.exons.length >= 2 && idx === detail.exons.length - 1;
                        return (
                          <tr key={exon.id} className="bg-white">
                            <td className="px-4 py-2 font-semibold text-slate-900">
                              Exon {exon.exon_number}
                            </td>
                            <td className="px-4 py-2 text-slate-700">{exon.cds_start}</td>
                            <td className="px-4 py-2 text-slate-700">{exon.cds_end}</td>
                            <td className="px-4 py-2 text-slate-700">{lengthNt} nt</td>
                            <td className="px-4 py-2 font-sans text-xs">
                              {detail.exons.length === 1 ? (
                                <span className="rounded bg-emerald-50 px-2 py-0.5 font-medium text-emerald-800">
                                  Single-exon (NMD escape)
                                </span>
                              ) : isPenultimate ? (
                                <span className="rounded bg-amber-50 px-2 py-0.5 font-medium text-amber-800">
                                  3' end defines last EJC (nt {exon.cds_end})
                                </span>
                              ) : isLast ? (
                                <span className="rounded bg-emerald-50 px-2 py-0.5 font-medium text-emerald-800">
                                  Final coding exon (NMD escape)
                                </span>
                              ) : (
                                <span className="text-slate-400">Upstream coding exon</span>
                              )}
                            </td>
                          </tr>
                        );
                      })}
                    </tbody>
                  </table>
                </div>
              </div>

              {/* CDS Sequence Preview */}
              <div className="wb-panel overflow-hidden">
                <div className="flex items-center justify-between border-b border-slate-200 px-5 py-3">
                  <h4 className="text-sm font-semibold text-slate-900">
                    Reference CDS Sequence Preview
                  </h4>
                  <button
                    type="button"
                    onClick={handleCopyCds}
                    className="inline-flex items-center gap-1 rounded px-2 py-1 text-xs font-medium text-slate-600 transition-colors hover:bg-slate-100 hover:text-slate-900"
                  >
                    {copiedCds ? (
                      <>
                        <Check className="h-3.5 w-3.5 text-emerald-600" />
                        Copied
                      </>
                    ) : (
                      <>
                        <Copy className="h-3.5 w-3.5" />
                        Copy CDS
                      </>
                    )}
                  </button>
                </div>
                <div className="max-h-72 overflow-y-auto bg-slate-50/60 p-4 font-mono text-xs leading-6">
                  {formatCdsBlocks(detail.cds_sequence).map((row) => (
                    <div key={row.start} className="flex gap-4">
                      <span className="w-10 shrink-0 select-none text-right text-slate-400">
                        {row.start}
                      </span>
                      <span className="break-all text-slate-800">{row.line}</span>
                    </div>
                  ))}
                </div>
              </div>
            </>
          ) : (
            <div className="wb-panel flex flex-col items-center justify-center p-12 text-center text-slate-500">
              <Database className="h-6 w-6 text-slate-400" />
              <p className="mt-2 text-sm">Select a transcript to inspect its exons and CDS.</p>
            </div>
          )}
        </section>
      </div>
    </div>
  );
}
