import { useState } from "react";
import {
  AlertTriangle,
  ArrowRight,
  Check,
  ChevronDown,
  ChevronRight,
  Copy,
  FileCode2,
} from "lucide-react";

import type { AnalysisPayload } from "../../types/analysis";
import { ConsequenceBadge, EscapeRuleBadge, NmdBadge } from "../common/Badges";

export interface AnalysisMeta {
  analysisId?: number | null;
  saved?: boolean;
  transcriptAccession?: string;
  geneSymbol?: string;
  createdAt?: string | null;
}

interface AnalysisResultViewProps {
  analysis: AnalysisPayload;
  meta?: AnalysisMeta;
}

function formatDeltaNt(delta: number): string {
  if (delta === 0) return "0 nt";
  return delta > 0 ? `+${delta} nt` : `${delta} nt`;
}

function formatDistanceTone(d: number | null, prediction: string): string {
  if (d === null) return "text-slate-700";
  if (prediction === "NMD_TRIGGERED") return "text-rose-700";
  if (prediction === "NMD_BORDERLINE_50_55_RULE") return "text-amber-700";
  return "text-emerald-700";
}

export function AnalysisResultView({ analysis, meta }: AnalysisResultViewProps) {
  const [traceOpen, setTraceOpen] = useState(false);
  const [copiedProtein, setCopiedProtein] = useState(false);

  const { edit, translation, nmd, reasoning_trace } = analysis;

  const handleCopyProteinHgvs = async () => {
    const text = `${translation.hgvs_p_three_letter} (${translation.hgvs_p_one_letter})`;
    try {
      await navigator.clipboard.writeText(text);
      setCopiedProtein(true);
      window.setTimeout(() => setCopiedProtein(false), 1600);
    } catch {
      // Clipboard API unavailable in non-HTTPS context.
    }
  };

  return (
    <div className="space-y-4">
      {/* Primary Consequence & HGVS Summary */}
      <section className="wb-panel p-5">
        <div className="flex flex-wrap items-start justify-between gap-4 border-b border-slate-100 pb-4">
          <div className="space-y-1.5">
            <div className="flex flex-wrap items-center gap-2">
              {meta?.transcriptAccession && (
                <span className="rounded bg-slate-100 px-2 py-0.5 font-mono text-xs font-semibold text-slate-800">
                  {meta.transcriptAccession}
                </span>
              )}
              {meta?.geneSymbol && (
                <span className="text-xs font-medium text-slate-500">
                  {meta.geneSymbol}
                </span>
              )}
              <ConsequenceBadge value={translation.consequence_class} />
              {translation.is_frameshift && (
                <span className="rounded border border-rose-200 bg-rose-50 px-2 py-0.5 text-[11px] font-semibold text-rose-700">
                  Frameshift
                </span>
              )}
              {translation.has_ptc && (
                <span className="rounded border border-rose-200 bg-rose-50 px-2 py-0.5 text-[11px] font-semibold text-rose-700">
                  PTC Detected
                </span>
              )}
            </div>

            <div className="flex flex-wrap items-center gap-2 pt-1 font-mono text-sm">
              <span className="text-slate-500">Input:</span>
              <span className="font-semibold text-slate-800">{edit.hgvs_c_input}</span>
              <ArrowRight className="h-3.5 w-3.5 text-slate-400" />
              <span className="text-slate-500">3'-Normalized:</span>
              <span className="rounded bg-teal-50 px-2 py-0.5 font-semibold text-teal-900">
                {edit.hgvs_c_normalized}
              </span>
              {edit.was_shifted && (
                <span className="rounded border border-teal-200 bg-teal-50/70 px-1.5 py-0.5 text-[11px] font-medium text-teal-800">
                  3'-shifted
                </span>
              )}
              <span className="text-xs text-slate-500">({formatDeltaNt(edit.delta_nt)})</span>
            </div>
          </div>

          <div className="flex flex-wrap items-center gap-2 text-xs text-slate-500">
            {meta?.saved && meta.analysisId && (
              <span className="rounded-md border border-slate-200 bg-slate-50 px-2 py-1 font-mono text-slate-700">
                Saved #{meta.analysisId}
              </span>
            )}
            {meta?.saved === false && (
              <span className="rounded-md border border-slate-200 bg-slate-50 px-2 py-1 text-slate-600">
                Not saved
              </span>
            )}
            <span className="font-mono text-[11px] text-slate-400">
              Engine v{analysis.engine_version}
            </span>
          </div>
        </div>

        {/* Protein HGVS p. & Key Translation Readout */}
        <div className="grid grid-cols-1 gap-4 pt-4 md:grid-cols-3">
          <div className="rounded-lg border border-slate-200/80 bg-slate-50/60 p-3.5 md:col-span-2">
            <div className="flex items-center justify-between gap-2">
              <span className="wb-label">Predicted Protein Consequence (HGVS p.)</span>
              <button
                type="button"
                onClick={handleCopyProteinHgvs}
                className="inline-flex items-center gap-1 rounded px-2 py-0.5 text-xs font-medium text-slate-600 transition-colors hover:bg-slate-200/60 hover:text-slate-900"
              >
                {copiedProtein ? (
                  <>
                    <Check className="h-3.5 w-3.5 text-emerald-600" />
                    Copied
                  </>
                ) : (
                  <>
                    <Copy className="h-3.5 w-3.5" />
                    Copy
                  </>
                )}
              </button>
            </div>
            <div className="mt-2 flex flex-wrap items-baseline gap-x-4 gap-y-1">
              <span className="font-mono text-xl font-semibold tracking-tight text-slate-900">
                {translation.hgvs_p_three_letter}
              </span>
              <span className="font-mono text-sm font-medium text-slate-600">
                {translation.hgvs_p_one_letter}
              </span>
            </div>
            <div className="mt-2 flex flex-wrap gap-x-4 gap-y-1 text-xs text-slate-600">
              <span>
                WT Protein:{" "}
                <strong className="font-mono text-slate-800">
                  {translation.wt_protein.length} aa
                </strong>
              </span>
              <span>
                Mutant Protein:{" "}
                <strong className="font-mono text-slate-800">
                  {translation.consequence_class === "start_loss"
                    ? "Unknown (start loss)"
                    : `${translation.mut_protein.length} aa${
                        translation.reached_cds_end_without_stop ? "+" : ""
                      }`}
                </strong>
              </span>
              {translation.first_diverging_codon !== null && (
                <span>
                  First Altered Codon:{" "}
                  <strong className="font-mono text-slate-800">
                    #{translation.first_diverging_codon}
                  </strong>
                </span>
              )}
              {translation.frameshift_stop_offset !== null && (
                <span>
                  Frameshift Stop Offset:{" "}
                  <strong className="font-mono text-slate-800">
                    +{translation.frameshift_stop_offset}
                  </strong>
                </span>
              )}
            </div>
          </div>

          <div className="rounded-lg border border-slate-200/80 bg-slate-50/60 p-3.5">
            <span className="wb-label">CDS Edit Summary</span>
            <dl className="mt-2 space-y-1.5 text-xs">
              <div className="flex justify-between gap-2">
                <dt className="text-slate-500">Variant Type</dt>
                <dd className="font-mono font-semibold text-slate-800">
                  {edit.normalized_variant_type}
                </dd>
              </div>
              <div className="flex justify-between gap-2">
                <dt className="text-slate-500">WT / Mut Length</dt>
                <dd className="font-mono font-semibold text-slate-800">
                  {edit.wt_cds.length} / {edit.mut_cds.length} nt
                </dd>
              </div>
              <div className="flex justify-between gap-2">
                <dt className="text-slate-500">CDS Delta</dt>
                <dd className="font-mono font-semibold text-slate-800">
                  {formatDeltaNt(edit.delta_nt)}
                </dd>
              </div>
              <div className="flex justify-between gap-2">
                <dt className="text-slate-500">WT Stop Codon</dt>
                <dd className="font-mono font-semibold text-slate-800">
                  #{translation.wt_stop_codon}
                </dd>
              </div>
            </dl>
          </div>
        </div>

        {(edit.normalization_notes.length > 0 || translation.notes.length > 0) && (
          <div className="mt-3 space-y-1 rounded-lg border border-slate-200/80 bg-slate-50 px-3.5 py-2.5 text-xs text-slate-700">
            {[...edit.normalization_notes, ...translation.notes].map((note, idx) => (
              <p key={idx} className="leading-relaxed">
                {note}
              </p>
            ))}
          </div>
        )}
      </section>

      {/* NMD Prediction & EJC Geometry Panel */}
      <section className="wb-panel p-5">
        <div className="flex flex-wrap items-center justify-between gap-3">
          <div className="flex flex-wrap items-center gap-2.5">
            <h3 className="text-sm font-semibold text-slate-900">
              Nonsense-Mediated Decay (NMD) Prediction
            </h3>
            <NmdBadge value={nmd.prediction} />
          </div>
          {nmd.escape_rules_triggered.length > 0 && (
            <div className="flex flex-wrap items-center gap-1.5">
              <span className="text-xs font-medium text-slate-500">Escape rules:</span>
              {nmd.escape_rules_triggered.map((rule) => (
                <EscapeRuleBadge key={rule} rule={rule} />
              ))}
            </div>
          )}
        </div>

        <p className="mt-3 text-sm leading-relaxed text-slate-700">{nmd.rationale}</p>

        {nmd.warnings.length > 0 && (
          <div className="mt-3 flex items-start gap-2 rounded-lg border border-amber-200 bg-amber-50 px-3.5 py-2.5 text-xs text-amber-900">
            <AlertTriangle className="mt-0.5 h-4 w-4 shrink-0 text-amber-700" />
            <div className="space-y-1">
              {nmd.warnings.map((warning, idx) => (
                <p key={idx}>{warning}</p>
              ))}
            </div>
          </div>
        )}

        <div className="mt-4 grid grid-cols-2 gap-3 sm:grid-cols-4">
          <div className="rounded-lg border border-slate-200/80 bg-slate-50/50 px-3 py-2.5">
            <div className="wb-label">PTC Codon</div>
            <div className="mt-1 font-mono text-sm font-semibold text-slate-900">
              {translation.ptc_codon_index !== null ? `Codon #${translation.ptc_codon_index}` : "None"}
            </div>
          </div>

          <div className="rounded-lg border border-slate-200/80 bg-slate-50/50 px-3 py-2.5">
            <div className="wb-label">PTC Mutant CDS</div>
            <div className="mt-1 font-mono text-sm font-semibold text-slate-900">
              {translation.ptc_start_mut !== null && translation.ptc_end_mut !== null
                ? `${translation.ptc_start_mut}..${translation.ptc_end_mut} nt`
                : "N/A"}
            </div>
          </div>

          <div className="rounded-lg border border-slate-200/80 bg-slate-50/50 px-3 py-2.5">
            <div className="wb-label">Last EJC (J_ref / J_mut)</div>
            <div className="mt-1 font-mono text-sm font-semibold text-slate-900">
              {nmd.last_ejc_ref_pos !== null && nmd.last_ejc_mut_pos !== null
                ? nmd.last_ejc_ref_pos === nmd.last_ejc_mut_pos
                  ? `${nmd.last_ejc_mut_pos} nt`
                  : `${nmd.last_ejc_ref_pos} -> ${nmd.last_ejc_mut_pos} nt`
                : "Single exon"}
            </div>
          </div>

          <div className="rounded-lg border border-slate-200/80 bg-slate-50/50 px-3 py-2.5">
            <div className="wb-label">EJC Distance (d)</div>
            <div
              className={`mt-1 font-mono text-sm font-semibold ${formatDistanceTone(
                nmd.distance_to_last_ejc_nt,
                nmd.prediction,
              )}`}
            >
              {nmd.distance_to_last_ejc_nt !== null
                ? `${nmd.distance_to_last_ejc_nt} nt`
                : "N/A"}
            </div>
          </div>
        </div>
      </section>

      {/* Codon & Amino Acid Diff Window */}
      {translation.codon_diffs.length > 0 && (
        <section className="wb-panel overflow-hidden">
          <div className="flex flex-wrap items-center justify-between gap-2 border-b border-slate-200 px-5 py-3.5">
            <div>
              <h3 className="text-sm font-semibold text-slate-900">
                Codon and Amino Acid Diff Window
              </h3>
              <p className="text-xs text-slate-500">
                1-based CDS coordinates around the altered reading frame (showing up to 3 flanking codons).
              </p>
            </div>
            <span className="font-mono text-xs text-slate-500">
              {translation.codon_diffs.length} codons shown
            </span>
          </div>

          <div className="overflow-x-auto">
            <table className="w-full border-collapse text-left text-xs">
              <thead>
                <tr className="border-b border-slate-200 bg-slate-50/80 text-[11px] font-semibold uppercase tracking-wider text-slate-500">
                  <th className="px-4 py-2.5">Codon</th>
                  <th className="px-4 py-2.5">CDS Range</th>
                  <th className="px-4 py-2.5">WT Codon</th>
                  <th className="px-4 py-2.5">Mut Codon</th>
                  <th className="px-4 py-2.5">WT AA</th>
                  <th className="px-4 py-2.5">Mut AA</th>
                  <th className="px-4 py-2.5">Status</th>
                </tr>
              </thead>
              <tbody className="divide-y divide-slate-100 font-mono">
                {translation.codon_diffs.map((row) => {
                  const isPtcRow =
                    translation.has_ptc &&
                    translation.ptc_codon_index === row.codon_index;
                  const rowTone = isPtcRow
                    ? "bg-rose-50/80"
                    : row.changed
                      ? "bg-amber-50/55"
                      : "bg-white";
                  return (
                    <tr key={row.codon_index} className={rowTone}>
                      <td className="px-4 py-2 font-semibold text-slate-800">
                        #{row.codon_index}
                      </td>
                      <td className="px-4 py-2 text-slate-500">
                        {row.cds_start}..{row.cds_end}
                      </td>
                      <td className="px-4 py-2 text-slate-700">{row.wt_codon ?? "-"}</td>
                      <td
                        className={`px-4 py-2 font-semibold ${
                          row.changed ? "text-slate-900" : "text-slate-700"
                        }`}
                      >
                        {row.mut_codon ?? "-"}
                      </td>
                      <td className="px-4 py-2 text-slate-700">
                        {row.wt_aa_three ? `${row.wt_aa_three} (${row.wt_aa_one})` : "-"}
                      </td>
                      <td
                        className={`px-4 py-2 font-semibold ${
                          isPtcRow
                            ? "text-rose-700"
                            : row.changed
                              ? "text-amber-900"
                              : "text-slate-700"
                        }`}
                      >
                        {row.mut_aa_three ? `${row.mut_aa_three} (${row.mut_aa_one})` : "-"}
                      </td>
                      <td className="px-4 py-2 font-sans">
                        {isPtcRow ? (
                          <span className="rounded bg-rose-100 px-1.5 py-0.5 text-[11px] font-semibold text-rose-800">
                            PTC
                          </span>
                        ) : row.changed ? (
                          <span className="rounded bg-amber-100 px-1.5 py-0.5 text-[11px] font-medium text-amber-900">
                            Altered
                          </span>
                        ) : (
                          <span className="text-[11px] text-slate-400">Unchanged</span>
                        )}
                      </td>
                    </tr>
                  );
                })}
              </tbody>
            </table>
          </div>
        </section>
      )}

      {/* Collapsible Step-by-Step Reasoning Trace */}
      <section className="wb-panel overflow-hidden">
        <button
          type="button"
          onClick={() => setTraceOpen((prev) => !prev)}
          aria-expanded={traceOpen}
          className="flex w-full items-center justify-between gap-3 px-5 py-3.5 text-left transition-colors hover:bg-slate-50"
        >
          <div className="flex items-center gap-2">
            <FileCode2 className="h-4 w-4 text-teal-700" />
            <span className="text-sm font-semibold text-slate-900">
              Step-by-Step Reasoning Trace
            </span>
            <span className="rounded bg-slate-100 px-2 py-0.5 font-mono text-xs text-slate-600">
              {reasoning_trace.length} steps
            </span>
          </div>
          {traceOpen ? (
            <ChevronDown className="h-4 w-4 text-slate-500" />
          ) : (
            <ChevronRight className="h-4 w-4 text-slate-500" />
          )}
        </button>

        {traceOpen && (
          <div className="border-t border-slate-200 bg-slate-50/50 px-5 py-4">
            <ol className="space-y-2.5">
              {reasoning_trace.map((step, idx) => (
                <li key={idx} className="flex items-start gap-3 text-sm text-slate-700">
                  <span className="mt-0.5 inline-flex h-5 w-5 shrink-0 items-center justify-center rounded-full bg-teal-700/10 font-mono text-[11px] font-semibold text-teal-800">
                    {idx + 1}
                  </span>
                  <span className="leading-relaxed">{step}</span>
                </li>
              ))}
            </ol>
          </div>
        )}
      </section>
    </div>
  );
}
