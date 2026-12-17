import { type FormEvent, useEffect, useState } from "react";
import { FlaskConical, Loader2, Play, Sparkles } from "lucide-react";

import { analyzeVariant } from "../../api/client";
import type { VariantAnalysisResponse } from "../../types/analysis";
import type { TranscriptSummary } from "../../types/transcript";
import { StructuredErrorAlert } from "../common/Badges";
import { AnalysisResultView } from "../results/AnalysisResultView";

interface PresetExample {
  id: string;
  label: string;
  transcriptAccession: string;
  hgvsC: string;
  subtitle: string;
}

const PRESET_EXAMPLES: PresetExample[] = [
  {
    id: "missense",
    label: "Missense",
    transcriptAccession: "SYN_SHORT_ORF.1",
    hgvsC: "c.43C>T",
    subtitle: "p.Arg15Cys (NOT_APPLICABLE)",
  },
  {
    id: "repeat-del",
    label: "3'-Shifted Repeat Del",
    transcriptAccession: "SYN_REPEAT_NORM.1",
    hgvsC: "c.31delA",
    subtitle: "Poly-A right-shifts to c.40del",
  },
  {
    id: "fs-nmd",
    label: "Frameshift NMD Triggered",
    transcriptAccession: "SYN_NMD_ZONES.1",
    hgvsC: "c.170del",
    subtitle: "J_mut=479, d=275 nt",
  },
  {
    id: "borderline-ptc",
    label: "50-55 nt Borderline PTC",
    transcriptAccession: "SYN_NMD_ZONES.1",
    hgvsC: "c.424C>T",
    subtitle: "d=54 nt transition zone",
  },
  {
    id: "single-exon",
    label: "Single-Exon Escape",
    transcriptAccession: "SYN_SINGLE_EXON.1",
    hgvsC: "c.178C>T",
    subtitle: "No exon-exon junctions",
  },
  {
    id: "start-proximal",
    label: "Start-Proximal Escape",
    transcriptAccession: "SYN_NMD_ZONES.1",
    hgvsC: "c.28C>T",
    subtitle: "ptc_start=28 <= 150 nt",
  },
];

interface AnalyzerTabProps {
  transcripts: TranscriptSummary[];
  selectedAccession: string;
  onSelectAccession: (accession: string) => void;
  prefillHgvsC?: string;
  onAnalysisSaved: () => void;
}

export function AnalyzerTab({
  transcripts,
  selectedAccession,
  onSelectAccession,
  prefillHgvsC,
  onAnalysisSaved,
}: AnalyzerTabProps) {
  const [hgvsC, setHgvsC] = useState(prefillHgvsC ?? "");
  const [saveToHistory, setSaveToHistory] = useState(true);
  const [loading, setLoading] = useState(false);
  const [error, setError] = useState<unknown>(null);
  const [result, setResult] = useState<VariantAnalysisResponse | null>(null);

  useEffect(() => {
    if (prefillHgvsC !== undefined && prefillHgvsC !== "") {
      setHgvsC(prefillHgvsC);
    }
  }, [prefillHgvsC]);

  const activeTranscript = transcripts.find(
    (item) => item.accession === selectedAccession,
  );

  const executeAnalysis = async (
    accession: string,
    expression: string,
    shouldSave: boolean,
  ) => {
    if (!accession || !expression.trim()) return;
    setLoading(true);
    setError(null);
    try {
      const response = await analyzeVariant({
        transcript_accession: accession,
        hgvs_c: expression.trim(),
        save: shouldSave,
      });
      setResult(response);
      if (response.saved) {
        onAnalysisSaved();
      }
    } catch (err) {
      setError(err);
      setResult(null);
    } finally {
      setLoading(false);
    }
  };

  const handleSubmit = (event: FormEvent) => {
    event.preventDefault();
    void executeAnalysis(selectedAccession, hgvsC, saveToHistory);
  };

  const handlePresetClick = (preset: PresetExample) => {
    onSelectAccession(preset.transcriptAccession);
    setHgvsC(preset.hgvsC);
    void executeAnalysis(preset.transcriptAccession, preset.hgvsC, saveToHistory);
  };

  return (
    <div className="space-y-5">
      {/* Input Workbench Card */}
      <section className="wb-panel p-5">
        <form onSubmit={handleSubmit} className="space-y-4">
          <div className="grid grid-cols-1 gap-4 lg:grid-cols-12">
            <div className="lg:col-span-5">
              <label
                htmlFor="analyzer-transcript-select"
                className="wb-label mb-1.5 block"
              >
                Reference Transcript
              </label>
              <select
                id="analyzer-transcript-select"
                value={selectedAccession}
                onChange={(e) => onSelectAccession(e.target.value)}
                disabled={transcripts.length === 0 || loading}
                className="wb-input font-mono text-xs sm:text-sm"
              >
                {transcripts.length === 0 ? (
                  <option value="">No transcripts loaded</option>
                ) : (
                  transcripts.map((tx) => (
                    <option key={tx.accession} value={tx.accession}>
                      {tx.accession} ({tx.gene_symbol}) - {tx.cds_length} nt,{" "}
                      {tx.exon_count} {tx.exon_count === 1 ? "exon" : "exons"}
                    </option>
                  ))
                )}
              </select>
              {activeTranscript && (
                <p className="mt-1.5 line-clamp-2 text-xs text-slate-500">
                  {activeTranscript.description}
                </p>
              )}
            </div>

            <div className="lg:col-span-5">
              <label htmlFor="analyzer-hgvs-input" className="wb-label mb-1.5 block">
                HGVS Coding Variant (c.)
              </label>
              <input
                id="analyzer-hgvs-input"
                type="text"
                value={hgvsC}
                onChange={(e) => setHgvsC(e.target.value)}
                placeholder="e.g., c.170del, c.424C>T, c.31delA, c.73_75del"
                spellCheck={false}
                autoComplete="off"
                className="wb-input font-mono"
              />
              <p className="mt-1.5 text-xs text-slate-500">
                Supported: substitutions, single/range deletions, insertions, duplications, and delins.
              </p>
            </div>

            <div className="flex flex-col justify-between gap-2.5 lg:col-span-2">
              <div className="lg:pt-6">
                <button
                  id="analyzer-submit-btn"
                  type="submit"
                  disabled={loading || !selectedAccession || !hgvsC.trim()}
                  className="wb-btn-primary w-full"
                >
                  {loading ? (
                    <>
                      <Loader2 className="h-4 w-4 animate-spin" />
                      Analyzing
                    </>
                  ) : (
                    <>
                      <Play className="h-4 w-4" />
                      Analyze
                    </>
                  )}
                </button>
              </div>

              <label
                htmlFor="analyzer-save-toggle"
                className="inline-flex cursor-pointer select-none items-center gap-2 text-xs font-medium text-slate-700"
              >
                <input
                  id="analyzer-save-toggle"
                  type="checkbox"
                  checked={saveToHistory}
                  onChange={(e) => setSaveToHistory(e.target.checked)}
                  className="h-4 w-4 rounded border-slate-300 text-teal-700 focus:ring-teal-600"
                />
                Save to history
              </label>
            </div>
          </div>
        </form>

        {/* 1-Click Presets */}
        <div className="mt-4 border-t border-slate-100 pt-4">
          <div className="mb-2 flex items-center gap-1.5 text-xs font-semibold uppercase tracking-wider text-slate-500">
            <Sparkles className="h-3.5 w-3.5 text-teal-700" />
            1-Click Seeded Presets
          </div>
          <div className="flex flex-wrap gap-2">
            {PRESET_EXAMPLES.map((preset) => {
              const available = transcripts.some(
                (t) => t.accession === preset.transcriptAccession,
              );
              return (
                <button
                  key={preset.id}
                  id={`preset-${preset.id}`}
                  type="button"
                  disabled={loading || !available}
                  onClick={() => handlePresetClick(preset)}
                  title={`${preset.transcriptAccession}:${preset.hgvsC} (${preset.subtitle})`}
                  className="group inline-flex flex-col items-start rounded-lg border border-slate-200 bg-slate-50/70 px-3 py-1.5 text-left transition-colors hover:border-teal-600/50 hover:bg-teal-50/50 disabled:cursor-not-allowed disabled:opacity-50"
                >
                  <span className="text-xs font-semibold text-slate-800 group-hover:text-teal-900">
                    {preset.label}
                  </span>
                  <span className="font-mono text-[11px] text-slate-500">
                    {preset.hgvsC}
                  </span>
                </button>
              );
            })}
          </div>
        </div>
      </section>

      {/* Structured Error Feedback */}
      {error !== null && (
        <StructuredErrorAlert error={error} title="Variant Analysis Failed" />
      )}

      {/* Analysis Result or Initial Prompt */}
      {result ? (
        <AnalysisResultView
          analysis={result}
          meta={{
            analysisId: result.analysis_id,
            saved: result.saved,
            transcriptAccession: result.transcript_accession,
            geneSymbol: result.gene_symbol,
            createdAt: result.created_at,
          }}
        />
      ) : (
        !error && (
          <section className="wb-panel flex flex-col items-center justify-center px-6 py-12 text-center">
            <div className="rounded-xl border border-slate-200 bg-slate-50 p-3 text-teal-700">
              <FlaskConical className="h-6 w-6" />
            </div>
            <h2 className="mt-3 text-base font-semibold text-slate-900">
              Ready to Simulate Transcript Translation and NMD
            </h2>
            <p className="mt-1.5 max-w-lg text-sm text-slate-600">
              Select a reference transcript and enter an HGVS coding variant above, or click one of the 1-click presets to inspect 3'-rule normalization, codon diffs, PTC coordinates, and EJC-based NMD reasoning.
            </p>
          </section>
        )
      )}
    </div>
  );
}
