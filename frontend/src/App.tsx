import { useCallback, useEffect, useState } from "react";
import {
  Activity,
  Database,
  Dna,
  FlaskConical,
  History,
  WifiOff,
} from "lucide-react";

import { fetchHealth, listAnalyses, listTranscripts } from "./api/client";
import { AnalyzerTab } from "./components/analyzer/AnalyzerTab";
import { StructuredErrorAlert } from "./components/common/Badges";
import { HistoryTab } from "./components/history/HistoryTab";
import { TranscriptsTab } from "./components/transcripts/TranscriptsTab";
import type { HealthResponse } from "./types/analysis";
import type { TranscriptDetail, TranscriptSummary } from "./types/transcript";

type WorkbenchTab = "analyzer" | "transcripts" | "history";

export function App() {
  const [activeTab, setActiveTab] = useState<WorkbenchTab>("analyzer");
  const [health, setHealth] = useState<HealthResponse | null>(null);
  const [healthOffline, setHealthOffline] = useState(false);

  const [transcripts, setTranscripts] = useState<TranscriptSummary[]>([]);
  const [selectedAccession, setSelectedAccession] = useState("");
  const [prefillHgvsC, setPrefillHgvsC] = useState<string | undefined>(undefined);
  const [bootstrapError, setBootstrapError] = useState<unknown>(null);

  const [savedCount, setSavedCount] = useState(0);
  const [historyRefreshToken, setHistoryRefreshToken] = useState(0);

  const loadInitialData = useCallback(async () => {
    setBootstrapError(null);
    try {
      const [healthRes, txList, savedList] = await Promise.all([
        fetchHealth().catch(() => null),
        listTranscripts(),
        listAnalyses(),
      ]);

      if (healthRes) {
        setHealth(healthRes);
        setHealthOffline(false);
      } else {
        setHealthOffline(true);
      }

      setTranscripts(txList);
      setSavedCount(savedList.length);
      setSelectedAccession((prev) => prev || txList[0]?.accession || "");
    } catch (err) {
      setHealthOffline(true);
      setBootstrapError(err);
    }
  }, []);

  useEffect(() => {
    void loadInitialData();
  }, [loadInitialData]);

  const handleAnalysisSaved = useCallback(() => {
    setHistoryRefreshToken((n) => n + 1);
    setSavedCount((n) => n + 1);
  }, []);

  const handleTranscriptCreated = useCallback((created: TranscriptDetail) => {
    setTranscripts((prev) =>
      [...prev, created].sort((a, b) => a.accession.localeCompare(b.accession)),
    );
    setSelectedAccession(created.accession);
  }, []);

  const handleJumpToAnalyzer = useCallback((accession: string, hgvsC?: string) => {
    setSelectedAccession(accession);
    setPrefillHgvsC(hgvsC);
    setActiveTab("analyzer");
  }, []);

  return (
    <div className="min-h-screen bg-[#F6F8FA] text-slate-900">
      {/* Top Workbench Navigation Header */}
      <header className="sticky top-0 z-20 border-b border-slate-200 bg-white/95 backdrop-blur-sm">
        <div className="mx-auto max-w-6xl px-4 sm:px-6">
          <div className="flex flex-wrap items-center justify-between gap-4 py-3.5">
            <div className="flex items-center gap-3">
              <div className="flex h-9 w-9 items-center justify-center rounded-lg bg-teal-700 text-white shadow-sm">
                <Dna className="h-5 w-5" />
              </div>
              <div>
                <h1 className="text-base font-bold tracking-tight text-slate-900">
                  VarScope
                </h1>
                <p className="text-xs text-slate-500">
                  HGVS c. Translation, Frameshift, and NMD Workbench
                </p>
              </div>
            </div>

            {/* Live Backend & SQLite Status */}
            <div className="flex items-center gap-2">
              {health ? (
                <div
                  title={`Engine v${health.engine_version}, SQLite journal_mode=${health.database.journal_mode}, foreign_keys=${health.database.foreign_keys}`}
                  className="inline-flex items-center gap-2 rounded-full border border-emerald-200 bg-emerald-50/80 px-3 py-1 text-xs font-medium text-emerald-800"
                >
                  <Activity className="h-3.5 w-3.5" />
                  <span>API Online</span>
                  <span className="font-mono text-[11px] text-emerald-700">
                    SQLite {health.database.journal_mode.toUpperCase()}
                  </span>
                </div>
              ) : healthOffline ? (
                <div className="inline-flex items-center gap-1.5 rounded-full border border-rose-200 bg-rose-50 px-3 py-1 text-xs font-medium text-rose-800">
                  <WifiOff className="h-3.5 w-3.5" />
                  Backend Offline
                </div>
              ) : (
                <span className="text-xs text-slate-400">Checking API...</span>
              )}
            </div>
          </div>

          {/* 3-Tab Navigation Strip */}
          <nav
            aria-label="Workbench sections"
            className="-mb-px flex items-center gap-1 overflow-x-auto"
          >
            <button
              id="tab-analyzer"
              type="button"
              onClick={() => setActiveTab("analyzer")}
              className={`inline-flex items-center gap-2 border-b-2 px-4 py-2.5 text-sm font-medium transition-colors ${
                activeTab === "analyzer"
                  ? "border-teal-700 text-teal-800"
                  : "border-transparent text-slate-600 hover:border-slate-300 hover:text-slate-900"
              }`}
            >
              <FlaskConical className="h-4 w-4" />
              Variant Analyzer
            </button>

            <button
              id="tab-transcripts"
              type="button"
              onClick={() => setActiveTab("transcripts")}
              className={`inline-flex items-center gap-2 border-b-2 px-4 py-2.5 text-sm font-medium transition-colors ${
                activeTab === "transcripts"
                  ? "border-teal-700 text-teal-800"
                  : "border-transparent text-slate-600 hover:border-slate-300 hover:text-slate-900"
              }`}
            >
              <Database className="h-4 w-4" />
              Reference Transcripts
              <span className="rounded bg-slate-100 px-1.5 py-0.5 font-mono text-[11px] text-slate-600">
                {transcripts.length}
              </span>
            </button>

            <button
              id="tab-history"
              type="button"
              onClick={() => setActiveTab("history")}
              className={`inline-flex items-center gap-2 border-b-2 px-4 py-2.5 text-sm font-medium transition-colors ${
                activeTab === "history"
                  ? "border-teal-700 text-teal-800"
                  : "border-transparent text-slate-600 hover:border-slate-300 hover:text-slate-900"
              }`}
            >
              <History className="h-4 w-4" />
              Saved Analyses
              <span className="rounded bg-slate-100 px-1.5 py-0.5 font-mono text-[11px] text-slate-600">
                {savedCount}
              </span>
            </button>
          </nav>
        </div>
      </header>

      {/* Main Content Workspace */}
      <main className="mx-auto max-w-6xl px-4 py-6 sm:px-6">
        {bootstrapError !== null && (
          <div className="mb-5">
            <StructuredErrorAlert
              error={bootstrapError}
              title="Unable to Connect to VarScope Backend"
            />
          </div>
        )}

        {activeTab === "analyzer" && (
          <AnalyzerTab
            transcripts={transcripts}
            selectedAccession={selectedAccession}
            onSelectAccession={setSelectedAccession}
            prefillHgvsC={prefillHgvsC}
            onAnalysisSaved={handleAnalysisSaved}
          />
        )}

        {activeTab === "transcripts" && (
          <TranscriptsTab
            transcripts={transcripts}
            onTranscriptCreated={handleTranscriptCreated}
            onAnalyzeTranscript={(acc) => handleJumpToAnalyzer(acc)}
          />
        )}

        {activeTab === "history" && (
          <HistoryTab
            transcripts={transcripts}
            refreshToken={historyRefreshToken}
            onCountChange={setSavedCount}
            onReopenInAnalyzer={(acc, hgvs) => handleJumpToAnalyzer(acc, hgvs)}
          />
        )}
      </main>

      <footer className="mx-auto max-w-6xl border-t border-slate-200/80 px-4 py-4 text-xs text-slate-500 sm:px-6">
        <div className="flex flex-wrap items-center justify-between gap-2">
          <span>
            VarScope local-first bioinformatics workbench. Public and synthetic reference transcripts only (zero patient data or PII).
          </span>
          <span className="font-mono text-[11px] text-slate-400">
            NCBI Table 1 | 50-55 nt EJC NMD Model
          </span>
        </div>
      </footer>
    </div>
  );
}

export default App;
