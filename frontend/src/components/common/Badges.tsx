import { AlertTriangle, ShieldAlert } from "lucide-react";

import { VarScopeApiError } from "../../types/errors";

const CONSEQUENCE_STYLES: Record<string, { label: string; className: string }> = {
  synonymous: {
    label: "Synonymous",
    className: "border-slate-200 bg-slate-100 text-slate-700",
  },
  missense: {
    label: "Missense",
    className: "border-amber-200 bg-amber-50 text-amber-800",
  },
  nonsense: {
    label: "Nonsense",
    className: "border-rose-200 bg-rose-50 text-rose-800",
  },
  frameshift: {
    label: "Frameshift",
    className: "border-rose-300 bg-rose-100 text-rose-900",
  },
  inframe_deletion: {
    label: "In-frame Deletion",
    className: "border-sky-200 bg-sky-50 text-sky-800",
  },
  inframe_insertion: {
    label: "In-frame Insertion",
    className: "border-sky-200 bg-sky-50 text-sky-800",
  },
  inframe_duplication: {
    label: "In-frame Duplication",
    className: "border-sky-200 bg-sky-50 text-sky-800",
  },
  inframe_delins: {
    label: "In-frame Delins",
    className: "border-sky-200 bg-sky-50 text-sky-800",
  },
  start_loss: {
    label: "Start Loss",
    className: "border-orange-200 bg-orange-50 text-orange-800",
  },
  stop_loss: {
    label: "Stop Loss",
    className: "border-orange-200 bg-orange-50 text-orange-800",
  },
};

const NMD_STYLES: Record<string, { label: string; className: string }> = {
  NMD_TRIGGERED: {
    label: "NMD Triggered",
    className: "border-rose-300 bg-rose-50 text-rose-800",
  },
  NMD_BORDERLINE_50_55_RULE: {
    label: "Borderline (50-55 nt Zone)",
    className: "border-amber-300 bg-amber-50 text-amber-900",
  },
  NMD_ESCAPE_50_55_RULE: {
    label: "NMD Escape (<50 nt Rule)",
    className: "border-emerald-300 bg-emerald-50 text-emerald-800",
  },
  NMD_ESCAPE_LAST_EXON: {
    label: "NMD Escape (Last Exon)",
    className: "border-emerald-300 bg-emerald-50 text-emerald-800",
  },
  NMD_ESCAPE_SINGLE_EXON: {
    label: "NMD Escape (Single Exon)",
    className: "border-emerald-300 bg-emerald-50 text-emerald-800",
  },
  NMD_ESCAPE_START_PROXIMAL: {
    label: "NMD Escape (Start-Proximal)",
    className: "border-emerald-300 bg-emerald-50 text-emerald-800",
  },
  NOT_APPLICABLE: {
    label: "Not Applicable",
    className: "border-slate-200 bg-slate-100 text-slate-600",
  },
};

const ESCAPE_RULE_LABELS: Record<string, string> = {
  SINGLE_EXON: "Single-Exon Transcript",
  LAST_EXON: "Last-Exon PTC",
  RULE_50_55_NT: "Within 50 nt of Last EJC",
  START_PROXIMAL: "Start-Proximal (<=150 nt)",
};

export function ConsequenceBadge({ value }: { value: string }) {
  const style = CONSEQUENCE_STYLES[value] ?? {
    label: value,
    className: "border-slate-200 bg-slate-100 text-slate-700",
  };
  return (
    <span
      className={`inline-flex items-center rounded-md border px-2 py-0.5 text-xs font-semibold ${style.className}`}
    >
      {style.label}
    </span>
  );
}

export function NmdBadge({ value }: { value: string }) {
  const style = NMD_STYLES[value] ?? {
    label: value,
    className: "border-slate-200 bg-slate-100 text-slate-700",
  };
  return (
    <span
      className={`inline-flex items-center rounded-md border px-2.5 py-0.5 text-xs font-semibold ${style.className}`}
    >
      {style.label}
    </span>
  );
}

export function EscapeRuleBadge({ rule }: { rule: string }) {
  const label = ESCAPE_RULE_LABELS[rule] ?? rule;
  return (
    <span className="inline-flex items-center rounded border border-emerald-200 bg-emerald-50/80 px-2 py-0.5 font-mono text-[11px] font-medium text-emerald-800">
      {label}
    </span>
  );
}

export function StructuredErrorAlert({
  error,
  title = "Validation Error",
}: {
  error: unknown;
  title?: string;
}) {
  if (!error) return null;

  const isApiErr = error instanceof VarScopeApiError;
  const code = isApiErr ? error.code : "UNEXPECTED_ERROR";
  const status = isApiErr ? error.status : null;
  const message =
    error instanceof Error ? error.message : "An unexpected error occurred.";
  const detailEntries = isApiErr
    ? Object.entries(error.details).filter(
        ([key, val]) => key !== "issues" && val !== undefined && val !== null,
      )
    : [];

  return (
    <div
      role="alert"
      className="rounded-xl border border-rose-200 bg-rose-50/70 p-4 text-rose-950"
    >
      <div className="flex items-start gap-3">
        <div className="mt-0.5 rounded-lg bg-rose-100 p-1.5 text-rose-700">
          {status === 422 ? (
            <AlertTriangle className="h-4 w-4" />
          ) : (
            <ShieldAlert className="h-4 w-4" />
          )}
        </div>
        <div className="min-w-0 flex-1 space-y-2">
          <div className="flex flex-wrap items-center gap-2">
            <span className="text-sm font-semibold text-rose-900">{title}</span>
            {status !== null && (
              <span className="rounded bg-rose-100 px-1.5 py-0.5 font-mono text-[11px] font-semibold text-rose-800">
                HTTP {status}
              </span>
            )}
            <span className="rounded border border-rose-200 bg-white px-2 py-0.5 font-mono text-[11px] font-semibold text-rose-800">
              {code}
            </span>
          </div>
          <p className="text-sm leading-relaxed text-rose-900">{message}</p>
          {detailEntries.length > 0 && (
            <dl className="flex flex-wrap gap-x-5 gap-y-1.5 rounded-lg border border-rose-200/80 bg-white/80 px-3 py-2 text-xs">
              {detailEntries.map(([key, val]) => (
                <div key={key} className="flex items-center gap-1.5">
                  <dt className="font-mono text-slate-500">{key}:</dt>
                  <dd className="font-mono font-semibold text-rose-900">
                    {typeof val === "object" ? JSON.stringify(val) : String(val)}
                  </dd>
                </div>
              ))}
            </dl>
          )}
        </div>
      </div>
    </div>
  );
}
