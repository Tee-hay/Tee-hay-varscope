import type {
  AnalysisFilterParams,
  AnalyzeVariantRequest,
  HealthResponse,
  SavedAnalysisDetail,
  SavedAnalysisSummary,
  VariantAnalysisResponse,
} from "../types/analysis";
import { VarScopeApiError } from "../types/errors";
import type {
  TranscriptCreate,
  TranscriptDetail,
  TranscriptSummary,
} from "../types/transcript";

const API_BASE = "/api/v1";

interface FastApiValidationIssue {
  loc?: Array<string | number>;
  msg?: string;
  type?: string;
}

async function parseErrorResponse(response: Response): Promise<VarScopeApiError> {
  const status = response.status;
  try {
    const body = (await response.json()) as Record<string, unknown>;

    // Domain error format returned by VarScope exception handlers.
    if (typeof body.code === "string" && typeof body.message === "string") {
      const details =
        body.details && typeof body.details === "object"
          ? (body.details as Record<string, unknown>)
          : {};
      return new VarScopeApiError(status, body.code, body.message, details);
    }

    // Fallback for standard FastAPI/Pydantic request validation arrays.
    if (Array.isArray(body.detail)) {
      const issues = body.detail as FastApiValidationIssue[];
      const formatted = issues
        .map((issue) => {
          const field = issue.loc ? issue.loc.join(".") : "request";
          return `${field}: ${issue.msg ?? "invalid value"}`;
        })
        .join("; ");
      return new VarScopeApiError(
        status,
        "REQUEST_VALIDATION_ERROR",
        formatted || "Request payload failed validation.",
        { issues },
      );
    }

    if (typeof body.detail === "string") {
      return new VarScopeApiError(status, "API_ERROR", body.detail, {});
    }
  } catch {
    // Non-JSON response body.
  }

  return new VarScopeApiError(
    status,
    "HTTP_ERROR",
    `Request failed with HTTP ${status} (${response.statusText || "Error"}).`,
    {},
  );
}

async function requestJson<T>(url: string, init?: RequestInit): Promise<T> {
  const headers: Record<string, string> = {
    Accept: "application/json",
  };
  if (init?.body !== undefined) {
    headers["Content-Type"] = "application/json";
  }

  const response = await fetch(url, {
    ...init,
    headers: {
      ...headers,
      ...(init?.headers as Record<string, string> | undefined),
    },
  });

  if (!response.ok) {
    throw await parseErrorResponse(response);
  }

  if (response.status === 204) {
    return undefined as T;
  }

  return (await response.json()) as T;
}

export function fetchHealth(): Promise<HealthResponse> {
  return requestJson<HealthResponse>("/health");
}

export function listTranscripts(): Promise<TranscriptSummary[]> {
  return requestJson<TranscriptSummary[]>(`${API_BASE}/transcripts`);
}

export function getTranscript(accession: string): Promise<TranscriptDetail> {
  return requestJson<TranscriptDetail>(
    `${API_BASE}/transcripts/${encodeURIComponent(accession)}`,
  );
}

export function createTranscript(payload: TranscriptCreate): Promise<TranscriptDetail> {
  return requestJson<TranscriptDetail>(`${API_BASE}/transcripts`, {
    method: "POST",
    body: JSON.stringify(payload),
  });
}

export function analyzeVariant(
  payload: AnalyzeVariantRequest,
): Promise<VariantAnalysisResponse> {
  return requestJson<VariantAnalysisResponse>(`${API_BASE}/analyze`, {
    method: "POST",
    body: JSON.stringify(payload),
  });
}

export function listAnalyses(
  filters: AnalysisFilterParams = {},
): Promise<SavedAnalysisSummary[]> {
  const params = new URLSearchParams();
  if (filters.transcript_accession) {
    params.set("transcript_accession", filters.transcript_accession);
  }
  if (filters.consequence) {
    params.set("consequence", filters.consequence);
  }
  if (filters.nmd_prediction) {
    params.set("nmd_prediction", filters.nmd_prediction);
  }
  const query = params.toString();
  return requestJson<SavedAnalysisSummary[]>(
    `${API_BASE}/analyses${query ? `?${query}` : ""}`,
  );
}

export function getAnalysis(analysisId: number): Promise<SavedAnalysisDetail> {
  return requestJson<SavedAnalysisDetail>(`${API_BASE}/analyses/${analysisId}`);
}

export function deleteAnalysis(analysisId: number): Promise<void> {
  return requestJson<void>(`${API_BASE}/analyses/${analysisId}`, {
    method: "DELETE",
  });
}
