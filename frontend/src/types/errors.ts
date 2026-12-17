export interface ApiErrorPayload {
  code: string;
  message: string;
  details: Record<string, unknown>;
}

export class VarScopeApiError extends Error {
  public readonly status: number;
  public readonly code: string;
  public readonly details: Record<string, unknown>;

  constructor(
    status: number,
    code: string,
    message: string,
    details: Record<string, unknown> = {},
  ) {
    super(message);
    this.name = "VarScopeApiError";
    this.status = status;
    this.code = code;
    this.details = details;
  }
}
