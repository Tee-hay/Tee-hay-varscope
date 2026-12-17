"""Structured API error response schemas."""

from typing import Any

from pydantic import BaseModel, Field


class ErrorResponse(BaseModel):
    """Consistent structured error payload for 4xx domain and validation failures."""

    code: str = Field(description="Machine-readable domain error code.")
    message: str = Field(description="Human-readable explanation of the error.")
    details: dict[str, Any] = Field(
        default_factory=dict,
        description="Optional structured diagnostic fields (positions, expected/supplied bases).",
    )
