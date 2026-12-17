"""Service-level domain exceptions mapped to HTTP 404 and 409 responses."""

from typing import Any


class ServiceError(Exception):
    """Base exception for service-layer lookup and conflict errors."""

    def __init__(
        self,
        message: str,
        *,
        code: str,
        details: dict[str, Any] | None = None,
    ) -> None:
        super().__init__(message)
        self.message = message
        self.code = code
        self.details: dict[str, Any] = details or {}


class ResourceNotFoundError(ServiceError):
    """Raised when a requested transcript or saved analysis does not exist."""

    def __init__(self, message: str, *, details: dict[str, Any] | None = None) -> None:
        super().__init__(message, code="NOT_FOUND", details=details)


class DuplicateResourceError(ServiceError):
    """Raised when attempting to create a resource with a conflicting unique key."""

    def __init__(self, message: str, *, details: dict[str, Any] | None = None) -> None:
        super().__init__(message, code="CONFLICT", details=details)
