"""Service health and SQLite pragma status endpoints."""

from fastapi import APIRouter, Depends
from pydantic import BaseModel
from sqlalchemy.orm import Session

from app.config import Settings, get_settings
from app.db.session import get_db, inspect_sqlite_status

router = APIRouter(tags=["health"])


class DatabaseHealthStatus(BaseModel):
    """Live SQLite connection and pragma verification status."""

    connected: bool
    journal_mode: str
    foreign_keys: bool


class HealthResponse(BaseModel):
    """Top-level health response returned by GET /health."""

    status: str
    service: str
    engine_version: str
    database: DatabaseHealthStatus


@router.get("/health", response_model=HealthResponse, summary="Service and SQLite health check")
def health_check(
    db: Session = Depends(get_db),
    settings: Settings = Depends(get_settings),
) -> HealthResponse:
    """Verify service liveness along with SQLite WAL mode and foreign key enforcement."""
    db_status = inspect_sqlite_status(db)
    return HealthResponse(
        status="ok",
        service=settings.app_name,
        engine_version=settings.engine_version,
        database=DatabaseHealthStatus(**db_status),
    )
