"""Top-level /api/v1 router."""

from fastapi import APIRouter

from app.api.routes import analyses, health, transcripts

api_router = APIRouter(prefix="/api/v1")
api_router.include_router(health.router)
api_router.include_router(transcripts.router)
api_router.include_router(analyses.router)
