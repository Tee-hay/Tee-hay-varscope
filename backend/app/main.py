"""FastAPI application factory for the VarScope backend."""

from collections.abc import AsyncIterator, Generator
from contextlib import asynccontextmanager

from fastapi import FastAPI
from fastapi.middleware.cors import CORSMiddleware
from sqlalchemy.orm import Session

from app.api.router import api_router
from app.api.routes.health import router as health_router
from app.config import Settings, get_settings
from app.db.session import (
    create_database_engine,
    create_session_factory,
    get_db,
    init_db,
)
from app.db.session import engine as default_engine


def create_app(
    *,
    database_url: str | None = None,
    settings: Settings | None = None,
) -> FastAPI:
    """Create and configure the VarScope FastAPI application."""
    app_settings = settings or get_settings()

    if database_url is not None:
        app_engine = create_database_engine(database_url)
        session_factory = create_session_factory(app_engine)
    else:
        app_engine = default_engine
        session_factory = None

    @asynccontextmanager
    async def lifespan(_app: FastAPI) -> AsyncIterator[None]:
        init_db(app_engine)
        yield
        if database_url is not None:
            app_engine.dispose()

    app = FastAPI(
        title=app_settings.app_name,
        version=app_settings.engine_version,
        description=(
            "Local-first bioinformatics workbench API for HGVS c. parsing, "
            "transcript translation simulation, frameshift/PTC detection, and NMD prediction."
        ),
        lifespan=lifespan,
    )

    app.add_middleware(
        CORSMiddleware,
        allow_origins=app_settings.cors_origin_list,
        allow_credentials=True,
        allow_methods=["*"],
        allow_headers=["*"],
    )

    if session_factory is not None:
        def _override_get_db() -> Generator[Session, None, None]:
            db = session_factory()
            try:
                yield db
            finally:
                db.close()

        app.dependency_overrides[get_db] = _override_get_db

    if settings is not None:
        app.dependency_overrides[get_settings] = lambda: app_settings

    # Expose GET /health at root and under /api/v1/health.
    app.include_router(health_router)
    app.include_router(api_router)

    return app


app = create_app()
