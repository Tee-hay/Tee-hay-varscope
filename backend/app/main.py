"""FastAPI application factory for the VarScope backend."""

from collections.abc import AsyncIterator, Generator
from contextlib import asynccontextmanager

from fastapi import FastAPI, Request, status
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import JSONResponse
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
from app.db.validators import TranscriptValidationError
from app.engine.types import (
    HGVSParseError,
    HGVSValidationError,
    OutOfBoundsError,
    ReferenceMismatchError,
)
from app.schemas.errors import ErrorResponse
from app.services.exceptions import DuplicateResourceError, ResourceNotFoundError


def _register_exception_handlers(app: FastAPI) -> None:
    """Register global JSON error handlers for domain, validation, 404, and 409 exceptions."""

    def _hgvs_error_response(_request: Request, exc: HGVSValidationError) -> JSONResponse:
        payload = ErrorResponse(code=exc.code, message=exc.message, details=exc.details)
        return JSONResponse(
            status_code=status.HTTP_422_UNPROCESSABLE_CONTENT,
            content=payload.model_dump(),
        )

    app.add_exception_handler(HGVSParseError, _hgvs_error_response)
    app.add_exception_handler(OutOfBoundsError, _hgvs_error_response)
    app.add_exception_handler(ReferenceMismatchError, _hgvs_error_response)
    app.add_exception_handler(HGVSValidationError, _hgvs_error_response)

    @app.exception_handler(TranscriptValidationError)
    def _transcript_validation_handler(
        _request: Request,
        exc: TranscriptValidationError,
    ) -> JSONResponse:
        payload = ErrorResponse(
            code="TRANSCRIPT_VALIDATION_ERROR",
            message=str(exc),
            details={},
        )
        return JSONResponse(
            status_code=status.HTTP_422_UNPROCESSABLE_CONTENT,
            content=payload.model_dump(),
        )

    @app.exception_handler(ResourceNotFoundError)
    def _not_found_handler(_request: Request, exc: ResourceNotFoundError) -> JSONResponse:
        payload = ErrorResponse(code=exc.code, message=exc.message, details=exc.details)
        return JSONResponse(
            status_code=status.HTTP_404_NOT_FOUND,
            content=payload.model_dump(),
        )

    @app.exception_handler(DuplicateResourceError)
    def _conflict_handler(_request: Request, exc: DuplicateResourceError) -> JSONResponse:
        payload = ErrorResponse(code=exc.code, message=exc.message, details=exc.details)
        return JSONResponse(
            status_code=status.HTTP_409_CONFLICT,
            content=payload.model_dump(),
        )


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

    _register_exception_handlers(app)

    # Expose GET /health at root and all v1 routes under /api/v1.
    app.include_router(health_router)
    app.include_router(api_router)

    return app


app = create_app()
