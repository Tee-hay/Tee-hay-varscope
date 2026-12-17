"""Shared pytest fixtures using isolated file-backed SQLite databases."""

from collections.abc import Generator
from pathlib import Path

import pytest
from fastapi.testclient import TestClient
from sqlalchemy import Engine
from sqlalchemy.orm import Session

from app.db.session import create_database_engine, create_session_factory, init_db
from app.main import create_app


@pytest.fixture()
def sqlite_db_url(tmp_path: Path) -> str:
    """Return a fresh file-backed SQLite URL so WAL mode and pragmas can be verified."""
    db_file = tmp_path / "test_varscope.db"
    return f"sqlite:///{db_file}"


@pytest.fixture()
def db_engine(sqlite_db_url: str) -> Generator[Engine, None, None]:
    """Create and initialize an isolated SQLite engine for each test."""
    test_engine = create_database_engine(sqlite_db_url)
    init_db(test_engine)
    try:
        yield test_engine
    finally:
        test_engine.dispose()


@pytest.fixture()
def db_session(db_engine: Engine) -> Generator[Session, None, None]:
    """Yield a clean SQLAlchemy session bound to the isolated test engine."""
    session_factory = create_session_factory(db_engine)
    session = session_factory()
    try:
        yield session
    finally:
        session.close()


@pytest.fixture()
def client(sqlite_db_url: str) -> Generator[TestClient, None, None]:
    """Yield a FastAPI TestClient wired to a fresh file-backed SQLite database."""
    app = create_app(database_url=sqlite_db_url)
    with TestClient(app) as test_client:
        yield test_client
