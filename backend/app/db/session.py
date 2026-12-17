"""SQLite engine configuration (WAL mode, foreign keys ON) and session helpers."""

from collections.abc import Generator
from pathlib import Path
from typing import Any

from sqlalchemy import Engine, create_engine, event, text
from sqlalchemy.engine import make_url
from sqlalchemy.orm import Session, sessionmaker

from app.config import get_settings
from app.db.base import Base


def _configure_sqlite_pragmas(dbapi_connection: Any, _connection_record: Any) -> None:
    """Enforce foreign keys and WAL journal mode on every SQLite connection."""
    cursor = dbapi_connection.cursor()
    try:
        cursor.execute("PRAGMA foreign_keys = ON")
        cursor.execute("PRAGMA journal_mode = WAL")
        cursor.execute("PRAGMA synchronous = NORMAL")
    finally:
        cursor.close()


def create_database_engine(database_url: str) -> Engine:
    """Build a SQLAlchemy engine configured for local-first SQLite usage."""
    url = make_url(database_url)
    connect_args: dict[str, Any] = {}

    if url.get_backend_name() == "sqlite":
        connect_args["check_same_thread"] = False
        if url.database and url.database != ":memory:":
            Path(url.database).parent.mkdir(parents=True, exist_ok=True)

    engine = create_engine(
        database_url,
        connect_args=connect_args,
        future=True,
    )

    if url.get_backend_name() == "sqlite":
        event.listen(engine, "connect", _configure_sqlite_pragmas)

    return engine


def create_session_factory(engine: Engine) -> sessionmaker[Session]:
    """Create a SQLAlchemy 2.x session factory bound to the given engine."""
    return sessionmaker(bind=engine, autoflush=False, autocommit=False, expire_on_commit=False)


def init_db(engine: Engine) -> None:
    """Create all tables defined on Base metadata."""
    # Import ORM models so their tables are registered on Base.metadata.
    import app.db.models  # noqa: F401

    Base.metadata.create_all(bind=engine)


def inspect_sqlite_status(session: Session) -> dict[str, Any]:
    """Query live SQLite connectivity, journal_mode, and foreign_keys pragma status."""
    journal_mode = str(session.execute(text("PRAGMA journal_mode")).scalar_one()).lower()
    foreign_keys_flag = int(session.execute(text("PRAGMA foreign_keys")).scalar_one())
    return {
        "connected": True,
        "journal_mode": journal_mode,
        "foreign_keys": foreign_keys_flag == 1,
    }


_default_settings = get_settings()
engine = create_database_engine(_default_settings.database_url)
SessionLocal = create_session_factory(engine)


def get_db() -> Generator[Session, None, None]:
    """FastAPI dependency yielding a scoped database session."""
    db = SessionLocal()
    try:
        yield db
    finally:
        db.close()
