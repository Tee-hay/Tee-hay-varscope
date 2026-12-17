"""CLI script to initialize the local SQLite database and seed synthetic transcripts.

Usage:
    python seed.py
    python seed.py --reset
"""

import argparse

from app.db.seed import seed_database
from app.db.session import SessionLocal, engine, init_db


def parse_args() -> argparse.Namespace:
    """Parse CLI arguments for the seed script."""
    parser = argparse.ArgumentParser(
        description="Seed VarScope SQLite database with deterministic synthetic transcripts."
    )
    parser.add_argument(
        "--reset",
        action="store_true",
        help="Delete all existing transcripts (and cascaded exons/analyses) before re-seeding.",
    )
    return parser.parse_args()


def main() -> None:
    """Initialize schema and run idempotent synthetic seeding."""
    args = parse_args()
    init_db(engine)
    with SessionLocal() as session:
        summary = seed_database(session, reset=args.reset)
    print(
        "VarScope seed complete: "
        f"created={summary['created']}, "
        f"skipped={summary['skipped']}, "
        f"deleted={summary['deleted']}, "
        f"total={summary['total']}"
    )


if __name__ == "__main__":
    main()
