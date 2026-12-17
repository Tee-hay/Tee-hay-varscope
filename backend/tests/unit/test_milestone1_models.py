"""Milestone 1 tests: /health, SQLite pragmas, ORM constraints, validation, and seeding."""

import pytest
from fastapi.testclient import TestClient
from sqlalchemy import Engine, delete, inspect, select, text
from sqlalchemy.exc import IntegrityError
from sqlalchemy.orm import Session

from app.db.models import Exon, Transcript, VariantAnalysis
from app.db.seed import seed_database
from app.db.session import inspect_sqlite_status
from app.db.validators import TranscriptValidationError

VALID_CDS_18 = "ATGGCTCGTAACGACTAA"  # 6 codons: ATG GCT CGT AAC GAC TAA


def _make_valid_transcript(
    accession: str = "SYN_TEST.1",
    cds_sequence: str = VALID_CDS_18,
    exon_ranges: list[tuple[int, int]] | None = None,
) -> Transcript:
    """Construct a valid Transcript + Exon graph for testing."""
    ranges = exon_ranges or [(1, 9), (10, len(cds_sequence))]
    return Transcript(
        accession=accession,
        gene_symbol="SYNTEST",
        description="Unit test synthetic transcript.",
        source="synthetic",
        cds_sequence=cds_sequence,
        cds_length=len(cds_sequence),
        exon_count=len(ranges),
        exons=[
            Exon(exon_number=idx, cds_start=start, cds_end=end)
            for idx, (start, end) in enumerate(ranges, start=1)
        ],
    )


def _make_sample_analysis(transcript_id: int) -> VariantAnalysis:
    """Construct a valid VariantAnalysis row for persistence and cascade tests."""
    return VariantAnalysis(
        transcript_id=transcript_id,
        hgvs_c_input="c.10A>T",
        hgvs_c_normalized="c.10A>T",
        variant_type="substitution",
        consequence_class="missense",
        hgvs_p_three_letter="p.Asn4Tyr",
        hgvs_p_one_letter="p.N4Y",
        is_frameshift=False,
        has_ptc=False,
        ptc_codon_index=None,
        ptc_cds_position=None,
        nmd_prediction="NOT_APPLICABLE",
        nmd_distance_to_last_ejc_nt=None,
        nmd_rationale="No premature termination codon detected.",
        result_payload={
            "parsed": {"type": "substitution", "pos": 10, "ref": "A", "alt": "T"},
            "nmd": {"escape_rules_triggered": []},
        },
        engine_version="0.1.0",
    )


class TestHealthAndSqlitePragmas:
    """Verify GET /health and live SQLite WAL/FK enforcement."""

    def test_health_endpoint_root_and_v1(self, client: TestClient) -> None:
        for path in ("/health", "/api/v1/health"):
            response = client.get(path)
            assert response.status_code == 200
            payload = response.json()
            assert payload["status"] == "ok"
            assert payload["engine_version"] == "0.1.0"
            assert payload["database"]["connected"] is True
            assert payload["database"]["journal_mode"] == "wal"
            assert payload["database"]["foreign_keys"] is True

    def test_sqlite_pragmas_enabled_directly(self, db_session: Session) -> None:
        status = inspect_sqlite_status(db_session)
        assert status["connected"] is True
        assert status["journal_mode"] == "wal"
        assert status["foreign_keys"] is True


class TestSchemaConstraintsAndCascades:
    """Verify indexes, unique/check constraints, foreign keys, and JSON persistence."""

    def test_expected_tables_and_indexes_exist(self, db_engine: Engine) -> None:
        inspector = inspect(db_engine)
        tables = set(inspector.get_table_names())
        assert {"transcripts", "exons", "variant_analyses"}.issubset(tables)

        transcript_indexes = {idx["name"] for idx in inspector.get_indexes("transcripts")}
        exon_indexes = {idx["name"] for idx in inspector.get_indexes("exons")}
        analysis_indexes = {idx["name"] for idx in inspector.get_indexes("variant_analyses")}

        assert "ix_transcripts_accession" in transcript_indexes
        assert "ix_transcripts_gene_symbol" in transcript_indexes
        assert "ix_exons_transcript_id" in exon_indexes
        assert "ix_variant_analyses_transcript_id" in analysis_indexes
        assert "ix_variant_analyses_hgvs_c_normalized" in analysis_indexes
        assert "ix_variant_analyses_consequence_class" in analysis_indexes
        assert "ix_variant_analyses_nmd_prediction" in analysis_indexes
        assert "ix_variant_analyses_transcript_created" in analysis_indexes

    def test_unique_accession_constraint(self, db_session: Session) -> None:
        db_session.add(_make_valid_transcript("SYN_DUP.1"))
        db_session.commit()

        db_session.add(_make_valid_transcript("SYN_DUP.1"))
        with pytest.raises(IntegrityError):
            db_session.commit()
        db_session.rollback()

    def test_unique_exon_number_per_transcript(self, db_session: Session) -> None:
        transcript = _make_valid_transcript("SYN_EXON_UQ.1")
        db_session.add(transcript)
        db_session.commit()

        duplicate_exon = Exon(
            transcript_id=transcript.id,
            exon_number=1,
            cds_start=1,
            cds_end=9,
        )
        db_session.add(duplicate_exon)
        with pytest.raises(IntegrityError):
            db_session.flush()
        db_session.rollback()

    def test_exon_check_constraints(self, db_session: Session) -> None:
        transcript = _make_valid_transcript("SYN_EXON_CK.1")
        db_session.add(transcript)
        db_session.commit()

        # cds_end < cds_start violates SQLite CHECK constraint.
        bad_exon = Exon(
            transcript_id=transcript.id,
            exon_number=3,
            cds_start=15,
            cds_end=10,
        )
        db_session.add(bad_exon)
        with pytest.raises(IntegrityError):
            db_session.flush()
        db_session.rollback()

        # Partially supplied genomic coordinates violate paired CHECK constraint.
        partial_genomic_exon = Exon(
            transcript_id=transcript.id,
            exon_number=3,
            cds_start=19,
            cds_end=21,
            genomic_start=1000,
            genomic_end=None,
        )
        db_session.add(partial_genomic_exon)
        with pytest.raises(IntegrityError):
            db_session.flush()
        db_session.rollback()

    def test_foreign_key_enforcement_rejects_orphan_rows(self, db_session: Session) -> None:
        orphan_exon = Exon(
            transcript_id=999999,
            exon_number=1,
            cds_start=1,
            cds_end=18,
        )
        db_session.add(orphan_exon)
        with pytest.raises(IntegrityError):
            db_session.flush()
        db_session.rollback()

        orphan_analysis = _make_sample_analysis(transcript_id=999999)
        db_session.add(orphan_analysis)
        with pytest.raises(IntegrityError):
            db_session.flush()
        db_session.rollback()

    def test_variant_analysis_persistence_and_cascade_delete(self, db_session: Session) -> None:
        transcript = _make_valid_transcript("SYN_CASCADE.1")
        db_session.add(transcript)
        db_session.commit()

        analysis = _make_sample_analysis(transcript.id)
        db_session.add(analysis)
        db_session.commit()

        stored = db_session.get(VariantAnalysis, analysis.id)
        assert stored is not None
        assert stored.result_payload["parsed"]["pos"] == 10
        assert stored.nmd_prediction == "NOT_APPLICABLE"

        # Verify SQL-level ON DELETE CASCADE removes exons and analyses.
        db_session.execute(delete(Transcript).where(Transcript.id == transcript.id))
        db_session.commit()

        assert db_session.scalars(select(Exon)).all() == []
        assert db_session.scalars(select(VariantAnalysis)).all() == []

    def test_variant_analysis_enum_check_constraints(self, db_session: Session) -> None:
        transcript = _make_valid_transcript("SYN_ENUM_CK.1")
        db_session.add(transcript)
        db_session.commit()

        bad_analysis = _make_sample_analysis(transcript.id)
        bad_analysis.nmd_prediction = "INVALID_NMD_STATE"
        db_session.add(bad_analysis)
        with pytest.raises(IntegrityError):
            db_session.flush()
        db_session.rollback()

    def test_transcript_sql_check_constraints(self, db_session: Session) -> None:
        with pytest.raises(IntegrityError):
            db_session.execute(
                text(
                    "INSERT INTO transcripts "
                    "(accession, gene_symbol, description, source, cds_sequence, "
                    "cds_length, exon_count, created_at, updated_at) "
                    "VALUES ('BAD_LEN', 'BAD', '', 'synthetic', 'ATGGCTTA', 8, 1, "
                    "CURRENT_TIMESTAMP, CURRENT_TIMESTAMP)"
                )
            )
        db_session.rollback()


class TestCdsAndExonContiguityValidation:
    """Verify biological validation for CDS sequences and contiguous exon partitions."""

    @pytest.mark.parametrize(
        ("bad_cds", "expected_error"),
        [
            ("atggctcgtaacgactaa", "uppercase"),
            ("ATGGCTCGTAACGACTAU", "invalid bases"),
            ("GTGGCTCGTAACGACTAA", "start with ATG"),
            ("ATGGCTCGTAACGACGCT", "end with a stop codon"),
            ("ATGGCTTAAGACGACTAA", "internal stop codon"),
        ],
    )
    def test_invalid_cds_sequences_rejected_on_commit(
        self,
        db_session: Session,
        bad_cds: str,
        expected_error: str,
    ) -> None:
        transcript = _make_valid_transcript(
            accession=f"SYN_BAD_CDS_{abs(hash(bad_cds)) % 10000}",
            cds_sequence=bad_cds,
            exon_ranges=[(1, len(bad_cds))],
        )
        db_session.add(transcript)
        with pytest.raises(TranscriptValidationError, match=expected_error):
            db_session.commit()
        db_session.rollback()

    def test_exon_gap_rejected(self, db_session: Session) -> None:
        transcript = _make_valid_transcript(
            accession="SYN_GAP.1",
            exon_ranges=[(1, 8), (10, 18)],
        )
        db_session.add(transcript)
        with pytest.raises(TranscriptValidationError, match="must start at CDS position 9"):
            db_session.commit()
        db_session.rollback()

    def test_exon_overlap_rejected(self, db_session: Session) -> None:
        transcript = _make_valid_transcript(
            accession="SYN_OVERLAP.1",
            exon_ranges=[(1, 10), (10, 18)],
        )
        db_session.add(transcript)
        with pytest.raises(TranscriptValidationError, match="must start at CDS position 11"):
            db_session.commit()
        db_session.rollback()

    def test_exon_not_covering_full_cds_length_rejected(self, db_session: Session) -> None:
        transcript = _make_valid_transcript(
            accession="SYN_SHORT_EXON.1",
            exon_ranges=[(1, 9), (10, 15)],
        )
        db_session.add(transcript)
        with pytest.raises(TranscriptValidationError, match="expected cds_length 18"):
            db_session.commit()
        db_session.rollback()

    def test_exon_count_mismatch_rejected(self, db_session: Session) -> None:
        transcript = _make_valid_transcript(
            accession="SYN_COUNT_MISMATCH.1",
            exon_ranges=[(1, 9), (10, 18)],
        )
        transcript.exon_count = 3
        db_session.add(transcript)
        with pytest.raises(TranscriptValidationError, match="Exon count mismatch"):
            db_session.commit()
        db_session.rollback()

    def test_non_sequential_exon_numbers_rejected(self, db_session: Session) -> None:
        transcript = Transcript(
            accession="SYN_NONSEQ.1",
            gene_symbol="SYNTEST",
            description="Non-sequential exon numbers.",
            source="synthetic",
            cds_sequence=VALID_CDS_18,
            cds_length=len(VALID_CDS_18),
            exon_count=2,
            exons=[
                Exon(exon_number=1, cds_start=1, cds_end=9),
                Exon(exon_number=3, cds_start=10, cds_end=18),
            ],
        )
        db_session.add(transcript)
        with pytest.raises(TranscriptValidationError, match="Exon numbers must be sequential"):
            db_session.commit()
        db_session.rollback()

    def test_deleting_exon_breaks_contiguity_on_commit(self, db_session: Session) -> None:
        transcript = _make_valid_transcript("SYN_DEL_EXON.1")
        db_session.add(transcript)
        db_session.commit()

        second_exon = db_session.scalars(
            select(Exon).where(Exon.transcript_id == transcript.id, Exon.exon_number == 2)
        ).one()
        db_session.delete(second_exon)
        with pytest.raises(TranscriptValidationError, match="Exon count mismatch"):
            db_session.commit()
        db_session.rollback()


class TestSyntheticSeeding:
    """Verify seed idempotency, --reset behavior, and biological properties of seeded data."""

    def test_seed_is_idempotent_and_resettable(self, db_session: Session) -> None:
        first_run = seed_database(db_session)
        assert first_run == {"deleted": 0, "created": 4, "skipped": 0, "total": 4}

        second_run = seed_database(db_session)
        assert second_run == {"deleted": 0, "created": 0, "skipped": 4, "total": 4}

        # Attach an analysis to verify reset cleanly cascades and restores all 4 transcripts.
        first_transcript = db_session.scalars(
            select(Transcript).order_by(Transcript.id)
        ).first()
        assert first_transcript is not None
        db_session.add(_make_sample_analysis(first_transcript.id))
        db_session.commit()

        reset_run = seed_database(db_session, reset=True)
        assert reset_run == {"deleted": 4, "created": 4, "skipped": 0, "total": 4}
        assert db_session.scalars(select(VariantAnalysis)).all() == []

    def test_seeded_transcripts_cover_all_required_scenarios(self, db_session: Session) -> None:
        seed_database(db_session)
        transcripts = {
            t.accession: t
            for t in db_session.scalars(select(Transcript).order_by(Transcript.accession)).all()
        }
        assert set(transcripts.keys()) == {
            "SYN_NMD_ZONES.1",
            "SYN_SINGLE_EXON.1",
            "SYN_REPEAT_NORM.1",
            "SYN_SHORT_ORF.1",
        }

        for transcript in transcripts.values():
            transcript.validate_integrity()
            assert transcript.source == "synthetic"

        # 1. Multi-exon NMD zones transcript: 4 exons, 600 nt, last EJC at 480 nt.
        nmd_tx = transcripts["SYN_NMD_ZONES.1"]
        assert nmd_tx.exon_count == 4
        assert nmd_tx.cds_length == 600
        assert nmd_tx.exons[-2].cds_end == 480  # Last exon-exon junction J_ref
        assert nmd_tx.exons[-1].cds_start == 481

        # 2. Single-exon escape transcript.
        single_tx = transcripts["SYN_SINGLE_EXON.1"]
        assert single_tx.exon_count == 1
        assert single_tx.cds_length == 300

        # 3. Repeat-rich transcript for 3'-rule normalization.
        repeat_tx = transcripts["SYN_REPEAT_NORM.1"]
        assert repeat_tx.exon_count == 3
        assert "AAAAAAAAA" in repeat_tx.cds_sequence
        assert "CCCCCC" in repeat_tx.cds_sequence
        assert "GGGGGG" in repeat_tx.cds_sequence
        assert "CAGCAGCAGCAG" in repeat_tx.cds_sequence
        assert "ACACACACACAC" in repeat_tx.cds_sequence

        # 4. Compact multi-exon canonical ORF.
        short_tx = transcripts["SYN_SHORT_ORF.1"]
        assert short_tx.exon_count == 2
        assert short_tx.cds_length == 180
