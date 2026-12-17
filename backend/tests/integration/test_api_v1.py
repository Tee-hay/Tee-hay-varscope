"""End-to-end integration tests for VarScope FastAPI /api/v1 endpoints."""

from collections.abc import Generator

import pytest
from fastapi.testclient import TestClient

from app.db.seed import seed_database
from app.db.session import create_database_engine, create_session_factory, init_db
from app.main import create_app


@pytest.fixture()
def seeded_client(sqlite_db_url: str) -> Generator[TestClient, None, None]:
    """Provide a TestClient backed by an isolated SQLite DB seeded with 4 synthetic transcripts."""
    engine = create_database_engine(sqlite_db_url)
    init_db(engine)
    session_factory = create_session_factory(engine)
    with session_factory() as session:
        seed_database(session)
    engine.dispose()

    app = create_app(database_url=sqlite_db_url)
    with TestClient(app) as client:
        yield client


class TestTranscriptsEndpoints:
    """Verify GET/POST /api/v1/transcripts listing, detail, creation, 404, 409, and 422."""

    def test_list_seeded_transcripts_and_fetch_detail_by_accession(
        self,
        seeded_client: TestClient,
    ) -> None:
        list_resp = seeded_client.get("/api/v1/transcripts")
        assert list_resp.status_code == 200
        items = list_resp.json()
        assert len(items) == 4
        accessions = [item["accession"] for item in items]
        assert accessions == [
            "SYN_NMD_ZONES.1",
            "SYN_REPEAT_NORM.1",
            "SYN_SHORT_ORF.1",
            "SYN_SINGLE_EXON.1",
        ]
        for item in items:
            assert {"accession", "gene_symbol", "cds_length", "exon_count", "description"} <= set(
                item.keys()
            )
            assert "cds_sequence" not in item

        detail_resp = seeded_client.get("/api/v1/transcripts/SYN_NMD_ZONES.1")
        assert detail_resp.status_code == 200
        detail = detail_resp.json()
        assert detail["accession"] == "SYN_NMD_ZONES.1"
        assert detail["gene_symbol"] == "SYNNMD"
        assert detail["cds_length"] == 600
        assert detail["exon_count"] == 4
        assert len(detail["cds_sequence"]) == 600
        assert [exon["exon_number"] for exon in detail["exons"]] == [1, 2, 3, 4]
        assert detail["exons"][0]["cds_start"] == 1
        assert detail["exons"][-1]["cds_end"] == 600

    def test_get_missing_transcript_returns_structured_404(
        self,
        seeded_client: TestClient,
    ) -> None:
        resp = seeded_client.get("/api/v1/transcripts/DOES_NOT_EXIST.1")
        assert resp.status_code == 404
        body = resp.json()
        assert body["code"] == "NOT_FOUND"
        assert "DOES_NOT_EXIST.1" in body["message"]

    def test_create_custom_transcript_and_reject_duplicate_or_invalid(
        self,
        seeded_client: TestClient,
    ) -> None:
        valid_payload = {
            "accession": "SYN_CUSTOM_API.1",
            "gene_symbol": "SYNCUST",
            "description": "Custom synthetic transcript created via API.",
            "source": "synthetic",
            "cds_sequence": "ATGGCTCGTAACGACTAA",
            "exons": [
                {"exon_number": 1, "cds_start": 1, "cds_end": 9},
                {"exon_number": 2, "cds_start": 10, "cds_end": 18},
            ],
        }

        create_resp = seeded_client.post("/api/v1/transcripts", json=valid_payload)
        assert create_resp.status_code == 201
        created = create_resp.json()
        assert created["accession"] == "SYN_CUSTOM_API.1"
        assert created["cds_length"] == 18
        assert created["exon_count"] == 2
        assert len(created["exons"]) == 2

        # Duplicate accession must return HTTP 409 Conflict.
        dup_resp = seeded_client.post("/api/v1/transcripts", json=valid_payload)
        assert dup_resp.status_code == 409
        dup_body = dup_resp.json()
        assert dup_body["code"] == "CONFLICT"
        assert "SYN_CUSTOM_API.1" in dup_body["message"]

        # Gapped exons must return HTTP 422 with structured validation error.
        invalid_exons_payload = {
            **valid_payload,
            "accession": "SYN_BAD_EXONS.1",
            "exons": [
                {"exon_number": 1, "cds_start": 1, "cds_end": 8},
                {"exon_number": 2, "cds_start": 10, "cds_end": 18},
            ],
        }
        bad_exons_resp = seeded_client.post("/api/v1/transcripts", json=invalid_exons_payload)
        assert bad_exons_resp.status_code == 422
        bad_exons_body = bad_exons_resp.json()
        assert bad_exons_body["code"] == "TRANSCRIPT_VALIDATION_ERROR"
        assert "CDS position 9" in bad_exons_body["message"]

        # Invalid CDS (missing ATG start codon) must return HTTP 422.
        invalid_cds_payload = {
            **valid_payload,
            "accession": "SYN_BAD_CDS.1",
            "cds_sequence": "GTGGCTCGTAACGACTAA",
        }
        bad_cds_resp = seeded_client.post("/api/v1/transcripts", json=invalid_cds_payload)
        assert bad_cds_resp.status_code == 422
        assert bad_cds_resp.json()["code"] == "TRANSCRIPT_VALIDATION_ERROR"


class TestAnalyzeAndHistoryEndpoints:
    """Verify POST /api/v1/analyze, error handling, and /api/v1/analyses CRUD."""

    def test_analyze_core_biological_scenarios(self, seeded_client: TestClient) -> None:
        # 1. Missense variant on SYN_SHORT_ORF.1.
        missense_resp = seeded_client.post(
            "/api/v1/analyze",
            json={
                "transcript_accession": "SYN_SHORT_ORF.1",
                "hgvs_c": "c.43C>T",
                "save": True,
            },
        )
        assert missense_resp.status_code == 200
        missense = missense_resp.json()
        assert missense["saved"] is True
        assert isinstance(missense["analysis_id"], int)
        assert missense["translation"]["consequence_class"] == "missense"
        assert missense["translation"]["hgvs_p_three_letter"] == "p.Arg15Cys"
        assert missense["translation"]["hgvs_p_one_letter"] == "p.R15C"
        assert missense["nmd"]["prediction"] == "NOT_APPLICABLE"
        assert len(missense["reasoning_trace"]) >= 4

        # 2. 3'-shifted repeat deletion on SYN_REPEAT_NORM.1 (poly-A run 30..40).
        repeat_resp = seeded_client.post(
            "/api/v1/analyze",
            json={
                "transcript_accession": "SYN_REPEAT_NORM.1",
                "hgvs_c": "c.31delA",
                "save": True,
            },
        )
        assert repeat_resp.status_code == 200
        repeat_data = repeat_resp.json()
        assert repeat_data["edit"]["hgvs_c_input"] == "c.31delA"
        assert repeat_data["edit"]["hgvs_c_normalized"] == "c.40del"
        assert repeat_data["edit"]["was_shifted"] is True
        assert repeat_data["translation"]["is_frameshift"] is True

        # 3. Frameshift triggering NMD on SYN_NMD_ZONES.1 (upstream del shifts J_mut = 479).
        fs_nmd_resp = seeded_client.post(
            "/api/v1/analyze",
            json={
                "transcript_accession": "SYN_NMD_ZONES.1",
                "hgvs_c": "c.170del",
                "save": True,
            },
        )
        assert fs_nmd_resp.status_code == 200
        fs_nmd = fs_nmd_resp.json()
        assert fs_nmd["edit"]["hgvs_c_normalized"] == "c.171del"
        assert fs_nmd["translation"]["consequence_class"] == "frameshift"
        assert fs_nmd["translation"]["is_frameshift"] is True
        assert fs_nmd["translation"]["has_ptc"] is True
        assert fs_nmd["translation"]["hgvs_p_three_letter"] == "p.Ala58LeufsTer11"
        assert fs_nmd["translation"]["hgvs_p_one_letter"] == "p.A58Lfs*11"
        assert fs_nmd["nmd"]["last_ejc_ref_pos"] == 480
        assert fs_nmd["nmd"]["last_ejc_mut_pos"] == 479
        assert fs_nmd["nmd"]["distance_to_last_ejc_nt"] == 275
        assert fs_nmd["nmd"]["prediction"] == "NMD_TRIGGERED"

        # 4. 50-55 nt borderline PTC on SYN_NMD_ZONES.1 (codon 142, d = 54).
        border_resp = seeded_client.post(
            "/api/v1/analyze",
            json={
                "transcript_accession": "SYN_NMD_ZONES.1",
                "hgvs_c": "c.424C>T",
                "save": True,
            },
        )
        assert border_resp.status_code == 200
        border = border_resp.json()
        assert border["translation"]["consequence_class"] == "nonsense"
        assert border["translation"]["hgvs_p_three_letter"] == "p.Gln142Ter"
        assert border["nmd"]["distance_to_last_ejc_nt"] == 54
        assert border["nmd"]["prediction"] == "NMD_BORDERLINE_50_55_RULE"

        # 5. Single-exon escape PTC on SYN_SINGLE_EXON.1 (codon 60, past 150 nt).
        single_resp = seeded_client.post(
            "/api/v1/analyze",
            json={
                "transcript_accession": "SYN_SINGLE_EXON.1",
                "hgvs_c": "c.178C>T",
                "save": True,
            },
        )
        assert single_resp.status_code == 200
        single = single_resp.json()
        assert single["translation"]["consequence_class"] == "nonsense"
        assert single["nmd"]["prediction"] == "NMD_ESCAPE_SINGLE_EXON"
        assert single["nmd"]["escape_rules_triggered"] == ["SINGLE_EXON"]

        # 6. save=False runs analysis without persisting to variant_analyses.
        ephemeral_resp = seeded_client.post(
            "/api/v1/analyze",
            json={
                "transcript_accession": "SYN_SHORT_ORF.1",
                "hgvs_c": "c.45T>C",
                "save": False,
            },
        )
        assert ephemeral_resp.status_code == 200
        ephemeral = ephemeral_resp.json()
        assert ephemeral["saved"] is False
        assert ephemeral["analysis_id"] is None
        assert ephemeral["created_at"] is None
        assert ephemeral["translation"]["consequence_class"] == "synonymous"

        # Exactly 5 saved analyses should exist (excluding the save=False run).
        all_saved = seeded_client.get("/api/v1/analyses").json()
        assert len(all_saved) == 5

    def test_structured_422_and_404_errors_on_analyze(self, seeded_client: TestClient) -> None:
        # Missing transcript -> HTTP 404.
        missing_tx = seeded_client.post(
            "/api/v1/analyze",
            json={"transcript_accession": "MISSING.1", "hgvs_c": "c.10A>G"},
        )
        assert missing_tx.status_code == 404
        assert missing_tx.json()["code"] == "NOT_FOUND"

        # Malformed HGVS syntax -> HTTP 422 INVALID_SYNTAX.
        bad_syntax = seeded_client.post(
            "/api/v1/analyze",
            json={"transcript_accession": "SYN_SHORT_ORF.1", "hgvs_c": "c.bad_variant"},
        )
        assert bad_syntax.status_code == 422
        assert bad_syntax.json()["code"] == "INVALID_SYNTAX"

        # Unsupported intronic syntax -> HTTP 422 UNSUPPORTED_NOTATION.
        intronic = seeded_client.post(
            "/api/v1/analyze",
            json={"transcript_accession": "SYN_SHORT_ORF.1", "hgvs_c": "c.90+1G>A"},
        )
        assert intronic.status_code == 422
        assert intronic.json()["code"] == "UNSUPPORTED_NOTATION"

        # Out-of-bounds position -> HTTP 422 OUT_OF_BOUNDS.
        oob = seeded_client.post(
            "/api/v1/analyze",
            json={"transcript_accession": "SYN_SHORT_ORF.1", "hgvs_c": "c.999A>G"},
        )
        assert oob.status_code == 422
        oob_body = oob.json()
        assert oob_body["code"] == "OUT_OF_BOUNDS"
        assert oob_body["details"]["cds_length"] == 180

        # Reference base mismatch -> HTTP 422 REFERENCE_MISMATCH.
        mismatch = seeded_client.post(
            "/api/v1/analyze",
            json={"transcript_accession": "SYN_SHORT_ORF.1", "hgvs_c": "c.43A>G"},
        )
        assert mismatch.status_code == 422
        mismatch_body = mismatch.json()
        assert mismatch_body["code"] == "REFERENCE_MISMATCH"
        assert mismatch_body["details"]["expected_ref"] == "C"
        assert mismatch_body["details"]["supplied_ref"] == "A"

    def test_list_filter_get_and_delete_saved_analyses(self, seeded_client: TestClient) -> None:
        r1 = seeded_client.post(
            "/api/v1/analyze",
            json={"transcript_accession": "SYN_SHORT_ORF.1", "hgvs_c": "c.43C>T"},
        ).json()
        r2 = seeded_client.post(
            "/api/v1/analyze",
            json={"transcript_accession": "SYN_NMD_ZONES.1", "hgvs_c": "c.424C>T"},
        ).json()
        r3 = seeded_client.post(
            "/api/v1/analyze",
            json={"transcript_accession": "SYN_NMD_ZONES.1", "hgvs_c": "c.170del"},
        ).json()

        # Default list is ordered newest first.
        list_resp = seeded_client.get("/api/v1/analyses")
        assert list_resp.status_code == 200
        ids = [item["id"] for item in list_resp.json()]
        assert ids == [r3["analysis_id"], r2["analysis_id"], r1["analysis_id"]]

        # Filter by transcript_accession.
        by_tx = seeded_client.get(
            "/api/v1/analyses",
            params={"transcript_accession": "SYN_NMD_ZONES.1"},
        ).json()
        assert [item["id"] for item in by_tx] == [r3["analysis_id"], r2["analysis_id"]]

        # Filter by consequence.
        by_consequence = seeded_client.get(
            "/api/v1/analyses",
            params={"consequence": "missense"},
        ).json()
        assert [item["id"] for item in by_consequence] == [r1["analysis_id"]]

        # Filter by nmd_prediction.
        by_nmd = seeded_client.get(
            "/api/v1/analyses",
            params={"nmd_prediction": "NMD_BORDERLINE_50_55_RULE"},
        ).json()
        assert [item["id"] for item in by_nmd] == [r2["analysis_id"]]

        # Fetch full saved analysis detail with stored result_payload trace.
        detail_resp = seeded_client.get(f"/api/v1/analyses/{r3['analysis_id']}")
        assert detail_resp.status_code == 200
        detail = detail_resp.json()
        assert detail["id"] == r3["analysis_id"]
        assert detail["transcript_accession"] == "SYN_NMD_ZONES.1"
        assert detail["hgvs_c_normalized"] == "c.171del"
        assert detail["result_payload"]["nmd"]["prediction"] == "NMD_TRIGGERED"
        assert len(detail["result_payload"]["reasoning_trace"]) >= 4

        # Missing analysis ID -> HTTP 404.
        missing_get = seeded_client.get("/api/v1/analyses/999999")
        assert missing_get.status_code == 404
        assert missing_get.json()["code"] == "NOT_FOUND"

        # Delete existing saved analysis -> HTTP 204, then GET/DELETE -> HTTP 404.
        del_resp = seeded_client.delete(f"/api/v1/analyses/{r2['analysis_id']}")
        assert del_resp.status_code == 204
        assert seeded_client.get(f"/api/v1/analyses/{r2['analysis_id']}").status_code == 404
        assert seeded_client.delete(f"/api/v1/analyses/{r2['analysis_id']}").status_code == 404

        remaining = seeded_client.get("/api/v1/analyses").json()
        assert [item["id"] for item in remaining] == [r3["analysis_id"], r1["analysis_id"]]
