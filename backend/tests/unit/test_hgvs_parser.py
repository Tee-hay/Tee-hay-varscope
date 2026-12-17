"""Unit tests for Phase 1 HGVS c. parser and reference validator."""

import pytest

from app.db.seed import get_seed_transcript_specs
from app.engine.hgvs_parser import parse_hgvs_c
from app.engine.types import (
    HGVSParseError,
    HGVSValidationError,
    OutOfBoundsError,
    ReferenceMismatchError,
    VariantType,
)

SHORT_SPEC = next(s for s in get_seed_transcript_specs() if s.accession == "SYN_SHORT_ORF.1")
SHORT_CDS = SHORT_SPEC.cds_sequence  # 180 nt, codon 15 (43..45) = CGT, codon 25 (73..75) = TTC


class TestValidVariantTypes:
    """Verify all 5 Phase 1 HGVS c. variant types parse cleanly."""

    def test_substitution_valid_and_case_insensitive(self) -> None:
        parsed = parse_hgvs_c("  c.43c>t  ", SHORT_CDS)
        assert parsed.variant_type == VariantType.SUBSTITUTION
        assert parsed.start == 43
        assert parsed.end == 43
        assert parsed.ref_seq == "C"
        assert parsed.alt_seq == "T"
        assert parsed.hgvs_c == "c.43C>T"
        assert parsed.accession is None

    def test_substitution_with_matching_accession_prefix(self) -> None:
        parsed = parse_hgvs_c(
            "SYN_SHORT_ORF.1:c.43C>T",
            SHORT_CDS,
            expected_accession="SYN_SHORT_ORF.1",
        )
        assert parsed.accession == "SYN_SHORT_ORF.1"
        assert parsed.hgvs_c == "c.43C>T"
        assert parsed.variant_type == VariantType.SUBSTITUTION

    def test_single_and_range_deletions(self) -> None:
        single_no_ref = parse_hgvs_c("c.43del", SHORT_CDS)
        assert single_no_ref.variant_type == VariantType.DELETION
        assert (single_no_ref.start, single_no_ref.end) == (43, 43)
        assert single_no_ref.ref_seq == "C"
        assert single_no_ref.alt_seq == ""
        assert single_no_ref.supplied_ref is None

        single_with_ref = parse_hgvs_c("c.43delC", SHORT_CDS)
        assert single_with_ref.supplied_ref == "C"
        assert single_with_ref.ref_seq == "C"

        range_no_ref = parse_hgvs_c("c.73_75del", SHORT_CDS)
        assert range_no_ref.variant_type == VariantType.DELETION
        assert (range_no_ref.start, range_no_ref.end) == (73, 75)
        assert range_no_ref.ref_seq == "TTC"

        range_with_ref = parse_hgvs_c("c.73_75delTTC", SHORT_CDS)
        assert range_with_ref.supplied_ref == "TTC"
        assert range_with_ref.ref_seq == "TTC"

    def test_insertion_valid(self) -> None:
        parsed = parse_hgvs_c("c.45_46insATG", SHORT_CDS)
        assert parsed.variant_type == VariantType.INSERTION
        assert (parsed.start, parsed.end) == (45, 46)
        assert parsed.ref_seq == ""
        assert parsed.alt_seq == "ATG"

    def test_single_and_range_duplications(self) -> None:
        single_dup = parse_hgvs_c("c.43dup", SHORT_CDS)
        assert single_dup.variant_type == VariantType.DUPLICATION
        assert (single_dup.start, single_dup.end) == (43, 43)
        assert single_dup.ref_seq == "C"
        assert single_dup.alt_seq == "C"

        range_dup = parse_hgvs_c("c.73_75dupTTC", SHORT_CDS)
        assert range_dup.variant_type == VariantType.DUPLICATION
        assert (range_dup.start, range_dup.end) == (73, 75)
        assert range_dup.ref_seq == "TTC"
        assert range_dup.alt_seq == "TTC"
        assert range_dup.supplied_ref == "TTC"

    def test_single_and_range_delins(self) -> None:
        single_delins = parse_hgvs_c("c.43delinsAT", SHORT_CDS)
        assert single_delins.variant_type == VariantType.DELINS
        assert (single_delins.start, single_delins.end) == (43, 43)
        assert single_delins.ref_seq == "C"
        assert single_delins.alt_seq == "AT"

        range_delins = parse_hgvs_c("c.73_75delinsG", SHORT_CDS)
        assert range_delins.variant_type == VariantType.DELINS
        assert (range_delins.start, range_delins.end) == (73, 75)
        assert range_delins.ref_seq == "TTC"
        assert range_delins.alt_seq == "G"


class TestInvalidSyntaxAndUnsupportedConstructs:
    """Verify structured parse errors for malformed or out-of-scope HGVS strings."""

    @pytest.mark.parametrize(
        ("expr", "expected_code"),
        [
            ("", "INVALID_SYNTAX"),
            ("   ", "INVALID_SYNTAX"),
            ("c.43 C>T", "INVALID_SYNTAX"),
            ("g.43C>T", "UNSUPPORTED_NOTATION"),
            ("p.Arg15Cys", "UNSUPPORTED_NOTATION"),
            ("c.", "INVALID_SYNTAX"),
            ("c.43+1G>A", "UNSUPPORTED_NOTATION"),
            ("c.44-2A>G", "UNSUPPORTED_NOTATION"),
            ("c.-10A>G", "UNSUPPORTED_NOTATION"),
            ("c.*5C>T", "UNSUPPORTED_NOTATION"),
            ("c.(40_45)_(50_55)del", "UNSUPPORTED_NOTATION"),
            ("c.[43C>T;73T>A]", "UNSUPPORTED_NOTATION"),
            ("c.43_50inv", "UNSUPPORTED_NOTATION"),
            ("c.43C>U", "INVALID_SYNTAX"),
            ("c.43_44insU", "INVALID_SYNTAX"),
            ("c.43delins", "INVALID_SYNTAX"),
            ("c.43_44ins", "INVALID_SYNTAX"),
            ("c.0A>G", "INVALID_SYNTAX"),
            ("c.not_a_variant", "INVALID_SYNTAX"),
        ],
    )
    def test_malformed_and_unsupported_inputs(self, expr: str, expected_code: str) -> None:
        with pytest.raises(HGVSParseError) as exc_info:
            parse_hgvs_c(expr, SHORT_CDS)
        assert exc_info.value.code == expected_code
        payload = exc_info.value.to_dict()
        assert payload["code"] == expected_code
        assert payload["message"]


class TestBoundsReferenceAndSemanticValidation:
    """Verify out-of-bounds, reference mismatch, and semantic validation errors."""

    @pytest.mark.parametrize(
        "expr",
        [
            "c.181A>G",
            "c.181del",
            "c.178_185del",
            "c.180_181insA",
            "c.181dup",
            "c.179_182delinsG",
        ],
    )
    def test_out_of_bounds_coordinates(self, expr: str) -> None:
        with pytest.raises(OutOfBoundsError) as exc_info:
            parse_hgvs_c(expr, SHORT_CDS)
        assert exc_info.value.code == "OUT_OF_BOUNDS"
        assert exc_info.value.details["cds_length"] == len(SHORT_CDS)

    @pytest.mark.parametrize(
        ("expr", "expected_ref", "supplied_ref"),
        [
            ("c.43A>G", "C", "A"),
            ("c.43delG", "C", "G"),
            ("c.73_75delATG", "TTC", "ATG"),
            ("c.73_75dupGGG", "TTC", "GGG"),
        ],
    )
    def test_reference_base_mismatches(
        self,
        expr: str,
        expected_ref: str,
        supplied_ref: str,
    ) -> None:
        with pytest.raises(ReferenceMismatchError) as exc_info:
            parse_hgvs_c(expr, SHORT_CDS)
        assert exc_info.value.code == "REFERENCE_MISMATCH"
        assert exc_info.value.details["expected_ref"] == expected_ref
        assert exc_info.value.details["supplied_ref"] == supplied_ref

    def test_accession_mismatch_rejected(self) -> None:
        with pytest.raises(HGVSValidationError) as exc_info:
            parse_hgvs_c(
                "OTHER_TX.1:c.43C>T",
                SHORT_CDS,
                expected_accession="SYN_SHORT_ORF.1",
            )
        assert exc_info.value.code == "ACCESSION_MISMATCH"

    def test_semantic_validation_errors(self) -> None:
        # Substitution with ref == alt.
        with pytest.raises(HGVSValidationError) as sub_exc:
            parse_hgvs_c("c.43C>C", SHORT_CDS)
        assert sub_exc.value.code == "NO_OP_VARIANT"

        # No-op delins.
        with pytest.raises(HGVSValidationError) as delins_exc:
            parse_hgvs_c("c.73_75delinsTTC", SHORT_CDS)
        assert delins_exc.value.code == "NO_OP_VARIANT"

        # Non-adjacent insertion coordinates.
        with pytest.raises(HGVSValidationError):
            parse_hgvs_c("c.43_45insA", SHORT_CDS)

        # Reversed or equal deletion range.
        with pytest.raises(HGVSValidationError):
            parse_hgvs_c("c.50_45del", SHORT_CDS)
        with pytest.raises(HGVSValidationError):
            parse_hgvs_c("c.45_45del", SHORT_CDS)

        # Full CDS deletion rejected.
        with pytest.raises(HGVSValidationError):
            parse_hgvs_c("c.1_180del", SHORT_CDS)
