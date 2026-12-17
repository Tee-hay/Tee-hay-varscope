"""Unit tests for CDS editing and HGVS 3'-rule right-shift normalization."""

import pytest

from app.db.seed import get_seed_transcript_specs
from app.engine.hgvs_parser import parse_hgvs_c
from app.engine.normalizer import apply_variant_edit, normalize_and_apply_edit
from app.engine.types import VariantType

REPEAT_SPEC = next(s for s in get_seed_transcript_specs() if s.accession == "SYN_REPEAT_NORM.1")
REPEAT_CDS = REPEAT_SPEC.cds_sequence
# Key repeat regions in SYN_REPEAT_NORM.1:
# - Poly-A homopolymer: nt 30..40 (11 consecutive 'A's, flanked by G at 29 and C at 41)
# - Poly-C homopolymer: nt 166..173 (8 consecutive 'C's, flanked by G at 165 and G at 174)
# - Poly-G homopolymer: nt 196..203 (8 consecutive 'G's, flanked by C at 195 and A at 204)
# - CAG trinucleotide tandem repeat: nt 226..237 (4x CAG, flanked by T at 225 and GAA at 238..240)
# - AC dinucleotide tandem repeat: nt 331..342 (6x AC, flanked by T at 330 and T at 343)


class TestHomopolymerRightShifting:
    """Verify 3'-rule right-shifting across homopolymer runs on SYN_REPEAT_NORM.1."""

    def test_poly_a_deletion_shifts_to_3_prime_end(self) -> None:
        parsed = parse_hgvs_c("c.31delA", REPEAT_CDS)
        edit = normalize_and_apply_edit(REPEAT_CDS, parsed)

        assert edit.hgvs_c_input == "c.31delA"
        assert edit.hgvs_c_normalized == "c.40del"
        assert edit.normalized_variant_type == VariantType.DELETION
        assert (edit.normalized_start, edit.normalized_end) == (40, 40)
        assert edit.delta_nt == -1
        assert edit.was_shifted is True
        assert len(edit.mut_cds) == len(REPEAT_CDS) - 1

        # Re-applying normalized notation yields identical mutant CDS.
        re_parsed = parse_hgvs_c(edit.hgvs_c_normalized, REPEAT_CDS)
        assert apply_variant_edit(REPEAT_CDS, re_parsed) == edit.mut_cds

    def test_poly_a_multi_base_deletion_shifts_to_3_prime_end(self) -> None:
        parsed = parse_hgvs_c("c.31_33del", REPEAT_CDS)
        edit = normalize_and_apply_edit(REPEAT_CDS, parsed)

        assert edit.hgvs_c_normalized == "c.38_40del"
        assert edit.delta_nt == -3
        assert edit.was_shifted is True

    def test_poly_c_duplication_shifts_to_3_prime_end(self) -> None:
        parsed = parse_hgvs_c("c.166dupC", REPEAT_CDS)
        edit = normalize_and_apply_edit(REPEAT_CDS, parsed)

        assert edit.hgvs_c_normalized == "c.173dup"
        assert edit.normalized_variant_type == VariantType.DUPLICATION
        assert edit.delta_nt == 1
        assert edit.was_shifted is True

    def test_poly_g_insertion_promotes_to_3_prime_duplication(self) -> None:
        parsed = parse_hgvs_c("c.195_196insG", REPEAT_CDS)
        edit = normalize_and_apply_edit(REPEAT_CDS, parsed)

        assert edit.hgvs_c_normalized == "c.203dup"
        assert edit.normalized_variant_type == VariantType.DUPLICATION
        assert (edit.normalized_start, edit.normalized_end) == (203, 203)
        assert edit.delta_nt == 1
        assert edit.was_shifted is True
        assert any("tandem duplication" in note for note in edit.normalization_notes)


class TestTandemRepeatRightShifting:
    """Verify 3'-rule right-shifting on trinucleotide (CAG) and dinucleotide (AC) repeats."""

    def test_cag_repeat_deletion_right_shifts(self) -> None:
        parsed = parse_hgvs_c("c.226_228delCAG", REPEAT_CDS)
        edit = normalize_and_apply_edit(REPEAT_CDS, parsed)

        assert edit.hgvs_c_normalized == "c.235_237del"
        assert edit.delta_nt == -3
        assert edit.was_shifted is True

    def test_cag_repeat_duplication_right_shifts(self) -> None:
        parsed = parse_hgvs_c("c.226_228dup", REPEAT_CDS)
        edit = normalize_and_apply_edit(REPEAT_CDS, parsed)

        assert edit.hgvs_c_normalized == "c.235_237dup"
        assert edit.delta_nt == 3
        assert edit.was_shifted is True

    def test_cag_repeat_insertion_promotes_to_3_prime_duplication(self) -> None:
        parsed = parse_hgvs_c("c.225_226insCAG", REPEAT_CDS)
        edit = normalize_and_apply_edit(REPEAT_CDS, parsed)

        assert edit.hgvs_c_normalized == "c.235_237dup"
        assert edit.normalized_variant_type == VariantType.DUPLICATION
        assert edit.delta_nt == 3
        assert edit.was_shifted is True

    def test_ac_dinucleotide_repeat_deletion_and_duplication(self) -> None:
        del_edit = normalize_and_apply_edit(REPEAT_CDS, parse_hgvs_c("c.331_332del", REPEAT_CDS))
        assert del_edit.hgvs_c_normalized == "c.341_342del"
        assert del_edit.delta_nt == -2
        assert del_edit.was_shifted is True

        dup_edit = normalize_and_apply_edit(REPEAT_CDS, parse_hgvs_c("c.331_332dupAC", REPEAT_CDS))
        assert dup_edit.hgvs_c_normalized == "c.341_342dup"
        assert dup_edit.delta_nt == 2
        assert dup_edit.was_shifted is True

        ins_edit = normalize_and_apply_edit(
            REPEAT_CDS,
            parse_hgvs_c("c.330_331insAC", REPEAT_CDS),
        )
        assert ins_edit.hgvs_c_normalized == "c.341_342dup"
        assert ins_edit.normalized_variant_type == VariantType.DUPLICATION


class TestInsertionAndDelinsNormalization:
    """Verify non-duplicating insertion shifting and delins prefix/suffix simplification."""

    def test_non_duplicating_insertion_right_shifts_with_rotation(self) -> None:
        # Insert 'AT' before the poly-A run (30..40 are A's, 41 is C):
        # Shifting across A's rotates 'AT' -> 'TA' and stops at 30_31? Actually:
        # wt[29] == 'A' (pos 30): insert 'AT' between 29 and 30 -> ...GG AT AAAAAAAAAAA CT...
        # Shifting right 1 base gives ...GG A TA AAAAAAAAAA CT... (T != A, stops at 30_31insTA).
        parsed = parse_hgvs_c("c.29_30insAT", REPEAT_CDS)
        edit = normalize_and_apply_edit(REPEAT_CDS, parsed)

        assert edit.normalized_variant_type == VariantType.INSERTION
        assert edit.hgvs_c_normalized == "c.30_31insTA"
        assert edit.was_shifted is True
        assert edit.delta_nt == 2

    def test_single_base_delins_normalizes_to_substitution(self) -> None:
        # nt 43..45 in REPEAT_CDS: check base at 43 and replace with a different single base.
        ref_base = REPEAT_CDS[42]
        alt_base = "G" if ref_base != "G" else "A"
        parsed = parse_hgvs_c(f"c.43delins{alt_base}", REPEAT_CDS)
        edit = normalize_and_apply_edit(REPEAT_CDS, parsed)

        assert edit.normalized_variant_type == VariantType.SUBSTITUTION
        assert edit.hgvs_c_normalized == f"c.43{ref_base}>{alt_base}"
        assert edit.delta_nt == 0

    def test_delins_with_shared_flanking_bases_simplifies_to_deletion(self) -> None:
        # nt 225..228 is TCAG: replacing with T deletes CAG (226..228) -> shifts to 235_237del.
        assert REPEAT_CDS[224:228] == "TCAG"
        parsed = parse_hgvs_c("c.225_228delinsT", REPEAT_CDS)
        edit = normalize_and_apply_edit(REPEAT_CDS, parsed)

        assert edit.normalized_variant_type == VariantType.DELETION
        assert edit.hgvs_c_normalized == "c.235_237del"
        assert edit.delta_nt == -3

    @pytest.mark.parametrize(
        "expr",
        [
            "c.30del",
            "c.31_32del",
            "c.166_168dup",
            "c.195_196insGG",
            "c.226_228delinsTAA",
            "c.331_334delinsGG",
        ],
    )
    def test_normalization_preserves_exact_mutant_cds(self, expr: str) -> None:
        parsed = parse_hgvs_c(expr, REPEAT_CDS)
        edit = normalize_and_apply_edit(REPEAT_CDS, parsed)
        re_parsed = parse_hgvs_c(edit.hgvs_c_normalized, REPEAT_CDS)
        assert apply_variant_edit(REPEAT_CDS, re_parsed) == edit.mut_cds
