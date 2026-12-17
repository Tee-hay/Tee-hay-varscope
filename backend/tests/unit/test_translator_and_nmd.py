"""Unit tests for translation simulation, HGVS p. formatting, and NMD prediction rules."""

import json

import pytest

from app.db.seed import SeedTranscriptSpec, get_seed_transcript_specs
from app.engine.analyzer import analyze_variant
from app.engine.nmd import (
    ESCAPE_RULE_50_55_NT,
    ESCAPE_RULE_LAST_EXON,
    ESCAPE_RULE_SINGLE_EXON,
    ESCAPE_RULE_START_PROXIMAL,
)
from app.engine.types import ConsequenceClass, ExonCoordinate, NMDPrediction

SPECS: dict[str, SeedTranscriptSpec] = {s.accession: s for s in get_seed_transcript_specs()}


def _exons_from_spec(spec: SeedTranscriptSpec) -> list[ExonCoordinate]:
    return [
        ExonCoordinate(
            exon_number=exon.exon_number,
            cds_start=exon.cds_start,
            cds_end=exon.cds_end,
        )
        for exon in spec.exons
    ]


class TestTranslationAndConsequenceClassification:
    """Verify NCBI Table 1 translation, frameshift/PTC detection, and HGVS p. output."""

    def test_synonymous_coding_and_stop_substitutions(self) -> None:
        spec = SPECS["SYN_SHORT_ORF.1"]
        exons = _exons_from_spec(spec)

        # Codon 15 (nt 43..45) is CGT (Arg) -> CGC is also Arg.
        syn_res = analyze_variant(spec.cds_sequence, exons, "c.45T>C", accession=spec.accession)
        assert syn_res.translation.consequence_class == ConsequenceClass.SYNONYMOUS
        assert syn_res.translation.hgvs_p_three_letter == "p.Arg15="
        assert syn_res.translation.hgvs_p_one_letter == "p.R15="
        assert syn_res.translation.is_frameshift is False
        assert syn_res.translation.has_ptc is False
        assert syn_res.nmd.prediction == NMDPrediction.NOT_APPLICABLE

        # Codon 60 (nt 178..180) is TAA (Ter) -> TAG is also Ter.
        stop_syn = analyze_variant(spec.cds_sequence, exons, "c.180A>G", accession=spec.accession)
        assert stop_syn.translation.consequence_class == ConsequenceClass.SYNONYMOUS
        assert stop_syn.translation.hgvs_p_three_letter == "p.Ter60="
        assert stop_syn.translation.hgvs_p_one_letter == "p.*60="
        assert stop_syn.nmd.prediction == NMDPrediction.NOT_APPLICABLE

    def test_missense_substitution(self) -> None:
        spec = SPECS["SYN_SHORT_ORF.1"]
        exons = _exons_from_spec(spec)

        # Codon 15 (nt 43..45) is CGT (Arg) -> TGT (Cys).
        res = analyze_variant(spec.cds_sequence, exons, "c.43C>T", accession=spec.accession)
        assert res.translation.consequence_class == ConsequenceClass.MISSENSE
        assert res.translation.hgvs_p_three_letter == "p.Arg15Cys"
        assert res.translation.hgvs_p_one_letter == "p.R15C"
        assert res.translation.is_frameshift is False
        assert res.translation.has_ptc is False
        assert res.nmd.prediction == NMDPrediction.NOT_APPLICABLE

    def test_nonsense_substitution(self) -> None:
        spec = SPECS["SYN_NMD_ZONES.1"]
        exons = _exons_from_spec(spec)

        # Codon 80 (nt 238..240) is CAG (Gln) -> TAG (Ter).
        res = analyze_variant(spec.cds_sequence, exons, "c.238C>T", accession=spec.accession)
        assert res.translation.consequence_class == ConsequenceClass.NONSENSE
        assert res.translation.hgvs_p_three_letter == "p.Gln80Ter"
        assert res.translation.hgvs_p_one_letter == "p.Q80*"
        assert res.translation.has_ptc is True
        assert res.translation.ptc_codon_index == 80
        assert res.translation.ptc_start_mut == 238
        assert res.translation.ptc_end_mut == 240

    def test_inframe_deletion_duplication_insertion_and_delins(self) -> None:
        short_spec = SPECS["SYN_SHORT_ORF.1"]
        short_exons = _exons_from_spec(short_spec)

        # In-frame deletion of codon 25 (TTC, Phe).
        del_res = analyze_variant(short_spec.cds_sequence, short_exons, "c.73_75del")
        assert del_res.translation.consequence_class == ConsequenceClass.INFRAME_DELETION
        assert del_res.translation.hgvs_p_three_letter == "p.Phe25del"
        assert del_res.translation.hgvs_p_one_letter == "p.F25del"
        assert del_res.translation.is_frameshift is False
        assert del_res.nmd.prediction == NMDPrediction.NOT_APPLICABLE

        # In-frame insertion of GCT (Ala) between codon 24 and codon 25.
        ins_res = analyze_variant(short_spec.cds_sequence, short_exons, "c.72_73insGCT")
        assert ins_res.translation.consequence_class == ConsequenceClass.INFRAME_INSERTION
        assert "insAla" in ins_res.translation.hgvs_p_three_letter
        assert "insA" in ins_res.translation.hgvs_p_one_letter
        assert ins_res.nmd.prediction == NMDPrediction.NOT_APPLICABLE

        # In-frame duplication on SYN_REPEAT_NORM.1 (codon 11..13 are AAA = Lys11..Lys13).
        rep_spec = SPECS["SYN_REPEAT_NORM.1"]
        rep_exons = _exons_from_spec(rep_spec)
        dup_res = analyze_variant(rep_spec.cds_sequence, rep_exons, "c.31_33dup")
        assert dup_res.translation.consequence_class == ConsequenceClass.INFRAME_DUPLICATION
        assert dup_res.translation.hgvs_p_three_letter == "p.Lys13dup"
        assert dup_res.translation.hgvs_p_one_letter == "p.K13dup"

        # In-frame delins replacing codon 25 (TTC, Phe) with TGGGTT (TrpVal).
        delins_res = analyze_variant(short_spec.cds_sequence, short_exons, "c.73_75delinsTGGGTT")
        assert delins_res.translation.consequence_class == ConsequenceClass.INFRAME_DELINS
        assert delins_res.translation.hgvs_p_three_letter == "p.Phe25delinsTrpVal"
        assert delins_res.translation.hgvs_p_one_letter == "p.F25delinsWV"
        assert delins_res.nmd.prediction == NMDPrediction.NOT_APPLICABLE

    def test_start_loss_and_stop_loss(self) -> None:
        spec = SPECS["SYN_SHORT_ORF.1"]
        exons = _exons_from_spec(spec)

        start_loss = analyze_variant(spec.cds_sequence, exons, "c.1A>G")
        assert start_loss.translation.consequence_class == ConsequenceClass.START_LOSS
        assert start_loss.translation.hgvs_p_three_letter == "p.Met1?"
        assert start_loss.translation.hgvs_p_one_letter == "p.M1?"
        assert start_loss.translation.is_frameshift is False
        assert start_loss.translation.has_ptc is False
        assert start_loss.nmd.prediction == NMDPrediction.NOT_APPLICABLE

        # Codon 60 (nt 178..180) is TAA -> CAA (Gln).
        stop_loss = analyze_variant(spec.cds_sequence, exons, "c.178T>C")
        assert stop_loss.translation.consequence_class == ConsequenceClass.STOP_LOSS
        assert stop_loss.translation.hgvs_p_three_letter == "p.Ter60Glnext*?"
        assert stop_loss.translation.hgvs_p_one_letter == "p.*60Qext*?"
        assert stop_loss.translation.has_ptc is False
        assert stop_loss.translation.reached_cds_end_without_stop is True
        assert stop_loss.nmd.prediction == NMDPrediction.NOT_APPLICABLE

    def test_frameshift_with_downstream_ptc_immediate_stop_and_runthrough(self) -> None:
        # 1. Frameshift reaching a downstream PTC:
        #    Codons: ATG(1) CAG(2,Q) GCT(3,A) GGA(4,G) TAT(5,Y) AAG(6,K) TAA(7,*)
        #    Insert 'T' after nt 4 (inside codon 2 CAG -> CTA GGC TGG ATA TAA GTA A):
        #    Codon 2: CTA (Leu, first altered residue = 1)
        #    Codon 3: GGC (Gly, 2)
        #    Codon 4: TGG (Trp, 3)
        #    Codon 5: ATA (Ile, 4)
        #    Codon 6: TAA (Ter, 5 -> fsTer5)
        cds_fs_ptc = "ATGCAGGCTGGATATAAGTAA"
        exons_single = [ExonCoordinate(exon_number=1, cds_start=1, cds_end=len(cds_fs_ptc))]
        res_ptc = analyze_variant(cds_fs_ptc, exons_single, "c.4_5insT")
        assert res_ptc.translation.consequence_class == ConsequenceClass.FRAMESHIFT
        assert res_ptc.translation.is_frameshift is True
        assert res_ptc.translation.has_ptc is True
        assert res_ptc.translation.first_diverging_codon == 2
        assert res_ptc.translation.ptc_codon_index == 6
        assert res_ptc.translation.frameshift_stop_offset == 5
        assert res_ptc.translation.hgvs_p_three_letter == "p.Gln2LeufsTer5"
        assert res_ptc.translation.hgvs_p_one_letter == "p.Q2Lfs*5"
        assert res_ptc.translation.ptc_start_mut == 16
        assert res_ptc.translation.ptc_end_mut == 18

        # 2. Frameshift creating an immediate stop at the first altered residue:
        #    ATG(1) CTA(2,L) AAG(3,K) GCT(4,A) TAA(5,*)
        #    Delete nt 4 ('C') -> ATG TAA AGG CTT AA -> codon 2 immediately becomes TAA (Ter)!
        cds_imm = "ATGCTAAAGGCTTAA"
        exons_imm = [ExonCoordinate(exon_number=1, cds_start=1, cds_end=len(cds_imm))]
        res_imm = analyze_variant(cds_imm, exons_imm, "c.4del")
        assert res_imm.translation.consequence_class == ConsequenceClass.FRAMESHIFT
        assert res_imm.translation.is_frameshift is True
        assert res_imm.translation.has_ptc is True
        assert res_imm.translation.hgvs_p_three_letter == "p.Leu2Ter"
        assert res_imm.translation.hgvs_p_one_letter == "p.L2*"
        assert res_imm.translation.frameshift_stop_offset == 1

        # 3. Frameshift running off the end of the CDS without hitting any stop codon:
        #    ATG(1) GCT(2) GCT(3) GCT(4) TAA(5) -> delete nt 4 ('G') -> ATG CTG CTG CTT AA
        cds_run = "ATGGCTGCTGCTTAA"
        exons_run = [ExonCoordinate(exon_number=1, cds_start=1, cds_end=len(cds_run))]
        res_run = analyze_variant(cds_run, exons_run, "c.4del")
        assert res_run.translation.consequence_class == ConsequenceClass.FRAMESHIFT
        assert res_run.translation.is_frameshift is True
        assert res_run.translation.has_ptc is False
        assert res_run.translation.reached_cds_end_without_stop is True
        assert res_run.translation.trailing_nt == 2
        assert res_run.translation.hgvs_p_three_letter == "p.Ala2LeufsTer?"
        assert res_run.translation.hgvs_p_one_letter == "p.A2Lfs*?"
        assert res_run.nmd.prediction == NMDPrediction.NOT_APPLICABLE


class TestNMDPredictionRules:
    """Verify all NMD escape rules, exact 49/50/55/56 nt boundaries, and junction shifting."""

    def test_seeded_nmd_zones_transcript_covers_all_multi_exon_outcomes(self) -> None:
        spec = SPECS["SYN_NMD_ZONES.1"]
        exons = _exons_from_spec(spec)
        # Last exon-exon junction J_ref = 480.

        # 1. Start-proximal escape: codon 10 CAG (nt 28..30) -> TAG (ptc_start_mut = 28 <= 150).
        start_prox = analyze_variant(spec.cds_sequence, exons, "c.28C>T", accession=spec.accession)
        assert start_prox.nmd.prediction == NMDPrediction.NMD_ESCAPE_START_PROXIMAL
        assert start_prox.nmd.distance_to_last_ejc_nt == 450
        assert start_prox.nmd.escape_rules_triggered == (ESCAPE_RULE_START_PROXIMAL,)

        # 2. Exact start-proximal boundary: codon 50 (nt 148..150, CGA -> TGA) escapes,
        #    codon 51 (nt 151..153, GAT -> TAA) triggers NMD!
        codon50 = analyze_variant(spec.cds_sequence, exons, "c.148C>T", accession=spec.accession)
        assert codon50.translation.ptc_start_mut == 148
        assert codon50.nmd.prediction == NMDPrediction.NMD_ESCAPE_START_PROXIMAL
        assert ESCAPE_RULE_START_PROXIMAL in codon50.nmd.escape_rules_triggered

        codon51 = analyze_variant(
            spec.cds_sequence, exons, "c.151_153delinsTAA", accession=spec.accession
        )
        assert codon51.translation.ptc_start_mut == 151
        assert codon51.nmd.prediction == NMDPrediction.NMD_TRIGGERED
        assert codon51.nmd.escape_rules_triggered == ()

        # 3. Canonical NMD-triggered: codon 80 CAG (238..240) -> d = 240 > 55.
        triggered = analyze_variant(spec.cds_sequence, exons, "c.238C>T", accession=spec.accession)
        assert triggered.nmd.prediction == NMDPrediction.NMD_TRIGGERED
        assert triggered.nmd.distance_to_last_ejc_nt == 240
        assert triggered.nmd.escape_rules_triggered == ()

        # 4. 50-55 nt borderline zone: codon 142 (424..426, d=54) and codon 143 (427..429, d=51).
        border_54 = analyze_variant(spec.cds_sequence, exons, "c.424C>T", accession=spec.accession)
        assert border_54.nmd.prediction == NMDPrediction.NMD_BORDERLINE_50_55_RULE
        assert border_54.nmd.distance_to_last_ejc_nt == 54

        border_51 = analyze_variant(spec.cds_sequence, exons, "c.427C>T", accession=spec.accession)
        assert border_51.nmd.prediction == NMDPrediction.NMD_BORDERLINE_50_55_RULE
        assert border_51.nmd.distance_to_last_ejc_nt == 51

        # 5. <50 nt penultimate-exon escape: codon 145 (433..435, d=45).
        escape_45 = analyze_variant(spec.cds_sequence, exons, "c.433C>T", accession=spec.accession)
        assert escape_45.nmd.prediction == NMDPrediction.NMD_ESCAPE_50_55_RULE
        assert escape_45.nmd.distance_to_last_ejc_nt == 45
        assert escape_45.nmd.escape_rules_triggered == (ESCAPE_RULE_50_55_NT,)

        # 6. Last-exon escape: codon 170 (508..510, exon 4, d=-30).
        last_exon = analyze_variant(spec.cds_sequence, exons, "c.508C>T", accession=spec.accession)
        assert last_exon.nmd.prediction == NMDPrediction.NMD_ESCAPE_LAST_EXON
        assert last_exon.nmd.distance_to_last_ejc_nt == -30
        assert last_exon.nmd.escape_rules_triggered == (ESCAPE_RULE_LAST_EXON,)

    @pytest.mark.parametrize(
        ("last_ejc", "expected_d", "expected_prediction", "expected_rules"),
        [
            # PTC is codon 142 (ptc_start=424, ptc_end=426) in SYN_NMD_ZONES.1 (>150 nt).
            (475, 49, NMDPrediction.NMD_ESCAPE_50_55_RULE, (ESCAPE_RULE_50_55_NT,)),
            (476, 50, NMDPrediction.NMD_BORDERLINE_50_55_RULE, ()),
            (481, 55, NMDPrediction.NMD_BORDERLINE_50_55_RULE, ()),
            (482, 56, NMDPrediction.NMD_TRIGGERED, ()),
            (425, -1, NMDPrediction.NMD_ESCAPE_LAST_EXON, (ESCAPE_RULE_LAST_EXON,)),
        ],
    )
    def test_exact_nmd_distance_boundaries_49_50_55_56_and_straddle(
        self,
        last_ejc: int,
        expected_d: int,
        expected_prediction: NMDPrediction,
        expected_rules: tuple[str, ...],
    ) -> None:
        cds = SPECS["SYN_NMD_ZONES.1"].cds_sequence
        exons = [
            ExonCoordinate(exon_number=1, cds_start=1, cds_end=165),
            ExonCoordinate(exon_number=2, cds_start=166, cds_end=last_ejc),
            ExonCoordinate(exon_number=3, cds_start=last_ejc + 1, cds_end=len(cds)),
        ]
        res = analyze_variant(cds, exons, "c.424C>T")
        assert res.translation.ptc_start_mut == 424
        assert res.translation.ptc_end_mut == 426
        assert res.nmd.distance_to_last_ejc_nt == expected_d
        assert res.nmd.prediction == expected_prediction
        assert res.nmd.escape_rules_triggered == expected_rules

    def test_single_exon_escape_and_multiple_triggered_escape_rules(self) -> None:
        spec = SPECS["SYN_SINGLE_EXON.1"]
        exons = _exons_from_spec(spec)

        # Past 150 nt (codon 60, nt 178..180): escapes solely via SINGLE_EXON.
        past_150 = analyze_variant(spec.cds_sequence, exons, "c.178C>T", accession=spec.accession)
        assert past_150.nmd.prediction == NMDPrediction.NMD_ESCAPE_SINGLE_EXON
        assert past_150.nmd.distance_to_last_ejc_nt is None
        assert past_150.nmd.escape_rules_triggered == (ESCAPE_RULE_SINGLE_EXON,)

        # Within 150 nt (codon 10, nt 28..30, TAC -> TAA): records SINGLE_EXON and START_PROXIMAL.
        within_150 = analyze_variant(spec.cds_sequence, exons, "c.30C>A", accession=spec.accession)
        assert within_150.nmd.prediction == NMDPrediction.NMD_ESCAPE_SINGLE_EXON
        assert within_150.nmd.escape_rules_triggered == (
            ESCAPE_RULE_SINGLE_EXON,
            ESCAPE_RULE_START_PROXIMAL,
        )

    def test_upstream_indel_shifts_last_ejc_coordinate(self) -> None:
        # Build a clean 3-exon CDS (360 nt, J_ref = 240) where an upstream indel shifts J_mut:
        # Exon 1: 1..150, Exon 2: 151..240 (J_ref=240), Exon 3: 241..360.
        # Put a 1-nt insertion at c.182_183insT (upstream of J_ref=240 -> J_mut = 241)
        # that creates a downstream PTC at codon 63 (ptc_end_mut = 189):
        # d = J_mut - ptc_end_mut = 241 - 189 = 52 (50-55 nt borderline!).
        # Verify J_mut == J_ref + delta_nt == 241 and d == 52.
        codons = ["ATG"] + ["GCT"] * 118 + ["TAA"]
        # Codon 61 (nt 181..183) = GCT, codon 62 (184..186) = GCT, codon 63 (187..189) = GCT.
        # Put TA at nt 187..188 and A at 189? Wait: after 1-nt insertion at 182_183insT:
        # nt 181..182 = GC, nt 183 = T (inserted), nt 184 = T (old 183),
        # old 186..188 shifts to mut 187..189! So set old nt 186..188 = TAA:
        # codon 62 (184..186) = GCT -> make it GCT? Ends with T (186).
        # codon 63 (187..189) = AAA -> starts with AA (187..188).
        # Then old 186..188 is T + AA = TAA, which shifts to mut 187..189 (codon 63 = TAA)!
        codons[61] = "GCT"  # codon 62 (184..186): ends with T at nt 186
        codons[62] = "AAG"  # codon 63 (187..189): starts with AA at nt 187..188
        cds = "".join(codons)
        exons = [
            ExonCoordinate(exon_number=1, cds_start=1, cds_end=150),
            ExonCoordinate(exon_number=2, cds_start=151, cds_end=240),
            ExonCoordinate(exon_number=3, cds_start=241, cds_end=360),
        ]

        res = analyze_variant(cds, exons, "c.182_183insA")
        assert res.edit.delta_nt == 1
        assert res.translation.is_frameshift is True
        assert res.translation.has_ptc is True
        assert res.translation.ptc_codon_index == 63
        assert res.translation.ptc_end_mut == 189
        assert res.nmd.last_ejc_ref_pos == 240
        assert res.nmd.last_ejc_mut_pos == 241
        assert res.nmd.distance_to_last_ejc_nt == 52
        assert res.nmd.prediction == NMDPrediction.NMD_BORDERLINE_50_55_RULE

    def test_short_two_exon_transcript_records_both_50_55_and_start_proximal(self) -> None:
        # SYN_SHORT_ORF.1 has Exon 1 (1..90, J_ref=90) and Exon 2 (91..180).
        # A nonsense mutation at codon 25 (nt 73..75, TTC -> TAA):
        # ptc_start_mut = 73 <= 150 (START_PROXIMAL) AND d = 90 - 75 = 15 < 50 (RULE_50_55_NT).
        spec = SPECS["SYN_SHORT_ORF.1"]
        exons = _exons_from_spec(spec)
        res = analyze_variant(spec.cds_sequence, exons, "c.73_75delinsTAA")
        assert res.nmd.prediction == NMDPrediction.NMD_ESCAPE_50_55_RULE
        assert res.nmd.distance_to_last_ejc_nt == 15
        assert res.nmd.escape_rules_triggered == (
            ESCAPE_RULE_50_55_NT,
            ESCAPE_RULE_START_PROXIMAL,
        )

    def test_exon_junction_spanning_variant_emits_warning_and_serializes_cleanly(self) -> None:
        spec = SPECS["SYN_NMD_ZONES.1"]
        exons = _exons_from_spec(spec)

        # Exon 1 ends at 165, Exon 2 starts at 166. Deleting 165_166 crosses junction 165|166.
        res = analyze_variant(spec.cds_sequence, exons, "c.165_166del", accession=spec.accession)
        assert res.nmd.spans_exon_junction is True
        assert res.nmd.junctions_crossed == (165,)
        assert len(res.nmd.warnings) == 1
        assert "165|166" in res.nmd.warnings[0]

        # Full result serializes cleanly to JSON with non-empty reasoning trace.
        payload = res.to_dict()
        encoded = json.dumps(payload)
        decoded = json.loads(encoded)
        assert decoded["accession"] == "SYN_NMD_ZONES.1"
        assert len(decoded["reasoning_trace"]) >= 4
