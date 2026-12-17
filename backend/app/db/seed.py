"""Idempotent synthetic reference transcript seeding for VarScope."""

from dataclasses import dataclass

from sqlalchemy import delete, select
from sqlalchemy.orm import Session

from app.db.models import Exon, Transcript

# Varied sense codons (zero stop codons) used to construct realistic synthetic ORFs.
_SENSE_CODON_CYCLE: tuple[str, ...] = (
    "GCT",  # Ala
    "CGT",  # Arg
    "AAC",  # Asn
    "GAC",  # Asp
    "TGC",  # Cys
    "CAG",  # Gln
    "GAA",  # Glu
    "GGT",  # Gly
    "CAC",  # His
    "ATC",  # Ile
    "CTG",  # Leu
    "AAG",  # Lys
    "TTC",  # Phe
    "CCG",  # Pro
    "TCC",  # Ser
    "ACC",  # Thr
    "TGG",  # Trp
    "TAC",  # Tyr
    "GTG",  # Val
    "ATG",  # Met
    "GCC",  # Ala
    "CGA",  # Arg
    "GAT",  # Asp
    "GGA",  # Gly
    "CTC",  # Leu
    "CCA",  # Pro
    "AGC",  # Ser
    "ACT",  # Thr
    "GTT",  # Val
)


@dataclass(frozen=True)
class SeedExonSpec:
    """Immutable exon coordinate specification for a synthetic seed transcript."""

    exon_number: int
    cds_start: int
    cds_end: int


@dataclass(frozen=True)
class SeedTranscriptSpec:
    """Immutable specification for a synthetic reference transcript."""

    accession: str
    gene_symbol: str
    description: str
    source: str
    cds_sequence: str
    exons: tuple[SeedExonSpec, ...]


def _build_synthetic_cds(
    total_codons: int,
    *,
    stop_codon: str = "TAA",
    offset: int = 0,
    overrides: dict[int, str] | None = None,
) -> str:
    """Build a deterministic canonical CDS of `total_codons` codons with optional overrides.

    `overrides` maps 1-based codon index (between 2 and total_codons - 1) to a 3-nt sense codon.
    """
    if total_codons < 2:
        raise ValueError("total_codons must be at least 2.")

    codons: list[str] = ["ATG"]
    cycle_len = len(_SENSE_CODON_CYCLE)
    override_map = overrides or {}

    for codon_idx in range(2, total_codons):
        if codon_idx in override_map:
            codons.append(override_map[codon_idx])
        else:
            codons.append(_SENSE_CODON_CYCLE[(codon_idx + offset) % cycle_len])

    codons.append(stop_codon)
    return "".join(codons)


def get_seed_transcript_specs() -> tuple[SeedTranscriptSpec, ...]:
    """Return the 4 deterministic synthetic reference transcripts for Phase 1."""
    # 1. Multi-exon transcript (600 nt, 200 codons, 4 exons, last EJC at nt 480):
    #    - Start-proximal escape zone: codons 1..50 (nt 1..150), e.g., codon 10 CAG (c.28C>T)
    #    - Canonical NMD-triggered zone: exon 2 + early exon 3, e.g., codon 80 CAG (c.238C>T)
    #    - 50-55 nt borderline zone: codon 142 (nt 424..426, d=54) and codon 143 (nt 427..429, d=51)
    #    - <50 nt escape zone: codon 145 (nt 433..435, d=45)
    #    - Last-exon escape zone: exon 4 (nt 481..600), e.g., codon 170 CAG (c.508C>T)
    nmd_zones_cds = _build_synthetic_cds(
        200,
        stop_codon="TAA",
        offset=0,
        overrides={
            10: "CAG",   # nt 28..30 (start-proximal escape demo)
            80: "CAG",   # nt 238..240 (canonical NMD-triggered demo, d=240)
            140: "CGA",  # nt 418..420 (NMD-triggered near boundary, d=60)
            142: "CAG",  # nt 424..426 (50-55 nt borderline zone, d=54)
            143: "CGA",  # nt 427..429 (50-55 nt borderline zone, d=51)
            145: "CAG",  # nt 433..435 (<50 nt escape zone, d=45)
            170: "CAG",  # nt 508..510 (last-exon escape zone, d=-30)
        },
    )

    # 2. Single-exon transcript (300 nt, 100 codons, 1 exon) for single-exon NMD escape.
    single_exon_cds = _build_synthetic_cds(
        100,
        stop_codon="TGA",
        offset=7,
        overrides={
            60: "CAG",  # nt 178..180 (past 150 nt, escapes via single-exon rule)
            75: "CGA",  # nt 223..225
        },
    )

    # 3. Repeat-rich transcript (450 nt, 150 codons, 3 exons) with homopolymers and tandem repeats
    #    to exercise HGVS 3'-rule right-shifting for deletions, insertions, and duplications.
    repeat_overrides: dict[int, str] = {
        # 9-nt poly-A homopolymer (nt 31..39): AAA AAA AAA
        11: "AAA",
        12: "AAA",
        13: "AAA",
        # 6-nt poly-C homopolymer (nt 166..171): CCC CCC
        56: "CCC",
        57: "CCC",
        # 6-nt poly-G homopolymer (nt 196..201): GGG GGG
        66: "GGG",
        67: "GGG",
        # 12-nt CAG trinucleotide tandem repeat (nt 226..237): CAG CAG CAG CAG
        76: "CAG",
        77: "CAG",
        78: "CAG",
        79: "CAG",
        # 12-nt AC dinucleotide tandem repeat (nt 331..342): ACA CAC ACA CAC
        111: "ACA",
        112: "CAC",
        113: "ACA",
        114: "CAC",
    }
    repeat_norm_cds = _build_synthetic_cds(
        150,
        stop_codon="TAG",
        offset=13,
        overrides=repeat_overrides,
    )

    # 4. Short canonical multi-exon transcript (180 nt, 60 codons, 2 exons) for quick
    #    missense, in-frame indel, and frameshift demos.
    short_orf_cds = _build_synthetic_cds(
        60,
        stop_codon="TAA",
        offset=3,
        overrides={
            15: "CGT",  # Arg15 for missense demos
            25: "TTC",  # Phe25 for in-frame deletion demos
            35: "CAG",  # Gln35 in exon 2
        },
    )

    return (
        SeedTranscriptSpec(
            accession="SYN_NMD_ZONES.1",
            gene_symbol="SYNNMD",
            description=(
                "Synthetic 4-exon reference transcript (600 nt CDS, last EJC at nt 480) "
                "demonstrating start-proximal escape, canonical NMD activation, "
                "the 50-55 nt borderline zone, penultimate-exon escape, and last-exon escape."
            ),
            source="synthetic",
            cds_sequence=nmd_zones_cds,
            exons=(
                SeedExonSpec(exon_number=1, cds_start=1, cds_end=165),
                SeedExonSpec(exon_number=2, cds_start=166, cds_end=330),
                SeedExonSpec(exon_number=3, cds_start=331, cds_end=480),
                SeedExonSpec(exon_number=4, cds_start=481, cds_end=600),
            ),
        ),
        SeedTranscriptSpec(
            accession="SYN_SINGLE_EXON.1",
            gene_symbol="SYNSINGLE",
            description=(
                "Synthetic single-exon reference transcript (300 nt CDS) "
                "demonstrating single-exon NMD escape with no exon-exon junctions."
            ),
            source="synthetic",
            cds_sequence=single_exon_cds,
            exons=(SeedExonSpec(exon_number=1, cds_start=1, cds_end=300),),
        ),
        SeedTranscriptSpec(
            accession="SYN_REPEAT_NORM.1",
            gene_symbol="SYNREP",
            description=(
                "Synthetic 3-exon repeat-rich reference transcript (450 nt CDS) containing "
                "poly-A, poly-C, poly-G homopolymers and CAG/AC tandem repeats for testing "
                "HGVS 3'-rule normalization."
            ),
            source="synthetic",
            cds_sequence=repeat_norm_cds,
            exons=(
                SeedExonSpec(exon_number=1, cds_start=1, cds_end=150),
                SeedExonSpec(exon_number=2, cds_start=151, cds_end=300),
                SeedExonSpec(exon_number=3, cds_start=301, cds_end=450),
            ),
        ),
        SeedTranscriptSpec(
            accession="SYN_SHORT_ORF.1",
            gene_symbol="SYNSHORT",
            description=(
                "Compact synthetic 2-exon canonical ORF (180 nt CDS) designed for rapid "
                "missense, in-frame indel, and frameshift walkthroughs."
            ),
            source="synthetic",
            cds_sequence=short_orf_cds,
            exons=(
                SeedExonSpec(exon_number=1, cds_start=1, cds_end=90),
                SeedExonSpec(exon_number=2, cds_start=91, cds_end=180),
            ),
        ),
    )


def seed_database(session: Session, *, reset: bool = False) -> dict[str, int]:
    """Insert synthetic reference transcripts idempotently.

    When `reset=True`, deletes all existing transcripts (cascading exons and saved analyses)
    before re-inserting the canonical synthetic set.
    """
    deleted = 0
    if reset:
        existing_count = len(session.scalars(select(Transcript.id)).all())
        if existing_count:
            session.execute(delete(Transcript))
            session.flush()
            session.expunge_all()
            deleted = existing_count

    specs = get_seed_transcript_specs()
    existing_accessions = set(session.scalars(select(Transcript.accession)).all())

    created = 0
    skipped = 0

    for spec in specs:
        if spec.accession in existing_accessions:
            skipped += 1
            continue

        transcript = Transcript(
            accession=spec.accession,
            gene_symbol=spec.gene_symbol,
            description=spec.description,
            source=spec.source,
            cds_sequence=spec.cds_sequence,
            cds_length=len(spec.cds_sequence),
            exon_count=len(spec.exons),
            exons=[
                Exon(
                    exon_number=exon_spec.exon_number,
                    cds_start=exon_spec.cds_start,
                    cds_end=exon_spec.cds_end,
                )
                for exon_spec in spec.exons
            ],
        )
        session.add(transcript)
        created += 1

    session.commit()
    total = len(session.scalars(select(Transcript.id)).all())

    return {
        "deleted": deleted,
        "created": created,
        "skipped": skipped,
        "total": total,
    }
