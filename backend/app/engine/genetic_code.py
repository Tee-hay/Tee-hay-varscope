"""Standard genetic code (NCBI Translation Table 1) lookup tables and helpers."""

STOP_CODONS: frozenset[str] = frozenset({"TAA", "TAG", "TGA"})

CODON_TO_AA1: dict[str, str] = {
    "TTT": "F",
    "TTC": "F",
    "TTA": "L",
    "TTG": "L",
    "CTT": "L",
    "CTC": "L",
    "CTA": "L",
    "CTG": "L",
    "ATT": "I",
    "ATC": "I",
    "ATA": "I",
    "ATG": "M",
    "GTT": "V",
    "GTC": "V",
    "GTA": "V",
    "GTG": "V",
    "TCT": "S",
    "TCC": "S",
    "TCA": "S",
    "TCG": "S",
    "CCT": "P",
    "CCC": "P",
    "CCA": "P",
    "CCG": "P",
    "ACT": "T",
    "ACC": "T",
    "ACA": "T",
    "ACG": "T",
    "GCT": "A",
    "GCC": "A",
    "GCA": "A",
    "GCG": "A",
    "TAT": "Y",
    "TAC": "Y",
    "TAA": "*",
    "TAG": "*",
    "CAT": "H",
    "CAC": "H",
    "CAA": "Q",
    "CAG": "Q",
    "AAT": "N",
    "AAC": "N",
    "AAA": "K",
    "AAG": "K",
    "GAT": "D",
    "GAC": "D",
    "GAA": "E",
    "GAG": "E",
    "TGT": "C",
    "TGC": "C",
    "TGA": "*",
    "TGG": "W",
    "CGT": "R",
    "CGC": "R",
    "CGA": "R",
    "CGG": "R",
    "AGT": "S",
    "AGC": "S",
    "AGA": "R",
    "AGG": "R",
    "GGT": "G",
    "GGC": "G",
    "GGA": "G",
    "GGG": "G",
}

AA1_TO_AA3: dict[str, str] = {
    "A": "Ala",
    "R": "Arg",
    "N": "Asn",
    "D": "Asp",
    "C": "Cys",
    "Q": "Gln",
    "E": "Glu",
    "G": "Gly",
    "H": "His",
    "I": "Ile",
    "L": "Leu",
    "K": "Lys",
    "M": "Met",
    "F": "Phe",
    "P": "Pro",
    "S": "Ser",
    "T": "Thr",
    "W": "Trp",
    "Y": "Tyr",
    "V": "Val",
    "*": "Ter",
}


def translate_codon(codon: str) -> str:
    """Translate a 3-nt uppercase DNA codon using NCBI Translation Table 1."""
    try:
        return CODON_TO_AA1[codon]
    except KeyError as exc:
        raise ValueError(f"Invalid DNA codon: '{codon}'.") from exc


def aa1_to_aa3(aa1: str) -> str:
    """Convert a 1-letter amino acid symbol (or '*') to its 3-letter HGVS symbol."""
    try:
        return AA1_TO_AA3[aa1]
    except KeyError as exc:
        raise ValueError(f"Invalid 1-letter amino acid code: '{aa1}'.") from exc


def seq1_to_seq3(seq1: str) -> str:
    """Convert a string of 1-letter amino acid symbols to concatenated 3-letter HGVS symbols."""
    return "".join(aa1_to_aa3(residue) for residue in seq1)
