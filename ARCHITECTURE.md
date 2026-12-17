# VarScope Architecture Specification (Phase 1)

This document defines the folder layout, relational schema, and exact bioinformatics rules for Phase 1 of VarScope. All Phase 1 algorithms are deterministic, self-contained, and operate solely on public or synthetic coding-sequence (CDS) reference transcripts with zero patient data or PII.

## 1. System Overview

VarScope separates pure bioinformatics computation from web transport and database storage:

```mermaid
flowchart LR
    UI["Frontend Workbench (React + TypeScript)"] -->|HTTP JSON| API["FastAPI Routes"]
    API --> Schemas["Pydantic v2 Schemas"]
    API --> Service["Analysis Service"]
    Service --> Parser["HGVS c. Parser"]
    Service --> Translator["Translation & Frameshift Engine"]
    Service --> NMD["NMD Predictor"]
    Service --> Repo["SQLAlchemy 2.x Repositories"]
    Repo --> DB[("SQLite Database")]
```

The bioinformatics engine (`backend/app/engine/`) has zero imports from FastAPI or SQLAlchemy. Every function takes plain immutable dataclasses or primitives and returns deterministic, inspectable result objects.

---

## 2. Folder Structure

```text
Tee-hay-varscope/
├── README.md
├── ARCHITECTURE.md
├── .gitignore
├── backend/
│   ├── pyproject.toml                  # Python 3.12+, dependencies, ruff, pytest config
│   ├── alembic.ini                     # Optional migration config (or SQLAlchemy metadata init)
│   ├── app/
│   │   ├── __init__.py
│   │   ├── main.py                     # FastAPI app factory, CORS, lifespan startup
│   │   ├── config.py                   # Pydantic settings (SQLite path, engine version)
│   │   ├── db/
│   │   │   ├── __init__.py
│   │   │   ├── base.py                 # SQLAlchemy 2.x DeclarativeBase
│   │   │   ├── session.py              # Engine, SessionLocal, get_db dependency
│   │   │   ├── models.py               # Transcript, Exon, VariantAnalysis ORM models
│   │   │   └── seed.py                 # Curated public/synthetic reference transcripts
│   │   ├── engine/
│   │   │   ├── __init__.py
│   │   │   ├── genetic_code.py         # Standard NCBI Table 1 codon table (3-letter and 1-letter)
│   │   │   ├── hgvs_parser.py          # Phase 1 HGVS c. tokenizer, validator, 3'-shift normalizer
│   │   │   ├── sequence_editor.py      # Deterministic CDS edit application and junction mapping
│   │   │   ├── translator.py           # WT vs. mutant translation, frameshift, PTC, HGVS p.
│   │   │   ├── nmd.py                  # EJC distance calculation and NMD escape rules
│   │   │   ├── pipeline.py             # End-to-end pure analysis orchestrator
│   │   │   └── types.py                # Immutable dataclasses and enums for engine I/O
│   │   ├── schemas/
│   │   │   ├── __init__.py
│   │   │   ├── transcript.py           # Pydantic v2 request/response models for transcripts/exons
│   │   │   └── analysis.py             # Pydantic v2 request/response models for variant runs
│   │   ├── services/
│   │   │   ├── __init__.py
│   │   │   ├── transcript_service.py   # Transcript CRUD, CDS/exon integrity validation
│   │   │   └── analysis_service.py     # Coordinates DB lookup, engine execution, persistence
│   │   └── api/
│   │       ├── __init__.py
│   │       ├── router.py               # Top-level /api/v1 router
│   │       └── routes/
│   │           ├── health.py           # GET /api/v1/health
│   │           ├── transcripts.py      # CRUD for reference transcripts and exons
│   │           └── analyses.py         # Run analysis, list/get/delete saved analyses
│   └── tests/
│       ├── conftest.py                 # In-memory SQLite fixtures, TestClient
│       ├── unit/
│       │   ├── test_hgvs_parser.py
│       │   ├── test_sequence_editor.py
│       │   ├── test_translator.py
│       │   └── test_nmd.py
│       └── integration/
│           ├── test_transcripts_api.py
│           └── test_analyses_api.py
└── frontend/
    ├── package.json
    ├── tsconfig.json
    ├── vite.config.ts
    ├── tailwind.config.ts
    ├── index.html
    └── src/
        ├── main.tsx
        ├── App.tsx
        ├── api/
        │   ├── client.ts               # Typed fetch wrapper for /api/v1
        │   ├── transcripts.ts
        │   └── analyses.ts
        ├── types/
        │   ├── transcript.ts
        │   └── analysis.ts
        ├── components/
        │   ├── layout/                 # Header, sidebar, workspace shell
        │   ├── transcripts/            # Transcript selector, exon table, create/import modal
        │   ├── variant/                # HGVS c. input bar, syntax hints, validation feedback
        │   ├── results/                # Protein HGVS p. card, codon/AA diff viewer, NMD panel
        │   └── history/                # Saved VariantAnalysis list and comparison table
        └── pages/
            └── WorkbenchPage.tsx       # Primary interactive Phase 1 workbench
```

---

## 3. Database Schema (SQLAlchemy 2.x + SQLite)

SQLite runs with `PRAGMA foreign_keys = ON` enabled on every connection so cascading deletes and referential integrity are enforced at the database layer.

```mermaid
erDiagram
    TRANSCRIPTS ||--|{ EXONS : contains
    TRANSCRIPTS ||--o{ VARIANT_ANALYSES : analyzed_against

    TRANSCRIPTS {
        integer id PK
        text accession UK
        text gene_symbol
        text description
        text source
        text cds_sequence
        integer cds_length
        integer exon_count
        datetime created_at
        datetime updated_at
    }

    EXONS {
        integer id PK
        integer transcript_id FK
        integer exon_number
        integer cds_start
        integer cds_end
        integer genomic_start
        integer genomic_end
    }

    VARIANT_ANALYSES {
        integer id PK
        integer transcript_id FK
        text hgvs_c_input
        text hgvs_c_normalized
        text variant_type
        text consequence_class
        text hgvs_p_three_letter
        text hgvs_p_one_letter
        boolean is_frameshift
        boolean has_ptc
        integer ptc_codon_index
        integer ptc_cds_position
        text nmd_prediction
        integer nmd_distance_to_last_ejc_nt
        text nmd_rationale
        json result_payload
        text engine_version
        datetime created_at
    }
```

### 3.1 `transcripts` (`Transcript`)

Stores public or synthetic reference coding transcripts.

| Column | SQLite / SQLAlchemy Type | Constraints | Notes |
| --- | --- | --- | --- |
| `id` | `Integer` | `PRIMARY KEY`, autoincrement | Internal surrogate key |
| `accession` | `String(64)` | `NOT NULL`, `UNIQUE`, indexed | Public or synthetic ID (e.g., `NM_000546.6`, `SYN_BRCA_MINI.1`) |
| `gene_symbol` | `String(64)` | `NOT NULL`, indexed | HGNC or synthetic gene symbol (e.g., `TP53`, `SYN1`) |
| `description` | `Text` | `NOT NULL`, default `""` | Human-readable transcript summary or synthetic test purpose |
| `source` | `String(32)` | `NOT NULL`, default `"synthetic"` | Allowed values: `"public"`, `"synthetic"` |
| `cds_sequence` | `Text` | `NOT NULL` | Uppercase DNA string `[ACGT]+`, length `L >= 6`, `L % 3 == 0`, starts with `ATG`, ends with canonical stop codon (`TAA`, `TAG`, or `TGA`), and contains no internal stop codons |
| `cds_length` | `Integer` | `NOT NULL` | Exact length `len(cds_sequence)` |
| `exon_count` | `Integer` | `NOT NULL` | Number of coding exons (`>= 1`) matching associated `exons` rows |
| `created_at` | `DateTime(timezone=True)` | `NOT NULL`, UTC default | Record creation timestamp |
| `updated_at` | `DateTime(timezone=True)` | `NOT NULL`, UTC default/onupdate | Last modification timestamp |

### 3.2 `exons` (`Exon`)

Stores 1-based inclusive CDS coordinates for each coding exon of a `Transcript`. Genomic coordinates are nullable in Phase 1 and reserved for Phase 2 exon-intron track visualization and VCF mapping.

| Column | SQLite / SQLAlchemy Type | Constraints | Notes |
| --- | --- | --- | --- |
| `id` | `Integer` | `PRIMARY KEY`, autoincrement | Internal surrogate key |
| `transcript_id` | `Integer` | `NOT NULL`, `FOREIGN KEY(transcripts.id) ON DELETE CASCADE`, indexed | Parent transcript |
| `exon_number` | `Integer` | `NOT NULL`, `>= 1` | 1-based coding exon order (`1..exon_count`); `UNIQUE(transcript_id, exon_number)` |
| `cds_start` | `Integer` | `NOT NULL`, `>= 1` | 1-based inclusive start position in `Transcript.cds_sequence` |
| `cds_end` | `Integer` | `NOT NULL`, `>= cds_start` | 1-based inclusive end position in `Transcript.cds_sequence` |
| `genomic_start` | `Integer` | `NULL` | Optional 1-based genomic start coordinate (Phase 2) |
| `genomic_end` | `Integer` | `NULL` | Optional 1-based genomic end coordinate (Phase 2) |

**Exon Coverage Invariants (enforced in `transcript_service.py`)**:
1. Exon numbers are strictly contiguous from `1` to `exon_count`.
2. Exon `1` starts at `cds_start == 1`.
3. Every subsequent exon `k` satisfies `exon[k].cds_start == exon[k - 1].cds_end + 1`.
4. The final exon `N` ends at `exon[N].cds_end == Transcript.cds_length`.
5. For any multi-exon transcript (`N >= 2`), exon-exon junction `k` lies strictly between CDS nucleotide `exon[k].cds_end` and `exon[k + 1].cds_start`. The **last exon-exon junction** is anchored at `J_ref = exon[N - 1].cds_end`.

### 3.3 `variant_analyses` (`VariantAnalysis`)

Stores saved analysis runs with indexed summary fields for filtering/history and a complete JSON trace for deterministic auditability.

| Column | SQLite / SQLAlchemy Type | Constraints | Notes |
| --- | --- | --- | --- |
| `id` | `Integer` | `PRIMARY KEY`, autoincrement | Internal surrogate key |
| `transcript_id` | `Integer` | `NOT NULL`, `FOREIGN KEY(transcripts.id) ON DELETE CASCADE`, indexed | Analyzed transcript |
| `hgvs_c_input` | `String(255)` | `NOT NULL` | Raw user-submitted HGVS `c.` expression |
| `hgvs_c_normalized` | `String(255)` | `NOT NULL`, indexed | Canonical 3'-shifted HGVS `c.` expression |
| `variant_type` | `String(32)` | `NOT NULL` | `substitution`, `deletion`, `insertion`, `duplication`, `delins` |
| `consequence_class` | `String(32)` | `NOT NULL`, indexed | Primary consequence classification (see Section 5.6) |
| `hgvs_p_three_letter` | `String(255)` | `NOT NULL` | 3-letter protein HGVS (e.g., `p.Ala50ValfsTer12`) |
| `hgvs_p_one_letter` | `String(255)` | `NOT NULL` | 1-letter protein HGVS (e.g., `p.A50Vfs*12`) |
| `is_frameshift` | `Boolean` | `NOT NULL` | `true` when net CDS length delta is not divisible by 3 (and start codon intact) |
| `has_ptc` | `Boolean` | `NOT NULL` | `true` when a premature termination codon is detected |
| `ptc_codon_index` | `Integer` | `NULL` | 1-based codon index of the PTC in the mutant ORF |
| `ptc_cds_position` | `Integer` | `NULL` | 1-based mutant CDS nucleotide start of the PTC (`(ptc_codon_index - 1) * 3 + 1`) |
| `nmd_prediction` | `String(64)` | `NOT NULL`, indexed | Enum value from Section 6.3 |
| `nmd_distance_to_last_ejc_nt` | `Integer` | `NULL` | Signed nucleotide count `J_mut - ptc_end_mut` for multi-exon PTCs |
| `nmd_rationale` | `Text` | `NOT NULL` | Human-readable explanation of all NMD rules evaluated |
| `result_payload` | `JSON` | `NOT NULL` | Full deterministic trace: parsed AST, exon junction mapping, WT/mutant codons, AA diff, warnings, and evaluated NMD rule checklist |
| `engine_version` | `String(32)` | `NOT NULL` | Semantic version of the simulation engine that produced the run |
| `created_at` | `DateTime(timezone=True)` | `NOT NULL`, UTC default | Run timestamp |

---

## 4. Exact Phase 1 HGVS `c.` Parsing Rules

### 4.1 Scope and Coordinate System

- **Coordinate system**: 1-based, inclusive coding-sequence coordinates (`1` = `A` of the initiation codon `ATG`; `L` = 3rd base of the canonical stop codon).
- **Prefix handling**:
  - Accepts bare coding notation (`c.123A>G`) or accession-prefixed notation (`NM_000546.6:c.123A>G`).
  - If an accession prefix is provided, it must match the selected `Transcript.accession` (or resolve to a stored transcript when using a direct lookup endpoint); otherwise return a `422` validation error.
  - Whitespace around the input string is stripped. Internal spaces are rejected.
  - Nucleotide bases are case-insensitive on input and normalized to uppercase `A`, `C`, `G`, `T` (`U` is rejected in DNA `c.` notation with an explicit hint).
- **Explicit Phase 1 exclusions** (rejected with structured, actionable error messages):
  - Intronic offsets (`c.123+1G>A`, `c.124-2A>G`)
  - 5' UTR (`c.-10A>G`) and 3' UTR (`c.*5C>T`) coordinates
  - Uncertain breakpoints (`c.(100_110)_(120_130)del`), inversions (`inv`), repeat notation (`[12]`), and multi-variant phased alleles (`c.[12A>G;34C>T]`)

### 4.2 Supported Variant Grammars and Validation

Let `L = Transcript.cds_length`, and let `cds[i]` be the 1-based base at position `i` (`cds_str[i - 1]` in Python).

| Variant Type | Accepted Grammar | Examples | Validation Rules |
| --- | --- | --- | --- |
| **Substitution** | `^c\.(?P<pos>[1-9]\d*)(?P<ref>[ACGT])>(?P<alt>[ACGT])$` | `c.123A>G` | `1 <= pos <= L`; `ref != alt`; `cds[pos] == ref` (exact reference mismatch error includes expected vs. supplied base). |
| **Single-base Deletion** | `^c\.(?P<pos>[1-9]\d*)del(?P<ref>[ACGT])?$` | `c.123del`, `c.123delA` | `1 <= pos <= L`; if optional `ref` is supplied, `len(ref) == 1` and `cds[pos] == ref`. |
| **Range Deletion** | `^c\.(?P<start>[1-9]\d*)_(?P<end>[1-9]\d*)del(?P<ref>[ACGT]+)?$` | `c.123_125del`, `c.123_125delATG` | `1 <= start < end <= L`; if optional `ref` is supplied, `cds[start..end] == ref`. Rejects full-CDS deletion (`start == 1 and end == L`). |
| **Insertion** | `^c\.(?P<left>[1-9]\d*)_(?P<right>[1-9]\d*)ins(?P<seq>[ACGT]+)$` | `c.123_124insA`, `c.123_124insCTG` | `1 <= left`, `right <= L`, `right == left + 1`, `len(seq) >= 1`. |
| **Single-base Duplication** | `^c\.(?P<pos>[1-9]\d*)dup(?P<ref>[ACGT])?$` | `c.123dup`, `c.123dupG` | `1 <= pos <= L`; if optional `ref` is supplied, `len(ref) == 1` and `cds[pos] == ref`. |
| **Range Duplication** | `^c\.(?P<start>[1-9]\d*)_(?P<end>[1-9]\d*)dup(?P<ref>[ACGT]+)?$` | `c.123_125dup`, `c.123_125dupCAG` | `1 <= start < end <= L`; if optional `ref` is supplied, `cds[start..end] == ref`. |
| **Single-base Delins** | `^c\.(?P<pos>[1-9]\d*)delins(?P<seq>[ACGT]+)$` | `c.123delinsTG` | `1 <= pos <= L`; `len(seq) >= 1`. If `len(seq) == 1`, reject if `seq == cds[pos]` (no-op); if `seq != cds[pos]`, accept and normalize to substitution `c.<pos><ref>><seq>`. |
| **Range Delins** | `^c\.(?P<start>[1-9]\d*)_(?P<end>[1-9]\d*)delins(?P<seq>[ACGT]+)$` | `c.123_125delinsAG` | `1 <= start < end <= L`; `len(seq) >= 1`; reject no-op where `seq == cds[start..end]`. |

### 4.3 Deterministic Sequence Editing Semantics

Using 0-based slicing on `wt = Transcript.cds_sequence`:

- **Substitution** (`pos`, `alt`): `mut = wt[:pos - 1] + alt + wt[pos:]`
- **Deletion** (`start`, `end`): `mut = wt[:start - 1] + wt[end:]`
- **Insertion** (`left`, `right`, `seq`): `mut = wt[:left] + seq + wt[left:]` (inserts strictly between 1-based `left` and `right = left + 1`)
- **Duplication** (`start`, `end`): `dup_seq = wt[start - 1:end]`; `mut = wt[:end] + dup_seq + wt[end:]` (inserts a tandem copy immediately 3' of `end`)
- **Delins** (`start`, `end`, `seq`): `mut = wt[:start - 1] + seq + wt[end:]`

Define the net nucleotide length change as:

```text
delta_nt = len(mut) - len(wt)
```

### 4.4 HGVS 3'-Rule Normalization

In accordance with HGVS nomenclature recommendations, VarScope computes `hgvs_c_normalized` by right-aligning (3'-shifting) insertions, deletions, and duplications within repetitive sequences while preserving the exact mutant CDS string:

1. **Deletions**: While `end < L` and `wt[start - 1] == wt[end]`, shift `(start, end)` right by `+1` until no further identical base follows. Emit `c.<start>del` (single base) or `c.<start>_<end>del` (range), omitting redundant deleted-base suffixes in canonical form.
2. **Duplications**: Apply the same 3'-shift on `(start, end)` while `end < L` and `wt[start - 1] == wt[end]`. Emit `c.<start>dup` or `c.<start>_<end>dup`.
3. **Insertions**:
   - First check if the inserted sequence `seq` (length `k`) matches the immediately upstream bases `wt[left - k:left]` (or after 3'-shifting the insertion point as far 3' as possible while the first base of the circularly shifted insertion matches the next reference base).
   - If the maximally 3'-shifted insertion equals the immediately preceding `k` reference bases, normalize it to a tandem duplication (`c.<dup_start>dup` or `c.<dup_start>_<dup_end>dup`) and record a non-blocking normalization note.
   - Otherwise emit `c.<left>_<right>ins<shifted_seq>`.
4. **Delins**: Trim any shared prefix and suffix bases between `wt[start - 1:end]` and `seq`. If trimming reduces the edit to a pure substitution, pure deletion, or pure insertion/duplication, normalize accordingly; otherwise emit `c.<start>delins<seq>` or `c.<start>_<end>delins<seq>`.
5. **Invariance assertion**: The engine verifies that applying `hgvs_c_normalized` to `wt` produces the exact same `mut` sequence as applying the parsed `hgvs_c_input`.

---

## 5. Exact Translation, Frameshift, and PTC Detection Rules

### 5.1 Genetic Code and 1-Based Indexing

- **Translation table**: Standard genetic code (NCBI Translation Table 1).
  - Start codon: `ATG` -> `Met` (`M`).
  - Stop codons: `TAA`, `TAG`, `TGA` -> `Ter` (`*`).
  - All 64 DNA triplets map deterministically to their standard 3-letter (`Ala`, `Arg`, ..., `Val`, `Ter`) and 1-letter (`A`, `R`, ..., `V`, `*`) symbols.
- **1-based CDS-to-codon mapping**:
  - Nucleotide position `n` (1-based) maps to 1-based codon index `codon_index = ((n - 1) // 3) + 1`.
  - Position within the codon is `codon_offset = ((n - 1) % 3) + 1` in `{1, 2, 3}`.
  - Codon `c` occupies 1-based CDS positions `[3*c - 2, 3*c]`.

### 5.2 Wild-Type and Mutant Translation

1. **Wild-type translation**:
   - Split `wt` into non-overlapping triplets starting at position 1.
   - Because valid reference transcripts start with `ATG`, end with a canonical stop codon, and contain no internal stop codons, wild-type translation yields `wt_aa` of length `K_wt = (L // 3) - 1` amino acids followed by the native stop codon at codon index `wt_stop_codon = L // 3` (1-based nucleotide range `[L - 2, L]`).
2. **Mutant start-codon check**:
   - Inspect `mut[0:3]`.
   - If `len(mut) < 3` or `mut[0:3] != "ATG"`, classify as **`start_loss`**:
     - `hgvs_p_three_letter = "p.Met1?"`
     - `hgvs_p_one_letter = "p.M1?"`
     - `is_frameshift = False` (downstream re-initiation is not speculated in Phase 1).
     - `has_ptc = False`.
3. **Mutant open reading frame (ORF) translation** (when `mut[0:3] == "ATG"`):
   - Translate `mut` in non-overlapping triplets starting at index 0 (`codon 1`, `codon 2`, ...).
   - Stop at the **first** termination codon (`TAA`, `TAG`, or `TGA`), recording `mut_stop_codon` (1-based codon index) and `mut_aa` (amino acids prior to that stop codon).
   - If the end of `mut` is reached without encountering any stop codon (including 1 or 2 trailing nucleotides that do not form a complete triplet), set `mut_stop_codon = None` and record `reached_cds_end_without_stop = True`.

### 5.3 Frameshift Detection

When the initiation codon is intact (`mut[0:3] == "ATG"`):

- `is_frameshift = (delta_nt % 3 != 0)`.
- Compare `wt_aa` and `mut_aa` residue-by-residue from codon `1` to find the **first diverging codon index** `p` (1-based), including cases where one sequence terminates (`Ter`) while the other continues.
  - Comparing translated proteins rather than raw DNA edit position ensures HGVS compliance when a frameshift edit leaves one or more amino acids unchanged via wobble/codon coincidence before the protein sequence actually diverges.

### 5.4 Premature Termination Codon (PTC) Detection

A variant creates a PTC (`has_ptc = True`) if and only if:

1. The initiation codon is intact (`mut[0:3] == "ATG"`).
2. A termination codon is encountered in the mutant ORF (`mut_stop_codon is not None`).
3. The mutant termination codon occurs **strictly upstream of the native stop codon**:
   - Let `ptc_start_mut = (mut_stop_codon - 1) * 3 + 1` and `ptc_end_mut = mut_stop_codon * 3`.
   - Let `native_stop_start_mut` be the position of the native stop codon in mutant CDS coordinates:
     - For in-frame variants (`delta_nt % 3 == 0`): `has_ptc = (mut_stop_codon < wt_stop_codon + (delta_nt // 3))`. Equivalently, the stop codon is newly created upstream of the native stop codon (`ptc_end_mut < len(mut)` when the native stop is still at the end of `mut`, or strictly before the shifted native stop codon).
     - For frameshift variants (`delta_nt % 3 != 0`): any termination codon encountered within the mutant CDS strictly upstream of the native stop codon's boundary (`ptc_start_mut < len(mut) - 2`, or when the edit modifies the native stop region, `mut_stop_codon < wt_stop_codon` in non-extension cases; specifically, if the mutant stop codon sits strictly upstream of where the native stop codon starts in mutant coordinates, `ptc_start_mut < (L - 2) + delta_before_native_stop`).
   - In short: if translation terminates before reaching the native stop codon, `has_ptc = True`, `ptc_codon_index = mut_stop_codon`, and `ptc_cds_position = ptc_start_mut`.
   - If the native stop codon is destroyed and translation reads through to the end of the CDS (or terminates downstream of the native stop), `has_ptc = False` (classified as `stop_loss` or `frameshift` without PTC).

### 5.5 Protein HGVS (`p.`) Formatting Rules (3-Letter and 1-Letter)

Every analysis outputs both 3-letter (`p.Arg175His`) and 1-letter (`p.R175H`) representations following HGVS protein nomenclature rules:

| Scenario | Consequence Class | 3-Letter Format | 1-Letter Format | Rule Details |
| --- | --- | --- | --- | --- |
| Start codon mutated (`mut[0:3] != "ATG"`) | `start_loss` | `p.Met1?` | `p.M1?` | No speculative downstream re-initiation in Phase 1. |
| Identical protein (`mut_aa == wt_aa` and native stop preserved) | `synonymous` | `p.Leu15=` (single-codon substitution) or `p.(=)` (multi-codon/indel) | `p.L15=` or `p.(=)` | Uses specific codon notation when a single substitution affects one codon without changing the AA. |
| Single AA changed (in-frame) | `missense` | `p.Arg175His` | `p.R175H` | `wt_aa[p] != mut_aa[p]`, same length, no premature stop. |
| Immediate stop codon (substitution, in-frame delins, or frameshift where first altered residue is `Ter`) | `nonsense` (or `frameshift` if `delta_nt % 3 != 0`, see note) | `p.Gln100Ter` | `p.Q100*` | Per HGVS, an immediate stop at the first altered position omits `fs` (e.g., `p.Ala50Ter` / `p.A50*`). |
| Frameshift reaching a downstream stop codon | `frameshift` | `p.Ala50ValfsTer12` | `p.A50Vfs*12` | `p` is the first altered residue; `offset = mut_stop_codon - p + 1` (1-based inclusive count where the first altered residue is `1` and the stop codon is `offset`). |
| Frameshift reaching end of CDS without stop | `frameshift` | `p.Ala50ValfsTer?` | `p.A50Vfs*?` | Stop occurs downstream in unmodeled 3' UTR. |
| Native stop changed to an AA (in-frame) | `stop_loss` | `p.Ter394Glnext*?` | `p.*394Qext*?` | `ext*?` reflects unknown downstream stop distance in CDS-only Phase 1. |
| In-frame AA deletion | `inframe_deletion` | `p.Phe508del` or `p.Lys23_Val25del` | `p.F508del` or `p.K23_V25del` | Trim shared AA prefix/suffix, then 3'-shift on `wt_aa`. |
| In-frame AA duplication | `inframe_duplication` | `p.Ala3dup` or `p.Ala3_Ser5dup` | `p.A3dup` or `p.A3_S5dup` | Detected when 3'-shifted inserted AAs match immediately preceding AAs in `wt_aa`. |
| In-frame AA insertion | `inframe_insertion` | `p.His4_Gln5insAla` | `p.H4_Q5insA` | Trim shared AA prefix/suffix, 3'-shift on `wt_aa`, emit flanking residues. |
| In-frame AA delins (or multi-AA substitution) | `inframe_delins` | `p.Cys28delinsTrpVal` or `p.Cys28_Lys29delinsTrp` | `p.C28delinsWV` or `p.C28_K29delinsW` | Trim shared AA prefix/suffix between `wt_aa` and `mut_aa`. If a new stop is introduced inside an in-frame delins/insertion (e.g., `p.His4_Gln5insTer` or `p.Cys28Ter`), terminate at that PTC and classify as `nonsense`. |

*Note on frameshift-induced immediate stop*: When `delta_nt % 3 != 0` and the first diverging position `p` is immediately a stop codon (`Ter`), `is_frameshift` is `True`, `consequence_class` is `frameshift`, `has_ptc` is `True`, and the HGVS `p.` string follows the HGVS rule `p.<WtAA><p>Ter` / `p.<WtAA><p>*` (with a trace note explaining the immediate stop).

### 5.6 Consequence Class Enum

Phase 1 uses the following closed set of `consequence_class` values:
- `synonymous`
- `missense`
- `nonsense`
- `frameshift`
- `inframe_deletion`
- `inframe_insertion`
- `inframe_duplication`
- `inframe_delins`
- `start_loss`
- `stop_loss`

---

## 6. Exact NMD Prediction Rules

VarScope predicts nonsense-mediated mRNA decay (NMD) using the canonical exon-junction complex (EJC) model and clinically established escape exceptions (Nagy and Maquat 1998; Lindeboom et al. 2016; ClinGen SVI PVS1 guidance).

### 6.1 Mapping the Last Exon-Exon Junction into Mutant Coordinates

For any multi-exon transcript (`exon_count >= 2`):

- In the wild-type CDS, the last exon-exon junction lies immediately 3' of nucleotide:
  ```text
  J_ref = exon[N - 1].cds_end
  ```
- Let the raw DNA edit span reference interval `[edit_start, edit_end]` (for an insertion between `left` and `right`, treat the edit anchor as strictly between `left` and `right`, i.e., upstream of `J_ref` if `left < J_ref`, at the junction if `left == J_ref`, and downstream if `left > J_ref`):
  - **Edit strictly upstream of `J_ref`** (`edit_end < J_ref`, or for non-insertions `edit_end <= J_ref` without crossing `J_ref + 1`):
    ```text
    J_mut = J_ref + delta_nt
    ```
  - **Edit strictly downstream of `J_ref`** (`edit_start > J_ref`):
    ```text
    J_mut = J_ref
    ```
  - **Edit spanning or touching an exon-exon junction** (deletion/delins with `edit_start <= J_k < edit_end`, or insertion directly at `left == J_k`):
    - Set `spans_exon_junction = True` and attach a warning: *"Variant crosses or directly abuts an annotated exon-exon junction; splice-site effects are not modeled in Phase 1 CDS-only analysis."*
    - If it crosses the last junction `J_ref`, compute `J_mut` conservatively by clamping the upstream contribution, and mark the splice-junction warning in `nmd_rationale`.

### 6.2 Distance Formula

Given a detected PTC at 1-based mutant codon `ptc_codon_index`:

- `ptc_start_mut = (ptc_codon_index - 1) * 3 + 1` (1st nucleotide of the PTC)
- `ptc_end_mut = ptc_codon_index * 3` (3rd nucleotide of the PTC)
- For multi-exon transcripts, define the signed nucleotide distance from the 3' end of the PTC to the last exon-exon junction:
  ```text
  d = J_mut - ptc_end_mut
  ```
  - `d > 0`: the entire PTC lies upstream of the last exon-exon junction, with `d` nucleotides separating the stop codon from the junction.
  - `d <= 0`: the PTC either straddles the last exon-exon junction (`ptc_start_mut <= J_mut < ptc_end_mut`) or lies completely inside the last coding exon (`ptc_start_mut > J_mut`).

### 6.3 Decision Precedence and Enum Values

Constants (defined in `backend/app/engine/nmd.py`):
- `NMD_ESCAPE_LOWER_NT = 50`
- `NMD_ESCAPE_UPPER_NT = 55`
- `START_PROXIMAL_WINDOW_NT = 150` (first 150 coding nucleotides, i.e., codons 1 through 50)

The engine evaluates **all four biological escape rules** and records every triggered rule in `result_payload.nmd.escape_rules_triggered`, then assigns the primary `nmd_prediction` using the following deterministic precedence order:

1. **No PTC (`has_ptc == False`)**:
   - Prediction: `NOT_APPLICABLE`
   - Rationale: No premature termination codon is present in the simulated mutant transcript.
2. **Single-exon transcript (`exon_count == 1`)**:
   - Prediction: `NMD_ESCAPE_SINGLE_EXON`
   - Rationale: Transcript contains a single coding exon and therefore has no exon-exon junctions for EJC deposition.
3. **Last-exon escape (`ptc_start_mut > J_mut`, or PTC straddles `J_mut` with `d <= 0`)**:
   - Prediction: `NMD_ESCAPE_LAST_EXON`
   - Rationale: PTC occurs downstream of (or straddling) the last exon-exon junction (`J_mut`), leaving no downstream EJC to trigger NMD.
4. **50-55 nt penultimate-exon rule (`0 < d < 50`)**:
   - Prediction: `NMD_ESCAPE_50_55_RULE`
   - Rationale: PTC lies `d` nt (`< 50` nt) upstream of the last exon-exon junction (`J_mut`), within the distance where the translating ribosome displaces the final EJC.
5. **Start-proximal escape (`ptc_start_mut <= 150`)**:
   - Prediction: `NMD_ESCAPE_START_PROXIMAL`
   - Rationale: PTC lies at CDS position `ptc_start_mut` (`<= 150` nt from the translation initiation codon), where proximity to the start codon and potential downstream translation re-initiation reduce NMD efficiency.
   - *Transparency note*: If a PTC in a short 2-exon transcript triggers both `50_55_RULE` and `START_PROXIMAL`, both flags are listed in `escape_rules_triggered`, while precedence assigns the primary status cleanly.
6. **50-55 nt borderline transition zone (`50 <= d <= 55`)**:
   - Prediction: `NMD_BORDERLINE_50_55_RULE`
   - Rationale: PTC lies `d` nt upstream of the last exon-exon junction, inside the empirical 50-55 nt boundary zone where NMD efficiency is uncertain and manual curator review is recommended.
7. **Canonical NMD activation (`d > 55` and `ptc_start_mut > 150` in a multi-exon transcript)**:
   - Prediction: `NMD_TRIGGERED`
   - Rationale: PTC is located `d` nt (`> 55` nt) upstream of the last exon-exon junction (`J_mut`) and downstream of the 150 nt start-proximal escape window, predicted to trigger EJC-dependent NMD.

### 6.4 NMD Rule Summary Table

| `nmd_prediction` | Biological Condition | `d = J_mut - ptc_end_mut` |
| --- | --- | --- |
| `NOT_APPLICABLE` | `has_ptc == False` | `null` |
| `NMD_ESCAPE_SINGLE_EXON` | `exon_count == 1` | `null` |
| `NMD_ESCAPE_LAST_EXON` | `exon_count >= 2` and `d <= 0` | `<= 0` |
| `NMD_ESCAPE_50_55_RULE` | `exon_count >= 2` and `0 < d < 50` | `1..49` |
| `NMD_ESCAPE_START_PROXIMAL` | `exon_count >= 2`, `d >= 50`, and `ptc_start_mut <= 150` | `>= 50` |
| `NMD_BORDERLINE_50_55_RULE` | `exon_count >= 2`, `50 <= d <= 55`, and `ptc_start_mut > 150` | `50..55` |
| `NMD_TRIGGERED` | `exon_count >= 2`, `d > 55`, and `ptc_start_mut > 150` | `> 55` |

---

## 7. Phase 1 API Contract Overview

All endpoints live under `/api/v1` and exchange JSON validated by Pydantic v2:

| Method | Path | Purpose |
| --- | --- | --- |
| `GET` | `/api/v1/health` | Service liveness, SQLite connectivity, and engine version |
| `GET` | `/api/v1/transcripts` | List stored reference transcripts (with exon count and CDS length) |
| `GET` | `/api/v1/transcripts/{id}` | Retrieve transcript details, CDS sequence, and ordered exons |
| `POST` | `/api/v1/transcripts` | Create a new public or synthetic reference transcript with validated exons |
| `DELETE` | `/api/v1/transcripts/{id}` | Delete a transcript and its cascaded exons and analyses |
| `POST` | `/api/v1/analyses` | Parse and simulate an HGVS `c.` variant against a `transcript_id`, persist (`save: true` by default), and return full trace |
| `GET` | `/api/v1/analyses` | List saved `VariantAnalysis` runs (filterable by `transcript_id`, `nmd_prediction`, `consequence_class`) |
| `GET` | `/api/v1/analyses/{id}` | Retrieve a single saved analysis with its complete `result_payload` |
| `DELETE` | `/api/v1/analyses/{id}` | Delete a saved analysis run |

---

## 8. Seeded Reference Data and Zero-PII Policy

- On first startup, `backend/app/db/seed.py` populates a small set of synthetic and public reference transcripts specifically designed to exercise every Phase 1 code path:
  1. A multi-exon synthetic reference transcript (`SYN_MULTI_EXON.1`, 4 exons, 600 nt CDS) exercising canonical NMD triggering, the 50-55 nt penultimate-exon rule, last-exon escape, and start-proximal escape.
  2. A single-exon synthetic reference transcript (`SYN_SINGLE_EXON.1`, 1 exon, 300 nt CDS) exercising single-exon NMD escape.
  3. A repeat-rich synthetic reference transcript (`SYN_REPEAT_NORM.1`, 3 exons, 450 nt CDS) exercising HGVS 3'-shift normalization for homopolymer deletions, duplications, and frameshifts.
- **Zero patient data / PII**: Schema fields contain strictly biological reference sequences, coordinates, and HGVS notation. There are no user-subject, sample-ID, patient-name, or clinical-case columns anywhere in the data model.

---

## 9. Verification Strategy

- **Backend unit tests (`pytest`)**: Golden test suites covering every HGVS `c.` grammar rule, invalid/out-of-bounds/reference-mismatch rejections, 3'-rule right-shifting, all 64 codons, start-loss, stop-loss, frameshift offset counting, immediate frameshift stop formatting, indel junction-coordinate shifting, and every boundary of the NMD decision table (`d = 49, 50, 55, 56`, `ptc_start_mut = 148, 150, 151`, single-exon, last-exon).
- **Backend integration tests (`pytest` + FastAPI `TestClient`)**: End-to-end persistence and cascade verification against an isolated SQLite database.
- **Code quality**: `ruff check` and `ruff format --check` for Python; TypeScript strict mode (`tsc --noEmit`) and Vite production build checks for the frontend.
