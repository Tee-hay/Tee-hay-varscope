# VarScope

VarScope is a long-term, open-source, local-first bioinformatics workbench for parsing HGVS coding-sequence variant notation (`c.`), simulating wild-type versus mutant transcript translation, detecting frameshifts and premature termination codons (PTCs), and predicting nonsense-mediated decay (NMD) against reference transcripts.

VarScope runs entirely on your local machine and operates strictly on public or synthetic reference transcripts and variants. It stores zero patient data and zero personally identifiable information (PII).

## Project Vision

Variant interpretation should not require trusting an opaque pipeline output without being able to inspect every step between a nucleotide change and its predicted protein and transcript-decay consequence. VarScope aims to provide a clean, fast, deterministic, and inspectable workbench that bioinformatics engineers, molecular geneticists, researchers, and educators can run locally, audit end-to-end, and extend over time.

Core design principles:

- **Deterministic**: Identical reference transcripts and HGVS `c.` inputs always yield identical sequence edits, translations, HGVS `p.` descriptions, and NMD predictions.
- **Transparent**: Every prediction exposes the underlying evidence: parsed variant coordinates, 3'-shifted canonical notation, wild-type vs. mutant codon alignment, exact PTC position, distance to the last exon-exon junction, and every NMD escape rule evaluated.
- **Local-first and privacy-safe**: Runs locally against SQLite with no external network dependencies during analysis, and restricts its data model to public reference transcripts (such as RefSeq-style coding sequences) and synthetic test transcripts.
- **Modular**: Pure-Python bioinformatics domain logic is decoupled from HTTP routing, database persistence, and UI rendering so each rule can be independently tested and reused.

## Problem Statement

Modern variant annotation pipelines (such as VEP, SnpEff, or ANNOVAR) are built for high-throughput genomic annotation, but day-to-day variant curation, assay design, and method verification frequently run into friction:

1. **Opaque consequence derivation**: Standard pipelines emit a summary label (`frameshift_variant`, `stop_gained`) without showing the intermediate nucleotide splice, codon-by-codon translation diff, or the exact nucleotide offset from a PTC to the final exon-exon junction.
2. **Discrepancies across tools and transcript models**: Subtle differences in 3'-rule normalization, frameshift stop counting, start-loss handling, or exon-boundary coordinates can produce conflicting HGVS `p.` strings and inconsistent NMD calls across annotators.
3. **NMD edge cases are routinely flattened**: Binary NMD flags often obscure critical biological escape mechanisms, including the 50-55 nt penultimate-exon rule, last-exon escape, single-exon transcript escape, and start-proximal escape. These distinctions directly affect loss-of-function evidence evaluation (for example, ACMG/AMP PVS1 curation).
4. **Heavy setup for focused analysis**: Installing full genome caches and running CLI batch tools is disproportionate when a curator or developer wants to test a handful of `c.` variants against a known reference transcript and inspect the translation interactively.

VarScope addresses this gap by combining a strictly specified, unit-tested biological simulation engine with an interactive local workbench UI and persistent analysis history.

## Tech Stack

### Backend

- **Language**: Python 3.12+
- **Web Framework**: FastAPI
- **ORM and Database**: SQLAlchemy 2.x with SQLite (local-first persistence)
- **Validation and Serialization**: Pydantic v2
- **Testing and Linting**: `pytest` and `ruff`

### Frontend

- **Framework**: React with TypeScript
- **Build Tool**: Vite
- **Styling**: Tailwind CSS

## Roadmap

### Phase 1: Core HGVS `c.` Parser, Translation & Frameshift Engine, NMD Predictor, and Interactive Workbench UI

- Deterministic HGVS coding-sequence (`c.`) parser supporting substitutions, deletions, insertions, duplications, and delins with reference base validation and 3'-rule normalization.
- Wild-type vs. mutant CDS editing and standard genetic code translation engine with 1-based CDS indexing, frameshift detection, PTC detection, and both 3-letter and 1-letter HGVS `p.` generation.
- Transparent NMD prediction engine implementing the 50-55 nt rule upstream of the last exon-exon junction, last-exon escape, single-exon transcript escape, and start-proximal escape.
- Local SQLite persistence for reference transcripts, exon coordinates, and saved analysis runs.
- Interactive web workbench UI for selecting or managing reference transcripts, entering HGVS `c.` variants, inspecting side-by-side codon and protein diffs, and reviewing saved analyses.

### Phase 2: Batch VCF/TSV Variant Ingestion, Exon-Intron Track Visualizer, and ACMG PVS1 Evidence Helper

- Batch upload and processing for synthetic or public TSV and VCF variant tables against stored reference transcripts, with downloadable structured reports (JSON/CSV).
- Interactive exon-intron transcript track visualizer plotting coding exons, exon-exon junctions, variant sites, shifted reading frames, PTC positions, and NMD-sensitive versus NMD-escape zones.
- Guided ACMG/AMP PVS1 evidence helper mapping consequence class, NMD prediction, and exon/transcript structure onto structured PVS1 decision-tree criteria for curation review.

### Phase 3: Alternative Genetic Codes, Selenocysteine Recoding, and Ribosomal Frameshift Modeling

- Support for non-standard NCBI translation tables (including vertebrate mitochondrial and user-selectable genetic codes).
- Selenocysteine (Sec / `U`) recoding rules for in-frame `UGA` codons paired with SECIS-annotated reference transcripts.
- Programmed ribosomal frameshift (`+1` / `-1`) site annotation and dual-frame translation simulation.

## Quick Start (Local Development)

Prerequisites: Python 3.12+ and Node.js 20+.

### 1. Backend Setup, Database Seeding, and API Server

```bash
cd backend
python3 -m venv .venv
.venv/bin/pip install --upgrade pip
.venv/bin/pip install -e ".[dev]"

# Initialize SQLite (WAL mode, foreign keys ON) and seed 4 synthetic reference transcripts
.venv/bin/python seed.py

# Start the FastAPI server on http://127.0.0.1:8000
.venv/bin/uvicorn app.main:app --reload --host 127.0.0.1 --port 8000
```

To wipe local saved analyses and restore the 4 canonical synthetic transcripts at any time:

```bash
cd backend
.venv/bin/python seed.py --reset
```

### 2. Frontend Setup and Workbench UI

In a second terminal:

```bash
cd frontend
npm install
npm run dev
```

Open `http://localhost:5173` in your browser. The Vite dev server automatically proxies `/api` and `/health` requests to `http://127.0.0.1:8000`, and Tab 1 includes 1-click seeded presets covering missense, 3'-shifted repeat deletion, frameshift NMD activation, 50-55 nt borderline PTC, single-exon escape, and start-proximal escape.

### 3. Verification (Tests, Linting, and Typecheck)

```bash
# Backend unit and integration tests + ruff lint
cd backend && .venv/bin/pytest -v && .venv/bin/ruff check .

# Frontend strict TypeScript check and production build
cd frontend && npm run build
```

## Architecture and Documentation

See [ARCHITECTURE.md](ARCHITECTURE.md) for the complete repository layout, SQLite database schema, Phase 1 HGVS `c.` parsing grammar, translation and PTC rules, and NMD prediction specification.

## Project Status

Phase 1 is complete (core HGVS `c.` parser, 3'-rule normalizer, translation/frameshift engine, EJC-based NMD predictor, FastAPI v1 REST API with SQLite persistence, and the 3-tab React + TypeScript workbench UI).

