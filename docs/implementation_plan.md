# Implementation Plan: Protein Stability Pipeline (Lite)

## Overview
Memory-efficient (16GB RAM) protein stability prediction pipeline using machine learning and evolutionary optimization.

---

## Architecture

```
┌─────────────────────────────────────────────────────────────────┐
│                        run_all.py                                │
└───────────────────────────┬─────────────────────────────────────┘
                            │
    ┌───────────┬───────────┼───────────┬───────────┬─────────────┐
    ▼           ▼           ▼           ▼           ▼             ▼
┌───────┐ ┌───────┐ ┌─────────────────────────┐ ┌───────┐ ┌───────┐
│Phase 1│ │Phase 2│ │       Phase 3           │ │Phase 4│ │Phase 5│
│Ingest │ │Feature│ │ A(RAG) B(TRIZ) C(MSA)   │ │Evolve │ │Validate│
└───────┘ └───────┘ └─────────────────────────┘ └───────┘ └───────┘
```

---

## Phase Details

### Phase 1: Data Ingestion
- Load FireProtDB or create mock data
- Download PDB structures (max 20 for lite)
- Generate synthetic destabilizing mutations

### Phase 2: Feature Engineering
- Extract structural features (RSA, B-factor, packing)
- Compute delta-physics features (ΔHydropathy, ΔVolume, etc.)
- Build 14-dimensional feature vectors

### Phase 3: Seed Generation (3 Engines)
- **Engine A**: Literature RAG with ChromaDB
- **Engine B**: TRIZ-based reasoning + Ollama LLM (Optional/Mocked in Lite)
- **Engine C**: MSA consensus analysis

### Phase 4: Evolutionary Optimization
- Train XGBoost surrogate model
- NSGA-II multi-objective optimization
- Generate Pareto-optimal mutation sets

### Phase 5: Validation
- Steric clash filter
- Domain of Applicability estimation
- SHAP explainability
- PyMOL visualization scripts

---

## Memory Optimizations

| Original | Lite | Change |
|----------|------|--------|
| 50 PDBs | 20 PDBs | -60% |
| 10 mutants/protein | 5 mutants | -50% |
| Auto workers | 2 fixed | Bounded |
| 50 NSGA-II gens | 20 gens | -60% |
| Memory cache | Disk cache | Swappable |

---

## Dependencies

All free and open-source:
- biopython, pandas, numpy, scikit-learn
- xgboost, deap, chromadb, shap
- sentence-transformers, langchain-community
- Ollama (optional, for LLM features)
