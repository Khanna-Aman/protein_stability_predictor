# Task List: Protein Stability Pipeline (Lite)

## Completed ✅

### Phase 0: Setup
- [x] Project directory structure
- [x] `config_lite.py` with 16GB optimizations
- [x] `requirements.txt` with pinned versions
- [x] GitHub files (README, LICENSE, CONTRIBUTING, .gitignore)

### Phase 1: Data Ingestion
- [x] `src/ingestion.py` - FireProtDB loader
- [x] `src/physics_engine.py` - Bio.PDB.SASA
- [x] `src/saboteur.py` - Synthetic mutations
- [x] `main_phase1.py` - Orchestrator

### Phase 2: Feature Engineering
- [x] `src/features/properties.py` - AA properties
- [x] `src/features/structure_scanner.py` - Cached scanning
- [x] `src/features/feature_factory.py` - Delta-physics
- [x] `main_phase2.py` - Orchestrator

### Phase 3A: Engine A (RAG)
- [x] `src/engines/engine_a/models.py`
- [x] `src/engines/engine_a/knowledge_base.py`
- [x] `src/engines/engine_a/miner.py`
- [x] `src/engines/engine_a/homology_mapper.py`
- [x] `main_phase3_a.py`

### Phase 3B: Engine B (TRIZ)
- [x] `src/engines/engine_b/triz_matrix.py`
- [x] `src/engines/engine_b/structural_audit.py`
- [x] `src/engines/engine_b/physics_constraints.py`
- [x] `src/engines/engine_b/inventor.py`
- [x] `main_phase3_b.py`

### Phase 3C: Engine C (Consensus)
- [x] `src/engines/engine_c/msa_manager.py`
- [x] `src/engines/engine_c/statistics.py`
- [x] `src/engines/engine_c/generator.py`
- [x] `main_phase3_c.py`

### Phase 4: Evolutionary Optimization
- [x] `src/optimization/surrogate.py`
- [x] `src/optimization/fitness.py`
- [x] `src/optimization/evolution.py`
- [x] `main_phase4.py`

### Phase 5: Validation
- [x] `src/validation/steric_filter.py`
- [x] `src/validation/confidence.py`
- [x] `src/validation/explainability.py`
- [x] `src/validation/visualizer.py`
- [x] `main_phase5.py`

### Master Orchestrator
- [x] `run_all.py`

---

## Pending 📋

- [ ] End-to-end test run
- [ ] Fix any import/dependency issues
- [ ] Create sample output files
