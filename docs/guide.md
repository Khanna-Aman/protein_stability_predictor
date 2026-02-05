# 🧬 Protein Stability Pipeline - User Guide

> **Lite Version** | 16GB RAM | ~2 minutes | CPU-only

---

## 🚀 Quick Start (Return User)

Since dependencies are already installed, just:

```cmd
cd protein-stability-pipeline
venv\Scripts\activate.bat
python run_all.py
```

---

## 🆕 First-Time Setup

Only run this once:

```cmd
cd protein-stability-pipeline
setup_env.bat
```

This creates `venv/` and installs all dependencies (~5-10 min, ~2GB).

---

## 📊 Pipeline Phases

| Phase | Description | Output |
|-------|-------------|--------|
| **1** | Data Ingestion | `data/pdb/`, `data/raw/mutations.csv` |
| **2** | Feature Engineering | `data/processed/phase2_features.csv` |
| **3A** | Literature RAG | `data/processed/engine_a_seeds.csv` |
| **3B** | TRIZ Inventor | `data/processed/engine_b_seeds.csv` |
| **3C** | MSA Consensus | `data/processed/engine_c_seeds.csv` |
| **4** | NSGA-II Optimization | `results/phase4_candidates.csv` |
| **5** | Validation | `results/FINAL_CANDIDATES_VALIDATED.csv` |

---

## 🎯 Run Individual Phases

```cmd
venv\Scripts\activate.bat
python main_phase1.py
python main_phase2.py
python main_phase3_a.py
python main_phase3_b.py
python main_phase3_c.py
python main_phase4.py
python main_phase5.py
```

---

## 📁 Output

```
results/
├── FINAL_CANDIDATES_VALIDATED.csv   # Main output
├── phase4_candidates.csv
├── pipeline.log
├── viz/*.pml                        # PyMOL scripts
└── plots/*.png                      # SHAP plots
```

---

## ⚙️ Configuration

Edit `config_lite.py`:

```python
TARGET_PDB_ID = "1isp"        # Target protein
TARGET_CHAIN_ID = "A"
PROTECTED_RESIDUES = [57, 102, 195]  # Never mutate
```

---

## 🔧 Troubleshooting

| Issue | Fix |
|-------|-----|
| Python not found | Use `py` instead of `python` |
| Memory error | Reduce `NSGA2_GENERATIONS` in config |
| Ollama not available | Expected - uses rule-based fallback |

---

## 📌 Notes

- No GPU required
- No API keys needed
- No Ollama required (optional)
- Reproducible (seed=42)
