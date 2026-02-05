# config_lite.py
# 16GB RAM Optimized Configuration for Protein Stability Prediction Pipeline

import os
import random
import numpy as np

class ConfigLite:
    """
    Memory-optimized configuration for 16GB RAM, CPU-only devices.
    All values are tuned to complete full pipeline in ~1-2 hours.
    """
    
    # =========================================================================
    # Project Paths
    # =========================================================================
    PROJECT_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    CODE_DIR = os.path.dirname(os.path.abspath(__file__))
    DATA_DIR = os.path.join(CODE_DIR, "data")
    RESULTS_DIR = os.path.join(CODE_DIR, "results")
    
    # =========================================================================
    # Target Definition (Single Source of Truth)
    # =========================================================================
    TARGET_NAME = "Lipase_A"
    TARGET_PDB_ID = "1isp"
    TARGET_CHAIN_ID = "A"
    
    # Auto-resolved paths
    TARGET_PDB_PATH = os.path.join(DATA_DIR, "pdb", f"pdb{TARGET_PDB_ID}.ent")
    
    # Active site residues - NEVER mutate these
    PROTECTED_RESIDUES = [57, 102, 195]
    
    # =========================================================================
    # Memory Optimization Settings (16GB RAM)
    # =========================================================================
    
    # Phase 1: Data Ingestion
    MAX_PDB_DOWNLOADS = 20          # Reduced from 50
    SYNTHETIC_MUTANTS_PER_PROTEIN = 5   # Reduced from 10
    MAX_WORKERS = 2                  # Fixed, not CPU-1
    
    # Phase 2: Feature Engineering
    STRUCTURE_CACHE_DIR = os.path.join(DATA_DIR, "cache_structure_scanner")
    
    # Phase 3A: RAG Engine
    CHROMA_DB_DIR = os.path.join(DATA_DIR, "chroma_db")
    MAX_RAG_DOCUMENTS = 100         # Bounded for memory
    RAG_TOP_K = 5                   # Results per query
    
    # Phase 3B: TRIZ Inventor
    LLM_MODEL = "qwen3:4b"          # 2.75GB vs 8GB for llama3
    LLM_TEMPERATURE = 0.7
    MAX_TRIZ_CANDIDATES = 10        # Limit LLM calls
    
    # Phase 3C: Consensus Builder
    MSA_DIR = os.path.join(DATA_DIR, "msa")
    CONSENSUS_THRESHOLD = 0.50      # 50% frequency required
    MAX_ENTROPY = 1.5               # Shannon entropy cutoff
    
    # Phase 4: Evolutionary Optimizer
    XGBOOST_ESTIMATORS = 200        # Reduced from 500
    XGBOOST_MAX_DEPTH = 5           # Reduced from 6
    NSGA2_GENERATIONS = 20          # Reduced from 50
    NSGA2_POPULATION = 30           # Reduced from ~100
    NSGA2_BATCH_SIZE = 20           # Reduced from 50
    MODEL_SAVE_DIR = os.path.join(DATA_DIR, "models")
    
    # Phase 5: Validation
    STERIC_TOLERANCE = 0.7          # Angstroms overlap allowed
    DOA_NEIGHBORS = 5               # k-NN for domain check
    
    # =========================================================================
    # Reproducibility
    # =========================================================================
    SEED = 42
    
    @staticmethod
    def set_seed():
        """Sets random seed for reproducibility."""
        random.seed(ConfigLite.SEED)
        np.random.seed(ConfigLite.SEED)
    
    @classmethod
    def ensure_directories(cls):
        """Creates all required directories if they don't exist."""
        directories = [
            cls.DATA_DIR,
            os.path.join(cls.DATA_DIR, "raw"),
            os.path.join(cls.DATA_DIR, "pdb"),
            os.path.join(cls.DATA_DIR, "processed"),
            os.path.join(cls.DATA_DIR, "msa"),
            cls.CHROMA_DB_DIR,
            cls.STRUCTURE_CACHE_DIR,
            cls.MODEL_SAVE_DIR,
            cls.RESULTS_DIR,
            os.path.join(cls.RESULTS_DIR, "plots"),
            os.path.join(cls.RESULTS_DIR, "viz"),
        ]
        for d in directories:
            os.makedirs(d, exist_ok=True)

# Instantiate and initialize
CONFIG = ConfigLite()
CONFIG.set_seed()
CONFIG.ensure_directories()
