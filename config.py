# src/config.py
import os
import random
import numpy as np

class Config:
    # Project Paths
    PROJECT_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    DATA_DIR = os.path.join(PROJECT_ROOT, "data")
    RESULTS_DIR = os.path.join(PROJECT_ROOT, "results")
    
    # Target Definition (The Source of Truth)
    TARGET_NAME = "Lipase_A"
    TARGET_PDB_ID = "1isp"
    TARGET_CHAIN_ID = "A"
    
    # Auto-resolved paths
    # Note: BioPython's retrieve_pdb_file usually saves as 'pdb{id}.ent' in the directory
    TARGET_PDB_PATH = os.path.join(DATA_DIR, "pdb", f"pdb{TARGET_PDB_ID}.ent")
    
    # Constraints
    PROTECTED_RESIDUES = [57, 102, 195] # Active site residues to never mutate
    
    # Reproducibility Settings
    SEED = 42

    @staticmethod
    def set_seed():
        """Sets the random seed for Python, NumPy, and potentially others."""
        random.seed(Config.SEED)
        np.random.seed(Config.SEED)
        # If you add PyTorch or TensorFlow later, set their seeds here too
        # torch.manual_seed(Config.SEED)

# Instantiate and set seed immediately upon import
CONFIG = Config()
CONFIG.set_seed()