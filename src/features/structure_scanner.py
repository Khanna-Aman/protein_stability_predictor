# src/features/structure_scanner.py
"""
Structure scanning with disk caching for memory efficiency.
Extracts geometric features from PDB structures.
"""

import os
import logging
from typing import Dict, Optional, Tuple
from functools import lru_cache

import numpy as np
from joblib import Memory

import sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from config_lite import CONFIG
from src.physics_engine import BiophysicsEngine

# Configure logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)

# Set up disk cache
memory = Memory(CONFIG.STRUCTURE_CACHE_DIR, verbose=0)


class StructureScanner:
    """
    Scans PDB structures and extracts geometric features with caching.
    Uses joblib Memory for disk-based caching to reduce RAM usage.
    """
    
    def __init__(self, pdb_path: str, chain_id: str):
        """
        Args:
            pdb_path: Path to PDB file
            chain_id: Chain ID to analyze
        """
        self.pdb_path = pdb_path
        self.chain_id = chain_id
        self.physics = BiophysicsEngine()
        
        # Cache RSA map for this structure
        self._rsa_cache = None
    
    def get_rsa_map(self) -> Dict[int, float]:
        """Returns cached RSA map, computing if necessary."""
        if self._rsa_cache is None:
            self._rsa_cache = self.physics.calculate_rsa(self.pdb_path, self.chain_id) or {}
        return self._rsa_cache
    
    def scan_residue(self, pdb_path: str, chain_id: str, res_num: int) -> Dict:
        """
        Scans a single residue for structural features.
        Delegates to standalone cached function to avoid joblib issues with 'self'.
        
        Args:
            pdb_path: Path to PDB file
            chain_id: Chain ID
            res_num: Residue number
            
        Returns:
            dict: Structural features for this residue
        """
        # Use standalone cached function - joblib can't hash 'self' properly
        return get_structure_features_cached(pdb_path, chain_id, res_num)
    
    def get_residue_features(self, res_num: int) -> Dict:
        """
        Gets structural features for a residue (with caching).
        
        Args:
            res_num: Residue number
            
        Returns:
            dict: Feature dictionary
        """
        return get_structure_features_cached(self.pdb_path, self.chain_id, res_num)
    
    def batch_scan(self, residue_nums: list) -> Dict[int, Dict]:
        """
        Scans multiple residues and returns feature dictionaries.
        
        Args:
            residue_nums: List of residue numbers
            
        Returns:
            dict: Mapping of residue number -> feature dict
        """
        results = {}
        
        for res_num in residue_nums:
            results[res_num] = self.get_residue_features(res_num)
        
        return results
    
    def clear_cache(self):
        """Clears the disk cache."""
        memory.clear(warn=False)
        logger.info("Structure scanner cache cleared")


# Utility function for standalone use
@memory.cache  
def get_structure_features_cached(pdb_path: str, chain_id: str, res_num: int) -> Dict:
    """
    Standalone cached function for getting structure features.
    Can be called without instantiating StructureScanner.
    """
    physics = BiophysicsEngine()
    rsa_map = physics.calculate_rsa(pdb_path, chain_id) or {}
    
    return {
        'rsa': rsa_map.get(res_num, 0.5),
        'bfactor': physics.get_bfactor(pdb_path, chain_id, res_num),
        'packing_density': physics.get_neighbors(pdb_path, chain_id, res_num, radius=6.0),
        'residue_type': physics.get_residue_type(pdb_path, chain_id, res_num)
    }
