# src/engines/engine_b/structural_audit.py
"""
Structural audit: Identifies weak spots in protein structure.
Uses B-factors and other metrics to find mutation targets.
"""

import os
import logging
from typing import Dict, List, Tuple, Optional

from Bio.PDB import PDBParser
try:
    from Bio.SeqUtils import seq1 as three_to_one  # Biopython 1.86+
except ImportError:
    from Bio.PDB.Polypeptide import three_to_one  # Older versions
import numpy as np

# Configure logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)


class StructuralAuditor:
    """
    Analyzes protein structure to identify mutation targets.
    """
    
    def __init__(self, pdb_path: str, chain_id: str):
        """
        Args:
            pdb_path: Path to PDB file
            chain_id: Chain to analyze
        """
        self.pdb_path = pdb_path
        self.chain_id = chain_id
        self.parser = PDBParser(QUIET=True)
        
        self._structure = None
        self._chain = None
        self._residue_data = {}
    
    def _load_structure(self):
        """Loads structure if not already loaded."""
        if self._structure is None:
            self._structure = self.parser.get_structure("target", self.pdb_path)
            self._chain = self._structure[0][self.chain_id]
            self._analyze_residues()
    
    def _analyze_residues(self):
        """Pre-analyzes all residues."""
        for residue in self._chain:
            if residue.id[0] != ' ':  # Skip HETATM
                continue
            
            res_num = residue.id[1]
            
            try:
                res_name = three_to_one(residue.get_resname())
            except:
                res_name = 'X'
            
            # Get CA B-factor
            if 'CA' in residue:
                bfactor = residue['CA'].get_bfactor()
            else:
                atoms = list(residue.get_atoms())
                bfactor = sum(a.get_bfactor() for a in atoms) / len(atoms) if atoms else 0
            
            self._residue_data[res_num] = {
                'residue': res_name,
                'bfactor': bfactor,
            }
    
    def get_flexible_regions(self, threshold_percentile: float = 75) -> List[int]:
        """
        Identifies flexible regions based on B-factor.
        
        Args:
            threshold_percentile: Percentile above which residues are considered flexible
            
        Returns:
            List of residue numbers in flexible regions
        """
        self._load_structure()
        
        bfactors = [d['bfactor'] for d in self._residue_data.values()]
        
        if not bfactors:
            return []
        
        threshold = np.percentile(bfactors, threshold_percentile)
        
        flexible = [
            res_num for res_num, data in self._residue_data.items()
            if data['bfactor'] > threshold
        ]
        
        logger.info(f"Found {len(flexible)} flexible residues (B-factor > {threshold:.1f})")
        return flexible
    
    def get_glycines(self) -> List[int]:
        """Returns positions of all glycine residues."""
        self._load_structure()
        
        return [
            res_num for res_num, data in self._residue_data.items()
            if data['residue'] == 'G'
        ]
    
    def get_weak_spots(self) -> List[Dict]:
        """
        Identifies weak spots in the structure.
        Weak spots: high flexibility + glycine/small residues
        
        Returns:
            List of weak spot dictionaries
        """
        self._load_structure()
        
        flexible = set(self.get_flexible_regions())
        glycines = set(self.get_glycines())
        
        weak_spots = []
        
        # Flexible glycines are especially weak
        for res_num in flexible & glycines:
            weak_spots.append({
                'position': res_num,
                'residue': 'G',
                'reason': 'Flexible glycine - entropy hotspot',
                'suggested_mutations': ['A', 'P'],  # Rigidify
                'priority': 'high'
            })
        
        # Other flexible residues
        for res_num in flexible - glycines:
            data = self._residue_data[res_num]
            weak_spots.append({
                'position': res_num,
                'residue': data['residue'],
                'reason': f'High flexibility (B={data["bfactor"]:.1f})',
                'suggested_mutations': self._suggest_rigidifying(data['residue']),
                'priority': 'medium'
            })
        
        return weak_spots
    
    def _suggest_rigidifying(self, current_aa: str) -> List[str]:
        """Suggests mutations that could rigidify a position."""
        if current_aa == 'G':
            return ['A', 'P']
        elif current_aa == 'A':
            return ['V', 'I']
        elif current_aa in 'STCN':
            return ['V', 'I', 'L']
        else:
            return []
    
    def get_audit_summary(self) -> Dict:
        """Returns summary of structural audit."""
        self._load_structure()
        
        bfactors = [d['bfactor'] for d in self._residue_data.values()]
        
        return {
            'total_residues': len(self._residue_data),
            'mean_bfactor': np.mean(bfactors) if bfactors else 0,
            'max_bfactor': np.max(bfactors) if bfactors else 0,
            'glycine_count': len(self.get_glycines()),
            'flexible_regions': len(self.get_flexible_regions()),
            'weak_spots': len(self.get_weak_spots()),
        }
