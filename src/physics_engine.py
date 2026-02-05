# src/physics_engine.py
"""
Biophysics calculations for protein structure analysis.
Uses Biopython's Bio.PDB.SASA instead of FreeSASA for Windows compatibility.
Implements Shrake-Rupley algorithm for solvent accessibility.
"""

import logging
import warnings
from typing import Dict, Optional

import numpy as np
from Bio.PDB import PDBParser, is_aa
from Bio.PDB.SASA import ShrakeRupley
try:
    from Bio.SeqUtils import seq1 as three_to_one  # Biopython 1.86+
except ImportError:
    from Bio.PDB.Polypeptide import three_to_one  # Older versions

# Suppress PDB warnings
warnings.filterwarnings('ignore')

# Configure logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)


class BiophysicsEngine:
    """
    Handles structural calculations: Solvent Accessibility (RSA) and Depth.
    Uses Biopython's ShrakeRupley for SASA calculation (Windows compatible).
    """

    def __init__(self):
        # Standard Max ASA values (Tien et al., 2013) for RSA normalization
        self.MAX_ASA = {
            'A': 121.0, 'R': 265.0, 'N': 187.0, 'D': 187.0, 'C': 148.0,
            'E': 214.0, 'Q': 214.0, 'G': 97.0,  'H': 216.0, 'I': 195.0,
            'L': 191.0, 'K': 230.0, 'M': 203.0, 'F': 228.0, 'P': 154.0,
            'S': 143.0, 'T': 163.0, 'W': 264.0, 'Y': 255.0, 'V': 165.0
        }
        self.parser = PDBParser(QUIET=True)
        self.sasa_calculator = ShrakeRupley()

    def calculate_rsa(self, pdb_path: str, chain_id: str) -> Optional[Dict[int, float]]:
        """
        Calculates Relative Solvent Accessibility (RSA) for a given chain.
        
        Args:
            pdb_path: Path to the .pdb/.ent file.
            chain_id: Chain ID to analyze.
            
        Returns:
            dict: Mapping of residue sequence number (int) -> RSA value (float).
                  Returns None if calculation fails.
        """
        try:
            structure = self.parser.get_structure("target", pdb_path)
            
            # Run Shrake-Rupley algorithm
            self.sasa_calculator.compute(structure, level="R")  # R = residue level
            
            rsa_map = {}
            model = structure[0]  # First model
            
            if chain_id not in model:
                logger.warning(f"Chain {chain_id} not found in {pdb_path}")
                return None

            chain = model[chain_id]
            
            for residue in chain:
                # Skip HETATM (water, ligands, etc.)
                if residue.id[0] != ' ':
                    continue
                
                try:
                    res_name = three_to_one(residue.get_resname())
                    res_id = residue.id[1]
                    
                    # Get SASA from the computed structure
                    # Bio.PDB.SASA stores result in residue.sasa attribute
                    sasa = residue.sasa if hasattr(residue, 'sasa') else 0.0
                    
                    if res_name in self.MAX_ASA and self.MAX_ASA[res_name] > 0:
                        rsa = sasa / self.MAX_ASA[res_name]
                        rsa_map[res_id] = min(rsa, 1.0)  # Cap at 1.0
                    else:
                        rsa_map[res_id] = 0.0  # Unknown residues treat as buried
                        
                except (KeyError, ValueError):
                    # Non-standard residue
                    continue
            
            return rsa_map

        except Exception as e:
            logger.error(f"SASA calculation failed for {pdb_path}: {e}")
            return None

    def get_residue_type(self, pdb_path: str, chain_id: str, res_num: int) -> Optional[str]:
        """Helper to get single letter code of a residue."""
        try:
            structure = self.parser.get_structure("temp", pdb_path)
            model = structure[0]
            
            if chain_id not in model:
                return None
                
            chain = model[chain_id]
            
            # Handle insertion codes by checking (hetfield, resseq, icode)
            for residue in chain:
                if residue.id[1] == res_num and residue.id[0] == ' ':
                    return three_to_one(residue.get_resname())
            
            return None
        except Exception:
            return None

    def get_neighbors(self, pdb_path: str, chain_id: str, res_num: int, 
                      radius: float = 6.0) -> int:
        """
        Counts heavy atoms within radius of a residue (packing density).
        
        Args:
            pdb_path: Path to PDB file
            chain_id: Chain ID
            res_num: Residue number
            radius: Search radius in Angstroms (default 6.0)
            
        Returns:
            int: Number of neighboring residues
        """
        try:
            from Bio.PDB import NeighborSearch
            
            structure = self.parser.get_structure("temp", pdb_path)
            model = structure[0]
            
            if chain_id not in model:
                return 0
                
            chain = model[chain_id]
            
            # Get CA of target residue
            target_residue = None
            for res in chain:
                if res.id[1] == res_num and res.id[0] == ' ':
                    target_residue = res
                    break
            
            if target_residue is None or 'CA' not in target_residue:
                return 0
            
            center = target_residue['CA'].get_coord()
            
            # Get all atoms for neighbor search
            atoms = [atom for atom in chain.get_atoms()]
            ns = NeighborSearch(atoms)
            
            # Find nearby residues
            nearby = ns.search(center, radius, level='R')
            
            # Exclude self
            count = len([r for r in nearby if r.id[1] != res_num])
            
            return count
            
        except Exception as e:
            logger.warning(f"Neighbor search failed: {e}")
            return 0

    def get_bfactor(self, pdb_path: str, chain_id: str, res_num: int) -> float:
        """
        Gets the B-factor (temperature factor) for a residue.
        Higher B-factor = more flexible.
        
        Returns:
            float: Average B-factor of CA atom (or all atoms if CA missing)
        """
        try:
            structure = self.parser.get_structure("temp", pdb_path)
            model = structure[0]
            
            if chain_id not in model:
                return 0.0
                
            chain = model[chain_id]
            
            for residue in chain:
                if residue.id[1] == res_num and residue.id[0] == ' ':
                    if 'CA' in residue:
                        return residue['CA'].get_bfactor()
                    else:
                        # Average of all atoms
                        atoms = list(residue.get_atoms())
                        if atoms:
                            return sum(a.get_bfactor() for a in atoms) / len(atoms)
            
            return 0.0
            
        except Exception:
            return 0.0
