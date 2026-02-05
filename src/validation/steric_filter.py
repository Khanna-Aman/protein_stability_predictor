# src/validation/steric_filter.py
"""
Steric clash filter using coarse-grained atomic radii.
Detects physically impossible mutations based on volume.
"""

import os
import logging
from typing import Dict, List, Optional, Tuple

from Bio.PDB import PDBParser, NeighborSearch
try:
    from Bio.SeqUtils import seq1 as three_to_one  # Biopython 1.86+
except ImportError:
    from Bio.PDB.Polypeptide import three_to_one  # Older versions

# Configure logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)


# Coarse-grained atomic radii (side chain effective radius in Å)
SIDE_CHAIN_RADII = {
    'A': 1.5, 'R': 3.0, 'N': 2.0, 'D': 2.0, 'C': 1.8,
    'E': 2.5, 'Q': 2.5, 'G': 0.5, 'H': 2.5, 'I': 2.2,
    'L': 2.2, 'K': 2.8, 'M': 2.3, 'F': 2.8, 'P': 1.8,
    'S': 1.6, 'T': 1.8, 'W': 3.2, 'Y': 3.0, 'V': 2.0
}


class StericFilter:
    """
    Checks for steric clashes when mutating to a larger residue.
    """
    
    def __init__(self, pdb_path: str, chain_id: str, tolerance: float = 0.7):
        """
        Args:
            pdb_path: Path to PDB file
            chain_id: Chain to analyze
            tolerance: Allowed overlap in Å before clash is reported
        """
        self.pdb_path = pdb_path
        self.chain_id = chain_id
        self.tolerance = tolerance
        self.parser = PDBParser(QUIET=True)
        
        self._structure = None
        self._chain = None
    
    def _load_structure(self):
        """Lazy loads structure."""
        if self._structure is None:
            self._structure = self.parser.get_structure("target", self.pdb_path)
            self._chain = self._structure[0][self.chain_id]
    
    def check_clash(self, position: int, wild_type: str, mutation: str) -> Dict:
        """
        Checks if mutation would cause steric clash.
        
        Args:
            position: Residue number
            wild_type: Wild-type residue
            mutation: Proposed mutation
            
        Returns:
            dict with 'clash', 'severity', 'message'
        """
        self._load_structure()
        
        # Get radii
        wt_radius = SIDE_CHAIN_RADII.get(wild_type, 2.0)
        mut_radius = SIDE_CHAIN_RADII.get(mutation, 2.0)
        
        # If mutation is smaller or same, no clash
        if mut_radius <= wt_radius + 0.1:
            return {
                'clash': False,
                'severity': 0,
                'message': f'Mutation {wild_type}→{mutation} is size-neutral or smaller'
            }
        
        # Find target residue
        target_residue = None
        for res in self._chain:
            if res.id[1] == position and res.id[0] == ' ':
                target_residue = res
                break
        
        if target_residue is None:
            return {
                'clash': False,
                'severity': 0,
                'message': f'Position {position} not found'
            }
        
        # Get CA for neighbor search
        if 'CA' not in target_residue:
            return {
                'clash': False,
                'severity': 0,
                'message': 'No CA atom found'
            }
        
        ca_coord = target_residue['CA'].get_coord()
        
        # Get all atoms
        atoms = list(self._chain.get_atoms())
        ns = NeighborSearch(atoms)
        
        # Search within mutant radius + small buffer
        search_radius = mut_radius + 1.0
        nearby = ns.search(ca_coord, search_radius, level='A')
        
        # Count potential clashes (atoms from other residues)
        clash_count = 0
        for atom in nearby:
            parent = atom.get_parent()
            if parent.id[1] != position:  # Not same residue
                distance = atom - target_residue['CA']
                if distance < (mut_radius - self.tolerance):
                    clash_count += 1
        
        if clash_count > 0:
            severity = min(clash_count / 3, 1.0)  # Normalize to 0-1
            return {
                'clash': True,
                'severity': severity,
                'message': f'Mutation {wild_type}→{mutation} may clash with {clash_count} atoms',
                'clash_count': clash_count
            }
        else:
            return {
                'clash': False,
                'severity': 0,
                'message': f'Mutation {wild_type}→{mutation} appears sterically feasible'
            }
    
    def filter_mutations(self, mutations: List[Dict]) -> Tuple[List[Dict], List[Dict]]:
        """
        Filters a list of mutations, separating valid from clashing.
        
        Args:
            mutations: List of mutation dicts
            
        Returns:
            Tuple of (valid_mutations, clashing_mutations)
        """
        valid = []
        clashing = []
        
        for m in mutations:
            result = self.check_clash(
                m.get('position', 0),
                m.get('wild_type', 'X'),
                m.get('mutation', 'X')
            )
            
            m['steric_check'] = result
            
            if result['clash']:
                clashing.append(m)
            else:
                valid.append(m)
        
        return valid, clashing
