# src/saboteur.py
"""
Saboteur Engine: Generates synthetic destabilizing mutations.
Implements physics-aware rules to create "broken" sequences for training data balance.
"""

import logging
import random
from typing import Dict, List, Optional, Tuple

from .physics_engine import BiophysicsEngine

# Configure logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)


class SaboteurEngine:
    """
    Generates synthetic destabilizing mutations using biophysical rules.
    
    Rules implemented:
    1. BURY POLAR: Place charged/polar residues in the hydrophobic core
    2. EXPOSE HYDROPHOBIC: Place large hydrophobic residues on the surface
    3. BREAK PROLINE: Remove prolines from turn regions
    4. HELIX BREAKER: Introduce prolines/glycines into helices
    """
    
    # Amino acid categories
    HYDROPHOBIC = {'A', 'V', 'L', 'I', 'M', 'F', 'W', 'Y', 'P'}
    POLAR = {'S', 'T', 'N', 'Q'}
    CHARGED = {'D', 'E', 'K', 'R', 'H'}
    SMALL = {'G', 'A', 'S'}
    HELIX_BREAKERS = {'P', 'G'}
    
    # Destabilizing substitution rules
    SABOTAGE_RULES = {
        'bury_polar': {
            'trigger': lambda rsa: rsa < 0.25,  # Buried residue
            'from_set': HYDROPHOBIC,
            'to_set': CHARGED | POLAR
        },
        'expose_hydrophobic': {
            'trigger': lambda rsa: rsa > 0.40,  # Surface residue
            'from_set': POLAR | CHARGED | SMALL,
            'to_set': {'L', 'I', 'V', 'F', 'W'}  # Large hydrophobics
        },
        'helix_break': {
            'trigger': lambda rsa: True,  # Any residue (will check context)
            'from_set': set('AELM'),  # Helix formers
            'to_set': HELIX_BREAKERS
        }
    }
    
    def __init__(self, pdb_path: str, chain_id: str, protected_residues: List[int] = None):
        """
        Args:
            pdb_path: Path to the PDB file
            chain_id: Chain ID to mutate
            protected_residues: List of residue numbers to NEVER mutate (e.g., active site)
        """
        self.pdb_path = pdb_path
        self.chain_id = chain_id
        self.protected = set(protected_residues) if protected_residues else set()
        self.physics = BiophysicsEngine()
        
        # Pre-compute RSA for all residues
        self.rsa_map = self.physics.calculate_rsa(pdb_path, chain_id) or {}
        
        if not self.rsa_map:
            logger.warning("No RSA data computed. Saboteur will use random mutations only.")
    
    def _get_wt_residue(self, position: int) -> Optional[str]:
        """Gets the wild-type residue at a position."""
        return self.physics.get_residue_type(self.pdb_path, self.chain_id, position)
    
    def generate_destabilizing_mutation(self, position: int) -> Optional[Tuple[str, str, float]]:
        """
        Generates a single destabilizing mutation at a specific position.
        
        Args:
            position: Residue number to mutate
            
        Returns:
            Tuple of (wild_type, mutation, estimated_ddG) or None if no valid mutation
        """
        if position in self.protected:
            return None
        
        wt = self._get_wt_residue(position)
        if wt is None:
            return None
        
        rsa = self.rsa_map.get(position, 0.5)  # Default to neutral if unknown
        
        # Select applicable sabotage rule
        for rule_name, rule in self.SABOTAGE_RULES.items():
            if not rule['trigger'](rsa):
                continue
            if wt not in rule['from_set']:
                continue
            
            # Find valid target residues
            valid_mutations = rule['to_set'] - {wt}
            if not valid_mutations:
                continue
            
            mutation = random.choice(list(valid_mutations))
            
            # Estimate ddG (positive = destabilizing)
            # More extreme for buried→charged substitutions
            base_ddg = 2.0  # Base destabilization
            
            if rsa < 0.2 and mutation in self.CHARGED:
                base_ddg = 4.0  # Very destabilizing for buried charged
            elif rsa > 0.5 and mutation in self.HYDROPHOBIC:
                base_ddg = 2.5  # Moderate destabilization
            elif mutation in self.HELIX_BREAKERS:
                base_ddg = 3.0  # Helix disruption
            
            # Add noise
            ddg = base_ddg + random.gauss(0, 0.5)
            
            return (wt, mutation, round(ddg, 2))
        
        # Fallback: random destabilizing mutation
        all_aa = set("ACDEFGHIKLMNPQRSTVWY") - {wt}
        mutation = random.choice(list(all_aa))
        ddg = random.uniform(0.5, 3.0)
        
        return (wt, mutation, round(ddg, 2))
    
    def generate_batch(self, n_mutants: int) -> List[Dict]:
        """
        Generates a batch of destabilizing mutations.
        
        Args:
            n_mutants: Number of synthetic mutations to generate
            
        Returns:
            List of mutation dictionaries
        """
        available_positions = [p for p in self.rsa_map.keys() if p not in self.protected]
        
        if not available_positions:
            logger.warning("No available positions for mutation generation")
            return []
        
        mutations = []
        attempts = 0
        max_attempts = n_mutants * 3  # Avoid infinite loops
        
        while len(mutations) < n_mutants and attempts < max_attempts:
            position = random.choice(available_positions)
            result = self.generate_destabilizing_mutation(position)
            
            if result:
                wt, mut, ddg = result
                mutations.append({
                    'pdb_id': self.pdb_path.split('pdb')[-1].split('.')[0],
                    'chain_id': self.chain_id,
                    'position': position,
                    'wild_type': wt,
                    'mutation': mut,
                    'ddG': ddg,
                    'data_type': 'synthetic_destabilizing'
                })
            
            attempts += 1
        
        logger.info(f"Generated {len(mutations)} synthetic destabilizing mutations")
        return mutations
