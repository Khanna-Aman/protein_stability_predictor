# src/engines/engine_c/generator.py
"""
Consensus-based seed generator.
Identifies mutations from phylogenetic consensus.
"""

import os
import logging
from typing import Dict, List, Optional

from Bio.PDB import PDBParser
try:
    from Bio.SeqUtils import seq1 as three_to_one  # Biopython 1.86+
except ImportError:
    from Bio.PDB.Polypeptide import three_to_one  # Older versions

import sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))))
from config_lite import CONFIG

from .msa_manager import MSAManager
from .statistics import find_consensus_mutations

# Configure logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)


class ConsensusGenerator:
    """
    Generates mutation seeds from MSA consensus analysis.
    """
    
    def __init__(self, pdb_path: str, chain_id: str, msa_path: Optional[str] = None):
        """
        Args:
            pdb_path: Path to target PDB
            chain_id: Chain ID
            msa_path: Path to MSA file (optional, will create mock if not provided)
        """
        self.pdb_path = pdb_path
        self.chain_id = chain_id
        self.msa_path = msa_path
        
        self.target_sequence = self._extract_sequence()
        self.msa = MSAManager(msa_path)
        
        # If no MSA, create mock
        if not self.msa.sequences and self.target_sequence:
            logger.info("No MSA provided, creating mock alignment")
            self.msa.create_mock_msa(self.target_sequence, n_homologs=20)
    
    def _extract_sequence(self) -> str:
        """Extracts sequence from PDB file."""
        try:
            parser = PDBParser(QUIET=True)
            structure = parser.get_structure("target", self.pdb_path)
            chain = structure[0][self.chain_id]
            
            sequence = []
            for residue in chain:
                if residue.id[0] == ' ':
                    try:
                        sequence.append(three_to_one(residue.get_resname()))
                    except:
                        sequence.append('X')
            
            return ''.join(sequence)
            
        except Exception as e:
            logger.error(f"Failed to extract sequence: {e}")
            return ""
    
    def generate_seeds(self) -> List[Dict]:
        """
        Generates mutation seeds from consensus analysis.
        
        Returns:
            List of seed dictionaries
        """
        if not self.msa.sequences:
            logger.warning("No MSA available")
            return []
        
        # Build columns for analysis
        columns = []
        msa_length = len(self.msa.target_sequence) if self.msa.target_sequence else 0
        
        for i in range(msa_length):
            columns.append(self.msa.get_column(i))
        
        # Find consensus mutations
        suggestions = find_consensus_mutations(
            columns,
            target_name=self.msa.target_name,
            min_consensus_freq=CONFIG.CONSENSUS_THRESHOLD,
            max_entropy=CONFIG.MAX_ENTROPY
        )
        
        logger.info(f"Found {len(suggestions)} consensus-based suggestions")
        
        # Convert to seeds with PDB positions
        seeds = []
        
        for sug in suggestions:
            msa_pos = sug['msa_position']
            pdb_pos = self.msa.msa_to_pdb_position(msa_pos)
            
            if pdb_pos is None:
                continue
            
            # Skip protected residues
            if pdb_pos in CONFIG.PROTECTED_RESIDUES:
                continue
            
            seeds.append({
                'position': pdb_pos,
                'wild_type': sug['target_residue'],
                'mutation': sug['consensus_residue'],
                'source': 'engine_c_consensus',
                'confidence': sug['consensus_frequency'] * sug['conservation_score'],
                'entropy': sug['entropy']
            })
        
        return seeds
