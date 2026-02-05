# src/engines/engine_c/msa_manager.py
"""
MSA (Multiple Sequence Alignment) manager for consensus design.
Handles coordinate mapping between MSA and PDB positions.
"""

import os
import logging
from typing import Dict, List, Optional, Tuple

# Configure logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)


class MSAManager:
    """
    Manages Multiple Sequence Alignment data.
    Simplified version that works with FASTA-formatted MSA files.
    """
    
    def __init__(self, msa_path: Optional[str] = None):
        """
        Args:
            msa_path: Path to MSA file (FASTA format)
        """
        self.msa_path = msa_path
        self.sequences = {}  # name -> sequence
        self.target_name = None
        self.target_sequence = None
        
        if msa_path and os.path.exists(msa_path):
            self.load_msa(msa_path)
    
    def load_msa(self, path: str) -> bool:
        """
        Loads MSA from FASTA file.
        
        Args:
            path: Path to MSA file
            
        Returns:
            bool: True if loaded successfully
        """
        try:
            self.sequences = {}
            current_name = None
            current_seq = []
            
            with open(path, 'r') as f:
                for line in f:
                    line = line.strip()
                    if line.startswith('>'):
                        if current_name:
                            self.sequences[current_name] = ''.join(current_seq)
                        current_name = line[1:].split()[0]  # First word after >
                        current_seq = []
                    else:
                        current_seq.append(line.upper())
                
                if current_name:
                    self.sequences[current_name] = ''.join(current_seq)
            
            # First sequence is considered target
            if self.sequences:
                self.target_name = list(self.sequences.keys())[0]
                self.target_sequence = self.sequences[self.target_name]
            
            logger.info(f"Loaded MSA with {len(self.sequences)} sequences")
            return True
            
        except Exception as e:
            logger.error(f"Failed to load MSA: {e}")
            return False
    
    def create_mock_msa(self, target_seq: str, n_homologs: int = 10):
        """
        Creates a mock MSA for demo purposes.
        
        Args:
            target_seq: Target sequence
            n_homologs: Number of synthetic homologs to generate
        """
        import random
        
        self.sequences = {'target': target_seq}
        self.target_name = 'target'
        self.target_sequence = target_seq
        
        aa = 'ACDEFGHIKLMNPQRSTVWY'
        
        for i in range(n_homologs):
            # Create homolog with ~80% identity
            mutated = list(target_seq)
            n_mutations = max(1, len(target_seq) // 5)  # 20% mutations
            
            for _ in range(n_mutations):
                pos = random.randint(0, len(mutated) - 1)
                if mutated[pos] != '-':
                    mutated[pos] = random.choice(aa)
            
            self.sequences[f'homolog_{i+1}'] = ''.join(mutated)
        
        logger.info(f"Created mock MSA with {len(self.sequences)} sequences")
    
    def get_column(self, msa_position: int) -> Dict[str, str]:
        """
        Gets aligned residues at a specific MSA column.
        
        Args:
            msa_position: 0-indexed position in MSA
            
        Returns:
            dict: sequence_name -> residue at position
        """
        column = {}
        
        for name, seq in self.sequences.items():
            if msa_position < len(seq):
                column[name] = seq[msa_position]
            else:
                column[name] = '-'
        
        return column
    
    def msa_to_pdb_position(self, msa_pos: int) -> Optional[int]:
        """
        Maps MSA column position to PDB residue number.
        Counts non-gap characters in target.
        
        Args:
            msa_pos: 0-indexed MSA column
            
        Returns:
            PDB position (1-indexed) or None if gap
        """
        if not self.target_sequence or msa_pos >= len(self.target_sequence):
            return None
        
        if self.target_sequence[msa_pos] == '-':
            return None
        
        # Count non-gap positions up to msa_pos
        pdb_pos = 0
        for i in range(msa_pos + 1):
            if self.target_sequence[i] != '-':
                pdb_pos += 1
        
        return pdb_pos
    
    def pdb_to_msa_position(self, pdb_pos: int) -> Optional[int]:
        """
        Maps PDB residue number to MSA column.
        
        Args:
            pdb_pos: 1-indexed PDB position
            
        Returns:
            MSA column (0-indexed) or None if not found
        """
        if not self.target_sequence:
            return None
        
        non_gap_count = 0
        for i, char in enumerate(self.target_sequence):
            if char != '-':
                non_gap_count += 1
                if non_gap_count == pdb_pos:
                    return i
        
        return None
