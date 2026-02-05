# src/engines/engine_a/homology_mapper.py
"""
Homology-based position mapping using Biopython sequence alignment.
Maps mutation positions from literature to target protein sequence.
"""

import os
import logging
from typing import Dict, List, Optional, Tuple

from Bio import pairwise2
from Bio.pairwise2 import format_alignment
from Bio.PDB import PDBParser
try:
    from Bio.SeqUtils import seq1 as three_to_one  # Biopython 1.86+
except ImportError:
    from Bio.PDB.Polypeptide import three_to_one  # Older versions

# Configure logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)


class HomologyMapper:
    """
    Maps positions between sequences using pairwise alignment.
    Used to transfer literature mutations to target protein.
    """
    
    def __init__(self, target_pdb_path: str, target_chain: str):
        """
        Args:
            target_pdb_path: Path to target PDB file
            target_chain: Chain ID of target protein
        """
        self.target_pdb_path = target_pdb_path
        self.target_chain = target_chain
        self.target_sequence = self._extract_sequence(target_pdb_path, target_chain)
        
        if self.target_sequence:
            logger.info(f"Target sequence loaded: {len(self.target_sequence)} residues")
        else:
            logger.warning("Failed to extract target sequence")
    
    def _extract_sequence(self, pdb_path: str, chain_id: str) -> str:
        """Extracts amino acid sequence from PDB file."""
        try:
            parser = PDBParser(QUIET=True)
            structure = parser.get_structure("temp", pdb_path)
            model = structure[0]
            
            if chain_id not in model:
                return ""
            
            chain = model[chain_id]
            sequence = []
            
            for residue in chain:
                if residue.id[0] == ' ':  # Standard amino acid
                    try:
                        aa = three_to_one(residue.get_resname())
                        sequence.append(aa)
                    except:
                        sequence.append('X')  # Unknown
            
            return ''.join(sequence)
            
        except Exception as e:
            logger.error(f"Sequence extraction failed: {e}")
            return ""
    
    def align_sequences(self, query_seq: str) -> Tuple[str, str, float]:
        """
        Performs pairwise alignment between query and target.
        
        Args:
            query_seq: Query sequence to align
            
        Returns:
            Tuple of (aligned_query, aligned_target, score)
        """
        if not self.target_sequence or not query_seq:
            return ("", "", 0.0)
        
        # Use global alignment
        alignments = pairwise2.align.globalms(
            query_seq, 
            self.target_sequence,
            2,   # Match score
            -1,  # Mismatch penalty
            -2,  # Gap open penalty
            -0.5 # Gap extend penalty
        )
        
        if not alignments:
            return ("", "", 0.0)
        
        best = alignments[0]
        return (best.seqA, best.seqB, best.score)
    
    def map_position(self, query_pos: int, query_seq: str) -> Optional[int]:
        """
        Maps a position from query sequence to target sequence.
        
        Args:
            query_pos: Position in query sequence (1-indexed)
            query_seq: Query sequence
            
        Returns:
            Mapped position in target (1-indexed) or None if no mapping
        """
        aligned_query, aligned_target, score = self.align_sequences(query_seq)
        
        if not aligned_query:
            return None
        
        # Calculate identity
        matches = sum(1 for a, b in zip(aligned_query, aligned_target) if a == b and a != '-')
        identity = matches / len(aligned_query.replace('-', '')) if aligned_query else 0
        
        if identity < 0.3:  # Too low identity, unreliable mapping
            logger.warning(f"Low sequence identity ({identity:.2f}), mapping may be unreliable")
        
        # Map position through alignment
        query_counter = 0
        target_counter = 0
        
        for i in range(len(aligned_query)):
            if aligned_query[i] != '-':
                query_counter += 1
            if aligned_target[i] != '-':
                target_counter += 1
            
            if query_counter == query_pos:
                if aligned_target[i] != '-':
                    return target_counter
                else:
                    return None  # Query position maps to gap
        
        return None
    
    def validate_mutation(self, position: int, expected_wt: str) -> bool:
        """
        Validates that the wild-type at position matches expected.
        
        Args:
            position: Position to check (1-indexed)
            expected_wt: Expected wild-type residue
            
        Returns:
            bool: True if wild-type matches
        """
        if not self.target_sequence:
            return False
        
        if position < 1 or position > len(self.target_sequence):
            return False
        
        actual_wt = self.target_sequence[position - 1]
        return actual_wt == expected_wt
    
    def get_target_wt(self, position: int) -> Optional[str]:
        """Gets wild-type residue at position in target."""
        if not self.target_sequence:
            return None
        
        if position < 1 or position > len(self.target_sequence):
            return None
        
        return self.target_sequence[position - 1]
