# src/engines/engine_c/statistics.py
"""
Statistical calculations for MSA-based consensus design.
Implements Shannon entropy and frequency calculations.
"""

import math
from typing import Dict, List, Tuple
from collections import Counter


def calculate_frequency(column: Dict[str, str]) -> Dict[str, float]:
    """
    Calculates amino acid frequencies in an MSA column.
    
    Args:
        column: dict of sequence_name -> residue
        
    Returns:
        dict of residue -> frequency (0-1)
    """
    # Exclude gaps from frequency calculation
    residues = [r for r in column.values() if r != '-']
    
    if not residues:
        return {}
    
    counts = Counter(residues)
    total = len(residues)
    
    return {aa: count / total for aa, count in counts.items()}


def calculate_shannon_entropy(column: Dict[str, str]) -> float:
    """
    Calculates Shannon entropy for an MSA column.
    Lower entropy = more conserved position.
    
    Args:
        column: dict of sequence_name -> residue
        
    Returns:
        float: Shannon entropy (0 = fully conserved, ~4.3 max = random)
    """
    frequencies = calculate_frequency(column)
    
    if not frequencies:
        return 0.0
    
    entropy = 0.0
    for freq in frequencies.values():
        if freq > 0:
            entropy -= freq * math.log2(freq)
    
    return entropy


def get_consensus_residue(column: Dict[str, str], threshold: float = 0.5) -> Tuple[str, float]:
    """
    Gets the consensus residue for a column.
    
    Args:
        column: dict of sequence_name -> residue
        threshold: Minimum frequency to be considered consensus
        
    Returns:
        Tuple of (residue, frequency) or ('X', 0) if no consensus
    """
    frequencies = calculate_frequency(column)
    
    if not frequencies:
        return ('X', 0.0)
    
    # Find most frequent
    max_aa = max(frequencies.items(), key=lambda x: x[1])
    
    if max_aa[1] >= threshold:
        return max_aa
    else:
        return ('X', max_aa[1])


def calculate_conservation_score(column: Dict[str, str]) -> float:
    """
    Calculates a conservation score (0-1, higher = more conserved).
    Based on inverse of normalized entropy.
    
    Args:
        column: MSA column
        
    Returns:
        float: Conservation score (0-1)
    """
    max_entropy = 4.322  # log2(20) for 20 amino acids
    entropy = calculate_shannon_entropy(column)
    
    return 1.0 - (entropy / max_entropy)


def find_consensus_mutations(msa_columns: List[Dict[str, str]], 
                              target_name: str,
                              min_consensus_freq: float = 0.5,
                              max_entropy: float = 1.5) -> List[Dict]:
    """
    Finds positions where consensus differs from target.
    These are potential stabilizing mutations.
    
    Args:
        msa_columns: List of MSA column dicts
        target_name: Name of target sequence
        min_consensus_freq: Minimum frequency for consensus
        max_entropy: Maximum allowed entropy (ensures clear signal)
        
    Returns:
        List of mutation suggestion dicts
    """
    suggestions = []
    
    for i, column in enumerate(msa_columns):
        target_residue = column.get(target_name, '-')
        
        if target_residue == '-':
            continue
        
        entropy = calculate_shannon_entropy(column)
        
        if entropy > max_entropy:
            continue  # Too variable, no clear signal
        
        consensus, freq = get_consensus_residue(column, min_consensus_freq)
        
        # If consensus differs from target and is well-defined
        if consensus != 'X' and consensus != target_residue:
            suggestions.append({
                'msa_position': i,
                'target_residue': target_residue,
                'consensus_residue': consensus,
                'consensus_frequency': freq,
                'entropy': entropy,
                'conservation_score': calculate_conservation_score(column)
            })
    
    return suggestions
