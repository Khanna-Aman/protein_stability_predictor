# src/engines/engine_a/miner.py
"""
Mutation mining from literature text using regex patterns.
Extracts mutation mentions like A45V, Ala45Val from text.
"""

import re
import logging
from typing import List, Tuple

# Configure logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)


# Amino acid mappings
AA_3_TO_1 = {
    'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C',
    'GLU': 'E', 'GLN': 'Q', 'GLY': 'G', 'HIS': 'H', 'ILE': 'I',
    'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F', 'PRO': 'P',
    'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V'
}

AA_1_TO_3 = {v: k for k, v in AA_3_TO_1.items()}

VALID_AA = set('ACDEFGHIKLMNPQRSTVWY')


class MutationMiner:
    """
    Extracts mutation mentions from text using regex patterns.
    
    Supported formats:
    - A45V (single letter)
    - Ala45Val (three letter)
    - A45 (positional only, infers wild-type)
    """
    
    # Regex patterns for mutation detection
    PATTERNS = [
        # Standard format: A45V
        re.compile(r'\b([ACDEFGHIKLMNPQRSTVWY])(\d{1,4})([ACDEFGHIKLMNPQRSTVWY])\b'),
        
        # Three letter format: Ala45Val
        re.compile(r'\b(Ala|Arg|Asn|Asp|Cys|Glu|Gln|Gly|His|Ile|Leu|Lys|Met|Phe|Pro|Ser|Thr|Trp|Tyr|Val)(\d{1,4})(Ala|Arg|Asn|Asp|Cys|Glu|Gln|Gly|His|Ile|Leu|Lys|Met|Phe|Pro|Ser|Thr|Trp|Tyr|Val)\b', re.IGNORECASE),
        
        # Position mention: "position 45" or "residue 45"
        re.compile(r'\b(?:position|residue|pos\.?|res\.?)\s*(\d{1,4})\b', re.IGNORECASE)
    ]
    
    def extract_mutations(self, text: str) -> List[Tuple[str, int, str]]:
        """
        Extracts mutations from text.
        
        Args:
            text: Input text to mine
            
        Returns:
            List of (wild_type, position, mutation) tuples
        """
        mutations = []
        
        # Pattern 1: Single letter (A45V)
        for match in self.PATTERNS[0].finditer(text):
            wt = match.group(1).upper()
            pos = int(match.group(2))
            mut = match.group(3).upper()
            
            if wt != mut and wt in VALID_AA and mut in VALID_AA:
                mutations.append((wt, pos, mut))
        
        # Pattern 2: Three letter (Ala45Val)
        for match in self.PATTERNS[1].finditer(text):
            wt_3 = match.group(1).upper()
            pos = int(match.group(2))
            mut_3 = match.group(3).upper()
            
            wt = AA_3_TO_1.get(wt_3, '')
            mut = AA_3_TO_1.get(mut_3, '')
            
            if wt and mut and wt != mut:
                mutations.append((wt, pos, mut))
        
        # Remove duplicates while preserving order
        seen = set()
        unique = []
        for m in mutations:
            if m not in seen:
                seen.add(m)
                unique.append(m)
        
        return unique
    
    def extract_positions(self, text: str) -> List[int]:
        """
        Extracts mentioned positions (without full mutation info).
        
        Args:
            text: Input text
            
        Returns:
            List of positions mentioned
        """
        positions = []
        
        for match in self.PATTERNS[2].finditer(text):
            positions.append(int(match.group(1)))
        
        return list(set(positions))
    
    def mine_document(self, document: str, source: str = "unknown") -> List[dict]:
        """
        Mines a document for mutations and returns structured data.
        
        Args:
            document: Text document
            source: Source identifier
            
        Returns:
            List of mutation dictionaries
        """
        mutations = self.extract_mutations(document)
        
        results = []
        for wt, pos, mut in mutations:
            # Extract context (surrounding 50 chars)
            # Find the mutation in text
            patterns = [
                f"{wt}{pos}{mut}",
                f"{AA_1_TO_3.get(wt, 'Xxx')}{pos}{AA_1_TO_3.get(mut, 'Xxx')}"
            ]
            
            context = ""
            for pattern in patterns:
                idx = document.lower().find(pattern.lower())
                if idx != -1:
                    start = max(0, idx - 30)
                    end = min(len(document), idx + len(pattern) + 30)
                    context = document[start:end]
                    break
            
            results.append({
                'wild_type': wt,
                'position': pos,
                'mutation': mut,
                'source': source,
                'context': context
            })
        
        return results
