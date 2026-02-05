# src/engines/engine_b/inventor.py
"""
TRIZ-based Inventor using local LLM via Ollama.
Generates mutation suggestions based on structural analysis and TRIZ principles.
Falls back to rule-based suggestions if Ollama is unavailable.
"""

import os
import logging
import json
from typing import Dict, List, Optional

import sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))))
from config_lite import CONFIG

from .triz_matrix import TRIZMatrix
from .structural_audit import StructuralAuditor
from .physics_constraints import PhysicsConstraints

# Configure logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)


class TRIZInventor:
    """
    Generates mutation seeds using TRIZ principles and optional LLM reasoning.
    Uses Ollama for local LLM (free, no API costs).
    """
    
    def __init__(self, pdb_path: str, chain_id: str, use_llm: bool = True):
        """
        Args:
            pdb_path: Path to PDB file
            chain_id: Chain to analyze
            use_llm: Whether to use LLM (requires Ollama)
        """
        self.pdb_path = pdb_path
        self.chain_id = chain_id
        self.use_llm = use_llm
        
        self.auditor = StructuralAuditor(pdb_path, chain_id)
        self.ollama_available = self._check_ollama() if use_llm else False
        
        if use_llm and not self.ollama_available:
            logger.warning("Ollama not available. Using rule-based inventor only.")
    
    def _check_ollama(self) -> bool:
        """Checks if Ollama is running."""
        try:
            import requests
            response = requests.get("http://localhost:11434/api/tags", timeout=2)
            return response.status_code == 200
        except:
            return False
    
    def _query_ollama(self, prompt: str) -> Optional[str]:
        """Queries local Ollama LLM."""
        if not self.ollama_available:
            return None
        
        try:
            import requests
            
            response = requests.post(
                "http://localhost:11434/api/generate",
                json={
                    "model": CONFIG.LLM_MODEL,
                    "prompt": prompt,
                    "stream": False,
                    "options": {
                        "temperature": CONFIG.LLM_TEMPERATURE
                    }
                },
                timeout=60
            )
            
            if response.status_code == 200:
                return response.json().get('response', '')
            else:
                logger.warning(f"Ollama request failed: {response.status_code}")
                return None
                
        except Exception as e:
            logger.warning(f"Ollama query failed: {e}")
            return None
    
    def generate_llm_seeds(self, weak_spots: List[Dict], n_seeds: int = 5) -> List[Dict]:
        """
        Uses LLM to generate mutation seeds from weak spots.
        
        Args:
            weak_spots: List of identified weak spots
            n_seeds: Max number of seeds to generate
            
        Returns:
            List of mutation seed dictionaries
        """
        if not self.ollama_available or not weak_spots:
            return []
        
        # Format weak spots for prompt
        spots_text = "\n".join([
            f"- Position {s['position']}: {s['residue']} ({s['reason']})"
            for s in weak_spots[:10]
        ])
        
        prompt = f"""You are a protein engineer. Analyze these structural weak spots and suggest stabilizing mutations.

WEAK SPOTS:
{spots_text}

TRIZ PRINCIPLE: To improve thermostability while preserving activity, focus on:
1. Replacing flexible glycines with prolines or alanines at non-functional positions
2. Adding rigidity at loop regions distant from active site
3. Filling void spaces with larger hydrophobic residues

For each weak spot, suggest ONE mutation in format: POSITION:WILDTYPE->MUTANT|REASON

Output exactly {n_seeds} mutations, one per line. Example format:
45:G->A|Reduces backbone flexibility at loop
67:A->V|Fills hydrophobic void

/no_think"""
        
        response = self._query_ollama(prompt)
        
        if not response:
            return []
        
        # Parse response
        seeds = []
        
        for line in response.strip().split('\n'):
            line = line.strip()
            if not line or not ':' in line:
                continue
            
            try:
                # Parse format: POSITION:WILDTYPE->MUTANT|REASON
                parts = line.split('|')
                mutation_part = parts[0].strip()
                reason = parts[1].strip() if len(parts) > 1 else "LLM suggestion"
                
                pos_mut = mutation_part.split(':')
                position = int(pos_mut[0])
                
                arrow_parts = pos_mut[1].split('->')
                wt = arrow_parts[0].strip().upper()
                mut = arrow_parts[1].strip().upper()
                
                # Validate single letter codes
                if len(wt) == 1 and len(mut) == 1 and wt in 'ACDEFGHIKLMNPQRSTVWY' and mut in 'ACDEFGHIKLMNPQRSTVWY':
                    seeds.append({
                        'position': position,
                        'wild_type': wt,
                        'mutation': mut,
                        'source': 'engine_b_llm',
                        'reason': reason,
                        'confidence': 0.7
                    })
                    
            except (ValueError, IndexError) as e:
                continue
        
        logger.info(f"LLM generated {len(seeds)} mutation seeds")
        return seeds[:n_seeds]
    
    def generate_rule_based_seeds(self, weak_spots: List[Dict]) -> List[Dict]:
        """
        Generates seeds using rule-based TRIZ logic (no LLM).
        
        Args:
            weak_spots: Identified weak spots
            
        Returns:
            List of mutation seeds
        """
        seeds = []
        
        for spot in weak_spots[:CONFIG.MAX_TRIZ_CANDIDATES]:
            position = spot['position']
            wt = spot['residue']
            suggested = spot.get('suggested_mutations', [])
            
            # Skip protected residues
            if position in CONFIG.PROTECTED_RESIDUES:
                continue
            
            for mut in suggested:
                # Validate with physics constraints
                validation = PhysicsConstraints.validate_mutation(wt, mut)
                
                if validation['valid']:
                    seeds.append({
                        'position': position,
                        'wild_type': wt,
                        'mutation': mut,
                        'source': 'engine_b_rules',
                        'reason': spot['reason'],
                        'confidence': 0.75 if spot['priority'] == 'high' else 0.6
                    })
        
        return seeds
    
    def generate_seeds(self) -> List[Dict]:
        """
        Main method: generates mutation seeds using TRIZ approach.
        
        Returns:
            List of mutation seed dictionaries
        """
        # Run structural audit
        weak_spots = self.auditor.get_weak_spots()
        
        logger.info(f"Structural audit found {len(weak_spots)} weak spots")
        
        seeds = []
        
        # Try LLM first
        if self.use_llm and self.ollama_available:
            llm_seeds = self.generate_llm_seeds(weak_spots)
            seeds.extend(llm_seeds)
        
        # Always add rule-based seeds
        rule_seeds = self.generate_rule_based_seeds(weak_spots)
        seeds.extend(rule_seeds)
        
        # Deduplicate
        seen = set()
        unique = []
        for s in seeds:
            key = (s['position'], s['mutation'])
            if key not in seen:
                seen.add(key)
                unique.append(s)
        
        return unique
