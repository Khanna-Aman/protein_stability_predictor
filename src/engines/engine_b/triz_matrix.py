# src/engines/engine_b/triz_matrix.py
"""
Bio-TRIZ Matrix: Maps engineering contradictions to biophysical solutions.
"""

from typing import Dict, List, Tuple

# Bio-TRIZ Contradiction Matrix
# Maps (improving_parameter, worsening_parameter) -> suggested_principles
BIOTRIZ_MATRIX = {
    ('thermostability', 'flexibility'): [
        'Add rigidity at non-functional loops (Gly→Pro)',
        'Introduce salt bridges at surface',
        'Add disulfide bridges at terminus',
    ],
    ('activity', 'stability'): [
        'Modify residues distant from active site',
        'Preserve catalytic geometry while stabilizing scaffold',
        'Use directed evolution on non-essential regions',
    ],
    ('solubility', 'activity'): [
        'Mutate surface hydrophobics to polars',
        'Preserve active site hydrophobicity',
        'Add charged residues at C-terminus',
    ],
    ('expression', 'stability'): [
        'Optimize codon usage for host',
        'Remove rare codons near N-terminus',
        'Add stabilizing N-terminal tag',
    ],
}

# TRIZ Inventive Principles adapted for proteins
TRIZ_PRINCIPLES = {
    1: {
        'name': 'Segmentation',
        'protein_application': 'Divide protein into independent folding units',
        'mutation_strategy': 'Identify inter-domain linkers and strengthen',
    },
    2: {
        'name': 'Taking Out',
        'protein_application': 'Remove non-essential flexible regions',
        'mutation_strategy': 'Truncate flexible termini or loops',
    },
    10: {
        'name': 'Prior Action',
        'protein_application': 'Pre-organize structure before stress',
        'mutation_strategy': 'Introduce nucleating mutations in folding core',
    },
    15: {
        'name': 'Dynamics',
        'protein_application': 'Allow structure to adapt to conditions',
        'mutation_strategy': 'Engineering allosteric mechanisms',
    },
    35: {
        'name': 'Parameter Changes',
        'protein_application': 'Change physical/chemical state',
        'mutation_strategy': 'Modify charge distribution, hydrophobicity gradients',
    },
    40: {
        'name': 'Composite Materials',
        'protein_application': 'Combine beneficial properties',
        'mutation_strategy': 'Combine stabilizing mutations from different proteins',
    },
}


class TRIZMatrix:
    """
    Provides TRIZ-based reasoning for protein engineering.
    """
    
    @staticmethod
    def get_solutions(improving: str, worsening: str) -> List[str]:
        """
        Gets TRIZ solutions for a contradiction.
        
        Args:
            improving: Parameter to improve (e.g., 'thermostability')
            worsening: Parameter that worsens as side effect (e.g., 'flexibility')
            
        Returns:
            List of suggested solutions
        """
        key = (improving.lower(), worsening.lower())
        return BIOTRIZ_MATRIX.get(key, [
            f"Generic: Identify residues affecting {improving} but not {worsening}",
            "Apply consensus mutations from thermophilic homologs",
        ])
    
    @staticmethod
    def get_principle(principle_num: int) -> Dict:
        """Gets a TRIZ principle by number."""
        return TRIZ_PRINCIPLES.get(principle_num, {
            'name': 'Unknown',
            'protein_application': 'Not defined',
            'mutation_strategy': 'Manual analysis required',
        })
    
    @staticmethod
    def suggest_mutations_for_contradiction(improving: str, worsening: str) -> List[str]:
        """
        Suggests specific mutation types for a given contradiction.
        
        Returns:
            List of mutation type suggestions
        """
        suggestions = []
        
        if 'stability' in improving.lower() or 'thermo' in improving.lower():
            suggestions.extend([
                'Gly→Ala at flexible loops',
                'Gly→Pro at loop-helix junctions',
                'Add salt bridges (Asp-Lys pairs)',
                'Fill cavity voids with Ile/Leu',
            ])
        
        if 'flexibility' in worsening.lower() or 'activity' in worsening.lower():
            suggestions.extend([
                'Avoid mutations near active site',
                'Preserve backbone flexibility at hinge regions',
            ])
        
        return suggestions
