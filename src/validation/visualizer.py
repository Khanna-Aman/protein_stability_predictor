# src/validation/visualizer.py
"""
PyMOL visualization script generator.
Creates scripts for visualizing mutations in 3D structure.
"""

import os
import logging
from typing import Dict, List

import sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from config_lite import CONFIG

# Configure logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)


class PyMOLVisualizer:
    """
    Generates PyMOL scripts for mutation visualization.
    """
    
    def __init__(self, pdb_id: str, chain_id: str):
        """
        Args:
            pdb_id: PDB ID
            chain_id: Chain ID
        """
        self.pdb_id = pdb_id
        self.chain_id = chain_id
    
    def generate_script(self, mutations: List[Dict], output_path: str = None) -> str:
        """
        Generates PyMOL script for visualizing mutations.
        
        Args:
            mutations: List of mutation dicts
            output_path: Path to save script
            
        Returns:
            str: PyMOL script content
        """
        lines = [
            "# PyMOL Visualization Script",
            f"# Generated for {self.pdb_id} chain {self.chain_id}",
            "",
            "# Load structure",
            f"fetch {self.pdb_id}",
            "",
            "# Basic visualization",
            "hide all",
            "show cartoon",
            f"color gray80, chain {self.chain_id}",
            "",
            "# Color active site (protected residues)",
        ]
        
        # Add protected residues
        if CONFIG.PROTECTED_RESIDUES:
            positions = '+'.join(str(p) for p in CONFIG.PROTECTED_RESIDUES)
            lines.extend([
                f"select active_site, chain {self.chain_id} and resi {positions}",
                "show sticks, active_site",
                "color yellow, active_site",
                ""
            ])
        
        # Add mutations
        lines.append("# Highlight mutations")
        
        for i, mut in enumerate(mutations):
            position = mut.get('position', 0)
            wt = mut.get('wild_type', 'X')
            mutation = mut.get('mutation', 'X')
            
            sel_name = f"mut_{i+1}"
            
            lines.extend([
                f"# {wt}{position}{mutation}",
                f"select {sel_name}, chain {self.chain_id} and resi {position}",
                f"show sticks, {sel_name}",
                f"color red, {sel_name}",
                ""
            ])
        
        # Add sphere representation for mutation sites
        lines.extend([
            "# Show mutation sites as spheres",
            "select all_mutations, mut_*",
            "show spheres, all_mutations and name CA",
            "",
            "# Set nice view",
            f"orient chain {self.chain_id}",
            "zoom visible",
            "",
            "# Label mutations",
        ])
        
        for i, mut in enumerate(mutations):
            position = mut.get('position', 0)
            wt = mut.get('wild_type', 'X')
            mutation = mut.get('mutation', 'X')
            label = f"{wt}{position}{mutation}"
            
            lines.append(f"label mut_{i+1} and name CA, \"{label}\"")
        
        lines.extend([
            "",
            "# Final styling",
            "set label_size, 14",
            "set sphere_scale, 0.3",
            "bg_color white",
            "set ray_opaque_background, 1"
        ])
        
        script = '\n'.join(lines)
        
        if output_path:
            os.makedirs(os.path.dirname(output_path), exist_ok=True)
            with open(output_path, 'w') as f:
                f.write(script)
            logger.info(f"PyMOL script saved to {output_path}")
        
        return script
    
    def generate_session_script(self, candidates: List[Dict], output_dir: str = None) -> List[str]:
        """
        Generates scripts for top candidates.
        
        Args:
            candidates: List of candidate dicts with 'mutation_details'
            output_dir: Directory to save scripts
            
        Returns:
            List of script paths
        """
        output_dir = output_dir or os.path.join(CONFIG.RESULTS_DIR, "viz")
        os.makedirs(output_dir, exist_ok=True)
        
        paths = []
        
        for i, candidate in enumerate(candidates[:5]):  # Top 5
            mutations_str = candidate.get('mutations', '')
            
            # Parse mutation string
            mutations = []
            for m_str in mutations_str.split(';'):
                if len(m_str) >= 3:
                    wt = m_str[0]
                    mut = m_str[-1]
                    try:
                        pos = int(m_str[1:-1])
                        mutations.append({
                            'position': pos,
                            'wild_type': wt,
                            'mutation': mut
                        })
                    except ValueError:
                        continue
            
            output_path = os.path.join(output_dir, f"candidate_{i+1}.pml")
            self.generate_script(mutations, output_path)
            paths.append(output_path)
        
        return paths
