# src/features/feature_factory.py
"""
Feature Factory: Converts mutations into ML-ready feature vectors.
Implements Delta-Physics strategy (all features are deltas: mutant - wildtype).
"""

import os
import logging
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

from .properties import HYDROPATHY, VOLUME, CHARGE, MASS, get_blosum62_score
from .structure_scanner import StructureScanner, get_structure_features_cached

# Configure logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)


class FeatureFactory:
    """
    Builds feature vectors for protein mutations.
    
    Feature categories:
    1. Geometric: RSA, packing density, B-factor
    2. Physicochemical deltas: hydropathy, volume, charge, mass
    3. Evolutionary: BLOSUM62 score
    """
    
    FEATURE_NAMES = [
        # Geometric features (from structure)
        'rsa',
        'bfactor',
        'packing_density',
        # Physicochemical deltas (mutant - wild)
        'delta_hydropathy',
        'delta_volume',
        'delta_charge',
        'delta_mass',
        # Derived geometric
        'is_buried',      # RSA < 0.25
        'is_surface',     # RSA > 0.40
        'is_flexible',    # B-factor > mean + std
        # Evolutionary
        'blosum62_score',
        # Interaction features
        'hydrophobic_in_core',   # Hydrophobic mutant in buried position
        'charged_in_core',       # Charged mutant in buried position (bad)
        'hydrophobic_on_surface', # Hydrophobic mutant on surface (bad)
    ]
    
    def __init__(self, pdb_dir: str):
        """
        Args:
            pdb_dir: Directory containing PDB files
        """
        self.pdb_dir = pdb_dir
        self._scanners = {}  # Cache of StructureScanner objects
    
    def _get_scanner(self, pdb_id: str, chain_id: str) -> Optional[StructureScanner]:
        """Gets or creates a StructureScanner for a PDB."""
        key = (pdb_id, chain_id)
        
        if key not in self._scanners:
            # Find PDB file
            pdb_path = os.path.join(self.pdb_dir, f"pdb{pdb_id}.ent")
            
            if not os.path.exists(pdb_path):
                # Try alternative naming
                pdb_path = os.path.join(self.pdb_dir, f"{pdb_id}.pdb")
            
            if not os.path.exists(pdb_path):
                logger.warning(f"PDB file not found for {pdb_id}")
                return None
            
            self._scanners[key] = StructureScanner(pdb_path, chain_id)
        
        return self._scanners[key]
    
    def compute_features(self, pdb_id: str, chain_id: str, position: int,
                         wild_type: str, mutation: str) -> Optional[Dict[str, float]]:
        """
        Computes feature vector for a single mutation.
        
        Args:
            pdb_id: PDB identifier
            chain_id: Chain ID
            position: Residue position
            wild_type: Wild-type amino acid (single letter)
            mutation: Mutant amino acid (single letter)
            
        Returns:
            dict: Feature dictionary or None if computation fails
        """
        scanner = self._get_scanner(pdb_id, chain_id)
        
        if scanner is None:
            return None
        
        try:
            # Get structural features
            struct_features = scanner.get_residue_features(position)
            
            rsa = struct_features.get('rsa', 0.5)
            bfactor = struct_features.get('bfactor', 30.0)
            packing = struct_features.get('packing_density', 10)
            
            # Physicochemical deltas
            delta_hydropathy = HYDROPATHY.get(mutation, 0) - HYDROPATHY.get(wild_type, 0)
            delta_volume = VOLUME.get(mutation, 0) - VOLUME.get(wild_type, 0)
            delta_charge = CHARGE.get(mutation, 0) - CHARGE.get(wild_type, 0)
            delta_mass = MASS.get(mutation, 0) - MASS.get(wild_type, 0)
            
            # Boolean features
            is_buried = 1.0 if rsa < 0.25 else 0.0
            is_surface = 1.0 if rsa > 0.40 else 0.0
            is_flexible = 1.0 if bfactor > 40.0 else 0.0
            
            # Evolutionary score
            blosum_score = get_blosum62_score(wild_type, mutation)
            
            # Interaction features (potential penalties)
            is_mut_hydrophobic = mutation in 'AILMFVWY'
            is_mut_charged = mutation in 'DEKR'
            
            hydrophobic_in_core = 1.0 if (is_mut_hydrophobic and is_buried) else 0.0
            charged_in_core = 1.0 if (is_mut_charged and is_buried) else 0.0
            hydrophobic_on_surface = 1.0 if (is_mut_hydrophobic and is_surface) else 0.0
            
            return {
                'rsa': rsa,
                'bfactor': bfactor,
                'packing_density': packing,
                'delta_hydropathy': delta_hydropathy,
                'delta_volume': delta_volume,
                'delta_charge': delta_charge,
                'delta_mass': delta_mass,
                'is_buried': is_buried,
                'is_surface': is_surface,
                'is_flexible': is_flexible,
                'blosum62_score': float(blosum_score),
                'hydrophobic_in_core': hydrophobic_in_core,
                'charged_in_core': charged_in_core,
                'hydrophobic_on_surface': hydrophobic_on_surface,
            }
            
        except Exception as e:
            logger.warning(f"Feature computation failed for {pdb_id}:{chain_id}:{position}: {e}")
            return None
    
    def process_dataset(self, df: pd.DataFrame) -> pd.DataFrame:
        """
        Processes entire dataset and adds feature columns.
        
        Args:
            df: DataFrame with pdb_id, chain_id, position, wild_type, mutation columns
            
        Returns:
            pd.DataFrame: Original data with feature columns added
        """
        logger.info(f"Computing features for {len(df)} mutations...")
        
        feature_rows = []
        success_count = 0
        
        for idx, row in df.iterrows():
            features = self.compute_features(
                pdb_id=row['pdb_id'],
                chain_id=row['chain_id'],
                position=row['position'],
                wild_type=row['wild_type'],
                mutation=row['mutation']
            )
            
            if features:
                feature_rows.append({**row.to_dict(), **features})
                success_count += 1
            else:
                # Add with NaN features
                nan_features = {name: np.nan for name in self.FEATURE_NAMES}
                feature_rows.append({**row.to_dict(), **nan_features})
            
            if (idx + 1) % 50 == 0:
                logger.info(f"  Processed {idx + 1}/{len(df)} mutations...")
        
        result_df = pd.DataFrame(feature_rows)
        
        logger.info(f"Feature computation complete: {success_count}/{len(df)} successful")
        
        return result_df
