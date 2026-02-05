# src/ingestion.py
"""
Data ingestion module for protein stability datasets.
Handles loading FireProtDB and downloading PDB structures via Biopython.
"""

import os
import logging
from typing import Dict, List, Optional

import pandas as pd
from Bio.PDB import PDBList

# Configure logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)


class DataIngestor:
    """
    Responsible for loading experimental data and downloading PDB structures.
    """
    
    def __init__(self, raw_path: str, pdb_dir: str):
        """
        Args:
            raw_path: Path to the raw dataset CSV (FireProtDB format)
            pdb_dir: Directory to store downloaded PDB files
        """
        self.raw_path = raw_path
        self.pdb_dir = pdb_dir
        
        if not os.path.exists(pdb_dir):
            os.makedirs(pdb_dir)
    
    def load_fireprot(self) -> pd.DataFrame:
        """
        Loads and cleans FireProtDB dataset.
        
        Expected columns: pdb_id, chain_id, position, wild_type, mutated_type, ddG
        
        Returns:
            pd.DataFrame: Cleaned dataset with standardized column names
        """
        if not os.path.exists(self.raw_path):
            raise FileNotFoundError(f"Dataset not found at {self.raw_path}")
        
        df = pd.read_csv(self.raw_path)
        
        # Standardize column names (handle common variants)
        column_mapping = {
            'pdb': 'pdb_id',
            'PDB': 'pdb_id',
            'chain': 'chain_id',
            'Chain': 'chain_id',
            'pos': 'position',
            'Position': 'position',
            'wt': 'wild_type',
            'WT': 'wild_type',
            'wild': 'wild_type',
            'mut': 'mutation',
            'mutant': 'mutation',
            'mutated_type': 'mutation',
            'Mutation': 'mutation',
            'dG': 'ddG',
            'ddg': 'ddG',
            'delta_G': 'ddG',
        }
        
        df = df.rename(columns=column_mapping)
        
        # Ensure required columns exist
        required = ['pdb_id', 'chain_id', 'position', 'wild_type', 'mutation', 'ddG']
        available = [c for c in required if c in df.columns]
        
        if len(available) < len(required):
            missing = set(required) - set(available)
            logger.warning(f"Missing columns: {missing}. Will attempt to proceed.")
        
        df = df[available].dropna()
        df['data_type'] = 'experimental'
        
        # Normalize PDB IDs to lowercase
        if 'pdb_id' in df.columns:
            df['pdb_id'] = df['pdb_id'].str.lower().str.strip()
        
        logger.info(f"Loaded {len(df)} records from {self.raw_path}")
        return df

    def download_pdbs(self, pdb_ids: List[str], max_downloads: int = None) -> Dict[str, str]:
        """
        Downloads PDB files for the list of IDs.
        
        Args:
            pdb_ids: List of PDB IDs to download
            max_downloads: Maximum number to download (for lite version)
            
        Returns:
            dict: Mapping of pdb_id -> local file path
        """
        pdb_list = PDBList()
        
        # Limit downloads for lite version
        if max_downloads:
            pdb_ids = pdb_ids[:max_downloads]
        
        logger.info(f"Downloading {len(pdb_ids)} PDB structures...")
        
        downloaded_paths = {}
        
        for i, pid in enumerate(pdb_ids):
            pid = pid.lower().strip()
            
            # Check if already exists
            expected_path = os.path.join(self.pdb_dir, f"pdb{pid}.ent")
            if os.path.exists(expected_path):
                downloaded_paths[pid] = expected_path
                continue
            
            try:
                # BioPython downloads to pdir
                path = pdb_list.retrieve_pdb_file(
                    pid, 
                    pdir=self.pdb_dir, 
                    file_format='pdb'
                )
                
                if path and os.path.exists(path):
                    downloaded_paths[pid] = path
                    logger.info(f"  [{i+1}/{len(pdb_ids)}] Downloaded {pid}")
                else:
                    logger.warning(f"  [{i+1}/{len(pdb_ids)}] Failed to download {pid}")
                    
            except Exception as e:
                logger.warning(f"  [{i+1}/{len(pdb_ids)}] Error downloading {pid}: {e}")
        
        logger.info(f"Successfully downloaded {len(downloaded_paths)}/{len(pdb_ids)} structures")
        return downloaded_paths

    def create_mock_dataset(self, output_path: str, n_samples: int = 100) -> pd.DataFrame:
        """
        Creates a mock dataset for testing when FireProtDB is not available.
        Uses a single target protein with synthetic mutations.
        
        Args:
            output_path: Where to save the mock dataset
            n_samples: Number of mock samples to generate
            
        Returns:
            pd.DataFrame: Mock dataset
        """
        import random
        import numpy as np
        
        # Use the target from config
        pdb_id = "1isp"
        chain_id = "A"
        
        amino_acids = list("ACDEFGHIKLMNPQRSTVWY")
        
        mock_data = []
        for _ in range(n_samples):
            position = random.randint(1, 200)  # Typical protein length
            wt = random.choice(amino_acids)
            mut = random.choice([aa for aa in amino_acids if aa != wt])
            
            # Generate realistic ddG values
            # Negative = stabilizing, Positive = destabilizing
            ddg = np.random.normal(0.5, 1.5)  # Slight destabilizing bias
            
            mock_data.append({
                'pdb_id': pdb_id,
                'chain_id': chain_id,
                'position': position,
                'wild_type': wt,
                'mutation': mut,
                'ddG': round(ddg, 2),
                'data_type': 'mock'
            })
        
        df = pd.DataFrame(mock_data)
        
        # Save
        os.makedirs(os.path.dirname(output_path), exist_ok=True)
        df.to_csv(output_path, index=False)
        
        logger.info(f"Created mock dataset with {n_samples} samples at {output_path}")
        return df
