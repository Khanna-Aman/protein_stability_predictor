# main_phase1.py
"""
Phase 1 Orchestrator: Data Ingestion & Domain Mapping
Creates balanced dataset with experimental + synthetic destabilizing mutations.
"""

import os
import sys
import logging
import pandas as pd

# Add src to path
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from config_lite import CONFIG
from src.ingestion import DataIngestor
from src.saboteur import SaboteurEngine

# Configure logging
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s',
    handlers=[
        logging.StreamHandler(),
        logging.FileHandler(os.path.join(CONFIG.RESULTS_DIR, 'phase1.log'))
    ]
)
logger = logging.getLogger(__name__)


def run_phase1():
    """
    Executes Phase 1: Data Ingestion & Saboteur Pipeline
    
    Steps:
    1. Load experimental data (or create mock if not available)
    2. Download PDB structures
    3. Generate synthetic destabilizing mutations
    4. Combine and save balanced dataset
    """
    logger.info("=" * 60)
    logger.info("PHASE 1: DATA INGESTION & DOMAIN MAPPING")
    logger.info("=" * 60)
    
    # Ensure directories exist
    CONFIG.ensure_directories()
    
    raw_path = os.path.join(CONFIG.DATA_DIR, "raw", "fireprot_dataset.csv")
    pdb_dir = os.path.join(CONFIG.DATA_DIR, "pdb")
    output_path = os.path.join(CONFIG.DATA_DIR, "processed", "phase1_dataset.csv")
    
    # Initialize data ingestor
    ingestor = DataIngestor(raw_path, pdb_dir)
    
    # Step 1: Load or create dataset
    logger.info("Step 1: Loading experimental data...")
    
    if os.path.exists(raw_path):
        df_experimental = ingestor.load_fireprot()
    else:
        logger.warning("FireProtDB not found. Creating mock dataset for demo.")
        mock_path = raw_path
        df_experimental = ingestor.create_mock_dataset(mock_path, n_samples=50)
    
    logger.info(f"  Loaded {len(df_experimental)} experimental records")
    
    # Step 2: Download PDB structures
    logger.info("Step 2: Downloading PDB structures...")
    
    unique_pdbs = df_experimental['pdb_id'].unique().tolist()
    
    # Always include target PDB
    if CONFIG.TARGET_PDB_ID not in unique_pdbs:
        unique_pdbs.insert(0, CONFIG.TARGET_PDB_ID)
    
    pdb_paths = ingestor.download_pdbs(
        unique_pdbs, 
        max_downloads=CONFIG.MAX_PDB_DOWNLOADS
    )
    
    logger.info(f"  Downloaded {len(pdb_paths)} structures")
    
    # Step 3: Generate synthetic destabilizing mutations
    logger.info("Step 3: Generating synthetic destabilizing mutations...")
    
    synthetic_mutations = []
    
    for pdb_id, pdb_path in pdb_paths.items():
        # Get chain for this PDB (use target chain or first chain in data)
        if pdb_id == CONFIG.TARGET_PDB_ID:
            chain_id = CONFIG.TARGET_CHAIN_ID
        else:
            # Try to find from experimental data
            chain_matches = df_experimental[df_experimental['pdb_id'] == pdb_id]['chain_id']
            if len(chain_matches) > 0:
                chain_id = chain_matches.iloc[0]
            else:
                chain_id = 'A'  # Default
        
        try:
            saboteur = SaboteurEngine(
                pdb_path, 
                chain_id, 
                protected_residues=CONFIG.PROTECTED_RESIDUES if pdb_id == CONFIG.TARGET_PDB_ID else None
            )
            
            batch = saboteur.generate_batch(n_mutants=CONFIG.SYNTHETIC_MUTANTS_PER_PROTEIN)
            synthetic_mutations.extend(batch)
            
        except Exception as e:
            logger.warning(f"  Saboteur failed for {pdb_id}: {e}")
    
    df_synthetic = pd.DataFrame(synthetic_mutations)
    logger.info(f"  Generated {len(df_synthetic)} synthetic mutations")
    
    # Step 4: Combine and save
    logger.info("Step 4: Combining datasets...")
    
    df_combined = pd.concat([df_experimental, df_synthetic], ignore_index=True)
    
    # Shuffle for training
    df_combined = df_combined.sample(frac=1.0, random_state=CONFIG.SEED).reset_index(drop=True)
    
    # Save
    df_combined.to_csv(output_path, index=False)
    
    # Summary statistics
    logger.info("=" * 60)
    logger.info("PHASE 1 COMPLETE")
    logger.info("=" * 60)
    logger.info(f"Total records: {len(df_combined)}")
    logger.info(f"  - Experimental: {len(df_experimental)}")
    logger.info(f"  - Synthetic: {len(df_synthetic)}")
    logger.info(f"Output: {output_path}")
    
    # Dataset balance
    if 'data_type' in df_combined.columns:
        logger.info("Dataset Balance:")
        for dtype, count in df_combined['data_type'].value_counts().items():
            pct = count / len(df_combined) * 100
            logger.info(f"  - {dtype}: {count} ({pct:.1f}%)")
    
    return df_combined


if __name__ == "__main__":
    run_phase1()
