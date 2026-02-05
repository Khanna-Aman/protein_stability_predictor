# main_phase3_c.py
"""
Phase 3C Orchestrator: Engine C - Consensus Builder
Generates mutations from phylogenetic consensus.
"""

import os
import sys
import logging
import pandas as pd

# Add src to path
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from config_lite import CONFIG
from src.engines.engine_c.generator import ConsensusGenerator

# Configure logging
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s',
    handlers=[
        logging.StreamHandler(),
        logging.FileHandler(os.path.join(CONFIG.RESULTS_DIR, 'phase3_c.log'))
    ]
)
logger = logging.getLogger(__name__)


def run_phase3_c():
    """
    Executes Phase 3C: Consensus-based Seed Generation
    
    Steps:
    1. Load target structure and MSA
    2. Analyze MSA for consensus positions
    3. Generate seeds from consensus differences
    4. Save seeds
    """
    logger.info("=" * 60)
    logger.info("PHASE 3C: ENGINE C - CONSENSUS BUILDER")
    logger.info("=" * 60)
    
    CONFIG.ensure_directories()
    
    output_path = os.path.join(CONFIG.DATA_DIR, "processed", "engine_c_seeds.csv")
    msa_path = os.path.join(CONFIG.MSA_DIR, f"{CONFIG.TARGET_PDB_ID}_msa.fasta")
    
    # Step 1: Check target exists
    logger.info("Step 1: Loading target structure...")
    
    if not os.path.exists(CONFIG.TARGET_PDB_PATH):
        logger.error(f"Target PDB not found: {CONFIG.TARGET_PDB_PATH}")
        pd.DataFrame(columns=['position', 'wild_type', 'mutation', 'pdb_id', 'chain_id', 'source', 'confidence']).to_csv(output_path, index=False)
        return []
    
    logger.info(f"  Target: {CONFIG.TARGET_PDB_ID}:{CONFIG.TARGET_CHAIN_ID}")
    
    # Step 2: Check MSA
    logger.info("Step 2: Loading MSA...")
    
    if os.path.exists(msa_path):
        logger.info(f"  Found MSA: {msa_path}")
    else:
        logger.info("  No MSA found, will use synthetic mock alignment")
        msa_path = None
    
    # Step 3: Generate seeds
    logger.info("Step 3: Analyzing consensus and generating seeds...")
    
    generator = ConsensusGenerator(
        CONFIG.TARGET_PDB_PATH,
        CONFIG.TARGET_CHAIN_ID,
        msa_path
    )
    
    seeds = generator.generate_seeds()
    
    logger.info(f"  Generated {len(seeds)} consensus-based seeds")
    
    # Step 4: Save
    logger.info("Step 4: Saving seeds...")
    
    if seeds:
        df_seeds = pd.DataFrame(seeds)
        df_seeds['pdb_id'] = CONFIG.TARGET_PDB_ID
        df_seeds['chain_id'] = CONFIG.TARGET_CHAIN_ID
        df_seeds.to_csv(output_path, index=False)
    else:
        pd.DataFrame(columns=['position', 'wild_type', 'mutation', 'pdb_id', 'chain_id', 'source', 'confidence']).to_csv(output_path, index=False)
    
    # Summary
    logger.info("=" * 60)
    logger.info("PHASE 3C COMPLETE")
    logger.info("=" * 60)
    logger.info(f"Seeds generated: {len(seeds)}")
    
    if seeds:
        avg_conf = sum(s.get('confidence', 0) for s in seeds) / len(seeds)
        logger.info(f"  Average confidence: {avg_conf:.3f}")
    
    logger.info(f"Output: {output_path}")
    
    return seeds


if __name__ == "__main__":
    run_phase3_c()
