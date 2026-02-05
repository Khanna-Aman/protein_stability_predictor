# main_phase3_b.py
"""
Phase 3B Orchestrator: Engine B - TRIZ Inventor
Generates mutations using TRIZ principles and optional LLM.
"""

import os
import sys
import logging
import pandas as pd

# Add src to path
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from config_lite import CONFIG
from src.engines.engine_b.inventor import TRIZInventor

# Configure logging
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s',
    handlers=[
        logging.StreamHandler(),
        logging.FileHandler(os.path.join(CONFIG.RESULTS_DIR, 'phase3_b.log'))
    ]
)
logger = logging.getLogger(__name__)


def run_phase3_b():
    """
    Executes Phase 3B: TRIZ-based Inventor Engine
    
    Steps:
    1. Load target structure
    2. Run structural audit
    3. Generate mutations using TRIZ (with optional LLM)
    4. Validate and save seeds
    """
    logger.info("=" * 60)
    logger.info("PHASE 3B: ENGINE B - TRIZ INVENTOR")
    logger.info("=" * 60)
    
    CONFIG.ensure_directories()
    
    output_path = os.path.join(CONFIG.DATA_DIR, "processed", "engine_b_seeds.csv")
    
    # Step 1: Check target PDB exists
    logger.info("Step 1: Loading target structure...")
    
    if not os.path.exists(CONFIG.TARGET_PDB_PATH):
        logger.error(f"Target PDB not found: {CONFIG.TARGET_PDB_PATH}")
        logger.info("Run Phase 1 first to download PDB files")
        # Create empty output
        pd.DataFrame(columns=['position', 'wild_type', 'mutation', 'pdb_id', 'chain_id', 'source', 'confidence']).to_csv(output_path, index=False)
        return []
    
    logger.info(f"  Target: {CONFIG.TARGET_PDB_ID}:{CONFIG.TARGET_CHAIN_ID}")
    
    # Step 2: Initialize inventor
    logger.info("Step 2: Initializing TRIZ inventor...")
    
    inventor = TRIZInventor(
        CONFIG.TARGET_PDB_PATH,
        CONFIG.TARGET_CHAIN_ID,
        use_llm=True
    )
    
    if inventor.ollama_available:
        logger.info(f"  LLM available: {CONFIG.LLM_MODEL}")
    else:
        logger.info("  LLM not available - using rule-based mode only")
    
    # Step 3: Generate seeds
    logger.info("Step 3: Generating mutation seeds...")
    
    seeds = inventor.generate_seeds()
    
    logger.info(f"  Generated {len(seeds)} mutation seeds")
    
    # Step 4: Save seeds
    logger.info("Step 4: Saving mutation seeds...")
    
    if seeds:
        df_seeds = pd.DataFrame(seeds)
        df_seeds['pdb_id'] = CONFIG.TARGET_PDB_ID
        df_seeds['chain_id'] = CONFIG.TARGET_CHAIN_ID
        df_seeds.to_csv(output_path, index=False)
    else:
        pd.DataFrame(columns=['position', 'wild_type', 'mutation', 'pdb_id', 'chain_id', 'source', 'confidence']).to_csv(output_path, index=False)
    
    # Summary
    logger.info("=" * 60)
    logger.info("PHASE 3B COMPLETE")
    logger.info("=" * 60)
    logger.info(f"Seeds generated: {len(seeds)}")
    
    # Breakdown by source
    if seeds:
        sources = {}
        for s in seeds:
            sources[s.get('source', 'unknown')] = sources.get(s.get('source', 'unknown'), 0) + 1
        for source, count in sources.items():
            logger.info(f"  - {source}: {count}")
    
    logger.info(f"Output: {output_path}")
    
    return seeds


if __name__ == "__main__":
    run_phase3_b()
