# run_all.py
"""
Master orchestrator: Runs all phases sequentially.
Protein Stability Prediction Pipeline - Lite Version
"""

import os
import sys
import time
import logging

# Add src to path
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from config_lite import CONFIG

# Configure logging
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s',
    handlers=[
        logging.StreamHandler(),
        logging.FileHandler(os.path.join(CONFIG.RESULTS_DIR, 'pipeline.log'))
    ]
)
logger = logging.getLogger(__name__)


def run_all():
    """
    Executes the complete pipeline:
    Phase 1 -> Phase 2 -> Phase 3A -> Phase 3B -> Phase 3C -> Phase 4 -> Phase 5
    """
    start_time = time.time()
    
    logger.info("=" * 70)
    logger.info("PROTEIN STABILITY PREDICTION PIPELINE - LITE VERSION")
    logger.info("=" * 70)
    logger.info(f"Target: {CONFIG.TARGET_PDB_ID}:{CONFIG.TARGET_CHAIN_ID}")
    logger.info(f"Config: 16GB RAM optimized")
    logger.info("=" * 70)
    
    # Ensure directories
    CONFIG.ensure_directories()
    
    phases = [
        ("Phase 1: Data Ingestion", "main_phase1", "run_phase1"),
        ("Phase 2: Feature Engineering", "main_phase2", "run_phase2"),
        ("Phase 3A: Engine A - RAG", "main_phase3_a", "run_phase3_a"),
        ("Phase 3B: Engine B - TRIZ", "main_phase3_b", "run_phase3_b"),
        ("Phase 3C: Engine C - Consensus", "main_phase3_c", "run_phase3_c"),
        ("Phase 4: Evolutionary Optimization", "main_phase4", "run_phase4"),
        ("Phase 5: Validation", "main_phase5", "run_phase5"),
    ]
    
    results = {}
    
    for phase_name, module_name, func_name in phases:
        logger.info("")
        logger.info(f"Starting {phase_name}...")
        phase_start = time.time()
        
        try:
            # Dynamic import
            module = __import__(module_name)
            func = getattr(module, func_name)
            result = func()
            
            phase_time = time.time() - phase_start
            logger.info(f"{phase_name} completed in {phase_time:.1f}s")
            
            results[phase_name] = {
                'status': 'success',
                'time': phase_time,
                'result': result
            }
            
        except Exception as e:
            logger.error(f"{phase_name} FAILED: {e}")
            results[phase_name] = {
                'status': 'failed',
                'error': str(e)
            }
            
            # Continue to next phase (some phases are independent)
            logger.info("Continuing to next phase...")
    
    # Summary
    total_time = time.time() - start_time
    
    logger.info("")
    logger.info("=" * 70)
    logger.info("PIPELINE COMPLETE")
    logger.info("=" * 70)
    logger.info(f"Total runtime: {total_time/60:.1f} minutes")
    logger.info("")
    
    logger.info("Phase Summary:")
    for phase_name, result in results.items():
        status = result['status']
        if status == 'success':
            logger.info(f"  [OK] {phase_name}: {result.get('time', 0):.1f}s")
        else:
            logger.info(f"  [FAIL] {phase_name}: FAILED - {result.get('error', 'Unknown')}")
    
    logger.info("")
    logger.info("Output files:")
    logger.info(f"  - {CONFIG.RESULTS_DIR}/FINAL_CANDIDATES_VALIDATED.csv")
    logger.info(f"  - {CONFIG.RESULTS_DIR}/viz/*.pml (PyMOL scripts)")
    logger.info(f"  - {CONFIG.RESULTS_DIR}/pipeline.log")
    
    return results


if __name__ == "__main__":
    run_all()
