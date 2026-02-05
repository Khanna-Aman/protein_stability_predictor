# main_phase4.py
"""
Phase 4 Orchestrator: Evolutionary Refinement
Optimizes mutation sets using NSGA-II with XGBoost surrogate.
"""

import os
import sys
import logging
import pandas as pd
import glob

# Add src to path
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from config_lite import CONFIG
from src.optimization.surrogate import SurrogateOracle
from src.optimization.evolution import EvolutionaryOptimizer
from src.features.feature_factory import FeatureFactory

# Configure logging
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s',
    handlers=[
        logging.StreamHandler(),
        logging.FileHandler(os.path.join(CONFIG.RESULTS_DIR, 'phase4.log'))
    ]
)
logger = logging.getLogger(__name__)


def load_all_seeds() -> list:
    """Loads and merges seeds from all Phase 3 engines."""
    seeds = []
    
    seed_files = [
        'engine_a_seeds.csv',
        'engine_b_seeds.csv',
        'engine_c_seeds.csv'
    ]
    
    for fname in seed_files:
        path = os.path.join(CONFIG.DATA_DIR, "processed", fname)
        if os.path.exists(path):
            df = pd.read_csv(path)
            if len(df) > 0:
                for _, row in df.iterrows():
                    seeds.append({
                        'position': int(row.get('position', 0)),
                        'wild_type': str(row.get('wild_type', 'X')),
                        'mutation': str(row.get('mutation', 'X')),
                        'source': str(row.get('source', fname)),
                        'confidence': float(row.get('confidence', 0.5))
                    })
                logger.info(f"  Loaded {len(df)} seeds from {fname}")
    
    # Deduplicate
    seen = set()
    unique = []
    for s in seeds:
        key = (s['position'], s['wild_type'], s['mutation'])
        if key not in seen:
            seen.add(key)
            unique.append(s)
    
    return unique


def run_phase4():
    """
    Executes Phase 4: Evolutionary Optimization
    
    Steps:
    1. Load training data from Phase 2
    2. Train XGBoost surrogate model
    3. Load seeds from Phase 3
    4. Run NSGA-II optimization
    5. Extract and save top candidates
    """
    logger.info("=" * 60)
    logger.info("PHASE 4: EVOLUTIONARY REFINEMENT")
    logger.info("=" * 60)
    
    CONFIG.ensure_directories()
    
    features_path = os.path.join(CONFIG.DATA_DIR, "processed", "phase2_features.csv")
    output_path = os.path.join(CONFIG.RESULTS_DIR, "phase4_candidates.csv")
    pdb_dir = os.path.join(CONFIG.DATA_DIR, "pdb")
    
    # Step 1: Load training data
    logger.info("Step 1: Loading Phase 2 feature data...")
    
    if not os.path.exists(features_path):
        logger.error(f"Feature data not found: {features_path}")
        logger.info("Run Phase 2 first.")
        return []
    
    df_features = pd.read_csv(features_path)
    logger.info(f"  Loaded {len(df_features)} training samples")
    
    # Step 2: Train surrogate model
    logger.info("Step 2: Training XGBoost surrogate model...")
    
    surrogate = SurrogateOracle()
    metrics = surrogate.train(df_features, target_col='ddG')
    
    logger.info(f"  Test RMSE: {metrics['test_rmse']:.3f}")
    logger.info(f"  Test R²: {metrics['test_r2']:.3f}")
    
    # Save model
    surrogate.save()
    
    # Step 3: Load seeds
    logger.info("Step 3: Loading mutation seeds from Phase 3...")
    
    seeds = load_all_seeds()
    
    if not seeds:
        logger.warning("No seeds found. Creating random seeds for demo.")
        # Create demo seeds
        from src.engines.engine_b.structural_audit import StructuralAuditor
        
        if os.path.exists(CONFIG.TARGET_PDB_PATH):
            auditor = StructuralAuditor(CONFIG.TARGET_PDB_PATH, CONFIG.TARGET_CHAIN_ID)
            weak_spots = auditor.get_weak_spots()
            
            for spot in weak_spots[:10]:
                if spot['suggested_mutations']:
                    seeds.append({
                        'position': spot['position'],
                        'wild_type': spot['residue'],
                        'mutation': spot['suggested_mutations'][0],
                        'source': 'demo',
                        'confidence': 0.5
                    })
    
    logger.info(f"  Total seeds: {len(seeds)}")
    
    if len(seeds) < 3:
        logger.error("Too few seeds for optimization. Run Phase 3 first.")
        return []
    
    # Step 4: Run optimization
    logger.info("Step 4: Running NSGA-II optimization...")
    
    feature_factory = FeatureFactory(pdb_dir)
    
    optimizer = EvolutionaryOptimizer(surrogate, feature_factory, seeds)
    
    pareto_front = optimizer.run(
        n_generations=CONFIG.NSGA2_GENERATIONS,
        population_size=CONFIG.NSGA2_POPULATION
    )
    
    # Step 5: Extract candidates
    logger.info("Step 5: Extracting top candidates...")
    
    candidates = optimizer.get_top_candidates(pareto_front, n=20)
    
    # Save
    df_candidates = pd.DataFrame([
        {
            'rank': c['rank'],
            'mutations': c['mutations'],
            'n_mutations': c['n_mutations'],
            'stability_fitness': c['stability_fitness'],
            'conservation_fitness': c['conservation_fitness']
        }
        for c in candidates
    ])
    
    df_candidates.to_csv(output_path, index=False)
    
    # Summary
    logger.info("=" * 60)
    logger.info("PHASE 4 COMPLETE")
    logger.info("=" * 60)
    logger.info(f"Pareto front size: {len(pareto_front)}")
    logger.info(f"Top candidates saved: {len(candidates)}")
    logger.info(f"Output: {output_path}")
    
    if candidates:
        logger.info("\nTop 5 candidates:")
        for c in candidates[:5]:
            logger.info(f"  #{c['rank']}: {c['mutations']} (stability={c['stability_fitness']:.3f})")
    
    return candidates


if __name__ == "__main__":
    run_phase4()
