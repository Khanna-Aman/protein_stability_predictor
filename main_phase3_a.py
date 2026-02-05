# main_phase3_a.py
"""
Phase 3A Orchestrator: Engine A - Literature RAG
Retrieves mutations from literature and maps to target protein.
"""

import os
import sys
import logging
import pandas as pd

# Add src to path
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from config_lite import CONFIG
from src.engines.engine_a.knowledge_base import LiteratureKnowledgeBase
from src.engines.engine_a.miner import MutationMiner
from src.engines.engine_a.homology_mapper import HomologyMapper

# Configure logging
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s',
    handlers=[
        logging.StreamHandler(),
        logging.FileHandler(os.path.join(CONFIG.RESULTS_DIR, 'phase3_a.log'))
    ]
)
logger = logging.getLogger(__name__)


def run_phase3_a():
    """
    Executes Phase 3A: Literature-based RAG Engine
    
    Steps:
    1. Initialize or load knowledge base
    2. Query for stability mutations
    3. Extract mutations from results
    4. Validate against target sequence
    5. Save mutation seeds
    """
    logger.info("=" * 60)
    logger.info("PHASE 3A: ENGINE A - LITERATURE RAG")
    logger.info("=" * 60)
    
    CONFIG.ensure_directories()
    
    output_path = os.path.join(CONFIG.DATA_DIR, "processed", "engine_a_seeds.csv")
    
    # Step 1: Initialize knowledge base
    logger.info("Step 1: Initializing knowledge base...")
    
    kb = LiteratureKnowledgeBase()
    
    # If empty, add sample data for demo
    if kb.collection.count() == 0:
        logger.info("  Knowledge base empty, adding sample documents...")
        kb.add_sample_data()
    
    logger.info(f"  Knowledge base contains {kb.collection.count()} documents")
    
    # Step 2: Query for relevant literature
    logger.info("Step 2: Querying literature...")
    
    queries = [
        "thermostable lipase mutation stability",
        "protein stability improvement mutation",
        "stabilizing mutations enzyme",
        "thermal stability amino acid substitution"
    ]
    
    all_results = []
    for query in queries:
        results = kb.query(query, n_results=5)
        all_results.extend(results)
        logger.info(f"  Query '{query[:30]}...' returned {len(results)} results")
    
    # Step 3: Mine mutations from results
    logger.info("Step 3: Mining mutations from literature...")
    
    miner = MutationMiner()
    mined_mutations = []
    
    for result in all_results:
        doc = result.get('document', '')
        source = result.get('metadata', {}).get('source', 'unknown')
        
        mutations = miner.mine_document(doc, source=source)
        mined_mutations.extend(mutations)
    
    logger.info(f"  Mined {len(mined_mutations)} mutation mentions")
    
    # Step 4: Validate against target
    logger.info("Step 4: Validating mutations against target sequence...")
    
    # Check if target PDB exists
    if not os.path.exists(CONFIG.TARGET_PDB_PATH):
        logger.warning(f"Target PDB not found at {CONFIG.TARGET_PDB_PATH}")
        logger.info("  Creating seeds without validation")
        mapper = None
    else:
        mapper = HomologyMapper(CONFIG.TARGET_PDB_PATH, CONFIG.TARGET_CHAIN_ID)
    
    validated_seeds = []
    
    for mut in mined_mutations:
        position = mut['position']
        wt = mut['wild_type']
        mutation = mut['mutation']
        
        # Skip protected residues
        if position in CONFIG.PROTECTED_RESIDUES:
            continue
        
        # Validate if mapper available
        if mapper and not mapper.validate_mutation(position, wt):
            # Try to suggest based on actual target
            actual_wt = mapper.get_target_wt(position)
            if actual_wt and actual_wt != mutation:
                # Create alternative mutation at same position
                validated_seeds.append({
                    'position': position,
                    'wild_type': actual_wt,
                    'mutation': mutation,
                    'source': 'engine_a_inferred',
                    'confidence': 0.6
                })
        else:
            validated_seeds.append({
                'position': position,
                'wild_type': wt,
                'mutation': mutation,
                'source': mut.get('source', 'engine_a'),
                'confidence': 0.8
            })
    
    # Remove duplicates
    seen = set()
    unique_seeds = []
    for s in validated_seeds:
        key = (s['position'], s['wild_type'], s['mutation'])
        if key not in seen:
            seen.add(key)
            unique_seeds.append(s)
    
    logger.info(f"  Validated {len(unique_seeds)} unique mutation seeds")
    
    # Step 5: Save seeds
    logger.info("Step 5: Saving mutation seeds...")
    
    if unique_seeds:
        df_seeds = pd.DataFrame(unique_seeds)
        df_seeds['pdb_id'] = CONFIG.TARGET_PDB_ID
        df_seeds['chain_id'] = CONFIG.TARGET_CHAIN_ID
        df_seeds.to_csv(output_path, index=False)
    else:
        # Create empty file
        pd.DataFrame(columns=['position', 'wild_type', 'mutation', 'pdb_id', 'chain_id', 'source', 'confidence']).to_csv(output_path, index=False)
    
    # Summary
    logger.info("=" * 60)
    logger.info("PHASE 3A COMPLETE")
    logger.info("=" * 60)
    logger.info(f"Seeds generated: {len(unique_seeds)}")
    logger.info(f"Output: {output_path}")
    
    return unique_seeds


if __name__ == "__main__":
    run_phase3_a()
