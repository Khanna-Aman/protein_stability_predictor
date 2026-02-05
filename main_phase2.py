# main_phase2.py
"""
Phase 2 Orchestrator: Biophysical Feature Engineering
Converts mutations from Phase 1 into ML-ready feature vectors.
"""

import os
import sys
import logging
import pandas as pd
import numpy as np

# Add src to path
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from config_lite import CONFIG
from src.features.feature_factory import FeatureFactory

# Configure logging
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s',
    handlers=[
        logging.StreamHandler(),
        logging.FileHandler(os.path.join(CONFIG.RESULTS_DIR, 'phase2.log'))
    ]
)
logger = logging.getLogger(__name__)


def run_phase2():
    """
    Executes Phase 2: Biophysical Feature Engineering
    
    Steps:
    1. Load Phase 1 dataset
    2. Compute features for each mutation
    3. Handle missing values
    4. Save feature matrix
    """
    logger.info("=" * 60)
    logger.info("PHASE 2: BIOPHYSICAL FEATURE ENGINEERING")
    logger.info("=" * 60)
    
    # Ensure directories exist
    CONFIG.ensure_directories()
    
    input_path = os.path.join(CONFIG.DATA_DIR, "processed", "phase1_dataset.csv")
    output_path = os.path.join(CONFIG.DATA_DIR, "processed", "phase2_features.csv")
    pdb_dir = os.path.join(CONFIG.DATA_DIR, "pdb")
    
    # Step 1: Load Phase 1 data
    logger.info("Step 1: Loading Phase 1 dataset...")
    
    if not os.path.exists(input_path):
        raise FileNotFoundError(f"Phase 1 output not found: {input_path}. Run Phase 1 first.")
    
    df = pd.read_csv(input_path)
    logger.info(f"  Loaded {len(df)} records")
    
    # Step 2: Compute features
    logger.info("Step 2: Computing biophysical features...")
    
    factory = FeatureFactory(pdb_dir)
    df_features = factory.process_dataset(df)
    
    # Step 3: Handle missing values
    logger.info("Step 3: Handling missing values...")
    
    feature_cols = factory.FEATURE_NAMES
    missing_before = df_features[feature_cols].isna().sum().sum()
    
    # Fill NaN with column median
    for col in feature_cols:
        if col in df_features.columns:
            median_val = df_features[col].median()
            if pd.isna(median_val):
                median_val = 0.0
            df_features[col] = df_features[col].fillna(median_val)
    
    missing_after = df_features[feature_cols].isna().sum().sum()
    logger.info(f"  Filled {missing_before - missing_after} missing values")
    
    # Step 4: Save
    logger.info("Step 4: Saving feature matrix...")
    
    df_features.to_csv(output_path, index=False)
    
    # Summary
    logger.info("=" * 60)
    logger.info("PHASE 2 COMPLETE")
    logger.info("=" * 60)
    logger.info(f"Total records: {len(df_features)}")
    logger.info(f"Feature columns: {len(feature_cols)}")
    logger.info(f"Output: {output_path}")
    
    # Feature statistics
    logger.info("\nFeature Statistics:")
    for col in feature_cols[:5]:  # Show first 5
        if col in df_features.columns:
            logger.info(f"  {col}: mean={df_features[col].mean():.3f}, std={df_features[col].std():.3f}")
    
    return df_features


if __name__ == "__main__":
    run_phase2()
