# src/optimization/surrogate.py
"""
Surrogate Oracle: XGBoost model for stability prediction.
Trained on Phase 2 features to predict ddG values.
"""

import os
import logging
import pickle
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from sklearn.model_selection import train_test_split
from sklearn.metrics import mean_squared_error, r2_score

try:
    import xgboost as xgb
except ImportError:
    xgb = None

import sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from config_lite import CONFIG

# Configure logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)


class SurrogateOracle:
    """
    XGBoost-based surrogate model for stability prediction.
    Predicts ddG (change in free energy) from feature vectors.
    """
    
    # Features used by the model (from Phase 2)
    FEATURE_COLS = [
        'rsa', 'bfactor', 'packing_density',
        'delta_hydropathy', 'delta_volume', 'delta_charge', 'delta_mass',
        'is_buried', 'is_surface', 'is_flexible',
        'blosum62_score',
        'hydrophobic_in_core', 'charged_in_core', 'hydrophobic_on_surface'
    ]
    
    def __init__(self, model_path: Optional[str] = None):
        """
        Args:
            model_path: Path to saved model (optional)
        """
        if xgb is None:
            raise ImportError("XGBoost not installed. Run: pip install xgboost")
        
        self.model = None
        self.model_path = model_path or os.path.join(CONFIG.MODEL_SAVE_DIR, "xgb_surrogate.json")
        self.is_trained = False
        
        # Load if exists
        if model_path and os.path.exists(model_path):
            self.load(model_path)
    
    def train(self, df: pd.DataFrame, target_col: str = 'ddG') -> Dict:
        """
        Trains the XGBoost model.
        
        Args:
            df: DataFrame with features and target
            target_col: Name of target column
            
        Returns:
            dict: Training metrics
        """
        # Check columns
        missing = [c for c in self.FEATURE_COLS if c not in df.columns]
        if missing:
            raise ValueError(f"Missing feature columns: {missing}")
        
        if target_col not in df.columns:
            raise ValueError(f"Target column '{target_col}' not found")
        
        X = df[self.FEATURE_COLS].values
        y = df[target_col].values
        
        # Handle NaN
        X = np.nan_to_num(X, nan=0.0)
        
        # Split
        X_train, X_test, y_train, y_test = train_test_split(
            X, y, test_size=0.2, random_state=CONFIG.SEED
        )
        
        # Train XGBoost
        self.model = xgb.XGBRegressor(
            n_estimators=CONFIG.XGBOOST_ESTIMATORS,
            max_depth=CONFIG.XGBOOST_MAX_DEPTH,
            learning_rate=0.1,
            random_state=CONFIG.SEED,
            n_jobs=CONFIG.MAX_WORKERS
        )
        
        self.model.fit(X_train, y_train)
        self.is_trained = True
        
        # Evaluate
        y_pred_train = self.model.predict(X_train)
        y_pred_test = self.model.predict(X_test)
        
        metrics = {
            'train_rmse': np.sqrt(mean_squared_error(y_train, y_pred_train)),
            'test_rmse': np.sqrt(mean_squared_error(y_test, y_pred_test)),
            'train_r2': r2_score(y_train, y_pred_train),
            'test_r2': r2_score(y_test, y_pred_test),
            'train_size': len(y_train),
            'test_size': len(y_test)
        }
        
        logger.info(f"Model trained - Test RMSE: {metrics['test_rmse']:.3f}, R²: {metrics['test_r2']:.3f}")
        
        return metrics
    
    def predict(self, features: np.ndarray) -> np.ndarray:
        """
        Predicts ddG for feature vectors.
        
        Args:
            features: 2D array of shape (n_samples, n_features)
            
        Returns:
            1D array of predicted ddG values
        """
        if not self.is_trained:
            raise RuntimeError("Model not trained. Call train() first.")
        
        features = np.nan_to_num(features, nan=0.0)
        return self.model.predict(features)
    
    def predict_single(self, feature_dict: Dict) -> float:
        """
        Predicts ddG for a single mutation.
        
        Args:
            feature_dict: Dictionary with feature values
            
        Returns:
            Predicted ddG
        """
        features = np.array([[feature_dict.get(c, 0.0) for c in self.FEATURE_COLS]])
        return self.predict(features)[0]
    
    def save(self, path: str = None):
        """Saves model to disk."""
        path = path or self.model_path
        os.makedirs(os.path.dirname(path), exist_ok=True)
        
        if self.model:
            self.model.save_model(path)
            logger.info(f"Model saved to {path}")
    
    def load(self, path: str = None):
        """Loads model from disk."""
        path = path or self.model_path
        
        if not os.path.exists(path):
            raise FileNotFoundError(f"Model not found: {path}")
        
        self.model = xgb.XGBRegressor()
        self.model.load_model(path)
        self.is_trained = True
        logger.info(f"Model loaded from {path}")
    
    def get_feature_importance(self) -> Dict[str, float]:
        """Returns feature importance scores."""
        if not self.is_trained:
            return {}
        
        importance = self.model.feature_importances_
        return {col: float(imp) for col, imp in zip(self.FEATURE_COLS, importance)}
