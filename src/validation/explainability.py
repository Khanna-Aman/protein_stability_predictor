# src/validation/explainability.py
"""
SHAP-based explainability for surrogate model predictions.
"""

import os
import logging
from typing import Dict, List, Optional

import numpy as np
import matplotlib
matplotlib.use('Agg')  # Non-interactive backend
import matplotlib.pyplot as plt

try:
    import shap
    SHAP_AVAILABLE = True
except ImportError:
    SHAP_AVAILABLE = False

import sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from config_lite import CONFIG

# Configure logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)


class SHAPExplainer:
    """
    Generates SHAP explanations for surrogate model predictions.
    """
    
    def __init__(self, model, feature_names: List[str], training_data: np.ndarray = None):
        """
        Args:
            model: Trained XGBoost/sklearn model
            feature_names: List of feature column names
            training_data: Background data for SHAP (optional, sample if large)
        """
        if not SHAP_AVAILABLE:
            logger.warning("SHAP not available. Install with: pip install shap")
            self.explainer = None
            return
        
        self.feature_names = feature_names
        self.model = model
        
        # Create SHAP explainer
        if training_data is not None:
            # Sample background if too large
            if len(training_data) > 100:
                idx = np.random.choice(len(training_data), 100, replace=False)
                training_data = training_data[idx]
            
            self.explainer = shap.TreeExplainer(model, training_data)
        else:
            self.explainer = shap.TreeExplainer(model)
    
    def explain(self, features: np.ndarray) -> Dict:
        """
        Generates SHAP explanation for a sample.
        
        Args:
            features: 1D or 2D feature array
            
        Returns:
            dict with 'shap_values', 'base_value', 'top_features'
        """
        if self.explainer is None:
            return {'error': 'SHAP not available'}
        
        features = np.atleast_2d(features)
        
        shap_values = self.explainer.shap_values(features)
        
        # Get top contributing features
        if len(features) == 1:
            sv = shap_values[0]
            base_value = self.explainer.expected_value
            
            # Sort by absolute contribution
            sorted_idx = np.argsort(np.abs(sv))[::-1]
            
            top_features = []
            for i in sorted_idx[:5]:
                top_features.append({
                    'feature': self.feature_names[i],
                    'value': float(features[0, i]),
                    'shap_value': float(sv[i])
                })
            
            return {
                'shap_values': sv.tolist(),
                'base_value': float(base_value),
                'top_features': top_features
            }
        else:
            return {
                'shap_values': shap_values.tolist(),
                'base_value': float(self.explainer.expected_value)
            }
    
    def plot_waterfall(self, features: np.ndarray, save_path: str = None) -> Optional[str]:
        """
        Creates SHAP waterfall plot.
        
        Args:
            features: Feature array for single sample
            save_path: Path to save plot
            
        Returns:
            Path to saved plot or None
        """
        if self.explainer is None:
            return None
        
        features = np.atleast_2d(features)
        shap_values = self.explainer(features)
        
        plt.figure(figsize=(10, 6))
        shap.plots.waterfall(shap_values[0], show=False)
        
        if save_path:
            plt.savefig(save_path, dpi=100, bbox_inches='tight')
            plt.close()
            return save_path
        else:
            path = os.path.join(CONFIG.RESULTS_DIR, "plots", "shap_waterfall.png")
            os.makedirs(os.path.dirname(path), exist_ok=True)
            plt.savefig(path, dpi=100, bbox_inches='tight')
            plt.close()
            return path
    
    def generate_text_explanation(self, explanation: Dict, mutation_str: str) -> str:
        """
        Generates human-readable explanation.
        
        Args:
            explanation: SHAP explanation dict
            mutation_str: Mutation string (e.g., "A45V")
            
        Returns:
            str: Text explanation
        """
        if 'error' in explanation:
            return f"Explanation unavailable: {explanation['error']}"
        
        lines = [f"SHAP Explanation for {mutation_str}:", ""]
        lines.append(f"Base prediction: {explanation['base_value']:.3f}")
        lines.append("")
        lines.append("Top contributing features:")
        
        for tf in explanation.get('top_features', []):
            direction = "↑" if tf['shap_value'] > 0 else "↓"
            lines.append(f"  - {tf['feature']}: {tf['value']:.3f} ({direction} {abs(tf['shap_value']):.3f})")
        
        return "\n".join(lines)
