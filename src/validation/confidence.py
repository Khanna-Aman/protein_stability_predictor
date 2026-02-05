# src/validation/confidence.py
"""
Domain of Applicability (DoA) estimation.
Uses k-NN distance to training data to assess prediction confidence.
"""

import os
import logging
from typing import Dict, List, Optional, Tuple

import numpy as np
from sklearn.neighbors import NearestNeighbors

import sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from config_lite import CONFIG

# Configure logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)


class DomainOfApplicability:
    """
    Estimates whether a prediction is within the model's domain.
    Uses k-NN distance to training samples.
    """
    
    def __init__(self, training_features: np.ndarray, k: int = None):
        """
        Args:
            training_features: 2D array of training feature vectors
            k: Number of neighbors to consider
        """
        self.k = k or CONFIG.DOA_NEIGHBORS
        self.training_features = training_features
        
        # Fit k-NN
        self.nn = NearestNeighbors(n_neighbors=self.k, metric='euclidean')
        self.nn.fit(training_features)
        
        # Calculate training set statistics
        self._calc_training_stats()
    
    def _calc_training_stats(self):
        """Calculates distance statistics on training set."""
        # Get k-NN distances for all training samples
        distances, _ = self.nn.kneighbors(self.training_features)
        
        # Average distance to k neighbors
        avg_distances = distances.mean(axis=1)
        
        self.train_mean_dist = np.mean(avg_distances)
        self.train_std_dist = np.std(avg_distances)
        self.train_threshold = self.train_mean_dist + 2 * self.train_std_dist
    
    def estimate_confidence(self, features: np.ndarray) -> Dict:
        """
        Estimates confidence for a prediction.
        
        Args:
            features: 1D or 2D array of query features
            
        Returns:
            dict with 'in_domain', 'confidence', 'distance', 'z_score'
        """
        features = np.atleast_2d(features)
        
        # Get k-NN distances
        distances, indices = self.nn.kneighbors(features)
        avg_distance = distances.mean()
        
        # Calculate z-score
        z_score = (avg_distance - self.train_mean_dist) / (self.train_std_dist + 1e-8)
        
        # In domain if within threshold
        in_domain = avg_distance <= self.train_threshold
        
        # Confidence is inverse of normalized distance
        confidence = max(0, 1 - z_score / 3)  # z=3 -> confidence=0
        
        return {
            'in_domain': in_domain,
            'confidence': float(confidence),
            'distance': float(avg_distance),
            'z_score': float(z_score),
            'threshold': float(self.train_threshold)
        }
    
    def batch_estimate(self, features_list: List[np.ndarray]) -> List[Dict]:
        """Estimates confidence for multiple samples."""
        return [self.estimate_confidence(f) for f in features_list]


class ConfidenceAggregator:
    """
    Aggregates multiple confidence signals into overall confidence.
    """
    
    @staticmethod
    def aggregate(doa_confidence: float, 
                  steric_ok: bool,
                  conservation: float) -> Dict:
        """
        Aggregates different confidence signals.
        
        Args:
            doa_confidence: Domain of Applicability confidence (0-1)
            steric_ok: Whether steric filter passed
            conservation: Conservation score from MSA (0-1)
            
        Returns:
            dict with 'overall_confidence', 'level', 'flags'
        """
        flags = []
        
        # Base confidence is DoA
        confidence = doa_confidence
        
        # Steric failure is a hard flag
        if not steric_ok:
            confidence *= 0.5
            flags.append("STERIC_CLASH")
        
        # Low conservation is a warning
        if conservation < 0.3:
            confidence *= 0.8
            flags.append("LOW_CONSERVATION")
        
        # Determine level
        if confidence >= 0.7:
            level = "HIGH"
        elif confidence >= 0.4:
            level = "MEDIUM"
        else:
            level = "LOW"
        
        return {
            'overall_confidence': float(confidence),
            'level': level,
            'flags': flags,
            'components': {
                'doa': doa_confidence,
                'steric': 1.0 if steric_ok else 0.5,
                'conservation': conservation
            }
        }
