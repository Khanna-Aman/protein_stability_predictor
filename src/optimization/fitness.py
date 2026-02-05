# src/optimization/fitness.py
"""
Fitness functions for evolutionary optimization.
Implements physics damper and epistasis penalty.
"""

import math
from typing import Dict, List, Tuple
import numpy as np


def physics_damper(raw_ddg: float, saturation: float = 5.0) -> float:
    """
    Applies tanh saturation to prevent unrealistic ddG predictions.
    Maps extreme values to reasonable range.
    
    Args:
        raw_ddg: Raw ddG prediction (can be extreme)
        saturation: Maximum absolute value
        
    Returns:
        float: Damped ddG in range [-saturation, saturation]
    """
    return saturation * math.tanh(raw_ddg / saturation)


def epistasis_penalty(positions: List[int], penalty_per_close_pair: float = 0.5, 
                      close_threshold: int = 5) -> float:
    """
    Penalizes multiple mutations at nearby positions.
    Nearby mutations often have epistatic interactions that are hard to predict.
    
    Args:
        positions: List of mutation positions
        penalty_per_close_pair: Penalty per pair of close mutations
        close_threshold: Distance below which mutations are considered close
        
    Returns:
        float: Epistasis penalty (positive = destabilizing)
    """
    if len(positions) <= 1:
        return 0.0
    
    penalty = 0.0
    sorted_pos = sorted(positions)
    
    for i in range(len(sorted_pos) - 1):
        distance = sorted_pos[i + 1] - sorted_pos[i]
        if distance <= close_threshold:
            penalty += penalty_per_close_pair
    
    return penalty


def calculate_fitness(ddg_predictions: List[float], 
                      conservation_scores: List[float],
                      positions: List[int],
                      weights: Dict[str, float] = None) -> Tuple[float, float]:
    """
    Calculates fitness for a mutation set (multi-objective).
    
    Objective 1: Stability (negative ddG = stabilizing)
    Objective 2: Conservation (evolutionary safety)
    
    Args:
        ddg_predictions: Predicted ddG for each mutation
        conservation_scores: Conservation score (0-1) for each position
        positions: Mutation positions
        weights: Optional weight adjustments
        
    Returns:
        Tuple of (stability_fitness, conservation_fitness)
    """
    weights = weights or {'stability': 1.0, 'conservation': 1.0, 'epistasis': 0.5}
    
    if not ddg_predictions:
        return (0.0, 0.0)
    
    # Stability: sum of damped ddG predictions (negative = good)
    # We want to MINIMIZE ddG, so stability_fitness = -ddG (maximize negative ddG)
    total_ddg = sum(physics_damper(ddg) for ddg in ddg_predictions)
    epistasis = epistasis_penalty(positions)
    
    stability_fitness = -(total_ddg + epistasis * weights['epistasis'])
    
    # Conservation: average conservation (higher = more likely safe)
    avg_conservation = np.mean(conservation_scores) if conservation_scores else 0.5
    conservation_fitness = avg_conservation
    
    return (stability_fitness, conservation_fitness)


class Individual:
    """
    Represents an individual in the genetic algorithm.
    Contains a set of mutations for a protein.
    """
    
    def __init__(self, mutations: List[Dict] = None):
        """
        Args:
            mutations: List of mutation dicts with position, wild_type, mutation keys
        """
        self.mutations = mutations or []
        self.fitness = (0.0, 0.0)  # (stability, conservation)
        self.features = {}  # Cached features
        self.ddg_predictions = []
        self.conservation_scores = []
    
    def add_mutation(self, mutation: Dict):
        """Adds a mutation if position not already mutated."""
        positions = {m['position'] for m in self.mutations}
        if mutation['position'] not in positions:
            self.mutations.append(mutation)
    
    def remove_mutation(self, position: int):
        """Removes mutation at position."""
        self.mutations = [m for m in self.mutations if m['position'] != position]
    
    def get_positions(self) -> List[int]:
        """Returns list of mutated positions."""
        return [m['position'] for m in self.mutations]
    
    def evaluate(self):
        """Evaluates fitness based on stored predictions."""
        self.fitness = calculate_fitness(
            self.ddg_predictions,
            self.conservation_scores,
            self.get_positions()
        )
    
    def __len__(self):
        return len(self.mutations)
    
    def __repr__(self):
        muts_str = ', '.join([f"{m['wild_type']}{m['position']}{m['mutation']}" 
                              for m in self.mutations[:3]])
        if len(self.mutations) > 3:
            muts_str += f"... (+{len(self.mutations) - 3})"
        return f"Individual([{muts_str}], fitness={self.fitness})"
