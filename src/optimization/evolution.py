# src/optimization/evolution.py
"""
Evolutionary optimization using NSGA-II via DEAP.
Multi-objective: maximize stability, maximize conservation.
"""

import os
import random
import logging
from typing import Dict, List, Tuple, Optional
import numpy as np

try:
    from deap import base, creator, tools, algorithms
except ImportError:
    raise ImportError("DEAP not installed. Run: pip install deap")

import sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from config_lite import CONFIG

from .fitness import Individual, calculate_fitness, physics_damper, epistasis_penalty

# Configure logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)


class EvolutionaryOptimizer:
    """
    NSGA-II based optimizer for mutation sets.
    Uses surrogate model for fitness evaluation.
    """
    
    def __init__(self, surrogate, feature_factory, seeds: List[Dict]):
        """
        Args:
            surrogate: Trained SurrogateOracle model
            feature_factory: FeatureFactory for computing features
            seeds: Initial mutation seeds from Phase 3
        """
        self.surrogate = surrogate
        self.feature_factory = feature_factory
        self.seeds = seeds  # Pool of available mutations
        self.population = []
        
        # DEAP setup
        self._setup_deap()
    
    def _setup_deap(self):
        """Configures DEAP for NSGA-II."""
        # Clear any existing creator classes (for reruns)
        if hasattr(creator, 'FitnessMax'):
            del creator.FitnessMax
        if hasattr(creator, 'IndividualDEAP'):
            del creator.IndividualDEAP
        
        # Create fitness class (maximize both objectives)
        creator.create("FitnessMax", base.Fitness, weights=(1.0, 1.0))
        creator.create("IndividualDEAP", list, fitness=creator.FitnessMax)
        
        self.toolbox = base.Toolbox()
        
        # Register operators
        self.toolbox.register("individual", self._create_individual)
        self.toolbox.register("population", tools.initRepeat, list, self.toolbox.individual)
        self.toolbox.register("mate", self._crossover)
        self.toolbox.register("mutate", self._mutate)
        self.toolbox.register("select", tools.selNSGA2)
        self.toolbox.register("evaluate", self._evaluate)
    
    def _create_individual(self) -> list:
        """Creates a random individual from seed pool."""
        n_mutations = random.randint(1, min(5, len(self.seeds)))
        selected = random.sample(self.seeds, n_mutations)
        
        ind = creator.IndividualDEAP(selected)
        return ind
    
    def _crossover(self, ind1: list, ind2: list) -> Tuple[list, list]:
        """Crossover: exchange mutations between individuals."""
        if len(ind1) == 0 or len(ind2) == 0:
            return ind1, ind2
        
        # Single-point crossover on mutation lists
        point1 = random.randint(0, len(ind1))
        point2 = random.randint(0, len(ind2))
        
        new1 = ind1[:point1] + ind2[point2:]
        new2 = ind2[:point2] + ind1[point1:]
        
        # Remove duplicate positions
        new1 = self._deduplicate(new1)
        new2 = self._deduplicate(new2)
        
        ind1[:] = new1
        ind2[:] = new2
        
        return ind1, ind2
    
    def _deduplicate(self, mutations: list) -> list:
        """Removes duplicate positions, keeping first occurrence."""
        seen = set()
        unique = []
        for m in mutations:
            pos = m['position']
            if pos not in seen:
                seen.add(pos)
                unique.append(m)
        return unique
    
    def _mutate(self, ind: list) -> Tuple[list]:
        """Mutation: add, remove, or swap a mutation."""
        if random.random() < 0.3 and len(ind) > 1:
            # Remove random mutation
            idx = random.randint(0, len(ind) - 1)
            del ind[idx]
        elif random.random() < 0.5 and len(ind) < 5 and self.seeds:
            # Add random mutation from pool
            current_positions = {m['position'] for m in ind}
            available = [s for s in self.seeds if s['position'] not in current_positions]
            if available:
                ind.append(random.choice(available))
        elif self.seeds:
            # Swap a mutation
            if ind:
                idx = random.randint(0, len(ind) - 1)
                current_positions = {m['position'] for m in ind if m != ind[idx]}
                available = [s for s in self.seeds if s['position'] not in current_positions]
                if available:
                    ind[idx] = random.choice(available)
        
        return (ind,)
    
    def _evaluate(self, ind: list) -> Tuple[float, float]:
        """Evaluates an individual using surrogate model."""
        if not ind:
            return (0.0, 0.0)
        
        ddg_predictions = []
        conservation_scores = []
        positions = []
        
        for m in ind:
            # Get features
            features = self.feature_factory.compute_features(
                pdb_id=CONFIG.TARGET_PDB_ID,
                chain_id=CONFIG.TARGET_CHAIN_ID,
                position=m['position'],
                wild_type=m['wild_type'],
                mutation=m['mutation']
            )
            
            if features:
                ddg = self.surrogate.predict_single(features)
                ddg_predictions.append(ddg)
                conservation_scores.append(m.get('confidence', 0.5))
                positions.append(m['position'])
        
        return calculate_fitness(ddg_predictions, conservation_scores, positions)
    
    def run(self, n_generations: int = None, population_size: int = None) -> List[list]:
        """
        Runs NSGA-II optimization.
        
        Args:
            n_generations: Number of generations
            population_size: Population size
            
        Returns:
            List of Pareto-optimal individuals
        """
        n_gen = n_generations or CONFIG.NSGA2_GENERATIONS
        pop_size = population_size or CONFIG.NSGA2_POPULATION
        
        logger.info(f"Starting NSGA-II: {n_gen} generations, {pop_size} population")
        
        # Initialize population
        pop = self.toolbox.population(n=pop_size)
        
        # Evaluate initial population
        for ind in pop:
            ind.fitness.values = self.toolbox.evaluate(ind)
        
        # Stats
        stats = tools.Statistics(lambda ind: ind.fitness.values)
        stats.register("avg", lambda x: tuple(np.mean(x, axis=0)))
        stats.register("max", lambda x: tuple(np.max(x, axis=0)))
        
        # Evolution
        for gen in range(n_gen):
            offspring = algorithms.varOr(pop, self.toolbox, 
                                          lambda_=pop_size, 
                                          cxpb=0.7, mutpb=0.3)
            
            # Evaluate offspring
            for ind in offspring:
                if not ind.fitness.valid:
                    ind.fitness.values = self.toolbox.evaluate(ind)
            
            # Select next generation
            pop = self.toolbox.select(pop + offspring, k=pop_size)
            
            # Log progress
            if (gen + 1) % 5 == 0:
                record = stats.compile(pop)
                logger.info(f"Gen {gen + 1}: Avg fitness = {record['avg']}")
        
        # Get Pareto front
        pareto = tools.sortNondominated(pop, len(pop), first_front_only=True)[0]
        
        logger.info(f"Optimization complete. Pareto front size: {len(pareto)}")
        
        self.population = pop
        return pareto
    
    def get_top_candidates(self, pareto_front: List[list], n: int = 10) -> List[Dict]:
        """
        Gets top candidates from Pareto front.
        
        Args:
            pareto_front: Pareto-optimal individuals
            n: Number to return
            
        Returns:
            List of candidate dictionaries
        """
        # Sort by sum of objectives (simple aggregation)
        sorted_front = sorted(pareto_front, 
                              key=lambda x: sum(x.fitness.values), 
                              reverse=True)
        
        candidates = []
        for i, ind in enumerate(sorted_front[:n]):
            mutations_str = ';'.join([f"{m['wild_type']}{m['position']}{m['mutation']}" 
                                       for m in ind])
            candidates.append({
                'rank': i + 1,
                'mutations': mutations_str,
                'n_mutations': len(ind),
                'stability_fitness': ind.fitness.values[0],
                'conservation_fitness': ind.fitness.values[1],
                'mutation_details': ind
            })
        
        return candidates
