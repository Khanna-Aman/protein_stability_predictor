# src/engines/engine_b/physics_constraints.py
"""
Physics-based validation constraints for proposed mutations.
"""

from typing import Dict, List, Optional

# Amino acid properties for constraint checking
AA_PROPERTIES = {
    'A': {'volume': 88.6, 'hydropathy': 1.8, 'charge': 0},
    'R': {'volume': 173.4, 'hydropathy': -4.5, 'charge': 1},
    'N': {'volume': 114.1, 'hydropathy': -3.5, 'charge': 0},
    'D': {'volume': 111.1, 'hydropathy': -3.5, 'charge': -1},
    'C': {'volume': 108.5, 'hydropathy': 2.5, 'charge': 0},
    'E': {'volume': 138.4, 'hydropathy': -3.5, 'charge': -1},
    'Q': {'volume': 143.8, 'hydropathy': -3.5, 'charge': 0},
    'G': {'volume': 60.1, 'hydropathy': -0.4, 'charge': 0},
    'H': {'volume': 153.2, 'hydropathy': -3.2, 'charge': 0},
    'I': {'volume': 166.7, 'hydropathy': 4.5, 'charge': 0},
    'L': {'volume': 166.7, 'hydropathy': 3.8, 'charge': 0},
    'K': {'volume': 168.6, 'hydropathy': -3.9, 'charge': 1},
    'M': {'volume': 162.9, 'hydropathy': 1.9, 'charge': 0},
    'F': {'volume': 189.9, 'hydropathy': 2.8, 'charge': 0},
    'P': {'volume': 112.7, 'hydropathy': -1.6, 'charge': 0},
    'S': {'volume': 89.0, 'hydropathy': -0.8, 'charge': 0},
    'T': {'volume': 116.1, 'hydropathy': -0.7, 'charge': 0},
    'W': {'volume': 227.8, 'hydropathy': -0.9, 'charge': 0},
    'Y': {'volume': 193.6, 'hydropathy': -1.3, 'charge': 0},
    'V': {'volume': 140.0, 'hydropathy': 4.2, 'charge': 0},
}


class PhysicsConstraints:
    """
    Validates mutations against physical/chemical constraints.
    """
    
    @staticmethod
    def check_volume_change(wt: str, mut: str, max_delta: float = 80.0) -> Dict:
        """
        Checks if volume change is within acceptable limits.
        
        Args:
            wt: Wild-type residue
            mut: Mutant residue
            max_delta: Maximum allowed volume change (Å³)
            
        Returns:
            dict with 'valid', 'delta', 'message'
        """
        wt_vol = AA_PROPERTIES.get(wt, {}).get('volume', 100)
        mut_vol = AA_PROPERTIES.get(mut, {}).get('volume', 100)
        
        delta = abs(mut_vol - wt_vol)
        
        return {
            'valid': delta <= max_delta,
            'delta': delta,
            'message': f'Volume change: {delta:.1f} Å³' + (' (OK)' if delta <= max_delta else ' (TOO LARGE)')
        }
    
    @staticmethod
    def check_charge_conservation(wt: str, mut: str, strict: bool = False) -> Dict:
        """
        Checks if mutation conserves charge.
        
        Args:
            wt: Wild-type residue
            mut: Mutant residue
            strict: If True, requires exact charge match
            
        Returns:
            dict with 'valid', 'delta', 'message'
        """
        wt_charge = AA_PROPERTIES.get(wt, {}).get('charge', 0)
        mut_charge = AA_PROPERTIES.get(mut, {}).get('charge', 0)
        
        delta = mut_charge - wt_charge
        
        if strict:
            valid = delta == 0
        else:
            valid = abs(delta) <= 1  # Allow one charge unit change
        
        return {
            'valid': valid,
            'delta': delta,
            'message': f'Charge change: {delta:+d}' + (' (CONSERVED)' if delta == 0 else '')
        }
    
    @staticmethod
    def check_hydrophobicity_context(wt: str, mut: str, is_buried: bool) -> Dict:
        """
        Checks if mutation is compatible with burial state.
        
        Args:
            wt: Wild-type residue
            mut: Mutant residue
            is_buried: True if residue is buried
            
        Returns:
            dict with 'valid', 'reason', 'message'
        """
        mut_hydro = AA_PROPERTIES.get(mut, {}).get('hydropathy', 0)
        mut_charge = AA_PROPERTIES.get(mut, {}).get('charge', 0)
        
        if is_buried:
            # Buried residues should be hydrophobic and uncharged
            if mut_charge != 0:
                return {
                    'valid': False,
                    'reason': 'charged_in_core',
                    'message': 'Charged residue in buried position - destabilizing'
                }
            if mut_hydro < -1:
                return {
                    'valid': False,
                    'reason': 'polar_in_core',
                    'message': 'Polar residue in buried position - may be unfavorable'
                }
        else:
            # Surface residues - most mutations OK
            pass
        
        return {
            'valid': True,
            'reason': 'compatible',
            'message': 'Mutation compatible with context'
        }
    
    @staticmethod
    def validate_mutation(wt: str, mut: str, rsa: float = 0.5) -> Dict:
        """
        Comprehensive validation of a mutation.
        
        Args:
            wt: Wild-type residue
            mut: Mutant residue
            rsa: Relative solvent accessibility (0=buried, 1=exposed)
            
        Returns:
            dict with overall 'valid', 'warnings', 'failures'
        """
        is_buried = rsa < 0.25
        
        checks = {
            'volume': PhysicsConstraints.check_volume_change(wt, mut),
            'charge': PhysicsConstraints.check_charge_conservation(wt, mut),
            'context': PhysicsConstraints.check_hydrophobicity_context(wt, mut, is_buried),
        }
        
        warnings = []
        failures = []
        
        for name, result in checks.items():
            if not result['valid']:
                if name == 'context':
                    failures.append(result['message'])
                else:
                    warnings.append(result['message'])
        
        return {
            'valid': len(failures) == 0,
            'warnings': warnings,
            'failures': failures,
            'checks': checks
        }
