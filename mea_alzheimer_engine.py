# -*- coding: utf-8 -*-
import math, json, argparse
from typing import Dict, Any

class AlzheimerBioSimulator:
    def __init__(self, sequence: str):
        self.sequence = sequence.upper()
        # Escala Kyte-Doolittle expandida
        self.scale = {
            'I': 4.5, 'V': 4.2, 'L': 3.8, 'F': 2.8, 'C': 2.5,
            'M': 1.9, 'A': 1.8, 'G': -0.4, 'T': -0.7, 'S': -0.8,
            'W': -0.9, 'Y': -1.3, 'P': -1.6, 'H': -3.2, 'E': -3.5,
            'Q': -3.5, 'D': -3.5, 'N': -3.5, 'K': -3.9, 'R': -4.5
        }

    def simulate_thermodynamic_stability(self, seq: str) -> Dict[str, float]:
        score = sum(self.scale.get(aa, 0.0) for aa in seq)
        propensity = 100.0 / (1.0 + math.exp(-(score / max(len(seq), 1))))
        gibbs = score * 2.479
        return {"propensity": round(propensity, 2), "gibbs_energy": round(gibbs, 2)}

    def evaluate_inhibitor(self, inhibitor: str) -> Dict[str, Any]:
        target = self.simulate_thermodynamic_stability(self.sequence)
        
        # 1. Componente Eletrostático e Específico
        charge_density = sum(1 for aa in inhibitor if aa in ['R', 'K'])
        proline_breaks = sum(1 for aa in inhibitor if aa == 'P') # Quebradores beta
        esf = (charge_density * 14.4) + (proline_breaks * 18.2)
        
        # Reconhecimento do núcleo hidrofóbico Tau
        has_zipper_anchor = any(aa in self.sequence for aa in ['V', 'I', 'Y', 'F'])
        delta_spec = 40.0 if has_zipper_anchor else -50.0
        
        raw_efficacy = (abs(target["gibbs_energy"]) * 1.5) + esf + delta_spec
        
        # 2. Refinamento Farmacológico In Silico (ADMET Score)
        # Peptídeos puramente catiônicos sofrem com clivagem rápida
        serum_stability_penalty = 0.65 if inhibitor.count('R') > 4 else 0.95
        
        # Penetração na BHE: Peptídeos pequenos ricos em Arginina (CPPs) cruzam a BHE
        bbb_permeability = "HIGH (CPP-like)" if 4 <= charge_density <= 8 else "MODERATE/LOW"
        
        adjusted_score = round(raw_efficacy * serum_stability_penalty, 2)

        return {
            "target": self.sequence,
            "inhibitor": inhibitor,
            "raw_efficacy": round(raw_efficacy, 2),
            "adjusted_therapeutic_score": adjusted_score,
            "bbb_permeability": bbb_permeability,
            "status": "SELECTIVE_THERAPEUTIC" if adjusted_score > 70.0 and delta_spec > 0 else "OFF_TARGET_OR_INACTIVE"
        }

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--seq", default="VQIVKK")
    parser.add_argument("--inibidor", default="RRRRRR")
    args = parser.parse_args()
    
    sim = AlzheimerBioSimulator(args.seq)
    res = {
        "target": sim.simulate_thermodynamic_stability(args.seq),
        "analysis": sim.evaluate_inhibitor(args.inibidor)
    }
    print(json.dumps(res, indent=4))