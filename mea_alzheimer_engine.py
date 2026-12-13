# -*- coding: utf-8 -*-
import math, json, argparse
from typing import Dict, Any

class AlzheimerBioSimulator:
    def __init__(self, sequence: str):
        self.sequence = sequence.upper()
        # Escala Kyte-Doolittle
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
        inhibitor = inhibitor.upper().strip()
        target = self.simulate_thermodynamic_stability(self.sequence)

        n_R = inhibitor.count('R')
        n_K = inhibitor.count('K')
        n_P = inhibitor.count('P')
        n_G = inhibitor.count('G')
        n_W = inhibitor.count('W')
        n_Y = inhibitor.count('Y')
        n_F = inhibitor.count('F')

        # Reconhecimento do zíper estérico hidrofóbico/aromático da Tau (PHF6 / PHF6*)
        has_zipper_anchor = any(aa in self.sequence for aa in ['V', 'I', 'Y', 'F'])

        # Regra de Keil: sítios dibásicos adjacentes (R-R, K-K, R-K, K-R) degradam rápido no soro
        adjacent_basic = sum(
            1 for i in range(len(inhibitor) - 1)
            if inhibitor[i] in ['R', 'K'] and inhibitor[i + 1] in ['R', 'K']
        )
        serum_stability_penalty = math.exp(-0.086 * adjacent_basic)

        if has_zipper_anchor:
            # 1. Interação específica contra o núcleo patológico da Tau
            base_energy = 25.0 + (abs(target["gibbs_energy"]) * 1.2)
            # Arginina (H-bond bidentado + cátion-pi) > Lisina
            electrostatic_tau = (n_R * 13.2) + (n_K * 11.4)
            # Quebradores beta (saturação de Prolina + flexibilidade da Glicina)
            conformational_break = (16.0 * (1.0 - math.exp(-0.85 * n_P))) + (n_G * 4.8)
            # Intercalação aromática pi-pi diferenciada: Indol (W) > Fenol (Y) > Benzil (F)
            aromatic_stacking = (n_W * 7.8) + (n_Y * 6.1) + (n_F * 4.6)

            raw_efficacy = base_energy + electrostatic_tau + conformational_break + aromatic_stacking
            adjusted_score = round(raw_efficacy * serum_stability_penalty, 2)
        else:
            # 2. Reatividade não específica em substrato neutro (controle AAAAAA / membrana)
            # Lisina (K) e excesso de carga/hidrofobicidade elevam risco fora do alvo
            base_nonspecific = 2.5
            off_target_charge = (n_R * 8.0) + (n_K * 11.5)
            off_target_hydrophobic = (n_W * 3.6) + (n_F * 3.1) + (n_Y * 2.1)
            off_target_backbone = (n_P * 1.2) + (n_G * 0.5)

            raw_efficacy = base_nonspecific + off_target_charge + off_target_hydrophobic + off_target_backbone
            adjusted_score = round(raw_efficacy, 2)

        charge_density = n_R + n_K
        bbb_permeability = "HIGH (CPP-like)" if 2 <= charge_density <= 8 and serum_stability_penalty >= 0.85 else "MODERATE/LOW"

        return {
            "target": self.sequence,
            "inhibitor": inhibitor,
            "raw_efficacy": round(raw_efficacy, 2),
            "adjusted_therapeutic_score": adjusted_score,
            "serum_stability_factor": round(serum_stability_penalty, 3),
            "bbb_permeability": bbb_permeability,
            "status": "SELECTIVE_THERAPEUTIC" if adjusted_score >= 60.0 and has_zipper_anchor else "OFF_TARGET_OR_INACTIVE"
        }

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--seq", default="VQIVKK")
    parser.add_argument("--inibidor", default="PGRGRG")
    args = parser.parse_args()

    sim = AlzheimerBioSimulator(args.seq)
    res = {
        "target": sim.simulate_thermodynamic_stability(args.seq),
        "analysis": sim.evaluate_inhibitor(args.inibidor)
    }
    print(json.dumps(res, indent=4))
