# -*- coding: utf-8 -*-
"""
ADMET & Physicochemical Peptidomimetic Profiler (In Silico)
Calcula propriedades reais para peptideos com Capping (Ac- ... -NH2):
- Massa Molecular (Da)
- Carga Liquida em pH 7.4 (Henderson-Hasselbalch)
- Ponto Isoeletrico (pI)
- Indice GRAVY (Kyte-Doolittle)
- Susceptibilidade Proteolitica (Clivagem por Endopeptidases R/K)
- Risco de Auto-Agregacao / Micelizacao (Empilhamento Pi-Pi)
- Classificacao de Permeabilidade BBB (Barreira Hematoencefalica)
"""
import json
import csv
import math
from typing import Dict, Any, List

# Pesos moleculares medios dos residuos (g/mol) ja descontando H2O da ligacao peptidica
AA_WEIGHTS = {
    'A': 71.0788, 'R': 156.1875, 'N': 114.1038, 'D': 115.0886, 'C': 103.1388,
    'E': 129.1155, 'Q': 128.1307, 'G': 57.0519,  'H': 137.1411, 'I': 113.1594,
    'L': 113.1594, 'K': 128.1741, 'M': 131.1926, 'F': 147.1766, 'P': 97.1167,
    'S': 87.0782,  'T': 101.1051, 'W': 186.2132, 'Y': 163.1760, 'V': 99.1326
}

# Escala Kyte-Doolittle
KD_SCALE = {
    'I': 4.5, 'V': 4.2, 'L': 3.8, 'F': 2.8, 'C': 2.5,
    'M': 1.9, 'A': 1.8, 'G': -0.4, 'T': -0.7, 'S': -0.8,
    'W': -0.9, 'Y': -1.3, 'P': -1.6, 'H': -3.2, 'E': -3.5,
    'Q': -3.5, 'D': -3.5, 'N': -3.5, 'K': -3.9, 'R': -4.5
}

# Valores de pKa das cadeias laterais (EMBOSS)
PKA_POS = {'K': 10.0, 'R': 12.0, 'H': 6.5}
PKA_NEG = {'D': 3.9, 'E': 4.1, 'C': 8.5, 'Y': 10.1}

# H-Bond Donors (HBD) e Acceptors (HBA) aproximados por residuo (cadeia lateral + backbone)
HBD_SIDE = {'R': 5, 'K': 3, 'N': 2, 'Q': 2, 'H': 1, 'S': 1, 'T': 1, 'W': 1, 'Y': 1}
HBA_SIDE = {'D': 2, 'E': 2, 'N': 2, 'Q': 2, 'H': 1, 'S': 1, 'T': 1, 'Y': 1}

def calcular_carga_ph(seq: str, ph: float, capped: bool = True) -> float:
    charge = 0.0
    if not capped:
        charge += 1.0 / (1.0 + 10.0 ** (ph - 8.6))   # N-term NH3+
        charge -= 1.0 / (1.0 + 10.0 ** (3.6 - ph))   # C-term COO-
    for aa in seq:
        if aa in PKA_POS:
            charge += 1.0 / (1.0 + 10.0 ** (ph - PKA_POS[aa]))
        elif aa in PKA_NEG:
            charge -= 1.0 / (1.0 + 10.0 ** (PKA_NEG[aa] - ph))
    return charge

def calcular_pi(seq: str, capped: bool = True) -> str:
    has_acidic = (not capped) or any(aa in PKA_NEG for aa in seq)
    has_basic = (not capped) or any(aa in PKA_POS for aa in seq)

    # Peptídeos capeados puramente catiônicos não possuem grupo ácido para zerar a carga
    if has_basic and not has_acidic:
        max_pka = max((PKA_POS[aa] for aa in seq if aa in PKA_POS), default=10.0)
        return f">{max_pka:.1f}"
    if not has_basic and not has_acidic:
        return "N/A (Neutral)"

    low, high = 0.0, 14.0
    for _ in range(40):
        mid = (low + high) / 2.0
        if calcular_carga_ph(seq, mid, capped) > 0:
            low = mid
        else:
            high = mid
    return f"{round((low + high) / 2.0, 2):.2f}"

def analisar_admet(seq: str, description: str, capped: bool = True) -> Dict[str, Any]:
    seq = seq.upper().strip()
    # Massa molecular: soma residuos + H2O base + Ac- (42.04) - 1 Da da amidacao (-NH2)
    mw = sum(AA_WEIGHTS.get(aa, 0.0) for aa in seq) + 18.0153
    if capped:
        mw += 41.0265  # + Acetyl (42.0367) + Amide (-NH2 substitui -OH: -1.0079)

    net_charge_74 = round(calcular_carga_ph(seq, 7.4, capped), 2)
    pi = calcular_pi(seq, capped)
    gravy = round(sum(KD_SCALE.get(aa, 0.0) for aa in seq) / max(len(seq), 1), 3)

    # Sitios de clivagem proteolitica adjacentes (R-R, K-K, R-K, K-R) ou expostos nao protegidos por Prolina
    trypsin_sites = 0
    for i in range(len(seq)):
        if seq[i] in ['R', 'K']:
            # Regra de Keil: Prolina imediatamente apos R/K bloqueia a clivagem por tripsina
            if i + 1 < len(seq) and seq[i + 1] == 'P':
                continue
            trypsin_sites += 1

    # Penalidade adicional por clusters adjacentes (R-R, K-K)
    adjacent_basic = sum(1 for i in range(len(seq) - 1) if seq[i] in ['R', 'K'] and seq[i+1] in ['R', 'K'])
    sigma_serum = round(math.exp(-0.086 * adjacent_basic) * (1.0 if capped else 0.8), 3)

    # Estimativa qualitativa de meia-vida (L-isomero vs D-isomero recomendado)
    if adjacent_basic >= 3:
        protease_risk = "HIGH (Needs D-isomers)"
    elif adjacent_basic == 0 and 'P' in seq:
        protease_risk = "LOW (Proline-Shielded)"
    else:
        protease_risk = "MODERATE (Capping helps)"

    # Risco de auto-agregacao / micelizacao (aromaticos hidrofobicos em sequencia)
    aromatic_hydrophobic = sum(1 for aa in seq if aa in ['W', 'F', 'Y', 'I', 'V', 'L'])
    if aromatic_hydrophobic >= 3 and 'P' not in seq:
        self_agg_risk = "MODERATE/HIGH (Monitor CMC)"
    else:
        self_agg_risk = "LOW (Soluble)"

    # Analise BBB (Barreira Hematoencefalica para peptideos)
    # CPPs pequenos (< 1500 Da) com carga liquida entre +2 e +8 e GRAVY moderado tem excelente transporte adsortivo
    if mw < 1200 and 2.0 <= net_charge_74 <= 8.5 and gravy >= -3.5:
        bbb_class = "HIGH (Adsorptive CPP)"
    elif mw < 1000 and 1.0 <= net_charge_74 < 2.0:
        bbb_class = "MODERATE (Passive/Carrier)"
    else:
        bbb_class = "LOW (Needs Nano-Carrier)"

    return {
        "sequence": f"Ac-{seq}-NH2" if capped else seq,
        "raw_seq": seq,
        "description": description,
        "mw_da": round(mw, 2),
        "charge_ph74": net_charge_74,
        "pI": pi,
        "gravy": gravy,
        "trypsin_sites": trypsin_sites,
        "sigma_serum": sigma_serum,
        "protease_risk": protease_risk,
        "self_agg_risk": self_agg_risk,
        "bbb_permeability": bbb_class
    }

def main():
    candidates = [
        ("PGRGRG", "Top Hit - Flexible Shield"),
        ("RWRWRW", "Aromatic Hit - Trp Intercalator"),
        ("RYRYRY", "Aromatic Hit - Tyr Blocker"),
        ("RFRFRF", "Aromatic Hit - Phe Competitor"),
        ("PGGGQ",  "Endogenous Tau Flank"),
        ("RRRRRR", "Hexa-Arginine (H-ARD)"),
        ("KKKKKK", "Hexa-Lysine (Toxic Ctrl)"),
        ("PRPRPR", "Pro-Arg Rigid Disruptor")
    ]

    report: List[Dict[str, Any]] = [analisar_admet(seq, desc, capped=True) for seq, desc in candidates]

    print("=" * 115)
    print("=== IN SILICO ADMET & PHYSICOCHEMICAL PROFILER (CAPPED PEPTIDOMIMETICS: Ac-SEQ-NH2) ===")
    print("=" * 115)
    print(f"{'PEPTIDE':<14} | {'MW(Da)':<7} | {'Q(7.4)':<6} | {'pI':<6} | {'GRAVY':<6} | {'SIGMA':<5} | {'SELF-AGG RISK':<27} | {'BBB PERMEABILITY'}")
    print("-" * 115)

    for r in report:
        print(f"{r['sequence']:<14} | {r['mw_da']:<7.2f} | {r['charge_ph74']:+<6.2f} | {str(r['pI']):<6} | {r['gravy']:<6.3f} | {r['sigma_serum']:<5.3f} | {r['self_agg_risk']:<27} | {r['bbb_permeability']}")

    with open("admet_profile_report.csv", "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=report[0].keys())
        writer.writeheader()
        writer.writerows(report)

    with open("admet_profile_report.json", "w", encoding="utf-8") as f:
        json.dump(report, f, indent=4)

    print("\n[+] Auditoria ADMET salva em: admet_profile_report.csv e admet_profile_report.json")

if __name__ == "__main__":
    main()