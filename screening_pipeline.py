# -*- coding: utf-8 -*-
"""
High-Throughput In Silico Peptidomimetic Screening Engine
Alvos: Sítios de nucleação da Tau (PHF6 / PHF6*) vs Controle Negativo
"""
import json
import csv
from mea_alzheimer_engine import AlzheimerBioSimulator

CANDIDATE_LIBRARY = [
    # Catiônicos Puros (Cargas Eletrostáticas Densas)
    ("RRRRRR", "Hexa-Arginine (H-ARD)"),
    ("KKKKKK", "Hexa-Lysine"),
    ("RRKRRK", "Arg-Lys Alternating Cationic"),
    ("KRKRKR", "Lys-Arg Alternating Core"),
    ("RRRR",   "Tetra-Arginine Minimal Core"),
    ("RRRRRRRR", "Octa-Arginine Dense Cluster"),
    
    # Quebradores de Lâmina Beta (Beta-Sheet Breakers via Prolina/Glicina)
    ("PGGGQ",  "Endogenous Tau Flanking Barrier"),
    ("PRPRPR", "Proline-Arginine Disruptor"),
    ("PGRGRG", "Pro-Gly-Arg Flexible Shield"),
    ("GPRKPG", "Pro-Gly Hinged Blocker"),
    
    # Híbridos Aromático-Catiônicos (Competição por Empilhamento Pi-Pi)
    ("RWRWRW", "Arg-Trp Intercalating Peptide"),
    ("RYRYRY", "Arg-Tyr Amphipathic Blocker"),
    ("RFRFRF", "Arg-Phe Hydrophobic Competitor"),
    
    # Controles Neutros / Negativos (Validação de Seletividade)
    ("AAAAAA", "Hexa-Alanine (Inert Control)"),
    ("GGGGGG", "Hexa-Glycine (Flexible Control)")
]

TARGET_PATHOGENIC = "VQIVKK"
TARGET_CONTROL = "AAAAAA"

def run_screening():
    print("=" * 75)
    print("=== HIGH-THROUGHPUT PEPTIDE SCREENING: ALZHEIMER TARGET DISCOVERY ===")
    print("=" * 75)
    print(f"[*] Alvo Patológico: {TARGET_PATHOGENIC}")
    print(f"[*] Alvo de Segurança: {TARGET_CONTROL}\n")

    sim_target = AlzheimerBioSimulator(TARGET_PATHOGENIC)
    sim_safety = AlzheimerBioSimulator(TARGET_CONTROL)

    results = []

    for seq, description in CANDIDATE_LIBRARY:
        res_target = sim_target.evaluate_inhibitor(seq)
        res_safety = sim_safety.evaluate_inhibitor(seq)

        # Compatibilidade com as chaves do motor (pega adjusted_therapeutic_score ou raw_efficacy ou efficacy_score)
        score_pathogenic = res_target.get("adjusted_therapeutic_score", res_target.get("efficacy_score", 0.0))
        score_safety = res_safety.get("adjusted_therapeutic_score", res_safety.get("efficacy_score", 0.0))
        bbb = res_target.get("bbb_permeability", "N/A")

        # Índice de Janela Terapêutica (Delta de Seletividade)
        therapeutic_window = round(score_pathogenic - score_safety, 2)
        
        # Critério de Hit: Alta eficácia no alvo patológico e baixa no controle
        is_hit = (score_pathogenic >= 60.0) and (score_safety <= 40.0)

        results.append({
            "sequence": seq,
            "description": description,
            "pathogenic_score": score_pathogenic,
            "safety_score": score_safety,
            "therapeutic_window": therapeutic_window,
            "bbb_permeability": bbb,
            "clinical_status": "HIGH-PRIORITY HIT" if is_hit else "INSUFFICIENT"
        })

    # Ordenar pelos candidatos com MAIOR janela terapêutica
    results.sort(key=lambda x: x["therapeutic_window"], reverse=True)

    # Exibição no Console formatada
    print(f"{'SEQ':<10} | {'SCORE (TAU)':<12} | {'SCORE (SADIO)':<14} | {'JANELA':<8} | {'BBB':<16} | {'STATUS'}")
    print("-" * 90)
    for r in results:
        print(f"{r['sequence']:<10} | {r['pathogenic_score']:<12.2f} | {r['safety_score']:<14.2f} | {r['therapeutic_window']:<8.2f} | {r['bbb_permeability']:<16} | {r['clinical_status']}")

    # Exportar para CSV
    csv_file = "candidatos_cura_alzheimer_ranqueados.csv"
    with open(csv_file, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=results[0].keys())
        writer.writeheader()
        writer.writerows(results)

    # Exportar para JSON
    with open("candidatos_screening.json", "w", encoding="utf-8") as f:
        json.dump(results, f, indent=4)

    print(f"\n[+] Triagem concluída com sucesso!")
    print(f"[+] Relatório exportado: {csv_file}")
    print(f"[+] TOP 1 Candidato: {results[0]['sequence']} - {results[0]['description']} (Janela: {results[0]['therapeutic_window']})")

if __name__ == "__main__":
    run_screening()