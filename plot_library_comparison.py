# -*- coding: utf-8 -*-
"""
Visualizador de Triagem Farmacologica: Janela Terapeutica dos Peptideos
Le dinamicamente candidatos_screening.json e gera grafico 300 DPI.
"""
import json
import matplotlib.pyplot as plt
import numpy as np

with open("candidatos_screening.json", "r", encoding="utf-8") as f:
    dados = json.load(f)

candidates = [d["sequence"] for d in dados]
score_tau = [d["pathogenic_score"] for d in dados]
score_ctrl = [d["safety_score"] for d in dados]

colors = []
for s_tau, s_ctrl in zip(score_tau, score_ctrl):
    if s_tau >= 60.0 and s_ctrl <= 40.0:
        colors.append('#2ECC71')  # Verde esmeralda (Hit prioritario)
    elif s_ctrl > 40.0:
        colors.append('#E74C3C')  # Vermelho coral (Off-target liability)
    else:
        colors.append('#95A5A6')  # Cinza neutro (Inerte / Sub-limiar)

plt.style.use('seaborn-v0_8-whitegrid' if 'seaborn-v0_8-whitegrid' in plt.style.available else 'default')
fig, ax = plt.subplots(figsize=(14, 7))

x = np.arange(len(candidates))
width = 0.38

ax.bar(x - width/2, score_tau, width, label='Target Efficacy (Tau PHF6 / VQIVKK)', color=colors, alpha=0.9, edgecolor='black', linewidth=0.8)
ax.bar(x + width/2, score_ctrl, width, label='Off-Target Activity (Control AAAAAA)', color='#34495E', alpha=0.55, hatch='//', edgecolor='black', linewidth=0.8)

ax.axhline(y=40.0, color='#C0392B', linestyle='--', linewidth=1.5, label='Maximum Safe Off-Target Threshold (40.0)')
ax.axhline(y=60.0, color='#27AE60', linestyle=':', linewidth=1.3, label='Minimum Efficacy Threshold (60.0)')

ax.set_ylabel('Interaction / Disruption Score', fontsize=12, fontweight='bold')
ax.set_title('High-Throughput Peptide Screening: Therapeutic Efficacy vs Off-Target Safety', fontsize=14, fontweight='bold', pad=15)
ax.set_ylim(0, max(score_tau) + 22)
ax.set_xticks(x)
ax.set_xticklabels(candidates, fontsize=10, fontweight='bold', rotation=30)
ax.legend(frameon=True, facecolor='white', framealpha=0.95, loc='upper right')

# Anotacoes dinamicas nas barras corretas
if "PGRGRG" in candidates:
    idx_top = candidates.index("PGRGRG")
    ax.annotate(f'TOP WINDOW HIT:\nPGRGRG ({score_tau[idx_top]:.2f})',
                xy=(idx_top - width/2, score_tau[idx_top]),
                xytext=(idx_top - 0.15, score_tau[idx_top] + 22),
                arrowprops=dict(facecolor='#27AE60', shrink=0.08, width=2, headwidth=7),
                fontweight='bold', color='#1E8449', bbox=dict(boxstyle="round,pad=0.3", fc="#E8F8F5", ec="#27AE60"))

if "RWRWRW" in candidates:
    idx_aro = candidates.index("RWRWRW")
    ax.annotate(f'PEAK TAU HIT:\nRWRWRW ({score_tau[idx_aro]:.2f})',
                xy=(idx_aro - width/2, score_tau[idx_aro]),
                xytext=(idx_aro + 1.1, score_tau[idx_aro] + 12),
                arrowprops=dict(facecolor='#27AE60', shrink=0.08, width=2, headwidth=7),
                fontweight='bold', color='#1E8449', bbox=dict(boxstyle="round,pad=0.3", fc="#E8F8F5", ec="#27AE60"))

plt.tight_layout()
output_filename = "screening_library_comparison.png"
plt.savefig(output_filename, dpi=300)
print(f"[+] Grafico comparativo DINAMICO gerado com sucesso: {output_filename}")
