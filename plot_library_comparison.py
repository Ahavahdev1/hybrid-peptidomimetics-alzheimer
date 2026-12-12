# -*- coding: utf-8 -*-
"""
Visualizador de Triagem Farmacológica: Janela Terapêutica dos Peptídeos
Gera gráfico de alto impacto para apresentações (300 DPI)
"""
import matplotlib.pyplot as plt
import numpy as np

# Dados consolidados da Tabela 1 do Paper
candidates = [
    "KKKKKK", "PRPRPR", "GPRKPG", "RRRR",
    "PGRGRG", "RRRRRR", "RWRWRW", "RYRYRY", 
    "RFRFRF", "PGGGQ", "AAAAAA"
]

score_tau = [125.74, 136.57, 105.60, 98.38, 88.31, 86.03, 84.70, 84.70, 84.70, 60.95, 43.66]
score_ctrl = [72.73,  83.56,  52.59,  45.37, 35.30, 49.76, 31.69, 31.69, 31.69,  7.94, -9.35]

# Classificação para pintura
# Verde: Alta eficácia no alvo E segurança no controle (< 40)
# Vermelho: Risco de toxicidade fora do alvo (Score Controle > 40)
colors = []
for s_tau, s_ctrl in zip(score_tau, score_ctrl):
    if s_tau >= 60.0 and s_ctrl <= 40.0:
        colors.append('#2ECC71')  # Verde esmeralda (Hit prioritário)
    elif s_ctrl > 40.0:
        colors.append('#E74C3C')  # Vermelho coral (Off-target liability)
    else:
        colors.append('#95A5A6')  # Cinza neutro (Inerte / Controle)

# Configuração estética do gráfico
plt.style.use('seaborn-v0_8-whitegrid' if 'seaborn-v0_8-whitegrid' in plt.style.available else 'default')
fig, ax = plt.subplots(figsize=(12, 7))

x = np.arange(len(candidates))
width = 0.38

# Barras duplas
rects1 = ax.bar(x - width/2, score_tau, width, label='Target Efficacy (Tau PHF6)', color=colors, alpha=0.9, edgecolor='black', linewidth=0.8)
rects2 = ax.bar(x + width/2, score_ctrl, width, label='Off-Target Activity (Control)', color='#34495E', alpha=0.55, hatch='//', edgecolor='black', linewidth=0.8)

# Linha de corte de segurança
ax.axhline(y=40.0, color='#C0392B', linestyle='--', linewidth=1.5, label='Maximum Safe Off-Target Threshold (40.0)')

# Títulos e labels
ax.set_ylabel('Interaction / Disruption Score', fontsize=12, fontweight='bold')
ax.set_title('High-Throughput Peptide Screening: Therapeutic Efficacy vs Off-Target Safety', fontsize=14, fontweight='bold', pad=15)
ax.set_xticks(x)
ax.set_xticklabels(candidates, fontsize=10, fontweight='bold', rotation=30)
ax.legend(frameon=True, facecolor='white', framealpha=0.95, loc='upper right')

# Anotações visuais de destaque para os Hits
ax.annotate('TOP HIT:\nPGRGRG', xy=(4 - width/2, 88.31), xytext=(3.2, 115),
            arrowprops=dict(facecolor='#27AE60', shrink=0.08, width=2, headwidth=7),
            fontweight='bold', color='#1E8449', bbox=dict(boxstyle="round,pad=0.3", fc="#E8F8F5", ec="#27AE60"))

ax.annotate('AROMATIC HIT:\nRWRWRW', xy=(6 - width/2, 84.70), xytext=(6.2, 110),
            arrowprops=dict(facecolor='#27AE60', shrink=0.08, width=2, headwidth=7),
            fontweight='bold', color='#1E8449', bbox=dict(boxstyle="round,pad=0.3", fc="#E8F8F5", ec="#27AE60"))

plt.tight_layout()
output_filename = "screening_library_comparison.png"
plt.savefig(output_filename, dpi=300)
print(f"[+] Gráfico comparativo gerado com sucesso: {output_filename}")