# -*- coding: utf-8 -*-
"""
Unified Wet-Lab Thioflavin T (ThT) Kinetics & 4PL IC50 Analyzer
Suporta dados reais da leitora de placas (--kinetics-csv / --dose-csv),
exportacao de planilhas modelo (--export-templates) e modo demonstracao (--demo).
"""
import argparse
import csv
import os
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

def sigmoidal_kinetics(t, y0, ymax, t_half, k):
    """Equacao sigmoidal de Boltzmann para cinetica amiloide (ThT)."""
    exponent = np.clip(-k * (t - t_half), -50.0, 50.0)
    return y0 + (ymax - y0) / (1.0 + np.exp(exponent))

def four_pl_inhibition(conc, bottom, top, ic50, hill):
    """Modelo Logistico de 4 Parametros (4PL) para calculo de IC50."""
    return bottom + (top - bottom) / (1.0 + (conc / ic50) ** hill)

def calc_r2(y_true, y_pred):
    """Calcula o coeficiente de determinacao R^2."""
    ss_res = np.sum((y_true - y_pred) ** 2)
    ss_tot = np.sum((y_true - np.mean(y_true)) ** 2)
    return 1.0 - (ss_res / ss_tot) if ss_tot > 0 else 0.0

def export_csv_templates():
    """Gera planilhas CSV modelo para o laboratorio preencher apos leitura de placa."""
    kin_file = "wetlab_kinetics_template.csv"
    with open(kin_file, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["time_h", "tau_positive_ctrl_rfu", "tau_inh_1_1_rfu", "tau_inh_1_2_rfu", "tau_inh_1_5_rfu", "buffer_ctrl_rfu"])
        w.writerow([0, 1200, 1200, 1200, 1200, 1100])
        w.writerow([12, "", "", "", "", ""])
        w.writerow([24, "", "", "", "", ""])
        w.writerow([48, "", "", "", "", ""])

    dose_file = "wetlab_dose_response_template.csv"
    with open(dose_file, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["concentration_uM", "residual_aggregation_pct"])
        for c in [0.1, 0.5, 1.0, 2.5, 5.0, 10.0, 20.0, 50.0, 100.0]:
            w.writerow([c, ""])

    print(f"[+] Planilhas modelo criadas para o laboratorio: '{kin_file}' e '{dose_file}'")

def load_kinetics_csv(path):
    time_h, series = [], {}
    with open(path, "r", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        cols = [c for c in reader.fieldnames if c != "time_h"]
        for c in cols:
            series[c] = []
        for row in reader:
            if row.get("time_h", "").strip() == "":
                continue
            time_h.append(float(row["time_h"]))
            for c in cols:
                val = row[c].strip()
                series[c].append(float(val) if val != "" else np.nan)
    return np.array(time_h), {k: np.array(v) for k, v in series.items()}

def load_dose_csv(path):
    concs, agg = [], []
    with open(path, "r", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        for row in reader:
            c_val = row.get("concentration_uM", "").strip()
            a_val = row.get("residual_aggregation_pct", "").strip()
            if c_val != "" and a_val != "":
                concs.append(float(c_val))
                agg.append(float(a_val))
    return np.array(concs), np.array(agg)

def run_analysis(is_demo=True, kinetics_csv=None, dose_csv=None):
    plt.style.use('seaborn-v0_8-whitegrid' if 'seaborn-v0_8-whitegrid' in plt.style.available else 'default')
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5.8))

    if is_demo:
        print("=" * 68)
        print("[*] MODO DEMO: Projecao Teorica para Ac-PGRGRG-NH2 (Dados Sinteticos)")
        print("=" * 68)
        time_h = np.linspace(0, 48, 49)
        np.random.seed(42)
        kin_data = {
            "Tau-K18 + Heparin (Positive Ctrl)": sigmoidal_kinetics(time_h, 1200, 45000, 14.0, 0.45) + np.random.normal(0, 900, len(time_h)),
            "Tau-K18 + Ac-PGRGRG-NH2 (1:1)":     sigmoidal_kinetics(time_h, 1200, 26000, 21.0, 0.35) + np.random.normal(0, 700, len(time_h)),
            "Tau-K18 + Ac-PGRGRG-NH2 (1:2)":     sigmoidal_kinetics(time_h, 1200, 14000, 28.0, 0.28) + np.random.normal(0, 500, len(time_h)),
            "Tau-K18 + Ac-PGRGRG-NH2 (1:5)":     sigmoidal_kinetics(time_h, 1200, 5500,  35.0, 0.20) + np.random.normal(0, 350, len(time_h)),
            "Buffer + ThT (Baseline)":           np.full_like(time_h, 1100.0) + np.random.normal(0, 120, len(time_h))
        }
        concs = np.array([0.1, 0.5, 1.0, 2.5, 5.0, 10.0, 20.0, 50.0, 100.0])
        agg_residual = np.clip(four_pl_inhibition(concs, 8.0, 100.0, 6.5, 1.35) + np.random.normal(0, 2.5, len(concs)), 0, 105)
        
        title_a = "A) Projected ThT Fibrillogenesis Kinetics (Simulated Benchmark)"
        points_label = "Simulated Benchmark Points (Synthetic)"
        out_file = "tht_ic50_wetlab_template.png"
    else:
        print("=" * 68)
        print("[*] MODO EXPERIMENTAL: Processando Dados Reais da Leitora de Placas")
        print("=" * 68)
        time_h, kin_data = load_kinetics_csv(kinetics_csv) if kinetics_csv else (None, {})
        concs, agg_residual = load_dose_csv(dose_csv) if dose_csv else (None, None)
        title_a = "A) Real-Time ThT Fibrillogenesis Kinetics (Measured Wet-Lab)"
        points_label = "Experimental / Measured Points"
        out_file = "experimental_tht_4pl_curve.png"

    # --- Painel A: Cinetica ThT ---
    if time_h is not None and len(kin_data) > 0:
        palette = ['#E74C3C', '#F39C12', '#3498DB', '#2ECC71', '#7F8C8D', '#9B59B6']
        markers = ['o-', 's-', '^-', 'd-', '--', 'v-']
        t_half_ref = None
        for idx, (label, vals) in enumerate(kin_data.items()):
            valid = ~np.isnan(vals)
            ax1.plot(time_h[valid], vals[valid], markers[idx % len(markers)], markersize=4,
                     color=palette[idx % len(palette)], label=label)
            if "buffer" not in label.lower() and "baseline" not in label.lower() and np.sum(valid) >= 5:
                try:
                    p0 = [np.nanmin(vals), np.nanmax(vals), np.median(time_h[valid]), 0.3]
                    popt_k, _ = curve_fit(sigmoidal_kinetics, time_h[valid], vals[valid], p0=p0, maxfev=8000)
                    r2_k = calc_r2(vals[valid], sigmoidal_kinetics(time_h[valid], *popt_k))
                    if t_half_ref is None:
                        t_half_ref = popt_k[2]
                        print(f"[+] {label:<34} | Plato: {popt_k[1]:7.0f} RFU | t_1/2: {popt_k[2]:5.2f} h | R^2: {r2_k:.4f}")
                    else:
                        print(f"[+] {label:<34} | Plato: {popt_k[1]:7.0f} RFU | t_1/2: {popt_k[2]:5.2f} h (Delta: +{popt_k[2]-t_half_ref:.2f} h) | R^2: {r2_k:.4f}")
                except Exception:
                    pass
        ax1.set_title(title_a, fontsize=11.5, fontweight='bold')
        ax1.set_xlabel('Time (Hours)', fontsize=11, fontweight='bold')
        ax1.set_ylabel('ThT Fluorescence Intensity (RFU)', fontsize=11, fontweight='bold')
        ax1.legend(fontsize=8.5, loc='upper left', frameon=True)
    else:
        ax1.text(0.5, 0.5, "No Kinetics CSV Provided", ha='center', va='center', fontsize=12)

    # --- Painel B: Curva Dose-Resposta 4PL (IC50) ---
    if concs is not None and len(concs) >= 4:
        popt_ic50, _ = curve_fit(
            four_pl_inhibition, concs, agg_residual,
            p0=[min(agg_residual), max(agg_residual), np.median(concs), 1.0],
            bounds=([0, 50, 1e-4, 0.1], [50, 120, 1e4, 5.0]),
            maxfev=10000
        )
        bottom_val, top_val, ic50_val, hill_val = popt_ic50
        r2_4pl = calc_r2(agg_residual, four_pl_inhibition(concs, *popt_ic50))

        print("-" * 68)
        print("[+] 4PL Convergence Successful:")
        print(f"    - Fitted IC50         : {ic50_val:.2f} uM")
        print(f"    - Hill Slope Coeff.   : {hill_val:.2f}")
        print(f"    - Residual Aggregation: {bottom_val:.2f}%")
        print(f"    - Goodness of Fit R^2 : {r2_4pl:.4f}")
        print("-" * 68)

        conc_smooth = np.logspace(np.log10(min(concs)), np.log10(max(concs)), 250)
        fit_smooth = four_pl_inhibition(conc_smooth, *popt_ic50)

        ax2.semilogx(concs, agg_residual, 'ko', markersize=6, label=points_label)
        ax2.semilogx(conc_smooth, fit_smooth, '-', linewidth=2.5, color='#27AE60',
                     label=f'4PL Curve Fit ($IC_{{50}}$ = {ic50_val:.2f} $\\mu$M, $R^2$ = {r2_4pl:.3f})')
        ax2.axvline(ic50_val, color='#C0392B', linestyle='--', linewidth=1.2)
        ax2.axhline(50.0, color='#7F8C8D', linestyle=':', linewidth=1.2)
        ax2.annotate(f'$IC_{{50}}$ = {ic50_val:.2f} $\\mu$M', xy=(ic50_val, 50.0), xytext=(ic50_val * 1.8, 65.0),
                     arrowprops=dict(facecolor='#C0392B', shrink=0.05, width=1.5),
                     fontweight='bold', color='#C0392B', bbox=dict(boxstyle="round,pad=0.3", fc="#FDEDEC", ec="#C0392B"))

        ax2.set_title('B) Dose-Response Inhibition Curve ($IC_{50}$)', fontsize=11.5, fontweight='bold')
        ax2.set_xlabel('Inhibitor Concentration ($\\mu$M, log scale)', fontsize=11, fontweight='bold')
        ax2.set_ylabel('Residual Tau Aggregation (%)', fontsize=11, fontweight='bold')
        ax2.set_ylim(-5, 115)
        ax2.legend(fontsize=9, loc='upper right', frameon=True)
    else:
        ax2.text(0.5, 0.5, "No Dose-Response CSV Provided", ha='center', va='center', fontsize=12)

    plt.tight_layout()
    plt.savefig(out_file, dpi=300)
    print(f"[+] Grafico exportado com sucesso: '{out_file}'")
    print("=" * 68)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Unified ThT Kinetics & 4PL IC50 Analyzer")
    parser.add_argument("--demo", action="store_true", help="Roda projecao teorica com dados sinteticos")
    parser.add_argument("--export-templates", action="store_true", help="Gera arquivos CSV modelo para o laboratorio")
    parser.add_argument("--kinetics-csv", type=str, default=None, help="Caminho para CSV real de cinetica ThT")
    parser.add_argument("--dose-csv", type=str, default=None, help="Caminho para CSV real de dose-resposta IC50")
    args = parser.parse_args()

    if args.export_templates:
        export_csv_templates()
    elif args.kinetics_csv or args.dose_csv:
        run_analysis(is_demo=False, kinetics_csv=args.kinetics_csv, dose_csv=args.dose_csv)
    else:
        run_analysis(is_demo=True)