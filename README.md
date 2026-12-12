# MEA Biotech Alzheimer — Tau Steric Zipper Peptidomimetic Discovery

Computational drug-discovery, ADMET profiling, and wet-lab analysis pipeline targeting Tau amyloid nucleation motifs ($^{306}\text{VQIVYK}^{311}$ / $\text{VQIVKK}$) in Alzheimer's Disease.

## Key In Silico Findings
* **Lead Candidate 1:** `Ac-PGRGRG-NH2` — Proline-Glycine-Arginine flexible $\beta$-sheet breaker (`Score Tau: 88.31`, `Control: 35.30`, `MW: 639.69 Da`, `Charge pH 7.4: +2.00`, `sigma_serum: 1.000`, `Self-Aggregation Risk: LOW`, `BBB: HIGH`).
* **Lead Candidate 2:** `Ac-RWRWRW-NH2` — Aromatic-cationic intercalator (`Score Tau: 84.70`, `Control: 31.69`, `MW: 1086.24 Da`; requires Critical Micelle Concentration monitoring due to Trp $\pi\text{-}\pi$ stacking).

## Repository Structure

### 1. In Silico Discovery & Profiling
* `mea_alzheimer_engine.py` — Core thermodynamic free-energy, Coulombic screening, and proteolytic decay ($\sigma_{\text{serum}}$) simulator.
* `screening_pipeline.py` — High-throughput screening across 15 peptidomimetic architectures vs. poly-alanine negative control (`AAAAAA`). Outputs `candidatos_cura_alzheimer_ranqueados.csv`.
* `admet_profiler.py` — Physicochemical and ADMET profiler for terminal-capped peptides (`Ac-SEQ-NH2`). Outputs `admet_profile_report.csv`.
* `plot_library_comparison.py` — Generates `screening_library_comparison.png` (300 DPI).

### 2. Wet-Lab Data Analysis Pipeline (Post-Assay Tools)
* `analyze_tht_ic50.py` — Automated Boltzmann sigmoidal kinetics and 4PL $\text{IC}_{50}$ curve-fitter for raw Thioflavin T (ThT) microplate exports.
  * `--export-templates`: Creates blank CSV templates (`wetlab_kinetics_template.csv` & `wetlab_dose_response_template.csv`).
  * `--demo`: Generates `tht_ic50_wetlab_template.png` (synthetic benchmark projection only; **not** measured experimental data).
  * `--kinetics-csv` / `--dose-csv`: Processes real wet-lab CSV measurements and outputs `experimental_tht_4pl_curve.png`.

## Quick Start (PowerShell)
```powershell
pip install -r requirements.txt
python .\screening_pipeline.py
python .\admet_profiler.py
python .\plot_library_comparison.py
python .\analyze_tht_ic50.py --demo