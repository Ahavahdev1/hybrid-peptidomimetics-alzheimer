# Hybrid Peptidomimetic Disruptors Targeting Tau Nucleation Cores in Alzheimer's Disease

**Author:** Bruno Loureiro Desidera  
**In Loving Memory:** *Dedicated to **Maria Aparecida Desidera** — victim of Alzheimer's disease. Released freely without patents so that science may reach everyone in need.*

In silico drug-discovery, ADMET profiling, and automated wet-lab kinetic analysis pipeline targeting amyloidogenic steric zipper motifs ($^{306}\text{VQIVYK}^{311}$ / $\text{VQIVKK}$) of the microtubule-associated protein Tau in Alzheimer's Disease.

---

## 1. Scientific Overview & Core Hypothesis

Pathological aggregation of Tau into paired helical filaments (PHFs) is initiated by short hydrophobic hexapeptide cores (PHF6 and PHF6*) that interlock into cross-β steric zippers. While pure poly-cationic peptides (e.g., $\text{Arg}_6$ / `RRRRRR`, $\text{Lys}_6$ / `KKKKKK`) can disrupt fibrillogenesis via electrostatic repulsion, they suffer from two major pharmacological drawbacks:
1. **Off-target membrane reactivity** on neutral non-pathogenic substrates.
2. **Rapid proteolytic degradation** in human serum by endopeptidases targeting contiguous di-basic sites (`R-R`, `K-K`).

To overcome these limitations, we screened a focused library of **hybrid peptidomimetic architectures** combining conformational $\beta$-sheet breakers (Proline/Glycine turns), amphipathic aromatic-cationic motifs (Trp/Tyr/Phe + Arg), and N/C-terminal end-capping (`Ac-SEQ-NH2`).

---

## 2. High-Throughput In Silico Screening Results

Each candidate was evaluated simultaneously against the pathological Tau nucleation motif and an inert poly-alanine control (`AAAAAA`) to quantify its **Therapeutic Selectivity Window** ($\Delta\text{Window}$), alongside an exponential serum stability penalty ($\sigma_{\text{serum}}$):

$$\sigma_{\text{serum}} = \exp\left(-\lambda_{\text{cleave}} \cdot N_{\text{cleave}}\right) \cdot \theta_{\text{cap}}$$

![High-Throughput Peptide Screening Comparison](./screening_library_comparison.png)
*Figure 1: In silico biophysical screening comparing pathological Tau disruption efficacy (colored bars) against off-target control interaction (hatched grey bars). Candidates in green exceed efficacy thresholds while remaining safely below the off-target reactivity cutoff (40.0).*

### Summary of Top Candidates & Controls

| Sequence | Structural Class | Tau Score | Control Score | $\Delta$ Window | Classification |
| :--- | :--- | :---: | :---: | :---: | :--- |
| **`PGRGRG`** | Pro-Gly-Arg Flexible Shield | **79.73** | **21.20** | **58.53** | **HIGH-PRIORITY HIT (Rank #1)** |
| **`RWRWRW`** | Arg-Trp Intercalating Peptide | **92.76** | **37.30** | **55.46** | **HIGH-PRIORITY HIT** |
| `RYRYRY` | Arg-Tyr Amphipathic Blocker | 87.66 | 32.80 | 54.86 | HIGH-PRIORITY HIT |
| `PRPRPR` | Pro-Arg Rigid Disruptor | 84.11 | 30.10 | 54.01 | HIGH-PRIORITY HIT |
| `RFRFRF` | Arg-Phe Hydrophobic Competitor | 83.16 | 35.80 | 47.36 | HIGH-PRIORITY HIT |
| `PGGGQ` | Endogenous Tau Flanking Motif | 53.33 | 5.20 | 48.13 | Sub-Threshold / Safe Control |
| `RRRRRR` | Hexa-Arginine (H-ARD) | 70.88 | 50.50 | 20.38 | Off-Target Liability |
| `KKKKKK` | Hexa-Lysine | 63.86 | 71.50 | -7.64 | Off-Target Cytotoxicity |
| `AAAAAA` | Neutral Control Substrate | 29.76 | 2.50 | 27.26 | Inert Reference |

---

## 3. In Silico ADMET & Physicochemical Profiling (`Ac-SEQ-NH2`)

To prepare for Solid-Phase Peptide Synthesis (Fmoc SPPS), terminal-capped variants (`Ac-` N-terminal acetylation and `-NH2` C-terminal amidation) were evaluated at physiological pH 7.4 using Henderson-Hasselbalch charge modeling and Kyte-Doolittle hydropathy indexing (`admet_profiler.py`).

| Capped Lead | MW (Da) | Charge (pH 7.4) | pI | GRAVY | $\sigma_{\text{serum}}$ | Self-Aggregation Risk | Predicted BBB Class |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- | :--- |
| **`Ac-PGRGRG-NH2`** | **639.69** | **+2.00** | >12.0 | -1.967 | **1.000** | **LOW (Soluble)** | **HIGH (Adsorptive CPP)** |
| **`Ac-RWRWRW-NH2`** | 1086.24 | +3.00 | >12.0 | -2.700 | 1.000 | MOD/HIGH (Monitor CMC) | HIGH (Adsorptive CPP) |
| `Ac-RYRYRY-NH2` | 1017.13 | +2.99 | 11.05 | -2.900 | 1.000 | MOD/HIGH (Monitor CMC) | HIGH (Adsorptive CPP) |
| `Ac-RFRFRF-NH2` | 969.13 | +3.00 | >12.0 | -0.850 | 1.000 | MOD/HIGH (Monitor CMC) | HIGH (Adsorptive CPP) |
| `Ac-PRPRPR-NH2` | 818.95 | +3.00 | >12.0 | -3.050 | 1.000 | LOW (Soluble) | HIGH (Adsorptive CPP) |
| `Ac-RRRRRR-NH2` | 996.17 | +6.00 | >12.0 | -4.500 | 0.651 | LOW (Soluble) | LOW (Needs Nano-Carrier) |
| `Ac-KKKKKK-NH2` | 828.09 | +5.98 | >10.0 | -3.900 | 0.651 | LOW (Soluble) | LOW (Needs Nano-Carrier) |

### Lead Selection Rationale
* **Lead 1 (`Ac-PGRGRG-NH2`):** Combines low molecular weight (639.69 Da), optimal cationic charge (+2.00) for blood-brain barrier (BBB) adsorptive transport, zero contiguous di-basic cleavage sites ($\sigma_{\text{serum}} = 1.000$), and high aqueous solubility without self-aggregation risk.
* **Lead 2 (`Ac-RWRWRW-NH2`):** Uses aromatic indole $\pi\text{-}\pi$ stacking to intercalate into hydrophobic $\beta$-sheet grooves. Because of higher hydrophobicity from three Trp residues, Critical Micelle Concentration (CMC) and peptide-alone controls must be monitored during wet-lab assays.

---

## 4. Wet-Lab Validation Roadmap & Automated ThT / IC50 Pipeline

To bridge computational screening with benchtop validation, this repository includes an automated fluorescence analyzer (`analyze_tht_ic50.py`) built for **Thioflavin T (ThT)** kinetic assays.

> **Important Scientific Note:** The plot below (`tht_ic50_wetlab_template.png`) is a **simulated synthetic projection** generated via `--demo` mode to validate Boltzmann sigmoidal and 4PL regression convergence prior to microplate acquisition. It does **not** represent measured experimental data.

![Simulated Wet-Lab ThT and 4PL IC50 Pipeline Template](./tht_ic50_wetlab_template.png)
*Figure 2: Automated output template generated by `analyze_tht_ic50.py --demo`, demonstrating Boltzmann lag-phase kinetic fitting (Panel A) and 4-Parameter Logistic (4PL) IC50 regression (Panel B) ready to be populated with real microplate reader CSV exports.*

### Experimental Benchtop Guidelines
1. **Fmoc SPPS Synthesis:** Synthesize `Ac-PGRGRG-NH2` (and D-enantiomeric control `d-PGRGRG`) at **>95%** purity (HPLC/MS). Terminal capping is required to prevent artificial zwitterionic end-charges.
2. **Tau Construct & Trigger:** Use recombinant human **Tau-K18** fragment (residues 244–372) induced with low-molecular-weight heparin (1:4 molar ratio) in 10 mM low-salt sodium phosphate buffer (pH 7.4, 1 mM DTT).
3. **ThT Assay & Self-Assembly Controls:** Filter spectroscopic-grade ThT ($20\ \mu\text{M}$) through $0.22\ \mu\text{m}$ PVDF membranes ($\lambda_{\text{ex}} = 440\text{ nm}$, $\lambda_{\text{em}} = 485\text{ nm}$, $37^\circ\text{C}$). Run inhibitor-only negative controls across 5–50 μM to rule out micellization artifacts (especially for `Ac-RWRWRW-NH2`).
4. **Far-UV CD & TEM:** Confirm suppression of the $218\text{ nm}$ cross-β sheet minimum via Circular Dichroism in low-absorbance phosphate/fluoride buffer and verify fibril absence via negative-stain TEM at 48h.

---

## 5. Repository Contents

### Computational Discovery Scripts
* `mea_alzheimer_engine.py` — Core thermodynamic free-energy, Coulombic repulsion, aromatic $\pi$-$\pi$ stacking, and Keil-rule serum cleavage decay simulator.
* `screening_pipeline.py` — High-throughput screening across 15 peptide architectures. Exports `candidatos_cura_alzheimer_ranqueados.csv` and `candidatos_screening.json`.
* `admet_profiler.py` — Physicochemical & ADMET profiler for `Ac-SEQ-NH2` peptides. Exports `admet_profile_report.csv` and `admet_profile_report.json`.
* `plot_library_comparison.py` — Generates `screening_library_comparison.png` (300 DPI).

### Wet-Lab Analysis Tools
* `analyze_tht_ic50.py` — Fits Boltzmann sigmoidal kinetics ($t_{1/2}$, lag extension, $R^2$) and 4PL dose-response curves (IC50, Hill slope, residual aggregation, $R^2$).
* `wetlab_kinetics_template.csv` & `wetlab_dose_response_template.csv` — Blank microplate templates generated via `--export-templates`.

---

## 6. Quick Start (PowerShell / CLI)

```powershell
# 1. Install dependencies
pip install -r requirements.txt

# 2. Run in silico screening, ADMET profiling, and plot generation
python .\screening_pipeline.py
python .\admet_profiler.py
python .\plot_library_comparison.py

# 3. Preview wet-lab pipeline (simulated benchmark) and generate blank CSV templates
python .\analyze_tht_ic50.py --demo
python .\analyze_tht_ic50.py --export-templates

# 4. Run on REAL microplate CSV data once experimental results are acquired
python .\analyze_tht_ic50.py --kinetics-csv wetlab_kinetics_template.csv --dose-csv wetlab_dose_response_template.csv
```

---

## 7. Scientific Manuscript (Full PDF)

The complete manuscript detailing the thermodynamic modeling, high-throughput screening, ADMET profiling, and wet-lab validation protocol is available directly in this repository:

* **Full Manuscript (PDF):** [`Tau_Inhibition_Paper.pdf`](./Tau_Inhibition_Paper.pdf)
* **LaTeX Source:** [`manuscript.tex`](./manuscript.tex)

---

## 8. Intellectual Property Governance, Open Science & Commercial Distinction

To maintain complete legal transparency and safeguard the humanitarian mission of this work, an explicit distinction is established between the **Open Alzheimer's Research** and the **Commercial MEA Platform Engine**:

### 🕊️ 1. Alzheimer's Research & Tau Disruptors (100% FREE & ZERO ROYALTIES — 0%)
* **Absolute Royalty-Free Access (0%):** The lead peptidomimetic sequences disclosed in this repository (`Ac-PGRGRG-NH2`, `Ac-RWRWRW-NH2`, etc.) and their mechanism of targeting Tau steric-zipper nucleation cores are permanently **free of any royalties or licensing fees**.
* **Defensive Prior Art (Anti-Monopoly Pledge):** The public disclosure of these structures, along with their thermodynamic and ADMET datasets, establishes defensive prior art. This legally invalidates novelty for subsequent patent claims, preventing pharmaceutical monopolies from patenting these specific molecules.
* **Dedicated Humanitarian Purpose:** Dedicated in loving memory of **Maria Aparecida Desidera**. Academic institutions, university labs, non-profit foundations, and public health systems (e.g., SUS) are expressly granted full freedom to synthesize, benchmark, and advance these molecules for non-profit, affordable patient access.
* **Code, Data & Manuscript License:** Released under **[CC BY-NC-SA 4.0](./LICENSE)** (Attribution – NonCommercial – ShareAlike).
* **Scientific Validation Notice:** All leads reported here are *in silico* predictions awaiting experimental wet-lab validation (ThT, CD, TEM). Researchers executing benchtop protocols are invited to open an Issue or Pull Request with raw CSV findings.

---

### 💼 2. Commercial Drug Candidates via MEA Platform (The 1.5% Royalty Clause)
* **Proprietary MEA Drug Discovery Engine:** The core algorithmic architecture, quantum-resonance screening pipelines, and predictive simulation engines remain the intellectual property of the MEA ecosystem.
* **Commercial Royalty Framework (1.5%):** Any **new molecular candidates**, custom-screened chemical libraries, or tailored therapeutic leads generated commercially for enterprise biotechs or pharmaceutical partners via the MEA Platform operate under a standard **1.5% commercialization royalty / success-fee agreement**.
* **Open Science Sustainability Fund:** The 1.5% revenue stream generated from enterprise commercial contracts directly funds high-performance cloud compute infrastructure and sustains ongoing, unpatented humanitarian research initiatives.

---

### ⚖️ Intellectual Property Summary

| Asset / Discovery | Legal Status | Patentability | Royalties |
| :--- | :---: | :---: | :---: |
| **Tau Inhibitor Leads (This Repository)** | CC BY-NC-SA 4.0 (Defensive Prior Art) | ❌ No (Defensive Prior Art) | **0% (Free & Open)** |
| **New Custom Leads Generated via MEA Platform** | Commercial Enterprise License | ✅ Yes (By Commercial Client) | **1.5% (MEA Royalty)** |

---

## 9. Cryptographic Integrity & Timestamp Proof (SHA-256)

To establish verifiable **Prior Art** and guarantee byte-for-byte integrity of the manuscript, screening datasets, figures, and simulation scripts:

* **Timestamp (UTC):** `2026-12-13 12:12:23 UTC`
* **Manuscript PDF SHA-256 (`Tau_Inhibition_Paper.pdf`):** `761b9562fe0551f2b58d5824d128d42612dc87e712975a9397b47d41efa43076`
* **Master Manifest SHA-256 (`SHA256SUMS.txt`):** `d187a8a99229810b1c6face377d47c0138697695bc8b2950b60c3e42f36831e4`
* **Full File Checksums:** [`SHA256SUMS.txt`](./SHA256SUMS.txt)

### Verify Integrity Locally
```bash
# Linux / macOS / Git Bash
sha256sum -c SHA256SUMS.txt
```
```powershell
# Windows PowerShell
Get-FileHash .\Tau_Inhibition_Paper.pdf -Algorithm SHA256
```