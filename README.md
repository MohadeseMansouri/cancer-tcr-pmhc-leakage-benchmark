# cancer-tcr-pmhc-leakage-benchmark
Auditing public cancer TCR-pMHC datasets (VDJdb &amp; McPAS-TCR), eliminating epitope/TCR leakage, and benchmarking sequence-based ML predictors.
# Auditing Public Cancer TCR–pMHC Datasets and Quantifying Data Leakage

## Motivation
Public TCR–pMHC databases are widely used to train sequence-based binding predictors for cancer immunotherapy. However, raw cancer subsets suffer from severe sampling bias, mislabeled non-cancer records, and hidden train–test leakage. This project audits human cancer TCR–pMHC records across **VDJdb** and **McPAS-TCR**, builds a strictly leakage-free benchmark, and evaluates how sequence-based classifiers behave once memorization shortcuts are removed.

---

## 1. Cross-Database Curation & Audit Findings

### VDJdb Audit
* Filtered to human high-confidence records (`vdjdb.score > 0`) and separated true tumor antigens from Type 1 Diabetes and minor histocompatibility antigens (MiHAs) grouped under `HomoSapiens`.
* **Sampling dominance (`WT1`):** Two peptides from `WT1` accounted for **71%** of raw cancer records. Removing `WT1` (`871` remaining records across `14` genes) **reversed** the direction of CDR3β length differences relative to viral controls (Mann–Whitney U test).
* **Layered confounding (`TRBV27`):** After `WT1` removal, apparent `TRBV27` enrichment (jumping from 11% to 23.5%) traced back to mutational scanning experiments in a single gene (`RNF43`), driven by just 7 TCR clones tested across 108 closely related peptide variants.

### McPAS-TCR Audit
* Starting from `2,547` human records labeled `Category == "Cancer"`, `1,489` had both `CDR3β` and `Epitope.peptide` sequences (95.3% validated by pMHC tetramers).
* **Misannotated contaminants (`80` records removed):** Auditing `Antigen.protein` and `PubMed.ID` exposed `56` viral (`CMV`, `HCV`, `HBV`, `HTLV-1 Tax`) and `24` autoimmune/Type 1 Diabetes (`ZNT8`, `DRIP`, `PPI`, `IGRP`, `HCHGA`, `GFAP`) records mislabeled under `Cancer`/`Neoantigen` (primarily imported from control panels in *PMID: 30418433* and *PMID: 11559817*).
* **Gene nomenclature harmonization:** Unified `254` raw protein strings into standard HUGO gene symbols (`Melan-A/MART-1` → `MLANA`, `gp100` → `PMEL`, `CD1` → `CCND1`, `HAFP` → `AFP`, `PP1` → `PPP1CA`) to prevent silent cross-database leakage.

### Merged Benchmark (`data/merged_cancer_benchmark.csv`)
Combining cleaned VDJdb (`871`) and McPAS-TCR (`1,409`) and removing `136` duplicate `(CDR3β, epitope)` pairs yielded:
* **2,144** unique TCR–epitope pairs
* **137** unique cancer genes
* **405** unique epitopes
* **1,686** unique `CDR3β` sequences

---

## 2. Eliminating Epitope and TCR Leakage

Standard epitope-disjoint splitting still leaks TCRs because single clones from mutational scanning studies bind dozens of near-identical variants from the same gene, and three cross-reactive TCRs bridge unrelated genes (e.g., `CAWSETGLGTGELFF` binding both `MLANA` and `IGF2BP2`). Using Union-Find clustering over shared genes, epitopes, and `CDR3β` sequences, the 137 genes were grouped into **132 strictly independent clusters (`strict_group`)**.

| Splitting Strategy | Epitope Leakage (%) | TCR (`CDR3β`) Leakage (%) |
| :--- | :---: | :---: |
| **Random Split (Standard)** | 92.1% | 24.5% |
| **Epitope-Disjoint Split** | 0.0% | 24.9% |
| **Strict Gene+TCR Disjoint (Ours)** | **0.0%** | **0.0%** |

![Data Leakage Across Splitting Strategies](figures/fig_leakage_comparison.png)

---

## 3. Sequence-Based ML Benchmark

To measure the real impact of leakage across model families, four classifiers (linear baseline, tree ensembles, and neural network) were trained on physicochemical and amino-acid composition features across 5 repeated 80/20 splits. Negatives were generated via **within-split 1:1 balanced permutation** (preserving identical epitope and TCR marginal frequencies in positive and negative classes to prevent frequency-shortcut cheating).

| Model | Random Split (Leaky) | Epitope-Disjoint (TCR Leakage) | Strict Gene+TCR Disjoint (Ours) |
| :--- | :---: | :---: | :---: |
| **Logistic Regression** | 0.50 ± 0.00 | 0.50 ± 0.00 | **0.50 ± 0.01** |
| **Random Forest** | 0.84 ± 0.01 | 0.82 ± 0.03 | **0.52 ± 0.02** |
| **Gradient Boosting** | 0.70 ± 0.18 | 0.57 ± 0.15 | **0.53 ± 0.03** |
| **MLP (Neural Net)** | 0.74 ± 0.02 | 0.73 ± 0.01 | **0.50 ± 0.02** |

![ML AUROC Drop Across Splits](figures/fig_ml_auroc_drop_4models.png)

### Key Takeaways
1. **Epitope-disjoint splitting is not enough:** Nonlinear models still achieve high apparent AUROC (`0.82` for Random Forest, `0.73` for MLP) by exploiting leaked TCR clones and within-gene peptide variants.
2. **Performance collapses across all model families on truly unseen cancer genes:** Under strict `Gene+TCR` disjoint evaluation (`0.0%` leakage), AUROC drops to near-random across Random Forest (`0.52`), Gradient Boosting (`0.53`), and MLP (`0.50`).
3. **Linear negative control validates sampling:** Logistic Regression scores `0.50` across all splits, confirming that balanced negative sampling eliminated trivial marginal-frequency artifacts.

---

## Reproducibility
1. Install dependencies: `pip install -r requirements.txt`
2. Run `notebooks/cancer_tcr_audit_and_benchmark.ipynb` end-to-end to reproduce dataset curation, leakage checks, figures, and benchmark metrics.
---

## Limitations & Scope
* **HLA-A2 skew:** Over 95% of curated cancer records are restricted to `HLA-A*02` alleles, limiting generalization across diverse MHC haplotypes.
* **Sequence-only baselines:** The ML benchmark evaluates compositional and physicochemical features of `CDR3β` and epitope sequences alone (without `CDR3α` pairing or 3D structural modeling). Testing protein language models (e.g., ESM-2) or structure-aware architectures on this leakage-free split is a natural next step.

## Data Sources
* **VDJdb:** Shugay et al., *Nucleic Acids Research* (2018); Bagaev et al., *Nucleic Acids Research* (2020).
* **McPAS-TCR:** Tickotsky et al., *Bioinformatics* (2017).
