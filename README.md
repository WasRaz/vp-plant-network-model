# Hierarchical Stability-Selected Post-LASSO OLS Multi-Omics SEM

Custom R pipeline for reconstructing multi-directional ecological, transcriptomic, and microbiome piecewise structural equation models (SEMs) across experimental plant communities using a 4-tier hierarchical, stability-selected post-LASSO (least absolute shrinkage and selection operator) ordinary least squares (OLS) framework.

## Citation

If you use this code, please cite:
> Waseem Raza, Liangliang Han, Yishuo Huang, Gaofei Jiang, Yufeng Chen, Peter T. M. Veenhuizen, Zhong Wei, Alexandre Jousset, Qirong Shen, Jianghui Xie, George A. Kowalchuk. Microbial volatile-induced phenotypic heterogeneity among clonal plants orchestrates neighbour facilitation. *Nature* (2026).

* **GitHub Repository:** `https://github.com/WasRaz/vp-plant-network-model`
* **Zenodo Archive DOI:** `https://doi.org/10.5281/zenodo.24651534`
* **Source Data (Figshare DOI):** `https://doi.org/[XXXXXXX]`

---

## Methodological Overview

To map direct and indirect pathways linking volatile-primed (VP) plant diversity, rhizosphere microbiome shifts, root transcriptional reprogramming, and plant performance without pseudo-replication or collinearity artifacts, the pipeline executes five steps:

1. **Sample-Level Aggregation (1-to-1 Pot Mapping):**
   Technical replicates are mean-aggregated per physical experimental pot (`pot_id`) and plant type (`naïve` vs. `primed`) to eliminate pseudo-replication and prevent false-positive path inflation.
2. **Layer-Specific Normalization & Feature Engineering:**
   * **Microbiome latent factor (`microbiome_lf1`):** Centered log-ratio (CLR) transformed and reduced via sparse PCA (`mixOmics::spca`, `ncomp = 1`, `keepX = 15`).
   * **Root transcriptome component (`transcript_lf1`):** Decomposed via a pure-R implementation of rank-1 Brunet non-negative matrix factorization (`brunet_nmf_rank1`, `nrun = 10`, Kullback–Leibler divergence objective) to avoid OpenMP/C++ thread conflicts.
   * **Standardization & non-linear terms:** All candidate response and predictor variables are standardized via Z-score scaling (`scale()`) prior to path selection. Quadratic terms (`vp_diversity_squared`) are computed directly from the standardized linear term (`vp_diversity`) to avoid scale distortion.
3. **4-Tier Hierarchical Causal Ordering (`run_hierarchical_sem`):**
   Candidate predictors are constrained across four biological tiers to prevent biologically implausible reverse-causality edges:
   * **Tier 0 (Exogenous):** `vp_diversity`, `vp_diversity_squared`
   * **Tier 1 (Multi-Omics Latent Factors):** `microbiome_lf1`, `transcript_lf1` (predicted by Tier 0 + cross-omics Tier 1)
   * **Tier 2 (Root Morphology):** `root_biomass` (predicted by Tiers 0–1)
   * **Tier 3 (Biodiversity & Interaction Metrics):** `rii_ph`, `rii_sh`, `rii_sy`, `rii_rb`, `compl_ph`, `compl_sh`, `compl_sy`, `select_ph`, `select_sh`, `select_sy` (predicted by Tiers 0–2)
4. **Stability-Selected LASSO & Post-LASSO OLS Estimation (`discover_stable_paths`):**
   For each response node, bootstrap stability selection (`n_boot = 100`) is performed via 10-fold cross-validated LASSO regression (`cv.glmnet`, `alpha = 1`, `standardize = FALSE`, `lambda.min`). Predictors exceeding a selection probability threshold of `0.70` are refitted using OLS (`stats::lm`) to obtain unbiased standardized path coefficients (β), standard errors, *t*-statistics, P-values, bootstrap stability scores, and model adjusted R² values, followed by filtering at α = 0.05.
5. **Multi-Omics Driver Extraction:**
   * **Microbiome drivers:** Top 15 amplicon sequence variants (ASVs) ranked by loading weights along the dominant sparse PCA axis.
   * **Transcriptome drivers:** Top 20 root transcripts ranked by feature weights (`H` matrix) contributing to the primary rank-1 NMF basis component.

---

## Software Requirements

* **R** (≥ 4.1.0)
* **R Packages:**
  * `readxl` — Direct import of Excel multi-omics input sheets (`.xlsx`)
  * `dplyr` — Pot-level data aggregation, cleaning, and summary tables
  * `glmnet` (v4.1 or higher) — Bootstrap stability selection and LASSO cross-validation
  * `mixOmics` (v6.18 or higher) — Sparse PCA on CLR-transformed microbiome data

Install required packages in R:
```r
install.packages(c("readxl", "dplyr", "glmnet"))
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("mixOmics")
```

---

## Repository Structure

```text
vp-plant-network-model/
├── README.md                          # Pipeline documentation and usage instructions
├── LICENSE                            # MIT License
└── volatile_primed_network_modeling.R # R script for hierarchical stability-selected SEM
```

---

## Quick Start & Outputs

1. Clone this repository:
   ```bash
   git clone https://github.com/WasRaz/vp-plant-network-model.git
   cd vp-plant-network-model
   ```
2. Download the four processed pot-level multi-omics source tables from Figshare (`https://doi.org/[XXXXXXX]`) and place them in the root working directory:
   * `plant_traits.xlsx`
   * `microbiome_asv.xlsx`
   * `transcriptome.xlsx`
   * `meta_data.xlsx`
3. Run `volatile_primed_network_modeling.R` in R / RStudio or via terminal:
   ```bash
   Rscript volatile_primed_network_modeling.R
   ```
4. **Generated CSV Outputs:**
   * **Full Stability-Selected SEM Paths:** `SEM_Naive_All_Stable_Paths.csv`, `SEM_Primed_All_Stable_Paths.csv`
   * **Significant SEM Paths (P < 0.05):** `SEM_Naive_Significant_P05.csv`, `SEM_Primed_Significant_P05.csv`
   * **Node-Level Model Fit Summaries (Adjusted R²):** `SEM_Naive_Node_R2_Summary.csv`, `SEM_Primed_Node_R2_Summary.csv`
   * **Top Multi-Omics Drivers:** `Top15_ASVs_Naive.csv`, `Top15_ASVs_Primed_VP.csv`, `Top20_Transcripts_Naive.csv`, `Top20_Transcripts_Primed_VP.csv`

---

## License

This project is licensed under the **MIT License** — see the [LICENSE](LICENSE) file for details.
