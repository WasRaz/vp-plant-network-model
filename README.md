# Saturated Post-LASSO OLS Multi-Omics Network Model

Custom R pipeline for reconstructing multi-directional ecological, transcriptomic, and microbiome networks across experimental plant communities using a saturated post-LASSO (least absolute shrinkage and selection operator) ordinary least squares (OLS) framework.

## Citation

If you use this code, please cite:
> Waseem Raza, Liangliang Han, Yishuo Huang, Gaofei Jiang, Yufeng Chen, Peter T. M. Veenhuizen, Zhong Wei, Alexandre Jousset, Qirong Shen, Jianghui Xie, George A. Kowalchuk. Microbial volatile-induced phenotypic heterogeneity among clonal plants orchestrates neighbour facilitation. *Nature* (2026).

* **GitHub Repository:** `https://github.com/WasRaz/vp-plant-network-model`
* **Zenodo Archive DOI:** `https://doi.org.10.5281/zenodo.24651534`
* **Source Data (Figshare DOI):** `https://doi.org.[XXXXXXX]`

---

## Methodological Overview

To map direct and indirect pathways linking volatile-primed (VP) plant diversity, rhizosphere microbiome shifts, root transcriptional reprogramming, and plant performance without pseudo-replication or collinearity artifacts, the pipeline executes five steps:

1. **Sample-Level Aggregation (1-to-1 Pot Mapping):**
   Technical replicates are mean-aggregated per physical experimental pot to eliminate pseudo-replication and prevent false-positive path inflation.
2. **Layer-Specific Normalization & Feature Engineering:**
   * **Microbiome latent factors:** Centered log-ratio (CLR) transformed and reduced via sparse PCA (`mixOmics` v6.18), then unit-variance scaled.
   * **Root transcriptome components:** Decomposed via non-negative matrix factorization (NMF) and max-scaled to preserve non-negative boundaries.
   * **Plant traits & biodiversity metrics:** Root biomass, relative interaction index (RII), complementarity effect, and selection effect are standardized via Z-score scaling. Above-ground raw traits (plant height, shoot biomass, seed yield) are excluded from the network node set because they are captured directly within the net biodiversity effect partitioning.
   * **Non-linear terms:** Quadratic terms (`VP-diversity²`) are computed directly from the standardized linear term to avoid scale distortion.
3. **Unconstrained LASSO Variable Selection (`glmnet` v4.1):**
   For each response node in the saturated network, predictor selection is performed via 10-fold cross-validated LASSO regression (`cv.glmnet`, `alpha = 1`, `standardize = FALSE`), selecting active edges at `lambda.min`.
4. **Post-LASSO OLS Parameter Estimation & Significance Filtering:**
   OLS models (`stats::lm`) are refitted exclusively on the LASSO-selected predictor subsets to obtain unbiased, scale-invariant standardized path coefficients (β), P-values, and adjusted R² values, followed by filtering for statistically significant interactions (α = 0.05).
5. **Multi-Omics Driver Extraction:**
   * **Microbiome drivers:** Top 15 amplicon sequence variants (ASVs) ranked by absolute loading weights along the dominant sparse PCA axis.
   * **Transcriptome drivers:** Top 20 root genes ranked by feature weights contributing to the primary NMF basis component.

---

## Code Structure (4 Analysis Modules)

The R workflow (`volatile_primed_network_modeling.R`) comprises four sequential analysis routines covering both **volatile-primed (VP) plants (pooled across all four bacterial strains)** and **naïve neighbour plants**:

1. **VP Plants — Full Saturated Post-LASSO OLS Network:**
   Fits the complete saturated network model across all pooled VP-plant replicates and exports all LASSO-selected path estimates (β, SE, P-value, adjusted R²) plus top ASV/NMF drivers.
2. **Naïve Neighbour Plants — Full Saturated Post-LASSO OLS Network:**
   Fits the complete saturated network model across all naïve neighbour plant replicates and exports all LASSO-selected path estimates (β, SE, P-value, adjusted R²) plus top ASV/NMF drivers.
3. **VP Plants — Significant Interactions Export (P < 0.05):**
   Filters the pooled VP-plant post-LASSO OLS network to retain and export only statistically significant edges (α = 0.05) for downstream network visualization.
4. **Naïve Neighbour Plants — Significant Interactions Export (P < 0.05):**
   Filters the naïve neighbour post-LASSO OLS network to retain and export only statistically significant edges (α = 0.05) for downstream network visualization.

---

## Software Requirements

* **R** (≥ 4.1.0)
* **R Packages:**
  * `glmnet` (v4.1 or higher) — LASSO cross-validation and path selection
  * `mixOmics` (v6.18 or higher) — CLR transformation and sparse PCA
  * `NMF` — Non-negative matrix factorization of root transcriptome profiles
  * `dplyr` / `tidyr` — Pot-level data aggregation, scaling, and edge filtering

Install required packages in R:
```r
install.packages(c("glmnet", "NMF", "dplyr", "tidyr"))
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("mixOmics")
```

---

## Repository Structure

```text
vp-plant-network-model/
├── README.md                          # Pipeline documentation and usage instructions
├── LICENSE                            # MIT License
└── volatile_primed_network_modeling.R # R script containing all 4 VP & naïve network routines
```

---

## Quick Start / Usage

1. Clone this repository:
   ```bash
   git clone https://github.com
   cd vp-plant-network-model
   ```
2. Download the processed pot-level multi-omics source tables from Figshare (`https://doi.org.[XXXXXXX]`) and place them in the working directory.
3. Open and run `volatile_primed_network_modeling.R` in R / RStudio (or via terminal):
   ```bash
   Rscript volatile_primed_network_modeling.R
   ```
4. **Outputs:** Generates full saturated post-LASSO OLS edge tables and filtered significant-interaction edge lists (α = 0.05) separately for **VP plants (pooled)** and **naïve plants**, alongside ranked lists of the top 15 ASV and top 20 NMF gene drivers.

---

## License

This project is licensed under the **MIT License** — see the [LICENSE](LICENSE) file for details.

