# DEG Visualization (Python & R)

Publication-style RNA-seq differential gene expression (DEG) visualization project built in both **Python** (pandas, matplotlib, seaborn, numpy) and **R** (ggplot2, dplyr, ggrepel, pheatmap).

## Dataset
- data/deg_results.csv: Differential expression results (300 genes: Gene, log2FC, padj, neg_log10_padj)
- data/expression_matrix.csv: Expression matrix (50 genes across Ctrl_1..3 and Treat_1..3)

## Python Visualizations (scripts/make_plots.py, scripts/make_pca.py)

### Volcano Plot
<img src="plots/volcano_plot.png" width="650" />

### Heatmap
<img src="plots/heatmap_plot.png" width="650" />

### PCA Plot (PC1 = 38.3%, PC2 = 21.1%)
<img src="plots/pca_plot.png" width="650" />

## R Visualizations (scripts/make_plots.R)

### Volcano Plot (ggplot2 + ggrepel)
<img src="plots_r/volcano_plot_r.png" width="650" />

### PCA Plot (prcomp + ggplot2)
<img src="plots_r/pca_plot_r.png" width="650" />

### Heatmap (pheatmap, Z-score scaled)
<img src="plots_r/heatmap_plot_r.png" width="650" />

## Cross-Language Validation
PCA results computed independently using **NumPy SVD (Python)** and **prcomp (R)** produced identical explained variance (**PC1 = 38.3%, PC2 = 21.1%**).

## How to Run
- Python: run python scripts/make_plots.py and python scripts/make_pca.py
- R / RStudio: open scripts/make_plots.R and press Ctrl + Shift + Enter
