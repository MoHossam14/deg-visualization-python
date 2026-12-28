# Load required libraries
library(ggplot2)
library(dplyr)
library(ggrepel)
library(pheatmap)

# Set input and output paths inside WSL project folder
data_dir <- "//wsl.localhost/Ubuntu/home/mohamed/bioinfo_month2/data"
out_dir  <- "//wsl.localhost/Ubuntu/home/mohamed/bioinfo_month2/plots_r"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Load datasets
deg  <- read.csv(file.path(data_dir, "deg_results.csv"))
expr <- read.csv(file.path(data_dir, "expression_matrix.csv"), row.names = 1)

# 1. Volcano Plot
deg <- deg %>%
  mutate(
    status = case_when(
      log2FC >= 1  & padj < 0.05 ~ "Up-regulated",
      log2FC <= -1 & padj < 0.05 ~ "Down-regulated",
      TRUE ~ "Not Significant"
    )
  )

top_genes <- deg %>%
  filter(status != "Not Significant") %>%
  arrange(padj) %>%
  head(10)

p_volcano <- ggplot(deg, aes(x = log2FC, y = neg_log10_padj, color = status)) +
  geom_point(alpha = 0.75, size = 2.1) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey45") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey45") +
  geom_text_repel(data = top_genes, aes(label = Gene), size = 3.2, show.legend = FALSE) +
  scale_color_manual(values = c(
    "Up-regulated"    = "#D62728",
    "Down-regulated"  = "#1F77B4",
    "Not Significant" = "grey70"
  )) +
  labs(
    title = "Volcano Plot - Differential Gene Expression (R / ggplot2)",
    x = "log2 Fold Change",
    y = "-log10(Adjusted p-value)",
    color = "Regulation"
  ) +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold"))

ggsave(file.path(out_dir, "volcano_plot_r.png"), p_volcano, width = 7.5, height = 5.2, dpi = 300)

# 2. PCA Plot
pca_res <- prcomp(t(expr), center = TRUE, scale. = TRUE)
var_exp <- round(100 * (pca_res$sdev^2 / sum(pca_res$sdev^2)), 1)

pca_df <- data.frame(
  Sample = rownames(pca_res$x),
  PC1    = pca_res$x[, 1],
  PC2    = pca_res$x[, 2],
  Group  = ifelse(grepl("^Ctrl", rownames(pca_res$x)), "Control", "Treatment")
)

p_pca <- ggplot(pca_df, aes(x = PC1, y = PC2, color = Group, label = Sample)) +
  geom_point(size = 4.5, alpha = 0.9) +
  geom_text_repel(size = 3.8, show.legend = FALSE) +
  scale_color_manual(values = c("Control" = "#1F77B4", "Treatment" = "#D62728")) +
  labs(
    title = "PCA Plot - Sample Clustering (R / ggplot2)",
    x = paste0("PC1 (", var_exp[1], "% variance)"),
    y = paste0("PC2 (", var_exp[2], "% variance)")
  ) +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold"))

ggsave(file.path(out_dir, "pca_plot_r.png"), p_pca, width = 7.0, height = 5.0, dpi = 300)

# 3. Heatmap of Top 15 Most Variable Genes
gene_vars <- apply(expr, 1, var)
top_var_genes <- names(sort(gene_vars, decreasing = TRUE))
heat_mat <- as.matrix(expr[top_var_genes, ])

sample_info <- data.frame(
  Group = ifelse(grepl("^Ctrl", colnames(heat_mat)), "Control", "Treatment"),
  row.names = colnames(heat_mat)
)
ann_colors <- list(Group = c(Control = "#1F77B4", Treatment = "#D62728"))

pheatmap(
  heat_mat,
  scale = "row",
  annotation_col = sample_info,
  annotation_colors = ann_colors,
  color = colorRampPalette(c("#1F77B4", "white", "#D62728"))(100),
  main = "Heatmap - Top 15 Most Variable Genes (Z-score)",
  fontsize = 10,
  filename = file.path(out_dir, "heatmap_plot_r.png"),
  width = 7.2,
  height = 5.8
)

print(p_volcano)
cat("Done! PC1 =", var_exp[1], "%, PC2 =", var_exp[2], "%\n")
