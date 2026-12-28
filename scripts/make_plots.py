import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

np.random.seed(42)

# 1. Create a realistic differential gene expression table
n = 300
genes = [f"GENE_{i}" for i in range(1, n + 1)]
log2fc = np.random.normal(0, 1.3, n)
padj = np.random.uniform(0.06, 0.9, n)

# Add clear upregulated & downregulated genes
up_genes = ["TP53", "BRCA1", "BAX", "CDK2", "CDKN1A"]
dn_genes = ["MYC", "EGFR", "KRAS", "BCL2", "VEGFA"]
for i, g in enumerate(up_genes):
    genes[i], log2fc[i], padj[i] = g, np.random.uniform(1.8, 3.6), 10 ** (-np.random.uniform(2.5, 5.0))
for i, g in enumerate(dn_genes, start=len(up_genes)):
    genes[i], log2fc[i], padj[i] = g, -np.random.uniform(1.8, 3.6), 10 ** (-np.random.uniform(2.5, 5.0))

df = pd.DataFrame({"Gene": genes, "log2FC": log2fc, "padj": padj})
df["neg_log10_padj"] = -np.log10(df["padj"])
df.to_csv("data/deg_results.csv", index=False)

# 2. Volcano Plot
colors = np.where(
    (df["log2FC"] >= 1) & (df["padj"] < 0.05), "#dc2626",
    np.where((df["log2FC"] <= -1) & (df["padj"] < 0.05), "#2563eb", "#94a3b8")
)
fig, ax = plt.subplots(figsize=(7.5, 4.8), dpi=200)
ax.scatter(df["log2FC"], df["neg_log10_padj"], c=colors, alpha=0.8, s=28)
ax.axvline(1, color="#475569", linestyle="--", linewidth=1)
ax.axvline(-1, color="#475569", linestyle="--", linewidth=1)
ax.axhline(-np.log10(0.05), color="#475569", linestyle="--", linewidth=1)
for _, row in df[df["Gene"].isin(up_genes + dn_genes)].iterrows():
    ax.text(row["log2FC"], row["neg_log10_padj"] + 0.12, row["Gene"], fontsize=7.5, ha="center")
ax.set_xlabel("Log2 Fold Change (Treated vs Control)")
ax.set_ylabel("-log10(Adjusted p-value / FDR)")
ax.set_title("Volcano Plot - Differential Gene Expression")
plt.tight_layout()
plt.savefig("plots/volcano_plot.png", dpi=200)
plt.close()

# 3. Heatmap of the 10 key genes
heat_genes = up_genes + dn_genes
samples = ["Ctrl_1", "Ctrl_2", "Ctrl_3", "Treat_1", "Treat_2", "Treat_3"]
vals = []
for g in heat_genes:
    if g in up_genes:
        vals.append([-1.0 + np.random.normal(0, 0.2), -0.9 + np.random.normal(0, 0.2), -1.1 + np.random.normal(0, 0.2),
                      1.1 + np.random.normal(0, 0.2),  1.0 + np.random.normal(0, 0.2),  0.9 + np.random.normal(0, 0.2)])
    else:
        vals.append([ 1.0 + np.random.normal(0, 0.2),  0.9 + np.random.normal(0, 0.2),  1.1 + np.random.normal(0, 0.2),
                     -1.1 + np.random.normal(0, 0.2), -1.0 + np.random.normal(0, 0.2), -0.9 + np.random.normal(0, 0.2)])

heat_df = pd.DataFrame(vals, index=heat_genes, columns=samples)
fig, ax = plt.subplots(figsize=(7.0, 4.6), dpi=200)
sns.heatmap(heat_df, cmap="RdBu_r", center=0, annot=True, fmt=".1f", linewidths=0.5, ax=ax)
ax.set_title("Heatmap - Top 10 Differentially Expressed Genes")
plt.tight_layout()
plt.savefig("plots/heatmap_plot.png", dpi=200)
plt.close()

print("Done! Created data/deg_results.csv, plots/volcano_plot.png, and plots/heatmap_plot.png")
