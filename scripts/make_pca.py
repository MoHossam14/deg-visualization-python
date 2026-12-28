import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

np.random.seed(7)

# 1. Create a 50-gene x 6-sample expression matrix (Control vs Treated)
n_genes = 50
genes = [f"GENE_{i}" for i in range(1, n_genes + 1)]
samples = ["Ctrl_1", "Ctrl_2", "Ctrl_3", "Treat_1", "Treat_2", "Treat_3"]
groups = ["Control", "Control", "Control", "Treated", "Treated", "Treated"]

# Baseline noise across genes
expr = np.random.normal(loc=5.0, scale=0.8, size=(n_genes, 6))
# Add true biological signal separating Treated from Control on first 18 genes
expr[:10, 3:] += 2.6
expr[10:18, 3:] -= 2.4

expr_df = pd.DataFrame(expr, index=genes, columns=samples)
expr_df.to_csv("data/expression_matrix.csv")

# 2. Standardize (Z-score per gene) & compute PCA via SVD (no sklearn needed)
X = expr_df.T.values
X_std = (X - X.mean(axis=0)) / X.std(axis=0, ddof=1)
U, S, Vt = np.linalg.svd(X_std, full_matrices=False)
coords = U * S
var_exp = (S ** 2) / np.sum(S ** 2) * 100

pc1_var, pc2_var = var_exp[0], var_exp[1]

# 3. Plot publication-ready PCA
fig, ax = plt.subplots(figsize=(7.2, 4.8), dpi=200)
color_map = {"Control": "#2563eb", "Treated": "#dc2626"}
for grp in ["Control", "Treated"]:
    idx = [i for i, g in enumerate(groups) if g == grp]
    ax.scatter(
        coords[idx, 0], coords[idx, 1],
        s=110, color=color_map[grp], label=f"{grp} Samples",
        edgecolors="#ffffff", linewidth=1.3, zorder=3
    )

for i, name in enumerate(samples):
    ax.annotate(
        name, (coords[i, 0], coords[i, 1]),
        xytext=(7, 5), textcoords="offset points", fontsize=9, fontweight="bold"
    )

ax.axhline(0, color="#cbd5e1", linestyle="--", linewidth=0.9, zorder=1)
ax.axvline(0, color="#cbd5e1", linestyle="--", linewidth=0.9, zorder=1)
ax.set_xlabel(f"PC1 ({pc1_var:.1f}% variance explained)", fontweight="bold")
ax.set_ylabel(f"PC2 ({pc2_var:.1f}% variance explained)", fontweight="bold")
ax.set_title("PCA Plot - Sample Clustering (Control vs Treated)", fontweight="bold", pad=10)
ax.legend(frameon=True, facecolor="#f8fafc", edgecolor="#cbd5e1")
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)

plt.tight_layout()
plt.savefig("plots/pca_plot.png", dpi=200)
plt.close()

print(f"Done! PC1={pc1_var:.1f}%, PC2={pc2_var:.1f}% -> saved plots/pca_plot.png")
