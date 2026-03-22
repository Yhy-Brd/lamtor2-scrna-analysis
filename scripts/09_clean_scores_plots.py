import scanpy as sc
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

# =========================
# Paths
# =========================
BASE = Path("/mnt/d/projects/Lamtor2_scRNA")
INPUT = BASE / "data/processed/merged/adata_scored.h5ad"
OUTDIR = BASE / "results/figures"
TABDIR = BASE / "results/tables"

OUTDIR.mkdir(parents=True, exist_ok=True)
TABDIR.mkdir(parents=True, exist_ok=True)

# =========================
# Load data
# =========================
print("Loading scored AnnData...")
adata = sc.read(INPUT)
print(adata)

# =========================
# Checks
# =========================
for col in ["leiden", "EMT_score", "Hypoxia_score"]:
    if col not in adata.obs.columns:
        raise ValueError(f"Colonne absente: {col}")

# =========================
# Summary per cluster
# =========================
summary = (
    adata.obs.groupby("leiden", observed=True)[["EMT_score", "Hypoxia_score"]]
    .agg(["mean", "median", "std", "count"])
)

summary.columns = ["_".join(col).strip() for col in summary.columns.values]
summary = summary.reset_index()

summary.to_csv(TABDIR / "EMT_Hypoxia_cluster_summary_clean.csv", index=False)

# Means only for plotting
means = (
    adata.obs.groupby("leiden", observed=True)[["EMT_score", "Hypoxia_score"]]
    .mean()
    .reset_index()
)

# order clusters by EMT mean
means = means.sort_values("EMT_score", ascending=False).reset_index(drop=True)

# =========================
# 1) UMAP scores
# =========================
emt_max = np.percentile(adata.obs["EMT score"], 95)
hyp_max = np.percentile(adata.obs["Hypoxia score"], 95)

sc.pl.umap(
    adata,
    color=["EMT_score", "Hypoxia_score"],
    cmap="magma",
    vmin=0,
    vmax=[emt_max, hyp_max],  # 🔥 clé ici
    wspace=0.35,
    frameon=False,
    show=False
)
plt.savefig(OUTDIR / "umap_EMT_Hypoxia_scores_clean.png", dpi=300, bbox_inches="tight")
plt.close()

# =========================
# 2) Barplot EMT mean by cluster
# =========================
plt.figure(figsize=(12, 5))
plt.bar(means["leiden"].astype(str), means["EMT_score"])
plt.xticks(rotation=90)
plt.xlabel("Leiden cluster")
plt.ylabel("Mean EMT score")
plt.title("Mean EMT score by cluster")
plt.tight_layout()
plt.savefig(OUTDIR / "barplot_mean_EMT_by_cluster.png", dpi=300, bbox_inches="tight")
plt.close()

# =========================
# 3) Barplot Hypoxia mean by cluster
# =========================
plt.figure(figsize=(12, 5))
plt.bar(means["leiden"].astype(str), means["Hypoxia_score"])
plt.xticks(rotation=90)
plt.xlabel("Leiden cluster")
plt.ylabel("Mean Hypoxia score")
plt.title("Mean Hypoxia score by cluster")
plt.tight_layout()
plt.savefig(OUTDIR / "barplot_mean_Hypoxia_by_cluster.png", dpi=300, bbox_inches="tight")
plt.close()

# =========================
# 4) Top clusters only - violin EMT
# =========================
top_clusters = means["leiden"].astype(str).head(8).tolist()

adata_top = adata[adata.obs["leiden"].astype(str).isin(top_clusters)].copy()
adata_top.obs["leiden"] = pd.Categorical(
    adata_top.obs["leiden"].astype(str),
    categories=top_clusters,
    ordered=True
)

sc.pl.violin(
    adata_top,
    keys="EMT_score",
    groupby="leiden",
    rotation=45,
    stripplot=False,
    jitter=False,
    show=False
)
plt.title("EMT score in top clusters")
plt.savefig(OUTDIR / "violin_EMT_top_clusters_clean.png", dpi=300, bbox_inches="tight")
plt.close()

# =========================
# 5) Top clusters only - violin Hypoxia
# =========================
sc.pl.violin(
    adata_top,
    keys="Hypoxia_score",
    groupby="leiden",
    rotation=45,
    stripplot=False,
    jitter=False,
    show=False
)
plt.title("Hypoxia score in top clusters")
plt.savefig(OUTDIR / "violin_Hypoxia_top_clusters_clean.png", dpi=300, bbox_inches="tight")
plt.close()

print("DONE")
print("Figures saved in:", OUTDIR)
print("Tables saved in:", TABDIR)
