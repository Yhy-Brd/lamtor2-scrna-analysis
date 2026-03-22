import scanpy as sc
import matplotlib.pyplot as plt
from pathlib import Path

# =========================
# Paths
# =========================
BASE = Path("/mnt/d/projects/Lamtor2_scRNA")
INPUT = BASE / "data/processed/merged/adata_clustered.h5ad"
OUTDIR = BASE / "results/figures"
OUTDIR.mkdir(parents=True, exist_ok=True)

# =========================
# Load
# =========================
print("Loading AnnData...")
adata = sc.read(INPUT)
print(adata)

# =========================
# Checks
# =========================
if "X_umap" not in adata.obsm:
    raise ValueError("UMAP embeddings absents : 'X_umap' non trouvé dans adata.obsm")

for col in ["leiden", "tumor_group", "sample_id"]:
    if col not in adata.obs.columns:
        print(f"Warning: {col} absent de adata.obs")

# =========================
# 1) UMAP Leiden seul
# =========================
sc.pl.umap(
    adata,
    color="leiden",
    legend_loc="on data",
    title="UMAP colored by Leiden clusters",
    frameon=False,
    show=False
)
plt.savefig(OUTDIR / "umap_leiden_clean.png", dpi=300, bbox_inches="tight")
plt.close()

# =========================
# 2) UMAP tumor group seul
# =========================
if "tumor_group" in adata.obs.columns:
    sc.pl.umap(
        adata,
        color="tumor_group",
        title="UMAP colored by tumor group",
        frameon=False,
        show=False
    )
    plt.savefig(OUTDIR / "umap_tumor_group_clean.png", dpi=300, bbox_inches="tight")
    plt.close()

# =========================
# 3) Figure combinée propre
# =========================
colors_to_plot = ["leiden"]
if "tumor_group" in adata.obs.columns:
    colors_to_plot.append("tumor_group")

sc.pl.umap(
    adata,
    color=colors_to_plot,
    wspace=0.35,
    frameon=False,
    show=False
)
plt.savefig(OUTDIR / "umap_clusters_tumor_group_clean.png", dpi=300, bbox_inches="tight")
plt.close()

# =========================
# 4) sample_id sans légende
# =========================
if "sample_id" in adata.obs.columns:
    sc.pl.umap(
        adata,
        color="sample_id",
        legend_loc=None,
        title="UMAP colored by sample_id (legend hidden)",
        frameon=False,
        show=False
    )
    plt.savefig(OUTDIR / "umap_sample_id_no_legend.png", dpi=300, bbox_inches="tight")
    plt.close()

print("DONE")
print("Saved in:", OUTDIR)
