import scanpy as sc
import os

BASE = "/mnt/d/projects/lamtor2_scRNA"
IN_FILE = f"{BASE}/data/processed/merged/adata_clustered.h5ad"
OUT_FILE = f"{BASE}/data/processed/merged/adata_scored.h5ad"
FIG_DIR = f"{BASE}/results/figures"

sc.settings.figdir = FIG_DIR
sc.settings.set_figure_params(dpi=120, facecolor="white")

adata = sc.read(IN_FILE)

emt_genes = ["VIM", "FN1", "CD44", "ZEB1", "SNAI1", "SNAI2"]
hypoxia_genes = ["HIF1A", "VEGFA", "LDHA", "SLC2A1", "CA9", "ENO1"]

emt_genes_found = [g for g in emt_genes if g in adata.var_names]
hypoxia_genes_found = [g for g in hypoxia_genes if g in adata.var_names]

print("EMT genes found:", emt_genes_found)
print("Hypoxia genes found:", hypoxia_genes_found)

if len(emt_genes_found) >= 2:
    sc.tl.score_genes(adata, emt_genes_found, score_name="EMT_score")

if len(hypoxia_genes_found) >= 2:
    sc.tl.score_genes(adata, hypoxia_genes_found, score_name="Hypoxia_score")

plot_vars = [x for x in ["EMT_score", "Hypoxia_score"] if x in adata.obs.columns]

if len(plot_vars) > 0:
    sc.pl.umap(adata, color=plot_vars, save="_EMT_Hypoxia_scores.png")
    sc.pl.violin(adata, keys=plot_vars, groupby="leiden", rotation=90, save="_EMT_Hypoxia_violin_by_cluster.png")

adata.write(OUT_FILE)
print(f"Saved scored object: {OUT_FILE}")
