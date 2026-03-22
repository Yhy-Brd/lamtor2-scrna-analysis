import scanpy as sc
import pandas as pd
import matplotlib.pyplot as plt

BASE = "/mnt/d/projects/lamtor2_scRNA"
IN_FILE = f"{BASE}/data/processed/merged/adata_clustered.h5ad"
FIG_DIR = f"{BASE}/results/figures"
TAB_DIR = f"{BASE}/results/tables"

sc.settings.figdir = FIG_DIR
sc.settings.set_figure_params(dpi=140, facecolor="white")

adata = sc.read(IN_FILE)

# Revenir aux gènes complets
adata_raw = adata.raw.to_adata()

# Garder les annotations de l'objet clusterisé
adata_raw.obs = adata.obs.copy()
adata = adata_raw

# Choix du gène
if "LAMTOR2" in adata.var_names:
    gene = "LAMTOR2"
elif "ROBLD3" in adata.var_names:
    gene = "ROBLD3"
else:
    raise ValueError("LAMTOR2 / ROBLD3 absent même dans raw.")

print(f"Gène trouvé : {gene}")

# ----------------------------
# 1) UMAP
# ----------------------------
sc.pl.umap(
    adata,
    color=gene,
    cmap="viridis",
    save="_LAMTOR2_UMAP.png",
    show=False
)

# ----------------------------
# 2) Moyenne d'expression par cluster
# ----------------------------
cluster_means = (
    pd.DataFrame({
        "leiden": adata.obs["leiden"].astype(str).values,
        gene: adata[:, gene].X.toarray().flatten() if hasattr(adata[:, gene].X, "toarray")
              else adata[:, gene].X.flatten()
    })
    .groupby("leiden")[gene]
    .mean()
    .sort_values(ascending=False)
)

cluster_means.to_csv(f"{TAB_DIR}/LAMTOR2_cluster_means.csv")

top_clusters = cluster_means.head(8).index.tolist()
print("Top clusters:", top_clusters)

# ----------------------------
# 3) Violin seulement sur les top clusters
# ----------------------------
adata_top = adata[adata.obs["leiden"].isin(top_clusters)].copy()

# garder l'ordre
adata_top.obs["leiden"] = pd.Categorical(
    adata_top.obs["leiden"],
    categories=top_clusters,
    ordered=True
)

sc.pl.violin(
    adata_top,
    keys=gene,
    groupby="leiden",
    stripplot=False,
    rotation=45,
    save="_LAMTOR2_violin_top_clusters.png",
    show=False
)

# ----------------------------
# 4) Dotplot
# ----------------------------
sc.pl.dotplot(
    adata,
    var_names=[gene],
    groupby="leiden",
    standard_scale=None,
    save="_LAMTOR2_dotplot.png",
    show=False
)

# ----------------------------
# 5) Matrixplot
# ----------------------------
sc.pl.matrixplot(
    adata,
    var_names=[gene],
    groupby="leiden",
    cmap="viridis",
    save="_LAMTOR2_matrixplot.png",
    show=False
)

print("Figures sauvegardées.")

