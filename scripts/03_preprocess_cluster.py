import os
import scanpy as sc
import scipy.sparse as sp
import numpy as np

BASE = "/mnt/d/projects/lamtor2_scRNA"
IN_FILE = f"{BASE}/data/processed/merged/adata_qc_merged.h5ad"
OUT_FILE = f"{BASE}/data/processed/merged/adata_clustered.h5ad"
FIG_DIR = f"{BASE}/results/figures"

os.makedirs(FIG_DIR, exist_ok=True)

sc.settings.figdir = FIG_DIR
sc.settings.set_figure_params(dpi=120, facecolor="white")

adata = sc.read(IN_FILE)
print(adata)

if not sp.issparse(adata.X):
    adata.X = sp.csr_matrix(adata.X)
adata.X = adata.X.astype(np.float32)

adata.raw = adata.copy()

sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)

sc.pp.highly_variable_genes(adata, n_top_genes=3000, flavor="seurat_v3")
adata = adata[:, adata.var.highly_variable].copy()


sc.tl.pca(adata, svd_solver="arpack")
sc.pl.pca_variance_ratio(adata, log=True, save="_variance_ratio.png")

sc.pp.neighbors(adata, n_neighbors=15, n_pcs=30)
sc.tl.umap(adata)
sc.tl.leiden(adata, resolution=0.6)


adata.write(OUT_FILE)
print(f"Saved clustered object: {OUT_FILE}")
print(adata)
