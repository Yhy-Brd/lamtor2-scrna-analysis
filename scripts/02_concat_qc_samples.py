import os
import gc
import scanpy as sc
import scipy.sparse as sp
import numpy as np

BASE = "/mnt/d/projects/lamtor2_scRNA"
IN_DIR = f"{BASE}/data/processed/per_sample_qc"
OUT_DIR = f"{BASE}/data/processed/merged"
OUT_FILE = f"{OUT_DIR}/adata_qc_merged.h5ad"

os.makedirs(OUT_DIR, exist_ok=True)

files = sorted([f for f in os.listdir(IN_DIR) if f.endswith("_qc.h5ad")])
print(f"{len(files)} fichiers QC trouvés")

if len(files) == 0:
    raise ValueError("Aucun fichier *_qc.h5ad trouvé.")

adata = sc.read(os.path.join(IN_DIR, files[0]))
if not sp.issparse(adata.X):
    adata.X = sp.csr_matrix(adata.X)
adata.X = adata.X.astype(np.float32)

adata.obs_names_make_unique()
adata.var_names_make_unique()

for f in files[1:]:
    print(f"Adding {f}")
    ad = sc.read(os.path.join(IN_DIR, f))

    if not sp.issparse(ad.X):
        ad.X = sp.csr_matrix(ad.X)
    ad.X = ad.X.astype(np.float32)

    ad.obs_names_make_unique()
    ad.var_names_make_unique()

    tmp = sc.concat([adata, ad], join="inner", merge="same")

    del adata
    del ad
    gc.collect()

    adata = tmp
    print("Current shape:", adata.shape)
    gc.collect()

adata.obs_names_make_unique()
adata.var_names_make_unique()

adata.write(OUT_FILE)
print(f"Saved merged object: {OUT_FILE}")
print(adata)
