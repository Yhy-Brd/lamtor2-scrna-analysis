import os
import re
import gc
import scanpy as sc
import pandas as pd
import scipy.sparse as sp
import numpy as np

BASE = "/mnt/d/projects/lamtor2_scRNA"
RAW_DIR = f"{BASE}/data/raw"
OUT_DIR = f"{BASE}/data/processed/per_sample_qc"
TABLE_DIR = f"{BASE}/results/tables"

os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs(TABLE_DIR, exist_ok=True)

def get_sample_prefixes(raw_dir):
    files = os.listdir(raw_dir)
    prefixes = sorted(set(
        re.sub(r"_matrix\.mtx\.gz$", "", f)
        for f in files if f.endswith("_matrix.mtx.gz")
    ))
    return prefixes

def infer_tumor_group(sample_name: str) -> str:
    s = sample_name.upper()
    if "GBM" in s:
        return "GBM"
    if "LGG" in s:
        return "LGG"
    return "Unknown"

sample_prefixes = get_sample_prefixes(RAW_DIR)
print(f"{len(sample_prefixes)} samples détectés")

summary = []

for i, sample in enumerate(sample_prefixes, 1):
    print(f"\n[{i}/{len(sample_prefixes)}] Loading {sample}")

    matrix_path = os.path.join(RAW_DIR, f"{sample}_matrix.mtx.gz")
    features_path = os.path.join(RAW_DIR, f"{sample}_features.tsv.gz")
    barcodes_path = os.path.join(RAW_DIR, f"{sample}_barcodes.tsv.gz")

    ad = sc.read_mtx(matrix_path).T

    features = pd.read_csv(features_path, sep="\t", header=None, compression="gzip")
    barcodes = pd.read_csv(barcodes_path, sep="\t", header=None, compression="gzip")

    if features.shape[1] >= 2:
        gene_ids = features.iloc[:, 0].astype(str).values
        gene_symbols = features.iloc[:, 1].astype(str).values
    else:
        gene_ids = features.iloc[:, 0].astype(str).values
        gene_symbols = features.iloc[:, 0].astype(str).values

    ad.var["gene_id"] = gene_ids
    ad.var["gene_symbol"] = gene_symbols
    ad.var_names = gene_symbols
    ad.var_names_make_unique()

    ad.obs_names = barcodes.iloc[:, 0].astype(str).values
    ad.obs_names_make_unique()

    ad.obs["sample_id"] = sample
    ad.obs["tumor_group"] = infer_tumor_group(sample)

    if not sp.issparse(ad.X):
        ad.X = sp.csr_matrix(ad.X)
    ad.X = ad.X.astype(np.float32)

    ad.var["mt"] = ad.var_names.str.upper().str.startswith("MT-")
    sc.pp.calculate_qc_metrics(ad, qc_vars=["mt"], inplace=True)

    n_cells_before = ad.n_obs
    n_genes_before = ad.n_vars

    ad = ad[ad.obs["n_genes_by_counts"] >= 200].copy()
    ad = ad[ad.obs["total_counts"] >= 500].copy()
    ad = ad[ad.obs["pct_counts_mt"] <= 20].copy()

    sc.pp.filter_genes(ad, min_cells=3)

    n_cells_after = ad.n_obs
    n_genes_after = ad.n_vars

    out_file = os.path.join(OUT_DIR, f"{sample}_qc.h5ad")
    ad.write(out_file)

    summary.append({
        "sample_id": sample,
        "tumor_group": ad.obs["tumor_group"].iloc[0] if ad.n_obs > 0 else "Unknown",
        "cells_before": n_cells_before,
        "genes_before": n_genes_before,
        "cells_after": n_cells_after,
        "genes_after": n_genes_after,
        "output_file": out_file
    })

    print(f"Saved {out_file}")
    print(f"Cells: {n_cells_before} -> {n_cells_after} | Genes: {n_genes_before} -> {n_genes_after}")

    del ad
    gc.collect()

summary_df = pd.DataFrame(summary)
summary_path = os.path.join(TABLE_DIR, "per_sample_qc_summary.csv")
summary_df.to_csv(summary_path, index=False)

print(f"\nQC terminé. Résumé sauvegardé : {summary_path}")
