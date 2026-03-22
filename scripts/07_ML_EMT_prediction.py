import os
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

from sklearn.model_selection import train_test_split
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import r2_score, mean_squared_error
import matplotlib.pyplot as plt

# =========================
# Paths
# =========================
INPUT_H5AD = "/mnt/d/projects/Lamtor2_scRNA/data/processed/merged/adata_scored.h5ad"
OUT_DIR = "/mnt/d/projects/Lamtor2_scRNA/results/ml_emt_prediction"
os.makedirs(OUT_DIR, exist_ok=True)

# =========================
# Parameters
# =========================
TARGET_COL = "EMT_score"
N_HVG = 3000
MAX_CELLS = 50000      # subsampling pour éviter de saturer la RAM
TEST_SIZE = 0.20
RANDOM_STATE = 42

print("Loading AnnData...")
adata = sc.read(INPUT_H5AD)
print(adata)

if TARGET_COL not in adata.obs.columns:
    raise ValueError(f"{TARGET_COL} introuvable dans adata.obs")

# =========================
# Recompute HVG if needed
# =========================
if "highly_variable" not in adata.var.columns:
    print("Calcul des HVG...")
    sc.pp.highly_variable_genes(
        adata,
        n_top_genes=N_HVG,
        flavor="seurat_v3"
    )

hvg_mask = adata.var["highly_variable"].values
n_hvg_found = int(hvg_mask.sum())
print(f"HVG détectés : {n_hvg_found}")

adata_hvg = adata[:, hvg_mask].copy()
print(f"Subset HVG -> {adata_hvg.shape}")

# =========================
# Subsampling
# =========================
if adata_hvg.n_obs > MAX_CELLS:
    np.random.seed(RANDOM_STATE)
    idx = np.random.choice(adata_hvg.n_obs, MAX_CELLS, replace=False)
    adata_hvg = adata_hvg[idx, :].copy()

print(f"After subsampling -> {adata_hvg.shape}")

# =========================
# X / y
# =========================
X = adata_hvg.X
y = adata_hvg.obs[TARGET_COL].astype(float).values
gene_names = adata_hvg.var_names.tolist()

print("Converting matrix...")
if sp.issparse(X):
    X = X.toarray()
else:
    X = np.asarray(X)

X = X.astype(np.float32)
y = np.asarray(y, dtype=np.float32)

print("Cleaning NaN/Inf...")
X = np.nan_to_num(X, nan=0.0, posinf=0.0, neginf=0.0)
y = np.nan_to_num(y, nan=0.0, posinf=0.0, neginf=0.0)

print(f"X shape: {X.shape}")
print(f"y shape: {y.shape}")

# =========================
# Train / test split
# =========================
X_train, X_test, y_train, y_test = train_test_split(
    X, y,
    test_size=TEST_SIZE,
    random_state=RANDOM_STATE
)

print(f"Train: {X_train.shape}")
print(f"Test: {X_test.shape}")

# =========================
# Model
# =========================
print("Training RandomForestRegressor...")
rf = RandomForestRegressor(
    n_estimators=50,
    max_depth=20,
    random_state=RANDOM_STATE,
    n_jobs=6,
    verbose=1
)

rf.fit(X_train, y_train)
y_pred = rf.predict(X_test)

# =========================
# Metrics
# =========================
r2 = r2_score(y_test, y_pred)
rmse = np.sqrt(mean_squared_error(y_test, y_pred))

print(f"R2 = {r2:.4f}")
print(f"RMSE = {rmse:.4f}")

metrics_df = pd.DataFrame({
    "metric": ["R2", "RMSE", "n_cells_used", "n_genes_used"],
    "value": [r2, rmse, X.shape[0], X.shape[1]]
})
metrics_df.to_csv(os.path.join(OUT_DIR, "rf_metrics.csv"), index=False)

# =========================
# Feature importance
# =========================
importance_df = pd.DataFrame({
    "gene": gene_names,
    "importance": rf.feature_importances_
}).sort_values("importance", ascending=False)

importance_df.to_csv(
    os.path.join(OUT_DIR, "rf_feature_importance.csv"),
    index=False
)

top20 = importance_df.head(20)
print("\nTop 20 important genes:")
print(top20)

# =========================
# Plot top 20
# =========================
plt.figure(figsize=(8, 6))
plt.barh(top20["gene"][::-1], top20["importance"][::-1])
plt.xlabel("Feature importance")
plt.ylabel("Gene")
plt.title("Top 20 genes predicting EMT score")
plt.tight_layout()
plt.savefig(os.path.join(OUT_DIR, "rf_top20_genes.png"), dpi=300)
plt.close()

# =========================
# Prediction vs truth
# =========================
plt.figure(figsize=(6, 6))
plt.scatter(y_test, y_pred, alpha=0.4, s=10)
plt.xlabel("Observed EMT score")
plt.ylabel("Predicted EMT score")
plt.title(f"Random Forest EMT prediction\nR2={r2:.3f} | RMSE={rmse:.3f}")

vmin = min(y_test.min(), y_pred.min())
vmax = max(y_test.max(), y_pred.max())
plt.plot([vmin, vmax], [vmin, vmax], linestyle="--")
plt.tight_layout()
plt.savefig(os.path.join(OUT_DIR, "rf_observed_vs_predicted.png"), dpi=300)
plt.close()

print("DONE")
print(f"Results saved in: {OUT_DIR}")
