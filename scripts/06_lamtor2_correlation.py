import scanpy as sc
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

BASE = "/mnt/d/projects/lamtor2_scRNA"
IN_FILE = f"{BASE}/data/processed/merged/adata_scored.h5ad"  # 🔥 CHANGÉ
FIG_DIR = f"{BASE}/results/figures"
TAB_DIR = f"{BASE}/results/tables"

adata = sc.read(IN_FILE)

# reprendre raw
adata_raw = adata.raw.to_adata()
adata_raw.obs = adata.obs.copy()
adata = adata_raw

# choisir gène
gene = "LAMTOR2" if "LAMTOR2" in adata.var_names else "ROBLD3"

# expression
expr = adata[:, gene].X.toarray().flatten() if hasattr(adata[:, gene].X, "toarray") else adata[:, gene].X.flatten()

df = pd.DataFrame({
    "LAMTOR2": expr,
    "EMT_score": adata.obs["EMT_score"].values,
    "Hypoxia_score": adata.obs["Hypoxia_score"].values
})

# -------------------------
# Corrélations
# -------------------------
corr_emt = df["LAMTOR2"].corr(df["EMT_score"])
corr_hyp = df["LAMTOR2"].corr(df["Hypoxia_score"])

print("Corr LAMTOR2 vs EMT:", corr_emt)
print("Corr LAMTOR2 vs Hypoxia:", corr_hyp)

# -------------------------
# Scatter EMT
# -------------------------
sns.scatterplot(data=df, x="LAMTOR2", y="EMT_score", alpha=0.2)
plt.savefig(f"{FIG_DIR}/scatter_LAMTOR2_vs_EMT.png")
plt.clf()

# -------------------------
# Scatter Hypoxia
# -------------------------
sns.scatterplot(data=df, x="LAMTOR2", y="Hypoxia_score", alpha=0.2)
plt.savefig(f"{FIG_DIR}/scatter_LAMTOR2_vs_Hypoxia.png")
plt.clf()

# -------------------------
# Moyenne par cluster
# -------------------------
df["leiden"] = adata.obs["leiden"].values

cluster_means = df.groupby("leiden").mean()
cluster_means.to_csv(f"{TAB_DIR}/LAMTOR2_EMT_Hypoxia_cluster_means.csv")

print("DONE")
