# Single-cell RNA-seq analysis of tumor microenvironment

## Focus on LAMTOR2 and EMT/Hypoxia programs

---

## Project objective

This project aimed to investigate the role of **LAMTOR2** in tumor biology using single-cell RNA-seq data.

Specifically, we asked:

* Is **LAMTOR2 expression associated with specific tumor cell populations?**
* Does LAMTOR2 correlate with **EMT (Epithelial-Mesenchymal Transition)** or **hypoxia-related programs**?
* Can transcriptomic features predict EMT states using machine learning?

---

## Dataset & preprocessing

* Single-cell RNA-seq dataset (GBM / LGG samples)
* Data processed using **Scanpy**
* Standard pipeline:

  * Quality control (QC)
  * Normalization
  * Highly variable genes selection
  * PCA
  * Neighborhood graph construction
  * Clustering using **Leiden algorithm**
  * UMAP visualization

---

## ⚙️ Workflow

### 1. Preprocessing

* Filtering low-quality cells
* Normalization and log-transformation
* Selection of highly variable genes

### 2. Dimensionality reduction & clustering

* PCA
* Neighborhood graph
* Leiden clustering
* UMAP projection

### 3. Functional scoring

* Computation of:

  * **EMT score**
  * **Hypoxia score**

### 4. LAMTOR2 analysis

* Expression visualization on UMAP
* Cluster-level aggregation
* Comparison across tumor groups

### 5. Machine learning

* Random Forest regression to predict EMT score
* Feature importance analysis

---

## Results

### 1. Tumor structure and clustering

* UMAP reveals clear cellular heterogeneity
* Distinct clusters corresponding to different cell states
* Tumor groups (GBM vs LGG) show structured distribution

---

### 2. EMT and Hypoxia programs

* EMT and hypoxia scores show **heterogeneous spatial patterns**
* Specific regions of the UMAP display elevated EMT signatures
* Hypoxia signals are more localized and less pronounced

👉 This indicates **functional diversity within tumor cells**

---

### 3. LAMTOR2 analysis

* LAMTOR2 expression does **not show strong cluster-specific enrichment**
* No clear association with:

  * EMT-high regions
  * Hypoxia-high regions
  * Specific tumor subpopulations

👉 **Conclusion:**

> LAMTOR2 does not appear to be a major driver of transcriptional heterogeneity in this dataset.

👉 Interpretation:

* Either LAMTOR2 has a **subtle role**
* Or its function is **not captured at the transcriptomic level**
* Or it acts in **specific conditions not represented here**

---

### 4. Machine Learning results (EMT prediction)

A Random Forest model was trained to predict EMT scores from gene expression.

#### 📈 Performance:

* **R² = 0.83**
* **RMSE ≈ 4.7**

👉 Strong predictive power → EMT is well encoded in transcriptomic features

---

### Feature importance

Top predictive genes:

* **VIM**
* **FN1**
* **MYOF**
* **ITGA5**
* **SERPINE1**

👉 These are **canonical EMT markers**

Interpretation:

> The model successfully recovers biologically relevant EMT signatures.

---

### 📉 Model behavior

* Good global fit
* Slight underestimation of extreme EMT values

Suggests:

* Non-linear complexity in high EMT states
* Possible transcriptional saturation effects

---

## Key insights

### LAMTOR2

* No strong signal detected
* Not associated with major tumor programs (EMT / hypoxia)

### Major finding

* EMT is a **dominant axis of tumor heterogeneity**

### Additional observations

* Hypoxia contributes but is less structuring than EMT
* Tumor cells exhibit strong transcriptional diversity

### Machine learning

* Confirms that EMT is **predictable and biologically structured**
* Identifies key driver genes consistent with literature

---

## 📂 Project structure

```
lamtor2_scRNA/
├── data/
├── scripts/
│   ├── 01_preprocessing.py
│   ├── 02_clustering.py
│   ├── 03_scoring.py
│   ├── 04_lamtor2_analysis.py
│   ├── 05_visualization.py
│   └── 06_ml_emt_prediction.py
├── results/
│   ├── figures/
│   ├── tables/
│   └── ml_emt_prediction/
└── README.md
```

---

## Conclusion

Although the initial hypothesis focused on **LAMTOR2**, the analysis revealed that:

* LAMTOR2 is **not a major determinant** of tumor cell states in this dataset
* **EMT programs dominate the transcriptional landscape**
* Machine learning confirms the **biological relevance and predictability of EMT**

This project highlights how **data-driven analysis can challenge initial hypotheses** and uncover more relevant biological signals.

---

## Future directions

* Investigate LAMTOR2 at:

  * Protein level (proteomics)
  * Spatial transcriptomics
* Explore other pathways linked to EMT
* Extend ML models to classify tumor subtypes (GBM vs LGG)

---
