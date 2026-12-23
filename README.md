# Cell-Type-Specific Gene Expression Signatures Associated with IFN-β Stimulation in SLE PBMCs

## Research Question
How do cell-type-specific gene-expression profiles differ between control and IFN-β-stimulated PBMCs from SLE donors?

## Dataset & Experimental Design
- **Source:** Kang et al. (2018), *Nature Biotechnology* (GEO: `GSE96583`).
- **Preprocessed matrix:** 24,673 cells × 15,706 genes (`data/kang.h5ad`, [Figshare mirror 34464122](https://figshare.com/ndownloader/files/34464122)).
- **Cohort:** 8 SLE donors (`patient_101`, `107`, `1015`, `1016`, `1039`, `1244`, `1256`, `1488`), paired `ctrl` (12,315 cells) vs. `stim` (12,358 cells).
- **Target populations (pre-QC):** `CD14+ Monocytes` (5,697 cells; min 126 per donor-condition) and `CD4 T cells` (11,238 cells; min 180 per donor-condition).
- **Cell-type labels:** Author-provided annotations (`adata.obs["cell_type"]`) were used for downstream grouping and cross-checked against canonical PBMC markers.
- **No healthy controls:** This dataset contains only SLE donors; therefore, no claims regarding SLE-specific (disease vs. healthy) IFN-β responses are made.

## Pipeline Overview
1. **`notebooks/00_data_validation.ipynb`** — Reproducible download check, non-negative integer raw-count assertions, paired design verification, and per-donor cell-count matrix.
2. **`notebooks/01_qc_and_clustering.ipynb`** — QC filtering (`min_genes=200`, `max_genes=2500`, `min_cells=3` → **24,560 cells × 15,696 genes**), `normalize_total(1e4)` + `log1p`, top 2,000 HVGs, PCA (30 PCs), k-NN (`transformer="sklearn"`), UMAP, Leiden sensitivity (`0.3` → 11 clusters, `0.5` → 14, `0.8` → 18).
3. **`notebooks/02_annotation_and_pseudobulk.ipynb`** — Canonical marker DotPlot, Leiden vs. author-label crosstab, and paired pseudobulk DE via **`PyDESeq2`** (`~ replicate + label`), importing `run_paired_pseudobulk_de` from `src/pseudobulk.py`.
4. **`notebooks/03_validation_and_enrichment.ipynb`** — Donor-level pseudobulk PCA, 3-bucket comparison of cell-level Wilcoxon vs. paired pseudobulk DEGs, and **Reactome_2022** Over-Representation Analysis (ORA) with a **custom tested-gene background** (`gp.enrich`) separately for upregulated and downregulated genes.

> **QC Note on Mitochondrial Genes:** No `MT-` genes are present in the provided `kang.h5ad` count matrix (0 mitochondrial features), so no mitochondrial-percentage filter was applied.

## Key Results

### 1. Quality Control, Clustering & Donor Heterogeneity
![QC Before and After](results/figures/01_qc_before_after.png)
![Leiden Resolutions](results/figures/02_leiden_resolutions.png)
![UMAP by Condition and Donor](results/figures/03_umap_condition_donor.png)

While most donors intermingle across major lineages, **`patient_1016`** partially separates in UMAP space (3,357 cells total). Cell-type breakdown shows that 1,333 of `patient_1016`'s cells fall into `leiden_0.3` cluster 4 (a subset of that cluster), predominantly **985 `CD8 T cells`** and **187 `NK cells`**, plus **161 `CD4 T cells`**. While this compositional skew explains much of the visual separation, donor-specific technical variation cannot be ruled out.

### 2. Marker Validation & Paired Pseudobulk DE (`padj < 0.05`, `|log2FC| >= 1`)
Genes assigned `padj = NaN` by DESeq2 (due to independent filtering of low mean normalized counts or Cook's distance outlier flagging) were removed from the exported DEG tables prior to thresholding and enrichment.

![Marker DotPlot](results/figures/04_marker_dotplot_leiden03.png)
![Volcano Plot](results/figures/05_volcano_pseudobulk.png)

| Cell Type | Total DEGs | Upregulated | Downregulated | Retained Genes (non-NaN `padj`) |
| :--- | :---: | :---: | :---: | :---: |
| **CD14+ Monocytes** | **2,127** | 1,178 | 949 | 9,108 |
| **CD4 T cells** | **476** | 369 | 107 | 7,990 |

#### Cross-Cell-Type Comparison: Shared vs. Single-Population Threshold Hits
Comparing thresholded DEGs (`padj < 0.05`, `|log2FC| >= 1`, reproduced in `notebooks/03_validation_and_enrichment.ipynb`):

| Direction | Shared | Monocytes Only | CD4 T Cells Only |
| :--- | :---: | :---: | :---: |
| **Upregulated** | **293** | 885 | 76 |
| **Downregulated** | **26** | 923 | 81 |

Both populations show a strong interferon-associated expression signature (e.g., `ISG15`, `CXCL10`, `IFIT1`), consistent with IFN-β stimulation, though condition and pool/capture effects cannot be independently decoupled. More genes pass the thresholds in `CD14+ Monocytes` than in `CD4 T cells`. Genes passing in only one population are not necessarily unchanged in the other: many are significant in the same direction below the `|log2FC| >= 1` cutoff or absent from the other population's tested table due to low expression/filtering. Similarly, monocyte-marker genes (e.g., `S100A8`, `CD14`, `IL1B`) detected at very low levels (`baseMean` ~3–4) in `CD4 T cells` may reflect ambient RNA contamination or residual doublets rather than a shared transcriptional response.

### 3. Pseudobulk PCA
![Pseudobulk PCA](results/figures/06_pseudobulk_pca.png)

Pseudobulk PCA shows separation of donor-level expression profiles by experimental condition (**CD14+ Monocytes:** PC1 = 43.0%, PC2 = 7.9%; **CD4 T cells:** PC1 = 19.3%, PC2 = 13.7%). However, because condition is confounded with library preparation/run, this separation cannot be attributed exclusively to the biological IFN-β response.

### 4. Paired Pseudobulk vs. Cell-Level Wilcoxon
![Pseudobulk vs Wilcoxon](results/figures/07_pseudobulk_vs_wilcoxon.png)

To avoid over-generalizing discordant calls as pseudoreplication, all **Wilcoxon-only** genes (`padj < 0.05`, `|log2FC| >= 1`) were decomposed into three mutually exclusive DESeq2 categories:

| Cell Type | Shared | Pseudobulk Only | Wilcoxon Only | Not in DESeq2 Table | DESeq2 `padj >= 0.05` | DESeq2 `padj < 0.05` & `|LFC| < 1` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **CD14+ Monocytes** | 752 | 1,375 | 321 | 0 | 1 | **320** |
| **CD4 T cells** | 212 | 264 | 9 | 0 | 0 | **9** |

Nearly all Wilcoxon-only genes (**320/321 in monocytes** and **9/9 in CD4 T cells**) remain statistically significant in paired pseudobulk DESeq2 (`padj < 0.05`), but have `|log2FC| < 1` in DESeq2 due to differences in effect-size estimation (cell-level log-normalized fold changes vs. negative-binomial GLM estimates on aggregated counts). Only **1 gene** in monocytes fails significance in DESeq2 (`padj >= 0.05`).

### 5. Reactome 2022 Over-Representation Analysis (Custom Background)
![Pathway Enrichment](results/figures/08_pathway_enrichment.png)

ORA was executed locally via `gseapy.enrich` against the `Reactome_2022` library using each cell type's tested DESeq2 gene list (`deg_*.csv` index) as the explicit background. Full tables are saved in `results/tables/ora_reactome_*.csv`.

- **CD14+ Monocytes (UP, n=1,178):** 41 significant terms (FDR < 0.05); top 3: *Immune System*, *Interferon Alpha/Beta Signaling*, *Interferon Signaling*.
- **CD4 T cells (UP, n=369):** 36 significant terms (FDR < 0.05); top 3: *Interferon Signaling*, *Interferon Alpha/Beta Signaling*, *Cytokine Signaling In Immune System*.
- **Downregulated DEGs:** CD14+ Monocytes (n=949) yielded **0** significant terms; CD4 T cells (n=107) yielded **0** significant terms at FDR < 0.05.

## Methodological Limitations
1. **Batch / condition confounding:** In `GSE96583`, control and IFN-β-stimulated aliquots were pooled into two condition-specific pooled samples (10x Chromium captures). While donor-paired modeling (`~ replicate + label`) adjusts for inter-donor baseline differences, it cannot fully decouple biological stimulation effects from library-level batch effects.
2. **Potential ambient RNA / doublets / misannotation in CD4 T cells:** Strongly induced myeloid-associated chemokines/cytokines appear among the top CD4 T-cell DEGs (including `CXCL10`, the highest-LFC DEG in CD4 T cells, along with `CCL8` and `IL1RN`), which may reflect ambient RNA contamination, residual doublets, or boundary annotation errors rather than intrinsic CD4 T-cell transcription.
3. **No healthy control cohort:** All 8 donors have SLE; results describe transcriptional differences between control and IFN-β-stimulated SLE PBMCs only.
4. **Author annotations & absent MT genes:** Cell-type labels were inherited from Kang et al. (2018), and mitochondrial gene filtering could not be applied because no `MT-` genes are present in the matrix.
5. **Independent filtering & outlier flagging:** Genes assigned `padj = NaN` by DESeq2 (low mean normalized counts or Cook's distance outliers) were excluded from DEG tables and ORA backgrounds.

## Reproducibility
```bash
conda create -n scrna-sle python=3.11 -y
conda activate scrna-sle
pip install -r requirements.txt
cd notebooks && jupyter lab
```
Run notebooks sequentially (`00` → `01` → `02` → `03`). If automated Figshare download fails in notebook `00`, manually download `kang.h5ad` from [Figshare (file 34464122)](https://figshare.com/ndownloader/files/34464122) and place it at `data/kang.h5ad`.
