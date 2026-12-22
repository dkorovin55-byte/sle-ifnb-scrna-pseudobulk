# Cell-Type-Specific Gene Expression Signatures Associated with IFN-β Stimulation in SLE PBMCs

## Research Question
**How do cell-type-specific gene-expression profiles differ between control and IFN-β-stimulated PBMCs from SLE donors?**

This project compares condition-associated transcriptional signatures between **CD14+ Monocytes** (innate immunity) and **CD4 T cells** (adaptive immunity) using a donor-aware **paired pseudobulk** differential expression framework.

## Dataset & Experimental Design
- **Source:** Kang et al., *Nature Biotechnology* (2018), NCBI GEO **GSE96583** (`kang.h5ad`, a pre-filtered public AnnData object retaining raw integer UMI counts).
- **Design:** Paired *ex vivo* stimulation of PBMCs from **8 SLE donors** (`ctrl` vs. 6-hour `IFN-β` stimulation → **16 donor-condition samples**).
- **Dimensions:** `24,673` cells × `15,706` genes in the loaded object (`24,560` cells × `15,696` genes retained after additional QC filtering).
- **Validation (`00_data_validation.ipynb`):** Verified balanced donor pairing across all 8 donors, non-negative integer raw UMI counts preserved in `adata.layers["counts"]`, and ≥126 cells per donor-condition pair in both target populations.

## Methodology
1. **Quality Control & Clustering (`01_qc_and_clustering.ipynb`):**
   - Applied additional QC thresholds (`min_genes=200`, `max_genes=2500`, `min_cells=3`) while preserving raw integer UMI counts in `adata.layers["counts"]`.
   - Performed library-size normalization (`target_sum=1e4`), `log1p` transformation, top 2,000 HVG selection, PCA (30 PCs), k-NN graph (`sklearn`), UMAP, and **Leiden resolution sensitivity** (`0.3`, `0.5`, `0.8`).
2. **Marker-Based Annotation & Sanity Check (`02_annotation_and_pseudobulk.ipynb`):**
   - Verified canonical PBMC markers (`CD14`, `LYZ`, `S100A8`, `FCGR3A`, `MS4A7`, `CD3D`, `IL7R`, `CCR7`, `CD8A`, `GNLY`, `NKG7`, `MS4A1`, `CD79A`, `CST3`, `PPBP`) via DotPlot and cross-tabulated Leiden clusters (`res=0.3`) against Kang et al. labels.
3. **Paired Pseudobulk Differential Expression (`PyDESeq2` & `src/pseudobulk.py`):**
   - Aggregated raw integer counts per `(donor, condition)` for **CD14+ Monocytes** and **CD4 T cells** (16 paired samples each).
   - Fitted a paired negative-binomial model **`~ replicate + label`** (`stim` vs. `ctrl`, Benjamini-Hochberg FDR `padj < 0.05`, `|log2FC| >= 1.0`). Full tables (`baseMean`, `log2FoldChange`, `padj`) are exported in `results/tables/`.
4. **Method Comparison & Pathway Enrichment (`03_validation_and_enrichment.ipynb`):**
   - Evaluated sample-level structure via **Pseudobulk PCA**, compared donor-level `PyDESeq2` against cell-level Wilcoxon testing (`sc.tl.rank_genes_groups`), and performed **Over-Representation Analysis (ORA)** via `gseapy.enrichr` (`Reactome_2022`, top 200 upregulated DEGs, Enrichr default background, Benjamini-Hochberg FDR).

## Key Results

### 1. Clustering & Donor/Condition Structure
Condition (`ctrl` vs. `stim`) drives a strong transcriptional shift splitting major lineages into paired clusters on UMAP, while all 8 donors remain well-mixed within each population.

![Leiden Resolution Sensitivity](results/figures/02_leiden_resolutions.png)
![UMAP by Condition and Donor](results/figures/03_umap_condition_donor.png)

### 2. Canonical Marker Verification
![Marker Gene DotPlot](results/figures/04_marker_dotplot_leiden03.png)

### 3. Paired Pseudobulk PCA & Differential Expression
Pseudobulk PCA shows clear separation of donor-level expression profiles by experimental condition (**PC1: 43.0% variance** in CD14+ Monocytes; **19.3%** in CD4 T cells) with consistent paired trajectories across all 8 donors. However, because condition is confounded with library preparation/run, this separation cannot be attributed exclusively to the biological IFN-β response.

![Pseudobulk PCA](results/figures/06_pseudobulk_pca.png)

| Cell Population | Pseudobulk Profiles | Detected DEGs (`padj < 0.05`, `|log2FC| ≥ 1`) | Upregulated | Downregulated | Notable Top Upregulated Genes (`log2FC`, `baseMean`) |
|---|---:|---:|---:|---:|---|
| **CD14+ Monocytes** | 16 (8 matched donors) | **2,127** | 1,178 | 949 | `CCL8` (+9.84, 7,422), `IL1RN` (+6.72, 919), `IFITM2` (+4.83, 501), `ISG15` (+7.71, 19,663) |
| **CD4 T cells** | 16 (8 matched donors) | **476** | 369 | 107 | `ISG20` (+3.08, 1,512), `TNFSF10` (+4.41, 293), `IFI6` (+5.68, 921), `BST2` (+2.45, 225), `IRF7` (+3.43, 270), `GBP1` (+3.76, 199) |

*Note: Extreme `log2FC` values such as `CCL8` (+9.84) reflect near-zero baseline expression in unstimulated controls paired with strong induction in stimulated samples.*

![Paired Pseudobulk Volcano Plots](results/figures/05_volcano_pseudobulk.png)

### 4. Comparison of Cell-Level and Donor-Level Differential Expression
Comparing cell-level Wilcoxon testing (`sc.tl.rank_genes_groups`) against donor-level paired `PyDESeq2` under nominal thresholds (`padj < 0.05`, `|log2FC| >= 1`; noting that Scanpy computes cell-level mean log2FC whereas PyDESeq2 estimates donor-level NB-GLM log2FC) illustrates how statistical unit and model assumptions shape DEG calls:
- **Shared core:** `752` overlapping DEGs in CD14+ Monocytes and `212` in CD4 T cells.
- **Method-specific calls:** `321` Wilcoxon-only DEGs in Monocytes (`9` in CD4 T cells) do not replicate at the donor level, whereas `1,375` Monocyte DEGs (`264` in CD4 T cells) are detected only by paired `PyDESeq2` due to differences in count aggregation, dispersion modeling, and donor-level pairing. Because the two methods operate on different observational units and statistical assumptions, method-specific genes should be treated as candidates requiring biological or independent validation rather than ground truth.

![Cell-Level vs Donor-Level DE Comparison](results/figures/07_pseudobulk_vs_wilcoxon.png)

### 5. Pathway Enrichment (Over-Representation Analysis, Reactome 2022)
ORA on the top 200 upregulated DEGs highlights **Interferon Alpha/Beta Signaling**, **Interferon Signaling**, and **Antiviral Mechanism by IFN-Stimulated Genes** as the top enriched pathways in both populations, alongside broader innate immune signaling in CD14+ Monocytes.

![Reactome Pathway Enrichment](results/figures/08_pathway_enrichment.png)

## Biological Interpretation & Limitations
- **Population Differences:** Under the selected thresholds (`padj < 0.05`, `|log2FC| >= 1`), CD14+ Monocytes exhibited a substantially larger number of detected differentially expressed genes (`2,127` vs. `476`) compared with CD4 T cells, including strong chemokine/cytokine induction (`CCL8`, `IL1RN`) and widespread downregulation (`949` genes), whereas CD4 T cells showed a more focused canonical ISG signature (`369` up, `107` down).
- **Experimental Design Limitation (Batch Confounding):** The eight donors' control and IFN-β-stimulated aliquots were pooled separately before single-cell library preparation. Consequently, experimental condition is confounded with library preparation/run. Although donor-level pseudobulk aggregation and a paired design (`~ replicate + label`) account for inter-donor baseline variation, they cannot fully disentangle the biological IFN-β response from condition-associated technical effects. Differential expression results should therefore be interpreted as exploratory condition-associated signatures rather than definitive causal effects of IFN-β; independent validation in a design where conditions are balanced across technical batches is needed.
- **Analysis Scope & Enrichment:** Pseudobulk DE was focused on the two highest-powered lineages (`CD14+ Monocytes` and `CD4 T cells`) to avoid low-count instability in rare populations. Pathway analysis used ORA on the top 200 upregulated genes against Enrichr's default background; full ranked GSEA across all expressed genes would provide a complementary threshold-free view. UMAP was computed without cross-condition integration (e.g., Harmony) so condition-associated separation remained visible.

## Repository Structure
- `notebooks/00_data_validation.ipynb`: Dataset integrity, paired design, and raw-count checks
- `notebooks/01_qc_and_clustering.ipynb`: QC before/after, normalization, UMAP, Leiden sensitivity (`0.3 / 0.5 / 0.8`)
- `notebooks/02_annotation_and_pseudobulk.ipynb`: Marker DotPlot, sanity check, paired PyDESeq2, Volcano plots
- `notebooks/03_validation_and_enrichment.ipynb`: Pseudobulk PCA, cell-level vs. donor-level comparison, Reactome ORA
- `src/pseudobulk.py`: Reusable pseudobulk aggregation and paired PyDESeq2 module
- `results/figures/` & `results/tables/`: Exported figures and full DEG tables (`baseMean`, `log2FoldChange`, `padj`)

## Reproducibility
Create the Python 3.11 environment (`conda create -n scrna-sle python=3.11 -y && conda activate scrna-sle && pip install -r requirements.txt`), place `kang.h5ad` (GSE96583) in `data/kang.h5ad`, and run notebooks `00` → `03` sequentially.
