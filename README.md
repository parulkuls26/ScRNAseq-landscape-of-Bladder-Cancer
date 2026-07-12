# GSE222315: Single-cell Landscape of Bladder Cancer

Reproduction of Figure 2 (A–D) from Li et al. (2026), *Frontiers in Oncology*, using the 13-sample 10x scRNA-seq dataset deposited under GSE222315.

**Reference:** Li, L., Li, Q., Liu, J., Wang, Y., Ma, Y., Tang, L., & Zhao, Y. (2026). Integrated single-cell and spatial transcriptomics combined with whole-exome sequencing reveal key hub genes and epithelial heterogeneity in bladder cancer. *Frontiers in Oncology*, 15, 1748105. https://doi.org/10.3389/fonc.2025.1748105

## Scope

This notebook reproduces **Figure 2A–D only**. Figures 3–7 (TMB-associated epithelial subtypes, hub gene discovery, CellChat, trajectory analysis, survival, immune infiltration, spatial validation) depend on undeposited whole-exome sequencing (TMB phenotype) and undeposited matched bulk RNA-seq, and cannot be reproduced from public data. No code accompanies the original paper — every parameter here is either derived from the data or stated as an explicit decision.

## Data

- 13 10x scRNA-seq samples from 9 patients: 9 bladder tumours, 4 matched normal adjacent tissues (NAT)
- Two GEO submissions (batch1: p1–p5, `.txt`; batch2: p6–p9, `.xls`) — a real technical confound, with batch nested inside patient
- 37,458 genes identical across all samples/batches (no annotation-release mismatch); 103,349 cells total pre-QC

## Pipeline summary

1. **Ingestion** — build sample manifest, load each expression file into a sparse matrix, merge into one Seurat object (37,458 features × 103,349 cells).
2. **QC metrics** — mitochondrial % via Ensembl mito gene list (13/13 found), ribosomal % via `^RP[SL]` symbol convention (107 genes).
3. **QC thresholds** — paper reports pooled cutoffs (200–4,612 genes; <13,026.67 UMIs; <4.85% mito) attributed only to "3 MADs from the median." Raw-scale (non-log) pooled MADs reproduce these within ~1.6%, confirming the authors used unlogged, pooled thresholds. Because per-sample sequencing depth spans a 4-fold range, this notebook instead applies **per-sample, log-scale MAD thresholds** (deliberately diverging from the paper) to avoid filtering shallow samples' cells as low-complexity artifacts.
4. **Filtering** — 80,863 / 103,349 cells retained (78.2%). p3_NAT is a notable outlier: fewest cells, lowest depth, and triple the median mito% of any other sample — the weakest of the four within-patient NAT references.
5. **Normalization & cell cycle** — LogNormalize; cell-cycle genes translated symbol→Ensembl (43/43 S-genes, 54/54 G2M found); phases assigned (G1 61%, S 20%, G2M 19%).
6. **Scaling** — regress out `percent.mt`, `percent.ribo`, `S.Score`, `G2M.Score` (regressed separately rather than as a proliferation-preserving difference, following the paper's stated approach; flagged as a judgment call).
7. **Dimensionality reduction** — PCA (50 PCs); 30 PCs retained (above both elbow heuristics, erring high to avoid dropping rare-lineage-defining PCs); Harmony batch correction on `patient` (not `sample`/`batch`, since batch is nested in patient and NAT-vs-tumour signal must be preserved within patient); UMAP + neighbours on Harmony embedding.
8. **Clustering & annotation** — Louvain at resolution 0.9 → 31 clusters (paper: 32, unspecified parameters). Canonical markers (T, B, plasma, fibroblast, epithelial, monocyte, macrophage, endothelial, dendritic, mast) translated to Ensembl and used for cluster-level annotation; proliferating cluster and dendritic cells resolved by subclustering/lineage-score assignment; final collapse to the paper's 10-category scheme (78,604 annotated cells, 2.8% excluded as unassigned/doublets).

## Outputs reproduced

- **Fig 2B** — annotated UMAP (10 cell types)
- **Fig 2C** — canonical marker dot plot (clean diagonal pattern; expected myeloid/MHC-II cross-reactivity)
- **Fig 2D** — tumour vs. normal cell-type composition (alluvial plot); epithelial cells expand ~8x and endothelial ~9.5x in tumour vs. normal, while B and T cell fractions drop

## Exported artifacts

- `reference_counts.rds`, `reference_celltypes.rds`, `reference_numi.rds`, `gene_map.rds`, `reference_metadata.rds` — annotated reference for downstream use
- `blca_annotated.rds` — full annotated Seurat object

## Key judgment calls (all logged in-notebook for reproducibility)

| Decision | Choice made | Rationale |
|---|---|---|
| QC thresholding | Per-sample, log-scale MADs | Pooled/raw-scale MADs match paper but conflate depth with quality across a 4-fold depth range |
| Ribosomal gene definition | `^RP[SL]` symbol prefix | Paper doesn't define it; convention also captures same-prefixed pseudogenes |
| Cell-cycle regression | S.Score and G2M.Score regressed separately | Matches paper's phrasing of full removal, despite risk of removing real proliferation biology |
| PCs retained | 30 | Above both elbow heuristics (20, 28); erring high to avoid losing rare lineages |
| Harmony grouping variable | `patient` | Batch is nested in patient; correcting on sample/batch would erase tumour-vs-normal signal needed for Fig 2D |
