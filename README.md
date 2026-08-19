# Single-Cell RNA-seq Analysis of Human Bone Marrow

An end-to-end scRNA-seq analysis in R/Seurat of human bone marrow and CD34+ hematopoietic progenitor cells: quality control, doublet removal, batch correction, clustering, cell-type annotation, differential expression, pathway enrichment, trajectory inference, and cell-cell communication analysis.

**[View the full rendered analysis notebook →](analysis/report.html)**

## Overview

The dataset comprises four 10x Genomics scRNA-seq samples of human bone marrow from [Granja et al. 2019](https://www.nature.com/articles/s41587-019-0332-7): two whole Bone Marrow Mononuclear Cell (BMMC) samples and two CD34+-enriched hematopoietic progenitor samples, spanning three donors.

| Sample | Cell type | Donor | Cells (raw) |
|---|---|---|---:|
| BMMC_D1T1 | Bone Marrow Mononuclear Cells | D1 | 6,270 |
| BMMC_D1T2 | Bone Marrow Mononuclear Cells | D1 | 6,332 |
| CD34_D2T1 | CD34+ Enriched Bone Marrow | D2 | 2,424 |
| CD34_D3T1 | CD34+ Enriched Bone Marrow | D3 | 5,752 |

Each sample was profiled across 20,287 genes. After QC filtering and doublet removal, 18,693 cells remained across all four samples.

## Pipeline

1. **QC & filtering** — per-sample thresholds on UMI count, gene count, and mitochondrial percentage, set using median ± *k*·MAD rather than fixed cutoffs, to adapt to each sample's own distribution.
2. **Doublet removal** ([`DoubletFinder`](https://github.com/chris-mcginnis-ucsf/DoubletFinder)) — `pK` swept per sample via its BCmetric, using the PCA elbow point of each sample (11–19 PCs) as `dims`.
3. **Normalization & feature selection** — log-normalization and highly variable gene selection (Seurat defaults), run independently per sample before merging.
4. **Batch correction** — two parallel merges were built and compared: a naive merge with no correction, and Seurat's anchor-based integration (`FindIntegrationAnchors` / `IntegrateData`) across all four samples. Sample-of-origin structure that dominated the naive-merge UMAP was resolved by integration, motivating batch correction as necessary here.
5. **Dimensionality reduction & clustering** — PCA (30 PCs, chosen from the elbow plot) → UMAP → graph-based (Louvain) clustering.
6. **Cell-type annotation** — automatic labels via `SingleR` against the `HumanPrimaryCellAtlasData` reference (`celldex`), cross-checked against a manual, marker-driven annotation (module scores over canonical marker sets, e.g. CD3D for T cells, CD19/CD20 for B cells, CD34/CD38 for HSCs). The two approaches were compared with a confusion matrix.
7. **Differential expression** — pairwise cell-type comparisons (e.g. B vs T cells, T cells vs Monocytes) and BMMC-vs-CD34+ comparisons, visualized as volcano plots.
8. **Pathway enrichment** — GO Biological Process enrichment (`enrichR`) on the BMMC-vs-CD34+ DE gene set.
9. **Trajectory analysis** ([`Monocle3`](https://cole-trapnell-lab.github.io/monocle3/)) — pseudotime ordering of Common Lymphoid Progenitors (CLP), with manually- and automatically-selected root nodes compared.
10. **Cell-cell communication** ([`CellChat`](https://github.com/sqjin/CellChat)) — signaling pathway inference within BMMC and within CD34+ samples, restricted to cell types shared by both groups.

## Results

**16 cell types** were resolved across the dataset — B cells, Plasma cells, Pre-B, T cells (CD4+/CD8+), NK cells, CD14+/CD16+ Monocytes, cDC, pDC, Basophils, Erythrocytes, and the stem/progenitor compartment (HSC, LMPP, CLP, GMP/Neutrophils).

<table>
<tr>
<td width="50%">

**Quality control**
<img src="figures/01_qc_umi_violin.png" alt="UMI counts per cell across the four samples, shown as violin plots with jittered points">

Per-cell UMI counts across the four samples before filtering — the basis for the median/MAD-derived QC thresholds.

</td>
<td width="50%">

**Batch correction**
<img src="figures/02_umap_batch_corrected_clusters.png" alt="UMAP of all four samples after Seurat integration, colored by cluster">

UMAP of all four samples after Seurat's anchor-based integration, colored by unsupervised cluster (23 clusters at this resolution, later collapsed to 16 cell types).

</td>
</tr>
<tr>
<td width="50%">

**Cell-type annotation**
<img src="figures/03_umap_manual_celltypes.png" alt="UMAP colored by manually assigned cell type">

Final manual cell-type annotation, based on differential expression plus canonical marker genes (Table 2 of the assignment brief).

</td>
<td width="50%">

**Annotation agreement**
<img src="figures/04_confusion_matrix_manual_vs_singler.png" alt="Confusion matrix comparing manual annotation against SingleR automatic annotation">

Confusion matrix comparing the manual, marker-based annotation against `SingleR`'s automatic labels — strong agreement on well-separated types (T cells, CLP, CD16+ Monocytes), more disagreement in the progenitor compartment where marker signal is weaker.

</td>
</tr>
<tr>
<td width="50%">

**Sample composition**
<img src="figures/05_celltype_proportions.png" alt="Stacked bar plot of cell-type proportions per sample">

Cell-type proportions per sample — BMMC samples are dominated by mature lymphoid/myeloid cells (T, B, CLP, Monocytes), while CD34+ samples are enriched for stem/progenitor populations (HSC, GMP/Neutrophils, LMPP), consistent with CD34+ selection.

</td>
<td width="50%">

**Differential expression**
<img src="figures/06_volcano_bcells_vs_tcells.png" alt="Volcano plot of differential expression between B cells and T cells">

Volcano plot for B cells vs. T cells — thousands of genes pass the significance threshold given the strong transcriptional separation between lymphoid lineages.

</td>
</tr>
<tr>
<td width="50%">

**Trajectory analysis**
<img src="figures/07_trajectory_clp_pseudotime.png" alt="Monocle3 pseudotime trajectory of CLP cells">

`Monocle3` pseudotime trajectory restricted to Common Lymphoid Progenitors, rooted at the least-differentiated end of the population.

</td>
<td width="50%">

**Cell-cell communication**
<img src="figures/08_cellchat_circle_plots.png" alt="CellChat circle plots showing inferred signaling from progenitor cell types">

`CellChat` circle plots showing inferred outgoing signaling strength from selected progenitor and myeloid cell types toward the rest of the cell-type repertoire.

</td>
</tr>
</table>

**Pathway enrichment:** the top GO Biological Process term distinguishing BMMC from CD34+ samples was **neutrophil degranulation** (GO:0043312, lowest adjusted p-value) — consistent with BMMC samples containing mature granulocyte lineages that CD34+-enriched samples largely lack.

## Repository structure

```
├── analysis/
│   ├── scrna_seq_analysis.Rmd   # full annotated analysis source
│   ├── report.html              # rendered notebook (Git LFS) — start here
│   └── sessionInfo.txt          # exact R + package versions used
├── data/                        # input Seurat objects + celldex reference (Git LFS)
├── docs/
│   └── assignment-brief.pdf     # original project brief this analysis addresses
├── envs/
│   ├── environment.yml          # primary conda environment spec
│   └── environment.lock.yaml    # exact resolved package versions (linux-64)
└── figures/                     # figures used in this README
```

## Reproducing

```bash
git clone <this-repo>
cd scrna-seq-bone-marrow-analysis
git lfs pull                      # fetch data/*.rds, analysis/report.html

conda env create -f envs/environment.yml
conda activate single-cell

# CellChat isn't on conda-forge/bioconda — install from source:
Rscript -e 'devtools::install_github("sqjin/CellChat")'
```

Then knit `analysis/scrna_seq_analysis.Rmd` in RStudio, or from the command line:

```bash
Rscript -e 'rmarkdown::render("analysis/scrna_seq_analysis.Rmd")'
```

## Tech stack

`Seurat` · `DoubletFinder` · `SingleR` / `celldex` · `Monocle3` · `CellChat` · `enrichR` · `SingleCellExperiment` · `ggplot2`

## Background

This analysis was originally developed as a project for the *Single Cell Bioinformatics* course at Saarland University, addressing the brief in [`docs/assignment-brief.pdf`](docs/assignment-brief.pdf); it has since been reorganized and documented for standalone presentation.

## License

Code in this repository is released under the [MIT License](LICENSE). The dataset belongs to its original authors ([Granja et al. 2019](https://www.nature.com/articles/s41587-019-0332-7)); see [`data/README.md`](data/README.md) for provenance.
