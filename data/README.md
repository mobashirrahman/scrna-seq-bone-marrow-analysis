# Data

This folder holds the raw per-sample expression matrices (as `Seurat` objects) and the `celldex` reference used for automatic cell-type annotation. All files are tracked with [Git LFS](https://git-lfs.com/) — run `git lfs pull` after cloning to fetch them.

| File | Description | Size |
|---|---|---|
| `GSM4138872_scRNA_BMMC_D1T1.rds` | Bone Marrow Mononuclear Cells, Donor 1, Replicate 1 | ~20 MB |
| `GSM4138873_scRNA_BMMC_D1T2.rds` | Bone Marrow Mononuclear Cells, Donor 1, Replicate 2 | ~20 MB |
| `GSM4138874_scRNA_CD34_D2T1.rds` | CD34+ Enriched Bone Marrow Cells, Donor 2, Replicate 1 | ~12 MB |
| `GSM4138875_scRNA_CD34_D3T1.rds` | CD34+ Enriched Bone Marrow Cells, Donor 3, Replicate 1 | ~19 MB |
| `celldex_annot.RDS` | Cached `HumanPrimaryCellAtlasData()` reference from [`celldex`](https://bioconductor.org/packages/celldex/), used by `SingleR` | ~43 MB |

## Source

The four samples originate from [Granja et al. 2019](https://www.nature.com/articles/s41587-019-0332-7), *"Single-cell multiomic analysis identifies regulatory programs in mixed-phenotype acute leukemia"*, and were provided as a teaching dataset for the Single Cell Bioinformatics course at Saarland University. The original archive is available at:

```
https://icbb-share.s3.eu-central-1.amazonaws.com/single-cell-bioinformatics/scbi_ds1.zip
```

| Sample | Donor | Replicate | Sex |
|---|---|---|---|
| BMMC_D1T1 | D1 | T1 | F |
| BMMC_D1T2 | D1 | T2 | F |
| CD34_D2T1 | D2 | T1 | M |
| CD34_D3T1 | D3 | T1 | F |
