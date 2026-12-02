# Human PBMC Single-Cell Transcriptomics

**Reproducible scRNA-seq analysis, biological cell type annotation and interactive transcriptomic data exploration.**

[![Interactive Dashboard](https://img.shields.io/badge/Explore-Interactive_Dashboard-087F8C?style=for-the-badge)](https://rubengarciad93bioinfo.github.io/pbmc3k-scanpy-analysis/)

[![Python](https://img.shields.io/badge/Python-3.12-3776AB)](https://www.python.org/)
[![Scanpy](https://img.shields.io/badge/Scanpy-1.12.4-4584B6)](https://scanpy.readthedocs.io/)
[![AnnData](https://img.shields.io/badge/AnnData-Single--cell-orange)](https://anndata.readthedocs.io/)
[![GitHub Pages](https://img.shields.io/badge/Deployment-GitHub_Pages-222222)](https://rubengarciad93bioinfo.github.io/pbmc3k-scanpy-analysis/)

## Project overview

This project investigates the transcriptional heterogeneity of human peripheral blood mononuclear cells (PBMCs) using the public 10x Genomics PBMC 3k dataset.

Starting from the original filtered UMI count matrix, the workflow covers quality control, normalization, feature selection, dimensionality reduction, graph-based clustering and marker-based cell type annotation.

The analysis is complemented by a targeted clustering sensitivity assessment and an interactive web application for exploring cell-level expression, cellular composition and biological evidence.

| Analysis summary | Result |
|---|---:|
| Initial cells | 2,700 |
| Cells retained after QC | 2,638 |
| Cell retention | 97.70% |
| Retained genes | 13,656 |
| Highly variable genes | 2,000 |
| Annotated populations | 8 |
| PC4 sensitivity — Adjusted Rand Index | 0.9634 |
| Interactive gene markers | 34 |

## Interactive dashboard

**[Launch the PBMC Single-cell Explorer](https://rubengarciad93bioinfo.github.io/pbmc3k-scanpy-analysis/)**

The dashboard provides browser-based access to the actual analysis results without requiring a Python environment.

Features include:

- Interactive UMAP exploration and cell type filtering.
- Cell-level metadata inspection.
- Expression visualization of 34 selected marker genes.
- Interactive marker expression dotplots.
- Comparison of Leiden clustering resolutions.
- Quality control, sensitivity analysis and methodological documentation.

The application is implemented using HTML, CSS and Plotly.js, with precomputed data exported from AnnData and deployed through GitHub Pages.

## Results

### Cellular landscape

![Annotated PBMC UMAP](results/figures/17_annotated_umap.png)

Eight putative cellular populations were identified through complementary analysis of canonical lineage markers and statistically ranked cluster-enriched genes.

### Cell type composition

![Cell type composition](results/figures/18_cell_type_composition.png)

| Annotated population | Cells | Proportion |
|---|---:|---:|
| CD4-like T cells | 1,096 | 41.55% |
| Classical monocytes | 496 | 18.80% |
| Cytotoxic CD8-like T cells | 357 | 13.53% |
| B cells | 345 | 13.08% |
| FCGR3A+ monocytes | 157 | 5.95% |
| NK cells | 154 | 5.84% |
| Dendritic cells (cDC2-like) | 21 | 0.80% |
| Platelets | 12 | 0.45% |

These proportions describe the captured and QC-filtered population from a single biological sample.

### Biological evidence

![Cell type marker expression](results/figures/19_annotated_marker_dotplot.png)

Cell type annotations were supported by combinations of established markers, including:

| Population | Supporting markers |
|---|---|
| T cells | CD3D, CD3E, IL7R, CD8A, CD8B |
| B cells | MS4A1, CD79A, CD79B |
| Classical monocytes | CD14, S100A8, S100A9, FCN1 |
| FCGR3A+ monocytes | FCGR3A, MS4A7, CDKN1C |
| NK cells | GNLY, GZMB, PRF1, KLRD1 |
| Dendritic cells | FCER1A, CD1C, CLEC10A |
| Platelets | PPBP, PF4, ITGA2B, GP9 |

### Key findings

- Recovery of major lymphoid and myeloid populations through unsupervised graph-based clustering.
- Identification of rare dendritic and platelet-associated transcriptional populations.
- High clustering concordance after exclusion of a principal component strongly associated with library complexity.
- Additional T-cell heterogeneity at higher clustering resolution, consistent with potential memory-like and naive-like expression states.

## Analytical workflow

| Stage | Method |
|---|---|
| Data ingestion | Original 10x Genomics Matrix Market files |
| Input validation | Matrix dimensions, unique identifiers and UMI count integrity |
| Quality control | Gene detection, library size and mitochondrial fraction |
| Gene filtering | Detection in at least three retained cells |
| Normalization | Library-size normalization to 10,000 followed by log1p |
| Feature selection | 2,000 HVGs using dispersion-based Seurat methodology |
| Dimensionality reduction | Centered PCA on HVGs without unit-variance scaling |
| Neighborhood graph | 30 PCs, 15 neighbors, Euclidean distance |
| Visualization | UMAP |
| Clustering | Leiden, resolutions 0.4, 0.6 and 0.8 |
| Marker identification | Wilcoxon rank-sum test with multiple-testing correction |
| Annotation | Manual integration of canonical and cluster-enriched markers |
| Deployment | AnnData export, JSON, Plotly.js and GitHub Pages |

Original UMI counts and log-normalized expression are preserved in separate AnnData layers. All retained genes remain available for biological interpretation, independently of HVG selection.

## Quality control and methodological validation

### Cell-level quality control

![Cell quality control](results/figures/03_qc_filtering.png)

Cells were retained when they contained at least 200 but fewer than 2,500 detected genes and a mitochondrial fraction below 5%, measured before gene filtering.

The selected thresholds excluded 62 cells.

### Clustering sensitivity

PC4 was strongly associated with total UMI counts and detected genes, motivating a targeted sensitivity analysis.

![PC4 sensitivity analysis](results/figures/12_pc4_clustering_sensitivity.png)

Exclusion of PC4 at Leiden resolution 0.6 produced:

- Eight communities in both partitions.
- Adjusted Rand Index of 0.9634.
- Assignment agreement of 98.26% after matching communities.

The original 30-component representation was retained. This analysis evaluates sensitivity to one specific component rather than establishing general clustering robustness.

### Computational reproducibility

The complete analysis notebook was re-executed in a separate Git worktree using the existing Conda environment and the original PBMC 3k input data. Dashboard data were subsequently regenerated from the reproduced AnnData object.

| Validation metric | Result |
|---|---:|
| Retained cells | 2,638 |
| Cell barcode agreement | 100% |
| Clustering agreement (ARI, Leiden 0.6) | 1.0000 |
| Cell type annotation agreement | 100% |
| Dashboard data regeneration | Passed |

All reproducibility checks passed.

This validation demonstrates computational consistency under the tested software environment. Independent environment reconstruction and cross-platform reproducibility have not been tested.

## Repository structure

```text
pbmc3k-scanpy-analysis/
├── README.md
├── environment.yml
├── environment.macos.yml
├── notebooks/
│   └── 01_pbmc3k_analysis.ipynb
├── scripts/
│   └── export_dashboard_data.py
├── results/
│   ├── figures/
│   └── tables/
└── docs/
    ├── index.html
    ├── css/
    ├── js/
    ├── assets/
    └── data/
        └── dashboard.json
```

## Reproduce the analysis

### 1. Clone the repository and create the environment

```bash
git clone https://github.com/rubengarciad93bioinfo/pbmc3k-scanpy-analysis.git
cd pbmc3k-scanpy-analysis

conda env create -f environment.yml
conda activate pbmc3k-scanpy
```

A snapshot of the original macOS environment is also provided in `environment.macos.yml`.

### 2. Download the input dataset

```bash
mkdir -p data/raw

curl -fL \
  https://cf.10xgenomics.com/samples/cell-exp/1.1.0/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz \
  -o data/raw/pbmc3k_filtered_gene_bc_matrices.tar.gz

tar -xzf data/raw/pbmc3k_filtered_gene_bc_matrices.tar.gz \
  -C data/raw/
```

The input consists of filtered, unnormalized UMI counts, rather than raw sequencing reads.

### 3. Execute the analysis notebook

```bash
python -m ipykernel install --user \
  --name pbmc3k-scanpy \
  --display-name "Python (PBMC3k Scanpy)"

jupyter nbconvert \
  --to notebook \
  --execute \
  --inplace \
  --ExecutePreprocessor.kernel_name=pbmc3k-scanpy \
  --ExecutePreprocessor.timeout=900 \
  notebooks/01_pbmc3k_analysis.ipynb
```

Alternatively, open the notebook using VS Code or JupyterLab and run all cells from a clean kernel.

The notebook generates figures, summary tables and an annotated AnnData object at:

```text
data/processed/pbmc3k_annotated.h5ad
```

Raw and intermediate expression matrices are excluded from Git version control.

Cluster identifiers and annotations should be checked when reproducing the workflow in a different software environment.

### 4. Regenerate and launch the dashboard

```bash
python scripts/export_dashboard_data.py

cp results/figures/{03_qc_filtering,05_pca_explained_variance,10_leiden_resolution_comparison,12_pc4_clustering_sensitivity,13_cluster_quality_metrics,16_candidate_tcell_comparison}.png docs/assets/

python -m http.server 8000 --directory docs
```

Open `http://localhost:8000` in a browser.

## Available results

- [Complete analysis notebook](notebooks/01_pbmc3k_analysis.ipynb)
- [Quality control summary](results/tables/qc_summary.csv)
- [Cell type annotations](results/tables/cell_type_annotation.csv)
- [Cell type composition](results/tables/cell_type_composition.csv)
- [Cluster-enriched marker genes](results/tables/cluster_markers_0.6.csv)
- [PC4 sensitivity results](results/tables/pc4_sensitivity.csv)
- [Annotated cell metadata and UMAP coordinates](results/tables/annotated_cell_metadata.csv)
- [Interactive dashboard](https://rubengarciad93bioinfo.github.io/pbmc3k-scanpy-analysis/)

## Scientific limitations

- The dataset represents a single biological sample.
- Cell type annotations are putative and based on transcriptomic evidence rather than independent experimental validation.
- Dedicated doublet detection and ambient RNA correction were not performed.
- Cluster marker statistics are exploratory and do not establish differential expression across biological replicates.
- Clustering sensitivity was assessed over a limited parameter space.
- Higher-resolution T-cell subtype assignments remain exploratory.
- Historical reference genome and gene annotations may affect marker availability.

## Data provenance and references

The input dataset is provided by 10x Genomics under the Creative Commons Attribution 4.0 International license. The published results contain derived coordinates, annotations, quality metrics and selected normalized expression values.

- [10x Genomics — 3k PBMCs from a Healthy Donor, Cell Ranger 1.1.0](https://www.10xgenomics.com/datasets/3-k-pbm-cs-from-a-healthy-donor-1-standard-1-1-0).
- [Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/).
- Wolf et al. (2018). SCANPY: large-scale single-cell gene expression data analysis. *Genome Biology*, 19, 15. [DOI](https://doi.org/10.1186/s13059-017-1382-0).
- Traag et al. (2019). From Louvain to Leiden: guaranteeing well-connected communities. *Scientific Reports*, 9, 5233. [DOI](https://doi.org/10.1038/s41598-019-41695-z).
- Becht et al. (2019). Dimensionality reduction for visualizing single-cell data using UMAP. *Nature Biotechnology*, 37, 38–44. [DOI](https://doi.org/10.1038/nbt.4314).
- [Scanpy PBMC 3k reference workflow](https://scanpy.readthedocs.io/en/stable/tutorials/basics/clustering-2017.html).

## Author

**Rubén García — Computational Biology & Bioinformatics**

[GitHub profile](https://github.com/rubengarciad93bioinfo)