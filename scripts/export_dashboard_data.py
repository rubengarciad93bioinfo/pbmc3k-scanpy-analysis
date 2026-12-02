"""Export annotated PBMC data for the static web dashboard."""

import json
from pathlib import Path

import anndata as ad
import numpy as np
from scipy import sparse


# Project paths
ROOT = Path(__file__).resolve().parents[1]

INPUT_FILE = (
    ROOT / "data" / "processed" / "pbmc3k_annotated.h5ad"
)

OUTPUT_FILE = (
    ROOT / "docs" / "data" / "dashboard.json"
)

OUTPUT_FILE.parent.mkdir(parents=True, exist_ok=True)


# Load annotated single-cell data
adata = ad.read_h5ad(INPUT_FILE)

assert adata.shape == (2638, 13656)
assert adata.obs["cell_type"].notna().all()
assert adata.obs["cell_type"].nunique() == 8
assert adata.obsm["X_umap"].shape == (adata.n_obs, 2)
assert "lognorm" in adata.layers

print(f"Loaded AnnData: {adata.shape}")


# Canonical marker genes for interactive exploration
MARKER_PANEL = {
    "T cells": ["CD3D", "CD3E"],
    "CD4-like T": ["CD4", "IL7R", "CCR7"],
    "CD8-like T": ["CD8A", "CD8B", "GZMK", "CCL5"],
    "Naive-like T": ["SELL", "TCF7", "LEF1"],
    "Memory-like T": ["S100A4", "IL32"],
    "B cells": ["MS4A1", "CD79A", "CD79B"],
    "Classical monocytes": ["CD14", "S100A8", "S100A9"],
    "FCGR3A+ monocytes": ["FCGR3A", "MS4A7", "CDKN1C"],
    "NK cells": ["NKG7", "GNLY", "GZMB", "PRF1"],
    "Dendritic cells": ["FCER1A", "CD1C", "CLEC10A"],
    "Platelets": ["PPBP", "PF4", "ITGA2B", "GP9"],
}

marker_panel = {
    group: [
        gene for gene in genes
        if gene in adata.var_names
    ]
    for group, genes in MARKER_PANEL.items()
}

marker_genes = list(dict.fromkeys(
    gene
    for genes in marker_panel.values()
    for gene in genes
))


# Cell type colors
CELL_COLORS = {
    "Cytotoxic CD8-like T cells": "#4C78A8",
    "B cells": "#F58518",
    "CD4-like T cells": "#54A24B",
    "Classical monocytes": "#E45756",
    "NK cells": "#9467BD",
    "FCGR3A+ monocytes": "#B279A2",
    "Dendritic cells (cDC2-like)": "#72B7B2",
    "Platelets": "#D4A72C",
}

cell_types = adata.obs["cell_type"].astype(str)

assert set(cell_types.unique()) == set(CELL_COLORS)


# Cell-level data
umap = adata.obsm["X_umap"]

cells = {
    "barcode": adata.obs_names.tolist(),
    "umap_x": np.round(umap[:, 0], 4).tolist(),
    "umap_y": np.round(umap[:, 1], 4).tolist(),
    "cell_type": cell_types.tolist(),
    "total_counts": (
        adata.obs["total_counts"].astype(int).tolist()
    ),
    "n_genes": (
        adata.obs["n_genes_by_counts"].astype(int).tolist()
    ),
    "pct_mt": (
        adata.obs["pct_counts_mt"].round(3).tolist()
    ),
    "leiden_06": adata.obs["leiden_0.6"].astype(str).tolist(),
    "leiden_08": adata.obs["leiden_0.8"].astype(str).tolist(),
}


# Extract log-normalized marker expression
expression = {}

for gene in marker_genes:

    gene_index = adata.var_names.get_loc(gene)

    values = adata.layers["lognorm"][:, gene_index]

    if sparse.issparse(values):
        values = values.toarray()

    values = np.asarray(values).ravel()

    assert values.size == adata.n_obs
    assert np.isfinite(values).all()

    expression[gene] = (
        values.astype(float).round(4).tolist()
    )


# Cell type composition
composition = []

for cell_type, count in cell_types.value_counts().items():

    composition.append({
        "cell_type": cell_type,
        "n_cells": int(count),
        "percentage": round(
            float(count / adata.n_obs * 100), 4
        ),
        "color": CELL_COLORS[cell_type],
    })


# Marker expression statistics for interactive dotplots
marker_statistics = []

for cell_type in CELL_COLORS:

    mask = cell_types.to_numpy() == cell_type

    for gene in marker_genes:

        values = np.asarray(expression[gene])[mask]

        marker_statistics.append({
            "cell_type": cell_type,
            "gene": gene,
            "mean_expression": round(
                float(values.mean()), 4
            ),
            "fraction_expressing": round(
                float(np.mean(values > 0) * 100), 4
            ),
        })


# Assemble dashboard dataset
dashboard_data = {
    "summary": {
        "n_cells": int(adata.n_obs),
        "n_genes": int(adata.n_vars),
        "n_cell_types": int(cell_types.nunique()),
        "n_hvgs": int(
            adata.var["highly_variable"].sum()
        ),
        "leiden_resolution": 0.6,
        "n_pcs": 30,
        "n_neighbors": 15,
        "expression_scale": "log1p normalized counts",
    },
    "cells": cells,
    "composition": composition,
    "marker_panel": marker_panel,
    "expression": expression,
    "marker_statistics": marker_statistics,
    "colors": CELL_COLORS,
}


# Validate aligned cell-level arrays
assert all(
    len(values) == adata.n_obs
    for values in cells.values()
)

assert sum(
    item["n_cells"] for item in composition
) == adata.n_obs


# Export compact JSON
with OUTPUT_FILE.open("w", encoding="utf-8") as handle:
    json.dump(
        dashboard_data,
        handle,
        separators=(",", ":"),
        allow_nan=False,
    )


print("\nDashboard export completed.")
print(f"Cells: {adata.n_obs:,}")
print(f"Cell types: {cell_types.nunique()}")
print(f"Available marker genes: {len(marker_genes)}")
print(f"Output: {OUTPUT_FILE}")
print(f"Size: {OUTPUT_FILE.stat().st_size / 1024**2:.2f} MiB")
