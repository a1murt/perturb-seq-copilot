"""Phase 2 — normalization + embedding.

`run_preprocess(adata, cfg) -> (adata, summary)`:
  * layers['counts']  = raw counts (kept for pseudobulk stretch goal)
  * X                 = log1p(normalize_total)  (log-normalised; used by DE)
  * .raw              = snapshot of the log-normalised all-gene matrix
  * obsm X_pca/X_umap + obs['leiden'] from a HVG-subset embedding
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import scanpy as sc
import anndata as ad

from src.config import Config

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402


def run_preprocess(adata: ad.AnnData, cfg: Config) -> tuple[ad.AnnData, dict]:
    adata.layers["counts"] = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=cfg.normalize_target_sum)
    sc.pp.log1p(adata)
    adata.raw = adata  # log-normalised, all genes -> DE reads this

    n_hvg = min(cfg.n_top_hvg, adata.n_vars - 1)
    sc.pp.highly_variable_genes(adata, n_top_genes=n_hvg, flavor="seurat_v3",
                                layer="counts")

    # Embedding on the HVG subset (keeps adata.X = log-norm all-gene for DE).
    emb = adata[:, adata.var["highly_variable"]].copy()
    sc.pp.scale(emb, max_value=10)
    n_pcs = min(cfg.n_pcs, emb.n_vars - 1, emb.n_obs - 1)
    sc.tl.pca(emb, n_comps=n_pcs, random_state=cfg.seed)
    sc.pp.neighbors(emb, n_neighbors=cfg.n_neighbors, n_pcs=n_pcs,
                    random_state=cfg.seed)
    sc.tl.umap(emb, random_state=cfg.seed)
    try:
        sc.tl.leiden(emb, resolution=cfg.leiden_resolution, random_state=cfg.seed,
                     flavor="igraph", n_iterations=2, directed=False)
    except (ImportError, TypeError):  # older scanpy / missing igraph -> leidenalg
        sc.tl.leiden(emb, resolution=cfg.leiden_resolution, random_state=cfg.seed)

    adata.obsm["X_pca"] = emb.obsm["X_pca"]
    adata.obsm["X_umap"] = emb.obsm["X_umap"]
    adata.obs["leiden"] = emb.obs["leiden"].values

    summary = {
        "n_hvg": int(adata.var["highly_variable"].sum()),
        "n_pcs": int(n_pcs),
        "n_leiden_clusters": int(adata.obs["leiden"].nunique()),
        "figures": [_save_umap(adata, cfg)],
    }
    return adata, summary


def _save_umap(adata: ad.AnnData, cfg: Config) -> str:
    outdir = Path(cfg.figures_dir)
    outdir.mkdir(parents=True, exist_ok=True)
    um = adata.obsm["X_umap"]
    fig, axes = plt.subplots(1, 2, figsize=(9, 4))

    # left: leiden clusters
    clusters = adata.obs["leiden"].astype("category")
    for i, c in enumerate(clusters.cat.categories):
        m = (clusters == c).values
        axes[0].scatter(um[m, 0], um[m, 1], s=3, label=c)
    axes[0].set_title("Leiden clusters", fontsize=9)
    axes[0].set_xticks([]); axes[0].set_yticks([])

    # right: control vs perturbed
    pcol = cfg.perturbation_col
    is_ctrl = (adata.obs[cfg.control_label_col].astype(str) == cfg.control_label_value).values
    axes[1].scatter(um[~is_ctrl, 0], um[~is_ctrl, 1], s=3, c="#bbbbbb", label="perturbed")
    axes[1].scatter(um[is_ctrl, 0], um[is_ctrl, 1], s=3, c="#d62728", label="control")
    axes[1].set_title("control vs perturbed", fontsize=9)
    axes[1].set_xticks([]); axes[1].set_yticks([]); axes[1].legend(fontsize=7, markerscale=2)

    fig.tight_layout()
    p = outdir / "umap.png"
    fig.savefig(p, dpi=110); plt.close(fig)
    return str(p)
