"""Phase 2 — QC metrics, filtering, and doublet detection.

Pure-ish stage: `run_qc(adata, cfg) -> (adata_filtered, summary)`. The summary
records cells in -> out and per-filter drop counts so the report can say exactly
what was removed and why. Figures are written to cfg.figures_dir.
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


def detect_mito_prefix(adata: ad.AnnData) -> str:
    """MT- (human) vs mt- (mouse) — detect, don't hardcode (gotcha #6)."""
    vn = adata.var_names
    if vn.str.startswith("MT-").any():
        return "MT-"
    if vn.str.startswith("mt-").any():
        return "mt-"
    return "MT-"


def compute_qc_metrics(adata: ad.AnnData) -> str:
    prefix = detect_mito_prefix(adata)
    adata.var["mt"] = adata.var_names.str.startswith(prefix)
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], inplace=True,
                               percent_top=None, log1p=False)
    return prefix


def _save_qc_figures(adata: ad.AnnData, cfg: Config, tag: str) -> list[str]:
    outdir = Path(cfg.figures_dir)
    outdir.mkdir(parents=True, exist_ok=True)
    paths = []

    fig, axes = plt.subplots(1, 3, figsize=(11, 3.2))
    for ax, key, title in zip(
        axes,
        ["n_genes_by_counts", "total_counts", "pct_counts_mt"],
        ["genes / cell", "counts / cell", "% mito"],
    ):
        ax.violinplot(adata.obs[key].values, showextrema=False)
        ax.set_title(f"{title} ({tag})", fontsize=9)
        ax.set_xticks([])
    fig.tight_layout()
    p = outdir / f"qc_violin_{tag}.png"
    fig.savefig(p, dpi=110); plt.close(fig); paths.append(str(p))

    fig, ax = plt.subplots(figsize=(4.2, 3.6))
    sca = ax.scatter(adata.obs["total_counts"], adata.obs["n_genes_by_counts"],
                     c=adata.obs["pct_counts_mt"], s=4, cmap="viridis")
    ax.set_xlabel("total counts"); ax.set_ylabel("genes by counts")
    ax.set_title(f"QC scatter ({tag})", fontsize=9)
    fig.colorbar(sca, ax=ax, label="% mito")
    fig.tight_layout()
    p = outdir / f"qc_scatter_{tag}.png"
    fig.savefig(p, dpi=110); plt.close(fig); paths.append(str(p))
    return paths


def run_qc(adata: ad.AnnData, cfg: Config) -> tuple[ad.AnnData, dict]:
    n_in = adata.n_obs
    prefix = compute_qc_metrics(adata)
    fig_before = _save_qc_figures(adata, cfg, "before")

    # Evaluate each filter independently (for transparent per-filter reporting).
    too_few = (adata.obs["n_genes_by_counts"] < cfg.qc_min_genes).values
    too_many = (adata.obs["n_genes_by_counts"] > cfg.qc_max_genes).values
    high_mt = (adata.obs["pct_counts_mt"] > cfg.qc_max_pct_mito).values

    doublet = np.zeros(adata.n_obs, dtype=bool)
    scrublet_ok = False
    if cfg.qc_run_scrublet and adata.n_obs >= 50:
        try:
            sc.pp.scrublet(adata, random_state=cfg.seed, verbose=False)
            doublet = adata.obs["predicted_doublet"].to_numpy().astype(bool)
            scrublet_ok = True
        except Exception as e:  # scrublet can fail on odd inputs — never crash QC
            print(f"[qc] scrublet skipped: {type(e).__name__}: {e}")

    drop = too_few | too_many | high_mt | doublet
    keep = ~drop

    summary = {
        "n_cells_in": int(n_in),
        "n_cells_out": int(keep.sum()),
        "mito_prefix": prefix,
        "drops": {
            "too_few_genes": int(too_few.sum()),
            "too_many_genes": int(too_many.sum()),
            "high_pct_mito": int(high_mt.sum()),
            "doublets": int(doublet.sum()),
            "total_dropped": int(drop.sum()),
        },
        "thresholds": {
            "min_genes": cfg.qc_min_genes, "max_genes": cfg.qc_max_genes,
            "max_pct_mito": cfg.qc_max_pct_mito,
            "min_cells_per_gene": cfg.qc_min_cells_per_gene,
        },
        "scrublet_ran": scrublet_ok,
    }

    adata = adata[keep].copy()
    n_genes_before = adata.n_vars
    sc.pp.filter_genes(adata, min_cells=cfg.qc_min_cells_per_gene)
    summary["n_genes_in"] = int(n_genes_before)
    summary["n_genes_out"] = int(adata.n_vars)
    summary["genes_dropped_rare"] = int(n_genes_before - adata.n_vars)

    fig_after = _save_qc_figures(adata, cfg, "after")
    summary["figures"] = fig_before + fig_after
    return adata, summary
