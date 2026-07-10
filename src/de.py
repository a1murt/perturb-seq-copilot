"""Phase 3 — per-perturbation differential expression vs. the control group.

Analysis unit = target gene (guides are already aggregated to the gene in the
perturbation column). One-vs-reference Wilcoxon (tie-corrected) against the
non-targeting control. Perturbations below `min_cells_per_pert` are marked
"underpowered" and carried through rather than crashing (gotcha #3).

`run_de(adata, cfg) -> (results, summary)` where results[gene] has a ranked DE
table, cell count, DE-gene count, and status.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import scanpy as sc
import anndata as ad

from src.config import Config


def _pert_table(adata: ad.AnnData, gene: str) -> pd.DataFrame:
    r = adata.uns["rank_genes_groups"]
    return pd.DataFrame({
        "gene": [str(x) for x in r["names"][gene]],
        "log2fc": np.asarray(r["logfoldchanges"][gene], dtype=float),
        "pval": np.asarray(r["pvals"][gene], dtype=float),
        "padj": np.asarray(r["pvals_adj"][gene], dtype=float),
        "score": np.asarray(r["scores"][gene], dtype=float),
    })


def run_de(adata: ad.AnnData, cfg: Config) -> tuple[dict, pd.DataFrame]:
    pcol, ccol, cval = cfg.perturbation_col, cfg.control_label_col, cfg.control_label_value

    pert = adata.obs[pcol].astype(str)
    counts = pert[pert != cval].value_counts()
    counts = counts[~counts.index.isin(["nan", "None", ""])]

    eligible = [g for g in counts.index if counts[g] >= cfg.min_cells_per_pert]
    underpowered = [g for g in counts.index if counts[g] < cfg.min_cells_per_pert]

    # Fresh categorical with only the groups we test + control as reference.
    grp = pert.where(pert.isin(eligible + [cval]), other="_other").astype("category")
    adata.obs["_de_group"] = grp.values

    results: dict = {}
    if eligible:
        sc.tl.rank_genes_groups(
            adata, groupby="_de_group", groups=eligible, reference=cval,
            method=cfg.de_method, tie_correct=True, use_raw=True,
        )
        for gene in eligible:
            tbl = _pert_table(adata, gene).sort_values("score", ascending=False, ignore_index=True)
            sig = tbl[(tbl["padj"] < cfg.de_padj_threshold) &
                      (tbl["log2fc"].abs() >= cfg.de_logfc_threshold)]
            results[gene] = {
                "table": tbl,
                "n_cells": int(counts[gene]),
                "n_de": int(len(sig)),
                "n_up": int((sig["log2fc"] > 0).sum()),
                "n_down": int((sig["log2fc"] < 0).sum()),
                "status": "ok",
            }

    for gene in underpowered:
        results[gene] = {
            "table": None, "n_cells": int(counts[gene]), "n_de": 0,
            "n_up": 0, "n_down": 0, "status": "underpowered",
        }

    summary = pd.DataFrame([
        {"target": g, "n_cells": results[g]["n_cells"], "n_de": results[g]["n_de"],
         "n_up": results[g]["n_up"], "n_down": results[g]["n_down"],
         "status": results[g]["status"]}
        for g in results
    ]).sort_values("n_de", ascending=False, ignore_index=True)

    return results, summary
