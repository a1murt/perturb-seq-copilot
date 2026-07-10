"""Phase 3 — differential expression.

PRIMARY (inferential) DE is donor-aware PSEUDOBULK (rule 3): raw counts are
summed within each (donor x perturbation) group, CPM-normalised (log2 CPM), and
each perturbation is compared to the non-targeting control PAIRED ACROSS DONORS
(BH-FDR). Cells are NOT treated as independent biological replicates.

Cell-level one-vs-control Wilcoxon is retained ONLY as EXPLORATORY visualisation
(rule 4). Its p-values are inflated by pseudoreplication, so it is labelled
"exploratory" everywhere it surfaces and never carries confirmatory weight.

Run mode (rule 5): if the donor column is absent, or fewer than
`min_donors_for_confirmatory` donors are present, the whole run is flagged
``mode="exploratory"`` — no confirmatory p-values or definitive candidate
regulators are reported. With enough donors the run is ``"confirmatory"``.

`run_de(adata, cfg) -> (results, summary)` where results[gene] carries the
exploratory table, the primary pseudobulk table, donor count, DE-gene counts
(confirmatory vs exploratory kept separate), status, and the run mode.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import scanpy as sc
import anndata as ad
from scipy import stats

from src.config import Config


# --------------------------------------------------------------------------- #
# helpers
# --------------------------------------------------------------------------- #
def _bh(pvals: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg FDR, NaN-safe."""
    p = np.asarray(pvals, dtype=float)
    out = np.full_like(p, np.nan)
    idx = np.where(~np.isnan(p))[0]
    if idx.size == 0:
        return out
    pp = p[idx]
    order = np.argsort(pp)
    n = pp.size
    adj = pp[order] * n / np.arange(1, n + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    res = np.empty(n)
    res[order] = np.clip(adj, 0, 1)
    out[idx] = res
    return out


def run_mode(adata: ad.AnnData, cfg: Config) -> tuple[str, int]:
    """Confirmatory only when donor metadata gives enough biological replicates."""
    if cfg.donor_col not in adata.obs.columns:
        return "exploratory", 0
    n = int(adata.obs[cfg.donor_col].astype(str).nunique())
    return ("confirmatory" if n >= cfg.min_donors_for_confirmatory else "exploratory"), n


# --------------------------------------------------------------------------- #
# exploratory cell-level Wilcoxon (rule 4)
# --------------------------------------------------------------------------- #
def _exploratory_wilcoxon(adata: ad.AnnData, cfg: Config, eligible: list, cval: str) -> dict:
    pert = adata.obs[cfg.perturbation_col].astype(str)
    grp = pert.where(pert.isin(list(eligible) + [cval]), other="_other").astype("category")
    adata.obs["_de_group"] = grp.values
    sc.tl.rank_genes_groups(
        adata, groupby="_de_group", groups=list(eligible), reference=cval,
        method=cfg.de_method, tie_correct=True, use_raw=True,
    )
    r = adata.uns["rank_genes_groups"]
    tables = {}
    for gene in eligible:
        tables[gene] = pd.DataFrame({
            "gene": [str(x) for x in r["names"][gene]],
            "log2fc": np.asarray(r["logfoldchanges"][gene], dtype=float),
            "pval": np.asarray(r["pvals"][gene], dtype=float),
            "padj": np.asarray(r["pvals_adj"][gene], dtype=float),
            "score": np.asarray(r["scores"][gene], dtype=float),
        }).sort_values("score", ascending=False, ignore_index=True)
    return tables


# --------------------------------------------------------------------------- #
# primary donor-aware pseudobulk (rule 3)
# --------------------------------------------------------------------------- #
def _pseudobulk_logcpm(adata: ad.AnnData, cfg: Config, groups: list, cval: str):
    """Sum raw counts per (donor, group) -> log2 CPM vectors."""
    donor = adata.obs[cfg.donor_col].astype(str).values
    group = adata.obs[cfg.perturbation_col].astype(str).values
    counts = adata.layers["counts"]
    counts = counts.tocsr() if hasattr(counts, "tocsr") else np.asarray(counts)
    genes = np.asarray(adata.var_names)
    logcpm: dict = {}
    for d in np.unique(donor):
        for g in list(groups) + [cval]:
            mask = (donor == d) & (group == g)
            if int(mask.sum()) < cfg.pseudobulk_min_cells:
                continue
            vec = np.asarray(counts[mask].sum(axis=0)).ravel().astype(float)
            tot = vec.sum()
            if tot <= 0:
                continue
            logcpm[(d, g)] = np.log2(vec / tot * 1e6 + 1.0)
    return logcpm, genes


def _pseudobulk_de(logcpm: dict, genes: np.ndarray, target: str, cval: str) -> tuple:
    """Paired-across-donors t-test, one perturbation vs control (donor-level)."""
    donors = sorted({d for (d, g) in logcpm if g == target}
                    & {d for (d, g) in logcpm if g == cval})
    if len(donors) < 2:
        return None, donors
    P = np.vstack([logcpm[(d, target)] for d in donors])   # donors x genes (log2 CPM)
    C = np.vstack([logcpm[(d, cval)] for d in donors])
    log2fc = (P - C).mean(axis=0)                          # mean donor-level log2FC
    with np.errstate(all="ignore"):
        tstat, pval = stats.ttest_rel(P, C, axis=0)
    pval = np.where(np.isfinite(pval), pval, 1.0)
    tbl = pd.DataFrame({
        "gene": genes,
        "log2fc": log2fc,
        "pval": pval,
        "padj": _bh(pval),
        "score": np.where(np.isfinite(tstat), tstat, 0.0),
    }).sort_values("score", key=lambda s: s.abs(), ascending=False, ignore_index=True)
    return tbl, donors


def _n_sig(tbl: pd.DataFrame | None, cfg: Config) -> tuple[int, int, int]:
    if tbl is None:
        return 0, 0, 0
    s = tbl[(tbl["padj"] < cfg.de_padj_threshold) &
            (tbl["log2fc"].abs() >= cfg.de_logfc_threshold)]
    return int(len(s)), int((s["log2fc"] > 0).sum()), int((s["log2fc"] < 0).sum())


# --------------------------------------------------------------------------- #
# entry point
# --------------------------------------------------------------------------- #
def run_de(adata: ad.AnnData, cfg: Config) -> tuple[dict, pd.DataFrame]:
    pcol, cval = cfg.perturbation_col, cfg.control_label_value

    pert = adata.obs[pcol].astype(str)
    counts_per = pert[pert != cval].value_counts()
    counts_per = counts_per[~counts_per.index.isin(["nan", "None", ""])]
    eligible = [g for g in counts_per.index if counts_per[g] >= cfg.min_cells_per_pert]
    underpowered = [g for g in counts_per.index if counts_per[g] < cfg.min_cells_per_pert]

    mode, n_donors = run_mode(adata, cfg)

    expl = _exploratory_wilcoxon(adata, cfg, eligible, cval) if eligible else {}

    pb_tables: dict = {}
    if cfg.donor_col in adata.obs.columns and n_donors >= 2 and eligible and "counts" in adata.layers:
        logcpm, genes = _pseudobulk_logcpm(adata, cfg, eligible, cval)
        for gene in eligible:
            tbl, donors = _pseudobulk_de(logcpm, genes, gene, cval)
            if tbl is not None:
                pb_tables[gene] = (tbl, donors)

    results: dict = {}
    for gene in eligible:
        expl_tbl = expl.get(gene)
        expl_sig, _, _ = _n_sig(expl_tbl, cfg)
        pb_tbl, pb_donors = pb_tables.get(gene, (None, []))
        pb_sig, n_up, n_down = _n_sig(pb_tbl, cfg)
        results[gene] = {
            "table": expl_tbl,          # exploratory cell-level (enrichment/volcano source)
            "pseudobulk": pb_tbl,       # PRIMARY inferential donor-level table
            "pb_donors": list(pb_donors),
            "n_cells": int(counts_per[gene]),
            "n_donors": len(pb_donors),
            # `n_de` = the confirmatory count when we're allowed to make
            # confirmatory claims, else the exploratory count (always labelled).
            "n_de": int(pb_sig if mode == "confirmatory" else expl_sig),
            "n_de_confirmatory": int(pb_sig),
            "n_de_exploratory": int(expl_sig),
            "n_up": n_up, "n_down": n_down,
            "status": "ok",
            "mode": mode,
        }
    for gene in underpowered:
        results[gene] = {
            "table": None, "pseudobulk": None, "pb_donors": [],
            "n_cells": int(counts_per[gene]), "n_donors": 0,
            "n_de": 0, "n_de_confirmatory": 0, "n_de_exploratory": 0,
            "n_up": 0, "n_down": 0, "status": "underpowered", "mode": mode,
        }

    summary = pd.DataFrame([
        {"target": g, "n_cells": results[g]["n_cells"], "n_donors": results[g]["n_donors"],
         "n_de_confirmatory": results[g]["n_de_confirmatory"],
         "n_de_exploratory": results[g]["n_de_exploratory"],
         "status": results[g]["status"]}
        for g in results
    ]).sort_values(["n_de_confirmatory", "n_de_exploratory"], ascending=False, ignore_index=True)
    summary.attrs["mode"] = mode
    summary.attrs["n_donors"] = n_donors
    return results, summary
