"""Phase 4 — pathway enrichment (gseapy/Enrichr) + TF & pathway activity
inference (decoupler: CollecTRI regulons, PROGENy pathways).

Both hit the network (Enrichr API; OmniPath for the prior-knowledge networks),
so networks are cached under data/_nets/ and every external call is wrapped so a
failure degrades gracefully instead of crashing the pipeline.

  run_enrichment(de_results, cfg) -> {gene: {"up": df, "down": df,
                                             "max_score": float}}
  run_activity(adata, cfg)        -> {"tf_shift": df, "pathway_shift": df}
      (perturbations x features; value = mean activity minus control mean)
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import anndata as ad

from src.config import Config

NET_DIR = Path("data/_nets")


# --------------------------------------------------------------------------- #
# Enrichment
# --------------------------------------------------------------------------- #
def _enrichr(genes: list[str], cfg: Config) -> pd.DataFrame:
    import gseapy
    genes = [g for g in genes if isinstance(g, str)]
    if len(genes) < 5:
        return pd.DataFrame()
    try:
        enr = gseapy.enrichr(gene_list=genes, gene_sets=list(cfg.enrichr_gene_sets),
                             organism=cfg.enrichr_organism, outdir=None, no_plot=True)
        r = enr.results.sort_values("Adjusted P-value")
        cols = ["Gene_set", "Term", "Overlap", "Adjusted P-value", "Combined Score", "Genes"]
        return r[cols].head(cfg.enrich_top_terms).reset_index(drop=True)
    except Exception as e:
        print(f"[enrich] enrichr failed ({len(genes)} genes): {type(e).__name__}: {e}")
        return pd.DataFrame()


def run_enrichment(de_results: dict, cfg: Config) -> dict:
    out: dict = {}
    for gene, r in de_results.items():
        if r.get("table") is None:
            out[gene] = {"up": pd.DataFrame(), "down": pd.DataFrame(), "max_score": 0.0}
            continue
        tbl = r["table"]
        sig = tbl[tbl["padj"] < cfg.de_padj_threshold]
        up = sig[sig["log2fc"] >= cfg.de_logfc_threshold]["gene"].tolist()[: cfg.enrich_max_genes]
        dn = sig[sig["log2fc"] <= -cfg.de_logfc_threshold]["gene"].tolist()[: cfg.enrich_max_genes]
        up_df, dn_df = _enrichr(up, cfg), _enrichr(dn, cfg)
        max_score = 0.0
        for df in (up_df, dn_df):
            if not df.empty:
                max_score = max(max_score, float(-np.log10(df["Adjusted P-value"].min() + 1e-300)))
        out[gene] = {"up": up_df, "down": dn_df, "max_score": max_score}
    return out


# --------------------------------------------------------------------------- #
# Activity inference (decoupler)
# --------------------------------------------------------------------------- #
def _load_net(kind: str, cfg: Config) -> pd.DataFrame:
    NET_DIR.mkdir(parents=True, exist_ok=True)
    path = NET_DIR / f"{kind}.parquet"
    if path.exists():
        return pd.read_parquet(path)
    import decoupler as dc
    if kind == "collectri":
        net = dc.op.collectri(organism="human")
    elif kind == "progeny":
        net = dc.op.progeny(organism="human")
    else:
        raise ValueError(kind)
    try:
        net.to_parquet(path)
    except Exception:
        pass
    return net


def _group_shift(acts: ad.AnnData, obs: pd.DataFrame, cfg: Config) -> pd.DataFrame:
    pcol, ccol, cval = cfg.perturbation_col, cfg.control_label_col, cfg.control_label_value
    X = acts.X
    X = np.asarray(X.todense()) if hasattr(X, "todense") else np.asarray(X)
    df = pd.DataFrame(X, columns=list(acts.var_names))
    df[pcol] = obs[pcol].astype(str).values
    is_ctrl = (obs[ccol].astype(str).values == cval)
    ctrl_mean = df.loc[is_ctrl, acts.var_names].mean()
    grp_mean = df.groupby(pcol)[list(acts.var_names)].mean()
    shift = grp_mean.sub(ctrl_mean, axis=1)
    return shift.drop(index=[cval], errors="ignore")


def run_activity(adata: ad.AnnData, cfg: Config) -> dict:
    import decoupler as dc
    out = {"tf_shift": None, "pathway_shift": None}

    for kind, key in (("collectri", "tf_shift"), ("progeny", "pathway_shift")):
        try:
            net = _load_net(kind, cfg)
            dc.mt.ulm(data=adata, net=net, verbose=False)
            acts = dc.pp.get_obsm(adata, "score_ulm")
            out[key] = _group_shift(acts, adata.obs, cfg)
        except Exception as e:
            print(f"[enrich] {kind} activity failed: {type(e).__name__}: {e}")
    return out


def top_tf_shift_per_pert(tf_shift: pd.DataFrame | None) -> dict:
    """Largest |TF activity shift| for each perturbation -> (tf, value)."""
    if tf_shift is None or tf_shift.empty:
        return {}
    out = {}
    for gene in tf_shift.index:
        row = tf_shift.loc[gene]
        j = row.abs().idxmax()
        out[gene] = (str(j), float(row[j]))
    return out
