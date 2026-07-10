"""Phase 5 — high-impact-perturbation ranking (the intellectual core).

Ranks perturbed genes by how strongly and coherently they reshape T-cell state.
Primary signal = E-distance to control (pertpy), an EFFECT-SIZE feature, with a
permutation E-test q-value (rule 11). The number of DE genes is shown for
transparency but is deliberately NOT a ranking feature (rule 13: it is dominated
by sample size and thresholds).

The first ranking is always "High-impact perturbations" (rule 12). An item is
promoted to tier "candidate-regulator" ONLY when the run is confirmatory
(>= min_donors_for_confirmatory donors, rule 5) AND its E-test passes
q < threshold. In an exploratory run nothing is promoted.

  run_ranking(adata, de_results, enrichment, activity, cfg, mode) -> (leaderboard_df, top_n)
"""
from __future__ import annotations

from functools import lru_cache

import numpy as np
import pandas as pd
import anndata as ad

from src.config import Config
from src.enrich import top_tf_shift_per_pert


@lru_cache(maxsize=1)
def _immune_gene_universe(terms: tuple) -> frozenset:
    """Union of genes in the immune Hallmark sets (Enrichr GMT), cached."""
    try:
        import gseapy
        lib = gseapy.get_library(name="MSigDB_Hallmark_2020", organism="human")
        genes: set[str] = set()
        for term in terms:
            for k, v in lib.items():
                if k.lower() == term.lower():
                    genes.update(v)
        return frozenset(genes)
    except Exception as e:
        print(f"[rank] immune universe fetch failed: {type(e).__name__}: {e}")
        return frozenset()


def _e_distance_and_test(adata: ad.AnnData, cfg: Config) -> pd.DataFrame:
    from pertpy.tools import Distance, DistanceTest
    pcol, cval = cfg.perturbation_col, cfg.control_label_value

    dist = Distance(metric="edistance", obsm_key="X_pca")
    ed = dist.onesided_distances(adata, groupby=pcol, selected_group=cval,
                                 show_progressbar=False)
    ed = pd.Series(ed) if not isinstance(ed, pd.Series) else ed

    test = DistanceTest(metric="edistance", n_perms=cfg.rank_e_test_n_perms,
                        obsm_key="X_pca", alpha=cfg.rank_e_test_q_threshold)
    tdf = test(adata, groupby=pcol, contrast=cval, show_progressbar=False)

    # Normalise column names across pertpy versions.
    tdf = tdf.copy()
    qcol = next((c for c in tdf.columns if "adj" in c.lower() or "corrected" in c.lower()), None)
    pcol_t = next((c for c in tdf.columns if c.lower() in ("pvalue", "p_value", "pval")), None)
    dcol = next((c for c in tdf.columns if "dist" in c.lower()), None)

    out = pd.DataFrame(index=[g for g in tdf.index if str(g) != cval])
    out["e_distance"] = [float(ed.get(g, tdf.loc[g, dcol] if dcol else np.nan)) for g in out.index]
    if qcol:
        out["e_test_q"] = [float(tdf.loc[g, qcol]) for g in out.index]
    elif pcol_t:
        out["e_test_q"] = [float(tdf.loc[g, pcol_t]) for g in out.index]
    else:
        out["e_test_q"] = np.nan
    return out


def run_ranking(adata: ad.AnnData, de_results: dict, enrichment: dict,
                activity: dict, cfg: Config,
                mode: str = "exploratory") -> tuple[pd.DataFrame, list[str]]:
    ed = _e_distance_and_test(adata, cfg)
    immune = _immune_gene_universe(cfg.immune_hallmark_terms)
    tf_top = top_tf_shift_per_pert(activity.get("tf_shift"))

    rows = []
    for gene, r in de_results.items():
        n_de = int(r.get("n_de", 0))
        max_enr = float(enrichment.get(gene, {}).get("max_score", 0.0))
        # immune overlap: fraction of significant DE genes in the immune universe
        immune_overlap = 0.0
        if r.get("table") is not None and immune:
            sig = r["table"]
            sig = sig[(sig["padj"] < cfg.de_padj_threshold) &
                      (sig["log2fc"].abs() >= cfg.de_logfc_threshold)]["gene"].tolist()
            if sig:
                immune_overlap = len(set(sig) & immune) / len(sig)
        tf_name, tf_val = tf_top.get(gene, ("", 0.0))
        rows.append({
            "target": gene,
            "e_distance": float(ed["e_distance"].get(gene, np.nan)),
            "e_test_q": float(ed["e_test_q"].get(gene, np.nan)),
            "n_DE_confirmatory": int(r.get("n_de_confirmatory", 0)),
            "n_DE_exploratory": int(r.get("n_de_exploratory", n_de)),
            "max_enrichment": max_enr,
            "immune_overlap": round(immune_overlap, 3),
            "top_TF": tf_name,
            "top_TF_shift": round(tf_val, 3),
            "status": r.get("status", "ok"),
        })
    df = pd.DataFrame(rows).set_index("target")

    def z(col):
        s = df[col].astype(float)
        sd = s.std(ddof=0)
        return (s - s.mean()) / sd if sd > 1e-9 else s * 0.0

    # Composite deliberately excludes n_DE (rule 13). E-distance is the primary
    # effect-size signal (rule 11); enrichment strength and immune relevance add
    # coherence.
    df["composite"] = z("e_distance") + z("max_enrichment") + z("immune_overlap")
    df["e_significant"] = df["e_test_q"] < cfg.rank_e_test_q_threshold

    # Promotion to "candidate-regulator" requires a confirmatory run (rule 5)
    # AND a significant E-test (rule 12). Otherwise everything stays high-impact.
    confirmatory = (mode == "confirmatory")
    df["tier"] = np.where(df["e_significant"] & confirmatory,
                          "candidate-regulator", "high-impact")

    df = df.sort_values(["e_significant", "composite"], ascending=[False, False])
    df["rank"] = np.arange(1, len(df) + 1)

    sig_targets = df[df["e_significant"]].index.tolist()
    pool = sig_targets if sig_targets else df.index.tolist()
    top_n = pool[: cfg.rank_top_n]
    return df.reset_index(), top_n
