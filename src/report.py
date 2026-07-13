"""Phase 7 — assemble a single self-contained HTML report (inline base64 figures).

`build_report(results, cfg, out_path)` renders templates/report.html.j2 with an
exec summary, QC section, the candidate-regulator leaderboard, per-regulator
cards (volcano + DE table + pathways + TF activity + Claude interpretation +
testable experiment), and an honest Methods & Limitations appendix.
"""
from __future__ import annotations

import base64
import io as _io
from pathlib import Path

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from src.config import Config, RUO_DISCLAIMER


def _fig_to_b64(fig) -> str:
    buf = _io.BytesIO()
    fig.savefig(buf, format="png", dpi=110, bbox_inches="tight")
    plt.close(fig)
    return "data:image/png;base64," + base64.b64encode(buf.getvalue()).decode()


def _file_to_b64(path: str) -> str | None:
    p = Path(path)
    if not p.exists():
        return None
    return "data:image/png;base64," + base64.b64encode(p.read_bytes()).decode()


def _volcano(tbl: pd.DataFrame, gene: str, cfg: Config) -> str:
    fig, ax = plt.subplots(figsize=(4.6, 3.6))
    x = tbl["log2fc"].values
    y = -np.log10(np.clip(tbl["padj"].values, 1e-300, None))
    sig = (tbl["padj"] < cfg.de_padj_threshold) & (tbl["log2fc"].abs() >= cfg.de_logfc_threshold)
    ax.scatter(x[~sig], y[~sig], s=6, c="#cccccc", label="ns")
    ax.scatter(x[sig], y[sig], s=10, c="#d62728", label="DE")
    ax.axhline(-np.log10(cfg.de_padj_threshold), ls="--", lw=0.7, c="#888")
    for thr in (cfg.de_logfc_threshold, -cfg.de_logfc_threshold):
        ax.axvline(thr, ls="--", lw=0.7, c="#888")
    ax.set_xlabel("log2 fold-change"); ax.set_ylabel("-log10(padj)")
    ax.set_title(f"{gene} vs control", fontsize=10)
    ax.legend(fontsize=7, loc="upper right")
    return _fig_to_b64(fig)


def build_report(results, cfg: Config, out_path: str = "outputs/report.html") -> str:
    from jinja2 import Template

    mode = getattr(results, "mode", "exploratory")
    n_donors = getattr(results, "n_donors", 0)
    lb = results.leaderboard
    lb_cols = [c for c in ["rank", "target", "tier", "e_distance", "e_test_q",
                           "n_DE_confirmatory", "n_DE_exploratory", "max_enrichment",
                           "immune_overlap", "top_TF", "top_TF_shift", "composite"]
               if c in lb.columns]
    leaderboard_records = lb[lb_cols].round(3).to_dict(orient="records")

    cards = []
    for gene in results.top_n:
        r = results.de_results.get(gene, {})
        tbl = r.get("table")  # exploratory cell-level
        volcano = _volcano(tbl, gene, cfg) if tbl is not None else None
        top_up = top_down = []
        if tbl is not None:
            sig = tbl[tbl["padj"] < cfg.de_padj_threshold]
            top_up = sig[sig["log2fc"] >= cfg.de_logfc_threshold].nlargest(6, "log2fc")[
                ["gene", "log2fc", "padj"]].round(3).to_dict("records")
            top_down = sig[sig["log2fc"] <= -cfg.de_logfc_threshold].nsmallest(6, "log2fc")[
                ["gene", "log2fc", "padj"]].round(3).to_dict("records")
        # Primary donor-level pseudobulk fold-changes (effect size).
        pb = r.get("pseudobulk")
        pb_top = []
        if pb is not None:
            pb_top = pb.reindex(pb["log2fc"].abs().sort_values(ascending=False).index) \
                .head(6)[["gene", "log2fc", "padj"]].round(3).to_dict("records")
        enr = results.enrichment.get(gene, {})
        pathways = []
        for d in ("up", "down"):
            df = enr.get(d)
            if isinstance(df, pd.DataFrame) and not df.empty:
                for _, row in df.head(4).iterrows():
                    pathways.append({"direction": d, "term": row["Term"],
                                     "gene_set": row["Gene_set"],
                                     "padj": f"{row['Adjusted P-value']:.2e}"})
        lbrow = lb.set_index("target").loc[gene] if gene in lb["target"].values else None
        cards.append({
            "gene": gene, "volcano": volcano, "top_up": top_up, "top_down": top_down,
            "pb_top": pb_top, "pathways": pathways,
            "interp": results.interpretations.get(gene, {}),
            "n_cells": r.get("n_cells"), "n_donors": r.get("n_donors"),
            "n_de_conf": r.get("n_de_confirmatory"), "n_de_expl": r.get("n_de_exploratory"),
            "tier": (str(lbrow["tier"]) if lbrow is not None and "tier" in lbrow.index else "high-impact"),
        })

    figs = results.qc.get("figures", []) + results.preprocess.get("figures", [])
    qc_figs = [b for b in (_file_to_b64(f) for f in figs) if b]

    context = {
        "cfg": cfg,
        "ruo": RUO_DISCLAIMER,
        "mode": mode,
        "n_donors": n_donors,
        "sample_desc": getattr(results, "sample_desc", "cells"),
        "overview": results.overview,
        "qc": results.qc,
        "preprocess": results.preprocess,
        "leaderboard": leaderboard_records,
        "leaderboard_cols": lb_cols,
        "cards": cards,
        "qc_figs": qc_figs,
        "n_perts": int(lb.shape[0]),
        "offline_stub": bool(results.interpretations and
                             any(v.get("_offline_stub") for v in results.interpretations.values())),
    }

    template = Template((Path(__file__).resolve().parents[1] / "templates" / "report.html.j2").read_text())
    html = template.render(**context)
    Path(out_path).parent.mkdir(parents=True, exist_ok=True)
    Path(out_path).write_text(html, encoding="utf-8")
    return out_path
