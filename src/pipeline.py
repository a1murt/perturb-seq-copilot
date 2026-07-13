"""End-to-end orchestration. Chains the pure stages and returns one results
object the UI, report, and tests all reuse.

    results = run(path, cfg)

Intermediate AnnData is cached (data/dev_processed.h5ad) so QC/preprocess aren't
recomputed every run (gotcha: reproducibility / persist intermediates).
"""
from __future__ import annotations

import time
from dataclasses import dataclass, field
from pathlib import Path

import anndata as ad
import pandas as pd

from src.config import Config, cfg as default_cfg
from src import io as sio
from src.qc import run_qc
from src.preprocess import run_preprocess
from src.de import run_de
from src.enrich import run_enrichment, run_activity
from src.rank import run_ranking
from src import interpret as interp


@dataclass
class Results:
    adata: ad.AnnData
    qc: dict
    preprocess: dict
    de_results: dict
    de_summary: pd.DataFrame
    enrichment: dict
    activity: dict
    leaderboard: pd.DataFrame
    top_n: list
    mode: str = "exploratory"          # "confirmatory" | "exploratory" (rules 3-5)
    n_donors: int = 0
    sample_desc: str = "cells"         # biological system, read from metadata
    interpretations: dict = field(default_factory=dict)
    overview: dict = field(default_factory=dict)
    timings: dict = field(default_factory=dict)


def _log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def run(path: str, cfg: Config = default_cfg, *, do_interpret: bool = True,
        do_enrich: bool = True, do_activity: bool = True,
        processed_cache: str | None = "data/dev_processed.h5ad",
        progress_cb=None) -> Results:
    t = {}

    def _p(frac, text):
        """Report real per-stage progress to a UI callback (no-op if absent)."""
        if progress_cb:
            try:
                progress_cb(min(max(float(frac), 0.0), 1.0), text)
            except Exception:
                pass

    _p(0.03, "Loading + QC…")

    # QC + preprocess (use cache if available and fresh)
    if processed_cache and Path(processed_cache).exists():
        _log(f"loading cached processed AnnData: {processed_cache}")
        adata = ad.read_h5ad(processed_cache)
        qc = adata.uns.get("qc_summary", {})
        pp = adata.uns.get("preprocess_summary", {})
    else:
        t0 = time.time(); adata = sio.load(path)
        adata, qc = run_qc(adata, cfg)
        adata, pp = run_preprocess(adata, cfg)
        adata.uns["qc_summary"] = qc; adata.uns["preprocess_summary"] = pp
        if processed_cache:
            Path(processed_cache).parent.mkdir(parents=True, exist_ok=True)
            adata.write_h5ad(processed_cache, compression="gzip")
        t["qc_preprocess"] = time.time() - t0
    sample_desc = sio.describe_sample(adata.obs)
    _log(f"QC/preprocess ready: {adata.shape} | sample: {sample_desc}")

    _p(0.30, "Differential expression (donor-aware pseudobulk)…")
    t0 = time.time(); de_results, de_summary = run_de(adata, cfg); t["de"] = time.time() - t0
    mode = de_summary.attrs.get("mode", "exploratory")
    n_donors = int(de_summary.attrs.get("n_donors", 0))
    _log(f"DE: {len(de_results)} perturbations | mode={mode} ({n_donors} donors)")

    enrichment = {}
    if do_enrich:
        _p(0.45, f"Pathway enrichment ({len(de_results)} perturbations)…")
        t0 = time.time(); enrichment = run_enrichment(de_results, cfg); t["enrich"] = time.time() - t0
        _log("enrichment done")

    activity = {"tf_shift": None, "pathway_shift": None}
    if do_activity:
        _p(0.62, "TF & pathway activity inference…")
        t0 = time.time(); activity = run_activity(adata, cfg); t["activity"] = time.time() - t0
        _log("activity done")

    _p(0.70, "Ranking by E-distance (permutation test)…")
    t0 = time.time()
    leaderboard, top_n = run_ranking(adata, de_results, enrichment, activity, cfg, mode=mode)
    t["rank"] = time.time() - t0
    _log(f"ranking done; top-{len(top_n)}: {top_n}")

    res = Results(adata=adata, qc=qc, preprocess=pp, de_results=de_results,
                  de_summary=de_summary, enrichment=enrichment, activity=activity,
                  leaderboard=leaderboard, top_n=top_n, mode=mode, n_donors=n_donors,
                  sample_desc=sample_desc, timings=t)

    if do_interpret:
        t0 = time.time()
        _p(0.80, "Claude interpretation (overview)…")
        res.overview = interp.interpret_overview(
            interp.build_overview_payload(qc, leaderboard, top_n, cfg, mode, n_donors, sample_desc), cfg)
        n = max(1, len(top_n))
        for i, gene in enumerate(top_n):
            _p(0.82 + 0.16 * (i / n), f"Claude interpretation ({gene})…")
            payload = interp.build_regulator_payload(gene, de_results, enrichment,
                                                     activity, leaderboard, cfg, mode, sample_desc)
            res.interpretations[gene] = interp.interpret_regulator(payload, cfg)
        t["interpret"] = time.time() - t0
        _log(f"interpretation done (offline_stub={interp.get_api_key() is None})")

    _p(0.99, "Assembling results…")

    return res
