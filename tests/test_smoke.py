"""Phase 8 — smoke test: run the pipeline stages on dev_subset offline (no network).

Skips the network-dependent stages (Enrichr, OmniPath). Interpretation runs in
offline stub mode. Fast enough for CI on the dev_subset.
"""
import os
os.environ["PYTHONWARNINGS"] = "ignore"
import warnings; warnings.simplefilter("ignore")

from pathlib import Path

import anndata as ad
import pandas as pd
import pytest

from src.config import cfg
from src import io as sio
from src.qc import run_qc
from src.preprocess import run_preprocess
from src.de import run_de
from src.rank import run_ranking
from src import interpret as interp
from src import report as reporting
from src import pipeline

PROC = "data/dev_processed.h5ad"
SUBSET = cfg.dev_subset_path

pytestmark = pytest.mark.skipif(
    not Path(SUBSET).exists() and not Path(PROC).exists(),
    reason="dev data not present (run scripts/prepare_dev_data.py)",
)


def _processed():
    if Path(PROC).exists():
        return ad.read_h5ad(PROC)
    a = sio.load(SUBSET)
    a, _ = run_qc(a, cfg)
    a, _ = run_preprocess(a, cfg)
    return a


def test_io_and_schema():
    a = sio.load(PROC if Path(PROC).exists() else SUBSET)
    s = sio.summarize(a, cfg)
    assert s["n_cells"] > 0 and s["n_genes"] > 0
    assert s["schema"]["perturbation_col"] == cfg.perturbation_col
    assert s["n_control_cells"] > 0


def test_de_and_rank():
    a = _processed()
    de_results, de_summary = run_de(a, cfg)
    assert len(de_results) > 0
    # run mode is decided from donor metadata (rules 3-5)
    mode = de_summary.attrs.get("mode")
    assert mode in ("confirmatory", "exploratory")
    # a DE result (table or underpowered status) exists for every eligible pert;
    # eligible perts carry the PRIMARY donor-level pseudobulk table too.
    for g, r in de_results.items():
        assert r["status"] in ("ok", "underpowered")
        assert "n_de_confirmatory" in r and "n_de_exploratory" in r
        if r["status"] == "ok":
            assert isinstance(r["table"], pd.DataFrame) and len(r["table"]) > 0
            if r["n_donors"] >= 2:
                assert isinstance(r["pseudobulk"], pd.DataFrame) and len(r["pseudobulk"]) > 0

    leaderboard, top_n = run_ranking(a, de_results, {}, {"tf_shift": None, "pathway_shift": None}, cfg, mode)
    for col in ("target", "e_distance", "e_test_q", "composite", "rank", "tier"):
        assert col in leaderboard.columns
    # n_DE must NOT be a composite ranking feature (rule 13)
    assert "n_DE" not in leaderboard.columns
    assert 1 <= len(top_n) <= cfg.rank_top_n


def test_interpret_stub_and_report():
    a = _processed()
    de_results, _ = run_de(a, cfg)
    leaderboard, top_n = run_ranking(a, de_results, {}, {"tf_shift": None, "pathway_shift": None}, cfg)
    gene = top_n[0]
    payload = interp.build_regulator_payload(gene, de_results, {}, {"tf_shift": None}, leaderboard, cfg)
    out = interp.interpret_regulator(payload, cfg)
    for k in ("takeaway", "what_the_data_shows", "biological_interpretation", "testable_experiment"):
        assert k in out and out[k]

    res = pipeline.Results(
        adata=a, qc=a.uns.get("qc_summary", {}), preprocess=a.uns.get("preprocess_summary", {}),
        de_results=de_results, de_summary=pd.DataFrame(), enrichment={}, activity={"tf_shift": None},
        leaderboard=leaderboard, top_n=top_n,
        interpretations={g: interp.interpret_regulator(
            interp.build_regulator_payload(g, de_results, {}, {"tf_shift": None}, leaderboard, cfg), cfg)
            for g in top_n},
        overview=interp.interpret_overview(
            interp.build_overview_payload(a.uns.get("qc_summary", {}), leaderboard, top_n, cfg), cfg),
    )
    path = reporting.build_report(res, cfg, out_path="outputs/report_smoke.html")
    html = Path(path).read_text(encoding="utf-8")
    assert "Perturb-seq Copilot" in html and gene in html
