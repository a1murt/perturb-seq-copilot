"""Phase 6 — the Claude interpretation layer (grounded).

Sends Claude ONLY computed facts per regulator (target gene, top up/down DE
genes with log2FC + padj, top enriched pathways, notable TF/pathway activity
shifts, E-distance rank) — never raw matrices. Requests strict JSON and parses
defensively. Responses are cached by a hash of the payload so re-runs and demos
don't re-bill or re-wait. Only the top-N are interpreted.

If ANTHROPIC_API_KEY is absent, runs in a clearly-labelled OFFLINE STUB mode so
the report/UI still assemble end-to-end (the stub is not a substitute for the
real grounded interpretation the Phase 1/6 gates require).

Model + API usage verified against the claude-api reference: default
`claude-opus-4-8` (strong reasoning), `anthropic.Anthropic()` reads the key from
the environment, JSON requested in-prompt and parsed defensively.
"""
from __future__ import annotations

import hashlib
import json
import os
import re
from pathlib import Path

import numpy as np
import pandas as pd

from src.config import Config, RUO_DISCLAIMER

PROMPT_DIR = Path(__file__).resolve().parents[1] / "prompts"


# --------------------------------------------------------------------------- #
# Key + client
# --------------------------------------------------------------------------- #
def get_api_key() -> str | None:
    try:
        from dotenv import load_dotenv
        load_dotenv(Path(__file__).resolve().parents[1] / ".env")
    except Exception:
        pass
    return os.environ.get("ANTHROPIC_API_KEY") or None


def _client():
    import anthropic
    return anthropic.Anthropic()  # reads ANTHROPIC_API_KEY from env


# --------------------------------------------------------------------------- #
# Payload builders — ONLY computed facts
# --------------------------------------------------------------------------- #
def _round(x, n=3):
    try:
        return round(float(x), n)
    except Exception:
        return None


def _sig_note(mode: str, n_donors: int) -> str:
    if mode == "confirmatory":
        return (f"Confirmatory run: donor-aware pseudobulk across {n_donors} donors; "
                f"gene-level p-values are inferential.")
    return (f"EXPLORATORY run: only {n_donors} donor(s). Gene-level significance is NOT "
            f"established — the DE genes/pathways below are cell-level Wilcoxon "
            f"(pseudoreplicated) and are exploratory. Do not present any target as a "
            f"definitive regulator.")


def build_regulator_payload(gene: str, de_results: dict, enrichment: dict,
                            activity: dict, leaderboard: pd.DataFrame, cfg: Config,
                            mode: str = "exploratory", sample_desc: str = "cells") -> dict:
    r = de_results.get(gene, {})
    n_donors = int(r.get("n_donors", 0))

    # Exploratory cell-level lists (labelled as such in the key names).
    tbl = r.get("table")
    top_up, top_down = [], []
    if tbl is not None:
        sig = tbl[tbl["padj"] < cfg.de_padj_threshold]
        up = sig[sig["log2fc"] >= cfg.de_logfc_threshold].nlargest(8, "log2fc")
        dn = sig[sig["log2fc"] <= -cfg.de_logfc_threshold].nsmallest(8, "log2fc")
        top_up = [{"gene": g, "log2fc": _round(l), "padj": _round(p)}
                  for g, l, p in zip(up["gene"], up["log2fc"], up["padj"])]
        top_down = [{"gene": g, "log2fc": _round(l), "padj": _round(p)}
                    for g, l, p in zip(dn["gene"], dn["log2fc"], dn["padj"])]

    # Primary donor-level pseudobulk fold-changes (effect size; significance only
    # meaningful in a confirmatory run).
    pb = r.get("pseudobulk")
    pb_top = []
    if pb is not None:
        for _, row in pb.reindex(pb["log2fc"].abs().sort_values(ascending=False).index).head(8).iterrows():
            pb_top.append({"gene": row["gene"], "donor_log2fc": _round(row["log2fc"]),
                           "padj": _round(row["padj"])})

    enr = enrichment.get(gene, {})
    top_terms = []
    for direction in ("up", "down"):
        df = enr.get(direction)
        if isinstance(df, pd.DataFrame) and not df.empty:
            for _, row in df.head(4).iterrows():
                top_terms.append({"direction": direction, "gene_set": row["Gene_set"],
                                  "term": row["Term"], "padj": _round(row["Adjusted P-value"])})

    lb = leaderboard.set_index("target") if "target" in leaderboard.columns else leaderboard
    row = lb.loc[gene] if gene in lb.index else None
    tf_shift = activity.get("tf_shift")
    tf_note = None
    if tf_shift is not None and gene in getattr(tf_shift, "index", []):
        rr = tf_shift.loc[gene]
        j = rr.abs().idxmax()
        tf_note = {"top_tf": str(j), "activity_shift": _round(rr[j])}
        if gene in tf_shift.columns:  # self-regulon = on-target efficiency signal
            tf_note["own_regulon_shift"] = _round(rr[gene])

    return {
        "target_gene": gene,
        "sample": sample_desc,
        "perturbation_modality": cfg.modality_term,
        "run_mode": mode,
        "n_donors": n_donors,
        "significance_note": _sig_note(mode, n_donors),
        "n_cells": int(r.get("n_cells", 0)),
        "n_DE_confirmatory_pseudobulk": int(r.get("n_de_confirmatory", 0)),
        "n_DE_exploratory_cell_level": int(r.get("n_de_exploratory", 0)),
        "e_distance_rank": int(row["rank"]) if row is not None else None,
        "e_distance": _round(row["e_distance"]) if row is not None else None,
        "e_test_q": _round(row["e_test_q"]) if row is not None else None,
        "tier": (str(row["tier"]) if row is not None and "tier" in row.index else None),
        "immune_signature_overlap": _round(row["immune_overlap"]) if row is not None else None,
        "primary_pseudobulk_top_genes": pb_top,
        "exploratory_top_upregulated_genes": top_up,
        "exploratory_top_downregulated_genes": top_down,
        "exploratory_top_enriched_pathways": top_terms,
        "tf_activity": tf_note,
    }


def build_overview_payload(qc: dict, leaderboard: pd.DataFrame, top_n: list, cfg: Config,
                           mode: str = "exploratory", n_donors: int = 0,
                           sample_desc: str = "cells") -> dict:
    lb = leaderboard.copy()
    cols = [c for c in ["target", "e_distance", "e_test_q", "n_DE_exploratory",
                        "immune_overlap", "tier", "rank"] if c in lb.columns]
    top = lb[lb["target"].isin(top_n)][cols] if "target" in lb.columns else lb.head(len(top_n))
    return {
        "run_mode": mode,
        "n_donors": n_donors,
        "sample": sample_desc,
        "perturbation_modality": cfg.modality_term,
        "significance_note": _sig_note(mode, n_donors),
        "n_cells_kept": qc.get("n_cells_out"),
        "n_cells_dropped": qc.get("drops", {}).get("total_dropped"),
        "pct_dropped": _round(100 * qc.get("drops", {}).get("total_dropped", 0) /
                              max(1, qc.get("n_cells_in", 1)), 1),
        "n_perturbations_tested": int(leaderboard.shape[0]),
        "top_high_impact_perturbations": [
            {k: (_round(v) if isinstance(v, (int, float, np.floating)) and k != "rank" else
                 (int(v) if k == "rank" else v)) for k, v in rec.items()}
            for rec in top.to_dict(orient="records")
        ],
    }


# --------------------------------------------------------------------------- #
# JSON parsing + cache
# --------------------------------------------------------------------------- #
def _parse_json(text: str) -> dict:
    text = text.strip()
    text = re.sub(r"^```(?:json)?", "", text).strip()
    text = re.sub(r"```$", "", text).strip()
    try:
        return json.loads(text)
    except Exception:
        m = re.search(r"\{.*\}", text, re.DOTALL)  # grab the first {...}
        if m:
            try:
                return json.loads(m.group(0))
            except Exception:
                pass
    return {}


def _cache(cfg: Config):
    d = Path(cfg.interpret_cache_dir)
    d.mkdir(parents=True, exist_ok=True)
    return d


def _payload_hash(kind: str, payload: dict, cfg: Config) -> str:
    blob = json.dumps({"kind": kind, "model": cfg.interpret_model, "payload": payload},
                      sort_keys=True, default=str)
    return hashlib.sha256(blob.encode()).hexdigest()[:20]


# --------------------------------------------------------------------------- #
# Interpretation
# --------------------------------------------------------------------------- #
def _stub_regulator(payload: dict) -> dict:
    mod = payload.get("perturbation_modality", "knockout")
    ups = ", ".join(g["gene"] for g in payload.get("exploratory_top_upregulated_genes", [])[:3]) \
        or "no strongly up genes"
    return {
        "takeaway": f"[offline stub] {payload['target_gene']} {mod} reshapes T-cell state "
                    f"(E-distance rank {payload.get('e_distance_rank')}).",
        "what_the_data_shows": f"{payload['n_cells']} cells across {payload.get('n_donors')} donor(s); "
                               f"exploratory top up-regulated: {ups}.",
        "biological_interpretation": "OFFLINE STUB — add ANTHROPIC_API_KEY to .env for a real grounded interpretation.",
        "testable_experiment": "OFFLINE STUB — real experiment proposed once the API key is provided.",
        "limitations": payload.get("significance_note", "") + " " + RUO_DISCLAIMER,
        "confidence": "low",
        "_offline_stub": True,
    }


def _stub_overview(payload: dict) -> dict:
    regs = ", ".join(r.get("target", "?") for r in payload.get("top_high_impact_perturbations", [])[:3])
    return {
        "screen_summary": f"[offline stub] CRISPR Perturb-seq screen in {payload.get('sample', 'cells')}.",
        "qc_health": f"{payload.get('n_cells_kept')} cells kept, "
                     f"{payload.get('pct_dropped')}% dropped.",
        "headline_regulators": f"Top high-impact perturbations by E-distance: {regs}.",
        "caveats": payload.get("significance_note", "") + " " + RUO_DISCLAIMER,
        "_offline_stub": True,
    }


def _call(prompt_file: str, payload: dict, kind: str, cfg: Config, stub_fn) -> dict:
    cache_file = _cache(cfg) / f"{kind}_{_payload_hash(kind, payload, cfg)}.json"
    if cache_file.exists():
        return json.loads(cache_file.read_text())

    if get_api_key() is None:
        return stub_fn(payload)

    template = (PROMPT_DIR / prompt_file).read_text()
    user = template.replace("{payload}", json.dumps(payload, indent=2, default=str))
    try:
        resp = _client().messages.create(
            model=cfg.interpret_model,
            max_tokens=cfg.interpret_max_tokens,
            messages=[{"role": "user", "content": user}],
        )
        text = next((b.text for b in resp.content if b.type == "text"), "")
        data = _parse_json(text)
        if not data:
            data = stub_fn(payload)
            data["_parse_failed"] = True
    except Exception as e:  # network/refusal/etc. -> degrade to stub, don't crash
        data = stub_fn(payload)
        data["_error"] = f"{type(e).__name__}: {e}"

    cache_file.write_text(json.dumps(data, indent=2))
    return data


def interpret_regulator(payload: dict, cfg: Config) -> dict:
    return _call("regulator_summary.txt", payload, "regulator", cfg, _stub_regulator)


def interpret_overview(payload: dict, cfg: Config) -> dict:
    return _call("experiment_overview.txt", payload, "overview", cfg, _stub_overview)
