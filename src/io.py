"""Data loading + dataset introspection + dev_subset construction.

`load(path)` accepts the three common single-cell containers (.h5ad, a 10x
Cell Ranger .mtx directory, and a 10x .h5). For the Marson 2025 dataset the
perturbation column and control label are known and set in ``Config``; the
auto-detection helpers here are the fallback path for arbitrary uploads in the
shipped UI (PLAN.md Phase 0 / gotcha #1).

The subset-selection core (`select_dev_subset_indices`) operates on an ``obs``
DataFrame alone, so the same logic drives both the in-memory path
(`make_dev_subset`) and the S3-streaming path (`scripts/stream_dev_subset.py`),
which never materialises the full 3M-cell matrix.

Run as a script to inspect a local file and materialise data/dev_subset.h5ad:

    python -m src.io data/dev_subset.h5ad --no-subset      # inspect only
"""
from __future__ import annotations

from pathlib import Path
from typing import Optional

import anndata as ad
import numpy as np
import pandas as pd

from src.config import Config, cfg as default_cfg


# --------------------------------------------------------------------------- #
# Loading
# --------------------------------------------------------------------------- #
def load(path: str | Path) -> ad.AnnData:
    """Load an AnnData from .h5ad, a 10x .mtx directory, or a 10x .h5 file."""
    p = Path(path)
    if not p.exists():
        raise FileNotFoundError(f"No such path: {p}")

    if p.is_dir():
        import scanpy as sc  # lazy: not needed for the .h5ad dev loop
        return sc.read_10x_mtx(p, var_names="gene_symbols", cache=False)

    suffix = p.suffix.lower()
    if suffix == ".h5ad":
        return ad.read_h5ad(p)
    if suffix == ".h5":
        import scanpy as sc  # lazy
        return sc.read_10x_h5(str(p))

    raise ValueError(
        f"Unsupported input '{p.name}'. Expected .h5ad, a 10x .mtx directory, "
        f"or a 10x .h5 file."
    )


# --------------------------------------------------------------------------- #
# Auto-detection fallbacks (used only when the known columns are absent)
# --------------------------------------------------------------------------- #
_PERTURBATION_HINTS = (
    "perturbed_gene_name", "perturbation", "gene_target", "target_gene",
    "guide_target", "target", "gene", "sgrna_target",
)
_CONTROL_HINTS = ("guide_type", "perturbation_type", "control", "condition")
_CONTROL_VALUES = ("non-targeting", "non_targeting", "nontargeting", "ntc",
                   "control", "ctrl", "safe-harbor", "safe_harbor")


def detect_perturbation_col(obs: pd.DataFrame) -> Optional[str]:
    for name in _PERTURBATION_HINTS:
        if name in obs.columns:
            return name
    n_obs = len(obs)
    for col in obs.columns:
        n_unique = obs[col].nunique(dropna=True)
        if 2 <= n_unique <= max(2, n_obs // 5):
            return col
    return None


def detect_control(obs: pd.DataFrame, pert_col: Optional[str]) -> tuple[Optional[str], Optional[str]]:
    """Return (control_label_col, control_label_value) best-effort."""
    for col in _CONTROL_HINTS:
        if col in obs.columns:
            vals = {str(v).lower(): v for v in obs[col].unique()}
            for hint in _CONTROL_VALUES:
                if hint in vals:
                    return col, vals[hint]
    if pert_col is not None:
        vals = {str(v).lower(): v for v in obs[pert_col].unique()}
        for hint in _CONTROL_VALUES:
            if hint in vals:
                return pert_col, vals[hint]
    return None, None


def resolve_schema(obs: pd.DataFrame, cfg: Config) -> dict:
    """Confirm the configured columns exist; otherwise auto-detect."""
    pcol = cfg.perturbation_col if cfg.perturbation_col in obs.columns else detect_perturbation_col(obs)
    if cfg.control_label_col in obs.columns and \
            cfg.control_label_value in set(map(str, obs[cfg.control_label_col].unique())):
        ccol, cval = cfg.control_label_col, cfg.control_label_value
    else:
        ccol, cval = detect_control(obs, pcol)
    matched = (pcol == cfg.perturbation_col and ccol == cfg.control_label_col
               and cval == cfg.control_label_value)
    return {"perturbation_col": pcol, "control_label_col": ccol,
            "control_label_value": cval, "schema_matched": matched}


def _single_value(obs: pd.DataFrame, col: str) -> Optional[str]:
    """Return the sole non-trivial value of a column, else None."""
    if col not in obs.columns:
        return None
    vals = [str(v).strip() for v in obs[col].dropna().unique()
            if str(v).strip().lower() not in ("", "nan", "none", "na", "unknown")]
    return vals[0] if len(vals) == 1 else None


def describe_sample(obs: pd.DataFrame) -> str:
    """Human-readable biological system from metadata columns, so prose is not
    hardcoded to one dataset (e.g. 'primary human T cells' vs 'Jurkat T-cell
    line'). Falls back gracefully when columns are absent."""
    organism = _single_value(obs, "organism")
    celltype = _single_value(obs, "celltype") or "cells"
    cell_line = _single_value(obs, "cell_line")
    tissue = _single_value(obs, "tissue_type")

    ct_singular = celltype[:-1] if celltype.lower().endswith("s") else celltype  # "T cells"->"T cell"

    if cell_line:  # a cell line, not primary material
        name = cell_line
        for suf in (" cells", " Cells", " cell line", " Cell Line", " line"):
            if name.endswith(suf):
                name = name[: -len(suf)]
        desc = f"{name.strip()} {ct_singular} line"           # "Jurkat T-cell line"
        return f"{desc} ({organism})" if organism else desc
    if tissue and tissue.lower() == "primary":
        return " ".join(p for p in ("primary", organism, celltype) if p)  # "primary human T cells"
    return " ".join(p for p in (organism, celltype) if p) or celltype


# --------------------------------------------------------------------------- #
# Introspection
# --------------------------------------------------------------------------- #
def perturbation_counts(obs: pd.DataFrame, cfg: Config, schema: dict) -> pd.Series:
    """Per-perturbation cell counts (excludes control), sorted descending."""
    pcol = schema["perturbation_col"]
    ccol = schema["control_label_col"]
    cval = schema["control_label_value"]
    if pcol is None:
        return pd.Series(dtype=int)
    pert = obs[pcol].astype(str)
    mask = np.ones(len(obs), dtype=bool)
    if ccol is not None and cval is not None:
        mask &= (obs[ccol].astype(str) != str(cval)).values
    mask &= (~pert.isin(["nan", "None", "", str(cval)])).values
    return pert[mask].value_counts()


def summarize_obs(obs: pd.DataFrame, n_obs: int, n_vars: int, cfg: Config) -> dict:
    schema = resolve_schema(obs, cfg)
    counts = perturbation_counts(obs, cfg, schema)
    ccol, cval = schema["control_label_col"], schema["control_label_value"]
    n_control = int(((obs[ccol].astype(str) == str(cval)).sum())
                    if ccol is not None and cval is not None else 0)
    n_low_quality = (int(obs[cfg.low_quality_col].sum())
                     if cfg.low_quality_col in obs.columns else None)
    return {
        "n_cells": int(n_obs),
        "n_genes": int(n_vars),
        "schema": schema,
        "n_control_cells": n_control,
        "n_perturbations": int(counts.shape[0]),
        "perturbation_counts": counts,
        "n_low_quality": n_low_quality,
    }


def summarize(adata: ad.AnnData, cfg: Config) -> dict:
    return summarize_obs(adata.obs, adata.n_obs, adata.n_vars, cfg)


# --------------------------------------------------------------------------- #
# dev_subset selection (obs-only core; shared by in-memory + streaming paths)
# --------------------------------------------------------------------------- #
def select_dev_subset_indices(obs: pd.DataFrame, cfg: Config) -> tuple[np.ndarray, dict, dict]:
    """Choose ~cfg.dev_subset_target_cells positional row indices: the control
    group plus the N most-populous perturbations. Returns (sorted keep_idx,
    info, schema)."""
    schema = resolve_schema(obs, cfg)
    pcol, ccol, cval = (schema["perturbation_col"], schema["control_label_col"],
                        schema["control_label_value"])
    if pcol is None or ccol is None or cval is None:
        raise ValueError(f"Cannot select dev_subset: schema unresolved ({schema}).")

    rng = np.random.default_rng(cfg.seed)
    pert = obs[pcol].astype(str).values
    is_control = obs[ccol].astype(str).values == str(cval)
    control_all = np.where(is_control)[0]

    counts = perturbation_counts(obs, cfg, schema)
    top_genes = list(counts.head(cfg.dev_subset_n_perturbations).index)

    pert_idx_by_gene = {g: np.where((pert == g) & (~is_control))[0] for g in top_genes}
    n_pert_total = int(sum(len(v) for v in pert_idx_by_gene.values()))

    target = cfg.dev_subset_target_cells
    min_control = cfg.dev_subset_min_control_cells
    pert_budget = max(target - min_control, target // 2)

    kept_pert: list[int] = []
    if n_pert_total <= pert_budget:
        for gi in pert_idx_by_gene.values():
            kept_pert.extend(gi.tolist())
    else:
        for gi in pert_idx_by_gene.values():  # proportional per-gene subsample
            n_take = min(len(gi), max(1, round(len(gi) / n_pert_total * pert_budget)))
            kept_pert.extend(rng.choice(gi, size=n_take, replace=False).tolist())

    remaining = target - len(kept_pert)
    n_control_take = min(len(control_all), max(min_control, remaining))
    if n_control_take >= len(control_all):
        kept_control = control_all.tolist()
    else:
        kept_control = rng.choice(control_all, size=n_control_take, replace=False).tolist()

    keep_idx = np.array(sorted(set(kept_pert) | set(kept_control)), dtype=int)
    info = {
        "top_genes": top_genes,
        "n_control_kept": len(kept_control),
        "n_pert_kept": len(kept_pert),
        "n_total": int(len(keep_idx)),
        "per_gene_kept": {g: int(np.isin(keep_idx, pert_idx_by_gene[g]).sum())
                          for g in top_genes},
    }
    return keep_idx, info, schema


def make_dev_subset(adata: ad.AnnData, cfg: Config) -> tuple[ad.AnnData, dict]:
    """In-memory dev_subset (used when the full file already fits in RAM)."""
    keep_idx, info, _ = select_dev_subset_indices(adata.obs, cfg)
    sub = adata[keep_idx].copy()
    info["n_total"] = int(sub.n_obs)
    return sub, info


# --------------------------------------------------------------------------- #
# CLI (inspect a local file)
# --------------------------------------------------------------------------- #
def print_summary(path: str, s: dict, cfg: Config) -> None:
    schema = s["schema"]
    print("=" * 68)
    print(f"Loaded: {path}")
    print(f"  n_cells x n_genes : {s['n_cells']:,} x {s['n_genes']:,}")
    print("-" * 68)
    print("Schema resolution:")
    print(f"  perturbation_col   : {schema['perturbation_col']!r} "
          f"({'OK' if schema['perturbation_col'] == cfg.perturbation_col else 'FALLBACK'})")
    print(f"  control_label_col  : {schema['control_label_col']!r} "
          f"({'OK' if schema['control_label_col'] == cfg.control_label_col else 'FALLBACK'})")
    print(f"  control_label_value: {schema['control_label_value']!r} "
          f"({'OK' if schema['control_label_value'] == cfg.control_label_value else 'FALLBACK'})")
    print(f"  expected-schema match: {schema['schema_matched']}")
    print("-" * 68)
    print(f"Control cells ('{schema['control_label_value']}'): {s['n_control_cells']:,}")
    if s["n_low_quality"] is not None:
        pct = 100 * s["n_low_quality"] / max(1, s["n_cells"])
        print(f"Pre-computed low_quality cells: {s['n_low_quality']:,} ({pct:.1f}%)")
    print(f"Distinct perturbations (non-control): {s['n_perturbations']:,}")
    print("-" * 68)
    print("Top 15 perturbations by cell count:")
    for gene, n in s["perturbation_counts"].head(15).items():
        print(f"  {gene:<20s} {n:>7,d}")
    print("=" * 68)


def main(argv: Optional[list[str]] = None) -> int:
    import argparse
    parser = argparse.ArgumentParser(description="Inspect a Perturb-seq file; "
                                                 "optionally write data/dev_subset.h5ad")
    parser.add_argument("path", help="Path to .h5ad / 10x .mtx dir / .h5")
    parser.add_argument("--no-subset", action="store_true",
                        help="Only inspect; do not write dev_subset.h5ad")
    parser.add_argument("--out", default=None, help="Output path for dev_subset")
    args = parser.parse_args(argv)

    cfg = default_cfg
    adata = load(args.path)
    s = summarize(adata, cfg)
    print_summary(args.path, s, cfg)

    if not (cfg.perturbation_col in adata.obs.columns
            and cfg.control_label_col in adata.obs.columns):
        print("WARNING: expected columns not found by name; used auto-detection.")

    if args.no_subset:
        return 0

    out = args.out or cfg.dev_subset_path
    sub, info = make_dev_subset(adata, cfg)
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    sub.write_h5ad(out)
    print("\ndev_subset written:")
    print(f"  path      : {out}")
    print(f"  cells     : {info['n_total']:,} "
          f"(control={info['n_control_kept']:,}, perturbed={info['n_pert_kept']:,})")
    print(f"  genes     : {sub.n_vars:,}")
    for g in info["top_genes"]:
        print(f"    {g:<20s} {info['per_gene_kept'][g]:>6,d} cells")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
