"""Fetch the development Perturb-seq dataset and build data/dev_subset.h5ad.

Dev/demo dataset = Shifrut et al. 2018, genome-wide CRISPR knockouts in primary
human CD4/CD8 T cells (via pertpy). Same domain as the plan's Marson T-cell
screen, but small enough (52k cells) to iterate on. Raw counts + gene symbols;
control cells are labelled "control" in the `perturbation` column, and the
targets include real T-cell regulators (PDCD1, HAVCR2, BTLA, CBLB, DGKA/DGKZ,
RASA2, LCP2, CD5, TCEB2, ...).

Writes:
  data/shifrut_2018.h5ad   full raw dataset (the shipped "example" dataset)
  data/dev_subset.h5ad     control + top-N perturbations, ~cfg.dev_subset_target_cells

Usage:
    python scripts/prepare_dev_data.py
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))


def log(*a):
    print(f"[{time.strftime('%H:%M:%S')}]", *a, flush=True)


def main() -> int:
    import os
    os.environ["PYTHONWARNINGS"] = "ignore"
    import warnings; warnings.simplefilter("ignore")
    import anndata as ad
    import pertpy as pt

    from src.config import cfg
    from src import io as sio

    log("loading shifrut_2018 (pertpy cache)…")
    t = time.time()
    adata = pt.data.shifrut_2018()
    if not isinstance(adata, ad.AnnData):  # ECCITE-style MuData safety net
        adata = adata.mod.get("rna", list(adata.mod.values())[0])
    log(f"  loaded {adata.shape} in {time.time()-t:.0f}s")

    # Use TCR-STIMULATED cells only. This is a proliferation-upon-stimulation
    # screen, so knockout phenotypes (DGKA, CBLB, PDCD1, …) are expressed under
    # stimulation; mixing resting cells dilutes the transcriptional signal.
    stim = [s for s in adata.obs["sample"].unique() if str(s).endswith("_stim")]
    if stim:
        adata = adata[adata.obs["sample"].isin(stim)].copy()
        log(f"  stimulated-only ({stim}): {adata.shape}")

    Path("data").mkdir(exist_ok=True)
    raw_path = "data/shifrut_2018.h5ad"
    adata.write_h5ad(raw_path)
    log(f"saved raw -> {raw_path}")

    s = sio.summarize(adata, cfg)
    sio.print_summary("shifrut_2018 (full)", s, cfg)

    sub, info = sio.make_dev_subset(adata, cfg)
    Path(cfg.dev_subset_path).parent.mkdir(parents=True, exist_ok=True)
    sub.write_h5ad(cfg.dev_subset_path)

    log("dev_subset written:")
    log(f"  path  : {cfg.dev_subset_path}")
    log(f"  cells : {sub.n_obs:,} (control={info['n_control_kept']:,}, "
        f"perturbed={info['n_pert_kept']:,})")
    log(f"  genes : {sub.n_vars:,}")
    for g in info["top_genes"]:
        log(f"    {g:<16s} {info['per_gene_kept'][g]:>6,d} cells")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
