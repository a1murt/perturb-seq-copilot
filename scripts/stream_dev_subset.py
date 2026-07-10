"""Build data/dev_subset.h5ad by reading ONLY the cells we keep out of the
133 GB / 3.07M-cell remote cell-level file — never downloading the full matrix.

Why it is done this way (learned from probing the actual file over S3):
  * X is CSR with data/indices ~47/95 GB, chunked and NON-contiguous, and every
    h5py chunk-index API (get_chunk_info / chunk_iter) HANGS over S3. A single
    h5py handle also serialises reads behind a global lock, so scattered per-row
    reads run at seconds-per-row. => we must fan the reads across processes.
  * On Windows, ProcessPoolExecutor deadlocks here (it clashes with the s3fs
    asyncio loop already running in the parent). So we use INDEPENDENT worker
    SUBPROCESSES (this same script in --worker mode), which share no state.

Result is cached on disk; this ~10-15 min build runs once.

Usage:
    python scripts/stream_dev_subset.py                       # 2500 cells, 14 workers
    python scripts/stream_dev_subset.py --target 3000 --workers 12
"""
from __future__ import annotations

import argparse
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

BUCKET = "genome-scale-tcell-perturb-seq"
PREFIX = "marson2025_data/"
DEFAULT_CELL_FILE = "D1_Rest.assigned_guide.h5ad"
OBS_COLUMNS = ["guide_type", "perturbed_gene_name", "low_quality"]

REPO = Path(__file__).resolve().parents[1]
SCRATCH = REPO / "data" / "_stream_tmp"


def log(*a):
    print(f"[{time.strftime('%H:%M:%S')}]", *a, flush=True)


# --------------------------------------------------------------------------- #
# Worker mode: read the CSR rows for one shard of cell indices, write an .npz.
# Runs as its own OS process with its own s3fs/h5py handle.
# --------------------------------------------------------------------------- #
def worker_main(key: str, shard_npy: str, out_npz: str) -> int:
    import os
    os.environ["PYTHONWARNINGS"] = "ignore"
    import warnings; warnings.simplefilter("ignore")
    import numpy as np
    import s3fs, h5py

    tag = Path(out_npz).stem
    rows = np.load(shard_npy)

    def open_handles():
        fs = s3fs.S3FileSystem(anon=True)
        store = fs.open(f"{BUCKET}/{key}", "rb", block_size=2 * 1024 * 1024)
        h = h5py.File(store, "r")
        return [h, h["X/indptr"], h["X/data"], h["X/indices"]]

    st = open_handles()  # [h, ip, dd, ii]

    def read_row(r):
        for attempt in range(6):
            try:
                ab = st[1][int(r):int(r) + 2]
                a, b = int(ab[0]), int(ab[1])
                d = np.asarray(st[2][a:b], dtype=np.float32)
                idx = np.asarray(st[3][a:b], dtype=np.int64).astype(np.int32)
                return d, idx, b - a
            except Exception as e:  # transient DNS/connection blip -> reopen + retry
                print(f"[worker {tag}] retry row {r} attempt {attempt}: {type(e).__name__}", flush=True)
                time.sleep(2 * (attempt + 1))
                try:
                    st[:] = open_handles()
                except Exception:
                    pass
        raise RuntimeError(f"row {r} failed after retries")

    dparts, iparts, lens = [], [], []
    t = time.time()
    for n, r in enumerate(rows):
        d, idx, L = read_row(r)
        dparts.append(d); iparts.append(idx); lens.append(L)
        if n and n % 25 == 0:
            print(f"[worker {tag}] {n}/{len(rows)} rows {time.time()-t:.0f}s", flush=True)
    data = np.concatenate(dparts) if dparts else np.empty(0, np.float32)
    idx = np.concatenate(iparts) if iparts else np.empty(0, np.int32)
    np.savez(out_npz, data=data, indices=idx, lens=np.asarray(lens, np.int64))
    print(f"[worker {tag}] DONE {len(rows)} rows {time.time()-t:.0f}s", flush=True)
    return 0


# --------------------------------------------------------------------------- #
# Orchestrator
# --------------------------------------------------------------------------- #
def read_obs_and_meta(key):
    import s3fs, h5py, pandas as pd
    from anndata.io import read_elem
    fs = s3fs.S3FileSystem(anon=True)
    store = fs.open(f"{BUCKET}/{key}", "rb", block_size=8 * 1024 * 1024)
    h = h5py.File(store, "r")
    n_cells, n_genes = (int(x) for x in h["X"].attrs["shape"])
    var = read_elem(h["var"])
    obs = {}
    for col in OBS_COLUMNS:
        if col in h["obs"]:
            t = time.time()
            obs[col] = pd.Series(np.asarray(read_elem(h["obs"][col])))
            log(f"  obs/{col} read in {time.time()-t:.0f}s")
    obs = pd.DataFrame(obs)
    obs.index = obs.index.astype(str)
    return n_cells, n_genes, obs, var


def run_workers(key, shards, target_dir) -> list[Path]:
    procs, outs, logs = [], [], []
    for i, sh in enumerate(shards):
        shard_npy = target_dir / f"shard_{i:02d}.npy"
        np.save(shard_npy, sh)
        out_npz = target_dir / f"shard_{i:02d}.npz"
        logf = open(target_dir / f"shard_{i:02d}.log", "w")
        p = subprocess.Popen(
            [sys.executable, str(Path(__file__).resolve()), "--worker",
             "--key", key, "--shard", str(shard_npy), "--worker-out", str(out_npz)],
            stdout=logf, stderr=subprocess.STDOUT)
        procs.append(p); outs.append(out_npz); logs.append(logf)
    log(f"launched {len(procs)} worker subprocesses")

    t = time.time()
    remaining = set(range(len(procs)))
    while remaining:
        time.sleep(5)
        for i in list(remaining):
            rc = procs[i].poll()
            if rc is not None:
                remaining.discard(i)
                if rc != 0:
                    for lf in logs: lf.close()
                    tail = (target_dir / f"shard_{i:02d}.log").read_text()[-500:]
                    raise RuntimeError(f"worker {i} failed rc={rc}:\n{tail}")
        done = len(procs) - len(remaining)
        log(f"  workers done {done}/{len(procs)}  [{time.time()-t:.0f}s]")
    for lf in logs: lf.close()
    return outs


def orchestrate(args) -> int:
    sys.path.insert(0, str(REPO))
    from src.config import cfg as default_cfg
    from src import io as sio
    import anndata as ad
    import scipy.sparse as sp

    cfg = default_cfg.with_(dev_subset_target_cells=args.target)
    out = args.out or cfg.dev_subset_path
    SCRATCH.mkdir(parents=True, exist_ok=True)

    t0 = time.time()
    log(f"Reading obs + metadata from s3://{BUCKET}/{args.key} (anonymous)…")
    n_cells, n_genes, obs, var = read_obs_and_meta(args.key)
    log(f"remote matrix: {n_cells:,} cells x {n_genes:,} genes")

    s = sio.summarize_obs(obs, n_cells, n_genes, cfg)
    sio.print_summary(f"s3://{BUCKET}/{args.key}", s, cfg)

    keep_idx, info, schema = sio.select_dev_subset_indices(obs, cfg)
    log(f"selected {len(keep_idx):,} cells (control={info['n_control_kept']:,}, "
        f"perturbed={info['n_pert_kept']:,}) across {len(info['top_genes'])} perturbations")

    n_workers = max(1, min(args.workers, len(keep_idx)))
    shards = [sh for sh in np.array_split(keep_idx, n_workers) if len(sh)]
    log(f"reading {len(keep_idx):,} rows across {len(shards)} subprocess workers "
        f"(~{len(keep_idx)//len(shards)} rows each)…")
    outs = run_workers(args.key, shards, SCRATCH)

    data_parts, idx_parts, len_parts = [], [], []
    for npz in outs:
        z = np.load(npz)
        data_parts.append(z["data"]); idx_parts.append(z["indices"]); len_parts.append(z["lens"])
    data = np.concatenate(data_parts)
    indices = np.concatenate(idx_parts)
    lengths = np.concatenate(len_parts)
    new_indptr = np.zeros(len(keep_idx) + 1, dtype=np.int64)
    np.cumsum(lengths, out=new_indptr[1:])

    if len(indices):
        assert indices.min() >= 0 and indices.max() < n_genes, "gene index out of range"
    for k in range(len(keep_idx)):
        seg = indices[new_indptr[k]:new_indptr[k + 1]]
        if seg.size and np.any(np.diff(seg) <= 0):
            raise AssertionError(f"row {k} indices not strictly increasing")
    log("row validation passed (indices in range + sorted)")

    X = sp.csr_matrix((data, indices, new_indptr), shape=(len(keep_idx), n_genes))
    X.eliminate_zeros()
    sub = ad.AnnData(X=X, obs=obs.iloc[keep_idx].copy(), var=var)
    sub.uns["dev_subset_provenance"] = {
        "source_key": args.key, "source_cells": n_cells,
        "target_cells": cfg.dev_subset_target_cells,
        "top_genes": list(info["top_genes"]),
        "built_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    }
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    sub.write_h5ad(out)

    log("dev_subset written:")
    log(f"  path  : {out}")
    log(f"  shape : {sub.n_obs:,} cells x {sub.n_vars:,} genes, nnz={X.nnz:,}, "
        f"density={X.nnz/(sub.n_obs*sub.n_vars):.4f}")
    log(f"  control={info['n_control_kept']:,}  perturbed={info['n_pert_kept']:,}")
    for g in info["top_genes"]:
        log(f"    {g:<20s} {info['per_gene_kept'][g]:>6,d} cells")
    log(f"Total wall time: {time.time()-t0:.0f}s")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--worker", action="store_true", help="internal: read one shard")
    ap.add_argument("--shard", default=None)
    ap.add_argument("--worker-out", default=None)
    ap.add_argument("--key", default=PREFIX + DEFAULT_CELL_FILE)
    ap.add_argument("--out", default=None)
    ap.add_argument("--target", type=int, default=2500)
    ap.add_argument("--workers", type=int, default=14)
    args = ap.parse_args(argv)

    if args.worker:
        return worker_main(args.key, args.shard, args.worker_out)
    return orchestrate(args)


if __name__ == "__main__":
    sys.exit(main())
