"""Inspect the public dataset bucket and (optionally) download SMALL supplementary
files, using anonymous S3 via s3fs (the --no-sign-request equivalent).

IMPORTANT — this dataset is genome-scale. Each cell-level file
`D*_*.assigned_guide.h5ad` is ~110-160 GB (one donor x condition, ~3M cells) and
the precomputed DE files are 15-40 GB. We deliberately DO NOT bulk-download these.
The dev workflow instead streams only the ~5k cells it needs directly from the
bucket — see scripts/stream_dev_subset.py.

Usage:
    python scripts/download_data.py                 # list bucket + sizes
    python scripts/download_data.py --get sgrna_library_metadata.suppl_table.csv
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import s3fs

BUCKET = "genome-scale-tcell-perturb-seq"
PREFIX = "marson2025_data/"
OUT_DIR = Path("data")
# Guard: refuse to download anything bigger than this without --force.
BIG_FILE_BYTES = 2 * 1024**3  # 2 GB


def human(n: int) -> str:
    x = float(n)
    for u in ("B", "KB", "MB", "GB", "TB"):
        if x < 1024 or u == "TB":
            return f"{x:,.1f} {u}"
        x /= 1024
    return f"{n} B"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--get", nargs="*", default=[],
                    help="filename(s) under the prefix to download into data/")
    ap.add_argument("--force", action="store_true",
                    help="allow downloading files larger than 2 GB")
    args = ap.parse_args(argv)

    fs = s3fs.S3FileSystem(anon=True)
    entries = fs.ls(f"{BUCKET}/{PREFIX}", detail=True)
    sizes = {Path(e["name"]).name: e["size"] for e in entries if e["type"] == "file"}

    print(f"s3://{BUCKET}/{PREFIX}  ({len(sizes)} files):")
    for name in sorted(sizes):
        flag = "  <-- HUGE, do not download (stream instead)" if sizes[name] > BIG_FILE_BYTES else ""
        print(f"  {human(sizes[name]):>12s}   {name}{flag}")

    if not args.get:
        print("\nNothing downloaded. Cell-level files are streamed, not downloaded "
              "(see scripts/stream_dev_subset.py).")
        return 0

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    for name in args.get:
        if name not in sizes:
            print(f"SKIP {name}: not found in bucket"); continue
        if sizes[name] > BIG_FILE_BYTES and not args.force:
            print(f"REFUSE {name} ({human(sizes[name])}): exceeds 2 GB. "
                  f"Use --force only if you really mean it."); continue
        dest = OUT_DIR / name
        print(f"downloading {name} ({human(sizes[name])}) -> {dest}")
        fs.get_file(f"{BUCKET}/{PREFIX}{name}", str(dest))
    return 0


if __name__ == "__main__":
    sys.exit(main())
