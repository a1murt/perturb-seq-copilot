# Perturb-seq Copilot

Raw single-cell counts from a T-cell Perturb-seq run → a downloadable, annotated
report with QC, per-perturbation differential expression, pathway/TF activity, a
ranked leaderboard of candidate regulators, and a grounded, testable follow-up
experiment for each top hit — no code required.

Built phase-by-phase per [`PLAN.md`](PLAN.md). This README is filled out in
Phase 8; for now it documents setup and the Phase 0 data step.

## Setup

```bash
python -m venv .venv                       # Python 3.11 recommended
./.venv/Scripts/python.exe -m pip install -r requirements.txt   # Windows
# source .venv/bin/activate && pip install -r requirements.txt  # macOS/Linux
cp .env.example .env                        # then add your ANTHROPIC_API_KEY
```

## Data (Phase 0)

Development uses **Shifrut et al. 2018** — genome-wide CRISPR knockouts in
primary human T cells (via `pertpy`, downloads in minutes). Same domain as the
plan's Marson T-cell screen, small enough to iterate on (52k cells), with real
T-cell regulators as perturbations (PDCD1, HAVCR2, BTLA, CBLB, DGKA, RASA2, …)
and non-targeting controls.

```bash
python scripts/prepare_dev_data.py          # -> data/shifrut_2018.h5ad + data/dev_subset.h5ad
python -m src.io data/dev_subset.h5ad --no-subset   # inspect the dev subset
```

`dev_subset.h5ad` keeps the control group + the 8 most-populous perturbations
(~7k cells) so DE/enrichment have signal during development.

### The plan's Marson VCP dataset (supported, not used for dev)

The PLAN targets a 133 GB genome-scale CD4+ T-cell Perturb-seq dataset in a
public S3 bucket. It works as an **upload / demo target**, but its per-cell
files are 110–160 GB each with a remote-read-hostile HDF5 layout, so it is not
used for the dev loop. `scripts/download_data.py` lists the bucket;
`scripts/stream_dev_subset.py` can stream a small cell subset directly from it
(slow — see the script's header for why).
