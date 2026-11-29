# Perturb-seq Copilot

Raw single-cell counts from a T-cell Perturb-seq run → a downloadable, annotated
report with QC, per-perturbation differential expression, pathway/TF activity, a
ranked leaderboard of candidate regulators, and a grounded, testable follow-up
experiment for each top hit — no code required.

Built phase-by-phase per [`PLAN.md`](PLAN.md).

**Pipeline:** upload → `io` (load + schema detect) → `qc` → `preprocess` →
`de` (donor-aware pseudobulk vs control; cell-level Wilcoxon is exploratory
only) → `enrich` (gseapy + decoupler TF/pathway activity) →
`rank` (pertpy E-distance + composite score) → `interpret` (grounded Claude) →
`report` (self-contained HTML) / `app.py` (Streamlit). See `src/pipeline.py`.

## Setup

```bash
python -m venv .venv                       # Python 3.11 recommended
./.venv/Scripts/python.exe -m pip install -r requirements.txt   # Windows
# source .venv/bin/activate && pip install -r requirements.txt  # macOS/Linux
cp .env.example .env                        # then add your ANTHROPIC_API_KEY
```

## Data (Phase 0)

Development uses **Shifrut et al. 2018** — the single-cell arm of their CRISPR
knockout screen in primary human T cells: a targeted guide panel, not a
genome-wide library (via `pertpy`, downloads in minutes). Same domain as the
plan's Marson T-cell screen, small enough to iterate on (52k cells, two
donors), with real T-cell regulators as perturbations (PDCD1, HAVCR2, BTLA,
CBLB, DGKA, RASA2, …) and non-targeting controls.

```bash
python scripts/prepare_dev_data.py          # -> data/shifrut_2018.h5ad + data/dev_subset.h5ad
python -m src.io data/dev_subset.h5ad --no-subset   # inspect the dev subset
```

`dev_subset.h5ad` keeps the control group + the 8 most-populous perturbations
(~7k cells) so DE/enrichment have signal during development. With two donors,
below the three needed for a confirmatory run, the example runs in
`exploratory` mode and nothing is promoted to `candidate-regulator` (see
[`BUILD_LOG.md`](BUILD_LOG.md)).

### The plan's Marson VCP dataset (supported, not used for dev)

The PLAN targets a 133 GB genome-scale CD4+ T-cell Perturb-seq dataset in a
public S3 bucket. It works as an **upload / demo target**, but its per-cell
files are 110–160 GB each with a remote-read-hostile HDF5 layout, so it is not
used for the dev loop. `scripts/download_data.py` lists the bucket;
`scripts/stream_dev_subset.py` can stream a small cell subset directly from it
(slow — see the script's header for why).

## Run locally

```bash
python scripts/run_pipeline.py --fresh          # CLI: prints the analysis gates
./.venv/Scripts/python.exe -m streamlit run app.py     # the no-code web UI
python -m pytest tests/test_smoke.py -q         # smoke test
```

The app opens at http://localhost:8501 — upload an `.h5ad` or click **Try the
example**, adjust the auto-detected config, **Run**, and **Download** the report.

## Deploy (Docker)

One command brings up the app on a server. Runtime needs outbound internet
(Enrichr, OmniPath, and the Anthropic API); allow ~4 GB RAM for a pipeline run.

```bash
cp .env.example .env          # add ANTHROPIC_API_KEY=sk-ant-...   (optional but recommended)
docker compose up -d --build  # builds the image and starts the app on :8501
docker compose logs -f        # watch startup
```

Then browse to `http://<server>:8501`. Put it behind a reverse proxy (nginx/
Caddy) with TLS for anything public.

- **Reproducible builds:** the image installs from `requirements.lock.txt` (the
  exact tested versions). `requirements.txt` is the human-readable, looser spec.
- **API key:** provided via the environment / `.env` — never baked into the
  image. Without it, interpretation runs in a labelled offline-stub mode; the
  rest of the pipeline is unaffected.
- **Example dataset:** `data/dev_subset.h5ad` (~39 MB) is bundled so **Try the
  example** works out of the box; larger data is gitignored and not shipped.
- **Config:** server settings live in `.streamlit/config.toml` (headless,
  `0.0.0.0:8501`, 1 GB max upload).

### Without Docker (systemd)

```ini
# /etc/systemd/system/perturb-copilot.service
[Service]
WorkingDirectory=/opt/perturb-copilot
Environment=ANTHROPIC_API_KEY=sk-ant-...
ExecStart=/opt/perturb-copilot/.venv/bin/streamlit run app.py \
  --server.port=8501 --server.address=0.0.0.0 --server.headless=true
Restart=always
[Install]
WantedBy=multi-user.target
```
(Provision the venv with `pip install -r requirements.lock.txt` first.)
