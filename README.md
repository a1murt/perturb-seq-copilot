# Perturb-seq Copilot

Raw single-cell counts from a T-cell Perturb-seq run → a downloadable, annotated
report with QC, per-perturbation differential expression, pathway/TF activity, a
ranked leaderboard of candidate regulators, and a grounded, testable follow-up
experiment for each top hit — no code required.

**Pipeline:** upload → `io` (load + schema detect) → `qc` → `preprocess` →
`de` (donor-aware pseudobulk vs control; cell-level Wilcoxon is exploratory
only) → `enrich` (gseapy + decoupler TF/pathway activity) →
`rank` (pertpy E-distance + composite score) → `interpret` (grounded Claude) →
`report` (self-contained HTML) / `app.py` (Streamlit). See `src/pipeline.py`.

## Analysis rules

The analysis is specified by fifteen rules for single-cell CRISPR screens.
Code comments refer to them as "rule N".

1. Use the terms **CRISPRi perturbation** and **transcriptional knockdown**, not knockout, unless the uploaded experiment is explicitly a knockout design.
2. The application accepts processed count matrices, not FASTQ reads. Do not call them raw sequencing data.
3. Primary inferential differential expression must be donor- or replicate-aware pseudobulk. Do not treat cells as independent biological replicates.
4. Cell-level Wilcoxon is allowed only as exploratory visualization and must be labeled exploratory.
5. If donor, sample, or replicate metadata are absent, do not report confirmatory p-values or definitive candidate regulators. Label the run exploratory.
6. Analyze Rest, Stim8hr, and Stim48hr separately. Never merge them into one biological ranking.
7. Use one donor and one condition only for development and smoke tests, never for final biological validation.
8. Assess knockdown primarily from target-gene expression and guide-level quality metrics. TF or pathway activity is supporting evidence only.
9. Do not automatically delete weak-response cells as “escapers.” Use study-provided guide metrics first; Mixscale may be added as a supportive continuous analysis.
10. Run enrichment separately for up- and downregulated genes, use the tested-gene universe for over-representation analysis, and add preranked GSEA on the full statistic.
11. Use E-distance as an effect-size feature. Apply permutation testing only to a shortlisted eligible set with enough permutations for the intended multiple-testing threshold.
12. Call the first ranking **High-impact perturbations**. Promote an item to **Candidate regulator** only after quality, reproducibility, on-target, and nonspecific-stress gates pass.
13. Do not use the number of significant DE genes as a dominant ranking feature; it is strongly affected by sample size and thresholds.
14. Call `GWCD4i.DE_stats.h5ad` the **study-provided reference differential-expression results**, not ground truth. Align FDR and effect-size thresholds before comparisons.
15. Every report must state: **For research use only. Not intended for diagnosis, treatment decisions, patient management, or clinical interpretation. AI-generated hypotheses require independent experimental validation.**

Notes:

- A run is confirmatory only with at least three donors
  (`min_donors_for_confirmatory` in `src/config.py`); otherwise it is
  exploratory (rule 5).
- Rules 6 and 14 refer to the Marson genome-scale screen (Rest / Stim8hr /
  Stim48hr, study-provided reference DE) and do not apply to the Shifrut example.
- Enrichment runs separately for up- and downregulated genes (Enrichr, default
  background). The tested-gene universe and preranked GSEA on the full statistic
  (rule 10) are not yet added.
- E-distance (rule 11) does not model donor structure.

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
`exploratory` mode and nothing is promoted to `candidate-regulator` (rules 5
and 12).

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
