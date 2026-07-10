# Perturb-seq Copilot — Build Plan for Claude Code

> **How to use this doc:** Save it as `CLAUDE.md` (or `PLAN.md`) at the repo root. Work **one phase at a time, in order**. Each phase has an **Acceptance gate** — do not advance until it passes. Commit after every phase. Iterate on the `dev_subset` (Phase 0), not the full dataset, until Phase 7.

---

## 0. North star (what we demo)

> **Human checkpoints — read this first.** This plan is designed to be run mostly autonomously. One thing genuinely cannot be done by an agent alone:
> 1. **`ANTHROPIC_API_KEY`** (Phase 1 onward) — ask the human to supply this in `.env`; never fabricate or reuse a key from elsewhere.
>
> Dataset access does **not** require an account: the processed data lives in a public, anonymous S3 bucket (`s3://genome-scale-tcell-perturb-seq/marson2025_data/`, via `aws s3 ... --no-sign-request`) — no VCP registration, login, or region access is needed, regardless of what the VCP *website* shows. Ignore any "Registration Not Yet Available in Your Region" prompt on the site; it doesn't block the actual data.
>
> For everything else — library versions, exact CLI flag names, code structure, bug fixes, ambiguous data columns — proceed autonomously and note assumptions in commit messages rather than stopping. If a download command looks like it's about to pull far more than intended, pause and confirm before proceeding.


A wet-lab immunologist uploads raw single-cell counts from a T-cell Perturb-seq run and, in one sitting and without writing code, gets a downloadable annotated report containing:

1. Quality-control summary (what was kept/dropped and why).
2. Differential expression for every perturbation vs. non-targeting control.
3. Pathway enrichment + transcription-factor activity per perturbation.
4. A **ranked leaderboard of candidate regulators** (the headline result).
5. For each top regulator: a plain-English biological interpretation **and a specific, testable follow-up experiment**, grounded in that run's own numbers.

**Win condition for the demo:** raw data → ranked hypotheses in <5 minutes, live.

---

## 1. Architecture

```
Upload (h5ad / 10x mtx / h5)
      │
      ▼
[io]  load + auto-detect perturbation column & control label
      │
      ▼
[qc]  QC metrics → filter cells/genes → doublets → figures
      │
      ▼
[preprocess]  normalize → log1p → HVG → PCA → neighbors → UMAP → Leiden
      │
      ▼
[perturb]  (optional) mixscape: keep truly-perturbed cells, drop "escapers"
      │
      ▼
[de]  per-perturbation DE vs non-targeting control  ──►  DE tables
      │
      ▼
[enrich]  gseapy pathway enrichment  +  decoupler TF/pathway activity
      │
      ▼
[rank]  candidate-regulator scoring (E-distance + coherence + immune relevance)
      │
      ▼
[interpret]  Claude turns top-N results into grounded summaries + hypotheses
      │
      ▼
[report]  Jinja2 → self-contained HTML  ◄──  [app.py] Streamlit UI wraps it all
```

**Stack (all AnnData-native so the stages compose):**

| Concern | Library | Why |
|---|---|---|
| Core single-cell | `scanpy` / `anndata` | Standard QC, normalization, DE |
| Perturb-seq specifics | `pertpy` | `mixscape` (perturbation efficiency), **E-distance** (effect-size ranking + permutation test) |
| Enrichment | `gseapy` | Enrichr/GSEA vs MSigDB Hallmark, Reactome, GO, **C7 immunologic** |
| TF / pathway activity | `decoupler` | CollecTRI TF regulons + PROGENy pathways → drives "candidate regulator" signal |
| Doublets | `scanpy` (`sc.pp.scrublet`) | QC |
| Interpretation | `anthropic` SDK (the Claude "science" reasoning layer) | Grounded summaries + hypotheses |
| UI | `streamlit` | Fastest no-code front end for a hackathon |
| Report | `jinja2` + matplotlib figs | Self-contained downloadable HTML |

> **Note on "Claude Science":** treat it as the Claude-powered interpretation layer via the Anthropic Messages API, isolated in `src/interpret.py`. If it refers to a specific product/endpoint you have access to, swap it in behind the same function interface — nothing else changes. Pull `ANTHROPIC_API_KEY` from `.env`, never hardcode. For model IDs, check current docs (docs.claude.com) rather than assuming; use a strong reasoning-class model for interpretation.

---

## 2. Repo structure

```
perturb-copilot/
├── README.md
├── CLAUDE.md                 # this plan
├── requirements.txt
├── .env.example              # ANTHROPIC_API_KEY=
├── app.py                    # Streamlit entry point
├── src/
│   ├── config.py             # thresholds, DB choices, model config (single source of truth)
│   ├── io.py                 # load; auto-detect perturbation col + control label
│   ├── qc.py                 # QC metrics + filtering + figures
│   ├── preprocess.py         # normalize/HVG/PCA/UMAP/Leiden
│   ├── perturb.py            # mixscape + perturbation grouping helpers
│   ├── de.py                 # per-perturbation differential expression
│   ├── enrich.py             # gseapy enrichment + decoupler activity
│   ├── rank.py               # candidate-regulator scoring
│   ├── interpret.py          # Claude interpretation layer (grounded)
│   ├── report.py             # assemble HTML report
│   └── pipeline.py           # orchestrates end-to-end; returns a results object
├── prompts/
│   ├── experiment_overview.txt
│   └── regulator_summary.txt
├── templates/
│   └── report.html.j2
├── data/                     # gitignored inputs (+ dev_subset.h5ad)
├── outputs/                  # generated reports/figures
└── tests/
    └── test_smoke.py
```

Keep every stage as a **pure function** `stage(adata, cfg) -> adata_or_results`. `pipeline.py` chains them. This lets the UI, tests, and demo all reuse the same code and makes each phase independently verifiable.

---

## 3. Phased build plan

> Ordering principle: **get a thin end-to-end thread working first (Phase 1)** — including one real Claude call — then deepen each stage. Demos win hackathons; completeness is secondary.

### Phase 0 — Scaffold, dataset download, & fast-iteration subset
- Create repo, `requirements.txt`, `.env.example`, `src/config.py`, `src/io.py`.

**Dataset:** [Genome-scale Perturb-seq in primary human CD4+ T cells](https://virtualcellmodels.cziscience.com/dataset/genome-scale-tcell-perturb-seq) (Zhu, Dann, et al., bioRxiv 2025; [GitHub repo](https://github.com/emdann/GWT_perturbseq_analysis_2025)). 22M cells, 4 donors (D1–D4) x 3 conditions (Rest, Stim8hr, Stim48hr).

**No account or registration needed.** The VCP *website* shows a region-gated sign-up wall — ignore it entirely. The processed data is served from a **public, anonymous S3 bucket**, documented in the paper's GitHub repo:
```
aws s3 ls --no-sign-request s3://genome-scale-tcell-perturb-seq/marson2025_data/
```
`--no-sign-request` means no AWS credentials, no login, nothing to provision — just the AWS CLI installed.

**Exact file schema (confirmed from the repo's `data_sharing_readme.md` — hardcode these, no auto-detection needed for this dataset):**

| File | Contents | Key columns |
|---|---|---|
| `D*_*.assigned_guide.h5ad` (cell-level, one per donor x condition, 12 total) | Raw-ish per-cell counts | `.obs`: `perturbed_gene_name` (perturbation column), `guide_type` (control label = `"non-targeting"`), `low_quality` (bool, pre-computed QC flag), `pct_counts_mt`, `n_genes_by_counts`, `total_counts`, `guide_id`, `top_guide_UMI_counts` |
| `GWCD4i.pseudobulk_merged.h5ad` | Pseudobulk per guide x donor x condition | `.obs`: `perturbed_gene_name`, `guide_type`, `keep_for_DE` (bool), `n_cells` |
| `GWCD4i.DE_stats.h5ad` | Precomputed ground-truth DE (DESeq2) | `.obs`: `target_contrast_gene_name`, `culture_condition`, `n_up_genes`/`n_down_genes`/`n_total_de_genes`, `ontarget_effect_size`, `ontarget_significant`. `.layers`: `log_fc`, `p_value`, `adj_p_value`, `zscore` |
| `sample_metadata.suppl_table.csv`, `QC_summaries_per_sample_lane.csv`, `guide_kd_efficiency.suppl_table.csv`, etc. | Supplementary tables | See repo readme for full column list |

Set these directly in `cfg` (`PERTURBATION_COL = "perturbed_gene_name"`, `CONTROL_LABEL_COL = "guide_type"`, `CONTROL_LABEL_VALUE = "non-targeting"`, `LOW_QUALITY_COL = "low_quality"`) — keep generic auto-detection only as a fallback path for arbitrary user-uploaded files in the shipped UI, not for this dataset.

**`scripts/download_data.py`:**

```python
"""
Downloads exactly ONE cell-level file (one donor + one condition) plus the
precomputed DE_stats file used for pipeline validation, from the public,
anonymous S3 bucket documented at:
https://github.com/emdann/GWT_perturbseq_analysis_2025

Deliberately does NOT bulk-download the full 22M-cell dataset (12 cell-level
files) — unnecessary for a hackathon build and will blow the time budget.
"""
import subprocess, sys, shutil, os

BUCKET_PREFIX = "s3://genome-scale-tcell-perturb-seq/marson2025_data/"
TARGET_CELL_FILE = "D1_Rest.assigned_guide.h5ad"   # one donor, resting condition
TARGET_DE_FILE = "GWCD4i.DE_stats.h5ad"            # precomputed ground-truth DE
OUT_DIR = "data/"

def check_cli():
    if shutil.which("aws") is None:
        sys.exit("AWS CLI not found. Install it: https://aws.amazon.com/cli/")

def run(cmd):
    print(f"$ {' '.join(cmd)}")
    subprocess.run(cmd, check=True)

def main():
    check_cli()
    os.makedirs(OUT_DIR, exist_ok=True)

    # 1. Sanity-check the bucket listing first — confirms the prefix and
    #    filenames are still correct before spending time/bandwidth.
    run(["aws", "s3", "ls", "--no-sign-request", BUCKET_PREFIX])

    # 2. Pull exactly the two files needed. No credentials required.
    run([
        "aws", "s3", "cp", "--no-sign-request",
        f"{BUCKET_PREFIX}{TARGET_CELL_FILE}", OUT_DIR,
    ])
    run([
        "aws", "s3", "cp", "--no-sign-request",
        f"{BUCKET_PREFIX}{TARGET_DE_FILE}", OUT_DIR,
    ])

    print(f"Done. Expect {OUT_DIR}{TARGET_CELL_FILE} and {OUT_DIR}{TARGET_DE_FILE}.")
    print("If step 1's listing showed unexpected structure, stop and re-check")
    print("the prefix/filenames against the repo's data_sharing_readme.md")
    print("before assuming these paths are still correct.")

if __name__ == "__main__":
    main()
```

- **Acceptance gate:** `python scripts/download_data.py` completes and `data/` contains only the two intended files. Then `python -m src.io data/D1_Rest.assigned_guide.h5ad` prints n_cells × n_genes, confirms `perturbed_gene_name`/`guide_type` exist as expected, per-perturbation cell counts, and writes `dev_subset.h5ad`.

- `io.load(path)` handles `.h5ad`, 10x `.mtx` dir, and `.h5`.
- Write `data/dev_subset.h5ad`: subsample to ~5–8k cells but **keep the control group + the ~8 perturbations with the most cells** (so DE/enrichment actually have signal during dev).

### Phase 1 — Vertical slice (⭐ most important milestone)
Build the thinnest possible full path on `dev_subset`:
- Minimal QC (drop cells with too few genes / high mito, drop rare genes).
- `normalize_total(1e4)` → `log1p`.
- DE for **one** perturbation vs. control (`sc.tl.rank_genes_groups`, Wilcoxon).
- **One** enrichment call on that DE list (`gseapy.enrichr`, Hallmark).
- **One** real Claude call in `interpret.py` producing a grounded paragraph + one testable hypothesis from those results.
- Render to console and a bare Streamlit page.
- **Acceptance gate:** end-to-end runs on `dev_subset` and prints a coherent, data-grounded summary for one perturbation. **This de-risks the Claude integration and the whole flow before you invest in depth.**

### Phase 2 — Robust QC + preprocessing
- `sc.pp.calculate_qc_metrics`; detect mito prefix (`MT-` human / `mt-` mouse) by species/var_names.
- Filter: `min_genes`, `max_genes` (upper bound as doublet proxy), `pct_counts_mt` threshold, `min_cells` per gene — all in `cfg` with sensible defaults.
- Doublets via `sc.pp.scrublet`.
- HVG (`highly_variable_genes`), scale, PCA, neighbors, UMAP, Leiden — for a cell-state/QC figure.
- Save before/after counts + violin/scatter/UMAP figures to `outputs/figures/`.
- **Acceptance gate:** QC section reports cells in→out, per-filter drop counts, and saves figures.

### Phase 3 — DE across all perturbations
- For each perturbation with ≥ `min_cells_per_pert` (default 30–50) cells, run DE vs. the control group. Prefer one-vs-reference (`reference=<control label>`, Wilcoxon, `tie_correct=True`).
- Store per-perturbation: ranked gene table (name, log2FC, pval, padj), n_cells, n_DE (|log2FC|≥1 & padj<0.05), volcano-ready arrays.
- Mark perturbations below the cell threshold as **"underpowered"** (carry through, don't crash).
- Aggregate multiple guides targeting the same gene to the **gene** level (analysis unit = target gene); drop cells with ambiguous/multiplet guide calls.
- **Acceptance gate:** a DE result exists for every eligible perturbation; summary table lists target, n_cells, n_DE, status.

### Phase 4 — Enrichment + activity inference
- **Enrichment (`gseapy`):** per perturbation, run the up- and down-gene lists against **MSigDB Hallmark, Reactome, GO Biological Process, and C7 immunologic signatures**. Store top terms with adjusted p and overlap.
- **TF activity (`decoupler` + CollecTRI):** infer per-perturbation TF activity shifts vs. control. If the perturbed gene is itself a TF, a drop in its own regulon activity is a **QC signal that the knockout worked**.
- **Pathway activity (`decoupler` + PROGENy):** per-perturbation pathway activity scores (e.g., TNFa/NFkB, JAK-STAT).
- **Acceptance gate:** enrichment tables + a TF-activity matrix + a pathway-activity matrix, all keyed by perturbation.

### Phase 5 — Candidate-regulator ranking (intellectual core)
Rank perturbed genes by how strongly and coherently they reshape T-cell state.
- **Effect size:** `pertpy` **E-distance** from each perturbation to the control, with the permutation **E-test** for significance (q-value). This is the primary signal.
- Assemble a per-perturbation feature row: `e_distance`, `e_test_q`, `n_DE`, `max_pathway_enrichment_score`, `immune_signature_overlap` (fraction of top DE genes in Hallmark inflammatory/IFN + C7), `top_TF_activity_shift`.
- **Composite score (starting heuristic, tune it):**
  `score = z(e_distance) + z(n_DE) + z(max_enrichment) + z(immune_overlap)`, **gated** on `e_test_q < 0.05`. Present the individual columns too — reviewers trust a transparent multi-criteria table over a black-box number.
- Select **top-N** (default 5–8) for deep interpretation.
- **Acceptance gate:** a sortable leaderboard (target gene + all signal columns + composite rank), plus the chosen top-N.

### Phase 6 — Interpretation layer (deepen)
- `interpret.py` sends Claude **only computed facts** per regulator: target gene, top up/down DE genes with log2FC + padj, top enriched pathways with scores, notable TF/pathway activity shifts, E-distance rank. No raw matrices.
- Two prompt templates in `prompts/`:
  - `experiment_overview.txt` → run-level summary (what this screen seems to be about, overall QC health, headline regulators).
  - `regulator_summary.txt` → per-regulator JSON: `takeaway` (1 line), `what_the_data_shows` (grounded in the DE/pathways), `plausible_mechanism` (clearly labeled as interpretation), `testable_experiment` (specific: readout, comparison, expected result).
- **Anti-hallucination rules baked into the prompts:** reference only genes/pathways in the provided payload; separate "the data shows" from "known biology suggests"; state uncertainty; invent no citations; frame everything as a hypothesis to verify at the bench.
- Request **strict JSON** output and parse defensively (strip code fences, `try/except`). **Cache** responses keyed by a hash of the payload so re-runs and demos don't re-bill or re-wait. Only call Claude for the top-N, never all perturbations.
- **Acceptance gate:** valid JSON for the overview + each top-N regulator, with every gene/pathway reference traceable back to the input payload.

### Phase 7 — Report + no-code UI
- `report.py` + `templates/report.html.j2` → one **self-contained HTML** file (inline base64 figures) with: exec summary, QC section, regulator leaderboard, per-regulator cards (volcano/table + pathways + TF activity + Claude interpretation + testable experiment), and an honest **Methods & Limitations** appendix.
- `app.py` (Streamlit): upload → config panel (perturbation column, control label, QC thresholds — all pre-filled from auto-detection) → **Run** with a progress indicator → results tabs → **Download report** button. Ship a preloaded demo dataset behind a "Try the example" button.
- **Acceptance gate:** a non-coder can upload, run, and download an annotated report end-to-end in the browser.

### Phase 8 — Polish, guardrails, demo
- Empty/error states, input validation, graceful handling of missing control group or zero eligible perturbations.
- Preloaded demo data + cached Claude responses so the live demo is instant and offline-safe.
- README with one-command setup; `tests/test_smoke.py` runs the pipeline on `dev_subset`.
- **Acceptance gate:** the 3-minute demo (below) runs cleanly start to finish, twice in a row.

---

## 4. Known gotchas (address proactively — these are where hackathon builds break)

- **Don't assume `.obs` column names or the control label.** Auto-detect + override. This is the #1 cause of a pipeline that works on the demo file and dies on the judges' file.
- **Single-cell DE p-values are inflated** (pseudoreplication — each cell treated as independent). Ship Wilcoxon for the MVP but **say so honestly** in the Methods appendix. Pseudobulk (`decoupler.get_pseudobulk` + `pydeseq2`) is the rigorous path — list it as a stretch, not a blocker.
- **Underpowered perturbations:** enforce `min_cells_per_pert`; label rather than crash.
- **Multiple guides / multiplets:** analysis unit = target gene; drop ambiguous cells early.
- **Gene ID format:** enrichment tools want **symbols**. Check `var_names`; map from Ensembl if needed.
- **Mito prefix / species:** `MT-` vs `mt-`. Detect, don't hardcode.
- **API cost & latency:** top-N only, cache aggressively, batch where possible. Never one call per perturbation across the whole screen.
- **mixscape / E-distance can be slow:** make mixscape optional (flag in `cfg`); subsample for the live demo.
- **Reproducibility:** set seeds, pin versions in `requirements.txt`, persist intermediate AnnData so you don't recompute QC every run.
- **Verify library call signatures against the installed versions** (`pertpy`, `decoupler`, `gseapy` all evolve) — introspect rather than trusting remembered syntax.
- **The `--no-sign-request` flag is what makes S3 access anonymous.** If a download command silently starts prompting for AWS credentials, something's wrong (check for a typo dropping that flag) — it should never be needed for this bucket. Always run the `aws s3 ls` sanity check before `cp`, and never widen the prefix beyond one filename — that's what would trigger pulling the full 12-file, 22M-cell pool.

---

## 5. Demo script (~3 min)

1. "Immunologist finishes a T-cell Perturb-seq run, has raw counts, no bioinformatician available." Upload the file.
2. Config panel auto-fills the perturbation column and control label. Hit **Run**.
3. QC tab: "X cells kept, Y dropped for high mito/doublets" — one glance, trustworthy.
4. **Leaderboard:** top candidate regulators by effect size + pathway coherence. Point at #1.
5. Open its card: DE volcano, enriched pathways, TF activity — then the Claude paragraph and **the specific bench experiment to run next**.
6. Download the HTML report. "Raw data to a testable hypothesis, one sitting, zero code."

---

## 6. Stretch goals (only after Phase 8 passes)

- Pseudobulk DE with `pydeseq2` (rigorous stats) and/or `gseapy` prerank GSEA.
- **Perturbation phenocopy map:** cluster perturbations by DE-signature similarity — reveals genes that act in the same pathway. Strong "wow" visual.
- Interactive plotly volcano + UMAP colored by perturbation.
- Enable `web_search` in the Claude call so mechanistic claims can be checked against literature (keep hypothesis framing; cite sparingly).
- PDF export of the report.

---

## 7. Assumptions to confirm before/while building

- Input arrives as raw (or near-raw) counts with a per-cell perturbation label in `.obs`; controls are present and labeled. If the dataset stores guide identity differently (e.g., a separate protospacer table), Phase 0's `io.py` needs a small adapter.
- Human T cells (affects mito prefix + which MSigDB/immune signatures to use). Adjust in `cfg` if mouse.
- "Candidate regulator" = a perturbed target gene whose knockout produces a large, significant, coherent transcriptional shift — ranked as in Phase 5. Confirm this matches how you want to score the competition deliverable; the weights are meant to be tuned.
