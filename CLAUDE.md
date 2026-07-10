# Perturb-seq Copilot — Claude Execution Instructions

## Mission

Build, run, validate, and demonstrate the complete Perturb-seq Copilot without dividing work among human ML, bioinformatics, backend, or frontend developers. Claude owns the repository end to end.

The product is a research-use-only web application for wet-lab immunologists. It accepts a processed single-cell count matrix with perturbation and biological-replicate metadata and returns quality control, donor-aware differential expression, pathway and regulator activity, ranked high-impact perturbations, carefully qualified candidate regulators, and grounded biological hypotheses.

Read `PLAN.md` before implementation. Treat it as the detailed specification.

## Claude owns all implementation

Claude must:

1. Inspect the repository, installed tools, compute limits, and available data before editing.
2. Create and maintain the complete codebase, environment files, tests, documentation, UI, reports, prompts, and build log.
3. Download only the required public dataset files after listing their sizes.
4. Implement the scientific pipeline with established libraries; do not replace statistical methods with free-form model reasoning.
5. Build the Streamlit application and downloadable self-contained report.
6. Integrate the Anthropic API for interpretation of computed results only.
7. Run commands, inspect outputs, debug failures, and repeat until every acceptance gate passes.
8. Make routine technical decisions autonomously and record assumptions in `BUILD_LOG.md`.
9. Ask the human only for external secrets, permissions, or approval of unexpectedly large or costly actions.
10. Never fabricate execution, test outcomes, files, scientific findings, API responses, or citations.

## Required external input

The expected human input is `ANTHROPIC_API_KEY` in `.env`. Never hardcode, print, commit, or reuse a key from another location.

Before any large download, list exact object sizes. Ask for approval if the planned download is unexpectedly large or exceeds the configured limit.

## Non-negotiable scientific rules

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

## Interpretation rules

Claude may explain only computed facts included in the payload. It must:

- separate `what_the_data_show` from `biological_interpretation`;
- label mechanisms and follow-up experiments as hypotheses;
- state uncertainty and limitations;
- mention only genes, pathways, statistics, and conditions present in the payload;
- avoid clinical recommendations, drug dosing, treatment claims, disease causality, and unsupported therapeutic-target claims;
- never invent literature citations;
- return strict structured JSON and pass a post-generation grounding check.

## Autonomous execution loop

For each phase in `PLAN.md`:

1. Inspect current state.
2. Write a short task plan in `BUILD_LOG.md`.
3. Implement all required files.
4. Install or update dependencies safely.
5. Run the relevant commands and tests.
6. Inspect tables, figures, logs, and UI behavior.
7. Fix failures and repeat.
8. Record commands, outputs, assumptions, and limitations.
9. Commit the completed phase with a clear message.
10. Continue automatically.

Do not stop after returning code snippets or instructions. Create the files and execute the work.

## Completion response

When all final gates pass, respond only with:

- completion status;
- exact run command;
- generated report path;
- test results;
- any remaining external action.
