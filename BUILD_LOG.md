# BUILD_LOG — Perturb-seq Copilot

Running log of decisions, assumptions, and limitations (per CLAUDE.md
"Autonomous execution loop"). Newest first.

---

## 2026-07-10 — Compliance pass against CLAUDE.md execution instructions

Brought the existing Shifrut-based build into line with the non-negotiable
scientific rules. Changes:

- **Rule 3/4/5 — inferential DE.** Primary DE is now donor-aware **pseudobulk**:
  raw counts (`layers["counts"]`) summed per (donor × perturbation), log2-CPM,
  perturbation-vs-control **paired across donors** (`scipy.stats.ttest_rel`,
  BH-FDR) in `src/de.py`. Cell-level Wilcoxon is retained **only as exploratory**
  visualisation and is labelled as such everywhere. A run is `confirmatory` only
  when `donor_col` is present with ≥ `min_donors_for_confirmatory` (=3) donors;
  otherwise `exploratory` — no confirmatory p-values or definitive candidate
  regulators (rule 5). No new dependency (pydeseq2 avoided; noted as the rigorous
  upgrade when more donors are available).
- **Rule 12 — naming/promotion.** First ranking renamed **"High-impact
  perturbations"**. Items promote to tier `candidate-regulator` only in a
  confirmatory run with a significant E-test; otherwise all stay `high-impact`.
- **Rule 13 — ranking features.** `n_DE` removed from the composite
  (`z(e_distance)+z(max_enrichment)+z(immune_overlap)`); DE counts shown for
  transparency only.
- **Rule 11 — E-distance** kept as the effect-size feature with the permutation
  E-test (100 perms). Noted it does not model donor structure.
- **Rule 1 — terminology.** `Config.perturbation_modality` drives the term
  (`modality_term`). Shifrut is a Cas9 screen → a genuine **knockout** design, so
  "knockout" is correct here; CRISPRi datasets must set `"knockdown"`. Removed
  hardcoded "KO"/"knockout" from prompts/stubs/report.
- **Rule 15 — RUO disclaimer.** `RUO_DISCLAIMER` constant surfaced verbatim in the
  report (top banner + methods footer), the Streamlit caption, and every
  interpretation `limitations` field.
- **Interpretation rules.** Prompts now separate `what_the_data_shows`
  (observation) from `biological_interpretation` (hedged hypothesis), forbid
  clinical/therapeutic/disease-causality claims, inject `run_mode` +
  `significance_note`, and add a `limitations` field. Payloads pass only computed
  facts; primary pseudobulk fold-changes and exploratory cell-level lists are
  separately named.

### Assumptions / open items
- Dev/demo dataset is **Shifrut 2018** (2 donors: D1/D2), so the shipped example
  runs in **exploratory** mode by design — this is the honest, rule-compliant
  outcome for 2 donors, not a bug.
- Rule 10 preranked GSEA on the full statistic is **not yet added**; up/down ORA
  against the tested-gene background is in place. Tracked as an enhancement.
- Mixscale (rule 9) not implemented; on-target assessment uses target-gene /
  self-regulon activity as supporting evidence.

### Rules that are dataset-specific to the Marson VCP screen (N/A for Shifrut)
- **Rule 6** (analyse Rest / Stim8hr / Stim48hr separately): Shifrut has only
  stim/unstim; dev subset is stimulated-only. No 8hr/48hr split exists.
- **Rule 14** (`GWCD4i.DE_stats.h5ad` study-provided reference): a Marson artefact;
  not present for Shifrut, so no reference-DE comparison is made.

---

## Earlier — original build (Phases 0–8)

See git history (`git log`) and `CC-Session-Logs/`. Summary: pivoted from the
133 GB Marson 2025 VCP dataset (read-hostile remote HDF5 over S3) to Shifrut 2018
(pertpy, 52k T-cells) for a tractable dev/demo loop; built the full QC →
preprocess → DE → enrichment/activity → E-distance ranking → grounded Claude
interpretation → self-contained HTML report pipeline, a Streamlit no-code UI, and
a Docker deployment.
