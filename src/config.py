"""Single source of truth for thresholds, dataset schema, and model config.

Every pipeline stage takes a ``Config`` instance so the UI, tests, and demo all
share one set of knobs. Defaults are tuned for the Zhu/Dann et al. 2025
genome-scale CD4+ T-cell Perturb-seq dataset (human), but nothing here is
dataset-specific in a way that would crash on an arbitrary upload.
"""
from __future__ import annotations

from dataclasses import dataclass, field, replace
from typing import Optional

# Mandatory research-use-only disclaimer (rule 15). Surfaced verbatim in the
# report, the UI, and interpretation outputs.
RUO_DISCLAIMER = (
    "For research use only. Not intended for diagnosis, treatment decisions, "
    "patient management, or clinical interpretation. AI-generated hypotheses "
    "require independent experimental validation."
)


@dataclass(frozen=True)
class Config:
    # ------------------------------------------------------------------ #
    # Dataset schema. DEV default = Shifrut 2018 (primary human T-cell    #
    # CRISPR Perturb-seq, via pertpy) — its control is encoded IN the     #
    # perturbation column as the value "control". io.py keeps generic     #
    # auto-detection as the fallback for arbitrary uploads.               #
    #                                                                     #
    # (The 133 GB Marson 2025 VCP dataset from PLAN.md uses a different   #
    # schema: perturbed_gene_name / guide_type=="non-targeting" /         #
    # low_quality. It remains a supported upload; see docs. It was not    #
    # used for dev because each per-cell file is 110-160 GB with a        #
    # read-hostile remote layout.)                                        #
    # ------------------------------------------------------------------ #
    perturbation_col: str = "perturbation"
    control_label_col: str = "perturbation"
    control_label_value: str = "control"
    low_quality_col: str = "low_quality"   # absent in Shifrut; QC recomputes
    guide_id_col: str = "guide_id"

    # Donor / biological-replicate grouping for donor-aware PSEUDOBULK DE
    # (rules 3-5). Shifrut encodes 2 donors in "patient" (D1/D2). If this column
    # is absent in an upload, or too few donors are present, the run is flagged
    # exploratory and no confirmatory p-values are reported (rule 5).
    donor_col: str = "patient"

    # Perturbation modality drives terminology (rule 1). Shifrut is a Cas9
    # screen -> a genuine "knockout" design, so "knockout" is the correct term
    # here. CRISPRi datasets (e.g. the Marson VCP screen) MUST set "knockdown".
    perturbation_modality: str = "knockout"   # "knockout" | "knockdown"

    # Species / mito prefix (auto-detected in qc.py; this is the default).
    species: str = "human"          # "human" -> MT-, "mouse" -> mt-

    # ------------------------------------------------------------------ #
    # dev_subset construction (Phase 0)                                  #
    # ------------------------------------------------------------------ #
    dev_subset_target_cells: int = 7000     # aim for ~5-8k
    dev_subset_n_perturbations: int = 8     # keep the N most-populous targets
    dev_subset_min_control_cells: int = 1500
    dev_subset_path: str = "data/dev_subset.h5ad"
    seed: int = 0

    # ------------------------------------------------------------------ #
    # QC thresholds (Phase 2)                                            #
    # ------------------------------------------------------------------ #
    qc_min_genes: int = 200          # drop cells with too few detected genes
    qc_max_genes: int = 6000         # upper bound as a crude doublet proxy
    qc_max_pct_mito: float = 15.0    # % mitochondrial counts
    qc_min_cells_per_gene: int = 3   # drop genes seen in too few cells
    qc_run_scrublet: bool = True

    # ------------------------------------------------------------------ #
    # Preprocessing (Phase 2)                                            #
    # ------------------------------------------------------------------ #
    normalize_target_sum: float = 1e4
    n_top_hvg: int = 2000
    n_pcs: int = 50
    n_neighbors: int = 15
    leiden_resolution: float = 1.0

    # ------------------------------------------------------------------ #
    # Differential expression (Phase 3)                                  #
    # ------------------------------------------------------------------ #
    min_cells_per_pert: int = 30     # below this -> flagged "underpowered"
    de_method: str = "wilcoxon"      # EXPLORATORY cell-level test only (rule 4)
    de_logfc_threshold: float = 0.5  # |log2FC| for the n_DE count (single-cell:
                                     # 1.0 is strict; 0.5 is a sensible default)
    de_padj_threshold: float = 0.05

    # Donor-aware PSEUDOBULK is the PRIMARY inferential DE (rule 3): raw counts
    # summed per (donor x group), CPM-normalised, perturbation-vs-control paired
    # across donors. Cell-level Wilcoxon is retained only as exploratory
    # visualisation (rule 4).
    pseudobulk_min_cells: int = 10        # min cells to form a donor x group sample
    min_donors_for_confirmatory: int = 3  # < this donors -> exploratory run (rule 5)

    # ------------------------------------------------------------------ #
    # Enrichment + activity (Phase 4)                                    #
    # ------------------------------------------------------------------ #
    # Enrichr library names (verified against the Enrichr API in enrich.py;
    # unavailable ones are skipped gracefully). C7 immunologic signatures are
    # not an Enrichr library, so immune relevance is captured via the Hallmark
    # inflammatory/IFN sets in the ranking step instead.
    enrichr_gene_sets: tuple = (
        "MSigDB_Hallmark_2020",
        "Reactome_2022",
        "GO_Biological_Process_2023",
    )
    enrichr_organism: str = "human"
    enrich_top_terms: int = 8
    enrich_max_genes: int = 300

    # ------------------------------------------------------------------ #
    # Ranking (Phase 5)                                                  #
    # ------------------------------------------------------------------ #
    rank_e_test_q_threshold: float = 0.05
    rank_e_test_n_perms: int = 100   # permutation E-test (100 -> min q ~0.01)
    rank_top_n: int = 6              # deep-interpret this many (5-8)
    run_mixscape: bool = False       # slow; opt-in
    # Hallmark sets used for the immune-relevance signal in ranking.
    immune_hallmark_terms: tuple = (
        "Inflammatory Response", "Interferon Alpha Response",
        "Interferon Gamma Response", "IL-6/JAK/STAT3 Signaling",
        "TNF-alpha Signaling via NF-kB", "IL-2/STAT5 Signaling",
        "Allograft Rejection", "Complement",
    )

    # ------------------------------------------------------------------ #
    # Interpretation layer (Phase 6) — verify model id via claude-api    #
    # docs before the first real call.                                   #
    # ------------------------------------------------------------------ #
    interpret_model: str = "claude-opus-4-8"
    interpret_max_tokens: int = 2000
    interpret_cache_dir: str = "outputs/interpret_cache"

    # ------------------------------------------------------------------ #
    # Paths                                                              #
    # ------------------------------------------------------------------ #
    data_dir: str = "data"
    figures_dir: str = "outputs/figures"
    outputs_dir: str = "outputs"

    @property
    def modality_term(self) -> str:
        """Noun used in prose (rule 1)."""
        return "transcriptional knockdown" if self.perturbation_modality == "knockdown" else "knockout"

    @property
    def modality_short(self) -> str:
        return "KD" if self.perturbation_modality == "knockdown" else "KO"

    def with_(self, **kwargs) -> "Config":
        """Return a copy with overrides (frozen dataclass helper)."""
        return replace(self, **kwargs)


# Default instance imported across the codebase.
cfg = Config()
