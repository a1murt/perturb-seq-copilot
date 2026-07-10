"""Run the end-to-end pipeline on dev_subset and print the Phase 4/5/6 gates."""
import os
os.environ["PYTHONWARNINGS"] = "ignore"
import warnings; warnings.simplefilter("ignore")
import sys, json
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from src.config import cfg
from src import pipeline


def main():
    # Fresh recompute so the processed cache carries qc/preprocess summaries.
    proc = Path("data/dev_processed.h5ad")
    if "--fresh" in sys.argv and proc.exists():
        proc.unlink()

    res = pipeline.run(cfg.dev_subset_path, cfg, do_interpret=True)

    print("\n" + "=" * 70)
    print("PHASE 4 GATE — enrichment tables + TF/pathway activity matrices")
    print("=" * 70)
    n_enr = sum(1 for g, e in res.enrichment.items()
                if (hasattr(e.get("up"), "empty") and not e["up"].empty)
                or (hasattr(e.get("down"), "empty") and not e["down"].empty))
    print(f"enrichment results: {len(res.enrichment)} perturbations "
          f"({n_enr} with >=1 enriched term)")
    tf, pw = res.activity.get("tf_shift"), res.activity.get("pathway_shift")
    print(f"TF-activity matrix     : {None if tf is None else tf.shape} (perturbations x TFs)")
    print(f"pathway-activity matrix: {None if pw is None else pw.shape} (perturbations x pathways)")
    if pw is not None:
        print("pathway-activity (rows=perts):")
        print(pw.round(2).to_string())
    # sample enriched terms for the strongest perturbation
    for g in res.top_n[:1]:
        e = res.enrichment.get(g, {})
        for d in ("up", "down"):
            df = e.get(d)
            if hasattr(df, "empty") and not df.empty:
                print(f"\nexample enriched terms for {g} ({d}):")
                print(df[["Gene_set", "Term", "Adjusted P-value"]].head(4).to_string(index=False))

    print("\n" + "=" * 70)
    print("PHASE 5 GATE — candidate-regulator leaderboard")
    print("=" * 70)
    cols = ["rank", "target", "e_distance", "e_test_q", "n_DE", "max_enrichment",
            "immune_overlap", "top_TF", "top_TF_shift", "composite", "significant"]
    cols = [c for c in cols if c in res.leaderboard.columns]
    print(res.leaderboard[cols].round(3).to_string(index=False))
    print(f"\ntop-{len(res.top_n)} selected for interpretation: {res.top_n}")

    print("\n" + "=" * 70)
    print("PHASE 6 GATE — grounded interpretation (JSON)")
    print("=" * 70)
    print(f"offline_stub_mode = {pipeline.interp.get_api_key() is None}")
    print("\n[overview]")
    print(json.dumps(res.overview, indent=2)[:1200])
    if res.top_n:
        g = res.top_n[0]
        print(f"\n[regulator: {g}]")
        print(json.dumps(res.interpretations[g], indent=2)[:1500])
    print("\nDONE")


if __name__ == "__main__":
    main()
