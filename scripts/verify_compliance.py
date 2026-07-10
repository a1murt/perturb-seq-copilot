"""One-shot end-to-end verification of the compliance refactor on dev_subset.

Runs the real pipeline (network + Claude), prints run mode / donor count, the
leaderboard tiers, and a sample interpretation, and writes a fresh report.
"""
import os, sys, json, warnings
os.environ.setdefault("PYTHONWARNINGS", "ignore"); warnings.simplefilter("ignore")
from pathlib import Path
REPO = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(REPO))

from src.config import cfg
from src import pipeline, report as reporting, interpret as interp

print("API key present:", interp.get_api_key() is not None, flush=True)
res = pipeline.run(cfg.dev_subset_path, cfg, do_interpret=True, processed_cache=None)

print("\n=== RUN MODE ===", flush=True)
print("mode:", res.mode, "| n_donors:", res.n_donors)

print("\n=== LEADERBOARD (tier / e_distance / e_test_q / n_DE cols) ===", flush=True)
cols = [c for c in ["target","tier","e_distance","e_test_q","n_DE_confirmatory",
                    "n_DE_exploratory","composite","rank"] if c in res.leaderboard.columns]
print(res.leaderboard[cols].to_string(index=False))

print("\n=== OVERVIEW (real Claude) ===", flush=True)
print(json.dumps(res.overview, indent=2)[:1400])

g = res.top_n[0]
print(f"\n=== REGULATOR: {g} (real Claude) ===", flush=True)
print(json.dumps(res.interpretations[g], indent=2)[:1800])

out = reporting.build_report(res, cfg, out_path="outputs/report_compliance.html")
html = Path(out).read_text(encoding="utf-8")
print("\n=== REPORT CHECKS ===", flush=True)
for needle in ["For research use only", "EXPLORATORY run", "High-impact perturbations",
               "donor-aware", "pseudobulk", "knockout"]:
    print(f"  {'OK ' if needle in html else 'MISS'} contains: {needle!r}")
print("report ->", out)
