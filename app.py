"""Phase 7/8 — Streamlit no-code front end.

Upload raw counts (or click "Try the example") -> auto-filled config -> Run ->
results tabs -> download the self-contained HTML report.

    streamlit run app.py
"""
from __future__ import annotations

import tempfile
from pathlib import Path

import streamlit as st

from src.config import cfg as base_cfg, RUO_DISCLAIMER
from src import io as sio
from src import pipeline
from src import report as reporting
from src import interpret as interp

st.set_page_config(page_title="Perturb-seq Copilot", layout="wide")
st.title("🧬 Perturb-seq Copilot")
st.caption("Processed single-cell counts → ranked high-impact perturbations + testable hypotheses. No code.")
st.caption(f"⚠️ {RUO_DISCLAIMER}")

EXAMPLE = base_cfg.dev_subset_path


def _load_input():
    """Resolve the active data source.

    Streamlit buttons/uploads are transient — they read True/non-None only on
    the single rerun right after the interaction. Clicking "Run analysis" is
    itself a new rerun, on which "Try the example" would already be False and
    the picked data would vanish. So we latch the chosen source into
    st.session_state and reload from there on every rerun.
    """
    st.subheader("1 · Data")
    c1, c2 = st.columns([2, 1])
    with c1:
        up = st.file_uploader("Upload .h5ad (or a 10x .h5)", type=["h5ad", "h5"])
    with c2:
        use_example = st.button("Try the example", use_container_width=True,
                                help="Shifrut 2018 T-cell CRISPR screen subset")

    if use_example:
        st.session_state["source"] = ("example", None, None)
        st.session_state.pop("results", None)  # new data -> drop stale results
    elif up is not None:
        uid = (up.name, up.size)
        if st.session_state.get("upload_uid") != uid:  # only on a genuinely new file
            st.session_state["upload_uid"] = uid
            st.session_state["source"] = ("upload", up.name, up.getvalue())
            st.session_state.pop("results", None)

    src = st.session_state.get("source")
    if not src:
        return None, None
    kind, name, data = src
    if kind == "example":
        if not Path(EXAMPLE).exists():
            st.error(f"Example data not found at {EXAMPLE}")
            return None, None
        return sio.load(EXAMPLE), "example (Shifrut 2018)"
    suffix = Path(name).suffix
    tmp = Path(tempfile.gettempdir()) / f"upload{suffix}"
    tmp.write_bytes(data)
    return sio.load(tmp), name


def _config_panel(adata):
    schema = sio.resolve_schema(adata.obs, base_cfg)
    st.subheader("2 · Configuration (auto-detected — adjust if needed)")
    cols = list(adata.obs.columns)
    c1, c2, c3 = st.columns(3)
    pcol = c1.selectbox("Perturbation column", cols,
                        index=cols.index(schema["perturbation_col"]) if schema["perturbation_col"] in cols else 0)
    ccol = c2.selectbox("Control label column", cols,
                        index=cols.index(schema["control_label_col"]) if schema["control_label_col"] in cols else 0)
    cvals = [str(v) for v in adata.obs[ccol].unique()]
    default_cv = schema["control_label_value"] if schema["control_label_value"] in cvals else cvals[0]
    cval = c3.selectbox("Control value", cvals, index=cvals.index(default_cv))

    with st.expander("QC thresholds"):
        q1, q2, q3, q4 = st.columns(4)
        min_g = q1.number_input("min genes/cell", value=base_cfg.qc_min_genes, step=50)
        max_g = q2.number_input("max genes/cell", value=base_cfg.qc_max_genes, step=100)
        max_mt = q3.number_input("max % mito", value=float(base_cfg.qc_max_pct_mito), step=1.0)
        top_n = q4.number_input("top-N to interpret", value=base_cfg.rank_top_n, step=1, min_value=1)

    return base_cfg.with_(perturbation_col=pcol, control_label_col=ccol,
                          control_label_value=cval, qc_min_genes=int(min_g),
                          qc_max_genes=int(max_g), qc_max_pct_mito=float(max_mt),
                          rank_top_n=int(top_n))


def _run_pipeline(adata, cfg):
    prog = st.progress(0.0, text="Starting…")

    def cb(frac, text):
        try:
            prog.progress(frac, text=text)
        except Exception:
            pass

    tmp = Path(tempfile.gettempdir()) / "pscopilot_input.h5ad"
    adata.write_h5ad(tmp)
    res = pipeline.run(str(tmp), cfg, do_interpret=True, processed_cache=None, progress_cb=cb)
    prog.progress(0.995, text="Building report…")
    out = reporting.build_report(res, cfg, out_path=str(Path(tempfile.gettempdir()) / "report.html"))
    prog.progress(1.0, text="Done")
    return res, out


def main():
    adata, name = _load_input()
    if adata is None:
        st.info("Upload a file or click **Try the example** to begin.")
        return
    st.success(f"Loaded **{name}** — {adata.n_obs:,} cells × {adata.n_vars:,} genes")

    cfg = _config_panel(adata)
    if interp.get_api_key() is None:
        st.warning("No ANTHROPIC_API_KEY in .env — interpretation will run in offline stub mode.")

    if st.button("▶ Run analysis", type="primary"):
        with st.spinner("Running… QC → DE → enrichment → ranking → interpretation. Takes ~1–3 min."):
            st.session_state["results"] = _run_pipeline(adata, cfg)

    results = st.session_state.get("results")
    if not results:
        return
    res, out = results

    if getattr(res, "mode", "exploratory") == "confirmatory":
        st.success(f"Confirmatory run — donor-aware pseudobulk across {res.n_donors} donors.")
    else:
        st.warning(f"Exploratory run — {res.n_donors} donor(s) (< {base_cfg.min_donors_for_confirmatory}). "
                   "Gene-level significance is not established; nothing is promoted to a definitive "
                   "candidate regulator. Effect sizes (E-distance, pseudobulk fold-changes) are shown.")

    tab1, tab2, tab3, tab4 = st.tabs(["High-impact perturbations", "QC", "Deep-dive cards", "Download"])
    with tab1:
        # Curated, ordered view for readability (full table is in the report).
        order = ["rank", "target", "tier", "e_distance", "e_test_q",
                 "n_DE_confirmatory", "n_DE_exploratory", "max_enrichment",
                 "immune_overlap", "top_TF", "composite"]
        disp = res.leaderboard[[c for c in order if c in res.leaderboard.columns]].copy()
        for c in disp.select_dtypes("number").columns:
            if c != "rank":
                disp[c] = disp[c].round(3)
        st.dataframe(disp, use_container_width=True, hide_index=True)
        if res.overview:
            st.markdown(f"**Summary.** {res.overview.get('screen_summary','')}  \n"
                        f"**Headline.** {res.overview.get('headline_regulators','')}")
    with tab2:
        st.json(res.qc)
        for f in res.qc.get("figures", []) + res.preprocess.get("figures", []):
            if Path(f).exists():
                st.image(f)
    with tab3:
        tier_map = (dict(zip(res.leaderboard["target"], res.leaderboard["tier"]))
                    if "tier" in res.leaderboard.columns else {})
        for i, gene in enumerate(res.top_n):
            r = res.de_results.get(gene, {})
            ig = res.interpretations.get(gene, {})
            tier = tier_map.get(gene, "high-impact")
            with st.expander(f"#{i+1} · {gene} — {tier}", expanded=(i == 0)):
                st.caption(
                    f"{r.get('n_cells','?')} cells · {r.get('n_donors','?')} donor(s) · "
                    f"confirmatory DE (pseudobulk): {r.get('n_de_confirmatory','?')} · "
                    f"exploratory DE (cell-level): {r.get('n_de_exploratory','?')}")

                if ig.get("takeaway"):
                    st.markdown(f"**Takeaway.** {ig['takeaway']}")
                if ig.get("what_the_data_shows"):
                    st.markdown(f"**What the data shows.** {ig['what_the_data_shows']}")
                bio = ig.get("biological_interpretation") or ig.get("plausible_mechanism")
                if bio:
                    st.markdown(f"**Biological interpretation (hypothesis).** {bio}")
                if ig.get("testable_experiment"):
                    st.success(f"**Testable experiment.** {ig['testable_experiment']}")
                if ig.get("limitations"):
                    st.caption(f"**Limitations.** {ig['limitations']}")
                if ig.get("confidence"):
                    st.caption(f"confidence: {ig['confidence']}")

                c1, c2 = st.columns(2)
                pb = r.get("pseudobulk")
                if pb is not None and not pb.empty:
                    with c1:
                        st.markdown("**Primary — donor-level pseudobulk** (effect size)")
                        top = pb.reindex(pb["log2fc"].abs().sort_values(ascending=False).index)
                        st.dataframe(top.head(8)[["gene", "log2fc", "padj"]],
                                     use_container_width=True, hide_index=True)
                tbl = r.get("table")
                if tbl is not None and not tbl.empty:
                    with c2:
                        st.markdown("**Exploratory — cell-level DE** *(pseudoreplicated)*")
                        sig = tbl[tbl["padj"] < base_cfg.de_padj_threshold]
                        st.dataframe(sig.head(8)[["gene", "log2fc", "padj"]],
                                     use_container_width=True, hide_index=True)

                enr = res.enrichment.get(gene, {})
                terms = []
                for d in ("up", "down"):
                    df = enr.get(d)
                    if df is not None and hasattr(df, "empty") and not df.empty:
                        terms += [f"{row['Term']} ({row['Gene_set']})" for _, row in df.head(4).iterrows()]
                if terms:
                    st.markdown("**Enriched pathways** *(exploratory)* · " + " · ".join(terms))
    with tab4:
        try:
            st.download_button("⬇ Download HTML report", data=Path(out).read_bytes(),
                               file_name="perturbseq_report.html", mime="text/html",
                               key="dl_report", use_container_width=True)
            st.caption(f"Self-contained HTML · {Path(out).stat().st_size // 1024} KB")
        except Exception as e:
            st.error(f"Report file unavailable ({e}). Re-run the analysis to regenerate it.")


if __name__ == "__main__":
    main()
