"""TYLCV Cluster and Strain Predictor - Streamlit app.

Run locally:   streamlit run app.py
Deploy:        Streamlit Community Cloud (main file: app.py)
Cohort:        1,526 sequence-verified complete genomes; clusters
               C1-C43 at 97% identity; seven strain references.
No deep-learning weights (.pkl / .pt) are needed at run time.
"""
import csv
import io
import json

import streamlit as st

from predictor import MODEL, predict_records

st.set_page_config(page_title="TYLCV Predictor", page_icon="🍅", layout="wide")
st.title("TYLCV Cluster and Strain Predictor")
st.markdown(
    "Cluster (C1–C43, 97% identity criterion) and strain "
    "(IL, Mld, Bou, IR, Kah, Ker, OM; 94% identity criterion) assignment "
    "for *Tomato yellow leaf curl virus* from a nucleotide sequence. "
    "Reference cohort: 1,526 sequence-verified complete genomes "
    "(IL 1,356, Mld 147, OM 7, IR 5, unassigned 11; South Korea 211: "
    "IL 149, Mld 62). TYLCV is a circular genome, so the input may start "
    "at any position and on either strand."
)

with st.sidebar:
    st.header("About")
    st.markdown(
        "**How it works.** The query is compared with the 1,526-genome "
        "cohort by canonical 6-mer cosine; the nearest genomes are then "
        "checked by rotation-aware pairwise alignment identity. The "
        "cluster is the nearest genome's cluster when identity reaches "
        "97%. Strain is the closest of seven strain reference genomes "
        "when identity reaches 94%, otherwise unassigned.\n\n"
        "**Cautions.** Cluster labels are sequence-derived 97% identity "
        "clusters, not phylogeny; C1 and C2 overlap and are not "
        "monophyletic. Strain lists differ between sources. Identity "
        "here approximates the manuscript MAFFT alignment-column "
        "identity and can differ by about 1–2 percentage points. "
        "Country similarity is similarity only, not an origin claim. "
        "Fragment results are provisional."
    )
    st.markdown(
        "**Training counts (largest clusters)**\n\n"
        + "\n".join(
            f"- {k}: {v}"
            for k, v in sorted(MODEL["training"]["counts"].items(),
                               key=lambda kv: -kv[1])[:10])
    )

example = st.selectbox(
    "Load an example (cohort genome)", ["(none)"] + list(MODEL["examples"]))
default = ""
if example != "(none)":
    ex = MODEL["examples"][example]
    default = f">{ex['accession']} {example}\n{ex['sequence']}"

uploaded = st.file_uploader(
    "Upload a FASTA file (one or more records)", type=["fa", "fasta", "txt"]
)
text = st.text_area(
    "Or paste TYLCV sequence(s) (FASTA or raw, multiple records supported)",
    value=default, height=220,
)
if uploaded is not None:
    text = uploaded.read().decode("utf-8", "ignore")

if st.button("Predict cluster and strain", type="primary") and text.strip():
    results = predict_records(text)
    rows = []
    for r in results:
        if "error" in r:
            st.error(f"{r['name']}: {r['error']}")
            continue
        rows.append(r)
        strain = r["strain"]
        st.subheader(
            f"{r['name']} → cluster {r['predicted_cluster']}, "
            f"strain {strain['assigned_strain']}")
        c1, c2, c3 = st.columns(3)
        c1.metric("Length", f"{r['length']:,} nt")
        c2.metric("Best strain identity",
                  f"{strain['best_strain']} {strain['best_identity_pct']:.2f}%")
        c3.metric("Centroid top cluster", r["centroid_top_cluster"])
        st.caption(f"Cluster basis: {r['cluster_basis']}. "
                   f"Reliability: {r['reliability']}.")
        if r["low_similarity_warning"]:
            st.warning(
                "Low similarity to all TYLCV cluster centroids. The "
                "sequence may not be TYLCV, or may be divergent."
            )
        st.markdown("**Strain reference identities**")
        st.dataframe(
            [{"Strain": x["strain"], "Reference": x["accession"],
              "Identity (%)": x["identity_pct"]}
             for x in strain["identities"]],
            hide_index=True, width="stretch")
        st.markdown("**Top cluster centroids (supporting evidence)**")
        st.dataframe(
            [{"Cluster": x["cluster"],
              "Centroid cosine": x["centroid_cosine"],
              "Training n": x["training_n"]} for x in r["top_clusters"]],
            hide_index=True, width="stretch")
        comp = r.get("completeness", {})
        if comp:
            st.markdown(
                f"**Completeness:** {comp['verdict']} "
                f"({comp['length_pct_of_genome']}% of the "
                f"{comp['expected_genome_length']:,} nt genome, "
                f"ambiguous {comp['ambiguous_pct']}%)."
            )
        if r.get("nearest_genomes"):
            st.markdown("**Nearest reference genomes**")
            st.dataframe(
                [{"Accession": g["accession"], "Cluster": g["cluster"],
                  "Strain": g["strain"], "Country": g["country"],
                  "Host": g["host"], "Year": g["year"],
                  "Identity (%)": g["identity_pct"]}
                 for g in r["nearest_genomes"]],
                hide_index=True, width="stretch")
        if r.get("country_similarity"):
            st.markdown("**Country similarity** (similarity only, not origin)")
            st.markdown(", ".join(
                f"{c['country']} (n={c['n']}, {c['centroid_cosine']:.3f})"
                for c in r["country_similarity"]))
        st.divider()

    if rows:
        buf = io.StringIO()
        writer = csv.writer(buf, delimiter="\t")
        writer.writerow(
            ["name", "length", "predicted_cluster", "cluster_basis",
             "centroid_top_cluster", "assigned_strain", "best_strain",
             "best_identity_pct", "second_strain", "second_identity_pct",
             "reliability", "low_similarity_warning",
             "completeness_verdict", "nearest_genomes",
             "country_similarity_top5"])
        for r in rows:
            writer.writerow(
                [r["name"], r["length"], r["predicted_cluster"],
                 r["cluster_basis"], r["centroid_top_cluster"],
                 r["strain"]["assigned_strain"], r["strain"]["best_strain"],
                 r["strain"]["best_identity_pct"],
                 r["strain"]["second_strain"],
                 r["strain"]["second_identity_pct"], r["reliability"],
                 r["low_similarity_warning"],
                 r.get("completeness", {}).get("verdict", ""),
                 "; ".join(f"{g['accession']} {g['cluster']} "
                           f"{g['identity_pct']}% {g['country']}"
                           for g in r.get("nearest_genomes", [])),
                 "; ".join(f"{c['country']} {c['centroid_cosine']}"
                           for c in r.get("country_similarity", []))])
        d1, d2 = st.columns(2)
        d1.download_button("Download results (TSV)", buf.getvalue(),
                           file_name="tylcv_predictions.tsv")
        d2.download_button("Download results (JSON)",
                           json.dumps(rows, indent=2),
                           file_name="tylcv_predictions.json")
