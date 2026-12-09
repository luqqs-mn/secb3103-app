from math import log2

import matplotlib.pyplot as plt
import networkx as nx
import pandas as pd
import streamlit as st

from conservation import column_entropy
from data_retrieval import retrieve_network, retrieve_ppi_string, select_proteins
from network_analysis import generate_network, get_centralities
from pipeline import conservation_table, get_alignment

st.title("Are well-connected proteins well conserved?")

# ---------- Seed input ----------
seed = st.text_input("Seed protein (gene name)", value="BCL2").strip().upper()


@st.cache_data(show_spinner="Loading data...")
def load_data(seed):
    partners = retrieve_ppi_string(seed)
    selected, families = select_proteins(seed, partners)
    interactions = retrieve_network(selected)
    return selected, interactions


@st.cache_data(show_spinner="Aligning families...")
def load_conservation(genes):
    return conservation_table(list(genes)).set_index("gene")


selected, interactions = load_data(seed)
G = generate_network(interactions, selected)
centralities = get_centralities(G)
cons = load_conservation(tuple(selected))

tab1, tab2, tab3, tab4 = st.tabs(
    ["1. PPI data", "2. Centrality", "3. Conservation", "4. Analysis"]
)

# ---------- 1. PPI data ----------
with tab1:
    st.subheader("Interactions among the 21 proteins (STRING, score >= 0.7)")
    c1, c2 = st.columns(2)
    c1.metric("Nodes", G.number_of_nodes())
    c2.metric("Edges", G.number_of_edges())
    st.dataframe(
        interactions[["preferredName_A", "preferredName_B", "score",
                      "escore", "dscore", "tscore", "ascore"]],
        use_container_width=True,
    )

    fig, ax = plt.subplots(figsize=(8, 6))
    pos = nx.spring_layout(G, seed=42)
    sizes = [300 + 1500 * centralities.loc[n, "degree"] for n in G.nodes]
    colors = ["tomato" if n == seed else "lightsteelblue" for n in G.nodes]
    nx.draw_networkx_edges(G, pos, alpha=0.3, ax=ax)
    nx.draw_networkx_nodes(G, pos, node_size=sizes, node_color=colors, ax=ax)
    nx.draw_networkx_labels(G, pos, font_size=8, ax=ax)
    ax.axis("off")
    st.pyplot(fig)
    st.caption("Node size = degree centrality. Seed protein in red.")

# ---------- 2. Centrality ----------
MEANING = {
    "degree": "Many interaction partners (a hub).",
    "betweenness": "Lies on many shortest paths: a connector between parts of the network.",
    "closeness": "Few steps from every other protein, so it can influence the network quickly.",
    "eigenvector": "Connected to proteins that are themselves well connected.",
    "pagerank": "Important by its own links and by the links of its neighbours.",
}

with tab2:
    st.subheader("Five centrality measures")
    st.dataframe(
        centralities.style.background_gradient(cmap="Blues").format("{:.3f}"),
        use_container_width=True,
    )
    measure = st.selectbox("Measure to rank", list(MEANING), key="rank_measure")
    st.info(f"**{measure.capitalize()}**: {MEANING[measure]}")
    st.bar_chart(centralities[measure].sort_values(ascending=False))

# ---------- 3. Conservation ----------
with tab3:
    gene = st.selectbox("Protein", selected)
    aln = get_alignment(gene)
    rows, species = aln["alignment"], aln["species"]

    st.metric("Family conservation score", f"{cons.loc[gene, 'conservation']:.3f}")
    st.caption(f"{len(rows)} sequences, {len(rows[0])} columns. Maximum possible = {log2(20):.2f}.")

    width = 60
    lines = []
    for start in range(0, len(rows[0]), width):
        for sp, row in zip(species, rows):
            lines.append(f"{sp:<10}{row[start:start + width]}")
        lines.append("")
    st.code("\n".join(lines), language=None)

    per_column = []
    for i in range(len(rows[0])):
        col = [r[i] for r in rows]
        gap_fraction = col.count("-") / len(col)
        per_column.append(log2(20) - column_entropy(col) if gap_fraction <= 0.5 else float("nan"))
    st.write("Conservation per column (gaps > 50% left blank):")
    st.line_chart(pd.Series(per_column, name="log2(20) - entropy"))

with tab4:
    st.write("Coming in part B.")