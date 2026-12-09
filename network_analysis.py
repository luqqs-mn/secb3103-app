import networkx as nx
import pandas as pd


def generate_network(dataframe, proteins=None):
    """Build an undirected NetworkX graph from the STRING interaction table.
    Edge attribute 'score' = STRING combined score.
    If proteins is given, every protein is a node, even one with no edges."""
    G = nx.Graph()
    if proteins is not None:
        G.add_nodes_from(proteins)
    for _, row in dataframe.iterrows():
        G.add_edge(row["preferredName_A"], row["preferredName_B"], score=row["score"])
    return G


def get_centralities(network_graph):
    """Five centrality measures for every protein, as a DataFrame."""
    G = network_graph
    try:
        eigen = nx.eigenvector_centrality(G, max_iter=1000)
    except nx.PowerIterationFailedConvergence:
        eigen = nx.eigenvector_centrality_numpy(G)

    table = pd.DataFrame({
        "degree": nx.degree_centrality(G),
        "betweenness": nx.betweenness_centrality(G),
        "closeness": nx.closeness_centrality(G),
        "eigenvector": eigen,
        "pagerank": nx.pagerank(G),
    })
    table.index.name = "gene"
    return table


if __name__ == "__main__":
    from data_retrieval import retrieve_network
    from pipeline import load_selected

    proteins = load_selected()
    G = generate_network(retrieve_network(proteins), proteins)
    print("nodes:", G.number_of_nodes(), "edges:", G.number_of_edges())
    print(get_centralities(G).sort_values("degree", ascending=False).round(3))