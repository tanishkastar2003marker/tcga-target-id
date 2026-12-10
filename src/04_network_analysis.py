"""STRING protein-protein interaction network of top DE genes + hub analysis."""
import io, time
import requests
import numpy as np, pandas as pd
import networkx as nx
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

STRING = "https://string-db.org/api"
SPECIES = 9606      # human
MIN_SCORE = 700     # high-confidence interactions (0-1000)
TOP_N = 300         # top DE genes to seed the network

def string_network(genes):
    # POST to handle many identifiers
    r = requests.post(f"{STRING}/tsv/network",
                      data={"identifiers": "%0d".join(genes),
                            "species": SPECIES, "required_score": MIN_SCORE,
                            "caller_identity": "egfr_target_id_portfolio"},
                      timeout=120)
    r.raise_for_status()
    return pd.read_csv(io.StringIO(r.text), sep="\t")

def main():
    de = pd.read_csv("data/de_results.csv")
    sig = de[de.significant].copy().sort_values("padj")
    up = sig[sig.direction=="up"].head(TOP_N//2).gene.tolist()
    down = sig[sig.direction=="down"].head(TOP_N//2).gene.tolist()
    seeds = up + down
    print(f"seeding STRING with {len(up)} up + {len(down)} down DE genes")

    net = string_network(seeds)
    edges = net[["preferredName_A","preferredName_B","score"]].dropna()
    print(f"high-confidence edges (score>={MIN_SCORE/1000}): {len(edges)}")

    G = nx.Graph()
    for _, e in edges.iterrows():
        G.add_edge(e.preferredName_A, e.preferredName_B, weight=e.score)
    # keep largest connected component for layout clarity
    if G.number_of_nodes() == 0:
        print("empty network"); return
    lcc = max(nx.connected_components(G), key=len)
    H = G.subgraph(lcc).copy()
    print(f"network: {G.number_of_nodes()} nodes / {G.number_of_edges()} edges; "
          f"largest component {H.number_of_nodes()} nodes")

    deg = dict(G.degree())
    btw = nx.betweenness_centrality(G)
    lfc = dict(zip(de.gene, de.log2FC))
    padj = dict(zip(de.gene, de.padj))
    hubs = pd.DataFrame({
        "gene": list(deg.keys()),
        "degree": [deg[g] for g in deg],
        "betweenness": [btw.get(g,0) for g in deg],
        "log2FC": [lfc.get(g, np.nan) for g in deg],
        "padj": [padj.get(g, np.nan) for g in deg],
    }).sort_values(["degree","betweenness"], ascending=False)
    hubs.to_csv("data/network_hubs.csv", index=False)
    print("\nTop 15 hub genes:")
    print(hubs.head(15).to_string(index=False))

    # plot
    plt.figure(figsize=(12,12))
    pos = nx.spring_layout(H, k=0.4, seed=42, iterations=60)
    sizes = [60 + 40*deg[n] for n in H.nodes()]
    colors = [lfc.get(n,0) for n in H.nodes()]
    nx.draw_networkx_edges(H, pos, alpha=0.2, width=0.6)
    nodes = nx.draw_networkx_nodes(H, pos, node_size=sizes, node_color=colors,
                                   cmap="RdBu_r", vmin=-3, vmax=3)
    top_lbl = hubs[hubs.gene.isin(H.nodes())].head(25).gene.tolist()
    nx.draw_networkx_labels(H, pos, labels={n:n for n in top_lbl}, font_size=8)
    plt.colorbar(nodes, label="log2FC (tumor/normal)", fraction=0.03)
    plt.title("STRING PPI network of top DE genes (node size = degree)")
    plt.axis("off"); plt.tight_layout()
    plt.savefig("results/string_network.png", dpi=150); plt.close()

if __name__ == "__main__":
    main()
