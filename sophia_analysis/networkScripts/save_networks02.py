
import pandas as pd
import networkx as nx
from pathlib import Path

OUTPUT_DIR = Path("network_outputs")
OUTPUT_DIR.mkdir(exist_ok=True)

# Load GraphML for the two networks
G_gene = nx.read_graphml(OUTPUT_DIR / "disease_gene_network.graphml")
G_symptom = nx.read_graphml(OUTPUT_DIR / "disease_symptom_network.graphml")


# Export edge lists
def save_edge_list(G, filename):
    edges = [
        (u, v, data["weight"])
        for u, v, data in G.edges(data=True)
    ]

    df = pd.DataFrame(
        edges,
        columns=["source", "target", "similarity"]
    )

    df.to_csv(OUTPUT_DIR / filename, index=False)

save_edge_list(G_gene, "disease_gene_edges.csv")
save_edge_list(G_symptom, "disease_symptom_edges.csv")
