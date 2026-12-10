
import networkx as nx
import matplotlib.pyplot as plt
from pathlib import Path

OUTPUT_DIR = Path("network_outputs")
FIGURE_DIR = OUTPUT_DIR / "figures"
FIGURE_DIR.mkdir(parents=True, exist_ok=True)

# Load networks
G_gene = nx.read_graphml(OUTPUT_DIR / "disease_gene_network.graphml")
G_symptom = nx.read_graphml(OUTPUT_DIR / "disease_symptom_network.graphml")


#---------------- Network Visualizations (Plots) ----------------
def plot_network(G, title, filename, threshold=0.1):

    # Keep all nodes, but only stronger edges
    H = nx.Graph()
    H.add_nodes_from(G.nodes(data=True))

    for u, v, data in G.edges(data=True):
        if float(data["weight"]) >= threshold:
            H.add_edge(u, v, weight=float(data["weight"]))

    pos = nx.spring_layout(H, seed=42, weight="weight", iterations=100)
    weights = [H[u][v]["weight"] for u, v in H.edges()]
    widths = [0.5 + 5 * w for w in weights]

    plt.figure(figsize=(12, 9))

    nx.draw_networkx_nodes(
        H,
        pos,
        node_size=50,
        alpha=0.8
    )

    nx.draw_networkx_edges(
        H,
        pos,
        width=widths,
        alpha=0.3
    )

    plt.title(title)
    plt.axis("off")
    plt.tight_layout()

    # Save plots to separate files
    plt.savefig(FIGURE_DIR / filename, dpi=300, bbox_inches="tight")
    plt.savefig(FIGURE_DIR / filename.replace(".png", ".pdf"), bbox_inches="tight")

    plt.show()
    plt.close()

    print(filename, "| Nodes:", H.number_of_nodes(), "| Edges:", H.number_of_edges())



#---------------- Degree Distribution Visualizations (Plots) ----------------
def plot_degree_distribution(G, title, filename):
    degrees = [d for _, d in G.degree()]

    plt.figure(figsize=(8, 5))
    plt.hist(degrees, bins=40)
    plt.xlabel("Degree")
    plt.ylabel("Number of diseases")
    plt.title(title)
    plt.tight_layout()

    # Save plot to separate file
    plt.savefig(FIGURE_DIR / filename, dpi=300, bbox_inches="tight")

    plt.show()
    plt.close()


# Generate figures - call the functions
plot_network(G_gene, "Disease-Gene Similarity Network", "disease_gene_network.png")
plot_network(G_symptom, "Disease-Symptom Similarity Network", "disease_symptom_network.png")

plot_degree_distribution(G_gene, "Disease-Gene Network Degree Distribution", "disease_gene_degree.png")
plot_degree_distribution(G_symptom, "Disease-Symptom Network Degree Distribution", "disease_symptom_degree.png")
