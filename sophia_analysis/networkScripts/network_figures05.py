
import networkx as nx
import matplotlib.pyplot as plt
import pandas as pd
from io import StringIO
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent.parent
OUTPUT_DIR = BASE_DIR / "network_outputs"

GRAPHML_DIR = OUTPUT_DIR / "GraphML"
FIGURE_DIR = OUTPUT_DIR / "figures"
FIGURE_DIR.mkdir(parents=True, exist_ok=True)

# Load networks
G_gene = nx.read_graphml(GRAPHML_DIR / "disease_gene_network.graphml")
G_symptom = nx.read_graphml(GRAPHML_DIR / "disease_symptom_network.graphml")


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

#---------------- CCDF Log-Log Degree Distribution Visualizations (Plots) ----------------
def plot_degree_ccdf(G, title, filename):
    degrees = [d for _, d in G.degree()]

    # Calculate P(K >= k)
    unique_degrees = sorted(set(degrees))
    ccdf = [
        sum(d >= k for d in degrees) / len(degrees)
        for k in unique_degrees
    ]

    # Remove zero degrees (log(0) is undefined)
    data = [(k, p) for k, p in zip(unique_degrees, ccdf) if k > 0]

    x, y = zip(*data)

    # Plot
    plt.figure(figsize=(8, 5))
    plt.loglog(x, y, marker="o", linestyle="none", markersize=5)

    plt.xlabel("Degree (log scale)")
    plt.ylabel("P(K ≥ k) (log scale)")
    plt.title(title)
    plt.grid(True, which="both", alpha=0.3)
    plt.tight_layout()
    
    # Save images
    plt.savefig(FIGURE_DIR / filename, dpi=300, bbox_inches="tight")
    plt.savefig(
        FIGURE_DIR / filename.replace(".png", ".pdf"),
        bbox_inches="tight"
    )
    plt.show()
    plt.close()


#---------------- Bar chart Top 10 diseases (by degree and strength) ----------------
def plot_top_diseases(metric, filename):
    report_file = OUTPUT_DIR / "statistics" / "important_diseases.txt"
    lines = report_file.read_text(encoding="utf-8").splitlines()

    networks = {
        "Disease-Gene": "DISEASE-GENE NETWORK",
        "Disease-Symptom": "DISEASE-SYMPTOM NETWORK"
    }

    section_names = {
        "degree": "Top 10 diseases by degree",
        "strength": "Top 10 diseases by strength"
    }

    section_name = section_names[metric]
    fig, axes = plt.subplots(1, 2, figsize=(16, 7))

    for ax, (network_label, network_heading) in zip(axes, networks.items()):
        # Locate the ranking section
        network_index = lines.index(network_heading)
        section_index = lines.index(section_name, network_index)

        # Extract the table
        start = section_index + 2
        end = start

        while end < len(lines) and lines[end].strip():
            end += 1

        table_text = "\n".join(lines[start:end])
        df = pd.read_fwf(StringIO(table_text))

        # Sort so highest value appears at the top
        df = df.sort_values(metric, ascending=True)

        # Plot horizontal bars
        ax.barh(df["disease_name"], df[metric])
        ax.set_title(network_label)
        ax.set_xlabel(metric.capitalize())
        ax.set_ylabel("Disease")
        ax.grid(axis="x", alpha=0.3)

    fig.suptitle(f"Top 10 Diseases by {metric.capitalize()}", fontsize=15)
    plt.tight_layout()
    plt.savefig(FIGURE_DIR / filename, dpi=300, bbox_inches="tight")
    plt.savefig(FIGURE_DIR / filename.replace(".png", ".pdf"), bbox_inches="tight")
    plt.show()
    plt.close()




#-----------------------------------------------------------------------------
# # Generate figures - call the functions
# plot_network(G_gene, "Disease-Gene Similarity Network", "disease_gene_network.png")
# plot_network(G_symptom, "Disease-Symptom Similarity Network", "disease_symptom_network.png")

# plot_degree_distribution(G_gene, "Disease-Gene Network Degree Distribution", "disease_gene_degree.png")
# plot_degree_distribution(G_symptom, "Disease-Symptom Network Degree Distribution", "disease_symptom_degree.png")

# plot_top_diseases("degree", "top_10_diseases_by_degree.png")
# plot_top_diseases("strength", "top_10_diseases_by_strength.png")

plot_degree_ccdf(G_gene, "Disease-Gene Network Degree CCDF","disease_gene_degree_ccdf.png")
plot_degree_ccdf(G_symptom, "Disease-Symptom Network Degree CCDF", "disease_symptom_degree_ccdf.png")