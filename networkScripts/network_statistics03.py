
import numpy as np
import pandas as pd
import networkx as nx
from pathlib import Path

OUTPUT_DIR = Path("network_outputs")
STATS_DIR = OUTPUT_DIR / "statistics"
STATS_DIR.mkdir(parents=True, exist_ok=True)

# Load networks
G_gene = nx.read_graphml(OUTPUT_DIR / "disease_gene_network.graphml")
G_symptom = nx.read_graphml(OUTPUT_DIR / "disease_symptom_network.graphml")

#---------------- Calculate statistics for networks ----------------
def calculate_statistics(G, label):
    degrees = dict(G.degree())
    strengths = dict(G.degree(weight="weight"))
    components = list(nx.connected_components(G))
    clustering = nx.clustering(G)
    weighted_clustering = nx.clustering(G, weight="weight")

    summary = {
        "Network": label,
        "Nodes": G.number_of_nodes(),
        "Edges": G.number_of_edges(),
        "Density": nx.density(G),
        "Average degree": np.mean(list(degrees.values())),
        "Average strength": np.mean(list(strengths.values())),
        "Average clustering": np.mean(list(clustering.values())),
        "Average weighted clustering": np.mean(list(weighted_clustering.values())),
        "Connected components": len(components),
        "Largest component": max(map(len, components))
    }

    # Disease-level statistics
    node_stats = pd.DataFrame({
        "disease_id": list(degrees.keys()),
        "degree": list(degrees.values()),
        "strength": [strengths[n] for n in degrees],
        "clustering": [clustering[n] for n in degrees],
        "weighted_clustering": [weighted_clustering[n] for n in degrees]
    })

    # Save disease-level statistics to a .csv file
    node_stats.to_csv(STATS_DIR / f"{label}_disease_statistics.csv", index=False)

    return summary


results = [calculate_statistics(G_gene, "disease_gene"), calculate_statistics(G_symptom, "disease_symptom")]
summary_df = pd.DataFrame(results)
summary_df.to_csv(STATS_DIR / "network_summary.csv", index=False)

print(summary_df.to_string(index=False))
print("\nStatistics saved to:", STATS_DIR)
