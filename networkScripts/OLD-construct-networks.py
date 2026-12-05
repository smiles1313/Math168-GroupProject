import numpy as np
import pandas as pd
import scipy.sparse as sp
import networkx as nx
import matplotlib.pyplot as plt

from pathlib import Path

# Directory with HetMat archive - change to match your path if does not already
DATA_DIR = Path("hetionet-v1.0.hetmat")
NODE_DIR = DATA_DIR / "nodes"
EDGE_DIR = DATA_DIR / "edges"

# Load node tables
diseases = pd.read_csv(NODE_DIR / "Disease.tsv", sep="\t")
genes = pd.read_csv(NODE_DIR / "Gene.tsv", sep="\t")
symptoms = pd.read_csv(NODE_DIR / "Symptom.tsv", sep="\t")

# Load sparse adjacency matrices
DaG = sp.load_npz(EDGE_DIR / "DaG.sparse.npz")  # Disease-associates-Gene
DpS = sp.load_npz(EDGE_DIR / "DpS.sparse.npz")  # Disease-presents-Symptom


#---------------- Constructing Networks Function ----------------
def construct_similarity_network(B, method="jaccard"):
    # Convert to binary incidence matrix
    B = B.copy()
    B = B.astype(np.int32)  # to ensure integer multiplication, not bools
    B.data = np.ones_like(B.data)

    # Number of shared features between each disease pair
    shared = (B @ B.T).toarray()

    # Number of features associated with each disease
    feature_counts = np.asarray(B.sum(axis=1)).flatten()

    # Jaccard similarity
    denominator = (
        feature_counts[:, None]
        + feature_counts[None, :]
        - shared
    )

    similarity = np.divide(
        shared,
        denominator,
        out=np.zeros_like(shared, dtype=float),
        where=denominator != 0
    )

    # Remove self-loops
    np.fill_diagonal(similarity, 0)

    return similarity, shared


# Similarity networks
DaG_similarity, DaG_shared = construct_similarity_network(DaG)
DpS_similarity, DpS_shared = construct_similarity_network(DpS)

# NetworkX graphs
G_gene = nx.from_numpy_array(DaG_similarity)
G_symptom = nx.from_numpy_array(DpS_similarity)

print("Disease-gene network:", G_gene.number_of_nodes(), "nodes")
print("Disease-symptom network:", G_symptom.number_of_nodes(), "nodes")
print("Gene network edges:", G_gene.number_of_edges())
print("Symptom network edges:", G_symptom.number_of_edges())

print("\n", diseases.columns)
print(diseases.head())
print("Disease table:", len(diseases))
print("DaG rows:", DaG.shape[0])
print("DpS rows:", DpS.shape[0])

#---------------- Network Statistics ----------------
def network_statistics(G, label):

    print(f"\n{label}")
    print("-" * 40)

    print("Nodes:", G.number_of_nodes())
    print("Edges:", G.number_of_edges())
    print("Density:", nx.density(G))

    degrees = dict(G.degree())
    strengths = dict(G.degree(weight="weight"))

    print("Average degree:",
          np.mean(list(degrees.values())))

    print("Average strength:",
          np.mean(list(strengths.values())))

    print("Average clustering:",
          nx.average_clustering(G))

    print("Weighted clustering:",
          nx.average_clustering(G, weight="weight"))

    components = list(nx.connected_components(G))

    print("Connected components:", len(components))

    print("Largest component:",
          max(len(c) for c in components))

    return degrees, strengths, components


# Network Statistics of the two graphs
gene_degrees, gene_strengths, gene_components = (network_statistics(G_gene, "Disease-Gene Network"))
symptom_degrees, symptom_strengths, symptom_components = (network_statistics(G_symptom, "Disease-Symptom Network"))

print("\n Disease columns: ", diseases.columns)
print("Disease head: ", diseases.head())

# identify nodes
disease_ids = diseases["identifier"].astype(str).tolist()
disease_names = diseases["name"].tolist()

mapping = {
    i: disease_ids[i]
    for i in range(len(disease_ids))
}

nx.relabel_nodes(G_gene, mapping, copy=False)
nx.relabel_nodes(G_symptom, mapping, copy=False)

# Add disease names as node attributes
for i, disease_id in enumerate(disease_ids):
    G_gene.nodes[disease_id]["name"] = str(disease_names[i])
    G_symptom.nodes[disease_id]["name"] = str(disease_names[i])


# Save into files 
OUTPUT_DIR = Path("disease_networks")
OUTPUT_DIR.mkdir(exist_ok=True)

# 1. Save GraphML files
nx.write_graphml(
    G_gene,
    OUTPUT_DIR / "disease_gene_network.graphml"
)

nx.write_graphml(
    G_symptom,
    OUTPUT_DIR / "disease_symptom_network.graphml"
)

# 2. Save edge lists as CSV
pd.DataFrame(
    [(u, v, d["weight"]) for u, v, d in G_gene.edges(data=True)],
    columns=["source", "target", "similarity"]
).to_csv(OUTPUT_DIR / "disease_gene_edges.csv", index=False)

pd.DataFrame(
    [(u, v, d["weight"]) for u, v, d in G_symptom.edges(data=True)],
    columns=["source", "target", "similarity"]
).to_csv(OUTPUT_DIR / "disease_symptom_edges.csv", index=False)

# 3. Save original similarity matrices
sp.save_npz(
    OUTPUT_DIR / "disease_gene_similarity.npz",
    sp.csr_matrix(DaG_similarity)
)

sp.save_npz(
    OUTPUT_DIR / "disease_symptom_similarity.npz",
    sp.csr_matrix(DpS_similarity)
)

# 4. Save disease ID/name mapping
diseases[["identifier", "name"]].to_csv(
    OUTPUT_DIR / "disease_node_metadata.csv",
    index=False
)

print("Networks saved to:", OUTPUT_DIR.resolve())