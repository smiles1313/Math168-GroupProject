
import numpy as np
import pandas as pd
import scipy.sparse as sp
import networkx as nx
from pathlib import Path

# Paths
DATA_DIR = Path("hetionet-v1.0.hetmat")
NODE_DIR = DATA_DIR / "nodes"
EDGE_DIR = DATA_DIR / "edges"

OUTPUT_DIR = Path("network_outputs")
OUTPUT_DIR.mkdir(exist_ok=True)


# Load data
diseases = pd.read_csv(NODE_DIR / "Disease.tsv", sep="\t")
DaG = sp.load_npz(EDGE_DIR / "DaG.sparse.npz")
DpS = sp.load_npz(EDGE_DIR / "DpS.sparse.npz")

#---------------- Construct Jaccard similarity networks ----------------
def construct_similarity_network(B):

    # Convert Boolean matrix to integer incidence matrix
    B = B.astype(np.int32)

    # Count shared features between disease pairs
    shared = (B @ B.T).toarray()

    # Number of features per disease
    counts = np.asarray(B.sum(axis=1)).flatten()

    # Calculate Jaccard similarity
    denominator = (
        counts[:, None] +
        counts[None, :] -
        shared
    )

    similarity = np.divide(
        shared,
        denominator,
        out=np.zeros_like(denominator, dtype=float),
        where=denominator != 0
    )

    # Remove self-similarity
    np.fill_diagonal(similarity, 0)

    return similarity, shared


DaG_similarity, DaG_shared = construct_similarity_network(DaG)
DpS_similarity, DpS_shared = construct_similarity_network(DpS)


# Make NetworkX graphs
G_gene = nx.from_numpy_array(DaG_similarity)
G_symptom = nx.from_numpy_array(DpS_similarity)


# Relabel nodes with disease identifiers
disease_ids = diseases["identifier"].astype(str).tolist()
disease_names = diseases["name"].astype(str).tolist()

mapping = {
    i: disease_ids[i]
    for i in range(len(disease_ids))
}
G_gene = nx.relabel_nodes(G_gene, mapping)
G_symptom = nx.relabel_nodes(G_symptom, mapping)


# Add disease names as node attributes
for i, disease_id in enumerate(disease_ids):
    G_gene.nodes[disease_id]["name"] = disease_names[i]
    G_symptom.nodes[disease_id]["name"] = disease_names[i]


#-------------------- Save everything to use in other scripts ----------------------
# Save graphs
nx.write_graphml(G_gene, OUTPUT_DIR / "disease_gene_network.graphml")
nx.write_graphml(G_symptom, OUTPUT_DIR / "disease_symptom_network.graphml")

# Save similarity and shared-feature matrices
sp.save_npz(OUTPUT_DIR / "disease_gene_similarity.npz", sp.csr_matrix(DaG_similarity))
sp.save_npz(OUTPUT_DIR / "disease_symptom_similarity.npz", sp.csr_matrix(DpS_similarity))
sp.save_npz(OUTPUT_DIR / "disease_gene_shared.npz", sp.csr_matrix(DaG_shared))
sp.save_npz(OUTPUT_DIR / "disease_symptom_shared.npz", sp.csr_matrix(DpS_shared))

# Save disease metadata
diseases.to_csv(OUTPUT_DIR / "disease_node_metadata.csv", index=False)



# -------------------- Summary ------------------------
print("\nDisease-gene network:")
print("Nodes:", G_gene.number_of_nodes())
print("Edges:", G_gene.number_of_edges())

print("\nDisease-symptom network:")
print("Nodes:", G_symptom.number_of_nodes())
print("Edges:", G_symptom.number_of_edges())

# print("\nFiles saved to:", OUTPUT_DIR.resolve())
