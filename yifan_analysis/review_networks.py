"""Audit the uploaded similarity outputs and extract interpretable disease pairs.

Run: python review_networks.py --repo /path/to/Math168-GroupProject-main
Requires numpy, pandas, scipy, networkx. Does not change the original project.
"""
from pathlib import Path
import argparse
import hashlib
import json
import numpy as np
import pandas as pd
import scipy.sparse as sp
import networkx as nx

CASES = [
    ("psoriasis", "DOID:8893", "DOID:9008"),
    ("inflammatory_bowel_disease", "DOID:8577", "DOID:8778"),
    ("missing_gene_coverage", "DOID:10153", "DOID:13499"),
    ("small_gene_sets", "DOID:11239", "DOID:1245"),
]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repo", type=Path, required=True)
    p.add_argument("--out", type=Path, default=Path(__file__).resolve().parent / "results")
    args = p.parse_args()
    repo, out = args.repo.resolve(), args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    hetmat = repo / "hetionet-v1.0.hetmat"
    outputs = repo / "sophia_analysis" / "network_outputs"
    if not outputs.is_dir():
        outputs = repo / "network_outputs"
    consumed = []

    def track(path):
        consumed.append(path)
        return path

    diseases = pd.read_csv(track(hetmat / "nodes/Disease.tsv"), sep="\t", dtype={"identifier": str})
    assert diseases.position.tolist() == list(range(len(diseases)))
    ids = diseases.identifier.tolist()
    names = diseases.name.tolist()
    index = {identifier: i for i, identifier in enumerate(ids)}
    assert len(index) == len(ids)
    metadata = pd.read_csv(track(outputs / "disease_node_metadata.csv"), dtype={"identifier": str})
    pd.testing.assert_frame_equal(diseases, metadata)
    published = pd.read_csv(track(outputs / "statistics/network_summary.csv")).set_index("Network")
    summaries, isolates, shared_rows = [], [], []
    case_rows = {label: {"case": label, "disease_1_id": d1, "disease_1": names[index[d1]],
                         "disease_2_id": d2, "disease_2": names[index[d2]]}
                 for label, d1, d2 in CASES}
    coverage = diseases.rename(columns={"identifier": "disease_id", "name": "disease"}).copy()
    checks = {}

    for kind, node_type, edge_type in [("gene", "Gene", "DaG"), ("symptom", "Symptom", "DpS")]:
        label = "disease_" + kind
        features = pd.read_csv(track(hetmat / f"nodes/{node_type}.tsv"), sep="\t", dtype={"identifier": str})
        assert features.position.tolist() == list(range(len(features)))
        B = sp.load_npz(track(hetmat / f"edges/{edge_type}.sparse.npz")).tocsr()
        assert B.shape == (len(diseases), len(features))
        assert B.has_canonical_format and np.all(B.data == 1)
        sets = [set(B.indices[B.indptr[i]:B.indptr[i + 1]]) for i in range(B.shape[0])]
        counts = np.array([len(s) for s in sets], dtype=int)
        coverage[kind + "_count"] = counts
        # Set operations give an independent check of the matrix-product implementation.
        shared = np.array([[len(a & b) for b in sets] for a in sets], dtype=int)
        union = counts[:, None] + counts[None, :] - shared
        expected = np.divide(shared, union, out=np.zeros(union.shape), where=union > 0)
        np.fill_diagonal(expected, 0)
        stored = sp.load_npz(track(outputs / f"npz/{label}_similarity.npz")).toarray()
        stored_shared = sp.load_npz(track(outputs / f"npz/{label}_shared.npz")).toarray()
        np.testing.assert_array_equal(stored_shared, shared)
        np.testing.assert_allclose(stored, expected, rtol=0, atol=0)
        G = nx.read_graphml(track(outputs / f"GraphML/{label}_network.graphml"))
        assert not G.is_directed() and not G.is_multigraph()
        assert set(G) == set(ids) and nx.number_of_selfloops(G) == 0
        assert all(G.nodes[d]["name"] == names[i] for i, d in enumerate(ids))
        np.testing.assert_allclose(nx.to_numpy_array(G, nodelist=ids, weight="weight"), expected, rtol=0, atol=0)
        edges = pd.read_csv(track(outputs / f"GraphML/{label}_edges.csv"))
        edge_keys = [tuple(sorted((u, v))) for u, v in zip(edges.source, edges.target)]
        assert len(set(edge_keys)) == len(edges) == G.number_of_edges()
        assert set(edge_keys) == {tuple(sorted((u, v))) for u, v in G.edges()}
        np.testing.assert_allclose(edges.similarity,
                                   [G[u][v]["weight"] for u, v in zip(edges.source, edges.target)],
                                   rtol=0, atol=1e-14)
        degrees = dict(G.degree())
        strengths = dict(G.degree(weight="weight"))
        cluster = nx.clustering(G)
        weighted_cluster = nx.clustering(G, weight="weight")
        components = list(nx.connected_components(G))
        row = {"Network": label, "Nodes": len(G), "Edges": G.number_of_edges(),
               "Density": nx.density(G), "Average degree": np.mean(list(degrees.values())),
               "Average strength": np.mean(list(strengths.values())),
               "Average clustering": np.mean(list(cluster.values())),
               "Average weighted clustering": np.mean(list(weighted_cluster.values())),
               "Connected components": len(components), "Largest component": max(map(len, components))}
        for metric, value in row.items():
            if metric != "Network":
                np.testing.assert_allclose(published.loc[label, metric], value, rtol=0, atol=1e-12)
        node_stats = pd.read_csv(track(outputs / f"statistics/{label}_disease_statistics.csv")).set_index("disease_id")
        assert node_stats.index.is_unique and set(node_stats.index) == set(ids)
        for field, mapping in [("degree", degrees), ("strength", strengths), ("clustering", cluster),
                               ("weighted_clustering", weighted_cluster)]:
            np.testing.assert_allclose(node_stats.loc[ids, field], [mapping[d] for d in ids], rtol=0, atol=1e-12)
        row["Edges at plotting threshold >= 0.1"] = sum(w["weight"] >= 0.1 for _, _, w in G.edges(data=True))
        summaries.append(row)
        checks[kind] = {"max_jaccard_absolute_error": float(np.max(np.abs(expected - stored))),
                        "shared_counts_exact": True, "graphml_exact": True, "edge_csv_matches": True,
                        "network_and_node_statistics_match": True}
        for disease_id in nx.isolates(G):
            i = index[disease_id]
            isolates.append({"network": label, "disease_id": disease_id, "disease": names[i],
                             "raw_association_count": int(counts[i]),
                             "reason": "no recorded associations" if counts[i] == 0 else "no shared features with another disease"})

        top = []
        for i in range(len(ids)):
            for j in range(i + 1, len(ids)):
                if expected[i, j] > 0:
                    top.append({"disease_1_id": ids[i], "disease_1": names[i], "disease_2_id": ids[j],
                                "disease_2": names[j], "jaccard": expected[i, j], "shared": shared[i, j],
                                "union": union[i, j], "count_1": counts[i], "count_2": counts[j]})
        pd.DataFrame(top).sort_values(["jaccard", "disease_1_id", "disease_2_id"], ascending=[False, True, True]).head(20).to_csv(out / f"top20_{kind}_pairs.csv", index=False)

        for case, d1, d2 in CASES:
            i, j = index[d1], index[d2]
            row = case_rows[case]
            row.update({f"{kind}_count_1": int(counts[i]), f"{kind}_count_2": int(counts[j]),
                        f"{kind}_shared": int(shared[i, j]), f"{kind}_union": int(union[i, j]),
                        f"{kind}_jaccard_stored": float(expected[i, j]),
                        f"{kind}_both_have_data": bool(counts[i] > 0 and counts[j] > 0),
                        f"{kind}_jaccard_defined": bool(union[i, j] > 0)})
            for position in sorted(sets[i] & sets[j]):
                f = features.iloc[position]
                shared_rows.append({"case": case, "feature_type": node_type, "feature_id": f.identifier,
                                    "feature_name": f["name"], "feature_matrix_position": position})

    coverage["has_both"] = (coverage.gene_count > 0) & (coverage.symptom_count > 0)
    pd.DataFrame(summaries).to_csv(out / "verified_network_summary.csv", index=False)
    pd.DataFrame(case_rows.values()).to_csv(out / "selected_disease_pairs.csv", index=False)
    pd.DataFrame(shared_rows).to_csv(out / "selected_pair_shared_features.csv", index=False)
    pd.DataFrame(isolates).to_csv(out / "isolated_diseases.csv", index=False)
    coverage.to_csv(out / "disease_coverage.csv", index=False)
    checks["common_covered_diseases"] = int(coverage.has_both.sum())
    checks["scope"] = "Uploaded archive; saved matrices, GraphML, edge lists, metadata and summary/node statistics. No community analysis is performed."
    checks["input_sha256"] = {str(path.relative_to(repo)): hashlib.sha256(path.read_bytes()).hexdigest()
                              for path in consumed}
    (out / "verification.json").write_text(json.dumps(checks, indent=2) + "\n")
    print("PASS: independent set-based recomputation agrees with all saved numerical outputs.")
    print(pd.DataFrame(summaries)[["Network", "Nodes", "Edges", "Connected components", "Largest component", "Edges at plotting threshold >= 0.1"]].to_string(index=False))
    print("Diseases covered in both modalities:", checks["common_covered_diseases"])
    print("Selected pairs, shared feature evidence, coverage and provenance saved to", out)


if __name__ == "__main__":
    main()
