# Data checks and biological interpretation

This folder contains checks of the supplied disease similarity networks and draft interpretations for selected disease pairs. The original network construction and input data remain elsewhere in the repository.

## Files

- `biological_interpretation.md`: draft biological interpretation, limitations, and references. Community interpretation is pending.
- `review_networks.py`: independent checks of Jaccard similarities, shared-feature counts, graph exports, and summary/node statistics.
- `results/disease_coverage.csv`: gene and symptom association counts for all diseases.
- `results/isolated_diseases.csv`: isolated diseases and whether they lack recorded associations or simply share no features with other diseases.
- `results/selected_disease_pairs.csv`: counts, scores, and coverage flags for the four illustrative pairs.
- `results/selected_pair_shared_features.csv`: shared gene/symptom identifiers and names for those pairs.
- `results/verified_network_summary.csv`: verified full-network statistics and edge counts at the plotting threshold.

## Reproduce

With this folder placed in the repository root, run from that root:

```bash
python -m pip install numpy pandas scipy networkx
python yifan_analysis/review_networks.py --repo .
```

The script expects the uploaded layout: `hetionet-v1.0.hetmat/`, `network_outputs/GraphML/`, `network_outputs/npz/`, and `network_outputs/statistics/`. It only reads the original project files and writes results beside the script. It also generates optional top-20 pair lists and a verification log, which are not included in this minimal upload package.

## Interpretation notes

The checked graphs retain 137 diseases and all positive Jaccard edges. Only 131 diseases have both gene and symptom associations; restricting direct comparisons to those diseases is a proposal, not a completed change. Network drawings use Jaccard >= 0.1, while the supplied statistics use all positive edges. Empty gene sets must not be interpreted as evidence of biological dissimilarity. The selected examples are illustrative, not independent validation or community findings.

The checks refer to the supplied network outputs. Rerun them if those outputs change. No new community partition is computed here.
