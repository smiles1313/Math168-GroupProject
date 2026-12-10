# Comparing disease similarity networks

I compared disease similarity based on shared genes with similarity based on shared symptoms. The main question my analysis aimed to answer was whether diseases that looked similar in one network also looked similar in the other.

This analysis uses the networks already constructed for our group project and checks their values against the original Hetionet association data.

## Approach

- **Use the same diseases in both networks.** I included the 131 diseases with at least one recorded gene association and one recorded symptom association. This keeps the comparison centered on diseases that are represented in both datasets. 
- **Compare disease pairings.** For each of the 8,515 disease pairs, I compared its gene-based and symptom-based Jaccard similarity scores. Jaccard measures shared features relative to the total number of distinct features associated with either disease. I used Spearman correlation to check whether pairs with greater gene similarity also tended to have greater symptom similarity.
- **Compare disease groups.** I used weighted Louvain to find communities in each network, then used adjusted Rand index (ARI) to compare the groupings. The primary run included all positive similarities, with resolution 1 and random seed 0.
- **Check how impactful the choices are.** I repeated the community analysis using shared-feature counts instead of Jaccard weights. I also checked different random seeds and thresholds for removing weaker edges.

## Results

| Comparison | Result |
|---|---:|
| Gene versus symptom Jaccard scores: Spearman correlation | 0.232 |
| Gene versus symptom communities using Jaccard weights: ARI | 0.120 |
| Gene versus symptom communities using shared-count weights: ARI | 0.220 |

The pairwise comparison shows a modest positive relationship: diseases with greater proportional gene overlap tended to also have greater proportional symptom overlap, but the rankings differed noticeably.

The community comparison also showed limited agreement in the main Jaccard run. Using shared-count weights produced greater agreement in the baseline comparison, showing that the way we weight connections can impact the results.

## Limitations

These results describe patterns in the recorded associations, which are incomplete and uneven across diseases. Community assignments also depend on the algorithm and its settings. A higher ARI means greater agreement between two groupings, but does not establish that either grouping is actually biologically correct.

The correlation is descriptive. Because different disease pairs can share the same disease, they are not independent observations. Thus, an ordinary independent-pair significance test was not used. 

## Files

- `compare_networks.py`: comparisons, figures, and sensitivity checks.
- `audit_results.py`: separate arithmetic checks against the input data.
- `requirements.txt`: package versions used for this analysis.
- `results/`: two report figures, disease memberships, comparison and
  sensitivity tables, exclusions, and numerical summaries.
- `.gitignore`: keeps additional generated files out of commits.

## Running the analysis

From the main group repository folder, run:

```powershell
python -m pip install -r william_analysis/requirements.txt
python william_analysis/compare_networks.py --repo .
python william_analysis/audit_results.py --repo .
```

Run the comparison script before the audit. It generates the detailed files needed for the checks and updates the saved results. The original input files are read without being changed.

## Acknowledgements

The analysis builds on the group's network construction in `networkScripts`, saved
networks in `network_outputs`, and coverage checks in `yifan_analysis`.

