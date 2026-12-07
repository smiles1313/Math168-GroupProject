# Disease similarities and data limitations

Draft for the group report. Numerical results below were recomputed from the uploaded Hetionet matrices and checked against the saved network outputs. The two biological examples were selected for illustration; they are not an unbiased validation sample or evidence of detected communities.

## Selected disease pairs

| Disease pair | Shared genes / union | Gene Jaccard | Shared symptoms / union | Symptom Jaccard |
|---|---:|---:|---:|---:|
| Psoriasis – psoriatic arthritis | 23 / 95 | 0.2421 | 6 / 25 | 0.2400 |
| Ulcerative colitis – Crohn disease | 46 / 195 | 0.2359 | 16 / 34 | 0.4706 |
| Appendix cancer – vulva cancer | 2 / 8 | 0.2500 | 0 / 11 | 0.0000 |
| Ileum cancer – jejunal cancer | 0 / 0 | Undefined; stored as 0 | 4 / 8 | 0.5000 |

### Psoriasis and psoriatic arthritis

Psoriasis and psoriatic arthritis have 92 and 26 recorded gene associations, respectively, with 23 shared genes. Their gene Jaccard similarity is therefore 23/(92 + 26 − 23) = 0.2421. Shared genes include IL12B, IL23R, IL23A, HLA-B, and HLA-C. Stuart et al. [1] reported both genetic similarities and differences between psoriatic arthritis and cutaneous-only psoriasis. Our observed overlap is consistent with this literature, although the Hetionet psoriasis node is not restricted to the paper's cutaneous-only subgroup. The diseases also share six recorded symptoms, giving a symptom Jaccard similarity of 0.2400. These examples support biological plausibility, without establishing identical disease mechanisms. Notice that 23 of the smaller set's 26 genes overlap: a Jaccard value of 0.2421 is not the percentage of that smaller set shared.

### Ulcerative colitis and Crohn disease

Ulcerative colitis and Crohn disease have 121 and 120 recorded gene associations, including 46 shared genes, for a gene Jaccard similarity of 0.2359. Their shared genes include IL23R, IL12B, and TNF. Both are forms of inflammatory bowel disease, and Jostins et al. [2] found substantial shared genetic susceptibility between them. They also share 16 of 34 distinct recorded symptoms, giving a symptom Jaccard similarity of 0.4706. Shared symptom labels include diarrhea, abdominal pain, and fever. This pair illustrates overlap in both networks. The two scores summarize different feature sets and should not be treated as directly comparable measures of biological effect size.

## Data limitations

**Missing information is not negative biological evidence.** Only 131 of the 137 diseases have at least one gene association and at least one symptom association. For example, ileum cancer and jejunal cancer have no recorded gene associations. Their gene-set union is empty, so the usual Jaccard ratio is undefined; the current implementation stores zero by convention. Their symptom similarity is 0.5000. This apparent discrepancy cannot establish that the diseases have different genetic mechanisms. A proposed approach is to restrict direct gene-versus-symptom comparisons to the same 131 covered diseases and report the six exclusions. This filtering has not yet been applied to the uploaded network outputs, and it would not resolve uneven coverage among the remaining diseases.

**Small feature sets can produce large similarity scores.** Appendix cancer and vulva cancer have four and six recorded genes, respectively. Sharing just KRT7 and KRT20 gives a Jaccard similarity of 2/8 = 0.2500, the second-highest positive gene similarity in these outputs. This exceeds the ulcerative colitis–Crohn score despite far fewer shared genes. A high rank alone is therefore insufficient to infer a shared mechanism. Reporting shared counts and feature-set sizes alongside Jaccard scores makes this limitation visible.

**Similarity is not causality or independent validation.** Disease–gene associations do not by themselves establish causal genes. Common symptom labels can also contribute to overlap without being specific to a disease. The literature provides context for selected examples; independence from the evidence underlying Hetionet has not been established. These examples do not demonstrate general predictive accuracy or validate communities.

## Network definitions and remaining work

The uploaded graphs contain all 137 diseases and every positive Jaccard edge: 4,551 gene-based edges and 5,672 symptom-based edges. The network summary and degree histograms use these full graphs. The network drawings instead retain edges with Jaccard similarity at least 0.1, leaving 153 and 1,661 edges, respectively. Figure captions should state this threshold and distinguish the displayed graphs from the graphs used for reported statistics.

The upload contains no community assignments. Biological interpretation of communities remains pending. Once these are available, the analysis should identify which network, node set, threshold, and community-detection settings produced each partition. Connected components and visually separated groups in a drawing should not be presented as detected communities.

## References

1. Stuart, P. E., et al. (2015). Genome-wide Association Analysis of Psoriatic Arthritis and Cutaneous Psoriasis Reveals Differences in Their Genetic Architecture. *American Journal of Human Genetics*, 97(6), 816–836. [https://doi.org/10.1016/j.ajhg.2015.10.019](https://doi.org/10.1016/j.ajhg.2015.10.019). [Open full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC4678416/).
2. Jostins, L., et al. (2012). Host–microbe interactions have shaped the genetic architecture of inflammatory bowel disease. *Nature*, 491, 119–124. [https://doi.org/10.1038/nature11582](https://doi.org/10.1038/nature11582). [Open full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC3491803/).

Numerical evidence is in `results/selected_disease_pairs.csv` and `results/selected_pair_shared_features.csv`. Disease and feature identifiers are retained for reproducibility.
