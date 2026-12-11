# Biological interpretation

Of the 137 diseases in Hetionet, 134 had at least one recorded gene association and 133 had at least one recorded symptom. We used the 131 diseases with both types of records to compare the two similarity networks.

Crohn’s disease and ulcerative colitis shared 46 of 195 distinct associated genes (Jaccard = 0.236), including IL23R and IL12B. Across the two diseases, 16 of 34 recorded symptoms were shared (Jaccard = 0.471), including abdominal pain and diarrhea. The gene overlap fits the finding by Jostins et al. (2012) that many susceptibility loci contribute to both forms of inflammatory bowel disease. Psoriasis and psoriatic arthritis also shared IL23R and IL12B. Of the 26 genes recorded for psoriatic arthritis, 23 were also associated with psoriasis. Their Jaccard score was 23/95 = 0.242 because psoriasis had many additional recorded genes. Stuart et al. (2015) found differences in the strength of genetic associations between cutaneous-only psoriasis and psoriatic arthritis, a distinction that our binary gene records cannot capture.

All four diseases fell together in both weighted Louvain partitions. They belonged to gene community 2 (33 diseases) and symptom community 1 (51 diseases). Only 17 diseases belonged to both of these groups. The four examples therefore identify a shared subset within two groups whose membership differs substantially. Across all 131 diseases, agreement between the gene and symptom partitions was limited (adjusted Rand index = 0.120). The literature helps explain these selected cases. Assigning a biological label to either entire community would require examining its other members.

## Data limitations

Missing records and small feature sets affect how the similarities can be interpreted. Ileum cancer and jejunal cancer shared four of eight recorded symptoms, but neither had any recorded genes. Their gene Jaccard ratio has an empty denominator. Both diseases were excluded from the cross-network comparison. Uneven coverage also matters among included diseases. Appendix cancer and vulva cancer shared just two of eight distinct recorded genes (KRT7 and KRT20), yet their gene score of 0.250 exceeded the 0.236 for Crohn’s disease and ulcerative colitis, which shared 46 genes. Reporting the underlying counts alongside the score makes that difference visible.

## References

Jostins, L., et al. (2012). Host–microbe interactions have shaped the genetic architecture of inflammatory bowel disease. Nature, 491, 119–124. https://doi.org/10.1038/nature11582

Stuart, P. E., et al. (2015). Genome-wide Association Analysis of Psoriatic Arthritis and Cutaneous Psoriasis Reveals Differences in Their Genetic Architecture. American Journal of Human Genetics, 97, 816–836. https://doi.org/10.1016/j.ajhg.2015.10.019
