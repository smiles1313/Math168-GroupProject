# Comparing Top 10 diseases between both networks (using degree & strength)
important_diseases.txt

1. Disease_symptom network is more connected than Disease_gene network.
 The symptom network generally has more connections and higher cumulative edge weights. 

 Interpretation: This suggests that diseases share documented symptoms more extensively than they share documented genetic associations in Hetionet. Although, this may also reflect differences in how extensively genes and symptoms are annotated in Hetionet, rather than an inherent biological difference.


2. High degree and high strength identify different diseases
 Degree measures how many other diseases a disease is connected to.
 Strength measures the sum of its edge weights, or its total similarity to neighboring diseases.

 Gene network example:
 - Breast cancer has the highest degree (121), but its strength is only 3.8064.
 - Atherosclerosis has a lower degree (100), but the highest strength (4.9174).

 Symptom network example:
 - Anemia has the highest degree (126), but its strength is 9.6869.
 - Sarcoma has a slightly lower degree (119), but the highest strength (14.0958).

 Interpretation: A disease can share features with many other diseases without having particularly high similarity to each one. Conversely, another disease can have fewer connections but stronger overall similarity to its neighbors.


3. Highly connected diseases
 Diseases with high degree and strength.
 Several common, complex, or multifactorial diseases appear among the most connected diseases. Examples:
 - Breast cancer
 - Hypertension
 - Obesity
 - Alzheimer's disease

 Interpretation: The highly connectedness of these diseases may be due to sharing biological associations with many other conditions because they involve multiple genes, pathways, or clinical manifestations. 

4. Clustering of related diseases 
 Groups of related diseases appear highly clustered. Examples:
 - Cancer subtypes: vaginal, fallopian tube, larynx, gallbladder, appendix, and intestinal cancers.
 - Inflammatory/autoimmune conditions: rheumatoid arthritis, systemic lupus erythematosus, psoriatic arthritis, and psoriasis.
 - Gastrointestinal conditions: Crohn's disease, ulcerative colitis, other intestinal diseases.
 
 Interpretation: This patern suggests that diseases within related clinical or anatomical categories may share biological features with one another.


5. Sparsely connected diseases
 Some diseases have no connections in one or both networks. Examples:
 - Nasal cavity cancer
 - Tracheal cancer
 - Ileum cancer
 - Jejunal cancer
 Interpretation: May reflect limited or missing annotations in Hetionet instead of an actual absence of shared biological characteristics.
 Highlights how our networks' structure depends on the data it comes from.


--------------------------------------------------------------------------------------------------------------------------------------------

# Degree distribution ccdf plots
- The log-log ccdf plots of both networks (Disease_Gene and Disease_Symptom) exhibit a downward-curving pattern rather than a linear trend. This suggests that the degree distributions do not follow a clear power-law pattern. Instead, the curves indicate that the number of highly connected diseases decreases as degree increases, with a relatively rapid decay in the upper tail.






