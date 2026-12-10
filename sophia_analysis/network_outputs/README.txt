# Can load the two networks with their respective .npz files into your Python file using:
    variableName = sp.load_npz("path where .npz file is found")


# "figures" folder contains plots/images
# "statistics" folder contains main statistics for the two networks
# "npz" contains the PROJECTED disease-disease networks (weighted & undirected)
    Original disease-gene & disease-symptom (UNWEIGHTED & undirected) graphs are given by hetionet as:
        DaG.sparse.npz
        DpS.sparse.npz
    --> Note: these were given in the hetionet dataset with edges represented by boolean values (0/1 or True/False). 
              So, cannot get WEIGHTED & undirected original networks from these.    

# npz/*_shared.npz files contains how many genes/symptoms two diseases share  
# npz/*_similarity.npz files contains Jaccard similarities between diseases (based on gene/symptom)
        --> WEIGHT associations 


# "graphml" contains results from save_networks.py 
    (which uses the GraphML networks, and saves relevant info as:
        disease_gene_edges.csv
        disease_symptom_edges.csv
    )
