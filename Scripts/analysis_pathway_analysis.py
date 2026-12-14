import json
import numpy
import pandas as pd
import zipfile
import imp
import os
imp.load_source('graviton', 'Scripts/Functions/graviton.py')
imp.load_source('pathway_an', 'Scripts/Functions/pathway_analysis_functions.py')

import graviton
import pathway_an

degs  = pd.read_csv(snakemake.input[0], sep= ",")

type = "GSEA"
organism = snakemake.params.organism[0]
print(organism)
key = ""
if key == "":
    print("Getting session key...")
    key = graviton.getSession(organism)
    print("Key: {}".format(key))
mrnaCategories = snakemake.params.categories

degs.fillna('NoSubset', inplace=True)
degs['subset_group'] = degs['subset_group'].astype(str)

degs['subset_group'].replace('9.0', '9', inplace=True)
degs['subset_group'].replace('4.0', '4', inplace=True)
print(degs)

celltypes = list(set(degs["celltype"]))
comparisons = list(set(degs["contrast"]))

genes_up = degs[(degs["avg_log2FC"] > 0)]
genes_down = degs[(degs["avg_log2FC"] < 0)]

results_genes_up = pathway_an.getPathwayForGenelist(genes_up, key, organism, mrnaCategories, snakemake.log[0])
results_genes_down = pathway_an.getPathwayForGenelist(genes_down, key, organism, mrnaCategories,snakemake.log[0])
results_genes_all = pathway_an.getPathwayForGenelist(degs, key, organism, mrnaCategories,snakemake.log[0])

if os.path.isfile("genes_pathway.txt"):
    os.remove("genes_pathway.txt")
if os.path.isfile("mrnaAllSamples.gsea.zip"):
    os.remove("mrnaAllSamples.gsea.zip")

if results_genes_up is not None: 
	results_genes_up.to_csv(snakemake.output[0])
if results_genes_down is not None: 
	results_genes_down.to_csv(snakemake.output[1])
if results_genes_all is not None: 
	results_genes_all.to_csv(snakemake.output[2])		
