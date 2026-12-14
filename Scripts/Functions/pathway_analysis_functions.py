import numpy
import traceback
import imp
import pandas as pd
import zipfile
import sys
import os

def combinePathways(filename):
	dfs = pd.DataFrame()
	files = ["GO_-_Biological_Process.txt", "GO_-_Cellular_Component.txt", "GO_-_Molecular_Function.txt", "KEGG_-_Pathways.txt", "Pfam_-_Protein_families.txt", "Reactome_-_Pathways.txt"]
	zf = zipfile.ZipFile(filename) 

	for curr_file in files: 
		try: 
			df = pd.read_csv(zf.open(curr_file), sep="\t")
		except: 
			continue

		df = df[df["P-value"] < 0.05]
		df["Category"] = curr_file

		if (dfs.size == 0): 
			dfs = df
		else: 
			dfs = pd.concat([dfs, df])
	return dfs

def getPathwayAnalysisGSEA(degs, key, organism, mrnaCategories, logfile):
	degs["-log10_p_adj"] = -numpy.log10(degs["p_val_adj"])
	degs["abs_logFC"] = abs(degs["avg_log2FC"])

	degs.sort_values(by=['-log10_p_adj', 'abs_logFC'], ascending=False)
	
	numpy.savetxt(r'genes_pathway.txt', degs["genes"], fmt='%s', delimiter = "\t")
	print(degs)
	if degs["gene"].size <=2:
		return pd.DataFrame()
	
	try: 
		scores = graviton.uploadFile(key, "genes_pathway.txt", organism)
		if os.path.isfile("genes_pathway.txt"):
			os.remove("genes_pathway.txt")
	except: 
		if os.path.isfile("genes_pathway.txt"):
			os.remove("genes_pathway.txt")
		return pd.DataFrame()
	graviton.setupEnrichment(key, 'gsea', scores["id"], mrnaCategories)
	print(degs)
	print(scores)
	try: 
		result = (graviton.runJob(key)['enrichment']['id'])
	except: 
		f = open(logfile, "a")
		print(set(degs["celltype"]))
		error_message = ("Failed here: " + str(set(degs["celltype"])) + " " + str(set(degs["contrast"]))+ " " + str(set(degs["subset_group"])))
		print(error_message)
		f.write(error_message)
		f.close()
		return pd.DataFrame()
	graviton.downloadResult(key, result, 'mrnaAllSamples.gsea.zip')
	
	dfs = combinePathways("mrnaAllSamples.gsea.zip")
	if os.path.isfile("mrnaAllSamples.gsea.zip"):
		os.remove("mrnaAllSamples.gsea.zip")
	return dfs

def getPathwayForGenelist(gene_list, key, organism, mrnaCategories, logfile):
	print(gene_list)
	pathway_results = []
	for celltype in set(gene_list["celltype"]): 
		for comparison in set(gene_list["contrast"]): 
			for s_gr in set(gene_list["subset_group"]):
				degs_to_test = gene_list[(gene_list["celltype"] == celltype) & (gene_list["contrast"] == comparison) & (gene_list["subset_group"] == s_gr)]
				dfs = getPathwayAnalysisGSEA(degs_to_test, key, organism, mrnaCategories, logfile)
				if (len(dfs)>0): 
					dfs['celltype'] = celltype
					dfs['contrast'] = comparison
					dfs['subset_group'] = s_gr
					pathway_results.append(dfs)
				print("hiho")
				print(celltype)
	pathway_results = pd.concat(pathway_results)
	return(pathway_results)

