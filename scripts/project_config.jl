

#We define a bunch of constants here that are automatically evaluated by the Pipeline.qmd blocks.
using DrWatson
@quickactivate 

#Set these values for your own analysis. Taxon can be given as plain-text, but use ncbi taxon ids when possible.
const taxon = "Diptera"
const data_dir = datadir("dipterans/") #The default place for all of the files, but give the absolute path of wherever data is meant to go otherwise.
#Specify the focal species for the analysis.
const focal= "D_melanogaster"
#Specify an outgroup - necessary for ASTRAL-IV to adequately make a species tree.
const outgroup_ncbi_id = "Ctenocephalides felis"
const outgroup = "C_felis"
include(srcdir("Stats_utilities.jl"))
include(srcdir("Phylo_utilities.jl"))