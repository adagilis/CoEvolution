using Phylo
using FLoops
using DataFrames
using Statistics
using HypothesisTests
using CSV
using ProgressMeter
using Term
using Term.Tables
using Arrow
import Term: tprint

include("Phylo_utilities.jl")
include("Stats_utilities.jl") 
"""
    calculate_ERC(gene1,gene2,species_tree;cutoff=5) → [cor,p-value]
Function which takes two gene trees and a species tree, and returns the Evolutionary Rate Correlation between the two genes.
ERC is defined as the correlation of relativized evolutionary rates between two trees. We use the approach as defined by Clark, with the default cutoff of 5 chosen based on Steenwyk et al.

Important notes: I think this approach has more to give. There are definitely issues with discounting branches above an arbitrary rate threshold - rapidly evolving genes can get dropped entirely.
Similarly, I don't perform the z-transform as done in both prior approaches because it's simply redundant (cov(zx,zy)=cor(x,y)=cov(x,y)=cor(zx,zy)).

In short - there's definitely more to develop this approach, but we're sticking to published methods here for simplicity.
"""

#Moved erc calculations to a new function called by either all clades or subclade options
function erc_loop(rates_1, rates_2, cutoff, min_edges)
    kept_edges = intersect(findall(<(cutoff), rates_1), findall(<(cutoff), rates_2))
    if length(kept_edges) > min_edges
        corTest = CorrelationTest(rates_1[kept_edges], rates_2[kept_edges])
        r = corTest.r
        fERC = fisher_trans(r, length(kept_edges))
        pval = pvalue(corTest)
    else
        # Too few edges with values below cutoff
        r = missing
        fERC = missing
        pval = missing
    end
    return (n_edges = length(kept_edges), r = r, fERC = fERC, pval = pval)
end

#Added a positional argument
function calculate_ERC(id1, id2, tree1, tree2, species_tree::RootedTree; cutoff=5, min_shared=3, min_edges=4, subclades=nothing)
    template = deepcopy(species_tree)
    gene1 = deepcopy(tree1)
    gene2 = deepcopy(tree2)
    tips_both = tip_overlap(gene1, gene2)
    shared_tips = length(tips_both)
    #Makes an empty df
    ERC_statistics = DataFrame(i=Any[], j=Any[], sample=Any[], n_edges=Any[], r=Any[], fERC=Any[], pval=Any[], shared_tips=Any[])
    #Keeps the df empty and quits
    if length(tips_both) < min_shared
        push!(ERC_statistics, (id1, id2, "all_shared", 0, missing, missing, missing, length(tips_both)))
        return ERC_statistics
    end

    #Otherwise runs through the orignial if-else
    keeptips!(template, tips_both)
    keeptips!(gene1, tips_both)
    keeptips!(gene2, tips_both)
    scale_rates = breakdown_tree(template)
    rename!(scale_rates, :bl => :bl_sp)
    branches_1 = breakdown_tree(gene1)
    branches_1 = branches_1[findall(branches_1.bl .> 0), :]
    rename!(branches_1, :bl => :bl_1)
    branches_2 = breakdown_tree(gene2)
    branches_2 = branches_2[findall(branches_2.bl .> 0), :]
    rename!(branches_2, :bl => :bl_2)
    all_branches = innerjoin(innerjoin(scale_rates, branches_1, on=:node), branches_2, on=:node)
    dropmissing!(all_branches)
    rates_1 = all_branches[:, "bl_1"] ./ all_branches[:, "bl_sp"]
    rates_2 = all_branches[:, "bl_2"] ./ all_branches[:, "bl_sp"]

    #Calls the erc_loop function always and stores output in df
    erc_stats = erc_loop(rates_1, rates_2, cutoff, min_edges)
    push!(ERC_statistics, (id1, id2, "all_shared", erc_stats.n_edges, erc_stats.r, erc_stats.fERC, erc_stats.pval, length(tips_both)))

    #Calls the erc_loop for each subclade if provided. Accepts any number of comma separated vectors as subclades. 
    if subclades !== nothing
        for (i, c) in enumerate(subclades)
            #Numbers subclades by order given. Drawing subclade names from the argument would be better but I cannot figure out how.
            subclade_name, tips = ("clade$i", collect(c))
            #Within subclade tips_both for each pair of gene trees
            subclade_tips = intersect(tips, tips_both)
            #Using the same min_shared argument for now even though the sample size halves or worse. 
            if length(subclade_tips) >= min_shared
                #Subsets branches to just those included in the subclade
                keep = findall(n -> issubset(strip.(split(n, ",")), subclade_tips), all_branches.node)
                #Loops through subset branches... 
                erc_stats = erc_loop(rates_1[keep], rates_2[keep], cutoff, min_edges)
            #Keeps the subclade rows empty and quits.
            else
                erc_stats = (n_edges = 0, r = missing, fERC = missing, pval = missing)
            end
            #Adds however many subclade rows to the output df
            push!(ERC_statistics, (id1, id2, subclade_name, erc_stats.n_edges, erc_stats.r, erc_stats.fERC, erc_stats.pval, length(subclade_tips)))
        end
    end
    #Outputs df. This breaks other functions expecting a dict. 
    return ERC_statistics
end

"""
    runERC_files(trees,species_tree) → DataFrame{[i,j,branches,cor,p-value]}
Calculate a set of ERC values given a list of gene trees `trees` and a species tree `species_tree`. Returns DataFrame object with five columns. 
"""
function runERC_files(trees,species_tree;cutoff=5,min_shared=3,min_edges=4)
    tprint("{blue}fERC score calculation:{/blue}")
    println("Using "*string(Threads.nthreads())*" threads.")
    num_comp = binomial(length(trees),2)
    println("Will be performing "*@green(string(num_comp))*" comparisons.")
    total = collect(1:num_comp)
    local ERC_res=DataFrame(missings(Float64,num_comp,7),[:i,:j,:n_edges,:r,:fERC,:pval,:shared_tips])
    ERC_res.i = reduce(vcat,[repeat([x],inner=length(trees)-x) for x in 1:length(trees)])
    ERC_res.j = reduce(vcat,[collect(x:length(trees)) for x in 2:length(trees)])
    p = Progress(num_comp,desc="Calculating ERC scores:",showspeed=true)
    @floop ThreadedEx() for index in total
        i = ERC_res.i[index]
        j = ERC_res.j[index]
        try
            ERC_res[index,:] = calculate_ERC(i,j,read_tree(trees[i])read_tree(trees[j]),species_tree;cutoff=cutoff,min_shared=min_shared,min_edges=min_edges)
        catch
            #If this happens - something went wrong! Worth thinking about returning something other than missing to identify these cases
            ERC_res[index,:] = Dict(:i => i,:j => j,:n_edges =>missing,:r => missing,:fERC=>missing,:pval =>missing,:shared_tips=>missing)
        end
        next!(p)
    end
    return(ERC_res)
end


"""
    runERC_collection(trees,species_tree::Phylo;cutoff=5) -> DataTable[i,j,edges_kept,r2,pval]
calculates ERC values using the `calculate_ERC` function for all pairs of trees in the trees object.
"""
function runERC_collection(trees,species_tree;cutoff=5,min_shared=3)
    tprint("{blue}fERC score calculation:{/blue}")
    println("Using "*string(Threads.nthreads())*" threads.")
    num_comp = binomial(length(trees),2)
    println("Will be performing "*@green(string(num_comp))*" comparisons.")
    num_comp = binomial(length(trees),2)
    total = collect(1:num_comp)
    local ERC_res=DataFrame(missings(Float64,num_comp,7),[:i,:j,:n_edges,:r,:fERC,:pval,:shared_tips])
    ERC_res.i = reduce(vcat,[repeat([x],inner=length(trees)-x) for x in 1:length(trees)])
    ERC_res.j = reduce(vcat,[collect(x:length(trees)) for x in 2:length(trees)])
    p = Progress(num_comp,desc="Calculating ERC scores:",showspeed=true)
    @floop ThreadedEx() for index in total
        i = ERC_res.i[index]
        j = ERC_res.j[index]
        try
            ERC_res[index,:] = calculate_ERC(i,j,trees[i],trees[j],species_tree;cutoff=cutoff,min_shared=min_shared)
        catch
            #If this happens - something went wrong! Worth thinking about returning something other than missing to identify these cases
            ERC_res[index,:] = Dict(:i => i,:j => j,:n_edges =>missing,:r => missing,:fERC=>missing,:pval =>missing,:shared_tips=>missing)
        end
        next!(p)
    end
    return(ERC_res) 
end


"""
    function fisher_trans(r,n_edges)-> fisher transformed correlation value
"""
function fisher_trans(r,n_edges)
    return atanh(r) * sqrt(n_edges-3)
end

"""
    function specificity(i,j)-> returns weighted strenght of an interaction.
        Defined as frac{2*fERC_{ij}}{sum_if ERC_{ij} sum_j + fERC_{ij}} 
        Represents how much of the significant fERC signal between these two genes is unique to them.
        Meant to filter out cases where strong interactions with hub genes dominate outputs of analyses - 
        in some cases we may be more interested in less strong signals of evolution that represent more of 
        the co-evolutionary signal for the pair of genes together.

        Note that this could also be calculated using the degree of each gene, without ascribing weights based on fERC.
        That would be, in some ways, more accurately called specificity, but I needed a quick function name.
"""
function specificity(a,b,sigERC)
    sum_a = sum(sigERC.fERC[sigERC.i .==a .|| sigERC.j .==a])
    sum_b = sum(sigERC.fERC[sigERC.i .==b .|| sigERC.j .==b])
    val = sigERC.fERC[sigERC.gid .== join(sort([a,b]),"_")]
    return(2*val/(sum_a+sum_b))
end
