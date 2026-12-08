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
using TidierDB
using Memoize
using JLD2
import Term: tprint


struct ERCWorkspace
    sp_rates::Dict{UInt128, Float64}
    g1_rates::Dict{UInt128, Float64}
    g2_rates::Dict{UInt128, Float64}
end

ERCWorkspace() = ERCWorkspace(
    Dict{UInt128, Float64}(),
    Dict{UInt128, Float64}(),
    Dict{UInt128, Float64}()
)

include("Phylo_utilities.jl")
include("Stats_utilities.jl") 
"""
    calculate_ERC(id1,id2,gene1,gene2,species_tree;cutoff=5) → [cor,p-value]
Function which takes two gene trees and a species tree, and returns the Evolutionary Rate Correlation between the two genes.
ERC is defined as the correlation of relativized evolutionary rates between two trees. We use the approach as defined by Clark, with the default cutoff of 5 chosen based on Steenwyk et al.

Important notes: I think this approach has more to give. There are definitely issues with discounting branches above an arbitrary rate threshold - rapidly evolving genes can get dropped entirely.
Similarly, I don't perform the z-transform as done in both prior approaches because it's simply redundant (cov(zx,zy)=cor(x,y)=cov(x,y)=cor(zx,zy)).

In short - there's definitely more to develop this approach, but we're sticking to published methods here for simplicity.
"""
function calculate_ERC(tree1::RootedTree,tree2::RootedTree,species_tree::RootedTree;cutoff=5,min_shared=3,min_edges=4,clade=[],clade_label="all")
    tips_both = tip_overlap(tree1,tree2)
    shared_tips = length(tips_both)
    if(length(tips_both) < min_shared)
    #Insufficient edge overlap
            return((subclade="all",
                    n_edges=missing,
                    r = missing,
                    fERC = missing,
                    pval = missing,
                    shared_tips = shared_tips))
    end

    gene1 = deepcopy(tree1)
    gene2 = deepcopy(tree2)
    template = deepcopy(species_tree)
    keeptips!(species_tree,tips_both)
    keeptips!(tree1,tips_both)
    keeptips!(tree2,tips_both)        
    scale_rates = breakdown_tree(template)
    rename!(scale_rates,:bl => :bl_sp)
    branches_1 = breakdown_tree(gene1)
    branches_1 = branches_1[findall(branches_1.bl .> 0),:]
    rename!(branches_1,:bl => :bl_1)
    branches_2 = breakdown_tree(gene2)
    branches_2 = branches_2[findall(branches_2.bl .> 0),:]
    rename!(branches_2,:bl => :bl_2)
    all_branches = innerjoin(innerjoin(scale_rates,branches_1,on=:node),branches_2,on=:node)
    dropmissing!(all_branches)
    rates_1 = all_branches[:,"bl_1"] ./ all_branches[:,"bl_sp"] 
    rates_2 = all_branches[:,"bl_2"] ./ all_branches[:,"bl_sp"]

    kept_edges = intersect(findall(<(cutoff),rates_1),findall(<(cutoff),rates_2))
    if(length(kept_edges)>min_edges)
        corTest = CorrelationTest(rates_1[kept_edges],rates_2[kept_edges])
        r = corTest.r
        fERC = fisher_trans(r,length(kept_edges))
        pval = pvalue(corTest)
    else 
        #Too few edges with values below cutoff
        r = missing
        fERC = missing
        pval = missing
    end

    return((subclade="all",n_edges=length(kept_edges),r = r,fERC = fERC,pval = pval,shared_tips = shared_tips))
end

function calculate_ERC_bittree(
    tree1::BitTree,
    tree2::BitTree,
    species_tree::BitTree,
    ws::ERCWorkspace = ERCWorkspace();
    cutoff::Real = 5,
    min_shared::Int = 3,
    min_edges::Int = 4,
    clade_label::String = "all"
)
    # Replaces tip_overlap(tree1, tree2) + length(tips_both)
    shared_mask = tree1.mask & tree2.mask & species_tree.mask
    shared_tips = count_ones(shared_mask)

    if shared_tips < min_shared
        return (
            subclade = clade_label,
            n_edges = 0,
            r = missing,
            fERC = missing,
            pval = missing,
            shared_tips = shared_tips
        )
    end

    # adds the induced tree branch lengths to the workspace.
    project_rates!(ws.sp_rates, species_tree, shared_mask)
    project_rates!(ws.g1_rates, tree1, shared_mask)
    project_rates!(ws.g2_rates, tree2, shared_mask)

    # Initialize vectors based on largest potential size
    rates1 = Vector{Float64}()   
    rates2 = Vector{Float64}()
    max_size = minimum([length(ws.sp_rates),length(ws.g1_rates),length(ws.g2_rates)])

    sizehint!(rates1,max_size)
    sizehint!(rates2,max_size)

    for (clade_mask, bl_sp) in ws.sp_rates
        bl_sp <= 0.0 && continue  # guard against zero-length species branches
        branch_1 = get(ws.g1_rates, clade_mask, NaN)
        if !isnan(branch_1)
            branch_2 = get(ws.g2_rates, clade_mask, NaN)
            if !isnan(branch_2)
                rate1 = branch_1 / bl_sp
                rate2 = branch_2 / bl_sp
                if rate1 < cutoff && rate2 < cutoff
                    push!(rates1,rate1)
                    push!(rates2,rate2)
                end
            end
        end
    end
    n_edges = length(rates2)

    if n_edges > min_edges
        r = cor(rates1,rates2)
        fERC = fisher_trans(r, n_edges)
        if abs(r) == 1.0
            pval = 0.0
        else
            df = n_edges - 2
            t_stat = abs(r) * sqrt(df / (1.0 - r^2))
            pval = 2.0 * ccdf(TDist(df), t_stat)
        end
    else
        r = missing
        fERC = missing
        pval = missing
    end

    return (
        subclade = clade_label,
        n_edges = n_edges,
        r = r,
        fERC = fERC,
        pval = pval,
        shared_tips = shared_tips
    )
end

"""
    runERC_files(trees,species_tree) → DataFrame{[i,j,branches,cor,p-value]}
Calculate a set of ERC values given a list of gene trees `trees` and a species tree `species_tree`. Returns DataFrame object with five columns. 
"""
function runERC_files(trees::Vector{String},species_tree::RootedTree,out_path::AbstractString;cutoff=5,min_shared=3,min_edges=4,clades::Vector{String}=[""],clade_labels::Vector{String}=["all"],chunk_size=50_000)
    tprint("{blue}fERC score calculation:{/blue}")
    println("Using "*string(Threads.nthreads())*" threads.")
    num_comp = binomial(length(trees),2)
    println("Will be performing "*@green(string(num_comp))*" comparisons.")
    gene_names = replace.(basename.(trees),".treefile"=>"")
    n_trees = length(trees)
    pairs = [(i, j) for i in 1:(n_trees - 1) for j in (i + 1):n_trees]
    isdir(out_path) || mkdir(out_path)
    tip_idx = nothing
    # If bittrees don't exist in outpath, make them. Otherwise load them.
    if isfile(out_path*"bittrees.jld2")
        load(out_path*"bittrees.jld2") 
    end
    #Check if tip_idx is correct (either loaded or built)
    if tip_idx != build_species_index([species_tree])
        @assert length(getleafnames(species_tree))<129
        println("No bittrees found and <128 taxa, calculating.")
        tip_idx = build_species_index([species_tree])
        bittrees = @showprogress [to_bittree(read_tree(t),tip_idx) for t in trees]
        species_bittree = to_bittree(species_tree,tip_idx)    
        save(out_path*"bittrees.jld2",Dict(:tip_idx=>tip_idx,:bittrees=>bittrees,:species_bittree=>species_bittree))
    end
    # Pre-calculate bit-trees for all clades
    if clades != [""]
        clade_bittrees = Vector{BitTree}()
        sizehint!(clade_bittrees,length(clades))
        for c in clades
            tmp_tree = deepcopy(species_tree)
            keeptips!(species_tree,c)
            push!(clade_bittrees,to_bittree(tmp_tree,tip_idx))
        end
        #and append a value to the labels so that an "all" comparison is automatically generated
        clade_labels = ["all",clade_labels]
    end
    # The actual computation
    p = Progress(num_comp,desc="Calculating ERC scores:",showspeed=true)
    chunks = Iterators.partition(pairs, chunk_size)
    rows_per_pair = 1+length(clades)
    write_lock = ReentrantLock()
    open(Arrow.Writer, out_path*"ERC.arrow") do writer
        
        @floop ThreadedEx() for chunk in chunks
            cap = length(chunk) * rows_per_pair
            ws = ERCWorkspace()
            # column-wise additions to Arrow are faster, so this is easier.
            col_i           = sizehint!(String[], cap)
            col_j           = sizehint!(String[], cap)
            col_subclade    = sizehint!(Union{String, Missing}[], cap)
            col_n_edges     = sizehint!(Union{Float64, Missing}[], cap)
            col_r           = sizehint!(Union{Float64, Missing}[], cap)
            col_fERC        = sizehint!(Union{Float64, Missing}[], cap)
            col_pval        = sizehint!(Union{Float64, Missing}[], cap)
            col_shared_tips = sizehint!(Union{Float64, Missing}[], cap)

            for (i, j) in chunk
                gi, gj = gene_names[i], gene_names[j]
                for x in eachindex(clade_labels)
                    if(clades[x]!="")
                        subtree = clade_bittrees[x]
                    else
                        subtree = species_bittree
                    end
                    try                     
                        res = calculate_ERC_bittree(
                            bittrees[i],
                            bittrees[j], 
                            subtree,
                            ws;
                            cutoff=cutoff, 
                            min_shared=min_shared, 
                            min_edges=min_edges, 
                            clade_label=clade_labels[x]
                        )
                        push!(col_i, gi)
                        push!(col_j, gj)
                        push!(col_subclade, res.subclade)
                        push!(col_n_edges, res.n_edges)
                        push!(col_r, res.r)
                        push!(col_fERC, res.fERC)
                        push!(col_pval, res.pval)
                        push!(col_shared_tips, res.shared_tips)

                        catch
                            push!(col_i, gi)
                            push!(col_j, gj)
                            push!(col_subclade, missing)
                            push!(col_n_edges, missing)
                            push!(col_r, missing)
                            push!(col_fERC, missing)
                            push!(col_pval, missing)
                            push!(col_shared_tips, missing)
                    end
                end
                next!(p)
            end

            chunk_table = (
                i = col_i,
                j = col_j,
                subclade = col_subclade,
                n_edges = col_n_edges,
                r = col_r,
                fERC = col_fERC,
                pval = col_pval,
                shared_tips = col_shared_tips
            )

            lock(write_lock) do
                Arrow.write(writer, chunk_table)
            end
        end
    end
    return out_path
end


"""
    runERC_collection(trees,species_tree::Phylo;cutoff=5) -> DataTable[i,j,edges_kept,r2,pval]
calculates ERC values using the `calculate_ERC` function for all pairs of trees in the trees object.
"""
function runERC_collection(trees::Vector{RootedTree},species_tree::RootedTree;cutoff=5,min_shared=3)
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
function fisher_trans(r::Float64,n_edges::Int)
    return atanh(r) * sqrt(n_edges-3)
end

"""
    function meanERC(db_table) -> meanfERC::Float64
Quick helper function to get the value of fERC for an ERC table. memoized since it's used in other calls, saving the db lookup every time.
"""
@memoize function meanERC(db_table)
    erc = @chain db_table begin; 
        @select(fERC); 
        @collect; 
    end
    return(mean(erc[:,1]))
end


"""
    function meanERC(i,db_table) -> meanfERC::Float64
Quick helper function to get the value of fERC for an ERC table for all interactions involving gene i. memoized since it's used in other calls, saving the db lookup every time.
"""
@memoize function meanERC(i,db_table)
    erc = @eval @chain db_table begin; 
        @filter(i == !!i || j == !!i)
        @select(fERC); 
        @collect;
    end 
    return(mean(erc[:,1]))
end

"""
    function rERC(i,j)-> rERC
        Returns the residual deviation from the additive expectation for an interaction, given by
            rERC_{ij} = fERC_{ij} + \bar{fERC} -\bar{fERC_i} -\bar{fERC_j}
        Represents how much of the significant fERC signal between these two genes is unique to them.
        Meant to filter out cases where strong interactions with hub genes dominate outputs of analyses - 
        in some cases we may be more interested in less strong signals of evolution that represent more of 
        the co-evolutionary signal for the pair of genes together.
"""
function rERC(a,b,db_table)
    gid=join(sort([a,b]),delim="-")
    fERC = @eval @chain db_table begin
        @filter(gid == $gid)
        @select fERC
        @collect
    end
    mean_erc = meanERC(db_table)
    mean_a = meanERC(a,db_table)
    mean_b = meanERC(b,db_table)
    return(fERC[1,1]+mean_erc-mean_a-mean_b)
end


"""
function rERC_table(db_table,genes)-> rERC values
    Takes an ERC table and returns residual ERC values for all genes in the table. Heavy memory use, but faster than running for each interaction individually.
"""
function rERC_table(db_table,genes)
    mean_erc = meanERC(db_table)
    gene_erc = [mean_erc(g,db_table) for g in genes]
    e = @chain db_table begin
        @select(fERC,i,j)
        @collect
    end
    id_i = indexin.(e.i,genes)
    id_j = indexin.(e.j,genes)
    rERC = e.fERC .+ mean_erc .- gene_erc[id_i] .- gene_erc[id_j]
    return(rERC)
end