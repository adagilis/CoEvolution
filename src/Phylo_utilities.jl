using Phylo
using PhyloNetworks
using Memoize

struct BitTree
    mask::UInt128                       # All species present in this tree
    clades::Vector{UInt128}             # Leaf bitmask below each branch
    lengths::Vector{Float64}            # Corresponding branch lengths
end

"""
    read_tree(file) → Phylo
Quick utility to read a newick file in as a Phylo object.
"""
@memoize function read_tree(file)
    return(open(parsenewick,file))
end

"""
    phylo_to_net(tree:Phylo) → PhyloNet
Quick utility to convert a Phylo object to a network.
"""
function phylo_to_net(tree)
    return(PhyloNetworks.readnewick(Phylo.outputtree(tree,Newick())))
end

"""
    net_to_phylo(net:PhyloNetwork) → Phylo
Quick utility to convert a PhyloNetwork object to a Phylo tree.
"""
function net_to_phylo(net)
    return(Phylo.parsenewick(PhyloNetworks.writenewick(net)))
end

"""
    rescale_tree(tree:Phylo,scale) -> Phylo
All branch lengths in `tree` are rescaled by multiplying by scale.
"""
function rescale_tree(tree,scale)
    tree_c = deepcopy(tree)
    for e in getbranches(tree_c)
        e.length = e.length * scale
    end
    return(tree_c)
end


"""
    rescale_tree!(tree:Phylo,scale)
All branch lengths in `tree` are rescaled by multiplying by scale, modifies existing tree
"""
function rescale_tree!(tree,scale)
    for e in getbranches(tree)
        e.length = e.length * scale
    end
end

"""
    tip_overlap(tree1::Phylo,tree2::Phylo) -> [String]
returns terminal nodes present in both trees
"""
function tip_overlap(tree1,tree2)
    return(intersect(getleafnames(tree1),getleafnames(tree2)))
end



"""
    get_branch_lengths(tree::Phylo) -> [Float64]
    returns the branch lengths for all branches in `tree`
"""
function get_branch_lengths(tree)
    return([e.length for e in getbranches(tree)])
end

"""
    breakdown_tree(tree::Phylo) → DataFrame(bl::Float64,node::String)
labels each branch by the node it terminates in, and returns a table with the branch name and length. Slow compared to the bitmap solution below, but much easier for debugging.
"""
function breakdown_tree(tree)
    sum_table=DataFrame(:bl=>missings(Float64,nbranches(tree)),:node=>missings(String,nbranches(tree)))
    counter=1
    for n in getnodes(tree)
        nodes = getdescendant_leaves(tree,n)
        inbound = getinbound(tree,n)
        if !isnothing(inbound)
            bl = getlength(tree,getinbound(tree,n))
            sum_table[counter,:] = Dict(:bl=>bl,:node=>nodes)
            counter += 1
        end
    end
    return(sum_table)
end

"""
    getdescendant_leaves(tree,n) -> [node_names]
Takes a tree and a node and returns the name of all terminal descendents of that node
"""
function getdescendant_leaves(tree,n)
    #This isn't ideal, but we rely on the fact that internal nodes are relabeled by Phylo.jl to start with "Node"
    all_nodes = Phylo.getdescendants(tree,n)
    if length(all_nodes) > 0
        nodes = filter(!contains("Node"),[i.name for i in all_nodes])
        return(join(map(string,sort!(nodes)),','))
    else
        return(n.name)
    end
end

"""
    run_astral(trees) -> ASTRAL4 consensus tree
"""
function run_astral(trees,outgroup;name="astral_consensus.newick")
    treefile=tempname()
    for t in trees
        run(pipeline(`cat $t`,stdout=treefile,append=true))
    end
    run(`astral4 -i $treefile -o $data_dir/$focal/trees/$name --root $outgroup`)
    run(`rm $treefile`)
end

"""
    run_iqtree(seq) -> iqtree gene tree
Takes a sequence name and runs iqtree on an `aligned.fasta` file in the `aligned` folder.
"""
function run_iqtree(seq;path="",model=nothing)
    if isnothing(model)
        cmd = `iqtree2 -s $seq -ntmax 4 -quiet`
    else
        cmd = `iqtree2 -s $seq -ntmax 4 -quiet -mset $model`
    end
    run(pipeline(cmd;stderr=devnull))
    treefile_old = seq*".treefile"
    seqname = split(last(split(seq,"/")),".")[1]
    treefile_new = path*seqname*".treefile"
    cmd2 = `mv $treefile_old $treefile_new`
    run(cmd2)
    #and clean up
    try
        run(`rm $seq.mldist`)
        run(`rm $seq.model.gz`)
        run(`rm $seq.ckp.gz`)
        run(`rm $seq.iqtree`)
        run(`rm $seq.bionj`)
        run(`rm $seq.log`)
    catch
    end
end

"""
    run_constrained_iqtree(seq,species_tree)
Runs iqtree constraining tree topology to species tree. Useful to compare to ERC2.0.
"""
function run_constrained_iqtree(seq,species_tree;model=nothing)
    taxa=taxa_in_alignment(seq)
    cnstrn=deepcopy(species_tree)
    to_drop=setdiff(getleafnames(cnstrn),taxa)
    length(to_drop)>0 && droptips!(cnstrn,to_drop)
    cfile=data_dir*"trees/"*seq*".cnstrn"
    writenewick(phylo_to_net(cnstrn),cfile)
    #Adds quotes around taxon names, need to write own newick output function...
    fix_names = `sed -i 's/"//g' $cfile`
    run(pipeline(fix_names))
    if isnothing(model)
        cmd = `iqtree2 -s $data_dir/aligned/$seq -ntmax 4 -quiet -cptime 1000 -g $cfile -pre $cfile`
    else 
        cmd = `iqtree2 -s $data_dir/aligned/$seq -ntmax 4 -quiet -cptime 1000 -g $cfile -pre $cfile -m $model`
    end
    run(pipeline(cmd))
    #move to separate folder
    isdir(data_dir*"trees/cnstrn") || mkdir(data_dir*"trees/cnstrn")
    run(`mv $cfile.treefile $data_dir/trees/cnstrn/$seq.treefile`)
    #and clean up
    rmfiles =filter(startswith(cfile),readdir(data_dir*"trees/",join=true))
    for f in rmfiles
        run(`rm $f`)
    end
end


"""
    taxa_in_alignment(file)
Returns the taxa that exists in an aligned fasta file. 
"""
function taxa_in_alignment(seq)
    file=data_dir*"aligned/"*seq
    alignment=open(file,"r")
    out=Vector{String}(undef,0)
    while(!eof(alignment))
        l=readline(alignment)
        startswith(l,">") && append!(out,[l[2:length(l)]])
    end
    return(out)
end


"""
    run_constrained_raxml(seq,species_tree)
Runs RAxML constraining tree topology to species tree. Useful to compare to ERC2.0.
"""
function run_constrained_raxml(seq,species_tree;model="LG+G8+F")
    taxa=taxa_in_alignment(seq)
    cnstrn=deepcopy(species_tree)
    to_drop=setdiff(getleafnames(cnstrn),taxa)
    length(to_drop)>0 && droptips!(cnstrn,to_drop)
    cfile=data_dir*"trees/"*seq*".cnstrn"
    writenewick(phylo_to_net(cnstrn),cfile)
    #Adds quotes around taxon names, need to write own newick output function...
    fix_names = `sed -i 's/"//g' $cfile`
    run(pipeline(fix_names;stderr=devnull))
    isdir(data_dir*"trees/cnstrn") || mkdir(data_dir*"trees/cnstrn")
    cmd = `raxml-ng --evaluate --msa $data_dir/aligned/$seq --model $model --tree $cfile --prefix $data_dir/trees/cnstrn/$seq`
    run(pipeline(cmd))
end








#Implementing bit-set operations, a-la ERC 2.0. Much faster so long as <128 taxa. Not sure about just Bitvectors

"""
    build_species_index(tree) -> Dict
    Takes a set of trees and returns a mapping between tips and bits
"""
function build_species_index(trees::AbstractVector{<:RootedTree})
    species_to_id = Dict{String, Int}()
    for tree in trees
        for tip in getleafnames(tree)
            get!(species_to_id, tip, length(species_to_id) + 1)
        end
    end
    return species_to_id
end


"""
    to_bittree(tree,species_to_id) -> Maps a tree to a bitmask
"""
function to_bittree(tree::RootedTree, species_to_id::Dict{String, Int})
    clades = UInt128[]
    lengths = Float64[]
    root = Phylo.getroot(tree)

    # Post-order traversal: returns bitmask of leaves under `node`
    function traverse(node)::UInt128
        if Phylo.isleaf(tree, node)
            id = species_to_id[Phylo.getnodename(tree, node)]
            return UInt128(1) << (id - 1)
        end

        mask = UInt128(0)
        for child in Phylo.getchildren(tree, node)
            child_mask = traverse(child)
            branch = Phylo.getinbound(tree, child)
            len = getlength(tree, branch)
            if !ismissing(len)
                push!(clades, child_mask)
                push!(lengths, Float64(len))
            end
            mask |= child_mask
        end
        return mask
    end

    tree_mask = traverse(root)
    return BitTree(tree_mask, clades, lengths)
end

"""
    induced_branch_lengths(t::BitTree, shared::UInt128, buf::Dict{UInt128, Float64}) ->
    Calculates branch lengths when tips are dropped.
"""
function induced_branch_lengths(t::BitTree, shared::UInt128, buf::Dict{UInt128, Float64})
    empty!(buf)
    for i in eachindex(t.clades)
        c = t.clades[i] & shared
        # Skip branches with no shared leaves or representing the entire shared root
        if c != 0 && c != shared
            buf[c] = get(buf, c, 0.0) + t.lengths[i]
        end
    end
    return buf
end

"""
    compare_bittrees!()
"""
function compare_bittrees!(
    t1::BitTree,
    t2::BitTree,
    buf1::Dict{UInt128, Float64},
    buf2::Dict{UInt128, Float64},
)
    shared = t1.mask & t2.mask
    count_ones(shared) < 4 && return nothing  # Need at least 4 shared tips for nontrivial clades

    induced_branch_lengths(t1, shared, buf1)
    induced_branch_lengths(t2, shared, buf2)

    # Match shared clades (topologies don't need to be identical!)
    for (clade, len1) in buf1
        if haskey(buf2, clade)
            len2 = buf2[clade]
            # (clade, len1, len2) is a matching internal/terminal branch pair
        end
    end
end


function project_rates!(
    rates_buf::Dict{UInt128, Float64},
    tree::BitTree,
    shared_mask::UInt128
)
    empty!(rates_buf)
    for i in eachindex(tree.clades)
        c = tree.clades[i] & shared_mask
        # Exclude empty clades and the full-tree root clade
        if c != 0 && c != shared_mask
            rates_buf[c] = get(rates_buf, c, 0.0) + tree.lengths[i]
        end
    end
    return rates_buf
end
