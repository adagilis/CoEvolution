using DrWatson, Test, DataFrames
@quickactivate "CoEvolution"

# Here you include files using `srcdir`
include(srcdir("Phylo_utilities.jl"))
include(srcdir("ERC_functions.jl"))

# Run test suite
println("Starting tests for ERC_simulations.jl")
ti = time()
trees = filter(contains("test_tree"),readdir(projectdir("test","data"),join=true))
species_tree = open(parsenewick,projectdir("test","data","species_tree.newick"))
#My test species tree
subclades_tree = open(parsenewick,projectdir("test","data","subclades_tree.newick"))
t1 = read_tree(trees[1])
t2 = read_tree(trees[2])
t3 = read_tree(trees[3])
t4 = read_tree(trees[4])
#My test gene trees
t5 = read_tree(trees[5])
t6 = read_tree(trees[6])
#Subclade lists
ecto = ["Ei", "Eb", "Ec"]
chal = ["Cs", "Cz", "Co"]

#displays output df for your test data
@testset "ERC test" begin
               result = calculate_ERC(1,2,t1,t2,species_tree;cutoff=5,min_shared=1, min_edges=1)
               display(result)
       end

#displays output df for my test data       
@testset "ERC subclade test" begin
	result = calculate_ERC(5,6,t5,t6,subclades_tree;cutoff=5,min_shared=1, min_edges=1,subclades = [ecto,chal])
	display(result)
       end

ti = time() - ti
println("\nTest took total time of:")
println(round(ti/60, digits = 3), " minutes")

include(srcdir("ERC_simulations.jl"))
println("Testing ERC_simulations.jl")
ti = time()
trees_simulated = simulate_tree_set(species_tree,0.01,100,length(getleaves(species_tree)),length(getleaves(species_tree)))
ERC_simulation = runERC_collection(trees_simulated,species_tree)

ti = time() - ti
println("\nTest took total time of:")
println(round(ti/60,digits=3)," minutes to generate 100 trees and calculate ERC")

