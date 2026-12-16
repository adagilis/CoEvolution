using DuckDB
using TidierDB

function spec_table(db,table)
    con = DBInterface.connect(DuckDB.DB(db))
    return(db_table(con,table))
end

function mean_gene(db,table,gene,val)
    tab = spec_table(db,table)
    vals = @eval @chain $tab begin;
        @filter(i == $(String(gene)) || j == $(String(gene)) )
        @select($val)
        @collect
    end
    return(mean(vals[:,1]))
end

function all_mean_genes(db, table)
    query = """
    SELECT gene, AVG(fERC) AS mean_fERC
    FROM (
        SELECT i AS gene, fERC FROM $table
        UNION ALL
        SELECT j AS gene, fERC FROM $table
    )
    GROUP BY gene
    """
    return DataFrame(DBInterface.execute(db, query))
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