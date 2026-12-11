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
