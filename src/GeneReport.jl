using Pkg;Pkg.activate("Dashboard")
using Bonito, Observables
using WGLMakie, JLD2, DataFrames, StatsBase, Statistics, CSV, Arrow, Mmap
import WGLMakie as W
include("src/Plot_utilities.jl")

# ==========================================
# 0. Data structure prep for fast browsing.
# ==========================================
# AI disclosure: I used Gemini Helium to optimize this dashboard, since web development is not something I am trained in at all.
# All results were compared to previous versions, and gene results were spot inspected to identify any issues.
# None of the analyses here are developed using AI, purely data structures and their parsing for a responsive dashboard.

struct CSR_ERC
    gene_to_id::Dict{String, Int32}
    id_to_gene::Vector{String}
    offsets::Vector{Int64}          
    partner::Vector{Int32}
    r::Vector{Float64}
    fERC::Vector{Float64}
    pval::Vector{Float64}
    rfERC::Vector{Float64}
    rpval_adj::Vector{Float64}
    chr::Vector{UInt8}
    pos::Vector{Int32}
end

const CHR_ORDER = ["2L","2R","3L","3R","4","X","Y","MT"]
const CHR_LENGTHS = [23312347,25254477,28012551,32067996,1271129,23107330,3666928,19517]
const CHR_TO_ID = Dict(c => UInt8(i) for (i, c) in enumerate(CHR_ORDER))

const ARROW_PATH = joinpath(@__DIR__, "data","dipterans","D_melanogaster","ERC_annotated.arrow")
const CSR_DIR    = joinpath(@__DIR__, "data","dipterans","D_melanogaster","csr")

function safe_float64(x, default::Float64=NaN64)::Float64
    ismissing(x) && return default
    return Float64(x)
end

#
function safe_pos_mid(p1, p2)::Int32
    v1 = ismissing(p1) ? 0 : Float64(p1)
    v2 = ismissing(p2) ? 0 : Float64(p2)
    return Int32(round((v1 + v2) * 0.5))
end

function sig5(x)
    (x === nothing || ismissing(x)) && return ""
    if x isa AbstractFloat
        isfinite(x) || return string(x)
        return string(round(x; sigdigits=5))
    elseif x isa Real
        return string(round(Float64(x); sigdigits=5))
    else
        return string(x)
    end
end

function compute_erc_density_grid(fERC_vec; xmin=-5.0, xmax=15.0, nbins=256)
    edges = range(xmin, xmax, length=nbins + 1)
    centers = collect(0.5 .* (edges[1:end-1] .+ edges[2:end]))
    step_inv = nbins / (xmax - xmin)
    bin_width = step(edges)

    # Thread-local histograms if called on a large vector
    nthreads = Threads.nthreads()
    local_counts = [zeros(Int64, nbins) for _ in 1:nthreads]

    @inbounds Threads.@threads for idx in eachindex(fERC_vec)
        v = fERC_vec[idx]
        if isfinite(v) && xmin <= v <= xmax
            b = unsafe_trunc(Int, (v - xmin) * step_inv) + 1
            b = ifelse(b > nbins, nbins, ifelse(b < 1, 1, b))
            local_counts[Threads.threadid()][b] += 1
        end
    end

    counts = zeros(Int64, nbins)
    for c in local_counts
        counts .+= c
    end

    total = sum(counts)
    density = total > 0 ? Float64.(counts) ./ (total * bin_width) : zeros(Float64, nbins)
    return (x = centers, y = density)
end


function build_csr_from_arrow(arrow_path::AbstractString=ARROW_PATH,
                              out_dir::AbstractString=CSR_DIR)
    isdir(out_dir) || mkpath(out_dir)

    gene_to_id = Dict{String, Int32}()
    id_to_gene = String[]
    get_gid!(g::AbstractString) = get!(gene_to_id, String(g)) do
        push!(id_to_gene, String(g))
        Int32(length(id_to_gene))
    end

    # Pass 1: stream Arrow record batches to count undirected degree per gene
    deg = Int64[]
    for batch in Arrow.Stream(arrow_path)
        col_i = batch.i
        col_j = batch.j
        @inbounds for k in 1:length(col_i)
            gi = get_gid!(string(col_i[k]))
            gj = get_gid!(string(col_j[k]))
            while length(deg) < length(id_to_gene)
                push!(deg, 0)
            end
            deg[gi] += 1
            deg[gj] += 1
        end
    end

    G = length(id_to_gene)
    offsets = Vector{Int64}(undef, G + 1)
    offsets[1] = 1
    @inbounds for g in 1:G
        offsets[g + 1] = offsets[g] + deg[g]
    end
    total_edges = offsets[end] - 1

    partner   = Vector{Int32}(undef, total_edges)
    r_arr     = Vector{Float64}(undef, total_edges)
    ferc_arr  = Vector{Float64}(undef, total_edges)
    pval_arr  = Vector{Float64}(undef, total_edges)
    rferc_arr = Vector{Float64}(undef, total_edges)
    rpval_arr = Vector{Float64}(undef, total_edges)
    chr_arr   = Vector{UInt8}(undef, total_edges)
    pos_arr   = Vector{Int32}(undef, total_edges)

    write_cursor = copy(offsets[1:G])
    erc_sum = 0.0
    erc_count = 0

    # Pass 2: populate both directions in CSR
    for batch in Arrow.Stream(arrow_path)
        n = length(batch.i)
        @inbounds for k in 1:n
            gi = gene_to_id[string(batch.i[k])]
            gj = gene_to_id[string(batch.j[k])]

            fv = safe_float64(batch.fERC[k])
            rv = safe_float64(batch.r[k])
            pv = safe_float64(batch.pval[k])
            rf = safe_float64(batch.rfERC[k])
            rp = safe_float64(batch.rpvals_adj[k])

            if isfinite(fv)
                erc_sum += fv
                erc_count += 1
            end

            ci_raw = batch.chr_i[k]
            cj_raw = batch.chr_j[k]
            ci = ismissing(ci_raw) ? UInt8(0) : get(CHR_TO_ID, string(ci_raw), UInt8(0))
            cj = ismissing(cj_raw) ? UInt8(0) : get(CHR_TO_ID, string(cj_raw), UInt8(0))

            pi = safe_pos_mid(batch.pos_i_1[k], batch.pos_i_2[k])
            pj = safe_pos_mid(batch.pos_j_1[k], batch.pos_j_2[k])

            p_i = write_cursor[gi]
            partner[p_i] = gj; r_arr[p_i] = rv; ferc_arr[p_i] = fv; pval_arr[p_i] = pv
            rferc_arr[p_i] = rf; rpval_arr[p_i] = rp; chr_arr[p_i] = cj; pos_arr[p_i] = pj
            write_cursor[gi] += 1

            p_j = write_cursor[gj]
            partner[p_j] = gi; r_arr[p_j] = rv; ferc_arr[p_j] = fv; pval_arr[p_j] = pv
            rferc_arr[p_j] = rf; rpval_arr[p_j] = rp; chr_arr[p_j] = ci; pos_arr[p_j] = pi
            write_cursor[gj] += 1
        end
    end

    # Pre-sort each gene's edges by fERC descending
    @inbounds for g in 1:G
        lo, hi = offsets[g], offsets[g + 1] - 1
        hi <= lo && continue
        perm = sortperm(view(rferc_arr, lo:hi), rev=true)
        idx = lo .+ perm .- 1
        partner[lo:hi]   .= partner[idx]
        r_arr[lo:hi]     .= r_arr[idx]
        ferc_arr[lo:hi]  .= ferc_arr[idx]
        pval_arr[lo:hi]  .= pval_arr[idx]
        rferc_arr[lo:hi] .= rferc_arr[idx]
        rpval_arr[lo:hi] .= rpval_arr[idx]
        chr_arr[lo:hi]   .= chr_arr[idx]
        pos_arr[lo:hi]   .= pos_arr[idx]
    end

    write_bin(name, vec) = open(joinpath(out_dir, name), "w") do io; write(io, vec); end
    write_bin("offsets.bin", offsets)
    write_bin("partner.bin", partner)
    write_bin("r.bin", r_arr)
    write_bin("fERC.bin", ferc_arr)
    write_bin("pval.bin", pval_arr)
    write_bin("rfERC.bin", rferc_arr)
    write_bin("rpval_adj.bin", rpval_arr)
    write_bin("chr.bin", chr_arr)
    write_bin("pos.bin", pos_arr)
    erc_density_grid = compute_erc_density_grid(ferc_arr)
    JLD2.save_object(joinpath(out_dir, "meta.jld2"), (
        gene_to_id = gene_to_id,
        id_to_gene = id_to_gene,
        total_edges = total_edges,
        erc_mean = erc_count > 0 ? erc_sum / erc_count : 0.0,
        erc_density_grid = erc_density_grid,
    ))
end

function mmap_vec(::Type{T}, path::AbstractString, len::Int) where T
    io = open(path, "r")
    return Mmap.mmap(io, Vector{T}, (len,); shared=true)
end

function load_csr_mmap(dir::AbstractString=CSR_DIR; arrow_path::AbstractString=ARROW_PATH)
    meta_path = joinpath(dir, "meta.jld2")
    if !isfile(meta_path)
        @info "CSR binary cache not found; building from Arrow file" arrow_path
        build_csr_from_arrow(arrow_path, dir)
    end

    meta = JLD2.load_object(meta_path)
    G = length(meta.id_to_gene)
    E = Int(meta.total_edges)

    offsets   = mmap_vec(Int64,   joinpath(dir, "offsets.bin"),   G + 1)
    partner   = mmap_vec(Int32,   joinpath(dir, "partner.bin"),   E)
    r_arr     = mmap_vec(Float64, joinpath(dir, "r.bin"),         E)
    ferc_arr  = mmap_vec(Float64, joinpath(dir, "fERC.bin"),      E)
    pval_arr  = mmap_vec(Float64, joinpath(dir, "pval.bin"),      E)
    rferc_arr = mmap_vec(Float64, joinpath(dir, "rfERC.bin"),     E)
    rpval_arr = mmap_vec(Float64, joinpath(dir, "rpval_adj.bin"), E)
    chr_arr   = mmap_vec(UInt8,   joinpath(dir, "chr.bin"),       E)
    pos_arr   = mmap_vec(Int32, joinpath(dir, "pos.bin"),       E)

    csr = CSR_ERC(
        meta.gene_to_id, meta.id_to_gene, offsets,
        partner, r_arr, ferc_arr, pval_arr, rferc_arr, rpval_arr, chr_arr, pos_arr
    )
    return csr, meta.erc_mean, meta.erc_density_grid
end

# ==========================================
# 1. Thread-safe LRU Cache
# ==========================================

mutable struct ThreadSafeLRU{K, V}
    capacity::Int
    lock::ReentrantLock
    data::Dict{K, V}
    order::Vector{K}
end

ThreadSafeLRU{K, V}(cap::Int) where {K, V} =
    ThreadSafeLRU{K, V}(cap, ReentrantLock(), Dict{K, V}(), K[])

function get_or_compute!(f::Function, cache::ThreadSafeLRU{K, V}, key::K) where {K, V}
    lock(cache.lock) do
        if haskey(cache.data, key)
            idx = findfirst(==(key), cache.order)
            if idx !== nothing
                deleteat!(cache.order, idx)
                push!(cache.order, key)
            end
            return cache.data[key]
        end
    end

    val = f()

    lock(cache.lock) do
        if !haskey(cache.data, key)
            while length(cache.order) >= cache.capacity
                oldest = popfirst!(cache.order)
                delete!(cache.data, oldest)
            end
            cache.data[key] = val
            push!(cache.order, key)
        end
        return cache.data[key]
    end
end

gene_table = CSV.read("data/dipterans/D_melanogaster/annotated_gene_table.csv",DataFrame)
const CSR, ERC_MEAN, ERC_DENSITY_GRID = load_csr_mmap()

const GENE_ROW_IDX = Dict{String, Int}(
    string(g) => i for (i, g) in enumerate(gene_table.gene)
)

const INTERACTIONS_CACHE = ThreadSafeLRU{String, DataFrame}(256)
const PLOT_DATA_CACHE    = ThreadSafeLRU{String, NamedTuple}(256)
const GO_DF_CACHE        = ThreadSafeLRU{String, Union{DataFrame, Nothing}}(512)
const PLOT_SEMAPHORE     = Base.Semaphore(6)

const GENE_SEARCH_INDEX = let
    n = nrow(gene_table)
    has_alias = hasproperty(gene_table, :alias)
    id_col = hasproperty(gene_table, :gene) ? gene_table.gene : gene_table.stable_id
    name_col = gene_table.name

    records = Vector{NamedTuple{(:id, :symbol, :alias_str, :haystack), Tuple{String, String, String, String}}}(undef, n)
    @inbounds for i in 1:n
        gid = string(coalesce(id_col[i], ""))
        sym = string(coalesce(name_col[i], ""))
        alias_raw = has_alias ? gene_table.alias[i] : ""
        alias_str = if ismissing(alias_raw)
            ""
        elseif alias_raw isa AbstractVector || alias_raw isa Tuple
            join(string.(alias_raw), ", ")
        else
            string(alias_raw)
        end
        hay = lowercase(string(gid, " ", sym, " ", alias_str))
        records[i] = (id = gid, symbol = sym, alias_str = alias_str, haystack = hay)
    end
    records
end


# ==========================================
# 2. UI & Data helpers
# ==========================================

function make_sortable_th(label::String; style::String="")
    base_style = "padding: 8px; background-color: #f2f2f2; border: 1px solid #ddd; cursor: pointer; user-select: none; " * style
    return DOM.th(
        label,
        style = base_style,
        onclick = js"""function(event) {
            let th = event.currentTarget;
            let table = th.closest('table');
            let tbody = table.querySelector('tbody');
            if (!tbody) return;

            let rows = Array.from(tbody.querySelectorAll('tr'));
            let index = Array.from(th.parentNode.children).indexOf(th);
            let isAsc = th.dataset.sortDir !== 'asc';

            th.parentNode.querySelectorAll('th').forEach(h => {
                h.dataset.sortDir = '';
                let arrow = h.querySelector('.sort-arrow');
                if (arrow) arrow.remove();
            });

            th.dataset.sortDir = isAsc ? 'asc' : 'desc';

            let arrow = document.createElement('span');
            arrow.className = 'sort-arrow';
            arrow.textContent = isAsc ? ' ▲' : ' ▼';
            arrow.style.fontSize = '11px';
            arrow.style.marginLeft = '4px';
            arrow.style.color = '#333';
            th.appendChild(arrow);

            rows.sort((a, b) => {
                let valA = a.children[index] ? a.children[index].innerText.trim() : '';
                let valB = b.children[index] ? b.children[index].innerText.trim() : '';
                let numA = parseFloat(valA);
                let numB = parseFloat(valB);
                let cmp;
                if (!isNaN(numA) && !isNaN(numB) && valA !== '' && valB !== '') {
                    cmp = numA - numB;
                } else {
                    cmp = valA.localeCompare(valB, undefined, { numeric: true, sensitivity: 'base' });
                }
                return isAsc ? cmp : -cmp;
            });

            rows.forEach(r => tbody.appendChild(r));
        }"""
    )
end

lookup_gene_row(gene::AbstractString)::Int = get(GENE_ROW_IDX, String(gene), 0)

function get_precomputed_stats(gene)
    idx = lookup_gene_row(gene)
    idx == 0 && return Dict{String, Any}("Gene" => string(gene), "Status" => "Not found")
    return Dict(
        "Name/Symbol" => gene_table.name[idx],
        "FlybaseID" => gene_table.stable_id[idx],
        "Position" => string(gene_table.chr[idx], ":", gene_table.pos_1[idx], "-", gene_table.pos_2[idx]),
        "Description" => gene_table.desc[idx],
        "mean fERC" => gene_table.mean_fERC[idx],
        "RBH in data" => gene_table.num_rbh[idx],
        "Cluster in network" => gene_table.community[idx]
    )
end

function get_interactions(gene::AbstractString)
    g = String(gene)
    return get_or_compute!(INTERACTIONS_CACHE, g) do
        gid = get(CSR.gene_to_id, g, Int32(0))
        gid == 0 && return DataFrame()

        lo, hi = CSR.offsets[gid], CSR.offsets[gid + 1] - 1
        n = hi - lo + 1
        n <= 0 && return DataFrame()

        p_ids = CSR.partner[lo:hi]
        partners = Vector{String}(undef, n)
        partner_names = Vector{String}(undef, n)

        @inbounds for k in 1:n
            pid = p_ids[k]
            ps = CSR.id_to_gene[pid]
            partners[k] = ps
            ridx = lookup_gene_row(ps)
            partner_names[k] = ridx > 0 ? coalesce(string(gene_table.name[ridx]), "") : ""
        end

        return DataFrame(
            i = fill(g, n),
            j = partners,
            PartnerName = partner_names,
            r = CSR.r[lo:hi],
            fERC = CSR.fERC[lo:hi],
            pval = CSR.pval[lo:hi],
            rfERC = CSR.rfERC[lo:hi],
            rpval_adj = CSR.rpval_adj[lo:hi],
        )
    end
end

function get_plot_data(gene::AbstractString)
    g = String(gene)
    return get_or_compute!(PLOT_DATA_CACHE, g) do
        gid = get(CSR.gene_to_id, g, Int32(0))
        if gid == 0
            return (
                fERC = Float32[], rfERC = Float32[], partners = String[],
                partner_names = String[], pos_converted = Float64[], mean_fERC = Float64[]
            )
        end

        lo, hi = CSR.offsets[gid], CSR.offsets[gid + 1] - 1
        n = hi - lo + 1

        partners = Vector{String}(undef, n)
        partner_names = Vector{String}(undef, n)
        chrs = Vector{String}(undef, n)
        pos = Vector{Float64}(undef, n)
        mean_fERC = Vector{Float64}(undef, n)

        @inbounds for k in 1:n
            idx = lo + k - 1
            pid = CSR.partner[idx]
            ps = CSR.id_to_gene[pid]
            partners[k] = ps

            cid = CSR.chr[idx]
            chrs[k] = (1 <= cid <= length(CHR_ORDER)) ? CHR_ORDER[cid] : ""
            pos[k] = Float64(CSR.pos[idx])

            ridx = lookup_gene_row(ps)
            if ridx > 0
                partner_names[k] = coalesce(string(gene_table.name[ridx]), " ")
                mean_fERC[k] = Float64(gene_table.mean_fERC[ridx])
            else
                partner_names[k] = " "
                mean_fERC[k] = NaN
            end
        end

        pos_converted = chr_order_pos(pos, chrs, CHR_ORDER, CHR_LENGTHS)

        return (
            fERC = CSR.fERC[lo:hi],
            rfERC = CSR.rfERC[lo:hi],
            partners = partners,
            partner_names = partner_names,
            pos_converted = pos_converted,
            mean_fERC = mean_fERC,
        )
    end
end

# ==================================
# 3. Views & Plotting
# ==================================


function makie_plot(gene)
    data = get_plot_data(gene)
    ridx = lookup_gene_row(gene)
    gene_label = ridx > 0 ? coalesce(string(gene_table.name[ridx]), string(gene)) : string(gene)

    chr_lines = [sum(CHR_LENGTHS[1:x]) for x in 1:8]
    chr_label_pos = vcat(CHR_LENGTHS[1]/2, [CHR_LENGTHS[i]/2 + chr_lines[i-1] for i in 2:8])
    chr_ticks = (chr_label_pos, CHR_ORDER[1:8])

    fig = W.Figure()

    ax1 = Axis(fig[1, 1], xlabel="fERC", ylabel="Normalized Frequency", xgridvisible=false, ygridvisible=false)
    if !isempty(data.fERC)
        density!(ax1, data.fERC, strokecolor=:red, color=(:red, 0.5), label="Gene")
        vlines!(ax1, [quantile(data.fERC, 0.5)], color=:red)
    end
    lines!(ax1, ERC_DENSITY_GRID.x, ERC_DENSITY_GRID.y, color=:blue, label="Overall")
    vlines!(ax1, [ERC_MEAN], color=:blue, linestyle=:dash)
    xlims!(ax1, (-5, 15))
    axislegend(ax1,merge=true,unique=true)


    ax2 = Axis(fig[1, 2], xlabel=L"\overline{fERC}", ylabel=L"fERC_{%$gene_label}", xgridvisible=false, ygridvisible=false)
    sc2 = scatter!(ax2, data.mean_fERC, data.fERC, color=data.rfERC, markersize=3, colormap=:vik,
                   inspector_label=(self, index, position) -> "Gene_ID: " * data.partners[index] * "\n Name: " * data.partner_names[index])
    lines!(ax2, range(-2, 6), range(-2, 6), linestyle=:dash, color=:black)
    xlims!(ax2, [-2, 5])
    Colorbar(fig[1, 2][1, 2], sc2, label=L"rfERC_{%$gene_label}")

    panel_c = fig[2,:] = GridLayout()
    ax3 = Axis(panel_c[1,1], xlabel="Position", ylabel=L"rfERC_{%$gene_label}", yminorgridvisible=false, xticks=chr_ticks,
               xticksize=0, xminorticks=chr_lines, xminorticksvisible=true, xminorgridvisible=true,
               xminorgridcolor=RGBAf(0, 0, 0, 0.25), xgridcolor=RGBAf(0, 0, 0, 0),
               limits=(0, maximum(chr_lines), nothing, nothing))

    sc3 = scatter!(ax3, data.pos_converted, data.fERC, color=data.fERC, markersize=3, colormap=ziss1,
             inspector_label=(self, index, position) -> "Gene_ID: " * data.partners[index] * "\n Name: " * data.partner_names[index])
    Colorbar(panel_c[1,2],sc3,label=L"fERC_{%$gene_label}")
    colgap!(panel_c,0)

    panel_d = fig[3,:] = GridLayout()
    ax4 = Axis(panel_d[1,1], xlabel="Position", ylabel=L"rfERC_{%$gene_label}", yminorgridvisible=false, xticks=chr_ticks,
               xticksize=0, xminorticks=chr_lines, xminorticksvisible=true, xminorgridvisible=true,
               xminorgridcolor=RGBAf(0, 0, 0, 0.25), xgridcolor=RGBAf(0, 0, 0, 0),
               limits=(0, maximum(chr_lines), nothing, nothing))

    sc4 = scatter!(ax4, data.pos_converted, data.rfERC, color=data.rfERC, markersize=3, colormap=:vik,
             inspector_label=(self, index, position) -> "Gene_ID: " * data.partners[index] * "\n Name: " * data.partner_names[index])
    Colorbar(panel_d[1,2],sc4,label=L"rfERC_{%$gene_label}")
    colgap!(panel_d,0)

    DataInspector(fig)
    return fig
end


function go_view(gene)
    g = String(gene)
    go_res = get_or_compute!(GO_DF_CACHE, g) do
        file_path = joinpath("data", "dipterans", "D_melanogaster", "gene_enrichment", g * ".csv")
        isfile(file_path) ? CSV.read(file_path, DataFrame) : nothing
    end

    if go_res === nothing
        return DOM.div(DOM.h3("No GO Enrichment/Depletion File"))
    end

    go_query = Observable("")

    render_go_rows = function (df::DataFrame)
        [
            DOM.tr(
                DOM.td(coalesce(string(x.goid), ""), style="padding: 8px; border: 1px solid #ddd;"),
                DOM.td(sig5(x.mean_r), style="padding: 8px; border: 1px solid #ddd;"),
                DOM.td(sig5(x.mean_ferc), style="padding: 8px; border: 1px solid #ddd;"),
                DOM.td(sig5(x.pval), style="padding: 8px; border: 1px solid #ddd;"),
                DOM.td(coalesce(string(x.desc), ""), style="padding: 8px; border: 1px solid #ddd;"),
                DOM.td(coalesce(string(x.type), ""), style="padding: 8px; border: 1px solid #ddd;")
            ) for x in eachrow(df)
        ]
    end

    filtered_go = map(go_query) do q_raw
        q = lowercase(strip(q_raw))
        isempty(q) && return go_res

        goid_col = hasproperty(go_res, :goid) ? go_res.goid : fill("", nrow(go_res))
        desc_col = hasproperty(go_res, :desc) ? go_res.desc : fill("", nrow(go_res))

        mask = [
            occursin(q, lowercase(coalesce(string(goid_col[k]), ""))) ||
            occursin(q, lowercase(coalesce(string(desc_col[k]), "")))
            for k in 1:nrow(go_res)
        ]
        return go_res[mask, :]
    end

    header = DOM.tr(
        make_sortable_th("GO_ID", style="position: sticky; top: 0; z-index: 1; background: #f2f2f2;"),
        make_sortable_th("mean r", style="position: sticky; top: 0; z-index: 1; background: #f2f2f2;"),
        make_sortable_th("mean rfERC", style="position: sticky; top: 0; z-index: 1; background: #f2f2f2;"),
        make_sortable_th("pval", style="position: sticky; top: 0; z-index: 1; background: #f2f2f2;"),
        make_sortable_th("Description", style="position: sticky; top: 0; z-index: 1; background: #f2f2f2;"),
        make_sortable_th("Type", style="position: sticky; top: 0; z-index: 1; background: #f2f2f2;")
    )

    search_input = DOM.input(
        type = "text",
        placeholder = "Search by GO ID (e.g., GO:0006355) or description...",
        oninput = js"""function(event) {
            $(go_query).notify(event.target.value);
        }""",
        style = "flex: 1; min-width: 260px; padding: 8px 10px; border: 1px solid #ccc; border-radius: 4px; font-size: 14px;"
    )

    clear_btn = DOM.button(
        "Clear",
        onclick = js"""function(event) {
            const box = event.target.closest('.go-controls').querySelector('input[type="text"]');
            if (box) box.value = '';
            $(go_query).notify('');
        }""",
        style = "padding: 8px 12px; border: 1px solid #ccc; border-radius: 4px; background: #f8f9fa; cursor: pointer;"
    )

    controls = DOM.div(
        search_input,
        clear_btn,
        class = "go-controls",
        style = "display: flex; gap: 10px; align-items: center; margin-bottom: 12px;"
    )

    table_view = map(filtered_go) do df
        status = nrow(df) == 0 ?
            "No matching GO terms found." :
            "Showing $(nrow(df)) of $(nrow(go_res)) GO terms."

        DOM.div(
            DOM.p(status, style="color: #666; font-size: 13px; margin: 0 0 8px 0;"),
            DOM.div(
                DOM.table(
                    DOM.thead(header),
                    DOM.tbody(render_go_rows(df)...),
                    style="width: 100%; border-collapse: collapse; text-align: left;"
                ),
                style="overflow-y: auto; height: 600px;"
            )
        )
    end

    return DOM.div(
        DOM.h3("GO Depletion/Enrichment"),
        controls,
        table_view
    )
end

function stats_view(gene)
    stats = get_precomputed_stats(gene)
    items = [DOM.li(DOM.strong("$k: "), "$v") for (k, v) in stats]
    return DOM.div(DOM.h3("Summary Statistics"), DOM.ul(items...))
end

function interactions_view(gene; max_rows::Int=500, allowed_limits=(100, 250, 500, 1000, 5000))
    interactions = get_interactions(gene)
    nrow(interactions) == 0 && return DOM.div(DOM.h3("No interaction data"))

    render_rows = function (df::DataFrame)
        [
            DOM.tr(
                DOM.td(x.j, style="padding: 8px; border: 1px solid #ddd;"),
                DOM.td(x.PartnerName, style="padding: 8px; border: 1px solid #ddd;"),
                DOM.td(string(x.r), style="padding: 8px; border: 1px solid #ddd;"),
                DOM.td(string(x.fERC), style="padding: 8px; border: 1px solid #ddd;"),
                DOM.td(string(x.pval), style="padding: 8px; border: 1px solid #ddd;"),
                DOM.td(string(x.rfERC), style="padding: 8px; border: 1px solid #ddd;"),
                DOM.td(string(x.rpval_adj), style="padding: 8px; border: 1px solid #ddd;")
            ) for x in eachrow(df)
        ]
    end

    partner_query = Observable("")
    sig_only = Observable(false)
    row_limit = Observable(max_rows) # -1 means "All"

    filtered_df = map(partner_query, sig_only) do q_raw, only_sig
        q = lowercase(strip(q_raw))
        df = interactions

        if only_sig
            df = df[df.rpval_adj .< 0.05, :]
        end

        if !isempty(q)
            mask = [
                occursin(q, lowercase(string(df.j[k]))) ||
                occursin(q, lowercase(string(df.PartnerName[k])))
                for k in 1:nrow(df)
            ]
            df = df[mask, :]
        end

        return df
    end

    header = DOM.tr(
        make_sortable_th("Partner ID", style="position: sticky; top: 0; z-index: 1; background: #f2f2f2;"),
        make_sortable_th("Partner Name", style="position: sticky; top: 0; z-index: 1; background: #f2f2f2;"),
        make_sortable_th("Pearson Correlation", style="position: sticky; top: 0; z-index: 1; background: #f2f2f2;"),
        make_sortable_th("fERC", style="position: sticky; top: 0; z-index: 1; background: #f2f2f2;"),
        make_sortable_th("p-val (correlation)", style="position: sticky; top: 0; z-index: 1; background: #f2f2f2;"),
        make_sortable_th("rfERC", style="position: sticky; top: 0; z-index: 1; background: #f2f2f2;"),
        make_sortable_th("p-val (residual)", style="position: sticky; top: 0; z-index: 1; background: #f2f2f2;")
    )

    search_input = DOM.input(
        type = "text",
        placeholder = "Search partner ID or symbol across all $(nrow(interactions)) interactions...",
        oninput = js"""function(event) {
            $(partner_query).notify(event.target.value);
        }""",
        style = "flex: 1; min-width: 260px; padding: 8px 10px; border: 1px solid #ccc; border-radius: 4px; font-size: 14px;"
    )

    clear_btn = DOM.button(
        "Clear",
        onclick = js"""function(event) {
            const box = event.target.closest('.interactions-controls').querySelector('input[type="text"]');
            if (box) box.value = '';
            $(partner_query).notify('');
        }""",
        style = "padding: 8px 12px; border: 1px solid #ccc; border-radius: 4px; background: #f8f9fa; cursor: pointer;"
    )

    limit_options = [
        DOM.option(string(lim), value=string(lim), selected=(lim == max_rows))
        for lim in allowed_limits
    ]
    push!(limit_options, DOM.option("All", value="-1", selected=(max_rows < 0)))

    limit_select = DOM.label(
        "Show rows: ",
        DOM.select(
            limit_options...,
            onchange = js"""function(event) {
                const val = parseInt(event.target.value, 10);
                $(row_limit).notify(Number.isNaN(val) ? 500 : val);
            }""",
            style = "padding: 7px 10px; border: 1px solid #ccc; border-radius: 4px; background: #fff; font-size: 14px; cursor: pointer;"
        ),
        style = "display: flex; align-items: center; gap: 6px; font-size: 14px; font-weight: 500;"
    )

    filter_toggle = DOM.label(
        DOM.input(
            type = "checkbox",
            onchange = js"""function(event) {
                $(sig_only).notify(event.target.checked);
            }""",
            style = "margin-right: 8px; cursor: pointer;"
        ),
        "Show only significant interactions (rpval_adj < 0.05)",
        style = "cursor: pointer; user-select: none; font-size: 14px; font-weight: 500; display: flex; align-items: center;"
    )

    controls = DOM.div(
        search_input,
        clear_btn,
        limit_select,
        filter_toggle,
        class = "interactions-controls",
        style = "display: flex; flex-wrap: wrap; gap: 12px; align-items: center; margin-bottom: 12px;"
    )

    table_body_and_status = map(filtered_df, row_limit) do df, lim
        total_matched = nrow(df)
        shown = (lim > 0 && total_matched > lim) ? df[1:lim, :] : df

        status_text = if total_matched == 0
            "No matching partner genes found."
        elseif lim > 0 && total_matched > lim
            "Showing top $(lim) of $(total_matched) matching interactions (sorted by fERC)."
        else
            "Showing all $(total_matched) matching interactions."
        end

        status_el = DOM.p(status_text, style="color:#666; font-size:13px; margin: 0 0 8px 0;")
        table_el = DOM.table(
            DOM.thead(header),
            DOM.tbody(render_rows(shown)...),
            style="width: 100%; border-collapse: collapse; text-align: left;"
        )

        return DOM.div(
            status_el,
            DOM.div(table_el, style="overflow-y:auto; height:300px;")
        )
    end

    return DOM.div(
        DOM.h3("Interactions"),
        controls,
        table_body_and_status,
        class = "interactions-container"
    )
end

function figure_view(gene, session_gen::Base.RefValue{Int}=Ref(0))
    session_gen[] += 1
    gen_id = session_gen[]

    plot_container = Observable{Any}(
        DOM.div(
            DOM.style("""
                @keyframes spin { 0% { transform: rotate(0deg); } 100% { transform: rotate(360deg); } }
                .spinner {
                    border: 4px solid #f3f3f3; border-top: 4px solid #3498db;
                    border-radius: 50%; width: 36px; height: 36px;
                    animation: spin 1s linear infinite; margin: 0 auto 12px auto;
                }
            """),
            DOM.div(
                DOM.div(class="spinner"),
                DOM.p("Generating plot for ", DOM.strong(gene), "... Please wait.",
                      style="color: #555; font-size: 15px; margin: 0;"),
                style="text-align: center; padding: 40px; background: #fafafa; border: 1px dashed #ccc; border-radius: 8px; margin: 20px 0;"
            )
        )
    )

    @async begin
        Base.acquire(PLOT_SEMAPHORE)
        try
            session_gen[] != gen_id && return
            fig = makie_plot(gene)
            session_gen[] != gen_id && return
            plot_container[] = DOM.div(fig)
        catch e
            @error "Failed to generate plot for $gene" exception=(e, catch_backtrace())
            plot_container[] = DOM.div(
                "An error occurred while generating the plot: $e",
                style="color: #d9534f; padding: 20px; background: #fdf2f2; border-radius: 6px;"
            )
        finally
            Base.release(PLOT_SEMAPHORE)
        end
    end

    return DOM.div(plot_container)
end

# ====================================
# 4. The actual dashboard
# ====================================

dashboard = App() do session
    search_query = Observable("")
    selected_gene = Observable("NP_001259303.1")
    active_tab = Observable("Overview")
    session_gen = Ref(0)

    search_box = DOM.input(
        id = "gene-search",
        value = search_query,
        type = "text",
        placeholder = "Search by gene symbol, ID, or alias (e.g., p53)...",
        oninput = js"function(event) { $(search_query).notify(event.target.value); }",
        style = "width: 100%; padding: 12px; font-size: 16px; border: 1px solid #ccc; border-radius: 4px; box-sizing: border-box;"
    )

    search_results = map(search_query) do query
        q = lowercase(strip(query))
        if length(q) < 2
            return DOM.div("Type at least 2 characters to search...", style="color: #888; padding: 10px;")
        end

        matches = [rec for rec in GENE_SEARCH_INDEX if occursin(q, rec.haystack)]
        if isempty(matches)
            return DOM.div("No matching genes found.", style="color: #d9534f; padding: 10px;")
        end

        top_matches = first(matches, 10)
        items = map(top_matches) do rec
            DOM.div(
                DOM.div(DOM.strong(rec.symbol), " (", rec.id, ")"),
                DOM.div("Aliases: ", rec.alias_str, style="font-size: 12px; color: #666;"),
                style = "padding: 10px; border-bottom: 1px solid #eee; cursor: pointer; background: #fff; transition: background 0.2s;",
                onclick = js"""function(event) {
                    $(selected_gene).notify($(rec.id));
                    $(active_tab).notify('Overview');
                    $(search_query).notify('');
                    const input = document.getElementById('gene-search');
                    if (input) input.value = '';
                }"""
            )
        end

        return DOM.div(
            items...,
            style="border: 1px solid #ccc; border-top: none; border-radius: 0 0 4px 4px; max-height: 400px; overflow-y: auto; box-shadow: 0 4px 6px rgba(0,0,0,0.1);"
        )
    end

    header_view = map(selected_gene) do gene
        ridx = lookup_gene_row(gene)
        label = ridx > 0 ? coalesce(string(gene_table.name[ridx]), string(gene)) : string(gene)
        DOM.h2(
            "Currently Viewing: $label ($gene)",
            style="color: #2c3e50; border-bottom: 2px solid #3498db; padding-bottom: 10px;"
        )
    end

    dynamic_view = map(active_tab, selected_gene) do tab, gene
        if tab == "Overview"
            return stats_view(gene)
        elseif tab == "Plot"
            return DOM.div(
                DOM.h3("Plot View"),
                DOM.p("This is an interactive figure. Hover over points to identify genes.", style="color: #555;"),
                figure_view(gene, session_gen)
            )
        elseif tab == "Interactions"
            return interactions_view(gene)
        elseif tab == "GO"
            return go_view(gene)
        else
            return stats_view(gene)
        end
    end

    tab_bar = DOM.div(
        DOM.button("Overview", onclick=js"function(event) { $(active_tab).notify('Overview'); }"),
        DOM.button("Plot", onclick=js"function(event) { $(active_tab).notify('Plot'); }"),
        DOM.button("Interactions", onclick=js"function(event) { $(active_tab).notify('Interactions'); }"),
        DOM.button("GO", onclick=js"function(event) { $(active_tab).notify('GO'); }"),
        style="display: flex; gap: 10px; margin-bottom: 20px;"
    )

    return DOM.div(
        style = "font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, Helvetica, Arial, sans-serif; max-width: 1200px; margin: 0 auto; padding: 20px;",
        DOM.h1("Co-evolutionary Analytics Dashboard"),
        DOM.p("Search across 12,000+ genes by symbol or Ensembl ID."),
        DOM.div(
            search_box,
            search_results,
            style="position: relative; margin-bottom: 40px; max-width: 600px; z-index: 100;"
        ),
        header_view,
        tab_bar,
        dynamic_view
    )
end

server = Bonito.Server(dashboard, "0.0.0.0", 8080)

