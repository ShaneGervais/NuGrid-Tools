# vital_compare.jl — compare ppn runs that differ only in which VITAL rows are switched on.
#
# For each variant against the reference variant:
#   1. network: reactions active in the reference with no active row at all in the variant ("lost"),
#      reactions active only in the variant ("gained"), and reactions whose rate source changed
#      (e.g. VITAL -> NAC2R). Reactions are matched by reactants + products, not by row number.
#   2. final abundances: X_variant / X_reference for every isotope above --floor in either run,
#      ranked by |log10 ratio|; plus elemental ratios.
#   3. performance: setup and computation time (run.log), number of cycles, 1 - sum(X) at the last cycle.
#
# Writes <out_dir>/<case>_network.md, <case>_abundances.csv/.md, <case>_elements.md, <case>_performance.md,
# where <case> is the basename of <case_dir>. Also prints the summary.
#
# Usage: julia --project=<NuGridJl> vital_compare.jl <case_dir> <out_dir> [--ref legacy] [--variants current,off]
#            [--floor 1e-10] [--top 40] [--cycle final|decay]     (decay: iso_massfdecay.DAT of a decay-only run)
#   <case_dir> holds one ppn run directory per variant (e.g. VITAL_extermination/co_nova/{legacy,current,off}).

if abspath(PROGRAM_FILE) == (@__FILE__) && (isempty(ARGS) || ARGS[1] in ("-h", "--help"))
    println("""Usage: julia vital_compare.jl <case_dir> <out_dir> [--ref legacy] [--variants current,off]
           [--floor 1e-10] [--top 40] [--cycle final|decay]
Network, final-abundance and performance comparison of ppn runs that differ in their VITAL T/F flags.""")
    exit(0)
end

using NuGridJl, DataFrames, CSV, Printf
import NuGridJl: parse_fortran

"Reaction key independent of row number: sorted reactants -> sorted products."
reaction_key(r::Reaction) = join(sort(string.(r.reactants)), " + ") * " -> " * join(sort(string.(r.products)), " + ")

"Dict key => vector of active rows (index, source, rtype) for one network."
function active_reactions(net::Network)
    d = Dict{String,Vector{Reaction}}()
    for r in net.reactions
        r.active || continue
        push!(get!(d, reaction_key(r), Reaction[]), r)
    end
    return d
end

srcs(v) = join(unique(r.source for r in v), "/")
rows(v) = join((r.index for r in v), ",")

"Markdown table of network differences between reference and variant."
function network_diff(ref::Network, var::Network, refname, varname)
    a, b = active_reactions(ref), active_reactions(var)
    lost   = sort([k for k in keys(a) if !haskey(b, k)])
    gained = sort([k for k in keys(b) if !haskey(a, k)])
    moved  = sort([k for k in keys(a) if haskey(b, k) && srcs(a[k]) != srcs(b[k])])
    io = IOBuffer()
    println(io, "## $refname → $varname\n")
    println(io, "Active reactions: $(sum(length, values(a))) rows in $refname, $(sum(length, values(b))) rows in $varname.\n")
    println(io, "### Lost ($(length(lost))): active in $refname, no active row in $varname\n")
    if !isempty(lost)
        println(io, "| reaction | $refname row(s) | source | type |\n|---|---|---|---|")
        for k in lost
            println(io, "| $k | $(rows(a[k])) | $(srcs(a[k])) | $(a[k][1].rtype) |")
        end
    end
    println(io, "\n### Gained ($(length(gained))): active only in $varname\n")
    if !isempty(gained)
        println(io, "| reaction | $varname row(s) | source | type |\n|---|---|---|---|")
        for k in gained
            println(io, "| $k | $(rows(b[k])) | $(srcs(b[k])) | $(b[k][1].rtype) |")
        end
    end
    println(io, "\n### Source changed ($(length(moved)))\n")
    if !isempty(moved)
        println(io, "| reaction | $refname | $varname |\n|---|---|---|")
        for k in moved
            println(io, "| $k | $(srcs(a[k])) (row $(rows(a[k]))) | $(srcs(b[k])) (row $(rows(b[k]))) |")
        end
    end
    return String(take!(io)), (lost = length(lost), gained = length(gained), moved = length(moved))
end

"Isotope ratio table: one row per isotope above `floor` in any run."
function abundance_table(abs::Vector{Abundances}, names; floor = 1e-10)
    isos = unique(vcat((a.iso for a in abs)...))
    df = DataFrame(isotope = String[], Z = Int[], A = Int[])
    for n in names
        df[!, "X_" * n] = Float64[]
    end
    for iso in isos
        xs = [a[iso] for a in abs]
        maximum(xs) >= floor || continue
        push!(df, (string(iso), proton_number(iso), mass_number(iso), xs...))
    end
    ref = df[!, "X_" * names[1]]
    for n in names[2:end]
        df[!, n * "/" * names[1]] = df[!, "X_" * n] ./ max.(ref, 1e-99)
    end
    return df
end

"Elemental mass fractions (sum over isotopes) and ratios."
function element_table(abs::Vector{Abundances}, names)
    zs = sort(unique(vcat((proton_number.(a.iso) for a in abs)...)))
    df = DataFrame(Z = Int[], element = String[])
    for n in names
        df[!, "X_" * n] = Float64[]
    end
    for z in zs
        xs = [sum((a.X[i] for i in eachindex(a.iso) if proton_number(a.iso[i]) == z); init = 0.0) for a in abs]
        push!(df, (z, z == 0 ? "n" : element_symbol(z), xs...))
    end
    for n in names[2:end]
        df[!, n * "/" * names[1]] = df[!, "X_" * n] ./ max.(df[!, "X_" * names[1]], 1e-99)
    end
    return df
end

function run_times(dir)
    log = joinpath(dir, "run.log")
    txt = isfile(log) ? read(log, String) : ""
    num(re) = (m = match(re, txt); m === nothing ? NaN : parse_fortran(m.captures[1]))
    return num(r"setup time\s+(\S+)"), num(r"computation time\s+(\S+)")
end

fmt(x) = isnan(x) ? "—" : @sprintf("%.3g", x)

function main(args)
    case_dir, out_dir = abspath(args[1]), abspath(args[2])
    opts = Dict("--ref" => "legacy", "--variants" => "current,off", "--floor" => "1e-10", "--top" => "40", "--cycle" => "final")
    i = 3
    while i <= length(args)
        haskey(opts, args[i]) || error("unknown option $(args[i])")
        opts[args[i]] = args[i+1]; i += 2
    end
    names = vcat(opts["--ref"], split(opts["--variants"], ","))
    floor, top = parse(Float64, opts["--floor"]), parse(Int, opts["--top"])
    case = basename(case_dir)
    mkpath(out_dir)
    runs = [PPNRun(joinpath(case_dir, n)) for n in names]
    nets = [network(r) for r in runs]
    finals = [abundances(r, Symbol(opts["--cycle"])) for r in runs]

    # 1. network
    io = IOBuffer()
    println(io, "# $case: network differences (reference = $(names[1]))\n")
    for k in 2:length(names)
        txt, c = network_diff(nets[1], nets[k], names[1], names[k])
        println(io, txt)
        println("$case $(names[1]) → $(names[k]): lost $(c.lost), gained $(c.gained), source changed $(c.moved)")
    end
    write(joinpath(out_dir, "$(case)_network.md"), String(take!(io)))

    # 2. abundances
    df = abundance_table(finals, names; floor = floor)
    CSV.write(joinpath(out_dir, "$(case)_abundances.csv"), df)
    io = IOBuffer()
    println(io, "# $case: final abundances (cycle $(finals[1].cycle), X ≥ $floor in any run)\n")
    for n in names[2:end]
        col = n * "/" * names[1]
        sel = df[(df[!, "X_"*n] .>= floor) .| (df[!, "X_"*names[1]] .>= floor), :]
        sel = sort(sel, col; by = r -> -abs(log10(max(r, 1e-99))))
        println(io, "## $n vs $(names[1]): top $top by |log ratio|\n")
        println(io, "| isotope | X $(names[1]) | X $n | ratio |\n|---|---|---|---|")
        for r in eachrow(first(sel, top))
            println(io, "| $(r.isotope) | $(fmt(r["X_"*names[1]])) | $(fmt(r["X_"*n])) | $(fmt(r[col])) |")
        end
        println(io)
    end
    write(joinpath(out_dir, "$(case)_abundances.md"), String(take!(io)))

    el = element_table(finals, names)
    CSV.write(joinpath(out_dir, "$(case)_elements.csv"), el)
    io = IOBuffer()
    println(io, "# $case: elemental mass fractions, final cycle\n")
    println(io, "| element | " * join(("X " * n for n in names), " | ") * " | " * join((n * "/" * names[1] for n in names[2:end]), " | ") * " |")
    println(io, "|---|" * repeat("---|", 2length(names) - 1))
    for r in eachrow(el)
        maximum(r["X_"*n] for n in names) >= floor || continue
        println(io, "| $(r.element) | " * join((fmt(r["X_"*n]) for n in names), " | ") * " | " *
                    join((fmt(r[n*"/"*names[1]]) for n in names[2:end]), " | ") * " |")
    end
    write(joinpath(out_dir, "$(case)_elements.md"), String(take!(io)))

    # 3. performance
    io = IOBuffer()
    println(io, "# $case: performance\n\n| variant | active rows | setup s | compute s | last cycle | 1 − ΣX |\n|---|---|---|---|---|---|")
    for (k, n) in enumerate(names)
        st, ct = run_times(runs[k].dir)
        nact = count(r -> r.active, nets[k].reactions)
        println(io, "| $n | $nact | $(fmt(st)) | $(fmt(ct)) | $(finals[k].cycle) | $(@sprintf("%.2e", 1 - sum(finals[k].X))) |")
    end
    perf = String(take!(io))
    write(joinpath(out_dir, "$(case)_performance.md"), perf)
    print(perf)
end

if abspath(PROGRAM_FILE) == (@__FILE__)
    main(ARGS)
end
