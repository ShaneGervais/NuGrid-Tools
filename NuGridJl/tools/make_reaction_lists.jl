# make_reaction_lists.jl — per-option sweep lists from finished baselines.
#
# For each starlib_option N, reads <case_dir>/run_opt<N>/ppn (see build_baselines.jl),
# takes every reaction with flux >= --threshold at any cycle of the trajectory, drops
# the ones that should not be factored, and writes:
#
#   <out_dir>/opt<N>_reactions.csv   every listed reaction + whether/why it was excluded
#   <out_dir>/opt<N>_flat.txt        "name: index"   -> --rate-index-file lists
#   <out_dir>/opt<N>_starlib.txt     "name: species" -> --reactions-file lists (N >= 1 only:
#                                    reactions whose source in that network is STL01/STL02)
#   <out_dir>/opt<N>_sigma.txt       "name: index"   -> build_sigma_sweep.jl --index-file: every kept row with
#                                    tabulated uncertainties in nuppn's rate_uncertainty.F90 (STARLIB STL01/STL02
#                                    and NACRE NACRR/NAC2R)
#   <out_dir>/opt<N>_flat.txt        (with --sigma-nacre: only the rows with no tabulated uncertainty)
#   <out_dir>/opt<N>_flat_fu/fu_<f>.txt  with --flat-fu: the flat rows grouped by their per-reaction f.u.
#                                    (--rate-index-file with --base-factor f)
#
# The csv gets an `uncertainty` column (starlib / nacre / flat) and, with --flat-fu, `flat_fu`.
#
# Excluded from every sweep:
#   * weak decays -- rtype (+,g), (-,g), (b,p): measured half-lives, few-percent uncertainty
#   * 8B(g,a)4He / 8B(v,v)4He (the 8B -> 2a breakup) and 8Be(v,v)4He (8Be -> 2a, lifetime ~1e-16 s)
#   * a non-STARLIB row that duplicates an active STARLIB row (same reactants and products)
#     -- the network double-counts that reaction (e.g. 25Mg(p,g)26Al's ILI01 row)
#   * reverse rows (source RVRSE): with detailed_balance on (default) nuppn recomputes them from the
#     forward rate after rate_factor/rate_sigma are applied, so a factor on the reverse row is lost
#     (2026-11-15: the old 17F(g,p)16O and 8B(g,p)7Be flat runs were bit-identical to their baseline);
#     varying the forward row varies both
#   * with --no-neutron: every row with a neutron among its reactants or products ((n,x), (x,n), n-capture, ...)
#
# Usage: julia --project=<NuGridJl> make_reaction_lists.jl <case_dir> <out_dir>
#            [--options 0,1,2] [--threshold 1e-10] [--sigma-nacre] [--no-neutron] [--flat-fu OLD.csv] [--default-fu 3.1622776601683795]
#
# --flat-fu OLD.csv: per-reaction flat f.u. from the `flat_fu` column of an earlier opt<N>_reactions.csv (matched
# by name); flat rows not in it get --default-fu (default sqrt(10), i.e. a factor 10 at 2 sigma).

if abspath(PROGRAM_FILE) == (@__FILE__) && (isempty(ARGS) || ARGS[1] in ("-h", "--help"))
    println("Usage: julia make_reaction_lists.jl <case_dir> <out_dir> [--options 0,1,2] [--threshold 1e-10]\n",
            "           [--sigma-nacre] [--no-neutron] [--flat-fu OLD.csv] [--default-fu F]")
    exit(0)
end

using NuGridJl, DataFrames, CSV

const WEAK_RTYPES = Set(["(+,g)", "(-,g)", "(b,p)"])
const STARLIB_SOURCES = Set(["STL01", "STL02"])
const NACRE_SOURCES = Set(["NACRR", "NAC2R"])        # NACRE I / II: f_hi/f_lo tables in NPDATA/factor_uncertainty
const REVERSE_SOURCES = Set(["RVRSE"])

uncertainty_kind(source) = source in STARLIB_SOURCES ? "starlib" : source in NACRE_SOURCES ? "nacre" : "flat"

function read_flat_fu(path)
    path === nothing && return Dict{String,Float64}()
    old = CSV.read(path, DataFrame)
    hasproperty(old, :flat_fu) || error("$path has no flat_fu column")
    return Dict(String(r.name) => Float64(r.flat_fu) for r in eachrow(old) if !ismissing(r.flat_fu))
end

function starlib_token(iso::Isotope)
    (iso.Z, iso.A) == (1, 1) && return "p"
    (iso.Z, iso.A) == (0, 1) && return "n"
    (iso.Z, iso.A) == (1, 2) && return "d"
    return lowercase(element_symbol(iso.Z)) * string(iso.A)
end

function reaction_name(r::Reaction)
    m = match(r"^(\S+?)\((\w+),(\w+)\)(\S+)$", label(r))
    m === nothing && return replace(label(r), r"[^A-Za-z0-9]" => "_")
    return string(m.captures[1], "_", m.captures[2], m.captures[3], "_", m.captures[4])
end

pair_key(r::Reaction) = (sort(collect(r.reactants); by = i -> (i.Z, i.A, i.isomer)),
                         sort(collect(r.products); by = i -> (i.Z, i.A, i.isomer)))

function make_lists(case_dir, out_dir, option; threshold = 1e-10, sigma_nacre = false,
                    flat_fu = Dict{String,Float64}(), default_fu = sqrt(10.0), use_flat_fu = false,
                    no_neutron = false)
    NEUTRON = Isotope(0, 1, 0)
    run = PPNRun(joinpath(case_dir, "run_opt$option", "ppn"))
    net = network(run)
    df = flux_reaction_list(run, run.cycles; threshold)
    by_index = Dict(r.index => r for r in net.reactions)
    starlib_pairs = Set(pair_key(by_index[row.index]) for row in eachrow(df) if row.source in STARLIB_SOURCES)

    reasons = String[]; names = String[]
    for row in eachrow(df)
        r = by_index[row.index]
        push!(names, reaction_name(r))
        reason =
            row.rtype in WEAK_RTYPES ? "weak decay" :
            (label(r) in ("8B(g,a)4He", "8B(v,v)4He")) ? "8B -> 2a breakup" :
            (label(r) == "8Be(v,v)4He") ? "8Be -> 2a breakup (lifetime ~1e-16 s)" :
            (no_neutron && (NEUTRON in r.reactants || NEUTRON in r.products)) ? "neutron reaction (--no-neutron)" :
            (row.source in REVERSE_SOURCES) ? "reverse row (detailed balance recomputes it from the forward rate)" :
            (!(row.source in STARLIB_SOURCES) && pair_key(r) in starlib_pairs) ? "duplicates an active STARLIB row" : ""
        push!(reasons, reason)
    end
    # names must be unique directory names
    seen = Dict{String,Int}()
    for (k, n) in enumerate(names)
        seen[n] = get(seen, n, 0) + 1
        seen[n] > 1 && (names[k] = string(n, "_i", df.index[k]))
    end
    df.name = names; df.excluded = reasons
    df.starlib = [s in STARLIB_SOURCES for s in df.source]
    df.uncertainty = uncertainty_kind.(df.source)
    sigma_row(src) = src in STARLIB_SOURCES || (sigma_nacre && src in NACRE_SOURCES)
    if use_flat_fu
        df.flat_fu = [(isempty(df.excluded[k]) && !sigma_row(df.source[k])) ? get(flat_fu, df.name[k], default_fu) : missing
                      for k in 1:nrow(df)]
    end

    mkpath(out_dir)
    CSV.write(joinpath(out_dir, "opt$(option)_reactions.csv"), df)
    kept = filter(:excluded => isempty, df)
    open(joinpath(out_dir, "opt$(option)_flat.txt"), "w") do io
        println(io, "# opt$option: reactions with flux >= $threshold, without a tabulated STARLIB uncertainty; name: networksetup.txt index")
        for row in eachrow(option == 0 ? kept : filter(r -> !sigma_row(r.source), kept))
            println(io, row.name, ": ", row.index)
        end
    end
    if option >= 1 && sigma_nacre
        open(joinpath(out_dir, "opt$(option)_sigma.txt"), "w") do io
            println(io, "# opt$option: reactions with flux >= $threshold and tabulated uncertainties (STARLIB f.u.; NACRE ",
                    "High/Adopted, Adopted/Low); name: networksetup.txt index")
            for row in eachrow(filter(r -> sigma_row(r.source), kept))
                println(io, row.name, ": ", row.index)
            end
        end
    end
    if use_flat_fu
        fudir = joinpath(out_dir, "opt$(option)_flat_fu")
        mkpath(fudir)
        foreach(f -> startswith(f, "fu_") && rm(joinpath(fudir, f)), readdir(fudir))
        flat = filter(r -> !sigma_row(r.source), kept)
        for fu in sort(unique(flat.flat_fu))
            open(joinpath(fudir, "fu_$(fu).txt"), "w") do io
                println(io, "# opt$option flat sweep, f.u. = $fu (per-reaction f.u. carried from the --flat-fu csv, else ",
                        "$default_fu); name: networksetup.txt index")
                for row in eachrow(filter(:flat_fu => ==(fu), flat))
                    println(io, row.name, ": ", row.index)
                end
            end
        end
    end
    if option >= 1
        open(joinpath(out_dir, "opt$(option)_starlib.txt"), "w") do io
            println(io, "# opt$option: STARLIB-sourced reactions (name: species tokens)")
            for row in eachrow(filter(:starlib => identity, kept))
                r = by_index[row.index]
                println(io, row.name, ": ", join(starlib_token.(vcat(collect(r.reactants), collect(r.products))), ","))
            end
        end
    end
    println("opt$option: $(nrow(df)) listed, $(nrow(kept)) kept ($(count(kept.starlib)) STARLIB); excluded: ",
            join(["$k=$v" for (k, v) in sort(collect(pairs(Dict(r => count(==(r), reasons) for r in unique(reasons) if r != ""))))], ", "))
    return df
end

if abspath(PROGRAM_FILE) == (@__FILE__)
    let options = [0, 1, 2], threshold = 1e-10, positional = String[], i = 1, sigma_nacre = false,
        fu_csv = nothing, default_fu = sqrt(10.0), no_neutron = false
        while i <= length(ARGS)
            if ARGS[i] == "--options"; options = parse.(Int, split(ARGS[i+1], ',')); i += 2
            elseif ARGS[i] == "--threshold"; threshold = parse(Float64, ARGS[i+1]); i += 2
            elseif ARGS[i] == "--sigma-nacre"; sigma_nacre = true; i += 1
            elseif ARGS[i] == "--no-neutron"; no_neutron = true; i += 1
            elseif ARGS[i] == "--flat-fu"; fu_csv = ARGS[i+1]; i += 2
            elseif ARGS[i] == "--default-fu"; default_fu = parse(Float64, ARGS[i+1]); i += 2
            else push!(positional, ARGS[i]); i += 1 end
        end
        length(positional) == 2 || (println(stderr, "expected <case_dir> <out_dir>"); exit(1))
        flat_fu = read_flat_fu(fu_csv)
        foreach(o -> make_lists(positional[1], positional[2], o; threshold, sigma_nacre, flat_fu, default_fu,
                                use_flat_fu = fu_csv !== nothing, no_neutron), options)
    end
end
